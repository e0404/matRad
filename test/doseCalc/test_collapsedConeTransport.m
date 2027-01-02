function test_suite = test_collapsedConeTransport

test_functions = localfunctions();

initTestSuite;

function dirs = helper_randomDirections(n)
dirs = [0.3 -0.7 0.5; -0.8 0.1 0.6; 0.2 0.9 -0.4; 1 0 0; 0 0 -1; 0.577 0.577 0.577]';
dirs = repmat(dirs, 1, ceil(n / size(dirs, 2)));
dirs = dirs(:, 1:n) + 0.05 * reshape(sin(1:3 * n), 3, n);
dirs = dirs ./ repmat(sqrt(sum(dirs.^2, 1)), 3, 1);

function [terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput()
dims = [13 17 11];
[i, j, k] = ndgrid(1:dims(1), 1:dims(2), 1:dims(3));
terma = exp(-0.1 * i) .* (1 + 0.5 * sin(j)) .* (1 + 0.2 * cos(k));
rho = 0.6 + 0.5 * sin(0.7 * i + 0.3 * j) .* cos(0.5 * k);
rho(5:7, 6:9, 4:6) = 0;
voxelSize = [2 3 2.5];
dirs = helper_randomDirections(16);
wA = linspace(0.01, 0.05, 16);
aA = linspace(0.2, 1.5, 16);
wB = linspace(0.03, 0.01, 16);
aB = linspace(0.002, 0.02, 16);

function test_transportDoseFiniteAndNonNegative
[terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
dose = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB]);
assertEqual(size(dose), size(terma));
assertTrue(all(isfinite(dose(:))));
assertTrue(all(dose(:) >= 0));
assertTrue(any(dose(:) > 0));

function test_transportAnalyticLine
% One source voxel and one direction along the first array axis: the
% deposit of each component follows the recursion along a single line
dims = [20 3 3];
terma = zeros(dims);
terma(4, 2, 2) = 2;
rho = ones(dims);
rho(10:end, :, :) = 0.5;
rho(15, :, :) = 0;
s = 2;
w = [0.3; 0.1];
a = [0.4; 0.05];
dose = matRad_collapsedConeTransport(terma, rho, [s 1 1], [1; 0; 0], w, a);

expected = zeros(dims(1), 1);
for c = 1:2
    x = a(c) * s * squeeze(rho(:, 2, 2));
    g = ones(size(x));
    g(x > 0) = (1 - exp(-x(x > 0))) ./ x(x > 0);
    expected(4) = expected(4) + terma(4, 2, 2) * w(c) * (1 - g(4));
    flow = terma(4, 2, 2) * w(c) * (1 - exp(-x(4)));
    for i = 5:dims(1)
        expected(i) = expected(i) + flow * g(i);
        flow = flow * exp(-x(i));
    end
end
assertElementsAlmostEqual(dose(:, 2, 2), expected, 'absolute', 1e-14 * max(expected));
dose(:, 2, 2) = 0;
assertEqual(dose, zeros(dims));

function test_mexMatchesTransport
if exist('matRad_collapsedConeMex', 'file') ~= 3
    moxunit_throw_test_skipped_exception('matRad_collapsedConeMex not compiled');
end
[terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
doseRef = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB]);
doseMex = matRad_collapsedConeMex(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB]);
relTol = 1e-12;
assertElementsAlmostEqual(doseMex, doseRef, 'absolute', relTol * max(doseRef(:)));

origin = [5 -3 7];
doseRef = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB], origin);
doseMex = matRad_collapsedConeMex(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB], origin, 2);
assertElementsAlmostEqual(doseMex, doseRef, 'absolute', relTol * max(doseRef(:)));

function test_mexSinglePrecision
if exist('matRad_collapsedConeMex', 'file') ~= 3
    moxunit_throw_test_skipped_exception('matRad_collapsedConeMex not compiled');
end
[terma, rho, ~, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
% include directions whose lattice shifts hit ties of the rounding; the
% lattice is computed in double for both precisions
tieDirs = [1 2 0; 2 0 1; 0 1 2; -1 0 2; 2 -1 0; 1 1 0; 0 -1 1; 3 0 2]';
tieDirs = tieDirs ./ repmat(sqrt(sum(tieDirs.^2, 1)), 3, 1);
dirs(:, 1:size(tieDirs, 2)) = tieDirs;
voxelSize = [2 2 2];
origin = [5 -3 7];
doseRef = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB], origin);
doseMex = matRad_collapsedConeMex(single(terma), single(rho), voxelSize, dirs, [wA; wB], [aA; aB], origin, 2);
assertTrue(isa(doseMex, 'single'));
assertElementsAlmostEqual(double(doseMex), doseRef, 'absolute', 1e-5 * max(doseRef(:)));
assertExceptionThrown(@() matRad_collapsedConeMex(single(terma), rho, voxelSize, dirs, [wA; wB], [aA; aB]));

function test_transportZeroWeightsAndTerma
% Components with zero weight must not contribute, i.e. give the same dose
% as leaving out their directions
[terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
terma(:) = 0;
terma(6:8, 7:10, 5:7) = 1 + reshape(1:36, [3 4 3]) / 36;
wB(1:3:end) = 0;
keep = wB ~= 0;
origin = [2 0 -4];
doseAll = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB], origin);
doseSplit = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, wA, aA, origin) + ...
            matRad_collapsedConeTransport(terma, rho, voxelSize, dirs(:, keep), wB(keep), aB(keep), origin);
assertElementsAlmostEqual(doseAll, doseSplit, 'absolute', 1e-12 * max(doseAll(:)));

dose = matRad_collapsedConeTransport(zeros(size(terma)), rho, voxelSize, dirs, [wA; wB], [aA; aB]);
assertEqual(dose, zeros(size(terma)));

function test_transportPlanarArray
% With directions in the plane of the array, every slice of a volume is
% transported independently, so a planar array equals one of its slices
[terma, rho, voxelSize, ~, wA, aA, wB, aB] = helper_heterogeneousInput();
phi = (0:7) * 45 + 10;
dirs = [cosd(phi); sind(phi); zeros(size(phi))];
w = [wA(1:8); wB(1:8)];
a = [aA(1:8); aB(1:8)];
dosePlanar = matRad_collapsedConeTransport(terma(:, :, 3), rho(:, :, 3), voxelSize, dirs, w, a);
doseVolume = matRad_collapsedConeTransport(repmat(terma(:, :, 3), [1 1 3]), repmat(rho(:, :, 3), [1 1 3]), voxelSize, dirs, w, a);
assertEqual(size(dosePlanar), size(terma(:, :, 3)));
assertElementsAlmostEqual(dosePlanar, doseVolume(:, :, 2), 'absolute', 1e-12 * max(dosePlanar(:)));

function test_transportSinglePrecision
[terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
doseDouble = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB], [5 -3 7]);
doseSingle = matRad_collapsedConeTransport(single(terma), single(rho), voxelSize, dirs, [wA; wB], [aA; aB], [5 -3 7]);
assertTrue(isa(doseSingle, 'single'));
assertEqual(size(doseSingle), size(terma));
assertElementsAlmostEqual(double(doseSingle), doseDouble, 'absolute', 1e-5 * max(doseDouble(:)));

function test_transportGpuArray
if ~helper_gpuAvailable()
    moxunit_throw_test_skipped_exception('No GPU available.');
end
[terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
wB(1:3:end) = 0;
doseCpu = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB], [5 -3 7]);

doseGpu = matRad_collapsedConeTransport(gpuArray(terma), gpuArray(rho), voxelSize, dirs, [wA; wB], [aA; aB], [5 -3 7]);
assertTrue(isa(doseGpu, 'gpuArray'));
assertEqual(matRad_underlyingTypeCompat(doseGpu), 'double');
assertElementsAlmostEqual(gather(doseGpu), doseCpu, 'absolute', 1e-12 * max(doseCpu(:)));

% the device follows either input
doseGpu = matRad_collapsedConeTransport(terma, gpuArray(rho), voxelSize, dirs, [wA; wB], [aA; aB], [5 -3 7]);
assertTrue(isa(doseGpu, 'gpuArray'));
assertElementsAlmostEqual(gather(doseGpu), doseCpu, 'absolute', 1e-12 * max(doseCpu(:)));

doseGpu = matRad_collapsedConeTransport(gpuArray(single(terma)), gpuArray(single(rho)), voxelSize, dirs, [wA; wB], [aA; aB], [5 -3 7]);
assertEqual(matRad_underlyingTypeCompat(doseGpu), 'single');
assertElementsAlmostEqual(double(gather(doseGpu)), doseCpu, 'absolute', 1e-5 * max(doseCpu(:)));

function tf = helper_gpuAvailable()
tf = false;
try
    tf = license('test', 'Distrib_Computing_Toolbox') && gpuDeviceCount > 0;
catch
    tf = false;
end

function test_transportInvalidKernelSize
[terma, rho, voxelSize, dirs, wA, aA] = helper_heterogeneousInput();
assertExceptionThrown(@() matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, wA(1:3), aA(1:3)));

function test_subVolumeConsistency
[terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
dims = size(terma);
terma(:) = 0;
terma(6:8, 7:10, 5:7) = 1 + reshape(1:36, [3 4 3]) / 36;
doseFull = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB]);
lo = [3 4 2];
hi = dims - [1 2 1];
doseSub = matRad_collapsedConeTransport(terma(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), ...
                                        rho(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), ...
                                        voxelSize, dirs, [wA; wB], [aA; aB], lo - 1);
assertElementsAlmostEqual(doseSub, doseFull(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), 'absolute', 1e-15);

function test_componentLinearity
[terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
wC = 0.5 * wB;
aC = 3 * aB;
doseAll = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB; wC], [aA; aB; aC]);
doseSum = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, wA, aA) + ...
          matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, wB, aB) + ...
          matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, wC, aC);
assertElementsAlmostEqual(doseAll, doseSum, 'absolute', 1e-12 * max(doseAll(:)));
if exist('matRad_collapsedConeMex', 'file') == 3
    doseMex = matRad_collapsedConeMex(terma, rho, voxelSize, dirs, [wA; wB; wC], [aA; aB; aC]);
    assertElementsAlmostEqual(doseMex, doseAll, 'absolute', 1e-12 * max(doseAll(:)));
end

function test_termaPerComponent
% one TERMA per kernel component equals the sum of the transports of the
% components with their own TERMA
[terma, rho, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
termaB = terma .* reshape(linspace(0.5, 1.5, numel(terma)), size(terma));
termaB(:, :, 1) = 0;
origin = [3 1 2];
expected = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, wA, aA, origin) + ...
    matRad_collapsedConeTransport(termaB, rho, voxelSize, dirs, wB, aB, origin);
both = cat(4, terma, termaB);
dose = matRad_collapsedConeTransport(both, rho, voxelSize, dirs, [wA; wB], [aA; aB], origin);
assertEqual(size(dose), size(rho));
assertElementsAlmostEqual(dose, expected, 'absolute', 1e-12 * max(expected(:)));
same = matRad_collapsedConeTransport(cat(4, terma, terma), rho, voxelSize, dirs, [wA; wB], [aA; aB], origin);
shared = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, [wA; wB], [aA; aB], origin);
assertElementsAlmostEqual(same, shared, 'absolute', 1e-12 * max(shared(:)));
assertExceptionThrown(@() matRad_collapsedConeTransport(cat(4, both, terma), rho, voxelSize, dirs, [wA; wB], [aA; aB]));

if exist('matRad_collapsedConeMex', 'file') == 3
    doseMex = matRad_collapsedConeMex(both, rho, voxelSize, dirs, [wA; wB], [aA; aB], origin);
    assertEqual(size(doseMex), size(rho));
    assertElementsAlmostEqual(doseMex, expected, 'absolute', 1e-12 * max(expected(:)));
    doseMex = matRad_collapsedConeMex(single(both), single(rho), voxelSize, dirs, [wA; wB], [aA; aB], origin);
    assertTrue(isa(doseMex, 'single'));
    assertElementsAlmostEqual(double(doseMex), expected, 'absolute', 1e-5 * max(expected(:)));
    assertExceptionThrown(@() matRad_collapsedConeMex(cat(4, both, terma), rho, voxelSize, dirs, [wA; wB], [aA; aB]));
end

function test_energyConservationShortRange
dims = [41 41 41];
terma = zeros(dims);
terma(16:26, 16:26, 16:26) = 1 + rand(11, 11, 11);
rho = ones(dims);
dirs = helper_randomDirections(12);
wA = 0.05 * ones(1, 12);
wB = 0.03 * ones(1, 12);
aA = 2 * ones(1, 12);
aB = 1 * ones(1, 12);
dose = matRad_collapsedConeTransport(terma, rho, [2 2 2], dirs, [wA; wB], [aA; aB]);
assertElementsAlmostEqual(sum(dose(:)), sum(terma(:)) * sum(wA + wB), 'relative', 1e-6);

function test_equilibriumEachVoxelVisitedOnce
dims = [30 30 30];
terma = ones(dims);
rho = ones(dims);
dirs = helper_randomDirections(6);
for d = 1:size(dirs, 2)
    dose = matRad_collapsedConeTransport(terma, rho, [2 2 2], dirs(:, d), [0.1; 0], [3; 1]);
    assertTrue(max(dose(:)) <= 0.1 * (1 + 1e-12));
    assertElementsAlmostEqual(median(dose(:)), 0.1, 'relative', 1e-6);
end

function test_densityScaling
dims = [60 5 5];
terma = zeros(dims);
terma(5, 3, 3) = 1;
dirs = [1; 0; 0];
doseWater = matRad_collapsedConeTransport(terma, ones(dims), [1 1 1], dirs, [0; 1], [1; 0.1]);
doseHalf = matRad_collapsedConeTransport(terma, 0.5 * ones(dims), [2 1 1], dirs, [0; 1], [1; 0.1]);
assertElementsAlmostEqual(doseHalf(:, 3, 3), doseWater(:, 3, 3), 'relative', 1e-12);

function test_axisDirectionMirrorSymmetry
dims = [25 21 19];
terma = zeros(dims);
terma(13, 11, 10) = 1;
rho = ones(dims);
for ax = 1:3
    axisDir = zeros(3, 1);
    axisDir(ax) = 1;
    doseForward = matRad_collapsedConeTransport(terma, rho, [2 3 2.5], axisDir, [0.1; 0.05], [0.3; 0.05]);
    doseBackward = matRad_collapsedConeTransport(terma, rho, [2 3 2.5], -axisDir, [0.1; 0.05], [0.3; 0.05]);
    assertElementsAlmostEqual(doseBackward, flip(doseForward, ax), 'absolute', 1e-15);
end

function test_fitCollapsedConeKernelSynthetic
edk.angleEdges = 0:3.75:180;
edk.radiusEdges = 10 * [0 0.05 0.1 0.15 0.2 0.3 0.4 0.5 0.6 0.8 1 1.5 2 3 4 5 6 8 10 15 20 30 40 50 60];
r1 = edk.radiusEdges(1:end - 1);
r2 = edk.radiusEdges(2:end);
theta = 0.5 * (edk.angleEdges(1:end - 1) + edk.angleEdges(2:end));
coneA = 0.02 * cosd(theta / 2).^4;
coneB = 0.01 * ones(size(theta));
edk.primary = coneA' * (exp(-0.3 * r1) - exp(-0.3 * r2));
edk.scatter = coneB' * (exp(-0.02 * r1) - exp(-0.02 * r2));

kernel = matRad_fitCollapsedConeKernel(edk, struct('numPolarAngles', 12));
assertEqual(kernel.numPolarAngles, 12);
assertElementsAlmostEqual(kernel.polarEdges, 0:15:180);
assertElementsAlmostEqual(sum(kernel.A), sum(edk.primary(:)), 'relative', 1e-12);
assertElementsAlmostEqual(sum(kernel.B), sum(edk.scatter(:)), 'relative', 1e-12);
assertElementsAlmostEqual(kernel.a, 0.3 * ones(1, 12), 'relative', 1e-4);
assertElementsAlmostEqual(kernel.b, 0.02 * ones(1, 12), 'relative', 1e-3);
assertTrue(all(kernel.residual.primaryCum < 1e-4));

kernel = matRad_fitCollapsedConeKernel(edk, struct('numPolarAngles', 12, 'minRadius', 1.5, 'scatterFitRadius', 200));
assertEqual(kernel.minRadius, 1.5);
assertEqual(kernel.numScatterExponentials, 1);
assertEqual(kernel.scatterFitRadius, 200);
assertElementsAlmostEqual(kernel.b, 0.02 * ones(1, 12), 'relative', 1e-3);
assertElementsAlmostEqual(kernel.a, 0.3 * ones(1, 12), 'relative', 1e-4);
assertElementsAlmostEqual(sum(kernel.A), sum(edk.primary(:)), 'relative', 1e-12);

function test_fitCollapsedConeKernelTwoScatterTerms
edk.angleEdges = 0:3.75:180;
edk.radiusEdges = 10 * [0 0.05 0.1 0.15 0.2 0.3 0.4 0.5 0.6 0.8 1 1.5 2 3 4 5 6 8 10 15 20 30 40 50 60];
r1 = edk.radiusEdges(1:end - 1);
r2 = edk.radiusEdges(2:end);
shell = @(att) exp(-att * r1) - exp(-att * r2);
edk.primary = 0.02 * ones(48, 1) * shell(0.3);
edk.scatter = ones(48, 1) * (0.006 * shell(0.1) + 0.004 * shell(0.02));
kernel = matRad_fitCollapsedConeKernel(edk, struct('numPolarAngles', 12, 'numScatterExponentials', 2));
assertEqual(size(kernel.B), [2 12]);
assertElementsAlmostEqual(sum(kernel.B(:)), sum(edk.scatter(:)), 'relative', 1e-10);
assertElementsAlmostEqual(kernel.b(1, :), 0.1 * ones(1, 12), 'relative', 0.02);
assertElementsAlmostEqual(kernel.b(2, :), 0.02 * ones(1, 12), 'relative', 0.02);
assertElementsAlmostEqual(kernel.B(1, :) ./ sum(kernel.B, 1), 0.6 * ones(1, 12), 'relative', 0.02);
assertTrue(all(kernel.residual.scatterCum < 1e-3));

function test_energyPolarBins
% bins of the same energy are narrow where the kernel deposits its energy
edk.angleEdges = 0:3.75:180;
edk.radiusEdges = [0 1 2 5 10];
theta = 0.5 * (edk.angleEdges(1:end - 1) + edk.angleEdges(2:end));
edk.primary = exp(-theta' / 20) * [0.4 0.3 0.2 0.1];
edk.scatter = 0.5 * edk.primary;
settings = struct('numPolarAngles', 12, 'polarBins', 'energy');
kernel = matRad_fitCollapsedConeKernel(edk, settings);
widths = diff(kernel.polarEdges);
assertEqual(kernel.polarBins, 'energy');
assertEqual(kernel.polarEdges([1 end]), [0 180]);
assertEqual(numel(widths), 12);
assertTrue(all(widths > 0) && max(widths) <= 45 + 1e-9);
assertTrue(widths(1) < 15 && widths(end) > 15);
% no energy is lost, and the forward bins share it more evenly than uniform ones
assertElementsAlmostEqual(sum(kernel.A + kernel.B), 1.5 * sum(edk.primary(:)), 'relative', 1e-12);
uniform = matRad_fitCollapsedConeKernel(edk, struct('numPolarAngles', 12));
assertTrue(max(kernel.A) < 0.6 * max(uniform.A));

% any number of bins is possible; the largest width binds for few bins
for n = [1 2 4 7 47 48]
    settings.numPolarAngles = n;
    kernel = matRad_fitCollapsedConeKernel(edk, settings);
    widths = diff(kernel.polarEdges);
    assertEqual(numel(widths), n);
    assertTrue(all(widths > 0) && max(widths) <= max(45, 180 / n) + 3.75);
end
assertElementsAlmostEqual(kernel.polarEdges, edk.angleEdges);
settings.numPolarAngles = 4;
kernel = matRad_fitCollapsedConeKernel(edk, settings);
assertElementsAlmostEqual(kernel.polarEdges, 0:45:180);

settings.numPolarAngles = 49;
assertExceptionThrown(@() matRad_fitCollapsedConeKernel(edk, settings));
assertExceptionThrown(@() matRad_fitCollapsedConeKernel(edk, struct('numPolarAngles', 12, 'polarBins', 'solidAngle')));

function test_fitCollapsedConeKernelInvalidBins
edk.angleEdges = 0:3.75:180;
edk.radiusEdges = [0 1 2];
edk.primary = ones(48, 2);
edk.scatter = ones(48, 2);
assertExceptionThrown(@() matRad_fitCollapsedConeKernel(edk, struct('numPolarAngles', 7)));

function test_fitRejectsInvalidSettings
edk.angleEdges = [0 90 180];
edk.radiusEdges = [0 1 2 3 4];
edk.primary = ones(2, 4);
edk.scatter = ones(2, 4);
for n = {[], 0, -1, 0.5, Inf, NaN, [1 2]}
    assertExceptionThrown(@() matRad_fitCollapsedConeKernel(edk, struct('numPolarAngles', n)));
end
invalid = {struct('minRadius', -1), ...
           struct('minRadius', 3, 'scatterFitRadius', 2), ...
           struct('minRadius', 5), ...
           struct('numScatterExponentials', 2, 'scatterFitRadius', 2), ...
           struct('numScatterExponentials', [1 2])};
for i = 1:numel(invalid)
    settings = invalid{i};
    settings.numPolarAngles = 2;
    assertExceptionThrown(@() matRad_fitCollapsedConeKernel(edk, settings));
end
assertExceptionThrown(@() matRad_fitCollapsedConeKernel(edk, 2));

function test_fitDefaultsAndUnknownSettings
edk.angleEdges = [0 90 180];
edk.radiusEdges = [0 1 2 3 4];
edk.primary = ones(2, 4);
edk.scatter = ones(2, 4);
[logEntries, kernel] = helper_captureLog(@() matRad_fitCollapsedConeKernel(edk, struct('numPolarAngles', 2, 'minRadius', [], ...
                                                                                       'scatterMaxRadius', 3)));
assertTrue(helper_logContains(logEntries, 'WARNING', 'scatterMaxRadius'));
assertEqual([kernel.minRadius kernel.numScatterExponentials kernel.scatterFitRadius], [0 1 Inf]);

function test_transportLimitingCases
% Vacuum and zero attenuation must give exactly zero, even when multiple
% components and directions would cause cancellation of the source terms.
[terma, ~, voxelSize, dirs, wA, aA, wB, aB] = helper_heterogeneousInput();
for precision = {'single', 'double'}
    t = cast(terma, precision{1});
    for vacuum = [false true]
        rho = cast(~vacuum * ones(size(t)), precision{1});
        att = vacuum * [aA; aB];
        dose = matRad_collapsedConeTransport(t, rho, voxelSize, dirs, [wA; wB], att);
        assertEqual(dose, zeros(size(t), precision{1}));
        if exist('matRad_collapsedConeMex', 'file') == 3
            doseMex = matRad_collapsedConeMex(t, rho, voxelSize, dirs, [wA; wB], att);
            assertEqual(dose, doseMex);
        end
    end
end

function test_transportSmallOpticalDepth
for precision = {'single', 'double'}
    t = zeros(4, 2, 2, precision{1});
    t(1, 1, 1) = 1;
    rho = ones(size(t), precision{1});
    for x = [1e-12 1e-8 1e-4]
        dose = matRad_collapsedConeTransport(t, rho, [1 1 1], [1; 0; 0], 1, x);
        expected = x / 2 - x^2 / 6 + x^3 / 24;
        assertTrue(all(dose(:) >= 0));
        assertElementsAlmostEqual(double(dose(1, 1, 1)), expected, 'relative', 2e-6, 0);
        if exist('matRad_collapsedConeMex', 'file') == 3
            doseMex = matRad_collapsedConeMex(t, rho, [1 1 1], [1; 0; 0], 1, x);
            assertElementsAlmostEqual(double(dose), double(doseMex), 'absolute', 2e-6 * max(double(dose(:))));
        end
    end
end
