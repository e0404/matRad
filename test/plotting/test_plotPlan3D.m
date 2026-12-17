function test_suite = test_plotPlan3D
% Tests for matRad_plotPlan3D: beam visualization for external beam plans and
% needle / seed visualization for brachytherapy plans.

test_functions = localfunctions();

initTestSuite;

function [hFig, hAx] = helper_axes()
hFig = figure('Visible', 'off');
hAx = axes('Parent', hFig);

function [stf, ct] = helper_brachyStf()
% 2 needles along z with 3 seeds each, seed-wise ordering
ct = helper_createTestCt([10 12 8], [2 2 2]);
x = [-4 4 -4 4 -4 4];
y = [0 2 0 2 0 2];
z = [-4 -4 0 0 4 4];
stf = struct('radiationMode', 'brachy', 'numOfNeedles', 2, 'numOfSeedsPerNeedle', 3, ...
             'seedPoints', struct('x', x, 'y', y, 'z', z));

function pln = helper_brachyPln()
pln.radiationMode = 'brachy';
pln.machine = 'HDR';

function test_brachyNeedlesAndSeedsWorld
[stf, ~] = helper_brachyStf();
[hFig, hAx] = helper_axes();
matRad_plotPlan3D(hAx, helper_brachyPln(), stf);

needles = findobj(hAx, 'Type', 'line', 'LineStyle', '-');
assertEqual(numel(needles), 2);
seeds = findobj(hAx, 'Type', 'line', 'Marker', '.');
assertEqual(numel(seeds), 1);
assertElementsAlmostEqual(get(seeds, 'XData'), stf.seedPoints.x);
assertElementsAlmostEqual(get(seeds, 'ZData'), stf.seedPoints.z);
assertFalse(ishold(hAx));
close(hFig);

function test_brachyNeedlesAndSeedsCube
[stf, ct] = helper_brachyStf();
[hFig, hAx] = helper_axes();
matRad_plotPlan3D(hAx, helper_brachyPln(), stf, ct);

seeds = findobj(hAx, 'Type', 'line', 'Marker', '.');
cubeCoords = matRad_world2cubeCoords([stf.seedPoints.x' stf.seedPoints.y' stf.seedPoints.z'], ct);
assertElementsAlmostEqual(get(seeds, 'XData'), cubeCoords(:, 1)');
assertElementsAlmostEqual(get(seeds, 'YData'), cubeCoords(:, 2)');
assertElementsAlmostEqual(get(seeds, 'ZData'), cubeCoords(:, 3)');
close(hFig);

function test_brachyInconsistentNeedleInfo
% seed count does not match needles x seeds: only seeds are plotted
[stf, ~] = helper_brachyStf();
stf.numOfSeedsPerNeedle = 2;
[hFig, hAx] = helper_axes();
matRad_plotPlan3D(hAx, helper_brachyPln(), stf);
assertTrue(isempty(findobj(hAx, 'Type', 'line', 'LineStyle', '-')));
assertEqual(numel(findobj(hAx, 'Type', 'line', 'Marker', '.')), 1);
close(hFig);

function test_brachyWithoutStf
% no beams to plot without steering information
[hFig, hAx] = helper_axes();
hold(hAx, 'on');
matRad_plotPlan3D(hAx, helper_brachyPln());
matRad_plotPlan3D(hAx, helper_brachyPln(), []);
assertTrue(isempty(get(hAx, 'Children')));
assertTrue(ishold(hAx));
close(hFig);

function test_photonBeamsFromPln
load photons_testData.mat pln stf;
% without stf, one isocenter per beam is expected
pln.propStf.isoCenter = repmat(pln.propStf.isoCenter(1, :), numel(pln.propStf.gantryAngles), 1);
[hFig, hAx] = helper_axes();
matRad_plotPlan3D(hAx, pln);
assertFalse(isempty(get(hAx, 'Children')));
close(hFig);

[hFig, hAx] = helper_axes();
matRad_plotPlan3D(hAx, pln, stf);
assertFalse(isempty(get(hAx, 'Children')));
close(hFig);

function test_photonBeamsInGridCoords
% with a grid, the beams are drawn in the cube coordinates of the 3D view
load photons_testData.mat pln stf ct;
numOfBeams = numel(pln.propStf.gantryAngles);
pln.propStf.isoCenter = repmat(pln.propStf.isoCenter(1, :), numOfBeams, 1);
isoCube = matRad_world2cubeCoords(pln.propStf.isoCenter(1, :), ct);

% from pln only: the central rays end in the isocenter
[hFig, hAx] = helper_axes();
matRad_plotPlan3D(hAx, pln, [], ct);
hLines = findobj(hAx, 'Type', 'line', 'LineStyle', '-');
numEndInIso = 0;
for i = 1:numel(hLines)
    x = get(hLines(i), 'XData');
    y = get(hLines(i), 'YData');
    z = get(hLines(i), 'ZData');
    numEndInIso = numEndInIso + (norm([x(2) y(2) z(2)] - isoCube) < 1e-6);
end
assertEqual(numEndInIso, numOfBeams);
close(hFig);

% from stf: the field rays start in the source point
[hFig, hAx] = helper_axes();
matRad_plotPlan3D(hAx, pln, stf, ct);
hLines = findobj(hAx, 'Type', 'line');
startPoints = zeros(numel(hLines), 3);
for i = 1:numel(hLines)
    x = get(hLines(i), 'XData');
    y = get(hLines(i), 'YData');
    z = get(hLines(i), 'ZData');
    startPoints(i, :) = [x(1) y(1) z(1)];
end
for i = 1:numel(stf)
    sourceCube = stf(i).sourcePoint + matRad_world2cubeCoords(stf(i).isoCenter, ct);
    assertTrue(any(sqrt(sum((startPoints - sourceCube).^2, 2)) < 1e-6));
end
close(hFig);
