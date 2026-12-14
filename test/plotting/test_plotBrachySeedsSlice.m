function test_suite = test_plotBrachySeedsSlice
% Tests for matRad_plotBrachySeedsSlice: needles and seeds of a brachy stf
% in axial and sagittal slices (voxel coordinates of the slice view).

test_functions = localfunctions();

initTestSuite;

function [ct, stf] = helper_seedSetup()
% ct with 2 mm voxels; 2 needles along z at voxel (row 3, col 4) and
% (row 6, col 7) with seeds in slices 2, 4 and 6
ct = helper_createTestCt([10 12 8], [2 2 2]);
rows = [3 6];
cols = [4 7];
slices = [2 4 6];
seeds = zeros(0, 3);
for s = slices % seed-wise order: all first seeds, then all second seeds, ...
    for n = 1:2
        ix = sub2ind(ct.cubeDim, rows(n), cols(n), s);
        seeds(end + 1, :) = matRad_cubeIndex2worldCoords(ix, ct); %#ok<AGROW>
    end
end
stf = struct('radiationMode', 'brachy', 'numOfNeedles', 2, 'numOfSeedsPerNeedle', 3, ...
             'seedPoints', struct('x', seeds(:, 1)', 'y', seeds(:, 2)', 'z', seeds(:, 3)'));

function [hFig, hAx] = helper_axes()
hFig = figure('Visible', 'off');
hAx = axes('Parent', hFig);

function test_axialSliceWithSeeds
[ct, stf] = helper_seedSetup();
[hFig, hAx] = helper_axes();
hPlot = matRad_plotBrachySeedsSlice(hAx, stf, ct, 3, 4);

% needle markers + seed markers
assertEqual(numel(hPlot), 2);
seedPlot = hPlot(end);
[x, order] = sort(get(seedPlot, 'XData'));
y = get(seedPlot, 'YData');
assertElementsAlmostEqual(x, [4 7]);
assertElementsAlmostEqual(y(order), [3 6]);
close(hFig);

function test_axialSliceBeyondNeedles
[ct, stf] = helper_seedSetup();
[hFig, hAx] = helper_axes();
hPlot = matRad_plotBrachySeedsSlice(hAx, stf, ct, 3, 8);
assertTrue(isempty(hPlot));
close(hFig);

function test_axialSliceBetweenSeeds
% needles cross the slice, but no seed lies in it
[ct, stf] = helper_seedSetup();
[hFig, hAx] = helper_axes();
hPlot = matRad_plotBrachySeedsSlice(hAx, stf, ct, 3, 3);
assertEqual(numel(hPlot), 1);
assertElementsAlmostEqual(sort(get(hPlot, 'XData')), [4 7]);
close(hFig);

function test_sagittalSlice
[ct, stf] = helper_seedSetup();
[hFig, hAx] = helper_axes();
% sagittal slice through the first needle (column 4)
hPlot = matRad_plotBrachySeedsSlice(hAx, stf, ct, 2, 4);

% one needle line + seeds of that needle
assertEqual(numel(hPlot), 2);
assertElementsAlmostEqual(get(hPlot(1), 'XData'), [2 6]); % z extent
assertElementsAlmostEqual(get(hPlot(1), 'YData'), [3 3]); % row
assertEqual(numel(get(hPlot(2), 'XData')), 3);
close(hFig);

function test_emptyStf
[ct, ~] = helper_seedSetup();
[hFig, hAx] = helper_axes();
hPlot = matRad_plotBrachySeedsSlice(hAx, [], ct, 3, 4);
assertTrue(isempty(hPlot));
close(hFig);

function test_coronalSlice
[ct, stf] = helper_seedSetup();
[hFig, hAx] = helper_axes();
% coronal slice through the first needle (row 3)
hPlot = matRad_plotBrachySeedsSlice(hAx, stf, ct, 1, 3);

assertEqual(numel(hPlot), 2);
assertElementsAlmostEqual(get(hPlot(1), 'XData'), [2 6]); % z extent
assertElementsAlmostEqual(get(hPlot(1), 'YData'), [4 4]); % column
assertEqual(numel(get(hPlot(2), 'XData')), 3);
close(hFig);

function test_inconsistentNeedleInfo
% seed count does not match needles x seeds: every seed is its own needle
[ct, stf] = helper_seedSetup();
stf.numOfSeedsPerNeedle = 4;
[hFig, hAx] = helper_axes();
hPlot = matRad_plotBrachySeedsSlice(hAx, stf, ct, 3, 4);
assertEqual(numel(hPlot), 2);
assertElementsAlmostEqual(sort(get(hPlot(1), 'XData')), [4 7]);
close(hFig);

function test_holdStateRestored
[ct, stf] = helper_seedSetup();
[hFig, hAx] = helper_axes();
matRad_plotBrachySeedsSlice(hAx, stf, ct, 3, 4);
assertFalse(ishold(hAx));
hold(hAx, 'on');
matRad_plotBrachySeedsSlice(hAx, stf, ct, 3, 4);
assertTrue(ishold(hAx));
close(hFig);
