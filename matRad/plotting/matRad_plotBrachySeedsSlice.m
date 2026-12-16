function hPlot = matRad_plotBrachySeedsSlice(axesHandle, stf, ct, plane, slice)
% matRad function that plots the needles and seed / holding point positions
% of a brachytherapy steering struct into a 2D slice
%
% call:
%   hPlot = matRad_plotBrachySeedsSlice(axesHandle,stf,ct,plane,slice)
%
% input:
%   axesHandle  handle to axes the seeds should be displayed in
%   stf         matRad brachytherapy steering information struct
%   ct          matRad ct structure
%   plane       plane view (coronal=1,sagittal=2,axial=3)
%   slice       slice in the selected plane of the 3D cube
%
% output:
%   hPlot       handles to the plotted graphics objects
%
% References
%   -
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2026 the matRad development team.
%
% This file is part of the matRad project. It is subject to the license
% terms in the LICENSE file found in the top-level directory of this
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
% of the matRad project, including this file, may be copied, modified,
% propagated, or distributed except according to the terms contained in the
% LICENSE file.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

matRad_cfg = MatRad_Config.instance();

% graphics handle array: gobjects on MATLAB, numeric handles on Octave
if matRad_cfg.isOctave
    hPlot = [];
else
    hPlot = gobjects(0);
end

if isempty(stf) || ~isfield(stf, 'seedPoints') || isempty(stf(1).seedPoints.x)
    return
end

seedPoints = stf(1).seedPoints;
seedsWorld = [seedPoints.x(:) seedPoints.y(:) seedPoints.z(:)];

% continuous voxel coordinates in [x y z] order
res = [ct.resolution.x ct.resolution.y ct.resolution.z];
vox = matRad_world2cubeCoords(seedsWorld, ct) ./ res;

% (horizontal, vertical, slice) dimensions consistent with the slice plots
switch plane
    case 1 % coronal
        dims = [3 1 2];
    case 2 % sagittal
        dims = [3 2 1];
    otherwise % axial
        dims = [1 2 3];
end

% seed points are ordered seed-wise (first seed of all needles, then
% second seed of all needles, ...), so we can reshape to needle x seed
numNeedles = stf(1).numOfNeedles;
numSeeds   = stf(1).numOfSeedsPerNeedle;
if numel(vox(:, 1)) ~= numNeedles * numSeeds
    numNeedles = numel(vox(:, 1));
    numSeeds   = 1;
end

H = reshape(vox(:, dims(1)), numNeedles, numSeeds);
V = reshape(vox(:, dims(2)), numNeedles, numSeeds);
S = reshape(vox(:, dims(3)), numNeedles, numSeeds);

needleColor = [0.6 0.6 0.6];
seedColor   = [1 0.84 0];

wasHold = ishold(axesHandle);
hold(axesHandle, 'on');

% needle tracks crossing the current slice
needleInSlice = min(S, [], 2) - 0.5 <= slice & max(S, [], 2) + 0.5 >= slice;
if plane == 3
    % needles are perpendicular to the axial plane -> show their positions
    if any(needleInSlice)
        hPlot(end + 1) = plot(axesHandle, H(needleInSlice, 1), V(needleInSlice, 1), 'o', 'MarkerSize', 6, 'LineWidth', 1, 'Color', needleColor);
    end
else
    for n = find(needleInSlice)'
        hPlot(end + 1) = line([H(n, 1) H(n, end)], [V(n, 1) V(n, end)], 'Parent', axesHandle, 'LineWidth', 1, 'Color', needleColor); %#ok<AGROW>
    end
end

% seeds / holding points in the current slice
seedInSlice = abs(S(:) - slice) <= 0.5;
if any(seedInSlice)
    hPlot(end + 1) = plot(axesHandle, H(seedInSlice), V(seedInSlice), '.', 'MarkerSize', 12, 'Color', seedColor);
end

if ~wasHold
    hold(axesHandle, 'off');
end

end
