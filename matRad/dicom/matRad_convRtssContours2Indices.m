function indices = matRad_convRtssContours2Indices(structure,ct)
% matRad function to convert a polygon segmentation from an rt structure
% set into a binary segmentation as required within matRad's cst struct
% 
% call:
%   indices = matRad_convRtssContours2Indices(contPoints,ct)
%
% input:
%   structure:      information about a single structure. Contours are stored
%                   in structure.item(i).points, the optional field
%                   structure.item(i).geometricType holds the DICOM Contour
%                   Geometric Type. CLOSEDPLANAR_XOR contours in the same
%                   plane are combined by exclusive disjunction (e.g. to
%                   represent holes), all others by union.
%   ct:             matRad ct struct where the binary segmentations will
%                   be aligned to
%
% output:
%   indicies:       indices of voxels of the ct cube that are inside the
%                   contour
%
% References
%   DICOM PS3.3 C.8.8.6.3 Representing Inner and Outer Contours
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2015-2026 the matRad development team.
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
voiCube = zeros(ct.cubeDim);

% CLOSEDPLANAR_XOR contours are first combined within their own plane, since
% contours from different planes may be assigned to the same ct slice
xorPlanes = struct('z', {}, 'slices', {}, 'mask', {});
planeTolerance = 1e-3; % mm

% loop over all closed contour items
for i = 1:size(structure.item,2)

    if ~isempty(structure.item(i).points)

        dicomCtSlicePos = unique(structure.item(i).points(:,3));
        
        if numel(dicomCtSlicePos) > 1 || isempty(dicomCtSlicePos)
            matRad_cfg.dispError('Contour defined over multiple planes!');
        end
    
        slicesInMatradCt = matRad_findRtssContourSlicesInCt(dicomCtSlicePos, ct);
        if isempty(slicesInMatradCt)
            structureName = matRad_getStructureName(structure);
            matRad_cfg.dispWarning(['Omitting contour data for ' structureName ...
                                    ' at slice position ' num2str(dicomCtSlicePos) ...
                                    'mm - no ct data available.\n']);
            continue
        end
        
        coords1 = interp1(ct.x,1:ct.cubeDim(2),structure.item(i).points(:,1),'linear','extrap');
        coords2 = interp1(ct.y,1:ct.cubeDim(1),structure.item(i).points(:,2),'linear','extrap');
        
        binIn = poly2mask(coords1,coords2,ct.cubeDim(1),ct.cubeDim(2));
        
        if matRad_isXorContour(structure.item(i))
            planeIx = find(abs([xorPlanes.z] - dicomCtSlicePos) < planeTolerance, 1);
            if isempty(planeIx)
                xorPlanes(end + 1) = struct('z', dicomCtSlicePos, 'slices', slicesInMatradCt, 'mask', binIn);
            else
                xorPlanes(planeIx).mask = xor(xorPlanes(planeIx).mask, binIn);
            end
            continue
        end

        % loop over all slices in matRad ct
        for j = 1:numel(slicesInMatradCt)
            voiCube(:,:,slicesInMatradCt(j)) = voiCube(:,:,slicesInMatradCt(j)) | binIn;
        end
        
    end
    
end

% add the combined XOR contours of each plane
for i = 1:numel(xorPlanes)
    for j = xorPlanes(i).slices
        voiCube(:, :, j) = voiCube(:, :, j) | xorPlanes(i).mask;
    end
end

indices = find(voiCube(:));

end

function isXor = matRad_isXorContour(item)
isXor = isfield(item, 'geometricType') && strcmpi(item.geometricType, 'CLOSEDPLANAR_XOR');
end

function structureName = matRad_getStructureName(structure)
if isfield(structure, 'structName') && ~isempty(structure.structName)
    structureName = structure.structName;
else
    structureName = 'structure';
end
end
