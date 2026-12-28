function test_suite = test_rtssContourSliceMatching

test_functions = localfunctions();

initTestSuite;

function test_acceptsBoundaryContourInsideSliceSlab
ct = helper_ctFixture();

sliceIndices = matRad_findRtssContourSlicesInCt(91.530000000000, ct);

assertEqual(sliceIndices, 3);

function test_rejectsContourOutsideSliceSlab
ct = helper_ctFixture();
outsideZ = ct.z(end) + ct.dicomInfo.SliceThickness / 2 + 0.01;

sliceIndices = matRad_findRtssContourSlicesInCt(outsideZ, ct);

assertTrue(isempty(sliceIndices));

function test_invalidSliceThicknessThrowsError
ct = helper_ctFixture();

ct.dicomInfo.SliceThickness = [];
assertExceptionThrown(@() matRad_findRtssContourSlicesInCt(0, ct), 'matRad:Error');

ct.dicomInfo.SliceThickness = [3 3];
assertExceptionThrown(@() matRad_findRtssContourSlicesInCt(0, ct), 'matRad:Error');

ct.dicomInfo.SliceThickness = '3';
assertExceptionThrown(@() matRad_findRtssContourSlicesInCt(0, ct), 'matRad:Error');

ct.dicomInfo.SliceThickness = 0;
assertExceptionThrown(@() matRad_findRtssContourSlicesInCt(0, ct), 'matRad:Error');

function test_voxelizesBoundaryContourOnExtremeSlice
ct = helper_ctFixture();
structure = helper_structureFixture(91.530000000000);

indices = matRad_convRtssContours2Indices(structure, ct);
[~, ~, iz] = ind2sub(ct.cubeDim, indices);

assertTrue(~isempty(indices));
assertEqual(unique(iz), 3);

function test_voxelizationOmitsContourOutsideCt
ct = helper_ctFixture();
outsideZ = ct.z(end) + ct.dicomInfo.SliceThickness / 2 + 0.01;
structure = helper_structureFixture(outsideZ);

indices = matRad_convRtssContours2Indices(structure, ct);

assertTrue(isempty(indices));

function test_xorContoursPreserveHole
ct = helper_ringCtFixture(0);
% the innermost contour is an island within the hole, order must not matter
structure = helper_circlesFixture([10 48 30], [0 0 0], 'CLOSEDPLANAR_XOR');

mask = helper_voxelize(structure, ct);

% center (island), in the hole, in the ring, outside
assertEqual(mask(65, [65 85 105 125]), logical([1 0 1 0]));
outer = helper_voxelize(helper_circlesFixture(48, 0, 'CLOSEDPLANAR_XOR'), ct);
inner = helper_voxelize(helper_circlesFixture(30, 0, 'CLOSEDPLANAR_XOR'), ct);
island = helper_voxelize(helper_circlesFixture(10, 0, 'CLOSEDPLANAR_XOR'), ct);
assertEqual(mask, (outer & ~inner) | island);

function test_closedPlanarContoursAreUnited
ct = helper_ringCtFixture(0);
outer = helper_voxelize(helper_circlesFixture(48, 0, 'CLOSED_PLANAR'), ct);

mask = helper_voxelize(helper_circlesFixture([48 30], [0 0], 'CLOSED_PLANAR'), ct);
assertEqual(mask, outer);

% structures without geometric type
structure = helper_circlesFixture([48 30], [0 0], 'CLOSED_PLANAR');
structure.item = rmfield(structure.item, 'geometricType');
assertEqual(helper_voxelize(structure, ct), outer);

function test_xorContoursOfDifferentPlanesDoNotCancel
% both contour planes are assigned to the same ct slice
ct = helper_ringCtFixture(0);
ct.dicomInfo.SliceThickness = 3;
structure = helper_circlesFixture([48 30 48 30], [-1 -1 1 1], 'CLOSEDPLANAR_XOR');

mask = helper_voxelize(structure, ct);

assertEqual(mask(65, [65 105 125]), logical([0 1 0]));

function mask = helper_voxelize(structure, ct)
mask = false(ct.cubeDim);
mask(matRad_convRtssContours2Indices(structure, ct)) = true;

function ct = helper_ringCtFixture(z)
ct.x = -64:64;
ct.y = -64:64;
ct.z = z;
ct.cubeDim = [129 129 numel(z)];
ct.dicomInfo.SliceThickness = 1;

function structure = helper_circlesFixture(radii, z, geometricType)
structure.structName = 'RING';
t = (0:360)' * pi / 180;
for i = 1:numel(radii)
    structure.item(i).points = [radii(i) * cos(t), radii(i) * sin(t), z(i) * ones(size(t))];
    structure.item(i).geometricType = geometricType;
end

function ct = helper_ctFixture()
ct.x = 1:5;
ct.y = 1:5;
ct.z = [-91.527328693131 0 91.527328693131];
ct.cubeDim = [5 5 3];
ct.cubeHU = {zeros(ct.cubeDim)};
ct.dicomInfo.SlicePositions = ct.z;
ct.dicomInfo.SliceThickness = 3;

function structure = helper_structureFixture(contourZ)
structure.structName = 'BODY';
structure.item(1).points = [2 2 contourZ; ...
                            4 2 contourZ; ...
                            4 4 contourZ; ...
                            2 4 contourZ; ...
                            2 2 contourZ];
