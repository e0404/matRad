function test_suite = test_dicomImportFieldShapes
% Tests for the import of the field segments of photon RTPlans

test_functions = localfunctions(); %#ok<NASGU>

initTestSuite;

function [beamSequence, fractionSequence] = helper_plan()
% One beam with jaws and an MLC with leaves of different widths. The second
% control point only contains what changes.
beam.SourceAxisDistance = 1000;
beam.FinalCumulativeMetersetWeight = 1;
beam.BeamLimitingDeviceSequence.Item_1 = struct('RTBeamLimitingDeviceType', 'ASYMY', 'NumberOfLeafJawPairs', 1, ...
                                                'SourceToBeamLimitingDeviceDistance', 250);
beam.BeamLimitingDeviceSequence.Item_2 = struct('RTBeamLimitingDeviceType', 'MLCX', 'NumberOfLeafJawPairs', 3, ...
                                                'LeafPositionBoundaries', [-15; -5; 0; 10]);
beam.ControlPointSequence.Item_1 = struct('NominalBeamEnergy', 6, 'GantryAngle', 90, 'PatientSupportAngle', 10, ...
                                          'BeamLimitingDeviceAngle', 30, 'CumulativeMetersetWeight', 0);
positions.Item_1 = struct('RTBeamLimitingDeviceType', 'ASYMY', 'LeafJawPositions', [-12; 8]);
positions.Item_2 = struct('RTBeamLimitingDeviceType', 'MLCX', 'LeafJawPositions', [-10; -20; -5; 10; 20; 15]);
beam.ControlPointSequence.Item_1.BeamLimitingDevicePositionSequence = positions;
beam.ControlPointSequence.Item_2.CumulativeMetersetWeight = 0.25;
beam.ControlPointSequence.Item_2.BeamLimitingDevicePositionSequence.Item_1 = ...
    struct('RTBeamLimitingDeviceType', 'MLCX', 'LeafJawPositions', [0; 0; 0; 0; 5; 0]);
beam.ControlPointSequence.Item_3.CumulativeMetersetWeight = 1;
beamSequence.Item_1 = beam;
fractionSequence.ReferencedBeamSequence.Item_1.BeamMeterset = 200;

function test_segments
[beamSequence, fractionSequence] = helper_plan();
segments = matRad_importFieldShapes(beamSequence, fractionSequence);
assertEqual(numel(segments), 2);
assertElementsAlmostEqual([segments.weight], [50 150]);
assertEqual([segments.collimatorAngle], [30 30]);
assertEqual([segments.gantryAngle], [90 90]);
assertEqual([segments.couchAngle], [10 10]);
assertEqual([segments.energy], [6 6]);

[jaws, mlc] = segments(1).devices{:};
assertEqual(jaws.type, 'jaws');
assertEqual(jaws.orientation, 'Y');
assertEqual(jaws.positions, [-12 8]);
assertEqual(jaws.sourceDeviceDistance, 250);
assertEqual(mlc.type, 'mlc');
assertEqual(mlc.orientation, 'X');
assertEqual(mlc.leafBoundaries, [-15 -5 0 10]);
assertEqual(mlc.leafPositions, [-10 10; -20 20; -5 15]);

% the jaws of the second segment are the ones of the first
[jaws, mlc] = segments(2).devices{:};
assertEqual(jaws.positions, [-12 8]);
assertEqual(mlc.leafPositions, [0 0; 0 5; 0 0]);

function test_unsupportedPlansAreNotImported
[beamSequence, fractionSequence] = helper_plan();
wrongDevice = beamSequence;
wrongDevice.Item_1.BeamLimitingDeviceSequence.Item_1.RTBeamLimitingDeviceType = 'IRIS';
assertTrue(isempty(matRad_importFieldShapes(wrongDevice, fractionSequence)));
wrongPositions = beamSequence;
wrongPositions.Item_1.ControlPointSequence.Item_1.BeamLimitingDevicePositionSequence.Item_2.LeafJawPositions = [-10; 10];
assertTrue(isempty(matRad_importFieldShapes(wrongPositions, fractionSequence)));

function test_arc
% each control point interval is one beam with its start and stop
[beamSequence, fractionSequence] = helper_plan();
beamSequence.Item_1.BeamType = 'DYNAMIC';
points = beamSequence.Item_1.ControlPointSequence;
points.Item_1.GantryAngle = 356;
points.Item_1.GantryRotationDirection = 'CW';
points.Item_2.GantryAngle = 2;
points.Item_3.GantryAngle = 8;
beamSequence.Item_1.ControlPointSequence = points;
segments = matRad_importFieldShapes(beamSequence, fractionSequence);
assertEqual([segments.gantryAngle], [359 5]);
assertEqual(vertcat(segments.gantryAngleBorders), [356 362; 2 8]);
mlc = segments(1).devices{2};
assertEqual(mlc.leafPositions, [-10 10; -20 20; -5 15]);
assertEqual(mlc.leafPositionsFinal, [0 0; 0 5; 0 0]);
assertFalse(isfield(segments(1).devices{1}, 'positionsFinal'));
assertFalse(isfield(segments(2).devices{2}, 'leafPositionsFinal'));

% counterclockwise
points.Item_1.GantryRotationDirection = 'CC';
points.Item_1.GantryAngle = 2;
points.Item_2.GantryAngle = 356;
points.Item_3.GantryAngle = 350;
beamSequence.Item_1.ControlPointSequence = points;
segments = matRad_importFieldShapes(beamSequence, fractionSequence);
assertEqual([segments.gantryAngle], [359 353]);
assertEqual(vertcat(segments.gantryAngleBorders), [2 -4; 356 350]);

% nothing moves in a static beam
beamSequence.Item_1.BeamType = 'STATIC';
segments = matRad_importFieldShapes(beamSequence, fractionSequence);
assertEqual([segments.gantryAngle], [2 356]);
assertFalse(isfield(segments(1).devices{2}, 'leafPositionsFinal'));
