function test_suite = test_comparePlnStf

test_functions=localfunctions();

initTestSuite;

function [pln,stf] = helper_getDummyBasicPlnStf()
    pln = struct('radiationMode', 'photons',...
        'propStf', struct('numOfBeams', 2, 'gantryAngles', [0, 90],'couchAngles', [0, 90],'bixelWidth', 5, 'isoCenter', [0, 0, 0; 1, 1, 1]));
    stf = [struct('gantryAngle', 0,'couchAngle', 0,'bixelWidth', 5, 'isoCenter', [0, 0, 0], 'radiationMode', 'photons'),...
        struct('gantryAngle', 90,'couchAngle', 90,'bixelWidth', 5, 'isoCenter', [1, 1, 1], 'radiationMode', 'photons')];

        % Match should not work if pln does not have propStf
function test_missingPropStf
    pln = struct();
    stf = struct();
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertFalse(isempty(msg));
    assertTrue(ischar(msg));

% Test case for matching gantry angles
function test_matching
    [pln, stf] = helper_getDummyBasicPlnStf();    
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertTrue(allMatch);
    assertTrue(isempty(msg));

% Test case for non-matching gantry angles
function test_nonMatchingGantryAngles
    [pln, stf] = helper_getDummyBasicPlnStf();
    pln.propStf.gantryAngles = [0, 75];
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertFalse(isempty(msg));
    assertTrue(ischar(msg));

% Test case for non-matching couch angles
function test_nonMatchingCouchAngles
    [pln, stf] = helper_getDummyBasicPlnStf();
    pln.propStf.couchAngles = [0, 75];
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertFalse(isempty(msg));
    assertTrue(ischar(msg));

% Test case for non-matching bixel width
function test_nonMatchingBixelWidth
    [pln, stf] = helper_getDummyBasicPlnStf();
    pln.propStf.bixelWidth = 10;
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertFalse(isempty(msg));
    assertTrue(ischar(msg));

% Test case for non-matching radiation mode
function test_nonMatchingRadiationMode
    [pln, stf] = helper_getDummyBasicPlnStf();
    pln.radiationMode = 'protons';
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertFalse(isempty(msg));
    assertTrue(ischar(msg));

% Test case for non-matching isocenters
function test_nonMatchingIsocenters
    [pln, stf] = helper_getDummyBasicPlnStf();
    pln.propStf.isoCenter = [0, 0, 0; 1, 1, 2];
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertFalse(isempty(msg));
    assertTrue(ischar(msg));

% Brachytherapy: needles / seeds instead of beams
function [pln, stf] = helper_getDummyBrachyPlnStf()
    pln = struct('radiationMode', 'brachy', ...
        'propStf', struct('bixelWidth', 5, 'needle', struct('seedDistance', 10, 'seedsNo', 3)));
    % 2 needles with 3 seeds each, ordered seed-wise (all first seeds, ...)
    stf = struct('radiationMode', 'brachy', 'bixelWidth', 5, 'numOfNeedles', 2, ...
        'numOfSeedsPerNeedle', 3, 'totalNumOfBixels', 6, ...
        'seedPoints', struct('x', [0 5 0 5 0 5], 'y', [0 0 0 0 0 0], 'z', [0 0 10 10 20 20]));

function test_brachyMatching
    [pln, stf] = helper_getDummyBrachyPlnStf();
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertTrue(allMatch);
    assertTrue(isempty(msg));

function test_brachyNoBeamFieldsNeeded
    % brachy pln/stf have no gantry angles or isocenter
    [pln, stf] = helper_getDummyBrachyPlnStf();
    assertFalse(isfield(pln.propStf, 'gantryAngles'));
    assertFalse(isfield(stf, 'isoCenter'));
    allMatch = matRad_comparePlnStf(pln, stf);
    assertTrue(allMatch);

function test_brachyNonMatchingSeedsNo
    [pln, stf] = helper_getDummyBrachyPlnStf();
    pln.propStf.needle.seedsNo = 4;
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertEqual(msg, 'Number of seeds per needle does not match');

function test_brachyNonMatchingSeedDistance
    [pln, stf] = helper_getDummyBrachyPlnStf();
    pln.propStf.needle.seedDistance = 5;
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertEqual(msg, 'Seed distance does not match');

function test_brachyNonMatchingTemplateGrid
    [pln, stf] = helper_getDummyBrachyPlnStf();
    pln.propStf.bixelWidth = 10;
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertEqual(msg, 'Template grid distance does not match');

function test_brachyNonMatchingRadiationMode
    [pln, stf] = helper_getDummyBrachyPlnStf();
    stf.radiationMode = 'photons';
    [allMatch, msg] = matRad_comparePlnStf(pln, stf);
    assertFalse(allMatch);
    assertEqual(msg, 'Radiation mode does not match');
