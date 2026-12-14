function test_suite = test_plotIsoDoseLines3D
% Tests for matRad_plotIsoDoseLines3D, in particular without precomputed
% contours (contourslice on MATLAB, matRad_computeIsoDoseContours on Octave)

test_functions = localfunctions(); %#ok<NASGU>

initTestSuite;

function [ct, doseCube] = helper_doseSetup()
ct.cubeDim = [20 20 10];
ct.resolution.x = 2;
ct.resolution.y = 2;
ct.resolution.z = 3;
[x, y, z] = meshgrid(1:ct.cubeDim(2), 1:ct.cubeDim(1), 1:ct.cubeDim(3));
doseCube = exp(-((x - 10).^2 + (y - 10).^2) / 20 - (z - 5).^2 / 8);

function test_contoursComputedOnTheFly
[ct, doseCube] = helper_doseSetup();
hFig = figure('Visible', 'off');
cleanFig = onCleanup(@() close(hFig));
hAx = axes('Parent', hFig);

isoLineHandles = matRad_plotIsoDoseLines3D(hAx, ct, doseCube, [], [0.3 0.7], 3, 5, jet(64), [0 1]);
assertFalse(isempty(isoLineHandles));

function test_noIsoLevelsNoContours
[ct, doseCube] = helper_doseSetup();
hFig = figure('Visible', 'off');
cleanFig = onCleanup(@() close(hFig));
hAx = axes('Parent', hFig);

% must not throw; Octave cannot choose levels automatically and plots nothing
isoLineHandles = matRad_plotIsoDoseLines3D(hAx, ct, doseCube, [], [], 3, 5, jet(64), [0 1]);
matRad_cfg = MatRad_Config.instance();
if matRad_cfg.isOctave
    assertTrue(isempty(isoLineHandles));
end
