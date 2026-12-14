classdef matRad_PlanWidget < matRad_Widget
    % matRad_PlanWidget class to generate GUI widget to set and get plan parameters
    %
    %
    % References
    %   -
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %
    % Copyright 2020-2026 the matRad development team.
    %
    % This file is part of the matRad project. It is subject to the license
    % terms in the LICENSE file found in the top-level directory of this
    % distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
    % of the matRad project, including this file, may be copied, modified,
    % propagated, or distributed except according to the terms contained in the
    % LICENSE file.
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    properties
        State = false
        Machines
        Optimizations
    end

    properties (Access = private)
        hTissueWindow

        currentMachine
        plotPlan = false
    end

    properties (Constant)

        modalities = {'photons', 'protons', 'carbon', 'helium', 'oxygen', 'brachy', 'VHEE'}
        availableProjections = {  'physicalDose'; 'RBExDose'; 'effect'; 'BED'}

    end

    methods

        function this = matRad_PlanWidget(handleParent)
            matRad_cfg = MatRad_Config.instance();
            if nargin < 1
                handleParent = figure( ...
                                      'Units', 'characters', ...
                                      'Position', [100 50 125 15], ...
                                      'Visible', 'on', ...
                                      'Color', matRad_cfg.gui.backgroundColor, ...
                                      'IntegerHandle', 'off', ...
                                      'Colormap', [0 0 0.5625; 0 0 0.625; 0 0 0.6875; 0 0 0.75; 0 0 0.8125; 0 0 0.875; 0 0 0.9375; 0 0 1; 0 0.0625 1; 0 0.125 1; 0 0.1875 1; 0 0.25 1; 0 0.3125 1; 0 0.375 1; 0 0.4375 1; 0 0.5 1; 0 0.5625 1; 0 0.625 1; 0 0.6875 1; 0 0.75 1; 0 0.8125 1; 0 0.875 1; 0 0.9375 1; 0 1 1; 0.0625 1 1; 0.125 1 0.9375; 0.1875 1 0.875; 0.25 1 0.8125; 0.3125 1 0.75; 0.375 1 0.6875; 0.4375 1 0.625; 0.5 1 0.5625; 0.5625 1 0.5; 0.625 1 0.4375; 0.6875 1 0.375; 0.75 1 0.3125; 0.8125 1 0.25; 0.875 1 0.1875; 0.9375 1 0.125; 1 1 0.0625; 1 1 0; 1 0.9375 0; 1 0.875 0; 1 0.8125 0; 1 0.75 0; 1 0.6875 0; 1 0.625 0; 1 0.5625 0; 1 0.5 0; 1 0.4375 0; 1 0.375 0; 1 0.3125 0; 1 0.25 0; 1 0.1875 0; 1 0.125 0; 1 0.0625 0; 1 0 0; 0.9375 0 0; 0.875 0 0; 0.8125 0 0; 0.75 0 0; 0.6875 0 0; 0.625 0 0; 0.5625 0 0], ...
                                      'MenuBar', 'none', ...
                                      'Name', 'MatRad Plan', ...
                                      'NumberTitle', 'off', ...
                                      'HandleVisibility', 'callback', ...
                                      'Tag', 'figure1');
                if matRad_cfg.isMatlab
                    handleParent.AutoResizeChildren = 'off';
                end
            end
            this = this@matRad_Widget(handleParent);

            handles = this.handles;

            if matRad_cfg.eduMode
                % Visibility in Educational Mode
                eduHideHandles =   {handles.radiobutton3Dconf, ...
                                    handles.btnRunDAO};
                eduDisableHandles = {handles.editCouchAngle, handles.popUpMachine};
                cellfun(@(h) set(h, 'Visible', 'Off'), eduHideHandles);
                cellfun(@(h) set(h, 'Enable', 'Off'), eduDisableHandles);
            end
            this.handles = handles;

        end

    end

    methods (Access = protected)

        function this = createLayout(this)
            h12 = this.widgetHandle;

            matRad_cfg = MatRad_Config.instance();

            gridSize = [5 8];
            [i, j] = ndgrid(1:gridSize(1), 1:gridSize(2));
            gridPos = arrayfun(@(i, j) computeGridPos(this, [i j], gridSize), i, j, 'UniformOutput', false);
            txt = sprintf('Photons: Choose width (and height) of quadratic photon bixel (i.e. discrete fluence elements)\nParticles: Choose lateral spot distance');
            % Text bixel width
            h13 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'bixel width in [mm]', ...
                            'TooltipString', txt, ...
                            'Style', 'text', ...
                            'Position', gridPos{1, 1}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Tag', 'txtBixelWidth', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Edit Bixel Width
            txt = sprintf('Photons: Choose width (and height) of quadratic photon bixel (i.e. discrete fluence elements)\nParticles: Choose lateral spot distance');
            h14 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '5', ...
                            'TooltipString', txt, ...
                            'Style', 'edit', ...
                            'Position', gridPos{2, 1}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Tag', 'editBixelWidth', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Text Gantry Angle
            txt = sprintf('Define gantry angles according to the matRad coordinate system\nEvery gantry angle defines a beam and needs a couch angle\nSeparate individual angles by blanks');
            h15 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Gantry Angle in °', ...
                            'TooltipString', txt, ...
                            'Style', 'text', ...
                            'Position', gridPos{1, 2}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Tag', 'txtGantryAngle', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Edit Gantry Angle
            txt = sprintf('Define gantry angles according to the matRad coordinate system\nEvery gantry angle defines a beam and needs a couch angle\nSeparate individual angles by blanks');
            h16 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '0', ...
                            'TooltipString', txt, ...
                            'Style', 'edit', ...
                            'Position', gridPos{2, 2}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Callback', @(hObject, eventdata)updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Tag', 'editGantryAngle', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Text Couch Angle
            txt = sprintf('Define couch angles according to the matRad coordinate system\nEvery couch angle defines a beam and needs a gantry angle\nSeparate individual angles by blanks');
            h17 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Couch Angle in °', ...
                            'TooltipString', txt, ...
                            'Style', 'text', ...
                            'Position', gridPos{1, 3}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Tag', 'txtCouchAngle', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Edit Couch Angle
            txt = sprintf('Define couch angles according to the matRad coordinate system\nEvery couch angle defines a beam and needs a gantry angle\nSeparate individual angles by blanks');
            h18 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '0', ...
                            'TooltipString', txt, ...
                            'Style', 'edit', ...
                            'Position', gridPos{2, 3}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Callback', @(hObject, eventdata)updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Tag', 'editCouchAngle', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % PopUp Menu RadMode
            h19 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', this.modalities, ...,...
                            'TooltipString', 'Choose a radiation modality (photons, protons, carbon, helium, oxygen or brachy)', ...
                            'Style', 'popupmenu', ...
                            'Value', 1, ...
                            'Position', gridPos{2, 4}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Callback', @(hObject, eventdata)popupRadMode_Callback(this, hObject, eventdata), ...
                            'Tag', 'popupRadMode', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Text RadMode
            h20 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Radiation Mode', ...
                            'TooltipString', 'Choose a radiation modality (photons, protons, carbon, helium, oxygen or brachy)', ...
                            'Style', 'text', ...
                            'Position', gridPos{1, 4}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'txtRadMode');

            % Text # Fractions
            h21 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '# Fractions', ...
                            'TooltipString', 'Define the number of fractions', ...
                            'Style', 'text', ...
                            'Position', gridPos{1, 7}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'txtNumOfFractions');

            % Edit # Fraction
            h22 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'TooltipString', 'Define the number of fractions', ...
                            'String', '30', ...
                            'Style', 'edit', ...
                            'Position', gridPos{2, 7}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Tag', 'editFraction', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Text Iso Center
            txt = sprintf('Choose the isocenter of the treatment plan in voxel coordinates within the ct.cube\nIf Auto. is checked, the isocenter is calculated as the center of gravity of all voxels belonging to structures that have been modeled as target volume in the cst cell');
            h23 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'IsoCenter in [mm]', ...
                            'TooltipString', txt, ...
                            'Style', 'text', ...
                            'Position', gridPos{1, 6}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Tag', 'txtIsoCenter', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Edit Iso centr
            txt = sprintf('Choose the isocenter of the treatment plan in voxel coordinates within the ct.cube\nIf Auto. is checked, the isocenter is calculated as the center of gravity of all voxels belonging to structures that have been modeled as target volume in the cst cell');
            h24 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '0 0 0', ...
                            'TooltipString', txt, ...
                            'Style', 'edit', ...
                            'Position', gridPos{2, 6}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) editIsocenter_Callback(this, hObject, eventdata), ...
                            'Enable', 'off', ...
                            'Tag', 'editIsoCenter', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Auto Iso Center Checkbox
            h25 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Auto.', ...
                            'TooltipString', 'If this is checked, the isocenter is calculated as the center of gravity of all voxels belonging to structures that have been modeled as target volume in the cst cell', ...
                            'Style', 'checkbox', ...
                            'Value', 1, ...
                            'Position', gridPos{3, 6}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'checkIsoCenter');

            % Popup menu for Machine file
            txt = sprintf('Choose a base data set\nIf Generic is selected for a photon treatment plan, the already available photons_Generic.mat file is loaded');
            h30 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', {'Generic', 'generic_MCsquare'}, ...
                            'TooltipString', txt, ...
                            'Style', 'popupmenu', ...
                            'Value', 1, ...
                            'Position', gridPos{2, 5}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) popUpMachine_Callback(this, hObject, eventdata), ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'popUpMachine');

            % Text Machine
            h31 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Machine', ...
                            'TooltipString', 'Choose a base data set', ...
                            'Style', 'text', ...
                            'Position', gridPos{1, 5}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'txtMachine');

            % Set tissue button
            txt = sprintf('Set the tissue parameters of the VOIs\nThe base data file contains depth-dependent alpha and beta values, which are different depending on the tissue class');
            h32 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Set Tissue α/β', ...
                            'TooltipString', txt, ...
                            'Position', gridPos{3, 8}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) btnSetTissue_Callback(this, hObject, eventdata), ...
                            'Enable', 'off', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'btnSetTissue');

            % Popup menu for Biological model and optimized quantity
            txt = sprintf('Choose a quantity to optimize \nPhysical Dose: physical dose is optimized\nRBExDose: RBE-weighted dose is optimized\neffect: effect calculated according to LQ model is optimized');
            h33 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', this.availableProjections, ...
                            'TooltipString', txt, ...
                            'Style', 'popupmenu', ...
                            'Value', 1, ...
                            'Position', gridPos{2, 8}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) popMenuQuantityOpt_Callback(this, hObject, eventdata), ...
                            'Tag', 'popMenuQuantityOpt', ...
                            'Enable', 'off', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Text for Biological model and optimized quantity
            txt = sprintf('Choose a quantity to optimize \nPhysical Dose: physical dose is optimized\nRBExDose: RBE-weighted dose is optimized\neffect: effect calculated according to LQ model is optimized');
            h34 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Optimized quantity', ...
                            'TooltipString', txt, ...
                            'Style', 'text', ...
                            'Position', gridPos{1, 8}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Interruptible', 'off', ...
                            'Tag', 'txtQuantityOpt', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Radiobutton 3d Conformal
            pos = gridPos{4, 1};
            pos(3) = pos(3) * 2;

            h36 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '3D conformal/SFUD', ...
                            'TooltipString', 'Check this if you want to execute 3D conformal or Single Field Uniform Dose (SFUD) planning', ...
                            'Style', 'radiobutton', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Enable', 'off', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'radiobutton3Dconf');

            % Run Sequencing radiobutton
            pos = gridPos{5, 1};
            pos(3) = pos(3) * 2;

            txt = sprintf('Check this if you want to run a MLC sequencing\nThe number of stratification levels can be adjusted below');
            h26 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Run Sequencing', ...
                            'TooltipString', txt, ...
                            'Style', 'radiobutton', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Enable', 'off', ...
                            'Tag', 'btnRunSequencing');

            % Text Sequencing
            pos = gridPos{4, 2};
            pos(3) = pos(3) * 1.5;

            h28 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Stratification Levels:', ...
                            'TooltipString', 'Choose the number of stratification levels in case you run a MLC sequencing', ...
                            'HorizontalAlignment', 'left', ...
                            'Style', 'text', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'txtSequencing');

            % Sequencing Level Edit
            pos = gridPos{5, 2};
            pos(3) = pos(3) / 2;

            h29 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '7', ...
                            'TooltipString', 'Choose the number of stratification levels in case you run a MLC sequencing', ...
                            'Style', 'edit', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata)updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Enable', 'off', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'editSequencingLevel');

            % Text Sequencer
            h40 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Sequencer : ', ...
                            'TooltipString', 'Set the sequencing algorithm', ...
                            'HorizontalAlignment', 'left', ...
                            'Style', 'text', ...
                            'Position', gridPos{4, 3}, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Interruptible', 'off', ...
                            'Tag', 'txtSequencer', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Popup menu selecting sequencing algorithm#
            txt = sprintf('Choose a sequencing algorithm (siochi, xia or engel)');
            h41 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', {  'siochi', 'xia', 'engel' }, ...
                            'TooltipString', txt, ...
                            'Style', 'popupmenu', ...
                            'Value', 1, ...
                            'Position', gridPos{5, 3}, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) popUpMenuSequencer_Callback(this, hObject, eventdata), ...
                            'Tag', 'popUpMenuSequencer', ...
                            'Enable', 'off', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Direct Aperture Optimization radiobutton
            pos = gridPos{4, 4};
            pos(3) = pos(3) * 2;

            h27 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Run Direct Aperture Optimization', ...
                            'TooltipString', 'Check this if you want to run an additional direct aperture optimization', ...
                            'Style', 'radiobutton', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ...
                            'Callback', @(hObject, eventdata)updatePlnInWorkspace(this, hObject, eventdata), ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Enable', 'off', ...
                            'Tag', 'btnRunDAO');

            % Biological Model
            pos = gridPos{4, 5};
            pos(3) = pos(3) * 1.5;

            h45 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Biological model:', ...
                            'TooltipString', 'Choose the biological model', ...
                            'HorizontalAlignment', 'left', ...
                            'Style', 'text', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'txtBioModel');

            pos = gridPos{5, 5};
            pos(3) = pos(3) / 2;
            h55 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', {'none'}, ...
                            'TooltipString', 'Choose a biological model to be applied', ...
                            'Style', 'popupmenu', ...
                            'Value', 1, ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) popMenuBioModel_Callback(this, hObject, eventdata), ...
                            'Tag', 'popMenuBioModel', ...
                            'Enable', 'off', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            pos = gridPos{4, 6};
            pos(3) = pos(3) * 1.5;

            h46 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Scenario Selection:', ...
                            'TooltipString', 'Choose the scenario sampling method', ...
                            'HorizontalAlignment', 'left', ...
                            'Style', 'text', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight, ...
                            'Tag', 'txtMultScen');

            scenarioModels = matRad_ScenarioModel.getAvailableModels();
            scenarioModels = {scenarioModels.shortName};

            pos = gridPos{5, 6};
            pos(3) = pos(3) / 2;
            h56 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', scenarioModels, ...
                            'TooltipString', 'List of available scenario Models', ...
                            'Style', 'popupmenu', ...
                            'Value', 1, ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) popMenuMultScen_Callback(this, hObject, eventdata), ...
                            'Tag', 'popMenuMultScen', ...
                            'Enable', 'off', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Text for dose Grid resolution
            pos = gridPos{4, 7};
            pos(3) = pos(3) * 2;

            h35 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'Dose Grid Resolution: ', ...
                            'TooltipString', 'Set the size of an individual voxel in the dose cube', ...
                            'HorizontalAlignment', 'left', ...
                            'Style', 'text', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Interruptible', 'off', ...
                            'Tag', 'textDoseGrid', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            pos = gridPos{5, 7};
            % pos(3) = pos(3)*2;

            h36 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', 'use CT grid', ...
                            'TooltipString', txt, ...
                            'Style', 'pushbutton', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) applyCtGrid_callback(this, hObject, eventdata), ...
                            'Enable', 'on', ...
                            'Value', 0, ...
                            'Tag', 'buttonUseCtGrid', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            % Edit dose grid x
            pos = gridPos{4, 8};
            pos(3) = pos(3) * 0.5;

            h37 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '5', ...
                            'TooltipString', 'Set the size of an individual voxel in the dose cube in x-direction', ...
                            'Style', 'edit', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Tag', 'editDoseX', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);
            % positioning dose grid size input boxes
            pos(1) = pos(1) + pos(3) + 0.005;
            % Edit dose grid y
            h38 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '5', ...
                            'TooltipString', 'Set the size of an individual voxel in the dose cube in y-direction', ...
                            'Style', 'edit', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Tag', 'editDoseY', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            pos(1) = pos(1) + pos(3) + 0.005;
            % Edit dose grid z
            h39 = uicontrol( ...
                            'Parent', h12, ...
                            'Units', 'normalized', ...
                            'String', '5', ...
                            'TooltipString', 'Set the size of an individual voxel in the dose cube in z-direction', ...
                            'Style', 'edit', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.elementColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                            'Tag', 'editDoseZ', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            pos(1) = pos(1) + pos(3) + 0.005;
            % text dose grid dimension [mm]
            h42 = uicontrol( ...
                            'Parent', h12, ...setpln
                            'Units', 'normalized', ...
                            'String', '[mm]', ...
                            'TooltipString', 'Set the size of an individual voxel in the dose cube', ...
                            'HorizontalAlignment', 'left', ...
                            'Style', 'text', ...
                            'Position', pos, ...
                            'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                            'ForegroundColor', matRad_cfg.gui.textColor, ....
                            'Interruptible', 'off', ...
                            'Tag', 'txtGridmm', ...
                            'FontSize', matRad_cfg.gui.fontSize, ...
                            'FontName', matRad_cfg.gui.fontName, ...
                            'FontWeight', matRad_cfg.gui.fontWeight);

            pos = gridPos{3, 4};

            hTxtDoseEngine = uicontrol( ...
                                       'Parent', h12, ...
                                       'Units', 'normalized', ...
                                       'String', 'Dose Engine', ...
                                       'TooltipString', 'Set the size of an individual voxel in the dose cube', ...
                                       'HorizontalAlignment', 'center', ...
                                       'Style', 'text', ...
                                       'Position', pos, ...
                                       'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                                       'ForegroundColor', matRad_cfg.gui.textColor, ....
                                       'Interruptible', 'off', ...
                                       'Tag', 'textDoseEngine', ...
                                       'FontSize', matRad_cfg.gui.fontSize, ...
                                       'FontName', matRad_cfg.gui.fontName, ...
                                       'FontWeight', matRad_cfg.gui.fontWeight);

            pos = gridPos{3, 5};

            hSelectDoseEngine = uicontrol( ...
                                          'Parent', h12, ...
                                          'Units', 'normalized', ...
                                          'String', {'auto'}, ...
                                          'TooltipString', txt, ...
                                          'Style', 'popupmenu', ...
                                          'Value', 1, ...
                                          'Position', pos, ...
                                          'BackgroundColor', matRad_cfg.gui.elementColor, ...
                                          'ForegroundColor', matRad_cfg.gui.textColor, ....
                                          'Callback', @(hObject, eventdata) updatePlnInWorkspace(this, hObject, eventdata), ...
                                          'Tag', 'popUpMenuDoseEngine', ...
                                          'Enable', 'on', ...
                                          'FontSize', matRad_cfg.gui.fontSize, ...
                                          'FontName', matRad_cfg.gui.fontName, ...
                                          'FontWeight', matRad_cfg.gui.fontWeight);

            this.createHandles();
        end

        function this = doUpdate(this, evt)
            doUpdate = true;
            if nargin == 2
                % At pln changes and at cst/cst (for Isocenter and new settings)
                % we need to update
                doUpdate = this.checkUpdateNecessary({'pln', 'ct', 'cst'}, evt);
            end

            if doUpdate
                if evalin('base', 'exist(''pln'')')
                    getPlnFromWorkspace(this);
                else
                    setPlnDefaultValues(this);
                end
            end
        end

        % Set default values for the PLN on matRadGUI startup
        function this = setPlnDefaultValues(this)

            handles = this.handles;

            this.getMachines();

            %
            vChar = get(handles.editGantryAngle, 'String');
            if strcmp(vChar(1, 1), '0') && length(vChar) == 6
                set(handles.editGantryAngle, 'String', '0');
            end
            vChar = get(handles.editCouchAngle, 'String');
            if strcmp(vChar(1, 1), '0') && length(vChar) == 3
                set(handles.editCouchAngle, 'String', '0');
            end

            % do not calculate / suggest isoCenter new by default
            % this.checkIsoCenter_Callback(handles.checkIsoCenter);
            set(handles.editIsoCenter, 'Enable', 'on');
            set(handles.popMenuQuantityOpt, 'Value', 1);
            set(handles.popMenuBioModel, 'Value', 1);
            set(handles.popMenuMultScen, 'Value', 1);
            this.handles = handles;

            updatePlnInWorkspace(this);

            this.getPlnFromWorkspace();
        end

        % Get pln from workspace and update the Settings displayed in GUI
        function this = getPlnFromWorkspace(this)
            pln = evalin('base', 'pln');
            handles = this.handles;

            matRad_cfg = MatRad_Config.instance();

            stfGen = matRad_StfGeneratorBase.getGeneratorFromPln(pln, false);

            isBrachy = strcmp(pln.radiationMode, 'brachy');

            set(handles.editBixelWidth, 'String', num2str(stfGen.bixelWidth));
            if isBrachy
                % Brachytherapy has no beams: the gantry / couch fields are
                % reused for the needle geometry (see setBrachyLayout)
                set(handles.editGantryAngle, 'String', num2str(stfGen.needle.seedDistance));
                set(handles.editCouchAngle, 'String', num2str(stfGen.needle.seedsNo));
            else
                set(handles.editGantryAngle, 'String', num2str(stfGen.gantryAngles));
                set(handles.editCouchAngle, 'String', num2str(stfGen.couchAngles));
            end

            modIx = find(strcmp(pln.radiationMode, this.modalities));
            set(handles.popupRadMode, 'Value', modIx);

            getMachines(this);
            modIy = find(strcmp(pln.machine, this.Machines(this.modalities{modIx})));
            set(handles.popUpMachine, 'Value', modIy);

            availableEngines = DoseEngines.matRad_DoseEngineBase.getAvailableEngines(pln);
            set(handles.popUpMenuDoseEngine, 'String', {availableEngines(:).shortName});
            selectedEngineIx = get(handles.popUpMenuDoseEngine, 'Value');
            selectedEngine = availableEngines(selectedEngineIx);

            if matRad_ispropCompat(stfGen, 'numOfBeams')
                numOfBeams = stfGen.numOfBeams;
            else
                numOfBeams = 1;
            end

            if isBrachy
                % No isocenter for brachytherapy, the template root is
                % computed by the stf generator
                set(handles.editIsoCenter, 'String', '-', 'Enable', 'off');
                set(handles.checkIsoCenter, 'Enable', 'off');
            elseif isfield(pln, 'propStf') && isfield(pln.propStf, 'isoCenter')
                % sanity check of isoCenter
                if size(pln.propStf.isoCenter, 1) ~= numOfBeams && size(pln.propStf.isoCenter, 1) == 1
                    pln.propStf.isoCenter = ones(numOfBeams, 1) * pln.propStf.isoCenter(1, :);
                elseif size(pln.propStf.isoCenter, 1) ~= numOfBeams && size(pln.propStf.isoCenter, 1) ~= 1
                    this.showError('Isocenter in plan file are inconsistent.');
                end

                if size(unique(pln.propStf.isoCenter, 'rows'), 1) == 1
                    set(handles.editIsoCenter, 'String', regexprep(num2str((round(pln.propStf.isoCenter(1, :) * 10)) ./ 10), '\s+', ' '));
                    set(handles.checkIsoCenter, 'Enable', 'on');
                    if get(handles.checkIsoCenter, 'Value')
                        set(handles.editIsoCenter, 'Enable', 'off');
                    else
                        set(handles.editIsoCenter, 'Enable', 'on');
                    end

                else
                    set(handles.editIsoCenter, 'String', 'multiple isoCenter');
                    set(handles.editIsoCenter, 'Enable', 'off');
                    set(handles.checkIsoCenter, 'Value', 0);
                    set(handles.checkIsoCenter, 'Enable', 'off');
                end
            end

            set(handles.editFraction, 'String', num2str(pln.numOfFractions));

            if ~isfield(pln, 'propOpt')
                pln.propOpt = struct();
            end

            % biological model
            if isfield(matRad_cfg.defaults.bioModel, pln.radiationMode)
                defaultModel = matRad_cfg.defaults.bioModel.(pln.radiationMode);
            else
                defaultModel = matRad_cfg.defaults.bioModel.fallback;
            end
            if ~isfield(pln, 'bioModel')
                pln.bioModel = defaultModel;
            end

            bioModel = matRad_BiologicalModel.validate(pln.bioModel, pln.radiationMode);

            fHandle = str2func([selectedEngine.className '.providedQuantities']);
            qs = fHandle(this.currentMachine);
            availableModels = matRad_BiologicalModel.getAvailableModels(pln.radiationMode, qs);
            modelNames = {availableModels.model};
            ix = find(strcmp(bioModel.model, modelNames));

            if isempty(ix)
                this.showWarning('Bio Model seems to be invalid! Choosing none!');
                pln.bioModel = 'none';
                ix = find(strcmp('none', modelNames));
            end

            set(handles.popMenuBioModel, 'String', modelNames, 'Value', ix);

            % Biological optimization dose quantity
            contentPopUpQuantityOpt = get(handles.popMenuQuantityOpt, 'String');
            if ~isfield(pln.propOpt, 'quantityOpt')
                pln.propOpt.quantityOpt = 'physicalDose';
            end

            ix = find(strcmp(pln.propOpt.quantityOpt, contentPopUpQuantityOpt));

            if isempty(ix)
                ix = 1;
            end
            set(handles.popMenuQuantityOpt, 'Value', ix);

            if evalin('base', 'exist(''ct'')')
                contentPopUpMultScen = get(handles.popMenuMultScen, 'String');
                try
                    scenModel = matRad_ScenarioModel.create(pln.multScen);
                    ix = find(strcmp(scenModel.shortName, contentPopUpMultScen));
                catch
                    ix = 1;
                end

                set(handles.popMenuMultScen, 'Value', ix);
            end

            if isfield (pln.propOpt, 'conf3D')
                set(handles.radiobutton3Dconf, 'Value', pln.propOpt.conf3D);
            end

            if ~isfield(pln, 'propDoseCalc') || ~isfield(pln.propDoseCalc, 'doseGrid')
                pln.propDoseCalc.doseGrid.resolution = matRad_cfg.defaults.propDoseCalc.doseGrid.resolution;
            end

            set(handles.editDoseX, 'String', num2str(pln.propDoseCalc.doseGrid.resolution.x));
            set(handles.editDoseY, 'String', num2str(pln.propDoseCalc.doseGrid.resolution.y));
            set(handles.editDoseZ, 'String', num2str(pln.propDoseCalc.doseGrid.resolution.z));

            this.handles = handles;
            this.switchEnables();
        end

        % Update the workspace pln from the Widget
        function updatePlnInWorkspace(this, hObject, evtData)

            if nargin < 3
                evtData = [];
            end

            if nargin < 2
                hObject = [];
            end

            this.getMachines();
            handles = this.handles;

            oldGantryAngles = [];
            oldCouchAngles = [];

            % evalin pln (if existent) in order to decide whether isoCenter should be calculated
            % automatically
            if evalin('base', 'exist(''pln'',''var'')')
                pln = evalin('base', 'pln');
                if isfield(pln, 'propStf') && isfield(pln.propStf, 'gantryAngles') && isfield(pln.propStf, 'couchAngles')
                    oldGantryAngles = pln.propStf.gantryAngles;
                    oldCouchAngles  = pln.propStf.couchAngles;
                end
            end

            contents            = get(handles.popupRadMode, 'String');
            pln.radiationMode   = contents{get(handles.popupRadMode, 'Value')};
            isBrachy            = strcmp(pln.radiationMode, 'brachy');

            pln.propStf.bixelWidth      = this.parseStringAsNum(get(handles.editBixelWidth, 'String'), false); % [mm] / also corresponds to lateral spot spacing for particles / template grid distance for brachy

            if isBrachy
                % Brachytherapy: needles through a template instead of beams
                oldNeedle = [];
                if isfield(pln.propStf, 'needle')
                    oldNeedle = pln.propStf.needle;
                end
                pln.propStf.needle.seedDistance = this.parseStringAsNum(get(handles.editGantryAngle, 'String'), false); % [mm]
                pln.propStf.needle.seedsNo      = this.parseStringAsNum(get(handles.editCouchAngle, 'String'), false);
                if ~isfield(pln.propStf, 'template') || ~isstruct(pln.propStf.template) || ~isfield(pln.propStf.template, 'type')
                    pln.propStf.template.type = 'checkerboard';
                end
                % remove external beam geometry which is not understood by the brachy stf generator
                pln.propStf = this.removeFields(pln.propStf, {'gantryAngles', 'couchAngles', 'isoCenter', 'numOfBeams'});
                if ~isequal(pln.propStf.needle, oldNeedle)
                    this.plotPlan = true;
                end
            else
                % remove brachytherapy geometry which is not understood by the external beam stf generators
                pln.propStf = this.removeFields(pln.propStf, {'needle', 'template'});
                pln.propStf.gantryAngles    = this.parseStringAsNum(get(handles.editGantryAngle, 'String'), true); % [°]
                pln.propStf.couchAngles     = this.parseStringAsNum(get(handles.editCouchAngle, 'String'), true); % [°]
            end

            if ~isBrachy && (~isequal(pln.propStf.gantryAngles, oldGantryAngles) || ~isequal(pln.propStf.couchAngles, oldCouchAngles))

                pln.propStf.gantryAngles    = this.parseStringAsNum(get(handles.editGantryAngle, 'String'), true); % [°]
                pln.propStf.couchAngles     = this.parseStringAsNum(get(handles.editCouchAngle, 'String'), true); % [°]

                objectTag = get(hObject, 'Tag'); % Returns empty if hObject is empty, no check required

                if ~isempty(objectTag) && (strcmp(objectTag, 'editGantryAngle') || strcmp(objectTag, 'editCouchAngle'))
                    if numel(this.parseStringAsNum(get(handles.editCouchAngle, 'String'), true)) < numel(this.parseStringAsNum(get(handles.editGantryAngle, 'String'), true)) % Feature: autofill couch angles to single plane by entering a single value
                        couchGantryDifference = numel(this.parseStringAsNum(get(handles.editGantryAngle, 'String'), true)) - numel(this.parseStringAsNum(get(handles.editCouchAngle, 'String'), true));
                        pln.propStf.couchAngles     = [this.parseStringAsNum(get(handles.editCouchAngle, 'String'), true) zeros(1, couchGantryDifference)];
                    elseif  numel(this.parseStringAsNum(get(handles.editCouchAngle, 'String'), true)) > numel(this.parseStringAsNum(get(handles.editGantryAngle, 'String'), true)) % Feature: autofill couch angles to single plane by entering a single value
                        couchGantryDifference = numel(this.parseStringAsNum(get(handles.editCouchAngle, 'String'), true)) - numel(this.parseStringAsNum(get(handles.editGantryAngle, 'String'), true));
                        pln.propStf.couchAngles     = pln.propStf.couchAngles(1:end - couchGantryDifference);
                    end
                end
                this.plotPlan = true;
            end

            if ~isBrachy
                numOfBeams = numel(pln.propStf.gantryAngles);

                isoStr = get(handles.editIsoCenter, 'String');
                if ~isequal(isoStr, 'multiple isoCenter')
                    pln.propStf.isoCenter = this.parseStringAsNum(isoStr, true);
                end
            end

            % switch machines depending on radmode selection
            selectedMachine                     = get(handles.popUpMachine, 'Value');
            popupMachines                       = get(handles.popUpMachine, 'String');
            pln.machine                         = popupMachines{selectedMachine};

            pln.propDoseCalc.doseGrid.resolution.x = this.parseStringAsNum(get(handles.editDoseX, 'String'), false);
            pln.propDoseCalc.doseGrid.resolution.y = this.parseStringAsNum(get(handles.editDoseY, 'String'), false);
            pln.propDoseCalc.doseGrid.resolution.z = this.parseStringAsNum(get(handles.editDoseZ, 'String'), false);

            engines = get(handles.popUpMenuDoseEngine, 'String');
            selectedEngine = get(handles.popUpMenuDoseEngine, 'Value');

            if ~strcmp(engines{selectedEngine}, 'auto')
                pln.propDoseCalc.engine = engines{selectedEngine};
            else
                if isfield(pln.propDoseCalc, 'engine')
                    pln.propDoseCalc = rmfield(pln.propDoseCalc, 'engine');
                end
            end

            pln.numOfFractions  = this.parseStringAsNum(get(handles.editFraction, 'String'), false);

            % Biological model set
            contentQuantityOpt = get(handles.popMenuQuantityOpt, 'String');
            contentBioModel = get(handles.popMenuBioModel, 'String');
            contentMultScen = get(handles.popMenuMultScen, 'String');
            try
                pln.bioModel = contentBioModel{get(handles.popMenuBioModel, 'Value')};
            catch ME
                set(handles.popMenuBioModel, 'Value', find(strcmp(contentBioModel, 'none')));
                pln.bioModel = 'none';
                this.showWarning(ME.message);
            end

            if isBrachy
                % Brachytherapy only supports physical dose & nominal scenario
                ix = find(strcmp(contentQuantityOpt, 'physicalDose'));
                set(handles.popMenuQuantityOpt, 'Value', ix);
                ix = find(strcmp(contentMultScen, 'nomScen'));
                if ~isempty(ix)
                    set(handles.popMenuMultScen, 'Value', ix);
                end
            end

            pln.propOpt.quantityOpt = contentQuantityOpt{get(handles.popMenuQuantityOpt, 'Value')};

            if evalin('base', 'exist(''ct'')')
                ct = evalin('base', 'ct');
                pln.numOfVoxels     = prod(ct.cubeDim);
                pln.voxelDimensions = ct.cubeDim;
                pln.multScen =  matRad_multScen(ct, contentMultScen{get(handles.popMenuMultScen, 'Value')});
            end

            % checkIsoCenter checkbox
            W = evalin('base', 'whos');
            doesPlnExist = ismember('pln', {W(:).name}) && evalin('base', 'exist(''cst'')') && evalin('base', 'exist(''ct'')');
            if isBrachy
                % no isocenter for brachytherapy
                set(handles.editIsoCenter, 'String', '-', 'Enable', 'off');
            elseif get(handles.checkIsoCenter, 'Value') && doesPlnExist
                try

                    if ~isfield(pln.propStf, 'isoCenter')
                        pln.propStf.isoCenter = NaN;
                    end
                    tmpIsoCenter = matRad_getIsoCenter(evalin('base', 'cst'), evalin('base', 'ct'));
                    if ~isequal(tmpIsoCenter, pln.propStf.isoCenter)
                        pln.propStf.isoCenter = ones(numOfBeams, 1) * tmpIsoCenter;
                        % handles.State = 1;
                        % UpdateState(handles);
                    end
                    set(handles.editIsoCenter, 'String', regexprep(num2str((round(tmpIsoCenter * 10)) ./ 10), '\s+', ' '));
                    set(handles.editIsoCenter, 'Enable', 'off');
                    assignin('base', 'pln', pln);
                catch ME
                    this.showWarning('could not set isocenter in pln update! Reason: %s\n', ME.message);
                end
            else
                set(handles.editIsoCenter, 'Enable', 'on');
            end
            contents   = get(handles.popUpMenuSequencer, 'String');
            pln.propSeq.sequencer = contents{get(handles.popUpMenuSequencer, 'Value')};
            pln.propSeq.numLevels = this.parseStringAsNum(get(handles.editSequencingLevel, 'String'), false);
            pln.propOpt.conf3D = logical(get(handles.radiobutton3Dconf, 'Value')) && ~isBrachy;

            if ~isBrachy && evalin('base', 'exist(''cst'')')
                try
                    cst = evalin('base', 'cst');
                    if (sum(strcmp('TARGET', cst(:, 3))) > 0 && get(handles.checkIsoCenter, 'Value')) || ...
                            (sum(strcmp('TARGET', cst(:, 3))) > 0 && ~isfield(pln.propStf, 'isoCenter'))
                        pln.propStf.isoCenter = ones(numOfBeams, 1) * matRad_getIsoCenter(cst, ct);
                        set(handles.checkIsoCenter, 'Value', 1);
                    else
                        if ~strcmp(get(handles.editIsoCenter, 'String'), 'multiple isoCenter')
                            pln.propStf.isoCenter = ones(numOfBeams, 1) * str2num(get(handles.editIsoCenter, 'String'));
                        end
                    end
                catch ME

                    this.showWarning('Could not set isocenter in pln update! Reason: %s\n', ME.message);
                end
            end

            handles.pln = pln;
            assignin('base', 'pln', pln);
            this.handles = handles;
            this.changedWorkspace('pln');
            if this.plotPlan
                evt = matRad_WorkspaceChangedEvent('pln_angles');
                this.changedWorkspace('pln_angles');
                this.plotPlan = false;
            end
        end

    end

    methods (Access = private)

        % Enable/disable functionality in PlnWidget depending on the active
        % Radmode
        function switchEnables(this)
            handles = this.handles;
            hObject = handles.popupRadMode;

            contents      = cellstr(get(hObject, 'String'));
            RadIdentifier = contents{get(hObject, 'Value')};
            contentPopUpQuantityOpt  = get(handles.popMenuQuantityOpt, 'String');
            contentPopUpBioModel = get(handles.popMenuBioModel, 'String');
            switch RadIdentifier
                case 'photons'

                    set(handles.popMenuQuantityOpt, 'Enable', 'on');
                    %                     ix = find(strcmp(contentPopUpQuantityOpt,'physicalDose'));
                    %                     set(handles.popMenuQuantityOpt,'Value',ix);
                    ix = find(strcmp(contentPopUpBioModel, 'none'));
                    set(handles.popMenuBioModel, 'Value', ix);
                    set(handles.popMenuBioModel, 'Enable', 'off');
                    set(handles.btnSetTissue, 'Enable', 'off');

                    set(handles.btnRunSequencing, 'Enable', 'on');
                    set(handles.btnRunDAO, 'Enable', 'on');
                    set(handles.radiobutton3Dconf, 'Enable', 'on');
                    set(handles.txtSequencing, 'Enable', 'on');
                    set(handles.editSequencingLevel, 'Enable', 'on');
                    set(handles.popUpMenuSequencer, 'Enable', 'on');
                    set(handles.txtSequencer, 'Enable', 'on');
                    set(handles.popMenuMultScen, 'Enable', 'on');

                    if ~(get(handles.btnRunSequencing, 'Value') || get(handles.btnRunDAO, 'Value'))

                        set(handles.txtSequencing, 'Enable', 'off');
                        set(handles.editSequencingLevel, 'Enable', 'off');
                        set(handles.popUpMenuSequencer, 'Enable', 'off');
                        set(handles.txtSequencer, 'Enable', 'off');
                    else
                        set(handles.txtSequencing, 'Enable', 'on');
                        set(handles.editSequencingLevel, 'Enable', 'on');
                        set(handles.popUpMenuSequencer, 'Enable', 'on');
                        set(handles.txtSequencer, 'Enable', 'on');
                    end

                case 'protons'
                    set(handles.popMenuQuantityOpt, 'Enable', 'on');
                    set(handles.popMenuBioModel, 'Enable', 'on');
                    set(handles.popMenuMultScen, 'Enable', 'on');
                    set(handles.btnSetTissue, 'Enable', 'on');

                    set(handles.btnRunSequencing, 'Enable', 'off');
                    set(handles.btnRunDAO, 'Enable', 'off');
                    set(handles.radiobutton3Dconf, 'Enable', 'on');
                    set(handles.txtSequencing, 'Enable', 'off');
                    set(handles.editSequencingLevel, 'Enable', 'off');
                    set(handles.popUpMenuSequencer, 'Enable', 'off');
                    set(handles.txtSequencer, 'Enable', 'off');

                case 'carbon'

                    set(handles.popMenuQuantityOpt, 'Enable', 'on');
                    set(handles.popMenuBioModel, 'Enable', 'on');
                    set(handles.btnSetTissue, 'Enable', 'on');
                    set(handles.popMenuMultScen, 'Enable', 'on');

                    set(handles.btnRunSequencing, 'Enable', 'off');
                    set(handles.btnRunDAO, 'Enable', 'off');
                    set(handles.radiobutton3Dconf, 'Enable', 'on');
                    set(handles.txtSequencing, 'Enable', 'off');
                    set(handles.editSequencingLevel, 'Enable', 'off');
                    set(handles.popUpMenuSequencer, 'Enable', 'off');
                    set(handles.txtSequencer, 'Enable', 'off');

                case 'oxygen'

                    set(handles.popMenuQuantityOpt, 'Enable', 'on');
                    set(handles.popMenuBioModel, 'Enable', 'on');
                    set(handles.btnSetTissue, 'Enable', 'on');
                    set(handles.popMenuMultScen, 'Enable', 'on');

                    set(handles.btnRunSequencing, 'Enable', 'off');
                    set(handles.btnRunDAO, 'Enable', 'off');
                    set(handles.radiobutton3Dconf, 'Enable', 'on');
                    set(handles.txtSequencing, 'Enable', 'off');
                    set(handles.editSequencingLevel, 'Enable', 'off');
                    set(handles.popUpMenuSequencer, 'Enable', 'off');
                    set(handles.txtSequencer, 'Enable', 'off');

                case 'brachy'
                    % Brachytherapy: physical dose only, no biological model,
                    % no robustness scenarios, no sequencing / DAO / 3D conformal
                    ix = find(strcmp(contentPopUpQuantityOpt, 'physicalDose'));
                    set(handles.popMenuQuantityOpt, 'Value', ix, 'Enable', 'off');
                    ix = find(strcmp(contentPopUpBioModel, 'none'));
                    if ~isempty(ix)
                        set(handles.popMenuBioModel, 'Value', ix);
                    end
                    set(handles.popMenuBioModel, 'Enable', 'off');
                    set(handles.btnSetTissue, 'Enable', 'off');
                    set(handles.popMenuMultScen, 'Enable', 'off');

                    set(handles.btnRunSequencing, 'Value', 0, 'Enable', 'off');
                    set(handles.btnRunDAO, 'Value', 0, 'Enable', 'off');
                    set(handles.radiobutton3Dconf, 'Value', 0, 'Enable', 'off');
                    set(handles.txtSequencing, 'Enable', 'off');
                    set(handles.editSequencingLevel, 'Enable', 'off');
                    set(handles.popUpMenuSequencer, 'Enable', 'off');
                    set(handles.txtSequencer, 'Enable', 'off');

                    set(handles.editIsoCenter, 'Enable', 'off');
                    set(handles.checkIsoCenter, 'Enable', 'off');
            end

            this.handles = handles;
            this.setBrachyLayout(strcmp(RadIdentifier, 'brachy'));
            handles = this.handles;

            selectedQuantityOpt = get(handles.popMenuQuantityOpt, 'Value');
            if strcmp(contentPopUpQuantityOpt{selectedQuantityOpt}, 'physicalDose')
                set(handles.btnSetTissue, 'Enable', 'off');
            else
                set(handles.btnSetTissue, 'Enable', 'on');
            end

            this.handles = handles;
        end

        function setBrachyLayout(this, isBrachy)
            % Brachytherapy has no beams. The bixel width, gantry angle and
            % couch angle fields are therefore reused for the template grid
            % distance, the seed distance on a needle and the number of
            % seeds per needle. This function switches labels and tooltips.
            handles = this.handles;

            if isBrachy
                txtBixel   = 'template grid in [mm]';
                ttBixel    = sprintf('Brachytherapy: distance between neighbouring needle positions in the template');
                txtGantry  = 'seed distance in [mm]';
                ttGantry   = sprintf('Brachytherapy: distance between neighbouring seeds / holding points on one needle');
                txtCouch   = '# seeds per needle';
                ttCouch    = sprintf('Brachytherapy: number of seeds / holding points per needle');
                ttIso      = sprintf('Brachytherapy: no isocenter needed. The template root is computed from the target volume');
            else
                txtBixel   = 'bixel width in [mm]';
                ttBixel    = sprintf('Photons: Choose width (and height) of quadratic photon bixel (i.e. discrete fluence elements)\nParticles: Choose lateral spot distance');
                txtGantry  = 'Gantry Angle in °';
                ttGantry   = sprintf('Define gantry angles according to the matRad coordinate system\nEvery gantry angle defines a beam and needs a couch angle\nSeparate individual angles by blanks');
                txtCouch   = 'Couch Angle in °';
                ttCouch    = sprintf('Define couch angles according to the matRad coordinate system\nEvery couch angle defines a beam and needs a gantry angle\nSeparate individual angles by blanks');
                ttIso      = sprintf('Choose the isocenter of the treatment plan in voxel coordinates within the ct.cube\nIf Auto. is checked, the isocenter is calculated as the center of gravity of all voxels belonging to structures that have been modeled as target volume in the cst cell');
            end

            set(handles.txtBixelWidth, 'String', txtBixel, 'TooltipString', ttBixel);
            set(handles.editBixelWidth, 'TooltipString', ttBixel);
            set(handles.txtGantryAngle, 'String', txtGantry, 'TooltipString', ttGantry);
            set(handles.editGantryAngle, 'TooltipString', ttGantry);
            set(handles.txtCouchAngle, 'String', txtCouch, 'TooltipString', ttCouch);
            set(handles.editCouchAngle, 'TooltipString', ttCouch);
            set(handles.txtIsoCenter, 'TooltipString', ttIso);
            set(handles.editIsoCenter, 'TooltipString', ttIso);

            this.handles = handles;
        end

        function manageRadModeSpecificDisplay(this)
            handles = this.handles;
            hObject = this.popupRadMode('hObject');

            this.handles = handles;
        end

        %% CALLBACKS
        function popupRadMode_Callback(this, hObject, eventdata)
            handles = this.handles;

            matRad_cfg = MatRad_Config.instance();

            defaultMachines = matRad_cfg.defaults.machine;
            defaultBioModels = matRad_cfg.defaults.bioModel;

            allRadiationModes      = cellstr(get(hObject, 'String'));
            newRadiationMode = allRadiationModes{get(hObject, 'Value')};
            optimizationQuantityPopUpContents  = get(handles.popMenuQuantityOpt, 'String');

            % Now get pln and stop if nothing changed
            try
                pln = evalin('base', 'pln');
                if strcmp(pln.radiationMode, newRadiationMode)
                    % Nothing changed
                    return
                end
            catch
                this.setPlnDefaultValues();
                pln = evalin('base', 'pln');
            end

            if any(strcmp(newRadiationMode, {'protons', 'helium', 'carbon', 'oxygen'}))
                ix = find(strcmp(optimizationQuantityPopUpContents, 'RBExDose'));
                set(handles.popMenuQuantityOpt, 'Value', ix);
            end

            if any(strcmp(newRadiationMode, {'photons', 'VHEE', 'brachy'}))
                ix = find(strcmp(optimizationQuantityPopUpContents, 'physicalDose'));
                set(handles.popMenuQuantityOpt, 'Value', ix);
            end

            % The geometry fields have a different meaning for brachytherapy
            % (template grid / seed distance / seeds per needle), so we reset
            % them to sensible defaults when switching between the two worlds
            wasBrachy = strcmp(pln.radiationMode, 'brachy');
            isBrachy  = strcmp(newRadiationMode, 'brachy');
            if isBrachy && ~wasBrachy
                brachyDefaults = matRad_StfGeneratorBrachy();
                set(handles.editBixelWidth, 'String', num2str(brachyDefaults.bixelWidth));
                set(handles.editGantryAngle, 'String', num2str(brachyDefaults.needle.seedDistance));
                set(handles.editCouchAngle, 'String', num2str(brachyDefaults.needle.seedsNo));
                set(handles.editFraction, 'String', '1');
            elseif wasBrachy && ~isBrachy
                set(handles.editBixelWidth, 'String', num2str(matRad_cfg.defaults.propStf.bixelWidth));
                set(handles.editGantryAngle, 'String', '0');
                set(handles.editCouchAngle, 'String', '0');
                set(handles.editIsoCenter, 'String', '0 0 0');
                set(handles.checkIsoCenter, 'Enable', 'on', 'Value', 1);
                set(handles.popMenuQuantityOpt, 'Enable', 'on');
                set(handles.popMenuMultScen, 'Enable', 'on');
                set(handles.editFraction, 'String', '30');
            end

            pln.radiationMode = newRadiationMode;
            if isfield(defaultMachines, newRadiationMode)
                pln.machine = defaultMachines.(newRadiationMode);
            else
                pln.machine = defaultMachines.fallback;
            end

            % Update machine storages
            this.getMachines();

            % Get the dose engines for the current pln selection
            try
                availableEngines = DoseEngines.matRad_DoseEngineBase.getAvailableEngines(pln);
                set(handles.popUpMenuDoseEngine, 'String', {availableEngines(:).shortName}, 'Value', 1);
                fHandle = str2func([availableEngines(1).className '.providedQuantities']);
                qs = fHandle(this.currentMachine);

                % With the dose engines available, we can now manage biological
                % models
                models = matRad_BiologicalModel.getAvailableModels(newRadiationMode, qs);
                modelNames = {models.model};

                if isfield(defaultBioModels, newRadiationMode)
                    bioModel = defaultBioModels.(newRadiationMode);
                else
                    bioModel = defaultBioModels.fallback;
                end

                bioMenuIx = find(strcmp(modelNames, bioModel));
                if isempty(bioMenuIx)
                    bioMenuIx = 1;
                end

                set(handles.popMenuBioModel, 'String', modelNames, 'Value', bioMenuIx);
            catch ME
                this.showWarning('Dose Engine & Bio Model Update Failed!', ME);
            end

            % new radiation modality is photons -> just keep physicalDose
            try
                AllVarNames = evalin('base', 'who');
                if  ismember('resultGUI', AllVarNames)
                    resultGUI = evalin('base', 'resultGUI');
                    radMode = allRadiationModes(get(hObject, 'Value'));
                    if any(strcmp(radMode, {'photons', 'brachy', 'VHEE'}))
                        if isfield(resultGUI, 'alpha')
                            resultGUI = rmfield(resultGUI, 'alpha');
                        end
                        if isfield(resultGUI, 'beta')
                            resultGUI = rmfield(resultGUI, 'beta');
                        end
                        if isfield(resultGUI, 'RBExDose')
                            resultGUI = rmfield(resultGUI, 'RBExDose');
                        end
                        if isfield(resultGUI, 'RBE')
                            resultGUI = rmfield(resultGUI, 'RBE');
                        end
                        assignin('base', 'resultGUI', resultGUI);
                        % handles = updateIsoDoseLineCache(handles);
                    elseif strcmp(radMode, 'protons')
                        if isfield(resultGUI, 'alpha')
                            resultGUI = rmfield(resultGUI, 'alpha');
                        end
                        if isfield(resultGUI, 'beta')
                            resultGUI = rmfield(resultGUI, 'beta');
                        end
                        if isfield(resultGUI, 'RBE')
                            resultGUI = rmfield(resultGUI, 'RBE');
                        end
                    end
                    assignin('base', 'resultGUI', resultGUI);
                    % handles = updateIsoDoseLineCache(handles);
                end
            catch ME
                this.showWarning("Result Cleanup Failed!", ME);
            end

            this.handles = handles;
            updatePlnInWorkspace(this);

        end

        function editIsocenter_Callback(this, hObject, eventdata)
            handles = this.handles;

            % checkIsoCenter checkbox
            W = evalin('base', 'whos');
            doesPlnExist = ismember('pln', {W(:).name}) && evalin('base', 'exist(''cst'')') && evalin('base', 'exist(''ct'')');
            % evalin pln (if existent) in order to decide whether isoCenter should be calculated
            % automatically
            if doesPlnExist
                pln = evalin('base', 'pln');
            end

            % editIsoCenter textbox
            tmpIsoCenter = str2num(get(handles.editIsoCenter, 'String'));
            numOfBeams = numel(pln.propStf.gantryAngles);

            if length(tmpIsoCenter) == 3
                if sum(any(unique(pln.propStf.isoCenter, 'rows') ~= tmpIsoCenter))
                    pln.propStf.isoCenter = ones(numOfBeams, 1) * tmpIsoCenter;

                end
            else
                handles = showError(this, 'EditIsoCenterCallback: Could not set iso center');
            end
            this.handles = handles;
            updatePlnInWorkspace(this);
            this.changedWorkspace('pln_display');
        end

        function applyCtGrid_callback(this, hObject, eventdata)
            handles = this.handles;

            try
                ct = evalin('base', 'ct');
                resolution = ct.resolution;
                % We use mat2str here because for some reason it prints to
                % the required precision (not like num2str which rounds)
                set(handles.editDoseX, 'String', mat2str(resolution.x));
                set(handles.editDoseY, 'String', mat2str(resolution.y));
                set(handles.editDoseZ, 'String', mat2str(resolution.z));
            catch ME
                this.showWarning('Could not load resolution from CT!');
            end
            this.updatePlnInWorkspace();
        end

        function popUpMenuSequencer_Callback(this, hObject, eventdata)
            handles = this.handles;
            contents      = cellstr(get(hObject, 'String'));
            SeqIdentifier = contents{get(hObject, 'Value')};
            contentPopUp  = get(handles.popUpMenuSequencer, 'String');

            switch SeqIdentifier
                case 'siochi'
                    ix = find(strcmp(contentPopUp, 'siochi'));
                    set(handles.popUpMenuSequencer, 'Value', ix);

                case 'xia'
                    ix = find(strcmp(contentPopUp, 'xia'));
                    set(handles.popUpMenuSequencer, 'Value', ix);
                case 'engel'
                    ix = find(strcmp(contentPopUp, 'engel'));
                    set(handles.popUpMenuSequencer, 'Value', ix);
            end

            pln = evalin('base', 'pln');

            this.handles = handles;
            updatePlnInWorkspace(this);
        end

        function popUpMachine_Callback(this, hObject, eventdata)
            % MOEGLICHER FEHLER WEGEN VALUE WERT!
            handles = this.handles;
            contents = cellstr(get(hObject, 'String'));
            MachineIdentifier = contents{get(hObject, 'Value')};
            % contentPopUp = get(handles.)
            flag = checkRadiationComposition(this);
            if ~flag
                this.showWarning(['No base data available for machine: ' MachineIdentifier '. Selecting default machine.']);
                set(handles.popUpMachine, 'Value', 1);
            end
            this.getMachines();
            pln = evalin('base', 'pln');

            % MOEGLICHEE FEHLER HIER VALUE UND GENERIC WERDEN VERGLICHEN
            if strcmp(contents(get(hObject, 'Value')), 'Generic')
                try
                    AllVarNames = evalin('base', 'who');
                    if  ismember('resultGUI', AllVarNames)
                        resultGUI = evalin('base', 'resultGUI');
                        if isfield(resultGUI, 'alpha')
                            resultGUI = rmfield(resultGUI, 'alpha');
                        end
                        if isfield(resultGUI, 'beta')
                            resultGUI = rmfield(resultGUI, 'beta');
                        end
                        if isfield(resultGUI, 'RBExDose')
                            resultGUI = rmfield(resultGUI, 'RBExDose');
                        end
                        if isfield(resultGUI, 'RBE')
                            resultGUI = rmfield(resultGUI, 'RBE');
                        end
                        assignin('base', 'resultGUI', resultGUI);
                        % handles = updateIsoDoseLineCache(handles);
                    end
                catch
                end
                % MOEGLICHEE FEHLER HIER VALUE UND GENERIC WERDEN VERGLICHEN
            elseif strcmp(contents(get(hObject, 'Value')), 'generic_MCsquare')
                try
                    AllVarNames = evalin('base', 'who');
                    if  ismember('resultGUI', AllVarNames)
                        resultGUI = evalin('base', 'resultGUI');
                        if isfield(resultGUI, 'alpha')
                            resultGUI = rmfield(resultGUI, 'alpha');
                        end
                        if isfield(resultGUI, 'beta')
                            resultGUI = rmfield(resultGUI, 'beta');
                        end
                        if isfield(resultGUI, 'RBE')
                            resultGUI = rmfield(resultGUI, 'RBE');
                        end
                        assignin('base', 'resultGUI', resultGUI);
                        % handles = updateIsoDoseLineCache(handles);
                    end
                catch
                end
            end

            availableEngines = DoseEngines.matRad_DoseEngineBase.getAvailableEngines(pln);
            set(handles.popUpMenuDoseEngine, 'String', {availableEngines(:).shortName});
            engineIx = get(handles.popUpMenuDoseEngine, 'Value');
            if engineIx > numel(availableEngines)
                engineIx = 1;
                set(handles.popUpMenuDoseEngine, 'Value', 1);
            end

            try
                fHandle = str2func([availableEngines(engineIx).className '.providedQuantities']);
                providedQuantities = fHandle(this.currentMachine);
                availableBioModels = matRad_BiologicalModel.getAvailableModels(pln.radiationMode, providedQuantities);
            catch ME
                availableBioModels = matRad_BiologicalModel.getAvailableModels(pln.radiationMode);
            end

            set(handles.popMenuBioModel, 'String', {availableBioModels(:).model});

            this.handles = handles;
            this.updatePlnInWorkspace();
        end

        function btnSetTissue_Callback(this, hObject, eventdata)
            handles = this.handles;

            if evalin('base', 'exist(''cst'')') && evalin('base', 'exist(''pln'')')
                try
                    matRad_cfg = MatRad_Config.instance();
                    % parse variables from base-workspace
                    cst = evalin('base', 'cst');
                    pln = evalin('base', 'pln');

                    fileName = [pln.radiationMode '_' pln.machine];
                    load(fileName);

                    % biological model
                    if isfield(matRad_cfg.defaults.bioModel, pln.radiationMode)
                        defaultModel = matRad_cfg.defaults.bioModel.(pln.radiationMode);
                    else
                        defaultModel = matRad_cfg.defaults.bioModel.fallback;
                    end
                    if ~isfield(pln, 'bioModel')
                        pln.bioModel = defaultModel;
                    end

                    bioModel = matRad_BiologicalModel.validate(pln.bioModel, pln.radiationMode);

                    [availableAlphaX, availableBetaX] = bioModel.getAvailableTissueParameters(pln);

                    if ~isempty(availableAlphaX) && ~isempty(availableBetaX)
                        for i = 1:size(availableAlphaX, 2)
                            CellType{i} = [num2str(availableAlphaX(i)) ' ' num2str(availableBetaX(i))];
                            columnformat = {'char', CellType, 'numeric'};
                        end
                    else
                        columnformat = {'char', 'numeric', 'numeric'};
                    end

                    % fill table data array
                    for i = 1:size(cst, 1)
                        data{i, 1} = cst{i, 2};
                        data{i, 2} = [num2str(cst{i, 5}.alphaX) ' ' num2str(cst{i, 5}.betaX)];
                        data{i, 3} = (cst{i, 5}.alphaX / cst{i, 5}.betaX);
                    end

                    Width  = 400;
                    Height = 300 + 20 * size(data, 1);
                    ScreenSize = get(0, 'ScreenSize');
                    % show "set tissue parameter" window
                    figHandles = get(0, 'Children');
                    if ~isempty(figHandles)
                        IdxHandle = strcmp(get(figHandles, 'Name'), 'Set Tissue Parameters');
                    else
                        IdxHandle = [];
                    end

                    % check if window is already exists
                    if any(IdxHandle)
                        IdxTable = find(strcmp({figHandles(IdxHandle).Children.Type}, 'uitable'));
                        set(figHandles(IdxHandle).Children(IdxTable), 'Data', []);
                        figTissue = figHandles(IdxHandle);
                        % set focus
                        figure(figTissue);
                    else
                        figTissue = figure('Name', 'Set Tissue Parameters', ...
                                           'NumberTitle', 'off', ...
                                           'OuterPosition', [ceil(ScreenSize(3) / 2) 100 Width Height], ...
                                           'Color', matRad_cfg.gui.backgroundColor);
                    end

                    % define the tissue parameter table
                    cNames = {'VOI', 'alphaX betaX', 'alpha beta ratio'};
                    % columnformat = {'char',CellType,'numeric'};

                    % design table colors
                    colorMatrix = repmat(matRad_cfg.gui.elementColor, size(data, 1), 1);
                    ix2 = 2:2:size(data, 1);
                    if ~isempty(ix2)
                        shadeColor = rgb2hsv(matRad_cfg.gui.elementColor);
                        if shadeColor(3) < 0.5
                            shadeColor(3) = shadeColor(3) * 1.5 + 0.1;
                        else
                            shadeColor(3) = shadeColor(3) * 0.5 - 0.1;
                        end

                        colorMatrix(ix2, :) = repmat(hsv2rgb(shadeColor), numel(ix2), 1);
                    end

                    % Create the uitable
                    tissueTable = uitable('Parent', figTissue, ...
                                          'Data', data, ...
                                          'ColumnEditable', [false true false], ...
                                          'ColumnName', cNames, ...
                                          'ColumnFormat', columnformat, ...
                                          'Position', [50 150 10 10], ...
                                          'ForegroundColor', matRad_cfg.gui.textColor, ...
                                          'BackgroundColor', colorMatrix, ...
                                          'RowStriping', 'on');

                    set(tissueTable, 'CellEditCallback', @(hObject, eventdata) tissueTable_CellEditCallback(this, hObject, eventdata));
                    % set width and height
                    currTablePos = get(tissueTable, 'Position');
                    currTableExt = get(tissueTable, 'Extent');
                    currTablePos(3) = currTableExt(3);
                    currTablePos(4) = currTableExt(4);
                    set(tissueTable, 'Position', currTablePos);

                    themeParams = {'BackgroundColor', matRad_cfg.gui.backgroundColor, ...
                                   'ForegroundColor', matRad_cfg.gui.textColor, ...
                                   'FontSize', matRad_cfg.gui.fontSize, ...
                                   'FontName', matRad_cfg.gui.fontName, ...
                                   'FontWeight', matRad_cfg.gui.fontWeight};

                    % define two buttons with callbacks
                    uicontrol('Parent', figTissue, ...
                              'Style', 'pushbutton', ...
                              'String', 'Save&Close', ...
                              'Position', [Width - (0.25 * Width) 0.1 * Height 70 30], ...
                              'Callback', @(hpb, eventdata)SaveTissueParameters(this, hpb, eventdata), ...
                              themeParams{:});

                    uicontrol('Parent', ...
                              figTissue, 'Style', ...
                              'pushbutton', ...
                              'String', 'Cancel&Close', ...
                              'Position', [Width - (0.5 * Width) 0.1 * Height 80 30], ...
                              'Callback', 'close', ...
                              themeParams{:});
                catch ME
                    this.showWarning('Could not set Tissue parameter update! Reason: %s\n', ME.message);
                end
            end
            this.handles = handles;

        end

        function popMenuBioModel_Callback(this, hObject, eventdata)
            handles = this.handles;

            pln = evalin('base', 'pln');
            contentBioModel = get(handles.popMenuBioModel, 'String');
            NewBioModel = contentBioModel(get(handles.popMenuBioModel, 'Value'), :);

            %                 if (strcmp(pln.propOpt.bioOptimization,'LEMIV_effect') && strcmp(NewBioOptimization,'LEMIV_RBExDose')) ||...
            %                         (strcmp(pln.propOpt.bioOptimization,'LEMIV_RBExDose') && strcmp(NewBioOptimization,'LEMIV_effect'))
            %                     % do nothing - re-optimization is still possible
            %                 elseif ((strcmp(pln.propOpt.bioOptimization,'const_RBE') && strcmp(NewBioOptimization,'none')) ||...
            %                         (strcmp(pln.propOpt.bioOptimization,'none') && strcmp(NewBioOptimization,'const_RBE'))) && isequal(pln.radiationMode,'protons')
            %                     % do nothing - re-optimization is still possible
            %                 end
            %
            this.handles = handles;
            updatePlnInWorkspace(this);
        end

        function popMenuMultScen_Callback(this, hObject, eventdata)

            updatePlnInWorkspace(this);
        end

        function popMenuQuantityOpt_Callback(this, hObject, eventdata)
            % Callback for the quantity optimization popup menu.
            updatePlnInWorkspace(this);
        end

        function tissueTable_CellEditCallback(this, hObject, eventdata)
            if eventdata.Indices(2) == 2
                alphaXBetaX = str2num(eventdata.NewData);
                data = get(hObject, 'Data');
                data{eventdata.Indices(1), 3} = alphaXBetaX(1) / alphaXBetaX(2);
                set(hObject, 'Data', data);
            end
        end

        %%      END OF CALLBACKS

        % load Machine File
        function getMachines(this)
            % matRad_cfg = MatRad_Config.instance();
            % search for available machines
            handles = this.handles;
            this.Machines = matRad_getAvailableMachines(this.modalities);

            selectedRadMod = get(handles.popupRadMode, 'Value');
            nMachines = numel(this.Machines(this.modalities{selectedRadMod}));
            selectedMachine = get(handles.popUpMachine, 'Value');

            if get(handles.popUpMachine, 'Value') > nMachines
                selectedMachine = 1;
            end

            set(handles.popUpMachine, 'Value', selectedMachine, 'String', this.Machines(this.modalities{selectedRadMod}));

            availableMachines = this.Machines(this.modalities{selectedRadMod});

            try
                this.currentMachine = matRad_loadMachine(struct('radiationMode', this.modalities{selectedRadMod}, 'machine', availableMachines{selectedMachine}));
            catch ME
                this.currentMachine = [];
            end

            this.handles = handles;
        end

        % Remove a list of fields from a struct if they exist
        function s = removeFields(~, s, fieldList)
            fieldList = fieldList(isfield(s, fieldList));
            if ~isempty(fieldList)
                s = rmfield(s, fieldList);
            end
        end

        % String to num parser for edit fields
        function number = parseStringAsNum(this, stringIn, isVector)
            if isnumeric(stringIn)
                number = stringIn;
            else
                number = str2num(stringIn);
                if isempty(number) || length(number) > 1 && ~isVector
                    this.showWarning(['could not parse all parameters (pln, optimization parameter)']);
                    number = NaN;
                elseif isVector && iscolumn(number)
                    number = number';
                end
            end
        end

        % Check if Machine File is available and correct
        function flag = checkRadiationComposition(this)
            matRad_cfg = MatRad_Config.instance();
            handles = this.handles;

            flag = true;
            contents = cellstr(get(handles.popUpMachine, 'String'));
            Machine = contents{get(handles.popUpMachine, 'Value')};
            contents = cellstr(get(handles.popupRadMode, 'String'));
            radMod = contents{get(handles.popupRadMode, 'Value')};

            FoundFile = ismember(Machine, this.Machines(radMod));

            if ~FoundFile
                this.showWarning(['No base data available for machine: ' Machine '. Selecting default machine.']);
                flag = false;
                %  set(handles.popUpMachine,'Value',1);
            end
            this.handles = handles;
        end

        % Save Tissue Parameters to cst
        function SaveTissueParameters(this, ~, ~)
            cst = evalin('base', 'cst');
            % get handle to uiTable
            figHandles = get(0, 'Children');
            IdxHandle  = find(strcmp(get(figHandles, 'Name'), 'Set Tissue Parameters'));
            % find table in window

            figHandleChildren = get(figHandles(IdxHandle), 'Children');
            IdxTable   = find(strcmp(get(figHandleChildren, 'Type'), 'uitable'));
            uiTable    = figHandleChildren(IdxTable);
            % retrieve data from uitable
            data       = get(uiTable, 'data');

            for i = 1:size(cst, 1)
                for j = 1:size(data, 1)
                    if strcmp(cst{i, 2}, data{j, 1})
                        alphaXBetaX = str2num(data{j, 2});
                        cst{i, 5}.alphaX = alphaXBetaX(1);
                        cst{i, 5}.betaX  = alphaXBetaX(2);
                    end
                end
            end
            assignin('base', 'cst', cst);
            close;
            updatePlnInWorkspace(this);
        end

    end
end
