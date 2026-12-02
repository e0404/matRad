function [dij] = matRad_calculateProbabilisticQuantities(dij,cst,pln,mode4D,fNames)
% matRad helper function to compute probabilistic quantities, i.e. expected
%   dose influence and variance omega matrices for probabilistic
%   optimization
%
% call:
%   dij = matRad_calculateProbabilisticQuantities(dij,cst,pln)
%   dij = matRad_calculateProbabilisticQuantities(dij,cst,pln,mode4D)
%   dij = matRad_calculateProbabilisticQuantities(dij,cst,pln,mode4D,fNames)
%
% input:
%   dij:        matRad dij struct
%   cst:        matRad cst struct (in dose grid resolution)
%   pln:        matRad pln struct
%   mode4D:     (Optional) Handling of 4D phases (CT scenarios):
%               - 'phase' : create statistics per CT scenario over its
%                           setup / range error scenarios (default)
%               - 'all'   : one statistic over the scenarios of all CT
%                           scenarios, stored at index 1. The Omega
%                           matrices use the union of the VOI voxels over
%                           all CT scenarios
%   fNames:     (Optional) cell array of dij fields to compute E[.] and
%               Omega[.] for. Default: {'physicalDose'}, or
%               {'mAlphaDose','mSqrtBetaDose'} for biological optimization
%
% output:
%   dij:        dij with added probabilistic quantities, i.e. for each field
%               <f> in fNames the expected influence <f>Exp{ct} and per VOI the
%               integral covariance <f>Omega{voi,ct} = sum_s p_s D_s'D_s - E'E
%               (restricted to the VOI voxels, see mode4D), with p_s the probability of
%               scenario s given CT scenario ct ('phase') or the scenario
%               probability normalized over all scenarios ('all')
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

matRad_cfg = MatRad_Config.instance();

if nargin < 4 || isempty(mode4D)
    mode4D = 'phase';
elseif ~any(strcmpi(mode4D,{'phase','all'}))
    matRad_cfg.dispError('4D calculation mode %s unknown, allowed is only ''phase'' or ''all''',mode4D);
end
    

matRad_cfg.dispInfo('Calculating probabilistic quantities E[D] & Omega[D] ...\n');

if nargin < 5 || isempty(fNames)
    if ~pln.bioModel.bioOpt
        fNames = {'physicalDose'};
    else
        fNames = {'mAlphaDose','mSqrtBetaDose'};
    end
end

% create placeholders for expected influence matrices

voiIx = [];
for i = 1:size(cst,1)
    if ~isempty(cst{i,6})
        voiIx = [voiIx i];
    end
end

% Full scenario indices in the order of the scenario numbers, so that they
% match pln.multScen.scenProb and pln.multScen.linearMask
scens = pln.multScen.scenNum2scenIx();
scenProb = pln.multScen.scenProb;

%Create structures
for i = 1:numel(fNames)
    matRad_cfg.dispInfo('\tE[D] & Omega[D] for ''%s'':\n',fNames{1,i});
    if strcmpi(mode4D,'phase')
        % expected quantities are indexed with the CT scenario id
        numOfCtIx = size(pln.multScen.scenMask,1);
        ctIxMap = pln.multScen.linearMask(:,1);
    else
        numOfCtIx = 1;
        ctIxMap = ones(numel(scens),1);
    end
    usedCtIx = unique(ctIxMap)';

    % scenario probabilities conditional on the CT scenario (scenProb is the
    % joint probability of CT scenario and setup / range error), so that
    % <f>Exp{ct} is the expected influence given CT scenario ct
    ctProb = zeros(numOfCtIx,1);
    for s = 1:numel(scens)
        ctProb(ctIxMap(s)) = ctProb(ctIxMap(s)) + scenProb(s);
    end
    condScenProb = scenProb(:) ./ ctProb(ctIxMap(:));

    % VOI voxels of the Omega matrices: the contour of the CT scenario
    % ('phase') or the union of the contours of all CT scenarios ('all')
    voiVoxels = matRad_getProbabilisticVoiVoxels(cst,voiIx,usedCtIx,mode4D);

    dij.([fNames{1,i} 'Exp']) = cell(1,numOfCtIx);
    dij.([fNames{1,i} 'Exp'])(usedCtIx) = {spalloc(dij.doseGrid.numOfVoxels,dij.totalNumOfBixels,1)};
    dij.([fNames{1,i} 'Omega']) = cell(size(cst,1),numOfCtIx);
    [dij.([fNames{1,i} 'Omega']){voiIx,usedCtIx}] = deal(zeros(dij.totalNumOfBixels));

    %Now loop over the scenarios

    for s = 1:numel(scens)
        matRad_cfg.dispInfo('\t\tScenario %d/%d...',s,numel(scens));
        ctIx = ctIxMap(s);
        scenIx = scens(s);

        %Add up Expected value
        dij.([fNames{1,i} 'Exp']){ctIx} = dij.([fNames{1,i} 'Exp']){ctIx} + dij.([fNames{1,i}]){scenIx} .* condScenProb(s);

        %Add up the second moment E[D'D] of the VOI
         for v = voiIx
             dVoi = dij.(fNames{1,i}){scenIx}(voiVoxels{v,ctIx},:);
             dij.([fNames{1,i} 'Omega']){v,ctIx} = dij.([fNames{1,i} 'Omega']){v,ctIx} + condScenProb(s) * (dVoi' * dVoi);
         end
         matRad_cfg.dispInfo('Done!\n');
    end
    matRad_cfg.dispInfo('\tFinalizing Omega...');
    %Finalize Omega matrices
    for ctIx = usedCtIx
        for v = voiIx
            expVoi = dij.([fNames{1,i} 'Exp']){ctIx}(voiVoxels{v,ctIx},:);
            dij.([fNames{1,i} 'Omega']){v,ctIx} = dij.([fNames{1,i} 'Omega']){v,ctIx} - (expVoi' * expVoi);
        end
    end
    matRad_cfg.dispInfo('\tDone!\n');
end

end

function voiVoxels = matRad_getProbabilisticVoiVoxels(cst,voiIx,usedCtIx,mode4D)
% voxels of each VOI per index of the expected quantities: the contour on
% the CT scenario ('phase') or the union of the contours on all CT
% scenarios ('all', single index 1)
voiVoxels = cell(size(cst,1),max(usedCtIx));
for v = voiIx
    if strcmpi(mode4D,'all')
        voiVoxels{v,1} = unique(vertcat(cst{v,4}{:}));
    else
        voiVoxels(v,usedCtIx) = cst{v,4}(usedCtIx);
    end
end

end
