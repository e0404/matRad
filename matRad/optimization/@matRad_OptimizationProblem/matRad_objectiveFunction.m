function f = matRad_objectiveFunction(optiProb,w,dij,cst)
% matRad IPOPT objective function wrapper
%
% call:
%   f = matRad_objectiveFuncWrapper(optiProb,w,dij,cst)
%
% input:
%   optiProb: matRad optimization problem
%   w:        beamlet/ pencil beam weight vector
%   dij:      matRad dose influence struct
%   cst:      matRad cst struct
%   scenario: index of dij scenario to consider (optional: default 1)
%
% output:
%   f: objective function value
%
% References
%   -
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2016-2026 the matRad development team.
%
% This file is part of the matRad project. It is subject to the license
% terms in the LICENSE file found in the top-level directory of this
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
% of the matRad project, including this file, may be copied, modified,
% propagated, or distributed except according to the terms contained in the
% LICENSE file.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%| pragma Justify(metric, "cyc",
%|                 "grandfathered: pre-existing complexity of the " +
%|                 "robustness and quantity dispatch in this core " +
%|                 "optimization routine; restructuring is out of scope " +
%|                 "for commits that merely touch it");
matRad_cfg = MatRad_Config.instance();

% get current quantities, d.(quantityName){scen}
optiProb.BP.compute(dij,w);
d = optiProb.BP.GetResult();

% get the used scenarios
useScen  = optiProb.BP.scenarios;
scenProb = optiProb.BP.scenarioProb;
useNominalCtScen = optiProb.BP.nominalCtScenarios;

% retrieve matching 4D scenarios
fullScen = cell(ndims(dij.physicalDose),1);
[fullScen{:}] = ind2sub(size(dij.physicalDose),useScen);
contourScen = fullScen{1};

% initialize f
f = 0;

% required for COWC opt
f_COWC = zeros(numel(useScen),1);

% min/max cache for voxel-wise worst case, per quantity
dTmp = struct();

% PROB: the integral variance is added once per structure
isVarianceAdded = false(size(cst,1),1);

% compute objective function for every VOI.
for  i = 1:size(cst,1)
    
    % Only take OAR or target VOI.
    if ~isempty(cst{i,4}{1}) && any(strcmp(cst{i,3},{'OAR','TARGET','EXTERNAL'}))
        
        % loop over the number of constraints for the current VOI
        for j = 1:numel(cst{i,6})
            
            objective = cst{i,6}{j};
            
            % only perform gradient computations for objectiveectives
            if isa(objective,'DoseObjectives.matRad_DoseObjective')
                
                quantityName = optiProb.BP.getEvaluatedQuantityName(objective);
                dQ = d.(quantityName);

                % rescale dose parameters to the optimization quantity if required
                objective = optiProb.BP.getQuantity(quantityName).setBiologicalDosePrescriptions(objective,cst{i,5}.alphaX,cst{i,5}.betaX);

                % retrieve the robustness type
                robustness = objective.robustness;
                
                switch robustness
                    case 'none' % if conventional opt: just sum objectives of nominal dose
                        for s = useNominalCtScen
                            ixScen = useScen(s);
                            ixContour = contourScen(s);
                            d_i = dQ{ixScen}(cst{i,4}{ixContour});
                            f = f + objective.penalty * objective.computeDoseObjectiveFunction(d_i);
                        end

                    case 'STOCH' % if prob opt: sum up expectation value of objectives
                        for s = 1:numel(useScen)
                            ixScen = useScen(s);
                            ixContour = contourScen(s);

                            d_i = dQ{ixScen}(cst{i,4}{ixContour});

                            f   = f + scenProb(s) * objective.penalty*objective.computeDoseObjectiveFunction(d_i);

                        end

                    case 'PROB' % expected dose objective plus integral variance of the structure
                        % expected dose and variance exist once per CT
                        % scenario, or once for all CT scenarios on the
                        % union of the contours (pln.propOpt.prob4D)
                        [probScen,probVoxels] = optiProb.BP.getProbabilisticEvaluation(dij,cst{i,4});
                        for s = 1:numel(probScen)
                            d_i = dQ{probScen(s)}(probVoxels{s});
                            f = f + objective.penalty * objective.computeDoseObjectiveFunction(d_i);
                        end

                        % variance term of every CT scenario, weighted with
                        % the penalty of the first PROB objective
                        if ~isVarianceAdded(i)
                            v = cellfun(@(x) x(i), d.doseVariance(probScen));
                            numOfVoxels = cellfun(@numel, probVoxels);
                            f = f + objective.penalty * sum(v(:) ./ numOfVoxels(:));
                            isVarianceAdded(i) = true;
                        end

                    case 'VWWC'  % voxel-wise worst case - takes minimum dose in TARGET and maximum in OAR
                        contourIx = unique(contourScen);
                        if ~isscalar(contourIx)
                            % voxels need to be tracked through the 4D CT,
                            % not yet implemented
                            matRad_cfg.dispError('4D VWWC optimization is currently not supported');
                        end

                        % prepare min/max dose vector
                        if ~isfield(dTmp,quantityName)
                            dTmp.(quantityName) = [dQ{useScen}];
                        end

                        d_Scen = dTmp.(quantityName)(cst{i,4}{contourIx},:);

                        d_max = max(d_Scen,[],2);
                        d_min = min(d_Scen,[],2);

                        if isequal(cst{i,3},'OAR')
                            d_i = d_max;
                        elseif isequal(cst{i,3},'TARGET')
                            d_i = d_min;
                        end

                        f = f + objective.penalty*objective.computeDoseObjectiveFunction(d_i);

                    case 'VWWC_INV'  %inverse voxel-wise conformitiy - consider the maximum and minimum dose in the target and optimize the dose conformity
                        contourIx = unique(contourScen);
                        if ~isscalar(contourIx)
                            % voxels need to be tracked through the 4D CT,
                            % not yet implemented
                            matRad_cfg.dispWarning('4D inverted VWWC optimization is currently not supported');
                        end

                        % prepare min/max dose vector
                        if ~isfield(dTmp,quantityName)
                            dTmp.(quantityName) = [dQ{useScen}];
                        end

                        d_Scen = dTmp.(quantityName)(cst{i,4}{contourIx},:);
                        d_max = max(d_Scen,[],2);
                        d_min = min(d_Scen,[],2);

                        if isequal(cst{i,3},'OAR')
                            d_i = d_min;
                        elseif isequal(cst{i,3},'TARGET')
                            d_i = d_max;
                        end

                        f = f + objective.penalty*objective.computeDoseObjectiveFunction(d_i);

                    case 'COWC'  % composite worst case consideres ovarall the worst objective function value

                        for s = 1:numel(useScen)
                            ixScen = useScen(s);
                            ixContour = contourScen(s);

                            d_i = dQ{ixScen}(cst{i,4}{ixContour});

                            f_COWC(s) = f_COWC(s) + objective.penalty*objective.computeDoseObjectiveFunction(d_i);
                        end

                    case 'OWC'   % objective-wise worst case considers the worst individual objective function value

                        f_OWC = zeros(numel(useScen),1);
                        
                        for s = 1:numel(useScen)
                            ixScen    = useScen(s);
                            ixContour = contourScen(s);

                            d_i = dQ{ixScen}(cst{i,4}{ixContour});
                            f_OWC(s) = objective.penalty*objective.computeDoseObjectiveFunction(d_i);
                        end

                        % compute the maximum objective function value
                        switch optiProb.useMaxApprox
                            case 'logsumexp'
                                fMax = optiProb.logSumExp(f_OWC);
                            case 'pnorm'
                                fMax = optiProb.pNorm(f_OWC,numel(useScen));
                            case 'none'
                                fMax = max(f_OWC);
                            case 'otherwise'
                                matRad_cfg.dispWarning('Unknown maximum approximation desired. Using ''none'' instead.');
                                fMax = max(f_OWC);
                        end
                        f = f + fMax;
                        
                    otherwise
                        matRad_cfg.dispError('Robustness setting %s not supported!',objective.robustness);

                end  %robustness type                              
            end  % objective check         
        end %objective loop       
    end %empty check    
end %cst structure loop


%Handling the maximum of the composite worst case part
fMax = max(f_COWC(:));
if fMax > 0
    switch optiProb.useMaxApprox
        case 'logsumexp'
            fMax = optiProb.logSumExp(f_COWC);
        case 'pnorm'
            fMax = optiProb.pNorm(f_COWC,numel(useScen));
        case 'none'
            fMax = max(f_COWC);
        case 'otherwise'
            matRad_cfg.dispWarning('Unknown maximum approximation desired. Using ''none'' instead.');
            fMax = max(f_COWC);
    end
end
%Sum up max of composite worst case part
f = f + fMax;

% Objectives acting on the fluence itself. They do not pass through the
% backprojection, so they are simply added on top of the dose objectives.
for i = 1:numel(optiProb.fluenceObjectives)
    fluenceObjective = optiProb.fluenceObjectives{i};
    f = f + fluenceObjective.penalty * fluenceObjective.computeFluenceObjectiveFunction(w);
end
