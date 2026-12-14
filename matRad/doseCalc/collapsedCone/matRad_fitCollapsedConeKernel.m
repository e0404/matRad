function kernel = matRad_fitCollapsedConeKernel(edk, numPolarAngles, varargin)
% matRad_fitCollapsedConeKernel collapses a conical energy deposition kernel
% into polar bins and fits a sum of exponentials per component
%
% For each polar bin the energy fraction deposited per unit radial distance
% r (mm of water) is modeled as dE/dr = A a exp(-a r) + sum_k B_k b_k exp(-b_k r),
% where (A,a) describe the primary and (B_k,b_k) the scatter component with
% numScatterExponentials terms. A and sum_k B_k are the primary and scatter
% energy fractions of the bin found in the Monte Carlo data (no
% renormalization, escaping energy stays missing). The attenuation
% coefficients and the split of the scatter energy between its terms are
% fitted to the normalized cumulative radial energy distribution of each
% component, for the scatter optionally only up to scatterMaxRadius.
%
% call:
%   kernel = matRad_fitCollapsedConeKernel(edk, numPolarAngles)
%   kernel = matRad_fitCollapsedConeKernel(edk, numPolarAngles, minRadius)
%   kernel = matRad_fitCollapsedConeKernel(edk, numPolarAngles, minRadius, numScatterExponentials)
%   kernel = matRad_fitCollapsedConeKernel(edk, numPolarAngles, minRadius, numScatterExponentials, scatterMaxRadius)
%
% input:
%   edk:                    conical kernel struct with fields angleEdges
%                           [deg], radiusEdges [mm], primary and scatter
%                           (nCones x nShells)
%   numPolarAngles:         number of polar bins, a positive integer that
%                           divides the number of cones
%   minRadius:              (optional) smallest radius [mm] included in the
%                           fit and in the residuals, finite and
%                           non-negative. Default: 0
%   numScatterExponentials: (optional) number of exponential terms of the
%                           scatter component (1 or 2). Default: 1
%   scatterMaxRadius:       (optional) largest radius [mm] included in the
%                           fit of the scatter component, not smaller than
%                           minRadius. Default: Inf
%
% Empty optional inputs take their default.
% The fit range of each component has to contain at least as many kernel
% shells (by their outer radius) as the fit has free parameters: one for a
% single exponential and three for two exponentials.
%
% output:
%   kernel:         struct with the fit settings numPolarAngles, minRadius,
%                   numScatterExponentials and scatterMaxRadius, the polar bin
%                   edges polarEdges and solid angle bisectors polarAngles
%                   [deg], the primary weight and attenuation coefficient A and
%                   a (1 x nBins, 1/mm of water), the scatter weights and
%                   attenuation coefficients B and b (nTerms x nBins), and the
%                   struct residual with, per bin, the maximum absolute error
%                   of the normalized cumulative energy for r >= minRadius
%                   (primaryCum, scatterCum), r <= 10 mm (primaryCumNear,
%                   scatterCumNear) and r >= 100 mm (primaryCumFar,
%                   scatterCumFar), and the negative fraction of the modeled
%                   energy beyond the kernel range (primaryEnergy,
%                   scatterEnergy)
%
% References
%   [1] Ahnesjo, Med. Phys. 16, 577 (1989)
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

p = inputParser();
p.FunctionName = 'matRad_fitCollapsedConeKernel';
addRequired(p, 'edk', @isstruct);
addRequired(p, 'numPolarAngles', @matRad_isPositiveInteger);
addOptional(p, 'minRadius', [], @matRad_isEmptyOrFiniteNonNegative);
addOptional(p, 'numScatterExponentials', [], @matRad_isEmptyOrOneOrTwo);
addOptional(p, 'scatterMaxRadius', [], @matRad_isEmptyOrNonNegative);
parse(p, edk, numPolarAngles, varargin{:});

minRadius = matRad_valueOrDefault(p.Results.minRadius, 0);
numScatterExponentials = matRad_valueOrDefault(p.Results.numScatterExponentials, 1);
scatterMaxRadius = matRad_valueOrDefault(p.Results.scatterMaxRadius, Inf);
matRad_validateFitSettings(edk, numPolarAngles, minRadius, numScatterExponentials, scatterMaxRadius);

nCones = size(edk.primary, 1);
conesPerBin = nCones / numPolarAngles;

kernel = struct();
kernel.numPolarAngles = numPolarAngles;
kernel.minRadius = minRadius;
kernel.numScatterExponentials = numScatterExponentials;
kernel.scatterMaxRadius = scatterMaxRadius;
kernel.polarEdges = edk.angleEdges(1:conesPerBin:end);
cosEdges = cosd(kernel.polarEdges);
kernel.polarAngles = acosd(0.5 * (cosEdges(1:end - 1) + cosEdges(2:end)));

rOuter = edk.radiusEdges(2:end);
comps = {'primary', 'scatter'};
numTerms = [1 numScatterExponentials];
maxRadius = [Inf scatterMaxRadius];
inFit = rOuter >= minRadius;
masks = {inFit, inFit & rOuter <= 10, inFit & rOuter >= 100};
suffix = {'Cum', 'CumNear', 'CumFar'};

for c = 1:2
    val = edk.(comps{c});
    weight = zeros(numTerms(c), numPolarAngles);
    att = ones(numTerms(c), numPolarAngles);
    err = zeros(3, numPolarAngles);
    tail = zeros(1, numPolarAngles);
    for p = 1:numPolarAngles
        rows = (p - 1) * conesPerBin + (1:conesPerBin);
        y = sum(val(rows, :), 1);
        energy = sum(y);
        if energy <= 0
            continue
        end
        cumData = cumsum(y) / energy;
        sel = inFit & rOuter <= maxRadius(c);
        [frac, att(:, p)] = matRad_fitCumulativeExponentials(rOuter(sel), cumData(sel), numTerms(c));
        weight(:, p) = energy * frac;
        model = 1 - frac' * exp(-att(:, p) * rOuter);
        for m = 1:3
            if any(masks{m})
                err(m, p) = max(abs(model(masks{m}) - cumData(masks{m})));
            end
        end
        tail(p) = -frac' * exp(-att(:, p) * rOuter(end));
    end
    if c == 1
        kernel.A = weight;
        kernel.a = att;
    else
        kernel.B = weight;
        kernel.b = att;
    end
    for m = 1:3
        kernel.residual.([comps{c} suffix{m}]) = err(m, :);
    end
    kernel.residual.([comps{c} 'Energy']) = tail;
end

end

function value = matRad_valueOrDefault(value, default)
if isempty(value)
    value = default;
end
end

% validation functions of the inputParser (named, so that its messages say what is expected)
function valid = matRad_isRealScalar(v)
valid = isnumeric(v) && isscalar(v) && isreal(v) && ~isnan(v);
end

function valid = matRad_isPositiveInteger(v)
valid = matRad_isRealScalar(v) && isfinite(v) && v >= 1 && v == fix(v);
end

function valid = matRad_isEmptyOrFiniteNonNegative(v)
valid = isempty(v) || (matRad_isRealScalar(v) && isfinite(v) && v >= 0);
end

function valid = matRad_isEmptyOrOneOrTwo(v)
valid = isempty(v) || (matRad_isRealScalar(v) && any(v == [1 2]));
end

function valid = matRad_isEmptyOrNonNegative(v)
valid = isempty(v) || (matRad_isRealScalar(v) && v >= 0);
end

function matRad_validateFitSettings(edk, numPolarAngles, minRadius, numScatterExponentials, scatterMaxRadius)
% Checks the settings against each other and the kernel (the single
% inputs are validated by the inputParser): the polar bins have to divide
% the cones, and every component needs enough kernel shells in its fit
% range for the number of free parameters of its fit.
matRad_cfg = MatRad_Config.instance();

nCones = size(edk.primary, 1);
if mod(nCones, numPolarAngles) ~= 0
    matRad_cfg.dispError('Number of polar angles (%d) must divide the number of kernel cones (%d).', numPolarAngles, nCones);
end
if scatterMaxRadius < minRadius
    matRad_cfg.dispError('The maximum scatter fit radius (%g mm) must not be smaller than the minimum fit radius (%g mm).', ...
                         scatterMaxRadius, minRadius);
end

rOuter = edk.radiusEdges(2:end);
comps = {'primary', 'scatter'};
numTerms = [1 numScatterExponentials];
maxRadius = [Inf scatterMaxRadius];
for c = 1:2
    numShells = nnz(rOuter >= minRadius & rOuter <= maxRadius(c));
    numParams = 2 * numTerms(c) - 1;
    if numShells < numParams
        matRad_cfg.dispError('The %s fit needs at least %d kernel shells between %g and %g mm, but there are %d.', ...
                             comps{c}, numParams, minRadius, maxRadius(c), numShells);
    end
end
end

function [frac, att] = matRad_fitCumulativeExponentials(r, cumData, numTerms)
r = r(:)';
cumData = cumData(:)';
if numTerms == 1
    cost = @(logAtt) sum((1 - exp(-exp(logAtt) * r) - cumData).^2);
    logGrid = linspace(log(1e-5), log(20), 300);
    [~, iBest] = min(arrayfun(cost, logGrid));
    lo = logGrid(max(iBest - 1, 1));
    hi = logGrid(min(iBest + 1, numel(logGrid)));
    att = exp(fminbnd(cost, lo, hi, optimset('TolX', 1e-10, 'Display', 'off')));
    frac = 1;
    return
end

logGrid = linspace(log(1e-5), log(20), 80);
bestCost = Inf;
bestLog = [0 0];
for i = 1:numel(logGrid)
    for j = 1:i - 1
        c = matRad_twoTermCost(logGrid([i j]), r, cumData);
        if c < bestCost
            bestCost = c;
            bestLog = logGrid([i j]);
        end
    end
end
logAtt = fminsearch(@(la) matRad_twoTermCost(la, r, cumData), bestLog, ...
                    optimset('TolX', 1e-10, 'TolFun', 1e-14, 'MaxFunEvals', 4000, 'MaxIter', 4000, 'Display', 'off'));
[~, f1] = matRad_twoTermCost(logAtt, r, cumData);
att = exp(logAtt(:));
frac = [f1; 1 - f1];
[att, order] = sort(att, 'descend');
frac = frac(order);
end

function [cost, f1] = matRad_twoTermCost(logAtt, r, cumData)
e1 = exp(-exp(logAtt(1)) * r);
e2 = exp(-exp(logAtt(2)) * r);
target = 1 - cumData - e2;
basis = e1 - e2;
f1 = sum(target .* basis) / max(sum(basis.^2), realmin);
f1 = min(max(f1, 0), 1);
cost = sum((f1 * e1 + (1 - f1) * e2 - (1 - cumData)).^2);
end
