function kernel = matRad_fitCollapsedConeKernel(edk, settings)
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
% component, for the scatter optionally only up to scatterFitRadius.
%
% call:
%   kernel = matRad_fitCollapsedConeKernel(edk, settings)
%
% input:
%   edk:        conical kernel struct with fields angleEdges [deg],
%               radiusEdges [mm], primary and scatter (nCones x nShells)
%   settings:   struct with the fit settings
%                 numPolarAngles          number of polar bins, a positive
%                                         integer not larger than the number
%                                         of cones, with uniform bins a
%                                         divisor of it (required)
%                 polarBins               'uniform' (same number of cones in
%                                         all bins) or 'energy' (about the
%                                         same deposited energy in all bins,
%                                         but at most 45 degrees, or 180
%                                         degrees / numPolarAngles, wide [2]:
%                                         narrow bins in forward direction,
%                                         where most of the energy goes).
%                                         Default: 'uniform'
%                 minRadius               smallest radius [mm] included in
%                                         the fit and in the residuals.
%                                         Default: 0
%                 numScatterExponentials  number of exponential terms of
%                                         the scatter component (1 or 2).
%                                         Default: 1
%                 scatterFitRadius        largest radius [mm] included in
%                                         the fit of the scatter component,
%                                         not smaller than minRadius.
%                                         Default: Inf
%
% Missing or empty fields take their default. The fit range of each
% component has to contain at least as many kernel shells (by their outer
% radius) as the fit has free parameters: one for a single exponential and
% three for two exponentials.
%
% output:
%   kernel:         struct with the fit settings numPolarAngles, polarBins,
%                   minRadius, numScatterExponentials and scatterFitRadius, the polar bin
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
%   [2] Jacques et al., Med. Phys. 38, 294 (2011), section II.D.3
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

settings = matRad_validateFitSettings(edk, settings);
numPolarAngles = settings.numPolarAngles;
minRadius = settings.minRadius;
numScatterExponentials = settings.numScatterExponentials;
scatterFitRadius = settings.scatterFitRadius;

binStart = matRad_getPolarBins(edk, settings);

kernel = struct();
kernel.numPolarAngles = numPolarAngles;
kernel.polarBins = settings.polarBins;
kernel.minRadius = minRadius;
kernel.numScatterExponentials = numScatterExponentials;
kernel.scatterFitRadius = scatterFitRadius;
kernel.polarEdges = edk.angleEdges(binStart);
cosEdges = cosd(kernel.polarEdges);
kernel.polarAngles = acosd(0.5 * (cosEdges(1:end - 1) + cosEdges(2:end)));

rOuter = edk.radiusEdges(2:end);
comps = {'primary', 'scatter'};
numTerms = [1 numScatterExponentials];
maxRadius = [Inf scatterFitRadius];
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
        rows = binStart(p):binStart(p + 1) - 1;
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

function binStart = matRad_getPolarBins(edk, settings)
% Returns the first cone of each polar bin and the number of cones + 1, i.e.
% the indices of the bin edges in edk.angleEdges
nCones = size(edk.primary, 1);
numBins = settings.numPolarAngles;
if strcmp(settings.polarBins, 'uniform')
    binStart = 1:nCones / numBins:nCones + 1;
    return
end

% collect the cones from the backward to the forward direction until a bin
% has its share of the remaining energy or its largest width
edges = edk.angleEdges;
maxWidth = max(45, 180 / numBins) * (1 + 1e-9);
coneEnergy = sum(edk.primary + edk.scatter, 2);
binStart = [ones(1, numBins) nCones + 1];
for p = numBins:-1:2
    last = binStart(p + 1) - 1;
    share = sum(coneEnergy(1:last)) / p;
    first = last;
    while first > p && edges(last + 1) - edges(first - 1) <= maxWidth && ...
            (sum(coneEnergy(first:last)) < share || edges(first) > (p - 1) * maxWidth)
        first = first - 1;
    end
    binStart(p) = first;
end
end

function settings = matRad_validateFitSettings(edk, settings)
% Completes the settings with the defaults and checks them against each
% other and the kernel: uniform polar bins have to divide the cones, and every
% component needs enough kernel shells in its fit range for the number of
% free parameters of its fit.
matRad_cfg = MatRad_Config.instance();

defaults = struct('numPolarAngles', [], 'polarBins', 'uniform', 'minRadius', 0, 'numScatterExponentials', 1, 'scatterFitRadius', Inf);
if ~isstruct(settings) || ~isscalar(settings)
    matRad_cfg.dispError('The fit settings must be a struct.');
end
unknown = setdiff(fieldnames(settings), fieldnames(defaults));
if ~isempty(unknown)
    matRad_cfg.dispWarning('Ignoring unknown collapsed cone fit settings: %s.', strjoin(unknown', ', '));
end
names = fieldnames(defaults);
for i = 1:numel(names)
    if ~isfield(settings, names{i}) || isempty(settings.(names{i}))
        settings.(names{i}) = defaults.(names{i});
    end
end

nCones = size(edk.primary, 1);
n = settings.numPolarAngles;
if ~ischar(settings.polarBins) || ~any(strcmp(settings.polarBins, {'uniform', 'energy'}))
    matRad_cfg.dispError('polarBins must be ''uniform'' or ''energy''.');
end
if ~(isscalar(n) && n >= 1 && n <= nCones && n == fix(n))
    matRad_cfg.dispError('numPolarAngles must be a positive integer not larger than the %d kernel cones.', nCones);
elseif strcmp(settings.polarBins, 'uniform') && mod(nCones, n) ~= 0
    matRad_cfg.dispError('numPolarAngles must divide the %d kernel cones for uniform polarBins.', nCones);
end
if ~(isscalar(settings.minRadius) && settings.minRadius >= 0 && isfinite(settings.minRadius))
    matRad_cfg.dispError('minRadius must be a finite, non-negative scalar.');
end
if ~(isscalar(settings.numScatterExponentials) && any(settings.numScatterExponentials == [1 2]))
    matRad_cfg.dispError('numScatterExponentials must be 1 or 2.');
end
if ~(isscalar(settings.scatterFitRadius) && settings.scatterFitRadius >= settings.minRadius)
    matRad_cfg.dispError('scatterFitRadius must be a scalar not smaller than minRadius (%g mm).', settings.minRadius);
end

rOuter = edk.radiusEdges(2:end);
comps = {'primary', 'scatter'};
numTerms = [1 settings.numScatterExponentials];
maxRadius = [Inf settings.scatterFitRadius];
for c = 1:2
    numShells = nnz(rOuter >= settings.minRadius & rOuter <= maxRadius(c));
    numParams = 2 * numTerms(c) - 1;
    if numShells < numParams
        matRad_cfg.dispError('The %s fit needs at least %d kernel shells between %g and %g mm, but there are %d.', ...
                             comps{c}, numParams, settings.minRadius, maxRadius(c), numShells);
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
