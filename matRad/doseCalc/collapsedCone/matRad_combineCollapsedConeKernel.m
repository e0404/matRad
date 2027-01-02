function [poly, spectrumInfo] = matRad_combineCollapsedConeKernel(edkDatabase, spectrum)
% matRad_combineCollapsedConeKernel combines the monoenergetic energy
% deposition kernels of a kernel database into a polyenergetic kernel for a
% photon energy spectrum
%
% Each spectral bin contributes with its fraction of the TERMA in water,
% fluence * E * mu/rho(E). The weight of a bin is distributed linearly to
% the two neighboring kernel energies of the database; bins outside the
% energy range of the database use the kernel of the closest energy, and
% their TERMA fraction is reported.
%
% call:
%   [poly, spectrumInfo] = matRad_combineCollapsedConeKernel(edkDatabase, spectrum)
%
% input:
%   edkDatabase:    kernel database struct (see
%                   matRad_getCollapsedConeKernel) with the fields kernels
%                   (struct array with energy [MeV], angleEdges [deg],
%                   radiusEdges [mm], primary and scatter energy fractions
%                   per cone and shell in single or double precision) and
%                   attenuation (energy [MeV] and
%                   muRho [cm^2/g] of water)
%   spectrum:       struct with the bin centers energy [MeV] and the
%                   relative photon fluence per bin
%
% output:
%   poly:           polyenergetic kernel per unit TERMA with the fields
%                   energy (mean energy [MeV]), angleEdges, radiusEdges,
%                   total, primary and scatter
%   spectrumInfo:   struct with the normalized spectrum (energy, fluence),
%                   the attenuation coefficients muRho, the normalized
%                   TERMA weights of the bins (termaWeight), the kernel
%                   energies, their weights and their energy fractions in
%                   the primary and scatter part (kernelEnergies,
%                   kernelWeights, kernelEnergyFractions with two rows),
%                   and the TERMA fractions below and above
%                   the energy range of the database (termaBelowRange,
%                   termaAboveRange)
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

matRad_cfg = MatRad_Config.instance();

[energy, fluence] = matRad_validateSpectrum(spectrum);

kernels = edkDatabase.kernels;
[kernelEnergies, order] = sort([kernels.energy]);
kernels = kernels(order);
for i = 2:numel(kernels)
    if ~isequal(kernels(i).angleEdges, kernels(1).angleEdges) || ~isequal(kernels(i).radiusEdges, kernels(1).radiusEdges)
        matRad_cfg.dispError('All kernels of the database must share the same geometry.');
    end
end

att = edkDatabase.attenuation;
muRho = exp(interp1(log(att.energy(:)'), log(att.muRho(:)'), log(energy), 'linear', 'extrap'));
termaWeight = fluence .* energy .* muRho;
termaWeight = termaWeight / sum(termaWeight);

kernelWeights = zeros(1, numel(kernels));
eClamped = min(max(energy, kernelEnergies(1)), kernelEnergies(end));
for j = 1:numel(eClamped)
    iHigh = find(kernelEnergies >= eClamped(j), 1, 'first');
    if kernelEnergies(iHigh) == eClamped(j)
        kernelWeights(iHigh) = kernelWeights(iHigh) + termaWeight(j);
    else
        iLow = iHigh - 1;
        f = (eClamped(j) - kernelEnergies(iLow)) / (kernelEnergies(iHigh) - kernelEnergies(iLow));
        kernelWeights(iLow) = kernelWeights(iLow) + (1 - f) * termaWeight(j);
        kernelWeights(iHigh) = kernelWeights(iHigh) + f * termaWeight(j);
    end
end

spectrumInfo = struct();
spectrumInfo.energy = energy;
spectrumInfo.fluence = fluence;
spectrumInfo.muRho = muRho;
spectrumInfo.termaWeight = termaWeight;
spectrumInfo.kernelEnergies = kernelEnergies;
spectrumInfo.kernelWeights = kernelWeights;
spectrumInfo.kernelEnergyFractions = [reshape(arrayfun(@(k) sum(double(k.primary(:))), kernels), 1, []); ...
                                      reshape(arrayfun(@(k) sum(double(k.scatter(:))), kernels), 1, [])];
spectrumInfo.termaBelowRange = sum(termaWeight(energy < kernelEnergies(1)));
spectrumInfo.termaAboveRange = sum(termaWeight(energy > kernelEnergies(end)));

poly = struct();
poly.energy = sum(kernelWeights .* kernelEnergies);
poly.angleEdges = kernels(1).angleEdges;
poly.radiusEdges = kernels(1).radiusEdges;
comps = {'primary', 'scatter'};
for c = 1:numel(comps)
    val = zeros(size(kernels(1).primary));
    for i = 1:numel(kernels)
        val = val + kernelWeights(i) * double(kernels(i).(comps{c}));
    end
    poly.(comps{c}) = val;
end
poly.total = poly.primary + poly.scatter;

end

function [energy, fluence] = matRad_validateSpectrum(spectrum)
% Checks the spectrum and returns its energies and normalized fluence as
% row vectors
matRad_cfg = MatRad_Config.instance();
if ~isstruct(spectrum) || ~all(isfield(spectrum, {'energy', 'fluence'}))
    matRad_cfg.dispError('The energy spectrum must be a struct with the fields energy and fluence.');
end
energy = double(spectrum.energy(:)');
fluence = double(spectrum.fluence(:)');
if isempty(energy) || numel(energy) ~= numel(fluence) || any(~isfinite(energy) | energy <= 0) || ...
        any(~isfinite(fluence) | fluence < 0) || sum(fluence) <= 0
    matRad_cfg.dispError(['The energy spectrum needs positive bin energies and non-negative fluences of the same length ' ...
                          'with a positive sum.']);
end
fluence = fluence / sum(fluence);
end
