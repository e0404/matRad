function terma = matRad_calcCollapsedConeTerma(spectrum, depths, spectrumInfo)
% matRad_calcCollapsedConeTerma calculates the TERMA of a photon spectrum
% in water, split into the energy that the primary and the scatter part of
% the collapsed cone kernel deposit
%
% The energy is split for every spectral bin with the energy fractions of
% the monoenergetic kernels of the kernel database (linearly interpolated
% in energy, the closest kernel outside of the energy range of the
% database). The energy that the kernels do not contain, since it is
% deposited beyond their largest radius, is missing in both parts. Each part is
% convolved with its part of the polyenergetic kernel, as with the collision
% kerma and the rest of the TERMA in Hoban (1995): a hardened beam deposits
% a larger fraction of its energy in the primary part than the spectrum of
% the kernel.
%
% call:
%   terma = matRad_calcCollapsedConeTerma(spectrum, depths, spectrumInfo)
%
% input:
%   spectrum:       struct with the bin centers energy [MeV] and the
%                   relative photon fluence per bin in front of the water
%   depths:         depths [mm] in water
%   spectrumInfo:   struct with the energies kernelEnergies [MeV] of the
%                   monoenergetic kernels and their energy fractions in the
%                   primary and scatter part kernelEnergyFractions, see
%                   matRad_combineCollapsedConeKernel
%
% output:
%   terma:          numel(depths) x 2 matrix with the TERMA per photon
%                   [MeV/mm] deposited in the primary and scatter part
%
% References
%   [1] Hoban, Med. Phys. 22, 2035 (1995)
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2027 the matRad development team.
%
% This file is part of the matRad project. It is subject to the license
% terms in the LICENSE file found in the top-level directory of this
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
% of the matRad project, including this file, may be copied, modified,
% propagated, or distributed except according to the terms contained in the
% LICENSE file.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

energy = double(spectrum.energy(:)');
fluence = double(spectrum.fluence(:)');
fluence = fluence / sum(fluence);
mu = matRad_FluenceSpectrum.massAttenuation('water', energy) / 10; % [1/mm]

kernelEnergies = spectrumInfo.kernelEnergies(:);
fractions = spectrumInfo.kernelEnergyFractions'; % kernel energies x parts
if isscalar(kernelEnergies)
    fractions = repmat(fractions, numel(energy), 1);
else
    fractions = interp1(kernelEnergies, fractions, min(max(energy(:), kernelEnergies(1)), kernelEnergies(end)), 'linear');
end

termaPerBin = exp(-double(depths(:)) * mu) .* repmat(fluence .* energy .* mu, numel(depths), 1);
terma = termaPerBin * fractions;

end
