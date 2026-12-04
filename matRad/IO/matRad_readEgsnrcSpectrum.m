function spectrum = matRad_readEgsnrcSpectrum(fileName)
% matRad_readEgsnrcSpectrum reads a binned photon energy spectrum in the
% EGSnrc spectrum file format (e.g. mohan6.spectrum)
%
% The file contains a title line, a header line "numBins, eMin, mode" and
% one line "upper bin edge [MeV], value" per bin (separated by a comma or
% whitespace). With mode 0 the values are counts per bin, with mode 1
% counts per MeV.
%
% call:
%   spectrum = matRad_readEgsnrcSpectrum(fileName)
%
% input:
%   fileName:   path to the EGSnrc spectrum file
%
% output:
%   spectrum:   struct with the fields
%                 title         title line of the file
%                 energyEdges   bin edges [MeV], 1 x (nBins + 1)
%                 energy        bin centers [MeV], 1 x nBins
%                 fluence       relative photon fluence per bin, normalized
%                               to a sum of one, 1 x nBins
%
% References
%   [1] Rogers, Walters, Kawrakow, BEAMnrc Users Manual, NRCC Report PIRS-0509(A)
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

fid = fopen(fileName, 'r');
if fid < 0
    matRad_cfg.dispError('Could not open spectrum file %s.', fileName);
end
cleaner = onCleanup(@() fclose(fid));

spectrum.title = strtrim(fgetl(fid));
header = sscanf(strrep(fgetl(fid), ',', ' '), '%f');
% the columns may be separated by commas or whitespace
data = sscanf(strrep(fread(fid, Inf, '*char')', ',', ' '), '%f', [2 Inf]);

if numel(header) < 3 || size(data, 2) < header(1)
    matRad_cfg.dispError('Spectrum file %s is not a valid EGSnrc spectrum file.', fileName);
end

numBins = header(1);
specMode = header(3);
upperEdge = data(1, 1:numBins);
values = data(2, 1:numBins);
spectrum.energyEdges = [header(2) upperEdge];
width = diff(spectrum.energyEdges);
spectrum.energy = 0.5 * (spectrum.energyEdges(1:end - 1) + spectrum.energyEdges(2:end));

if specMode == 1
    fluence = values .* width;
else
    fluence = values;
end
spectrum.fluence = fluence / sum(fluence);

end
