function spectrum = matRad_readEgsnrcSpectrum(fileName)
% matRad_readEgsnrcSpectrum reads a binned photon energy spectrum in the
% EGSnrc spectrum file format (e.g. mohan6.spectrum)
%
% The file contains a title line, a header line "numBins, eMin, mode" and
% one line "upper bin edge [MeV], value" per bin (separated by a comma or
% whitespace). With mode 0 the values are counts per bin, with mode 1
% counts per MeV. As in EGSnrc, empty lines are skipped and lines after the
% declared number of bins are ignored (with a warning). Files with fewer bins
% than declared, without a mode, with another mode (e.g. 2, line spectra),
% with non-numeric or non-finite values, non-increasing bin edges, negative
% values or a zero total are rejected.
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

titleLine = fgetl(fid);
if ~ischar(titleLine)
    matRad_cfg.dispError('Spectrum file %s is empty.', fileName);
end
spectrum.title = strtrim(titleLine);

headerLine = matRad_nextNonEmptyLine(fid);
if ~ischar(headerLine)
    matRad_cfg.dispError('Spectrum file %s has no header line.', fileName);
end
header = matRad_spectrumNumbers(headerLine, fileName);
if numel(header) ~= 3 || header(1) < 1 || header(1) ~= fix(header(1)) || header(2) < 0
    matRad_cfg.dispError(['The header of spectrum file %s needs the three values "numBins, eMin, mode" ' ...
                          'with a positive integer numBins and a non-negative eMin.'], fileName);
end
numBins = header(1);
specMode = header(3);
if ~any(specMode == [0 1])
    matRad_cfg.dispError('Spectrum file %s has the unsupported mode %g; expected 0 (counts/bin) or 1 (counts/MeV).', ...
                         fileName, specMode);
end

data = zeros(2, numBins);
for i = 1:numBins
    line = matRad_nextNonEmptyLine(fid);
    if ~ischar(line)
        matRad_cfg.dispError('Spectrum file %s declares %d bins but contains only %d.', fileName, numBins, i - 1);
    end
    row = matRad_spectrumNumbers(line, fileName);
    if numel(row) ~= 2
        matRad_cfg.dispError('Bin %d of spectrum file %s needs an upper energy edge and a value.', i, fileName);
    end
    data(:, i) = row(:);
end
if ischar(matRad_nextNonEmptyLine(fid))
    matRad_cfg.dispWarning('Spectrum file %s contains more lines than its %d declared bins; they are ignored.', fileName, numBins);
end

values = data(2, :);
spectrum.energyEdges = [header(2) data(1, :)];
width = diff(spectrum.energyEdges);
if any(width <= 0) || any(values < 0) || ~any(values > 0)
    matRad_cfg.dispError('Spectrum file %s needs increasing bin edges and non-negative values with a positive total.', fileName);
end
spectrum.energy = spectrum.energyEdges(1:end - 1) + 0.5 * width;

% scale before multiplying and summing, so that large counts cannot overflow
fluence = values / max(values);
if specMode == 1
    fluence = fluence .* (width / max(width));
end
spectrum.fluence = fluence / sum(fluence);

end

function line = matRad_nextNonEmptyLine(fid)
% next line that is not empty or blank, -1 at the end of the file
line = fgetl(fid);
while ischar(line) && isempty(strtrim(line))
    line = fgetl(fid);
end
end

function values = matRad_spectrumNumbers(line, fileName)
% numbers of a line separated by commas and/or whitespace; all have to be finite
matRad_cfg = MatRad_Config.instance();
tokens = regexp(strtrim(strrep(line, ',', ' ')), '\s+', 'split');
values = str2double(tokens);
if any(~isfinite(values))
    matRad_cfg.dispError('Spectrum file %s contains a non-numeric or non-finite value in the line "%s".', fileName, strtrim(line));
end
end
