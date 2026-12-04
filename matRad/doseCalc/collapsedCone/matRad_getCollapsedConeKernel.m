function [kernel, spectrumInfo] = matRad_getCollapsedConeKernel(edkDatabase, spectrum, numPolarAngles, minRadius, ...
                                                                numScatterExponentials, scatterMaxRadius)
% matRad_getCollapsedConeKernel returns the fitted collapsed cone kernel
% for a photon energy spectrum from a database of monoenergetic energy
% deposition kernels
%
% The monoenergetic kernels are combined with the TERMA weights of the
% spectrum (matRad_combineCollapsedConeKernel) and fitted per polar bin
% (matRad_fitCollapsedConeKernel). The fit is derived data: it is cached
% for identical database, spectrum and fit settings, so that repeated dose
% calculations do not repeat it. A database file is reloaded when it
% changes on disk. "clear matRad_getCollapsedConeKernel" empties the cache.
%
% call:
%   kernel = matRad_getCollapsedConeKernel(edkDatabase, spectrum, numPolarAngles, minRadius)
%   kernel = matRad_getCollapsedConeKernel(edkDatabase, spectrum, numPolarAngles, minRadius, numScatterExponentials)
%   [kernel, spectrumInfo] = matRad_getCollapsedConeKernel(edkDatabase, spectrum, numPolarAngles, minRadius, ...
%                                                          numScatterExponentials, scatterMaxRadius)
%
% input:
%   edkDatabase:            kernel database file (containing the variable
%                           edkDatabase) or the database struct with the
%                           fields
%                             meta         description of the data
%                             kernels      struct array of monoenergetic
%                                          kernels with energy [MeV],
%                                          angleEdges [deg], radiusEdges
%                                          [mm of water] and the primary
%                                          and scatter energy fractions
%                                          per cone and shell
%                             attenuation  energy [MeV] and mass attenuation
%                                          coefficients muRho [cm^2/g] of
%                                          the kernel medium
%   spectrum:               struct with the bin centers energy [MeV] and
%                           the relative photon fluence per bin
%   numPolarAngles:         number of polar bins, must divide the number of
%                           kernel cones
%   minRadius:              smallest radius [mm] included in the fit
%   numScatterExponentials: (optional) number of exponential terms of the
%                           scatter component (1 or 2). Default: 1
%   scatterMaxRadius:       (optional) largest radius [mm] included in the
%                           fit of the scatter component. Default: Inf
%
% output:
%   kernel:         fitted kernel, see matRad_fitCollapsedConeKernel
%   spectrumInfo:   TERMA weighting of the spectrum, see
%                   matRad_combineCollapsedConeKernel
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

persistent cache loadedDatabase

maxCacheEntries = 10;

if nargin < 5 || isempty(numScatterExponentials)
    numScatterExponentials = 1;
end
if nargin < 6 || isempty(scatterMaxRadius)
    scatterMaxRadius = Inf;
end

if ischar(edkDatabase)
    [databaseKey, loadedDatabase] = matRad_databaseFromFile(edkDatabase, loadedDatabase);
    database = loadedDatabase.data;
else
    databaseKey = edkDatabase;
    database = edkDatabase;
end

key = struct('database', {databaseKey}, ...
             'energy', double(spectrum.energy(:)'), ...
             'fluence', double(spectrum.fluence(:)'), ...
             'fit', [numPolarAngles minRadius numScatterExponentials scatterMaxRadius]);

for i = 1:numel(cache)
    if isequal(cache(i).key, key)
        kernel = cache(i).kernel;
        spectrumInfo = cache(i).spectrumInfo;
        return
    end
end

[poly, spectrumInfo] = matRad_combineCollapsedConeKernel(database, spectrum);
kernel = matRad_fitCollapsedConeKernel(poly, numPolarAngles, minRadius, numScatterExponentials, scatterMaxRadius);

entry = struct('key', key, 'kernel', kernel, 'spectrumInfo', spectrumInfo);
if isempty(cache)
    cache = entry;
else
    cache = [cache(max(1, numel(cache) - maxCacheEntries + 2):end) entry];
end

end

function [key, loadedDatabase] = matRad_databaseFromFile(fileName, loadedDatabase)
% Identifies a database file by its path and modification date and loads it
% if it is not the one loaded last
matRad_cfg = MatRad_Config.instance();
if exist(fileName, 'file') ~= 2
    matRad_cfg.dispError('Collapsed cone kernel database %s not found!', fileName);
end
fileInfo = dir(fileName);
if isempty(fileInfo)
    fileInfo = dir(which(fileName));
end
key = struct('file', fileName, 'date', fileInfo(1).datenum);
if ~isempty(loadedDatabase) && isequal(loadedDatabase.key, key)
    return
end
data = load(fileName, 'edkDatabase');
if ~isfield(data, 'edkDatabase')
    matRad_cfg.dispError('File %s does not contain a collapsed cone kernel database (variable edkDatabase)!', fileName);
end
loadedDatabase = struct('key', key, 'data', data.edkDatabase);
end
