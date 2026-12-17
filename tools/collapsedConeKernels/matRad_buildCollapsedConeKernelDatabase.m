function edkDatabase = matRad_buildCollapsedConeKernelDatabase(source, outFile)
% matRad_buildCollapsedConeKernelDatabase builds the database of
% monoenergetic energy deposition kernels in water used by the collapsed
% cone engine from EGSnrc EDKnrc runs
%
% The database contains only machine independent data: the monoenergetic
% kernels (primary and scatter energy fractions per cone and shell with the
% relative statistical uncertainties of primary, scatter and total) and the
% mass attenuation coefficients of water. The total is not stored, since it
% is the sum of primary and scatter, and the kernel data is stored in single
% precision, which is far below the statistical uncertainty, to keep the
% file small. The engine combines the kernels with the energy
% spectrum of the machine and fits the collapsed cone parameters at run time
% (matRad_getCollapsedConeKernel). The missing energy fraction (escape from
% the scoring sphere) is reported, no renormalization is applied.
%
% call:
%   edkDatabase = matRad_buildCollapsedConeKernelDatabase(source)
%   edkDatabase = matRad_buildCollapsedConeKernelDatabase(source, outFile)
%
% input:
%   source:     folder with the EDKnrc .egslst files, or a struct array of
%               monoenergetic kernels as returned by matRad_readEdkListing
%   outFile:    (optional) output .mat file. Default:
%               matRad/doseCalc/collapsedCone/matRad_collapsedConeKernelDatabase_water.mat
%
% output:
%   edkDatabase:    database struct as stored in outFile
%
% References
%   [1] Hubbell, Seltzer, NISTIR 5632 (1995)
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

if nargin < 2 || isempty(outFile)
    outFile = fullfile(matRad_cfg.matRadSrcRoot, 'doseCalc', 'collapsedCone', 'matRad_collapsedConeKernelDatabase_water.mat');
end

if isstruct(source)
    kernels = source;
else
    files = dir(fullfile(source, '*.egslst'));
    if isempty(files)
        matRad_cfg.dispError('No .egslst files found in %s.', source);
    end
    kernels = [];
    for i = 1:numel(files)
        kernels = [kernels matRad_readEdkListing(fullfile(source, files(i).name))]; %#ok<AGROW>
    end
end
[~, order] = sort([kernels.energy]);
kernels = kernels(order);
for i = 1:numel(kernels)
    kernels(i).total = double(kernels(i).primary) + double(kernels(i).scatter);
end

matRad_cfg.dispInfo('Monoenergetic kernels:\n');
matRad_reportEdkStatistics(kernels);

kernels = rmfield(kernels, 'total');
singleFields = intersect({'primary', 'scatter', 'primaryRelUnc', 'scatterRelUnc', 'totalRelUnc'}, fieldnames(kernels));
for i = 1:numel(kernels)
    for f = 1:numel(singleFields)
        kernels(i).(singleFields{f}) = single(kernels(i).(singleFields{f}));
    end
end

edkDatabase = struct();
edkDatabase.meta.description = 'Monoenergetic photon energy deposition kernels in water';
edkDatabase.meta.material = 'water';
edkDatabase.meta.source = 'EGSnrc EDKnrc, source 0, 521icru.pegs4dat, H2O521ICRU';
edkDatabase.meta.radialUnit = 'mm of water';
edkDatabase.meta.created = datestr(now, 'yyyy-mm-dd');
edkDatabase.kernels = kernels;
edkDatabase.attenuation = matRad_waterAttenuation();

save(outFile, 'edkDatabase', '-v7');
matRad_cfg.dispInfo('Kernel database saved to %s\n', outFile);

end

function att = matRad_waterAttenuation()
% Mass attenuation coefficients of water (total, with coherent scattering)
tab = [0.10 0.1707
       0.15 0.1505
       0.20 0.1370
       0.30 0.1186
       0.40 0.1061
       0.50 0.09687
       0.60 0.08956
       0.80 0.07865
       1.00 0.07072
       1.25 0.06323
       1.50 0.05754
       2.00 0.04942
       3.00 0.03969
       4.00 0.03403
       5.00 0.03031
       6.00 0.02770
       8.00 0.02429
       10.0 0.02219
       15.0 0.01941
       20.0 0.01813
       30.0 0.01710];
att.energy = tab(:, 1);
att.muRho = tab(:, 2);
att.unit = 'cm^2/g';
att.source = 'NIST XCOM, water, total attenuation with coherent scattering';
end
