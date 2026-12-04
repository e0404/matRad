function obj = matRad_exportDicom(obj)
% matRad function to export current workspace to DICOM. 
% Function of matRad_DicomExporter
% 
% call:
%   matRad_DicomExporter.matRad_exportDicom()
%
% References
%   -
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2019-2026 the matRad development team.
% 
% This file is part of the matRad project. It is subject to the license 
% terms in the LICENSE file found in the top-level directory of this 
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part 
% of the matRad project, including this file, may be copied, modified, 
% propagated, or distributed except according to the terms contained in the 
% LICENSE file.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist(obj.dicomDir)
    mkdir(obj.dicomDir);
end

matRad_cfg = MatRad_Config.instance();
matRad_cfg.dispInfo('Exporting DICOM for scenario %d to %s:\n',obj.exportScenario,obj.dicomDir);

%Name of Patient & Study
%CT Series
obj = matRad_exportDicomCt(obj);

%RTStruct Series

if ~isempty(obj.cst)
   obj = matRad_exportDicomRTStruct(obj);    
end

%RT Plan before the RT Doses: Matlab assigns the SOP Instance UID when writing a file, so the plan
%has to exist before the doses can reference it (the plan's optional references to the doses are
%omitted instead)
if ~isempty(obj.pln) && ~isempty(obj.resultGUI)
    if obj.enableRtPlanExport
        obj = matRad_exportDicomRTPlan(obj);
    else
        matRad_cfg.dispWarning(['pln and resultGUI objects provided, but exporting of RTPlan is disabled. It is locked by default and can be ' ...
                                'unlocked with MatRad_Config.instance().allowDicomRtPlanExport = true (exported RTPlans MUST NOT be used ' ...
                                'clinically!), or enabled for this exporter with the property enableRtPlanExport.']);
    end
end

%RT Dose Series
if ~isempty(obj.resultGUI)
    obj = matRad_exportDicomRTDoses(obj);
end

end
