function cleanup = helper_setAllowDicomRtPlanExport(isAllowed)
% helper_setAllowDicomRtPlanExport sets MatRad_Config's
% allowDicomRtPlanExport switch and restores the previous value when the
% returned object is cleared
%
% call:
%   cleanup = helper_setAllowDicomRtPlanExport(isAllowed)
%
% input:
%   isAllowed:  value for MatRad_Config.instance().allowDicomRtPlanExport
%
% output:
%   cleanup:    onCleanup object, keep it until the end of the test

matRad_cfg = MatRad_Config.instance();
previousValue = matRad_cfg.allowDicomRtPlanExport;
cleanup = onCleanup(@() helper_restoreAllowDicomRtPlanExport(matRad_cfg, previousValue));
matRad_cfg.allowDicomRtPlanExport = isAllowed;

end

function helper_restoreAllowDicomRtPlanExport(cfg, value)
cfg.allowDicomRtPlanExport = value;
end
