classdef matRad_TestCyclicQuantityB < matRad_DistributionQuantity
    % test fixture: a user-defined optimization quantity that requires
    % matRad_TestCyclicQuantityA, which in turn requires this one. It is only
    % found as a quantity while the test adds its folder to the user folders.

    properties (Constant)
        quantityName = 'testCyclicQuantityB'
        requiredSubquantities = {'testCyclicQuantityA'}
    end

end
