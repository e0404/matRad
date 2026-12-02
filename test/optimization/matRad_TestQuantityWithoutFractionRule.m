classdef matRad_TestQuantityWithoutFractionRule < matRad_DistributionQuantity
    % test fixture: a user-defined optimization quantity that does not
    % declare the constant property fractionExponent. It is not in a folder
    % searched for quantities and therefore never used in a plan.

    properties (Constant)
        quantityName = 'testQuantityWithoutFractionRule'
        requiredSubquantities = {}
    end

end
