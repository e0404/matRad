classdef matRad_TestClassDiscoveryBase < handle
    % Non-package fixture for access checks after constructor discovery.

    properties (Constant)
        marker = 'Base'
    end

    methods

        function result = run(this)
            result = this.hook();
        end

    end

    methods (Access = protected)

        function result = hook(this)
            result = 0;
        end

    end
end
