classdef matRad_TestClassDiscoverySub < matRad_TestClassDiscoveryBase
    % Dot calls must retain private/protected access after discovery.

    properties (Constant)
        shortName = 'Sub'
    end

    properties
        value = 1
    end

    methods

        function this = matRad_TestClassDiscoverySub(value)
            if nargin > 0
                this.value = value;
            end
            this.helper();
        end

        function result = runPrivate(this)
            result = this.helper();
        end

        function result = runProtected(this)
            result = this.hook();
        end

    end

    methods (Access = protected)

        function result = hook(this)
            result = this.helper();
        end

    end

    methods (Access = private)

        function result = helper(this)
            result = this.value;
        end

    end
end
