%
% Class for steady radial flow of @Fluid through @FunPM medium. 
% Defines a simple FD iscretization in radial coordinate.

classdef Radial

    properties
        rVec (1,:) double   % Vector of discrete radii [m]...
                            % Supposed increasing, 1st=inner, Last=outer.
        hGradVec (1,:) double   % Stored "recent" local hydraulic gradients [1].
    end

    methods
        % The constructor is simple:
        function obj = Radial(rVec)
            arguments
                rVec {mustBePositiveIncreasingVector,mustBeRow} 
            end

            obj.rVec = rVec;
            obj.hGradVec = zeros(1,length(rVec)-1);  % Default zeros.
        end

        [hTotalDiff,hDiffVec,hVec] = hDiffs( obj, hGradVec )
        % Translates local gradients into hydraulic differences.
    end

    % The methods that compute the hydraulic difference for given Q:
    methods
    
        function hGradVec = computeHGrads( obj, Q, fPM, fluid )
            % Computes hydraulic gradients for given discharge Q.
            % Initial guess hGradVec values are taken from obj.hGradVec.
            arguments
                obj Radial
                Q (1,1) double  % The specific discharge [m2/s].
                fPM FunPM    
                fluid Fluid
            end
            rVecMids = 0.5*( obj.rVec(1:end-1) + obj.rVec(2:end) );
            vVec = (Q/(2*pi)) ./ rVecMids;
            hGradVec = fPM.invertHGradMat( vVec, fluid, obj.hGradVec );
        end

        function hTotalDiffVec = hTotalDiffs( obj, QVec, fPM, fluid )
            % Computes the total gradients as a function of Qs, 
            % for one fluid. 
            arguments 
                obj Radial
                QVec (1,:) double
                fPM FunPM
                fluid Fluid
            end
            N = length(QVec);
            hTotalDiffVec = zeros(1,N);
            for i=1:N
                hTotalDiffVec(i) = obj.hDiffs(...
                    obj.computeHGrads( QVec(i), fPM, fluid ));
            end
        end

    end

    % The methods that allow the inversion of FunPM DOFs from observation:
    methods

        residual = residualOfTotalDiffs( obj, fPM, data, options )
        % Computes the residual vector for invertDOFs() for steady radial flow.

        [fPM,dofs,res] = invertDOFs( obj, fPM, ...
            dofsInit, dataHDiffs, dataFluids, options )
        % Finds the FunPM DOFs that best fit the data (HDifss and fluids).

        [fPM,dofs,res] = invertDOFs_YSM( obj, fPM, ...
            dofsInit, dataHDiffs, fluid )
        % Finds the FunPM DOFs that best fit the data (HDifss and fluids)
        % using the modified YSM method (for one H-B fluid).

    end
    methods (Static)
        ex = runExample_YSM_prepare( experimentNo )
        ex = runExample_YSM( ex, exampleNo )
    end
end

%% Basic tests:
function mustBePositiveIncreasingVector(x)
    %assert( isvector(x) && length(x)>1, 'Input must be a vector len>1.');
    assert( isvector(x), 'Input must be a vector.');

    assert( isnumeric(x) && all( x>0 ), 'Input must be positive.');
    assert( all( x(2:end) > x(1:end-1) ), 'Input must be increasing.');
end

