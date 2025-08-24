%
% Superclass for functional Porous Medium (FunPM) models.
% Particular models are defined in subclasses.
% Some commentary is given here.
% 
% % Darcy conductivity is defined here for illustration.
%

classdef (Abstract) FunPM 

    % Material properties, depending on ModelClass:
    properties (Abstract,Constant)
        ModelClass {mustBeText,mustBeMember(ModelClass,{ ...
            'Darcy conductivity',   ... Defined here as an example.
            'parallel capillaries'  ... Defined in FunPM_Parallel subclass.
            })} %= 'Darcy conductivity'
    end
    properties (Abstract)
        Params struct %= struct() % The parameters depend on ModelClass.
    end
    properties
        constGRho {mustBePositive} = 9.81 * 998.2; 
            % g*rho [Pa/m]. For standard gravity and water at 20 Celsius.
    end

    methods (Abstract)

        flux = computeFlux( obj, hGrad, fluid )
        % Gives the flux of fluid through the medium.
      
        obj = parseDOFs( obj, dofs )
        % Updates obj.Params by given degrees-of-freedom values.

        [dofsInit,dofsLower,dofsUpper] = defineDOFsConstraints( obj )
        % Defines default init. values and lower/upper constraints of DOFs.
        %(Later: no problem to include Ax <= b constraints as well.)        

        %TODO [timesN,hGradsN] = test_computeFlux(obj,N,hGradRange)
        % Runs computeFlux() and reports times.
        % TODO: make flexible (hgrads, fluids)
        % TODO: define a universal set of experiments (hgrads, fluids)
        % TODO: merge with plot function?

        %TODO [TODO] = plotComputedFluxes(varargin)
        % Plots a curve of fluxes (or apparent conductivities).

    end

    methods

        fluxMat = computeFluxMat( obj, hGradVec, fluidVec )
        % Gives the fluxes for hGradVec * fludVec input values.
        % Note: col*row = matrix, (row*any=row, any*col=col)& N=N.

        [obj,dofs,res] = invertDOFs( obj,...
            dofsInit, dataFluxes, dataFluids, options)
        % Finds the DOFs that best fits the data (fluxes and fluids).
        
        residual = residualOfFluxes( obj, dataFluxes, dataFluids, options )
        % Computes the residual vector for invertDOFs().

        hGrad = invertHGrad( obj, flux, fluid, hGradInit )
        % By inverting computeFlux(), computes gradient for given flux.
        %TODO: not yet optimized for a vector of flux values.

        hGradMat = invertHGradMat( obj, fluxVec, fluidVec, hGradInitMat )
        % Gives the fluxes for hGradVec * fludVec input values.
        % Note: col*row = matrix, (row*any=row, any*col=col)& N=N.

        %TODO: Add tests and examples with plots.
    end

    %TODO: move to fluids?
    methods
        function pGrad = convertHtoP(obj,hGrad)
            pGrad = obj.constGRho * hGrad;
        end
        function hGrad = convertPtoH(obj,pGrad)
            hGrad = pGrad / obj.constGRho;
        end
    end    
end
