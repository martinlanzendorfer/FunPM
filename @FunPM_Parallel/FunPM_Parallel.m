%
% Subclass of functional Porous Medium (FunPM) framework.
% Defines Parallel capillaries (_Parallel) model of the medium.
%
% Basic parametrization is defined here:
%TODO ... flux = sum ...
%
%TODO  Above that, additional parametrization is defined in DOFs ...
%

classdef FunPM_Parallel < FunPM

    properties (Constant)  % Prepared for later generalization of the code.
        ModelClass = 'parallel capillaries' 
            % This subclass.
            %TODO flux = sum ...
        Model = 'uniform cylindrical'; % Each capillary has one radius (R).
        TortuosityModel= 'uniform'; % All capillaries has the same tortuosity (tau).
    end    

    properties

        % Material properties:
        %   These properties define the response of Flux(obj,hGrad,fluid).
        WeightsMeaning {mustBeText,mustBeMember(WeightsMeaning,{...
            'counting',           ... Number of tubes per unit macroscopic cross-section.
            'volumetric',         ... Volume of tubes per unit macr. volume.
            'relative volumetric',... Volume of tubes per total volume of tubes.
            'relative flux'       ... Relative part of the flux for reference fluid.
            })} = 'volumetric' 
        Params struct = struct(...
            'tau', NaN, ... Tortuosity value (if TortuosityModel=='one'). >0 [1].
            'neff', NaN,... Effective porosity value. >0 [1].
            'radii', [],... Vector of capillary tubes' radii R_1,...,R_M. >0 [m].
            'weights', [],...Vector of weights w_1,..,w_M (see WeightsMeaning).
            'referenceFluid', Fluid('water at T',20) ... (See 'relative flux'.)
            )

        % Parametrizations of the material properties:
        %   'Params' can be updated using the parseDOFs(dofs) method, 
        %   where 'dofs' is a vector of degrees-of-freedom.
        DOFsModel {mustBeText,mustBeMember(DOFsModel,{...
            'weights','ANA-1','weights, neff','ANA-1, neff',...
            'radii','ANA-2','radii, neff','ANA-2, neff',...
            'outer radii, inner weights','ANA-4',...
            'outer radii, inner weights, neff','ANA-4, neff',...
            })} = 'weights'
        DOFsParams struct = struct(... 
            ... 'radii', [],  ... Vector of radii R_1,...,R_M (if applicable).
            ... 'weights', [],... Vector of weights w_1,...,w_M (if applicable).
            'outerWeights', [], ... Vector [w_1,w_M] (if applicable).
            'M', NaN ... TODO: Used always and only checked. Needed if neither radii nor weights vector given.
            )
    end

    methods
        function obj = FunPM_Parallel(varargin)
            if nargin>0
                obj = obj.set(varargin{:});
            end
        end

        function obj = set(obj,p)
            arguments  
                obj 
                p.WeightsMeaning
                p.tau   {mustBePositiveScalar}
                p.neff  {mustBePositiveScalar}
                p.radii {mustBePositiveIncreasingVector}
                p.weights {mustBeNonnegativeVector}
                p.referenceFluid Fluid
                p.referenceK {mustBePositiveScalar}
                p.DOFsModel  
                p.outerWeights {mustBeNonnegativeVector}
                p.M {mustBePositiveScalar}
            end

            fieldsGiven = fieldnames(p);
            for field = fieldsGiven'
                switch field{1}
                    case {'WeightsMeaning','DOFsModel'}
                        obj.(field{1}) = p.(field{1});
                    case {'outerWeights','M'}
                        obj.DOFsParams.(field{1}) = p.(field{1});
                    otherwise   
                        obj.Params.(field{1}) = p.(field{1});
                end
            end
        end
            %     p.WeightsMeaning = {mustBeText,mustBeMember(p1.WeightsMeaning,{...
            %         'counting',...
            %         'volumetric',...
            %         'relative volumetric',...
            %         'relative flux'...
            %         })} = 'volumetric'
            %     Params.tau {mustBePositiveScalarOrNaN} = NaN
            %     Params.neff {mustBePositiveScalarOrNaN} = NaN
            %     Params.radii {mustBeVectorOrEmpty} = []
            %     Params.weights {mustBeVectorOrEmpty} = []
            %     Params.referenceFluid Fluid = Fluid('water at T',20)
            %     Params.referenceK {mustBePositiveScalarOrNaN} = NaN
            %     p3.DOFsModel {mustBeText,mustBeMember(p3.DOFsModel,{...
            %         'weights','ANA-1',...
            %         'radii','ANA-2',...
            %         'outer radii, inner weights','ANA-4',...
            %         })} = 'weights'
            %     DOFsParams.outerWeights {mustBeVectorOrEmpty} = []
            %     DOFsParams.M {mustBePositiveIntegerOrNaN} = NaN
            % end
            % obj.WeightsMeaning = p1.WeightsMeaning;
            % obj.Params = Params;
            % obj.DOFsModel = p3.DOFsModel;
            % obj.DOFsParams = DOFsParams;

                

        % Methods in separate files:

        [flux,fluxVec] = computeFlux( obj, hGrad, fluid )
        % Gives the flux of fluid through the medium.
        %
        % Result:
        %   flux .. [m/s] Total (macroscopic) volumetric flux.
        %   fluxVec ..    Vector of partial fluxes, s.t. flux=sum(fluxVec).
        % Given:
        %   hGrad .. [1]   Hydraulic gradient.
        %   fluid ..       Fluid characterization, see @Fluid.

        obj = parseDOFs( obj, dofs )
        % Updates obj.Params by given degrees-of-freedom values.
        %
        % Result:
        %   obj.Params get updated
        % Given:
        %   dofs .. vector of DOFs
        %   (obj.DOFsModel, obj.DOFsParams .. important parameters).

        obj = convertWeightsMeaning( obj, newWeightsMeaning )
        % Updates obj.Params using newWeightsMeaning.

        [x,y] = plotPSD( obj, options )
        % Plots the functional PSD of the medium.

        % [obj,dofs] = invertDOFs( obj, initDOFs, dataFluxes, dataFluids, options)
        % Finds the DOFs that best fits the data.
        % Given in @FunPM.

        %TODO [timesN,hGradsN] = test_computeFlux(obj,N,hGradRange)
        %     % Runs computeFlux() and reports times.
        %     % TODO: make flexible (hgrads, fluids)
        %     % TODO: define a universal set of experiments (hgrads, fluids)
        %     % TODO: merge with plot function?
        % 
        
        %TODO [TODO] = plotComputedFluxes(obj,varargin)
        %     % Plots a curve of fluxes (or apparent conductivities).

    end

    methods (Static)
        obj = example(no)
        % Provides an example of @FunPM_Parallel medium (from a numbered list). 
    end
end

function mustBePositiveScalar(x)
assert( isnumeric(x), 'Input must be a number.');
assert( isscalar(x), 'Input must be a scalar.');
end

% function mustBePositiveScalarOrNaN(x)
% if ~isnan(x)
%    mustBePositiveScalar(x);
% end
% end

% function mustBePositiveIntegerOrNaN(x)
% if ~isnan(x)
%     assert( isinteger(x), 'Input must be an integer.'); 
%     assert( x>0, 'Input must be positive.');
% end
% end

function mustBeNonnegativeVector(x)
assert( isvector(x), 'Input must be a vector.');
assert( all( x >= 0 ), 'Input must be nonnegative.');
end

% function mustBeVectorOrEmpty(x)
% if ~isempty(x)
%     assert( isvector(x), 'Input must be a vector.');
% end
% end

function mustBePositiveIncreasingVector(x)
%assert( isvector(x) && length(x)>1, 'Input must be a vector len>1.');
assert( isvector(x), 'Input must be a vector.');

assert( isnumeric(x) && all( x>0 ), 'Input must be positive.');
assert( all( x(2:end) > x(1:end-1) ), 'Input must be increasing.');
end

