function residual = residualOfFluxes( obj, data, options )
% Computes the residual vector for invertDOFs().
%
% Given:
%   data .. Table of N rows of flux and fluids data:
%     .hGrad .. [1] Hydraulic gradietn (as in computeFlux() args).
%     .flux .. [m/s] Flux observed (as in computeFlux() results).
%     .fluid .. @Fluid object. 
%   options .. Include:
%     .residualType .. 
%           'simple relative'

arguments
    obj FunPM
    data {mustBeTableOfFluxesAndFluids(data)}
    options.residualType {mustBeText,mustBeMember(options.residualType,{...
        'simple relative','simple relative, given porosity',...
        'ANA','ANA, given porosity','test'})} = 'simple relative'
end
% assert(isUnderlyingType( data.fluids{1}, 'FunPM_Parallel' ));

% PARAMETERS:
    % In original ANA, the equation is set as a constraint.
    % Set large to better approximate that behaviour:
    SUM_WEIGHTS_WEIGHT = 1e2; 
    % If porosity is fiven as an (N+1)st equation...
    NEFF_WEIGHT = 10 * height(data); 

N = height( data ); assert(N>0);

switch options.residualType
    case {...
            ...'test',... %TODO add a test for the original methods.
            'simple relative','simple relative, given porosity',...
            'ANA','ANA, given porosity'...
            }
        % Model fluxes are compared to those observed (relatively).
        
        residual = nan( N,1 );
        for i = 1:N

            hGrad = data.hGrad(i);
            fluid = data.fluid{i};
            modelFlux = obj.computeFlux( hGrad, fluid );
            dataFlux = data.flux(i);

            residual(i) = 1. - modelFlux / dataFlux;

        end

    otherwise
        error('Ejhle!');
end

% Specifically for ANA,
% the N-th equation (!) is replaced by sum(w_rel_js)=1 here:
% (In fact, for correct referenceK this should be equivalent.)
if strcmp( options.residualType(1:3), 'ANA' )
    assert(strcmp( obj.WeightsMeaning, 'relative flux' ));
    %TODO: or the weights can be recomputed
    residual(N) = 1. - sum( obj.Params.weights );
    residual(N) = SUM_WEIGHTS_WEIGHT * residual(N);
end

% Specifically if requested,
% add  sum(w_vol_js)=porosity  as the additional (N+1)th equation.
if strcmp( options.residualType(end-13:end), 'given porosity' )
    residual(N+1) = 1. - ...
        sum( obj.convertWeightsMeaning('relative volumetric').Params.weights );
    residual(N+1) = NEFF_WEIGHT * residual(N+1);
end

end

%% Basic tests:
function mustBeTableOfFluxesAndFluids(data)
assert( istable(data) );
assert( height(data) > 0 );
assert(ismember( 'hGrad', data.Properties.VariableNames ),...
    'Data table requires "hGrad" column.');
assert(ismember( 'flux', data.Properties.VariableNames ),...
    'Data table requires "flux" column.');
assert(ismember( 'fluid', data.Properties.VariableNames ),...
    'Data table requires "fluid" column (use Fluid.assembleFluids).');
end

