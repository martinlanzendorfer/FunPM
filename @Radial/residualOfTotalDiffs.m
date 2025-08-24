function residual = residualOfTotalDiffs( obj, fPM, data, options )
% Computes the residual vector for invertDOFs() for steady radial flow.
%  
% Given:
%     fPM .. @FunPM porous medium characterization
%     data .. Table of N rows of hydraulic difference and fluids data.
%         .Q .. [m2/s] Specific discharge (as in computeHGrads() args).
%         .hTotalDiff .. [m] Hydraulic difference (as in computeHGrads() results).
%         .fluid .. @Fluid object.
%     options .. Include:
%         .residualType ..
%             'simple relative'

arguments
    obj Radial
    fPM FunPM
    data {mustBeTableOfTotalDiffsAndFluids}
    options.residualType {mustBeText,mustBeMember(options.residualType,{...
        'simple relative'})} = 'simple relative'
end

N = height(data); assert(N>0);

switch options.residualType
    case 'simple relative'

        residual = nan(N,1);
        for i=1:N

            Q = data.Q(i);
            fluid = data.fluid{i};
            dataDiff = data.hTotalDiff(i);
            modelDiff= obj.hDiffs( obj.computeHGrads( Q, fPM, fluid ));

            residual(i) = 1. - modelDiff / dataDiff;

        end
end
end

%% Basic tests:
function mustBeTableOfTotalDiffsAndFluids(data)
assert( istable(data) );
assert( height(data) > 0 );
assert( ismember( 'Q', data.Properties.VariableNames ),...
    'Data table requires "Q" column.');
assert( ismember( 'hTotalDiff', data.Properties.VariableNames ),...
    'Data table requires "hTotalDiff" column.');
assert( ismember( 'fluid', data.Properties.VariableNames ),...
    'Data table requires "fluid" column.');
end