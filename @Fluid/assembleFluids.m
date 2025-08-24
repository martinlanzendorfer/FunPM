function data = assembleFluids( dataFluxes, dataFluids )
% Translates numbered fluids with parameters into Fluid objects.

arguments (Input)
    dataFluxes table {mustBeTableWithFluidNos(dataFluxes)} 
        % Table of N rows that contains (among others):
        %   .fluidNo .. Reference to dataFluids.
    dataFluids table {mustBeTableOfFluids(dataFluids)} 
        % Table of fluids' parameters, including:
        %   .Model (model names) and .Values (vectors of parameters).
end
arguments (Output)
    data table 
        % Copy of dataFluxes table, with added .fluid column (@Fluid objects).
end

data = dataFluxes;
N = height(data);
data.fluid = cell( N,1 );   % Empty column init.

for i = 1:N
    fluidNo = dataFluxes.fluidNo(i);
    fluid = Fluid( dataFluids.Model{fluidNo}, dataFluids.Values{fluidNo} );
    data.fluid{i} = fluid;
end
end

%% Basic tests:
function mustBeTableWithFluidNos(data)
assert( height(data) > 0 );
assert(ismember( 'fluidNo', data.Properties.VariableNames ));
end

function mustBeTableOfFluids(data)
assert( height(data) > 0 );
assert(ismember( 'Model', data.Properties.VariableNames ));
assert(ismember( 'Values', data.Properties.VariableNames ));
end





