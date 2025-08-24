function [obj,dofs,res] = invertDOFs( obj, ...
    dofsInit, dataFluxes, dataFluids, options )
% Finds the DOFs that best fits the data (fluxes and fluids).
%
% Result:
%   obj,dofs .. DOFs computed and FunPM object updated, obj=parseDOFs(dofs).
%   res .. Residual vector (see residualOfFluxes).
% Given:
%   dofsInit .. Initial values of DOFs (or empty).
%   dataFluxes .. Table of observed flux data (see computeFlux):
%     .hGrad .. [1] Hydraulic gradient.
%     .flux .. [m/s] Observed flux.
%     .fluidNo .. Reference to dataFluids.
%   dataFluids .. Table of fluids used:
%     .Model, .Values .. (See Fluid constructor).
%   options .. 
%     .residualType .. See residualOfFluxes().

arguments
    obj FunPM
    dofsInit {mustBeNumericVectorOrEmpty}
    dataFluxes {mustBeTableOfFluxes(dataFluxes)}
    dataFluids {mustBeTableOfFluids(dataFluids)}
    options.residualType {mustBeText} ... As in residualOfFluxes().
        = 'simple relative' % Because it is optional with this default there.
end

% Transform fluids into @Fluid objects in the data table:
data = Fluid.assembleFluids( dataFluxes, dataFluids );

% Define Initial and Upper/Lower constraint values for DOFs:
[dofsInitDefault,dofsLower,dofsUpper] = obj.defineDOFsConstraints;
if isempty(dofsInit)
    dofsInit = dofsInitDefault;
end
dofsMatrix = []; dofsMatrixRHS = []; % No Ax <= b constrains implemented so far.

% Define the anonymous residual function to be minimized:
f = @(dofs)residualOfFluxes(...
    parseDOFs(obj,dofs), data, residualType = options.residualType);

% Output:
res = f(dofsInit);
fprintf('Initial residual: [ (--%.3g--), %.3g ] ~ %.2g.\n',...
    norm(res(1:end-1)), res(end), norm(res) );

% Define and solve the nonlinear inverse problem:
lsqnonlinOptions = optimoptions('lsqnonlin',...
    'Display','final-detailed',... %'iter',
    ...'Algorithm','trust-region-reflective',...
    ...'Algorithm','levenberg-marquardt',...
    ...'Algorithm','interior-point',...
    ...'MaxIterations',3e2,'MaxFunctionEvaluations',3e3,...
    ...'FunctionTolerance',1e-10,'StepTolerance',1e-10,'OptimalityTolerance',1e-10 ...
    'Algorithm','levenberg-marquardt','InitDamping',1e2,...
    'PlotFcn',{'optimplotfirstorderopt','optimplotresnorm','optimplotstepsize'},...
    'MaxIterations',5e2,'MaxFunctionEvaluations',1e4,...
    ...'FunctionTolerance',1e-10,'StepTolerance',1e-10,'OptimalityTolerance',1e-8 ...
    'FunctionTolerance',1e-10,'StepTolerance',1e-88,'OptimalityTolerance',1e-8 ...
    );
if isempty(dofsMatrix)
    dofs = lsqnonlin( f, dofsInit, dofsLower, dofsUpper, lsqnonlinOptions );
else
    dofs = lsqnonlin( f, dofsInit, dofsLower, dofsUpper,...
        dofsMatrix, dofsMatrixRHS, [],[],[], lsqnonlinOptions );
end

% Output:
res = f(dofs);
obj = obj.parseDOFs(dofs);
fprintf('Final residual: [ (--%.3g--), %.3g ] ~ %.2g.\n',...
    norm(res(1:end-1)), res(end), norm(res) );

end


%% Basic tests:
function mustBeNumericVectorOrEmpty( vec )
if ~isempty(vec)
    assert( isnumeric(vec) );
    assert( isvector(vec) );
end
end

function mustBeTableOfFluxes(data)
assert( istable(data) );
assert( height(data) > 0 );
assert(ismember( 'hGrad', data.Properties.VariableNames ));
assert(ismember( 'flux', data.Properties.VariableNames ));
assert(ismember( 'fluidNo', data.Properties.VariableNames ));
end

function mustBeTableOfFluids(data)
assert( istable(data) );
assert( height(data) > 0 );
%TODO: assert(ismember('Model', data ));
%TODO: assert(ismember('Params', data ));
end



