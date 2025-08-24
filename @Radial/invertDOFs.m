function [fPM,dofs,res] = invertDOFs( obj, fPM, ...
            dofsInit, dataHDiffs, dataFluids, options )
% Finds the FunPM DOFs that best fit the data (HDifss and fluids).
%
% Result:
%   fPM,dofs .. DOFs computed and FunPM object updated, obj=parseDOFs(dofs).
%   res .. Residual vector (see residualOfTotalDiffs()).
% Given:
%   dofsInit .. Initial values of DOFs (or empty).
%   dataHDiffs .. Table of observed discharge & total hDiff data:
%       .Q .. [m2/s] Specific discharge (as in computeHGrads() args).
%       .hTotalDiff .. [m] Hydraulic difference (as in computeHGrads() results).
%       .fluidNo .. Reference to dataFluids.
%   dataFluids .. Table of fluids used:
%     .Model, .Values .. (See Fluid constructor).
%   options .. 
%     .residualType .. See residualOfTotalDiffs().

arguments 
    obj Radial
    fPM FunPM
    dofsInit {mustBeNumericVectorOrEmpty}
    dataHDiffs {mustBeTableOfTotalDiffs}
    dataFluids {mustBeTableOfFluids}
    options.residualType {mustBeText} ... As in residualOfFluxes().
        = 'simple relative' % Because it is optional with this default there    
end

% Transform fluids into @Fluid objects in the data table:
data = Fluid.assembleFluids( dataHDiffs, dataFluids );

% Define Initial and Upper/Lower constraint values for DOFs:
[dofsInitDefault,dofsLower,dofsUpper] = fPM.defineDOFsConstraints;
if isempty(dofsInit)
    dofsInit = dofsInitDefault;
end
dofsMatrix = []; dofsMatrixRHS = []; % No Ax <= b constrains implemented so far.

% Define the anonymous residual function to be minimized:
f = @(dofs) obj.residualOfTotalDiffs(...
    fPM.parseDOFs(dofs), data, residualType = options.residualType);

% Output:
res = f(dofsInit);
% fprintf('Initial residual: [ (--%.3g--), %.3g ] ~ %.2g.\n',...
%     norm(res(1:end-1)), res(end), norm(res) );
fprintf('Initial residual: %.2e.\n', norm(res));

% Define and solve the nonlinear inverse problem:
lsqnonlinOptions = optimoptions('lsqnonlin',...
    'Display','final-detailed',... %'iter',
    'Algorithm','trust-region-reflective',...
    ...'Algorithm','levenberg-marquardt',...
    ...'Algorithm','interior-point',...
    ...'MaxIterations',3e2,'MaxFunctionEvaluations',3e3,...
    ...'FunctionTolerance',1e-10,'StepTolerance',1e-10,'OptimalityTolerance',1e-10 ...
    ...'Algorithm','levenberg-marquardt','InitDamping',1e2,...
    'PlotFcn',{'optimplotfirstorderopt','optimplotresnorm','optimplotstepsize'},...
    'MaxIterations',1e2,'MaxFunctionEvaluations',1e4,...
    ...'FunctionTolerance',1e-10,'StepTolerance',1e-10,'OptimalityTolerance',1e-8 ...
    'FunctionTolerance',1e-8,'StepTolerance',1e-8,'OptimalityTolerance',1e-3 ...
    );
if isempty(dofsMatrix)
    dofs = lsqnonlin( f, dofsInit, dofsLower, dofsUpper, lsqnonlinOptions );
else
    dofs = lsqnonlin( f, dofsInit, dofsLower, dofsUpper,...
        dofsMatrix, dofsMatrixRHS, [],[],[], lsqnonlinOptions );
end

% Output:
res = f(dofs);
fPM = fPM.parseDOFs(dofs);
% fprintf('Final residual: [ (--%.3g--), %.3g ] ~ %.2g.\n',...
%     norm(res(1:end-1)), res(end), norm(res) );
fprintf('Final residual: %.2e.\n', norm(res));

end


%% Basic tests:

function mustBeNumericVectorOrEmpty( vec )
if ~isempty(vec)
    assert( isnumeric(vec) );
    assert( isvector(vec) );
end
end

function mustBeTableOfTotalDiffs(data)
assert( istable(data) );
assert( height(data) > 0 );
assert( ismember( 'Q', data.Properties.VariableNames ),...
    'Data table requires "Q" column.');
assert( ismember( 'hTotalDiff', data.Properties.VariableNames ),...
    'Data table requires "hTotalDiff" column.');
assert( ismember( 'fluidNo', data.Properties.VariableNames ),...
    'Data table requires "fluidNo" column.');
end

function mustBeTableOfFluids(data)
assert( istable(data) );
assert( height(data)>0 );
assert( ismember( 'Model', data.Properties.VariableNames ),...
    'Data table requires "Model" column.');
assert( ismember( 'Values', data.Properties.VariableNames ),...
    'Data table requires "Values" column.');
end
