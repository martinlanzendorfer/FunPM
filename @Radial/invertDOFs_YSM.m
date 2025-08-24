function [fPM,dofs,res] = invertDOFs_YSM( obj, fPM, ...
            dofsInit, dataHDiffs, fluidValues )
% Finds the FunPM DOFs that best fit the data (HDifss and fluids)
% using the modified YSM method (for one H-B fluid).
%
% Result: at the end, invertDOFs() is called and its results given.
% Given:
%   fPM .. FunPM medium. Assumed with "weights" DOFs model. 
%   dofsInit .. Initial values of DOFs (or empty).
%   dataHDiffs .. Table of observed discharge & total hDiff data:
%       .Q .. [m2/s] Specific discharge (as in computeHGrads() args).
%       .hTotalDiff .. [m] Hydraulic difference (as in computeHGrads() results).
%       .fluidNo .. Reference to dataFluids.
%   fluidValues .. Fluid "H-B" model parameter values.

arguments
    obj Radial
    fPM FunPM
    dofsInit {mustBeNumericVectorOrEmpty}
    dataHDiffs {mustBeTableOfTotalDiffs}
    fluidValues (1,3) double
end

% Create one-row dataFluids table for invertDOFs():
dataFluids = table();
dataFluids.fluidNo = 1;
dataFluids.Model = {'H-B'};
dataFluids.Values = {fluidValues};

% Check that fPM is correct model:
assert(strcmp( fPM.DOFsModel, 'weights' ));
M = fPM.DOFsParams.M; assert( M > 1 );

% Read:
tau0 = 1e-3 * fluidValues(3); % tau0 given in mPa, see @Fluid.viscosity().
n = fluidValues(2); % fluid power-law index
r1 = obj.rVec(1);
r2 = obj.rVec(end);
%QVec = dataHDiffs.Q;
PdiffVec = fPM.constGRho * dataHDiffs.hTotalDiff;

% Compute Rmin,Rmax estimates:
% ...Assumed without verifying that Q1 is "very small" (Q0 would be 0).
Rmax = 2*tau0 / PdiffVec(1) * ( r2 - r1 ); 
    assert( Rmax > 0 );

% ...If assumed without verifying that Qend is "large enough" (power-law regime).
  % PMaxGradMin = PdiffVec(end) / r2^n * (1-n) / (r2^(1-n)-r1^(1-n));
  % Rmin = 2*tau0 / PMaxGradMin;
  % fprintf('Pore size range determined from data as ( %.3e -- %.3e ).\n',...
  %     Rmin, Rmax );
% ...However, Rmin should be rather tight, so computing better:
RELTOL_N = 0.25; % <--- PARAMS
  QVec = dataHDiffs.Q;
  HVec=dataHDiffs.hTotalDiff;
  isPowerLaw = zeros(1,length(QVec));
  isPowerLaw(2:end) = log( HVec(2:end)./HVec(1:end-1) )./log( QVec(2:end)./QVec(1:end-1) )...
      > (1-RELTOL_N) * n;
  PdiffMax = max( PdiffVec(~isPowerLaw) );
PMaxGradMin = PdiffMax / r2^n * (1-n) / (r2^(1-n)-r1^(1-n));
Rmin = 2*tau0 / PMaxGradMin;

    assert( Rmin > 0 );
    assert( Rmax > Rmin );
fprintf('Pore size range determined from data as ( %.2f -- %.2f ) [mum]',...
    Rmin*1e6, Rmax*1e6 );

fprintf(', corresponds to %d (out of %d) observations.\n',...
    sum( ~isPowerLaw ), length(isPowerLaw) );

% Take log-equidistant set of pore sizes:
radii = Rmin * (Rmax/Rmin).^((0:M-1)/(M-1));
fPM.Params.radii = radii;

[fPM,dofs,res] = obj.invertDOFs( fPM, dofsInit, dataHDiffs, dataFluids );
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

assert( isnumeric(data.Q) );
%assert( sum( data.Q(1:end-1) < data.Q(2:end) )>0.8*height(data),...
%    'Q values required increasing.'); % Q should be in general increasing
end