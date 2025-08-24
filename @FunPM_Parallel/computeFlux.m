function [flux, fluxVec] = computeFlux( obj, hGrad, fluid )
% Gives the flux of fluid through the medium.
%
% Result:
%   flux .. [m/s] Total (macroscopic) volumetric flux.
%   fluxVec ..    Row vector of partial fluxes, flux=sum(fluxVec).
% Given:
%   hGrad .. [1]   Hydraulic gradient.
%   fluid ..       Fluid characterization, see @Fluid.

% Notes:
% ! The obj.WeightsMeaning is explained below.
% ! The fluid.computeTubeFlux(pGrad,...) is called.
%   Heads are converted to pressure here.
%   (As in computeTubeFlux(), the flux has the same sign as hGrad.)

arguments
    obj FunPM_Parallel
    hGrad {mustBeNumeric,mustBeScalarOrEmpty}
    fluid Fluid 
end
pGrad = obj.convertHtoP(hGrad);

% Each capillary corresponds to one effective radius Rj [m]:
assert(strcmp( obj.Model, 'uniform cylindrical' )); 

% All capillaries have the same tortuosity tau [1]:
assert(strcmp( obj.TortuosityModel, 'uniform' ));
tau = obj.Params.tau;  
  assert( tau>0 );
neff = obj.Params.neff;
  assert( neff>0 );

rVec = obj.Params.radii;
wVec = obj.Params.weights;
  assert( isrow(rVec) && isrow(wVec) && length(rVec)==length(wVec) );

M = length( rVec );

% Four variants/meanings of weights are implemented below. 
% Note: They are mathematically equivalent and can be transformed
% one-to-another using convertWeightsMeaning().
switch obj.WeightsMeaning
% TODO: copy notation from CB_flux_fluidno.m() and from the paper.
    case 'counting'
        % An intuitive 'counting' formulation:
        % Capillary tubes are counted per unit (macroscopic) cross-section.
        % Total flux is the sum of discharges of all tubes.
        %TODO:
        %   v = sum_j(  Q(R_j) * wCount_j  )
        % where
        %   Q(R_j) = volumetric discharge of single capillary
        %   wCount_j = number of tubes per unit cross-section
        WCountVec = wVec;
        QVec = NaN(1,M);
        for j = 1:M
            QVec(j) = fluid.computeTubeFlux( pGrad/tau, rVec(j) ) ...
                * pi*rVec(j)^2;
        end
        fluxVec = QVec .* WCountVec;

    case {'volumetric','relative volumetric'}
        % 'Volumetric weights' wVolume_j represents volume of the tubes 
        % in unit macroscopic vol. It is related to wCount_j by 
        %   wVolume = tau*pi*R^2 wCounting. 
        % The total flux is thus written as:
        %   v = sum_j( QperVol(R_j)/tau * wVolume_j ) 
        % where 
        %   QperVol(R) = Q(R) (see above) / pi*R^2*tau.
        % The effective porosity sum(wVolumeVec) should approximate neff.
        % !Note! obj.Params.neff is ignored in total flux computation. 
        %
        % Relative volumetric weights: 
        % The above wVolume / obj.Params.neff.
        % That means the sum() should be approximately 1.
        switch obj.WeightsMeaning
            % WVolume = tau*pi*R^2*WCount, WRelVolume = WVolume / neff
            case 'volumetric', WVolumeVec = wVec;
            case 'relative volumetric', WVolumeVec = wVec * neff;
        end
        QPerVolVec = NaN(1,M);
        for j = 1:M
            QPerVolVec(j) = fluid.computeTubeFlux( pGrad/tau, rVec(j) )...
                / tau;
        end
        fluxVec = QPerVolVec .* WVolumeVec;

    case 'relative flux'
        % 'Relative flux' weights represent the amount of capillary
        % tubes by their contribution to the total flux of reference fluid 
        % (any newtonian fluid). 
        % I.e.
        %   v = v_Ref * sum_j( Q(R_j)/Qref(R_j) * wRelFlux_j ).
        % Note that the effective porosity is thus equal to:
        %   wVolume = v_Ref * wRelFlux * ( Q(R)/Qref(R) ) / ( QperVol(R) )
        %           = v_Ref * wRelFlux * pi*tau*R^2/Qref(R).
        %   wCount = wRelFlux * v_Ref/Qref(R).
        % (Not used here, see convertWeightsMeaning().)
        WRelFluxVec = wVec;
        referenceFluid = obj.Params.referenceFluid;
        referenceFlux = obj.Params.referenceK * hGrad;  %TODO: check!!
        relFluxVec = NaN(1,M);
        for j = 1:M
            relFluxVec(j) = fluid.computeTubeFlux( pGrad/tau, rVec(j) ) ...
                /  referenceFluid.computeTubeFlux( pGrad/tau, rVec(j) );
        end
        fluxVec = referenceFlux * relFluxVec .* WRelFluxVec;

    otherwise
        error('Ejhle!');
end

flux = sum( fluxVec );
assert( ~isnan(flux) );

end
