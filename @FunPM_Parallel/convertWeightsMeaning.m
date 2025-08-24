function obj = convertWeightsMeaning( obj, newWeightsMeaning )
% Updates obj.Params using newWeightsMeaning.
% Note: the functional behaviour of PM should remain the same.

%TODO CHECK: Note: 
%   to compute 'volumetric', Params.neff is important,
%   to interpret 'relative flux', Params.referenceK is important,
%   to work with 'relative flux', Params.tau is important.


arguments
    obj FunPM_Parallel
    newWeightsMeaning {mustBeText,mustBeMember(newWeightsMeaning,{...
            'counting',           ... Number of tubes per unit macroscopic cross-section.
            'volumetric',         ... Volume of tubes per unit macr. volume.
            'relative volumetric',... Volume of tubes per total volume of tubes.
            'relative flux'       ... Relative part of the flux for reference fluid.
            })} = 'volumetric'
end

assert(strcmp( obj.Model, 'uniform cylindrical' ));
assert(strcmp( obj.TortuosityModel, 'uniform' ));
tau = obj.Params.tau;
  assert( tau > 0 );
neff= obj.Params.neff;
  assert( neff > 0 );

rVec = obj.Params.radii;
wVec = obj.Params.weights;
  assert( isrow(rVec) && isrow(wVec) && length(rVec)==length(wVec) );
M = length( rVec );

% Partial fluxes for reference fluid:
fluid = obj.Params.referenceFluid;
testHGrad = 1; % the value should be irrelevant
testPGrad = testHGrad * obj.convertHtoP( testHGrad );
  assert(isapprox( fluid.computeTubeFlux(testPGrad*1e-2,1e-4) *1e2,...
                   fluid.computeTubeFlux(testPGrad*1e2 , 1e-4)*1e-2, 'tight'),...
                   'Reference fluid should be newtonian.');
testVRef = obj.Params.referenceK * testHGrad;

QVec = nan(1,M); % Single tube's discharge.
for j = 1:M
    QVec(j) = fluid.computeTubeFlux( testPGrad / tau, rVec(j) )...
        * pi*rVec(j)^2;
end

% Functional tubes volumes:
singleVolumeVec = tau * pi*rVec.^2;

% Compute all weights variants:
switch obj.WeightsMeaning
    case 'counting'

        wCountVec = wVec;

        wVolumeVec = singleVolumeVec .* wCountVec;

        %wRelVolVec = wVolumeVec / sum(wVolumeVec); % That would assume correct neff!
        wRelVolVec = wVolumeVec / neff; % If sum(wVolumeVec) ~= neff, then sum(wRelVolVec) ~= 1.

        wRelFluxVec = QVec .* wCountVec;
        % This would work if wCountVec would be compatible with referenceK:
        % wRelFluxVec = wRelFluxVec / sum(wRelFluxVec);
        wRelFluxVec = wRelFluxVec / testVRef;

    case {'volumetric','relative volumetric'}
        
        switch obj.WeightsMeaning
            case 'volumetric'
                wVolumeVec = wVec; 
            case 'relative volumetric'
                assert( isapprox( sum(wVec), 1, 'veryloose' ),...
                    'Given relative volume weights should sum to 1.');
                wVolumeVec = wVec * neff;
        end

        wCountVec = wVolumeVec ./ singleVolumeVec;

        %wRelVolVec = wVolumeVec / sum(wVolumeVec); % That would assume correct neff!
        wRelVolVec = wVolumeVec / neff; % If sum(wVolumeVec) ~= neff, then sum(wRelVolVec) ~= 1.

        wRelFluxVec = QVec .* wCountVec;
        % This would work if wCountVec would be compatible with referenceK:
        % wRelFluxVec = wRelFluxVec / sum(wRelFluxVec);
        wRelFluxVec = wRelFluxVec / testVRef;

    case 'relative flux'

        wRelFluxVec = wVec;
        %TODO: check this:
        %assert( isapprox( sum(wVec), 1, RelativeTolerance=0.1 ),...
        %    'Given relative flux weights should sum to 1.');

        wCountVec = testVRef * wRelFluxVec ./ QVec;

        wVolumeVec = singleVolumeVec .* wCountVec;
   
        %wRelVolVec = wVolumeVec / sum(wVolumeVec); % That would assume correct neff!
        wRelVolVec = wVolumeVec / neff; % If sum(wVolumeVec) ~= neff, then sum(wRelVolVec) ~= 1.

    otherwise
        error('Ejhle!')
end

% Choose the one:
obj.WeightsMeaning = newWeightsMeaning;
switch newWeightsMeaning
    case 'counting'
        obj.Params.weights = wCountVec;
    case 'volumetric'
        obj.Params.weights = wVolumeVec;
    case 'relative volumetric'
        obj.Params.weights = wRelVolVec;
    case 'relative flux'
        obj.Params.weights = wRelFluxVec;
    otherwise
        error('Ejhle!')
end
end






