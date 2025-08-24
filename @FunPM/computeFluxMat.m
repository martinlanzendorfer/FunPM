function fluxMat = computeFluxMat( obj, hGradVec, fluidVec )
% Gives the fluxes for (hGradVec,fludVec) input values.
% Note: col*row = matrix, (row*any=any*col=row)&(N=N or one is scalar)

arguments
    obj FunPM_Parallel
    hGradVec {mustBeVector,mustBeNumeric}
    fluidVec {mustBeVector,mustBeUnderlyingType(fluidVec,'Fluid')}
end

if isrow(hGradVec) || iscolumn(fluidVec)
    nHGrad = length(hGradVec);
    nFluid = length(fluidVec);

    if nHGrad == nFluid         % row*any or any*col
        nBoth = nHGrad;
        fluxMat = nan(1,nBoth);
        for iBoth = 1:nBoth
            fluxMat(iBoth) = computeFlux( obj, hGradVec(iBoth), fluidVec(iBoth) );
        end
    elseif nFluid == 1          % any*1
        fluxMat = nan(1,nHGrad);
        for iHGrad = 1:nHGrad
            fluxMat(iHGrad) = computeFlux( obj, hGradVec(iHGrad), fluidVec(1) );
        end
    else 
        assert( nHGrad == 1);   % 1*any
        fluxMat = nan(1,nFluid);
        for iFluid = 1:nFluid
            fluxMat(iFluid) = computeFlux( obj, hGradVec(1), fluidVec(iFluid) );
        end
    end
else    % col*row
    nHGrad = length(hGradVec);
    nFluid = length(fluidVec);

    fluxMat = nan(nHGrad,nFluid);
    for iHGrad = 1:nHGrad
        for iFluid = 1:nFluid
            fluxMat(iHGrad,iFluid) = ...
                computeFlux( obj, hGradVec(iHGrad), fluidVec(iFluid) );
        end
    end
end
end

