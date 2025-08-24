function hGradMat = invertHGradMat( obj, fluxVec, fluidVec, hGradInitMat )
% Gives the fluxes for (fluxVec,fluidVec) input values.
% Note: col*row = matrix, (row*any=any*col=row)&(N=N or one is scalar)

arguments
    obj FunPM
    fluxVec {mustBeVector,mustBeNumeric}
    fluidVec {mustBeVector,mustBeUnderlyingType(fluidVec,'Fluid')}
    hGradInitMat {mustBeMatrix,mustBeNumeric}
end

if isrow(fluxVec) || iscolumn(fluidVec)
    nFlux = length(fluxVec);
    nFluid = length(fluidVec);
    nBoth = max( nFlux, nFluid );
    assert( isvector(hGradInitMat) );
    assert( length(hGradInitMat)==max(nFlux,nFluid) );

    if nFlux == nFluid         % row*any or any*col
        hGradMat = nan(1,nBoth);
        for iBoth = 1:nBoth
            hGradMat(iBoth) = invertHGrad( obj,...
                fluxVec(iBoth), fluidVec(iBoth), hGradInitMat(iBoth) );
        end
    elseif nFluid == 1          % any*1
        hGradMat = nan(1,nBoth);
        for iBoth = 1:nFlux
            hGradMat(iBoth) = invertHGrad( obj,...
                fluxVec(iBoth), fluidVec(1), hGradInitMat(iBoth) );
        end
    else 
        assert( nFlux == 1);   % 1*any
        hGradMat = nan(1,nBoth);
        for iBoth = 1:nFluid
            hGradMat(iBoth) = invertHGrad( obj,...
                fluxVec(1), fluidVec(iBoth), hGradInitMat(iBoth) );
        end
    end
else    % col*row
    nFlux = length(fluxVec);
    nFluid = length(fluidVec);

    hGradMat = nan(nFlux,nFluid);
    assert( height(hGradInitMat)==nFlux && width(hGradInitMat)==nFluid );
    for iFlux = 1:nFlux
        for iFluid = 1:nFluid
            hGradMat(iFlux,iFluid) = ...
                invertFlux( obj,...
                    fluxVec(iFlux), fluidVec(iFluid), ...
                    hGradInitMat(iFlux,iFluid) );
        end
    end
end
end
