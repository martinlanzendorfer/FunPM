function obj = parseDOFs( obj, dofs )
% Updates obj.Params by given degrees-of-freedom values.
%
% Result:
%   obj.Params get updated
% Given:
%   dofs .. vector of DOFs
%   (obj.DOFsModel, obj.DOFsParams .. important parameters).
arguments
    obj FunPM_Parallel
    dofs {mustBeNumeric,mustBeVector}
end

DOFsModel = obj.DOFsModel;

% Effective porosity can be added as the last DOF:
if length(DOFsModel)>6 && strcmp( DOFsModel(end-5:end), ', neff' )
    assert( dofs(end) > 0 );
    obj.Params.neff = dofs(end);

    % NOTE: Input dof is reduced & DOFsModel text is reduced:
    dofs = dofs(1:end-1);
    DOFsModel = DOFsModel(1:end-6); % Without ', neff'.
end

% Without or after removing neff:
switch DOFsModel
    case {'weights','ANA-1'}
        % DOFs = weights = [w_1,...,w_M]. Pore radii given.
        M = length(obj.Params.radii);
        assert( length(dofs) == M );
        obj.Params.weights = dofs;
    case {'radii','ANA-2'}
        % DOFs = radii = [r_M,r_M/r_M-1,...,r_2/r_1]. Weights given.
        M = length(obj.Params.weights);
        assert( length(dofs) == M );
        
        rVec = nan(1,M);
        rVec(M) = dofs(1);
        for j = 2:M
            jback = M + 1 - j;
            rVec(jback) = rVec(jback+1) / dofs(j);
        end
        obj.Params.radii = rVec;
    case {'outer radii, inner weights','ANA-4'}
        % DOFs = [w_2,...,w_(M-1),r_M,r_M/r_1]
        M = obj.DOFsParams.M;
          assert( M > 2 );
        assert( length(dofs) == M );

        rVec = nan(1,M);
        wVec = nan(1,M);

        wVec(1) = obj.DOFsParams.outerWeights(1);
        wVec(M) = obj.DOFsParams.outerWeights(2);
        wVec(2:M-1) = dofs(1:M-2);

        rM = dofs(M-1);
        r1 = rM / dofs(M);
        rVec(1:M) = exp( linspace( log(r1), log(rM), M ) );

        obj.Params.radii = rVec;
        obj.Params.weights=wVec;
        
    otherwise
        error('Ejhle!')
end
end


