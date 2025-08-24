function [default,lower,upper] = defineDOFsConstraints(obj)
% Defines default/minimal/maximal values of DOFs.

arguments
    obj FunPM_Parallel
end

% PARAMETERS, CONSTANTS:
    % For effective porosity:
    NEFF_DEFAULT = 0.55;    % Default effective porosity value.
    NEFF_UPPER = 1.0;
    NEFF_LOWER = 0.1;
    % For weights:
    WEIGHT_LOWER = 0.;    % (>=0) Lower bound for weights.
    % For pore radii:
    R_M_DEFAULT = 1e-5; % Default value for the largest pore size [m].
    R_M_LOWER = 1e-9;   % Lower bound for the largest pore size [m].
    R_M_UPPER = 1e-2;   % Upper bound for the largest pore size [m].
    %R_ALL_LOWER = 1e-10; % Smallest pore size [m].
    R_TOTAL_RATIO_DEFAULT = 10; % Default value for R_M/R_1 span.
    R_RATIO_LOWER = 1.05; % Lower bound for R_2/R_1(etc).
    R_RATIO_UPPER = 1e2;  % Upper bound for R_2/R_1(etc).
    
DOFsModel = obj.DOFsModel;

% Effective porosity can be added as the last DOF:
appendDefault = []; appendUpper = []; appendLower = [];
if length(DOFsModel)>6 && strcmp( DOFsModel(end-5:end), ', neff' )

    appendDefault = [ NEFF_DEFAULT, appendDefault ];
    appendUpper = [ NEFF_UPPER, appendUpper ]; 
    appendLower = [ NEFF_LOWER, appendLower ];

    DOFsModel = DOFsModel(1:end-6); % Without ', neff'.

end

% Weights differ in meaning:
M = obj.DOFsParams.M;
oneWeightLower = WEIGHT_LOWER; % In every case.
switch obj.WeightsMeaning
    case 'counting'
        oneWeightDefault = 1;
        oneWeightUpper = Inf;
    case 'volumetric'
        oneWeightDefault = NEFF_DEFAULT / M;
        oneWeightUpper = 1;
    case {'relative flux','relative volumetric'}
        oneWeightDefault = 1 / NEFF_DEFAULT;
        oneWeightUpper = 1;
    otherwise
        error('Ejhle!')
end

% Without or after removing neff:
switch DOFsModel
    case {'weights','ANA-1'}
        % DOFs = weights = [w_1,...,w_M]. Pore radii given.
        assert( M == length(obj.Params.radii) );
        default = repmat( oneWeightDefault, 1,M );
        lower = repmat( oneWeightLower, 1,M );
        upper = repmat( oneWeightUpper, 1,M );
    case {'radii', 'ANA-2'}
        % DOFs = radii = [r_M,r_M/r_M-1,...,r_2/r_1]. Weights given.
        assert( M == length(obj.Params.weights) );
        assert( M > 1 );
        default = [ R_M_DEFAULT, ...
            repmat( R_TOTAL_RATIO_DEFAULT^(1/(M-1)), 1,M-1 )];
        lower = [ R_M_LOWER, repmat( R_RATIO_LOWER, 1,M-1 )];
        upper = [ R_M_UPPER, repmat( R_RATIO_UPPER, 1,M-1 )];
    case {'outer radii, inner weights','ANA-4'}
        % DOFs = [w_2,...,w_(M-1),r_M,r_M/r_1]
        assert( M > 2 );
        default = [ repmat( oneWeightDefault, 1,M-2 ),...
            R_M_DEFAULT, R_TOTAL_RATIO_DEFAULT ];
        lower = [ repmat( oneWeightLower, 1,M-2 ),...
            R_M_LOWER, R_RATIO_LOWER^(M-1) ];
        upper = [ repmat( oneWeightUpper, 1,M-2 ),...
            R_M_UPPER, R_RATIO_UPPER^(M-1) ];
    otherwise
        error('Ejhle!')
end

% Append effective porosity, if applicable:
default = [ default, appendDefault ];
lower = [ lower, appendLower ];
upper = [ upper, appendUpper ];

end
