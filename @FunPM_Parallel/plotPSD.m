function [x,y] = plotPSD( obj, options )
% Plots the functional PSD of the medium.
% Result: x,y .. row vectors of x or y coordinates of plotted points.
%
% Options:
%   Interval = [rMin,rMax], default from data
%   Scaling = { 'log', 'lin' }, default 'log'
%   Type = {'cumulative','discrete freq.'}, default 'cumulative'

arguments
    obj FunPM_Parallel
    options.Interval {mustBePositiveIntervalOrEmpty} = []
    options.Scaling {mustBeMember(options.Scaling,{'log','lin'})} = 'log'
    options.Type {mustBeMember(options.Type,{...
        'cumulative',...
        'discrete freq', ...
        'discrete freq wide',...
        'continuous freq','continuous /dR','continuous /dlogR'...
        })} = 'cumulative'
    options.Plot {mustBeText} = ''
    options.PlotColor = [];
end
if isempty(options.Interval)
    options.Interval = rangeAround( obj.Params.radii, options.Scaling );
end

rVec = obj.Params.radii;
wVec = obj.Params.weights;
M = length(rVec);
  assert( M == length(wVec) );
  % assert( M>1 );
  mustBePositiveNondecreasing(rVec);

rMin = options.Interval(1);
rMax = options.Interval(2);
% Warn if interval not outside range:
noOfRadiiBelow = sum( rVec < rMin );
noOfRadiiAbove = sum( rVec > rMax );
if noOfRadiiBelow + noOfRadiiAbove > 0
    fprintf('Note: %d radii are below and %d radii are above given range.\n',...
        noOfRadiiBelow, noOfRadiiAbove );
end

% Scale weights:
switch options.Type(end-3:end)
    case ' /dR'
        dRVec = 0.5*( rVec(3:end) - rVec(1:end-2) );
        dRVec = dRVec( [1,1:M-2,M-2] );
        wVec = wVec ./ dRVec;
    case 'logR'
        dRVec = 0.5*( log(rVec(3:end)) - log(rVec(1:end-2)) );
        dRVec = dRVec( [1,1:M-2,M-2] );
        wVec = wVec ./ dRVec;
end

% Preparing the plot:
% All rVec,wVec values are plotted, whether in the range or not.
%TODO: midpoints
switch options.Type
    case 'cumulative'
        x = nan(1, 2*M+2 );
        y = x;

        x(1) = rMin;
        y(1) = 0;

        y(2) = 0;
        for j = 1:M
            R = max( rMin, min( rMax, rVec(j) ) );
            W = sum( wVec(1:j) );
            x(2*j) = R;     x(2*j+1) = R;
                            y(2*j+1) = W;     y(2*j+2) = W;
        end
        x(2*M+2) = rMax;
    case 'discrete freq'
        x = nan(1, 3*M+2 );
        y = x;

        x(1) = rMin;
        y(1) = 0;
        for j = 1:M
            R = max( rMin, min( rMax, rVec(j) ) );
            W = wVec(j);
            x(3*j-1) = R;     x(3*j) = R;     x(3*j+1) = R;
            y(3*j-1) = 0;     y(3*j) = W;     y(3*j+1) = 0;
        end
        x(3*M+2) = rMax;
        y(3*M+2) = 0;
    case 'discrete freq wide'

        % Rescale, such that columns have width in log space:
        if strcmp( options.Scaling,'log' )
            rVec = log(rVec); 
        end

        x = nan(1, 4*M+2 );
        y = x;
        remove = false(1, 4*M+2 );

        % Define the width of columns:
        dR = 0.5 * min( rVec(2:end) - rVec(1:end-1) );
          assert( dR > 0 );
        rMin = min( rMin, rVec(1)-dR );
        rMax = max( rMax, rVec(M)+dR );

        % Join adjacent columns if close to each other:
        JOINTOL = 0.2*dR;

        x(1) = rMin;
        y(1) = 0;
        for j = 1:M
            R = max( rMin, min( rMax, rVec(j) ) );
            W = wVec(j);
            
            x(4*j-2) = R-dR; x(4*j-1) = R-dR; x(4*j) = R+dR; x(4*j+1) = R+dR;
            y(4*j-2) = 0;    y(4*j-1) = W;    y(4*j) = W;    y(4*j+1) = 0;
            if j>1  &&  x(4*j-2)-x(4*j-3) < JOINTOL  % columns close enough
                remove(4*j-3) = true; 
                remove(4*j-2) = true;
            end                
        end
        x(4*M+2) = rMax;
        y(4*M+2) = 0;

        x = x(~remove);
        y = y(~remove);

        % Rescale back!
        if strcmp( options.Scaling,'log' )
            rVec = exp(rVec); % yes, it is unused, but...
            x = exp(x);
        end

    case {'continuous freq','continuous /dR','continuous /dlogR'}
        x = nan(1, M+4);
        y = x;
         
        x(1) = rMin;    x(2) = max( rMin, rVec(1) );
        y(1) = 0;       y(2) = 0;
        for j = 1:M
            R = max( rMin, min( rMax, rVec(j) ) );
            W = wVec(j);
            x(j+2) = R;
            y(j+2) = W;
        end
        x(M+3) = min( rMax, rVec(M) );  x(M+4) = rMax;
        y(M+3) = 0;                     y(M+4) = 0;
    otherwise
        error('Ejhle!')
end

% The plotting.
if ~strcmp( options.Plot, 'no plot')
    if isempty( options.PlotColor )
        plot( 1e6*x, y, options.Plot );
    else
        plot( 1e6*x, y, options.Plot, 'Color', options.PlotColor );
    end
    xlabel('pore radius [$\mu$m]','Interpreter','latex');
    set(gca, 'XScale', options.Scaling);
    subtitle(obj.WeightsMeaning);
end
end

function interval = rangeAround( vec, scaling )
ADDED = 0.1;
interval = [NaN,NaN];

mustBePositiveNondecreasing(vec);
if strcmp(scaling,'log'), vec = log(vec); end           % Rescale.
interval(1) = min(vec) - ADDED*( max(vec)-min(vec) );
interval(2) = max(vec) + ADDED*( max(vec)-min(vec) );
if strcmp(scaling,'log'), interval = exp(interval); end % Rescale back.

end

function mustBePositiveIntervalOrEmpty( interval )
if ~isempty(interval)
    assert( interval(1) > 0 );
    assert( interval(2) > interval(1) );
end
end

function mustBePositiveNondecreasing( vec )
% assert( length(vec) > 1 );
assert( ~any(   vec(1:end-1) > vec(2:end)   ) );
end





