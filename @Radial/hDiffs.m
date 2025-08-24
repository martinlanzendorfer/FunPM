function [hTotalDiff,hDiffVec,hVec] = hDiffs( obj, hGradVec )
% Translates local gradients into hydraulic differences.
%
% Given:
%   hGradVec .. If empty, obj.hGradVec is used.
% Result:
%   hDiff .. Hydraulic difference (inner-outer rad) [m].
%   hDiffVec .. Local differences (between rVec points).
%   hVec .. Local hydraulic heads (in rVec points).
% Sign convention:
%   for Q>0 fluxes positive, local hGradVec (!)positive, but
%   hDiffVec negative, hVec decreasing to 0, hDiff positive.

arguments
    obj Radial
    hGradVec {mustBeRowVectorOrEmpty} = [];
end
if isempty(hGradVec)    % If not given, use the stored hGradVec.
    hGradVec = obj.hGradVec;
end

K = length(obj.rVec);
assert( length(hGradVec) == K-1 );

rDiffVec = obj.rVec(2:end) - obj.rVec(1:end-1);
hDiffVec = - hGradVec .* rDiffVec;

hVec = zeros(1,K);
for i = 1 : K-1
    hVec(i+1) = hVec(i) + hDiffVec(i);
end
hTotalDiff = hVec(1) - hVec(end);
hVec = hVec + hTotalDiff; % Shifted to nonnegative values (if hGradVec nonnegative).

end

function mustBeRowVectorOrEmpty(x)
    if ~isempty(x)
        assert( isvector(x), 'Input (if given) must be a vector.' );
        assert( isrow(x), 'Input (if given) must be a row vector.' );
    end
end
