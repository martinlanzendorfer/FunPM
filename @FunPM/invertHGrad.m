function hGrad = invertHGrad( obj, flux, fluid, hGradInit )
% By inverting computeFlux(), computes gradient for given flux.
%
% Result: 
%   hGrad .. [1]    Hydraulic gradient.
% Given:
%   flux .. [m/s]   Total (macroscopic) volumetric flux.
%   fluid ..        Fluid characterization, see @Fluid.

arguments
    obj FunPM
    flux {mustBeNumeric,mustBeScalarOrEmpty}
    fluid Fluid
    hGradInit {mustBeNumeric}
end

% Define the anonymous residual function to be minimized:
f = @(hGrad) flux - computeFlux( obj, hGrad, fluid );

% Easy fzero root finding:
hGrad = fzero( f, hGradInit );

end



