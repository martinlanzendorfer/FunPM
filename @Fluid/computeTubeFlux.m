function [flux,mu_eff] = computeTubeFlux( obj, pGrad, R )
% Computes the volumetric flux due to Hagen--Poiseuille flow in a cylindrical tube.
% Note: sign(flux)=sign(pGrad) is adopted here.

arguments (Input)
	obj Fluid
	pGrad (1,1) double % [Pa/m]  Total pressure gradient along the tube.
	R (1,1) double {mustBePositive} % [m]  Tube radius.
end
arguments (Output)
	flux (1,1) double % [m/s]  Volumetric flux = discharge per cross-section = average velocity.
	mu_eff (1,1) double {mustBePositive}	% [mPa.s]  Effective dynamic viscosity 
				            % (defined by equal discharge of a Newtonian fluid).
end

absPGrad = abs(pGrad);
signPGrad = sign(pGrad);

switch obj.Model
    case 'power law'
        mu = 1e-3 * obj.Values(1); % [Pa.s^n] (given in mPa.s^n).
            assert( mu > 0 );        
        n = obj.Values(2);
            assert( n > 0 );

        % v(rho)=n/(n+1)  (Pgrad/2mu)^(1/n)  ( r^{1+1/n} - rho^{1+1/n} )
        % Q = pi * n/(3*n+1) * (0.5*Pgrad/mu)^(1/n) * r^(3+1/n)
        % flux = Q / (pi*r^2)    
        % flux = n/(3*n+1) * ( absPGrad/(2*mu) )^(1/n)
        nu = 1/n-1;
        absFlux = 1/(4+nu) * ( absPGrad/(2*mu) )^(1+nu) * R^(2+nu);

    case 'power law, cut-off'
        mu = 1e-3 * obj.Values(1); % [Pa.s^n] (given in mPa.s^n).
            assert( mu > 0 );        
        n = obj.Values(2);
            assert( n > 0 );
        mu_min = 1e-3 * obj.Values(3); % [Pa.s]
        mu_max = 1e-3 * obj.Values(4); % [Pa.s]

        error('See Suo et al. 2025 and check it.')

    case 'H-B'

        mu = 1e-3 * obj.Values(1); % [Pa.s^n]
            assert( mu > 0 );        
        n = obj.Values(2);
            assert( n > 0 );
        tau0 = 1e-3 * obj.Values(3); % [Pa] Yield stress (given in mPa).
            assert( tau0 >= 0. );

        nu = 1/n-1;
        TRgP = 2*tau0 / (R*absPGrad);

        if 2*tau0 > R*absPGrad
            absFlux = 0;
        else
            F = 8 / ( (2+nu)*2^(1+nu) )  *  (1-TRgP)^(2+nu) ...
                * ( 1 - (1-TRgP)*( 2/(4+nu)*(1-TRgP) + 2/(3+nu)*TRgP ) );
            absFlux = F/8 * ( absPGrad/(mu) )^(1+nu) * R^(2+nu);
        end

    case 'H-B, cut-off' %TODO, only preparation here...

        mu = 1e-3 * obj.Values(1); % [Pa.s^n]
            assert( mu > 0 );        
        n = obj.Values(2);
            assert( n > 0 );
        tau0 = 1e-3 * obj.Values(3); % [Pa] Yield stress (given in mPa).
            assert( tau0 >= 0. );
        mu_min = 1e-3 * obj.Values(4); % [Pa.s]
        mu_max = 1e-3 * obj.Values(5); % [Pa.s]

        nu = 1/n-1;
        TRgP = 2*tau0 / (R*absPGrad);

        error('Check it or derive it starting from Suo et al. 2025?')

    case 'water at T'
        T = 273.15 + obj.Values(1); % [K] (given in Celsius).
            assert( T > 0 );
        
        % Lide and Kehiaian, 1994, CRC Handbook of Thermophysical and
        % Thermochemical Data:
        A1 = -10.4349; A2 = -507.881; A3 = 149.390;
        mu = exp( A1 + A2/(A3-T) ); % Pa.s

        absFlux = 1/4 * absPGrad/(2*mu) * R^2;

    otherwise
        error('Ejhle!')
end

% Note: sign(flux)=sign(pGrad) is adopted here.
flux = signPGrad * absFlux;

% If requested, return mu_eff..
if nargout > 1
    % ..defined by the equivalent discharge by a Newtonian fluid.
    mu_eff = 1/(8*absFlux) * absPGrad * R^2;
    mu_eff = mu_eff * 1e3;     % [mPa.s]
end

end
     

        
