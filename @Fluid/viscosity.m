function visco = viscosity( obj, shearRate )
% Returns the dynamic viscosity at given shear rate.
 
arguments (Input)
    obj Fluid
    shearRate (1,:) double {mustBePositive} % [1/s]  Shear rate, assumed positive.
end
arguments (Output)
    visco (1,:) double {mustBePositive} % [mPa.s]  Dynamic viscosity.
end

switch obj.Model
    case {'power law','power law, cut-off'}
        mu = obj.Values(1);    
            assert( mu > 0 );        
            assert(strcmp( obj.Names(1), 'mu' ));
            assert(strcmp( obj.Units(1), 'mPa.s^n' ));
        n = obj.Values(2);
            assert( n > 0 );
            assert(strcmp( obj.Names(2), 'n' ));
            assert(strcmp( obj.Units(2), '1' ));

        visco = mu * shearRate.^(n-1);

        % Cut-off:
        if strcmp( obj.Model, 'power law, cut-off' )
            mu_min = obj.Values(3);
                assert(strcmp( obj.Names(3), 'mu_min' ));
                assert(strcmp( obj.Units(3), 'mPa.s' ));
            mu_max = obj.Values(4);
                assert(strcmp( obj.Names(4), 'mu_max' ));
                assert(strcmp( obj.Units(4), 'mPa.s' ));
            visco = max( mu_min, min( mu_max, visco));
        end

    case {'H-B','H-B, cut-off'}

        mu = obj.Values(1);    
            assert( mu > 0 );        
            assert(strcmp( obj.Names(1), 'mu' ));
            assert(strcmp( obj.Units(1), 'mPa.s^n' ));
        n = obj.Values(2);
            assert( n > 0 );
            assert(strcmp( obj.Names(2), 'n' ));
            assert(strcmp( obj.Units(2), '1' ));
        tau0 = obj.Values(3);
            assert( tau0 >= 0. );
            assert(strcmp( obj.Names(3), 'tau0'));
            assert(strcmp( obj.Units(3), 'mPa'));

        tau = tau0 + mu .* shearRate.^n;
        visco = tau ./ shearRate;

        % Cut-off:
        if strcmp( obj.Model, 'H-B, cut-off' )
            mu_min = obj.Values(4);
                assert(strcmp( obj.Names(4), 'mu_min' ));
                assert(strcmp( obj.Units(4), 'mPa.s' ));
            mu_max = obj.Values(5);
                assert(strcmp( obj.Names(5), 'mu_max' ));
                assert(strcmp( obj.Units(5), 'mPa.s' ));
            visco = max( mu_min, min( mu_max, visco));
        end

    case 'water at T'
        T = obj.Values(1);
            assert(strcmp( obj.Names(1), 'T' ));
            assert(strcmp( obj.Units(1), 'Celsius' ));
        T = T + 273.15; % [K] since now.
            assert( T > 0 );
        
        % Lide and Kehiaian, 1994, CRC Handbook of Thermophysical and
        % Thermochemical Data:
        A1 = -10.4349; A2 = -507.881; A3 = 149.390;
        visco = exp( A1 + A2/(A3-T) ); % [Pa.s]

        visco = visco .* 1e3; % [mPa.s]

    otherwise
        error('Ejhle!')
end
end
     

        
