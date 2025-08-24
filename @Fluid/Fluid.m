classdef Fluid
    properties
	% These two are essential:
        Model {mustBeText,mustBeMember(Model,{...
            'power law','power law, cut-off',...
            'H-B','H-B, cut-off',...
            'water at T'...
            })} = 'power law'   % eg. 'power law'
        Values {mustBeNumeric}  % eg. [ 1.0,    1.0 ]
	% These are for better orientation only:
        Names {mustBeText} = {} % eg. {'mu',    'n'}
        Units {mustBeText} = {} % eg. {'mPa.s^n','1'}
    end

    methods 
        function obj = Fluid(model,values,p1)
	% The constructor.
            arguments
                model {mustBeText}
                values {mustBeNumeric} 
                p1.Names {mustBeText} = {}  % If given, will be checked.
                p1.Units {mustBeText} = {}  % If given, will be checked.
            end
            obj.Model = model;
            obj.Values = values;

            switch model 
                case 'power law'

                    obj.Names = {'mu'    ,'n'};
                    obj.Units = {'mPa.s^n','1'};

                    assert( length(values) >= 2 );
                    assert( values(1)>0, ...
                        'Alas, mu should be positive.');
                    assert( values(2)>=0 && values(2)<=1, ...
                        'Alas, n should be between 0 and 1.');

                case 'power law, cut-off'

                    obj.Names = {'mu'    ,'n', 'mu_min','mu_max'};
                    obj.Units = {'mPa.s^n','1','mPa.s', 'mPa.s'};

                    assert( length(values) >= 4 );
                    assert( values(1)>0, ...
                        'Alas, mu should be positive.');
                    assert( values(2)>=0 && values(2)<=1, ...
                        'Alas, n should be between 0 and 1.');
                    assert( values(3)>=0 && values(4)>=values(3),...
                        'Alas, there should be 0 <= mu_min <= mu_max.');

                case 'H-B' % Herschel--Bulkley

                    obj.Names = {'mu'    ,'n' ,'tau0'};
                    obj.Units = {'mPa.s^n','1','mPa' };

                    assert( length(values) >= 3 );
                    assert( values(1)>0, ...
                        'But mu should be positive.');
                    assert( values(2)>=0 && values(2)<=1, ...
                        'But n should be between 0 and 1.');
                    assert( values(3)>=0, ...
                        'But tau0 should be non-negative.');


                case 'H-B, cut-off'

                    obj.Names = {'mu'    ,'n' ,'tau0','mu_min','mu_max'};
                    obj.Units = {'mPa.s^n','1','mPa', 'mPa.s', 'mPa.s' };

                    assert( length(values) >= 5 );
                    assert( values(1)>0, ...
                        'But mu should be positive.');
                    assert( values(2)>=0 && values(2)<=1, ...
                        'But n should be between 0 and 1.');
                    assert( values(3)>=0, ...
                        'But tau0 should be non-negative.');
                    assert( values(4)>=0 && values(5)>=values(4),...
                        'But there should be 0 <= mu_min <= mu_max.');

                case 'water at T'

                    obj.Names = {'T'};
                    obj.Units = {'Celsius'};

                otherwise
                    error('Ejhle!')
            end
            mustBeSameOrEmptyStrVec( obj.Names, p1.Names, 'Names differ!' );
            mustBeSameOrEmptyStrVec( obj.Units, p1.Units, 'Units differ!' );
        end

        [flux,mu_eff] = computeTubeFlux( obj, pGrad, R )	
        % Computes the volumetric flux due to Hagen--Poiseuille flow in a cylindrical tube.

        [mu] = viscosity( obj, shearRate )	
        % Returns the dynamic viscosity at given shear rate.

        function [stress] = shearStress( obj, shearRate ) 
        % Returns the shear stress at given shear rate.
            stress = shearRate .* viscosity(obj, shearRate );
        end

    end

    methods (Static)
        data = assembleFluids( dataFluxes, dataFluids )
        % Translates numbered fluids with parameters into @Fluid objects.
    end

end

function mustBeSameOrEmptyStrVec( v1, v2, errMsg )
% Compares two cell arrays of text. 
% Either one array must be empty, or both arrays must be the same.
if ~isempty( v1 ) && ~isempty( v2 )
    assert( all(strcmp( v1, v2 )), errMsg );
end
end



            



        
