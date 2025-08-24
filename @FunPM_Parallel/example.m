function obj = example(no)
% Provides an example of @FunPM_Parallel medium (from a numbered list).

% Parameters:
weightsMeaning = 'volumetric';

R1 = 0.15e-3; 
tau = 1.8; 
neff = 0.45;

M2 = 100; 
sigma2 = 0.1;

R3 = 0.32e-3;
sigma3 = 0.02;
w3 = 0.1;

% Case 4-6 example, bimodal log-normal NOT SAME as (de Castro et al., 2014):
% (10x larger pores, larger R:R difference)
c4_R1 = 120e-6; %12e-6;
c4_R2 = 360e-6; %24e-6;
c4_sigma1 = 0.22; %(log(3e-5/c4_R1+1)); %(log(3e-6/c4_R1/2+1));
c4_sigma2 = 0.15; %(log(6e-5/c4_R2+1)); %(log(6e-6/c4_R2/2+1));
c4_w1 = 3/4; %2/3;  % ! These are not peak heights.
c4_w2 = 1/4; %1/3;

if nargin==0, no=0; end
switch no
    case 1
        obj = FunPM_Parallel(...
            WeightsMeaning = weightsMeaning,...
            radii = R1,...
            weights = neff,...
            tau = tau,...
            neff = neff );
    case 2
        obj = FunPM_Parallel.example(1);
        radii = R1 * exp( linspace(-4*sigma2,4*sigma2,M2) );
        weights = lognpdf( radii, R1, sigma2 );
        weights = neff * weights / sum(weights);
        obj = obj.set(...
            radii = radii,...
            weights = weights );
    case 3
        obj = FunPM_Parallel.example(1);
        assert( R1 < R3 );
        radii = exp( linspace( log(R1)+(-4*sigma2), log(R3)+(4*sigma3), M2 ));
        weights = (1-w3)*lognpdf( radii, R1, sigma2 )...
            + w3*lognpdf( radii, R3, sigma3 );
        weights = neff * weights / sum(weights);
        obj = obj.set(...
            radii = radii,...
            weights = weights );
    case {4,5,6}
        obj = FunPM_Parallel.example(1);
        assert( c4_R1 < c4_R2 );
        switch no
            case 5, c4_w1 = 0;
            case 6, c4_w2 = 0;
        end
        radii = exp( linspace( log(c4_R1)+(-4*c4_sigma1), log(c4_R2)+(4*c4_sigma2), M2 ));
        weights = c4_w1*lognpdf( radii, c4_R1, c4_sigma1 )...
                + c4_w2*lognpdf( radii, c4_R2, c4_sigma2 );
        weights = neff * weights / sum(weights);
        obj = obj.set(...
            radii = radii,...
            weights = weights );

    otherwise
        obj = [];
        disp '1. Simple medium, R=0.15e-3, tau=1.8, neff=0.45.'
        disp '2. Similar to 1., smooth M=100 log-normal sigma=0.07.'
        disp '3.,4. Bimodal log-normal.'
end
end

function y = lognpdf(x,mu,sigma)
arguments
    x {mustBePositive,mustBeVector}
    mu {mustBePositive}
    sigma {mustBePositive}
end
y = x;
for i = 1:length(x)
    y(i) = exp( - ( log(x(i)) - log(mu) )^2 /(2*sigma^2) ) ...
        /( x(i) * sigma * sqrt( 2*pi) );
end
end

