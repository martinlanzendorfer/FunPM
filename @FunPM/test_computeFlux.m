function [timesN,hGradsN] = test_computeFlux(obj,N,hGradRange)
% Repeats computeFlux(), reports times for N hGrads intervals.
NN = 1e5;  % repetitions per hgrad interval
if nargin < 2
    N = 5;  % hgrad intervals
    int1 = 1e-8;    % total hgrad range
    int2 = 1e2;
else
    assert(N>0);
    int1 = hGradRange(1); assert(int1>0);
    int2 = hGradRange(2); assert(int2>int1);
end
intN = int1*exp( (0:N)/N*log(int2/int1) );  % log equidistant ranges
timesN = nan(N,1);
hGradsN = nan(N,1);

for iN = 1:N
    int11 = intN(iN);
    int22 = intN(iN+1);
    hGrads = int11*exp( (1:NN)/NN*log(int22/int11) ); % log equidistant hgrads

    hGradsN(iN) = hGrads(NN/2);
    tic
    for jNN=1:NN
        obj.computeFlux(hGrads(jNN));
    end
    timesN(iN) = toc;
end

% report the mean:
times = mean(timesN);
fprintf('This medium takes around %.2e seconds per %.1e runs.\n',...
    mean(timesN),NN);

end