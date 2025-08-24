function ex = runExample_YSM_prepare(exampleNo)
% exampleNo:
%   0: bimodal, 1: only smaller, 2: only larger pores
ex = struct();

ex.radialForward = Radial( 1e-2:1e-3:10e-2 ); % <--- PARAMS
ex.radialForInversion = Radial( 1e-2:5e-3:10e-2 ); % <--- PARAMS
rad = ex.radialForward;

% Take an example fPM with bimodal lognormal PSD 
% analogous to (de Castro etal., 2014) BUT NOT SAME (larger pores, distance):
fPM = FunPM_Parallel.example( 4 + exampleNo ); 
fPM.Params.tau = 1; % NO TORTUOSITY explicitly dealt with.
fPM.Params.referenceK = fPM.computeFlux( 1, fPM.Params.referenceFluid );
fPMRel = fPM.convertWeightsMeaning('relative flux');

% Color-blind friendly colors:
colors = cbcolors;  
color = colors( 1 + exampleNo ,:);

fig_PSD_plot = newfig('PSD plot');
subplot(2,2,1); hold on; fPM.plotPSD(Plot='-',PlotColor=color); 
    ylabel('$W^{\textrm{vol}}$');
    text(-0.22, 1.08, char('a'), 'Units', 'normalized','FontWeight','normal','FontSize',12);
subplot(2,2,2); hold on; fPM.plotPSD(Plot='-',PlotColor=color,Type='continuous /dlogR');
    ylabel('d$W^{\textrm{vol}}$ / d(log $R$)');
    text(-0.22, 1.08, char('b'), 'Units', 'normalized','FontWeight','normal','FontSize',12);
subplot(2,2,3); hold on; fPMRel.plotPSD(Plot='-',PlotColor=color);
    ylabel('$W^{\textrm{rel}}$');
    text(-0.22, 1.08, char('c'), 'Units', 'normalized','FontWeight','normal','FontSize',12);
subplot(2,2,4); hold on; fPMRel.plotPSD(Plot='-',PlotColor=color,Type='continuous /dlogR');
    ylabel('d$W^{\textrm{rel}}$ / d(log $R$)');
    text(-0.22, 1.08, char('d'), 'Units', 'normalized','FontWeight','normal','FontSize',12);
% Export EPS:
for i=1:4, subplot(2,2,i); xlim([60 600]); xticks([60,100,200,400,600]);  end
subplot(2,2,1); ylim([0,0.5]);
subplot(2,2,3); ylim([0,1.1]);
exportPlot( fig_PSD_plot, [12,9], 'fig01-PSD-plot.eps');

ex.fPM = fPM;
%ex.fig_PSD_plot = fig_PSD_plot;

% Define fluid, xanthan 7gl from (de Castro etal., 2014):
  mu = 0.21; % Pa.s^n  
  n = 0.63;
  tau0 = 9.04; % mPa
fluidValues = [mu*1e3,n,tau0*1e3];   
fluid = Fluid('H-B',fluidValues); 

ex.fluidValues = fluidValues;
ex.fluid = fluid;

% Knowing Rmin a priori, let us estimate Qmax:
  Rmin = 25e-6; %50e-6;
  Rmax = 700e-6;  % <--- PARAMS
  r1 = rad.rVec(1);
  r2 = rad.rVec(end);
fprintf('PSD range changed from given (%.2f -- %.2f) ',...
    Rmin*1e6,Rmax*1e6);

PmaxGradMin = 2*tau0 / Rmin;
PdiffMax = PmaxGradMin * r2^n * (r2^(1-n)-r1^(1-n)) / (1-n) ;
HdiffMax = PdiffMax / fPM.constGRho;
Qmax = fzero( @(Q)...
    HdiffMax - rad.hDiffs(rad.computeHGrads( Q, fPM, fluid )),...
    0 );

% Knowing Rmax, let us estimate HdiffMin (Qmin=0):
PdiffMin = 2*tau0 / Rmax * (r2-r1);
HdiffMin = PdiffMin / fPM.constGRho;
% ...but this is only an estimate corresponding to Q=0, so increase gently:
Qmin = fzero( @(Q) HdiffMin - rad.hDiffs(rad.computeHGrads(Q,fPM,fluid)), 0 ); 
% ...and the range for Q should be less than Q_RANGE
% Q_RANGE = 1e10; % ===========
% Qmin = max( Qmin, Qmax/Q_RANGE );  %TODO: Only for range range, to keep Rmax.
% Qmax = min( Qmax, Qmin*Q_RANGE );  %TODO: No! This cannot be in Qs.
HdiffMin = rad.hDiffs(rad.computeHGrads(Qmin,fPM,fluid));
PdiffMin = HdiffMin * fPM.constGRho;
Rmax = 2*tau0 / PdiffMin * (r2-r1);
HdiffMax = rad.hDiffs(rad.computeHGrads(Qmax,fPM,fluid));
PdiffMax = HdiffMax * fPM.constGRho;
PmaxGradMin = PdiffMax / r2^n * (1-n)/(r2^(1-n)-r1^(1-n));
Rmin = 2*tau0 / PmaxGradMin;
fprintf('to adjusted (%.2f -- %.2f) [mum].\n',...
    Rmin*1e6,Rmax*1e6);

ex.PdiffMin = PdiffMin;
ex.HdiffMin = HdiffMin;
ex.PmaxGradMin = PmaxGradMin;
ex.PdiffMax = PdiffMax;
ex.HdiffMax = HdiffMax;
ex.Qmax = Qmax;

% Prescribe N Qs based on log-equidistant Hdiffs:
N = 40;  % <--- PARAMS
HdiffVec = HdiffMin * (HdiffMax/HdiffMin).^((0:N-1)/(N-1));
QVec = nan(1,N); %lastQ = 1e-10*Qmax;
for i=1:N
    QVec(i) = fzero( @(Q)...
        HdiffVec(i) - rad.hDiffs(rad.computeHGrads( Q, fPM, fluid )),...
        0 );
    %lastQ = QVec(i);
end
% ... Draw dH vs Q:
fig_QVec = newfig('DP vs Q plot'); %hold off;
hTotalDiffs = rad.hTotalDiffs( QVec, fPM, fluid );
loglog( QVec, hTotalDiffs * fPM.constGRho,...
    '-','Color',color);

% ... Draw the power-law estimates:
fluidTau0 = Fluid('H-B',[mu*1e3,n,(tau0*1e3)*1e-10]);
hold on;
loglog( QVec, rad.hTotalDiffs( QVec, fPM, fluidTau0 ) * fPM.constGRho,...
    '--','Color',color);
ylim( [ 0.8*HdiffMin, Inf ]); %1.2*HdiffMax ]);
% ... The upper estimate has the validity range acc.to (27c+).
kW = ( mu / PdiffMax * (r2^(1-n)-r1^(1-n))/(1-n) )^(1/n) ...
    * Qmax /(2*pi) ;
Qup = 2*pi * r2 * kW * ( 4*tau0 / Rmin / mu )^(1/n);
if Qup < Qmax
    selQVec = QVec( QVec >= Qup )
    loglog( selQVec, 2^(n+1) .* rad.hTotalDiffs( selQVec, fPM, fluidTau0 ) * fPM.constGRho,...
        '-.','Color',color);
    loglog( selQVec(1), 2^(n+1) .* rad.hTotalDiffs( selQVec(1), fPM, fluidTau0 ) * fPM.constGRho,...
        'o','Color',color);
end

% Export EPS:
  title('pressure difference');
  xlabel('specific discharge $Q$ [m$^2$/s]');
  ylabel('$\Delta P$ [Pa]');
  xlim([1e-10,1e0]);
  ylim([0.1e4,Inf]); yticks(1e4*[0.1,1,10]);
exportPlot( fig_QVec, [14,9], 'fig02-DP-Q.eps');

ex.N = N;
ex.QVec = QVec;
ex.hTotalDiffs = hTotalDiffs;
%ex.fig_QVec = fig_QVec;

% Finally, prepare for invertDOFs_YSM with these Q data, no noise.
dataHDiffs = table();
dataHDiffs.Q = QVec';
dataHDiffs.hTotalDiff = hTotalDiffs';
dataHDiffs.fluidNo = ones(height(dataHDiffs),1);

ex.dataHDiffs = dataHDiffs;
end

%% Helpers:
function fig = newfig(name)
fig = findobj('Type','figure','Name',name);
if isempty(fig)
    fig = figure('Name',name);  % Create new.
else
    figure(fig);   % Activate the one found.
end
end

function colors = cbcolors
colors =  [0.00, 0.45, 0.70;   % modrá
           0.85, 0.33, 0.10;   % oranžová
           0.93, 0.69, 0.13;   % žlutá
           0.00, 0.60, 0.50;   % tyrkysová
           0.80, 0.47, 0.73;   % fialová
           0.35, 0.70, 0.90;   % světle modrá
           0.90, 0.60, 0.00;   % jantarová
           0.60, 0.60, 0.60];  % šedá
end

function exportPlot( fig, size, name )
set(findall(fig, '-property', 'Interpreter'), 'Interpreter', 'latex');
set(findall(fig,'-property','FontName'),'FontName','Helvetica')
fig.PaperUnits = 'centimeters';
fig.PaperPosition = [0 0 size];
print(fig,'-depsc','-painters',name)
end
