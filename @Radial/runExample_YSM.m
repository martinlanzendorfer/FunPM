function ex = runExample_YSM( ex, exampleNo )
arguments
    ex struct
    exampleNo double
end

% Color-blind friendly colors:
colors = cbcolors;  
color = colors( 1 + exampleNo ,:);
switch exampleNo
    case 1
        M = 10;
        plot = '*-';
        plot2= '*:';
    case 2
        M = 20;
        plot = 'o-';
        plot2= 'o:';
    case 3
        M = 30;
        plot = '^-';
        plot2= '^:';
end

radial = ex.radialForInversion;
ex.fPM.DOFsModel = 'weights';
ex.fPM.DOFsParams.M = M; 

if isfield(ex,'res_DOFs') && ~isempty( ex.res_DOFs )
    initDOFs = ex.res_DOFs; 
else 
    initDOFs=[]; 
end

[res_fPM,res_DOFs,res] = radial.invertDOFs_YSM( ...
    ex.fPM, initDOFs, ex.dataHDiffs, ex.fluidValues );

% ... Add dH vs Q plot:
%fig_QVec = newfig('DP vs Q plot');  
fig_QVec = newfig('DP vs Q relative error');  
%yyaxis left; hold on
%loglog( ex.QVec, radial.hTotalDiffs( ex.QVec, res_fPM, ex.fluid ) * ex.fPM.constGRho,...
%    plot, 'Color',color );
%yyaxis right; hold on;
hold on;
semilogx( ex.QVec, 1 - ...
      radial.hTotalDiffs( ex.QVec, res_fPM, ex.fluid )...
    ./radial.hTotalDiffs( ex.QVec, ex.fPM, ex.fluid),...
    plot2, 'Color',color );

% Export EPS:
  set(gca,'XScale','log');
  xlabel('specific discharge $Q$ [m$^2$/s]');
  xlim([0.5e-10,1e-1]);
  title('$\Delta P$ relative error');
  ylabel('1 - approximated / observed');
  legend('M=10','M=20','M=30');
exportPlot( fig_QVec, [12,9], 'fig04-DP-Q-approx.eps');

% ... Add to PSD plot:
fig_PSD_plot = newfig('PSD plot');
subplot(2,2,1); hold on; res_fPM.plotPSD(Plot=plot,PlotColor=color);
subplot(2,2,2); hold on; res_fPM.plotPSD(Plot=plot,PlotColor=color,Type='continuous /dlogR');
res_fPMRel = res_fPM.convertWeightsMeaning('relative flux');
subplot(2,2,3); hold on; res_fPMRel.plotPSD(Plot=plot,PlotColor=color);
subplot(2,2,4); hold on; res_fPMRel.plotPSD(Plot=plot,PlotColor=color,Type='continuous /dlogR');

% Export EPS:
  title('fPSD approximations');
  subplot(2,2,1); legend('given fPSD','M=10','M=20','M=30','Location','southeast');
exportPlot( fig_PSD_plot, [24,12], 'fig03-PSD-approx.eps');

ex.res_fPM = res_fPM;
ex.res_DOFs = res_DOFs;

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
