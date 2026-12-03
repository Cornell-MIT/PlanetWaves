clc
clear
close all

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This script will calculate the maximum settling time for grains
% i.e., how long does the turbidity signal persist if all other motion
% ceases after the wave is passed
% This script will produce a plot of settling time (in hours) versus
% median grain size for different grain density and liquid composition
% for liquid column depths of interest
% Author: Una Schneck (ugschneck@gmail.com)
% Last Modified: 11/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

addpath(genpath(fullfile('..','..','planetwaves')))

lakes = {'Titan-CH3H8N2','Titan-OntarioLacus','Titan-LigeiaMare','Titan-CH4N2'};
lakecolors = {'#F2D1C9','#E086D3','#8332AC','#462749'};
% Colorblind-friendly colors
organicicecolor = {'#D55E00','#CC79A7','#882255','#AA4499'};
icecolor        = {'#0072B2','#56B4E9','#009E73','#332288'};
organiccolor    = {'#E69F00','#F0E442','#A6761D','#666666'};
% Marker shapes for lakes
symbols = {'o','^','v','square'};
% icecolor = {'#42F2F7','#46ACC2','#498C8A','#4B6858'};                      % ice colors (blues)
% organicicecolor = {'#ffa5ab','#da627d','#a53860','#450920'};               % organic-ice (reds)
% organiccolor =  {'#f8ed62','#e9d700','#dab600','#a98600'};                 % organics (yellows)

rho_s = [800 940 1500];                                                    % grain densities kg/m3 (light organic; ice; dense organic)
d50 = 6.35e-5:1e-5:0.1;                                                    % median grain sizes m [fines gravel]

d = [12 15];                                                               % depth of interest where 12 corresponds to depth for waves produced under average summer storm conditions and the 15 corresponds to the depth of past assumptions of straits for tidal models)

for dd = 1:numel(d)
    depth = d(dd);
    figure('Name',sprintf('Settling times for grains through liquid column in %i m',d));

for s = 1:numel(rho_s)
    if s == 1
        mycolor = organicicecolor;
        mysym   = symbols{1};
    elseif s == 2
        mycolor = icecolor;
        mysym   = symbols{2};
    elseif s == 3
        mycolor = organiccolor;
        mysym   = symbols{3};
    end

    for c = 1:numel(lakes)
        
        
        [Planet, ~, ~, ~, ~] = initalize_model(lakes{c}, 0, 0, 0, [0 0]);

        marker_idx = unique(round(logspace(0,log10(length(d50)),20)));
        settling_time = depth./calc_settling_velocity(rho_s(s),Planet.rho_liquid,Planet.gravity,d50,Planet.nu_liquid);
        plot(d50,settling_time./(60*60),['-',mysym], ...
            'MarkerIndices',marker_idx,...
            'MarkerSize',5,'MarkerFaceColor',mycolor{c}, ...
            'LineWidth',3,'Color',mycolor{c}, ...
            'DisplayName',[lakes{c} ' (rho = ' num2str(rho_s(s)) ')'])
        hold on
        set(gca,'YScale','log')
        set(gca,'XScale','log')
    end
end
grid on
xlabel('Grain size, D$_{50}$ (m)','Interpreter','latex','FontSize',20)
ylabel('Settling time (hr)','Interpreter','latex','FontSize',20)
grid on;
box on;
legend('show')
end

% make plots pretty
figs = findall(0,'Type','figure');
for f = 1:length(figs)
    ax = findall(figs(f),'Type','axes');
    for a = 1:length(ax)
        ax(a).FontName = 'CMU Serif';
        ax(a).FontSize = 12;
        ax(a).FontWeight = 'normal';
        ax(a).TickLabelInterpreter = 'latex';
        ax(a).XLabel.FontSize = 14;
        ax(a).YLabel.FontSize = 14;
        ax(a).TickDir = 'out';
        ax(a).Box = 'off';
        ax(a).Layer = 'top';
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function settling_velocity = calc_settling_velocity(rho_s,rho,g,D50,nu)
% Calculate the settling velocity based on Dietrich1982
% INPUT:
%   rho_s             = sediment density (kg/m3)
%   rho               = liquid density (kg/m3)
%   g                 = gravity (m/s2)
%   D50               = grain size (m)
%   nu                = liquid viscosity (m2/s)
% OUTPUT:
%   settling_velocity = settling velocity of grains (m/s)

    R = (rho_s/rho)-1;
    D_star = (R*g.*(D50.^3))./(nu^2);
    log_D_star = log10(D_star);
    log_W_star = -3.76715 + ...
                 1.92944.*log_D_star - ...
                 0.09815.*(log_D_star.^2) - ...
                 0.00575.*(log_D_star.^3) + ...
                 0.00056.*(log_D_star.^4);
    W_star = 10.^(log_W_star);
    settling_velocity = ((W_star.*R.*g.*nu)).^(1/3);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% References:
% (1) Dietrich1982: Dietrich 1982 "Settling Velocity of Natural Particles" Water Resources Research
