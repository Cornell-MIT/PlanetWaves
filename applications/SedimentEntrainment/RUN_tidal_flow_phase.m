
clc
clear
close all

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This script will produce estimates of the dimensionless shear stress
% across Titan's tidal phase. The script will produce two figures:
% (1) Tidal flow magnitude vs dimensionless shear stress
% (2) Tidal phase vs dimensionless shear stress
% In addition, time spent mobilized for different grains in suspension
% or bedload are printed to the console
% Author: Una Schneck (ugschneck@gmail.com)
% Last modified: 11/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

TitanDay  = 16;

% TITAN GRAINS AND FLUID PARAMETERS

d50_titan = [6.35e-5 0.1];                                                 % [fine-sand cobbles] (m)
d50_sand = logspace(log10(63.5e-6),log10(2e-3),150);                       % range for sand (m)
d50_gravel = logspace(log10(2e-3),log10(0.1),150);                         % range for gravel
grain_ranges = {d50_sand,d50_gravel};
grain_labels = {'Sand','Gravel'};

g = 1.352;                                                                 % gravity
rho_s = [800 940 1500];                                                    % [light-organic ice dense-organic] (kg/m3)

% Strait fluid properties
rho_strait = 510.65;                                                       % liquid density within the straits (kg/m3)
kin_vis_strait = 3.1827e-7;                                                % kinematic viscosity within the straits (m2/s)
depth_strait = 15;                                                         % depth of strait (m)
% Tidal flow velocity range
u_strait = 0:0.01:0.64;                                                    % maximum based on Vincent2018
u_max = max(u_strait);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CALCULATE SHIELDS NUMBER VS FLOW VELOCITY
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Shields = zeros(length(u_strait),length(rho_s));
Re_p = zeros(length(u_strait),length(rho_s));

for i = 1:length(u_strait)

    for j = 1:length(rho_s)

        Re_p(i,j) = calc_particle_Reynolds(...
            rho_s(j),rho_strait,g,...
            d50_titan(1),kin_vis_strait);

        Shields(i,j) = calc_shields_number(...
            rho_s(j),rho_strait,depth_strait,...
            u_strait(i),d50_titan(1),...
            g);

    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIGURE 1: SHIELDS NUMBER VS FLOW VELOCITY
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% plot colors
HEXCOLORS = {'#eaa6b5ff','#b9c0d3ff','#fceaa5ff'};
mycolors = zeros(length(HEXCOLORS),3);
for i = 1:numel(HEXCOLORS)
    str = HEXCOLORS{i};
    mycolors(i,:) = sscanf(str(2:end),...
        '%2x%2x%2x',[1 3])/255;
end

figure('Name','Shields Diagram');
hold on
grid on
box on

for j = 1:length(rho_s)

    scatter(u_strait,Shields(:,j),50,...
        mycolors(j,:),...
        'filled',...
        'MarkerEdgeColor','k',...
        'SizeData',100,...
        'DisplayName',sprintf('\\rho_s = %.0f kg/m^3',rho_s(j)));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% THRESHOLDS FOR BOTH REPRESENTATIVE D50 VALUES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

theta_bed = zeros(length(rho_s),length(d50_titan));
theta_sus = zeros(length(rho_s),length(d50_titan));

for j = 1:length(rho_s)

    for k = 1:length(d50_titan)

        Re_p_crit = calc_particle_Reynolds(...
            rho_s(j),rho_strait,g,...
            d50_titan(k),kin_vis_strait);

        % Bedload threshold
        theta_bed(j,k) = calculate_Parker_shields_curve(Re_p_crit);

        % Suspension threshold
        [theta_sus(j,k),~,~,~] = calc_suspension_threshold(...
            rho_s(j),rho_strait,g,...
            d50_titan(k),kin_vis_strait);

        % Bedload threshold
        if k == 1
            yline(theta_bed(j,k),'-',...
                'Color',mycolors(j,:),...
                'LineWidth',1.8,...
                'HandleVisibility','off');
        else
            yline(theta_bed(j,k),'-.',...
                'Color',mycolors(j,:),...
                'LineWidth',1.8,...
                'HandleVisibility','off');
        end
        
        % Suspension threshold
        if k == 1
            yline(theta_sus(j,k),':',...
                'Color',mycolors(j,:),...
                'LineWidth',2,...
                'HandleVisibility','off');
        else
            yline(theta_sus(j,k),'--',...
                'Color',mycolors(j,:),...
                'LineWidth',1.8,...
                'HandleVisibility','off');
        end

    end
end

xlabel('Tidal flow velocity magnitude, $u$ (m/s)',...
    'Interpreter','latex');

ylabel('Shields number, $\theta$',...
    'Interpreter','latex');

legend('Location','best','Interpreter','latex');

set(gca,'YScale','log');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CALCULATE BEDLOAD AND SUSPENSION THRESHOLDS FOR SAND AND GRAVEL
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

bed_min = zeros(length(rho_s),2);
bed_max = zeros(length(rho_s),2);
sus_min = zeros(length(rho_s),2);
sus_max = zeros(length(rho_s),2);
bed_mid = zeros(length(rho_s),2);
sus_mid = zeros(length(rho_s),2);

for j = 1:length(rho_s)

    for k = 1:2

        d50_threshold = grain_ranges{k};

        % Particle Reynolds number
        Re_threshold = calc_particle_Reynolds(...
            rho_s(j),rho_strait,g,...
            d50_threshold,kin_vis_strait);

        % Bedload threshold
        theta_bed_range = calculate_Parker_shields_curve(...
            Re_threshold);

        % Suspension threshold
        [theta_sus_range,~,~,~] = calc_suspension_threshold(...
            rho_s(j),rho_strait,g,...
            d50_threshold,kin_vis_strait);

        
        valid_bed = isfinite(theta_bed_range) & theta_bed_range > 0;
        valid_sus = isfinite(theta_sus_range) & theta_sus_range > 0;
        theta_bed_range = theta_bed_range(valid_bed);
        theta_sus_range = theta_sus_range(valid_sus);

        bed_min(j,k) = min(theta_bed_range);
        bed_max(j,k) = max(theta_bed_range);
        sus_min(j,k) = min(theta_sus_range);
        sus_max(j,k) = max(theta_sus_range);
        % mean threshold
        bed_mid(j,k) = sqrt(bed_min(j,k)*bed_max(j,k));
        sus_mid(j,k) = sqrt(sus_min(j,k)*sus_max(j,k));

    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PRINT THRESHOLD RESULTS TO CONSOLE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fprintf('\n=============================================\n');
fprintf('TITAN SEDIMENT MOBILIZATION THRESHOLDS\n');
fprintf('=============================================\n');

for j = 1:length(rho_s)
    fprintf('\nGrain density: %.0f kg/m3\n',rho_s(j));
    for k = 1:2
        fprintf('\n%s:\n',grain_labels{k});
        fprintf('Bedload threshold: %.5g - %.5g\n',...
            bed_min(j,k),bed_max(j,k));
        fprintf('Representative bedload: %.5g\n',...
            bed_mid(j,k));
        fprintf('Suspension threshold: %.5g - %.5g\n',...
            sus_min(j,k),sus_max(j,k));
        fprintf('Representative suspension: %.5g\n',...
            sus_mid(j,k));
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIGURE 2: SHIELDS NUMBER VS TIDAL PHASE
% Side-by-side comparison of fine sand and cobbles across the tidal cycle
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tidal_phase = linspace(0,2*pi,500);                                        % one cycle
u_phase = u_max.*abs(sin(tidal_phase));                                    % tidal magnitude through simple sinusoid cycle

grain_indices = [1 length(d50_titan)];
% Calculate Shields number for both D50 values
Shields_phase = zeros(length(tidal_phase),length(rho_s),length(d50_titan));

for j = 1:length(rho_s)
    for k = 1:length(d50_titan)
        Shields_phase(:,j,k) = calc_shields_number(...
            rho_s(j),rho_strait,depth_strait,...
            u_phase,d50_titan(k),...
            g);
    end
end

% Correct floating-point residuals at slack water
Shields_phase(Shields_phase < 1e-15) = 0;
% Avoid zero values on logarithmic axis
Shields_plot = Shields_phase;
Shields_plot(Shields_plot == 0) = NaN;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CREATE SIDE-BY-SIDE FIGURE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure('Name','Shields Number vs Tidal Phase',...
    'Position',[100 100 1200 550]);

tiledlayout(1,2,...
    'TileSpacing','compact',...
    'Padding','compact');

for n = 1:length(grain_indices)

    k = grain_indices(n);

    nexttile
    hold on
    grid on
    box on

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % PLOT SHIELDS NUMBER THROUGH TIDAL PHASE
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    for j = 1:length(rho_s)

        plot((tidal_phase/(2*pi)).*TitanDay,...
            Shields_plot(:,j,k),...
            '-',...
            'Color',mycolors(j,:),...
            'LineWidth',2.2,...
            'DisplayName',sprintf(...
            '\\rho_s = %.0f kg/m^3',rho_s(j)));

        % Add markers
        plot((tidal_phase(1:10:end)/(2*pi)).*TitanDay,...
            Shields_plot(1:10:end,j,k),...
            'o',...
            'Color','k',...
            'MarkerFaceColor',mycolors(j,:),...
            'MarkerSize',10,...
            'HandleVisibility','off');

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % PLOT BEDLOAD AND SUSPENSION THRESHOLDS
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    for j = 1:length(rho_s)

        % Bedload threshold
        yline(theta_bed(j,k),'-',...
            'Color',mycolors(j,:),...
            'LineWidth',2,...
            'HandleVisibility','off');

        % Suspension threshold
        yline(theta_sus(j,k),'--',...
            'Color',mycolors(j,:),...
            'LineWidth',2,...
            'HandleVisibility','off');

    end


    xlabel('Normalized tidal phase, (Earth days)',...
        'Interpreter','latex');

    ylabel('Shields number, $\theta$',...
        'Interpreter','latex');

    xlim([0 TitanDay]);
    xticks((0:0.125:1).*TitanDay);

    set(gca,'YScale','log');


    if k == 1
        title(sprintf('(a) fine-sand $D_{50} = %.4g$ m (%.2f mm)',...
            d50_titan(k),d50_titan(k)*1000),...
            'Interpreter','latex');
    else
        title(sprintf('(b) cobbles $D_{50} = %.4g$ m (%.1f mm)',...
            d50_titan(k),d50_titan(k)*1000),...
            'Interpreter','latex');
    end

end

% details for legend
h_density = gobjects(length(rho_s),1);
for j = 1:length(rho_s)
    h_density(j) = plot(NaN,NaN,'-',...
        'Color',mycolors(j,:),...
        'LineWidth',2.2);
end
h_bed = plot(NaN,NaN,'k-',...
    'LineWidth',2);
h_sus = plot(NaN,NaN,'k--',...
    'LineWidth',2);
legend([h_density;h_bed;h_sus],...
    [arrayfun(@(j) sprintf(...
    '$\\rho_s = %.0f$ kg/m$^3$',rho_s(j)),...
    1:length(rho_s),'UniformOutput',false),...
    {'Bedload threshold','Suspension threshold'}],...
    'Location','southoutside',...
    'Orientation','horizontal',...
    'Interpreter','latex');

% make all plots pretty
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
% CALCULATE PERCENTAGE OF TIDAL CYCLE ABOVE BEDLOAD AND SUSPENSION THRESHOLDS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Initialize percentage arrays
percent_bedload = zeros(length(rho_s),length(d50_titan));
percent_suspension = zeros(length(rho_s),length(d50_titan));

for j = 1:length(rho_s)

    for k = 1:length(d50_titan)

        % Shields number throughout tidal cycle
        theta_phase = Shields_phase(:,j,k);

        % Percentage of time above bedload threshold
        above_bedload = theta_phase > theta_bed(j,k);

        percent_bedload(j,k) = ...
            100*sum(above_bedload)/length(tidal_phase);

        % Percentage of time above suspension threshold
        above_suspension = theta_phase > theta_sus(j,k);

        percent_suspension(j,k) = ...
            100*sum(above_suspension)/length(tidal_phase);

    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PRINT PERCENTAGE RESULTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fprintf('\n====================================================\n');
fprintf('PERCENTAGE OF TIDAL CYCLE ABOVE MOBILIZATION THRESHOLDS\n');
fprintf('====================================================\n');

for j = 1:length(rho_s)

    fprintf('\nGrain density: %.0f kg/m3\n',rho_s(j));

    for k = 1:length(d50_titan)

        fprintf('\nD50 = %.4g m (%.3f mm)\n',...
            d50_titan(k),d50_titan(k)*1000);

        fprintf('Time above bedload threshold: %.2f %%\n',...
            percent_bedload(j,k));

        fprintf('Time above suspension threshold: %.2f %%\n',...
            percent_suspension(j,k));

    end
end

fprintf('\n====================================================\n');



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INTERNAL FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [s1,s2,s3,s4] = calc_suspension_threshold(rho_s,rho,g,D50,nu)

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

    u_star = settling_velocity;

    suspension_threshold = (rho.*(u_star.^2))./...
        ((rho_s-rho)*g.*D50);

    bagnold_sus = 0.64.*((rho.*settling_velocity.^2)./...
        ((rho_s-rho).*g.*D50));

    parker_sus = (rho.*settling_velocity.^2)./...
        ((rho_s-rho).*g.*D50);

    van_rijn_1984 = NaN(size(D_star));

    for i = 1:numel(D_star)

        REP = sqrt(D_star(i));

        if REP > 1 && REP < 32

            K = 4*(REP^(-2/3));

        elseif REP >= 32

            K = 0.4;

        else

            K = NaN;

        end

        van_rijn_1984(i) = sqrt(K)*parker_sus(i);

    end

    s1 = suspension_threshold;
    s2 = bagnold_sus;
    s3 = parker_sus;
    s4 = van_rijn_1984;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function tau_c_star = calc_original_shields_curve(s_star)

    tau_c_star = 0.105.*(s_star).^(-0.3) + ...
        0.045.*exp(-35.*(s_star).^(-0.59));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function critical_shields = calculate_Parker_shields_curve(Re_particle)

    critical_shields = 0.5.*(...
        0.22.*(Re_particle.^(-0.6)) + ...
        0.06.*(10.^(-7.7.*(Re_particle.^(-0.6)))));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Re_p = calc_particle_Reynolds(rho_s,rho,g,D50,nu)

    spec_weight = (rho_s/rho)-1;

    Re_p = sqrt(spec_weight*g.*(D50.^3))./nu;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function D50 = calc_D50_from_Re_p(rho_s,rho,g,nu,Re_p)

    spec_weight = (rho_s/rho)-1;

    D50 = ((Re_p.*nu).^2./(spec_weight*g)).^(1/3);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function theta = calc_shields_number(rho_s,rho,depth,u,D50,g)

    kappa = 0.4;

    z0 = D50/30;

    u_star = (kappa*abs(u))./...
        log((0.37*depth)./(z0));

    theta = (rho*(u_star.^2))./...
        ((rho_s-rho)*g.*D50);

end

% References:
% (1) Vincent2018 = 