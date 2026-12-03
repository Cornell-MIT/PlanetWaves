clc
clear
close all

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This script will calculate the maximum entrainment depth for wave-driven
% flows in Titan's lakes of varying composition over varying grain sizes
% and densities by comparing the oscillatory Shields threshold to the Shields
% number at the bed for the shoaling waves.
% The waves are produced by the script calc_Titan_OL_waves.m which is 
% invoked if run_waves = 1, otherwise it will run a past saved version to
% save on computation time. You can also set if the thresholds to be considered
% are 'constant' (boundary layer is always laminar, most conservative) or
% 'variable', in which case the boundary layer can be smooth or rough depending
% on the relative size of the grains. It will also report key values to the
% console including a table for average summer, summer max, and maximum wind speeds
% across all grain types and liquid compositions.
%
% MAIN PLOTS PRODUCED:
%   (1) wind speed vs wave height for varying lake compositions (input waves)
%   (2) entrainment depth vs wind speed
%   (3) entrainment depth vs grain size
%   (4) filled contours of possible lake basin bathymetries
%   (5) entrainment frequency as a function of depth
%   (6) wind speed histogram and associated wave heights
%   (7) grain size versus Reynold's number
%
% If run with run_waves = 0, takes about a minute to run, otherwise need to
% account for model to create waves across all wind speeds which adds time
%
% Author: Una Schneck (ugschneck@gmail.com)
% Last Modified: 11/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% WINDS OF INTEREST
% estimates from TAM using definition from Detelich+2026 language
summer_daily = 0.46; % southern summer daily average
summer_storm = 1.76; % southern summer storm average
summer_max   = 3.75; % summer maximum
u_max        = 4.5;  % maximum wind over all 10 model years

disp('====================================== RUNNING WAVE FLOW ENTRAINMENT ======================================')

run_waves = 0; % if true, will run PlanetWaves (calc_Titan_OL_waves.m), otherwise will load wave results from past run

% wave model
addpath(genpath(fullfile('..','..','planetwaves')))
% GCM surface winds
addpath(fullfile('..','..','data/Titan/TAMwTopo/'))
% simple bathymetry for Ontario Lacus using constant slope
addpath(fullfile('..','..','data/Titan/TitanLakes/Bathymetries/bathtub_bathy'))

if run_waves
    calc_Titan_OL_waves;
else
    pathname = [pwd,'\past_runs\Titan_DeepWaterWaves.mat'];
    last_created = dir(pathname).date;
    fprintf('Loading data from file run: %s\n',last_created);
    % Results from last run of Titan_DeepwaterWaves
    load('./past_runs/Titan_DeepwaterWaves.mat','test_speeds','time_to_run','wind_direction','zDep','buoy_loc','lakes','Planet','Model','H0','L0','T','C0','Cg0')
end

lakecolors = {'#F2D1C9','#E086D3','#8332AC','#462749'};

figure('Name','u v H inputs');
for i = 1:numel(lakecolors)
    plot(test_speeds,H0(i,:),'-','LineWidth',5,'Color',lakecolors{i},'DisplayName',lakes{i})
    hold on;
end
xlabel('wind speed [m/s]')
ylabel('wave height [m]')
grid on
legend('show')


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% type of threshold
case_types = {'constant','variable'}; % constant will assume data is laminar everywhere (~0.3 threshold) (including 'variable' in supplement)
case_variable = case_types{2}; 

if strcmp(case_variable,'constant')
    disp('Using laminar boundary layer threshold everywhere')
else
    disp('Using variable boundary layer threshold that depends on if the boundary layer is turbulent or laminar')
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

lake_slope = 2e-3;                                                         % slope of lake
alpha_0 = 0;                                                               % direction of wave impacting the shoreline
min_depth = 10^-4;                                                         % smallest depth of liquid column
d50 = 6.35e-5:1e-5:0.1;                                                    % median grain size [fines gravel] 

d = max(max(Model.bathy_map)):-lake_slope:min_depth;                       % liquid depth from wave model grid
d50 = linspace(d50(1),d50(end),100);                                       % vector of median grain size
rho_s = [800 940 1500];                                                    % sediment density [organic-ice ice organic]
max_steepness = calculate_critical_steepness([10 20 30]);                  % deepwater waves ~1/7 (Stokes 1880, Michell 1893, Toffoli 2010), shallow waves ~1/20 (10-20 degrees, Deigaard 1989, Shaffer 1993)
max_steepness = max_steepness(end);                                        % use the most steep to be most conservative

ol = 2; lm = 3;                                                            % labels for lake composition
org = 1; ice = 2; fluffy = 3;                                              % labels for grain density

max_d0_shoal = [];

% CALCULATE ENTRAINMENT DEPTH FOR SAND AND GRAVEL
% This depth corresponds to the depth where the shear stress at the bed due
% to oscillatory action of the shoaling wave exceeds threshold for motion
for c = 1:numel(lakes)

    [Planet, Model, Wind, Uniflow, Etc] = initalize_model(lakes{c}, time_to_run, wind_direction, zDep, buoy_loc);

    % smooth artifacts in wave model (introduces max of ~ 0.1 m error)
    H0(c,:) = smooth_waves(H0(c,:));
    T(c,:) = smooth_waves(T(c,:));
    L0(c,:) = smooth_waves(L0(c,:));

    for u = 1:numel(test_speeds)

            % shoaling waves
            L_shoal = L0(c,u) * sqrt(tanh(4*(pi^2)*d/(T(c,u)^2*Planet.gravity))); % Eckhart aproximation to not solve recursively for computation speed
            d_L = d ./ L_shoal;
            alpha = asin(tanh((2*pi.*d_L).*sin(alpha_0)));
            C_shoal = C0(c,u) * tanh(2*pi*d_L);
            n = 0.5 * (1 + ((4*pi*d_L)./sinh(4*pi*d_L)));
            Cg_shoal = n .* C_shoal;
            KR = sqrt(cos(alpha_0)./cos(alpha));
            KS = sqrt(Cg0(c,u)./Cg_shoal);
            H_shoal = KR .* KS .* H0(c,u);
            % orbital size, velocity, breaking wave condition
            d0_shoal = (H_shoal / 2) .* (1 ./ sinh(2*pi*d_L)); % <-- from Komar&Miller, for z = -d
            if test_speeds(u) == 0.7 || test_speeds(u) == 0.8
                max_d0_shoal = [max_d0_shoal max(d0_shoal,[],'omitnan')];
            end
            um_shoal = (H_shoal ) .* ((Planet.gravity * T(c,u)) ./ L_shoal) .* (1 ./ cosh(2*pi*d_L)); % <-- from Komar/Miller, deep-water
            break_frac = H_shoal ./ L_shoal;
            break_frac(break_frac >= max_steepness) = NaN;

            % meshgrid to vectorizing for computational speed
            [S, A] = meshgrid(rho_s, d50);  % [S,A] : [numel(d50), numel(rho_s)]

            shields = zeros(length(d), size(S, 1), size(S, 2));            % size : [numel(d), numel(d50), numel(rho_s)]
            KM_crash = zeros(length(d), size(A, 1), size(A, 2));           % size : [numel(d), numel(d50), numel(rho_s)]
            KM_turb_crash =  zeros(length(d), size(A, 1), size(A, 2));
            for z = 1:length(d)
                shields(z, :, :) = (Planet.rho_liquid * (um_shoal(z)^2)) ./ ((S - Planet.rho_liquid) * Planet.gravity .* A);
                KM_crash(z, :, :) =   0.341300 .* sqrt(d0_shoal(z) ./ A);    % fit for laminar data in Figure 4, Komar & Miller 1973 (see boundary_layer_threshold.m in estimating boundary layer folder)
                KM_turb_crash(z, :, :) = 0.182849 .* sqrt(d0_shoal(z) ./ A); % fit for turbulent data in Figure 4, Komar & Miller 1973 (see boundary_layer_threshold.m in estimating boundary layer folder)
            end

            for s = 1:numel(rho_s)

                for a = 1:numel(d50)

                    % across all depths                
                    shield_across_depth = squeeze(shields(:, a, s));  
                    KM_crash_across_depth = squeeze(KM_crash(:, a, s)); 
                    KM_turb_crash_across_depth = squeeze(KM_turb_crash(:,a,s));

                    
                    % shields number exceed Komar threshold 
                    entrained_depth_index_laminar = find(shield_across_depth > KM_crash_across_depth, 1, 'first');
                    entrained_depth_index_turb = find(shield_across_depth > KM_turb_crash_across_depth, 1, 'first');

                    % figure('Name','Shields Curves');
                    % plot(d,shield_across_depth,'-k')
                    % hold on
                    % plot(d,KM_crash_across_depth,'-r')
                    % plot(d,KM_turb_crash_across_depth,'-b')
                    % plot(d(entrained_depth_index_laminar),shield_across_depth(entrained_depth_index_laminar),'or')
                    % plot(d(entrained_depth_index_turb),shield_across_depth(entrained_depth_index_turb),'ob')
                    % set(gca,'YScale','log')
                    % ylabel('$\rho * u_m^2 / ((\rho_s - \rho)gD_{50}$','Interpreter','latex')
                    % xlabel('depth')
                    
                    if ~isempty(entrained_depth_index_turb) && ~isempty(entrained_depth_index_laminar)
                    
                        Re_particle_opt1 = um_shoal(entrained_depth_index_laminar) * d50(a) / Planet.nu_liquid;
                        Re_particle_opt2 = um_shoal(entrained_depth_index_turb)   * d50(a) / Planet.nu_liquid;
                    
                        if strcmp(case_variable, 'constant')
                            % if constant, use laminar
                            entrained_depth_index = entrained_depth_index_laminar;
                    
                        elseif Re_particle_opt1 > 100 || Re_particle_opt2 > 100
                            % turbulent particle boundary layer
                            entrained_depth_index = entrained_depth_index_turb;
                    
                        else
                            % laminar boundary layer
                            entrained_depth_index = entrained_depth_index_laminar;
                        end
                    
                    elseif ~isempty(entrained_depth_index_turb)
                    
                        % only turbulent prediction exists
                        entrained_depth_index = entrained_depth_index_turb;
                    
                    elseif ~isempty(entrained_depth_index_laminar)
                    
                        % only laminar prediction exists
                        entrained_depth_index = entrained_depth_index_laminar;
                    
                    else 
                        % otherwise leave empty
                        entrained_depth_index = [];
                    
                    end
  
                    if isempty(entrained_depth_index)
                        d_crash{s, c}(u, a) = NaN;  % Does not reach entrainment
                        boundary_layer_RE{s, c}(u, a) = NaN;
                    else
                        % Check if the wave breaks before entrainment happens
                        if H_shoal(entrained_depth_index) / L_shoal(entrained_depth_index) < max_steepness
                            d_crash{s, c}(u, a) = d(entrained_depth_index);% Entrainment happens before breaking
                            boundary_layer_RE{s, c}(u, a) = (um_shoal(entrained_depth_index)*d50(a))/Planet.nu_liquid;
                        else
                            d_crash{s, c}(u, a) = -999;                    % Reaches entrainment after breaking occurs
                            boundary_layer_RE{s, c}(u, a) = -999;
                        end
                    end
                end
            end

    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% PLOT ONE: PLOT OF ENTRAINMENT DEPTH VS WIND SPEED (w LAKE COMPOSITION)


% Colorblind-friendly colors
organicicecolor = {'#D55E00','#CC79A7','#882255','#AA4499'};
icecolor        = {'#0072B2','#56B4E9','#009E73','#332288'};
organiccolor    = {'#E69F00','#F0E442','#A6761D','#666666'};
% Marker shapes for lakes
symbols         = {'o','^','v','square'};

figure('Name','u vs entrainment depth')
hold on

xline(summer_daily,'-','summer daily average',...
    'LabelHorizontalAlignment','left','LineWidth',3,...
    'Color','k','HandleVisibility','off',...
    'LabelVerticalAlignment','middle','FontSize',16)

xline(summer_storm,'-','summer storm average',...
    'LabelHorizontalAlignment','left','LineWidth',3,...
    'Color','k','HandleVisibility','off',...
    'LabelVerticalAlignment','middle','FontSize',16)

xline(3.7,'-','summer maximum',...
    'LabelHorizontalAlignment','left','LineWidth',3,...
    'Color','k','HandleVisibility','off',...
    'LabelVerticalAlignment','middle','FontSize',16)

for s = 1:numel(rho_s)

    if s == 1
        mycolor = organicicecolor;
    elseif s == 2
        mycolor = icecolor;
    elseif s == 3
        mycolor = organiccolor;
    end

    for c = 1:numel(lakes)

        depth_entrain_sand = d_crash{s,c}(:,1);
        depth_entrain_sand(depth_entrain_sand == -999) = NaN;

        depth_entrain_grav = d_crash{s,c}(:,end);
        depth_entrain_grav(depth_entrain_grav == -999) = NaN;

        compare_sand{s}(c,:) = depth_entrain_sand;
        compare_grav{s}(c,:) = depth_entrain_grav;

        % Select marker
        mysymb = symbols{mod(c-1,numel(symbols))+1};

        % Sand: dotted line
        plot(test_speeds,depth_entrain_sand,...
            [':',mysymb],...
            'MarkerSize',5,...
            'Color',mycolor{c},...
            'LineWidth',2.5,...
            'MarkerFaceColor','none',...
            'DisplayName',[lakes{c} ' sand (rho = ' num2str(rho_s(s)) ')'])

        % Gravel: solid line
        plot(test_speeds,depth_entrain_grav,...
            ['-',mysymb],...
            'MarkerSize',5,...
            'Color',mycolor{c},...
            'LineWidth',2.5,...
            'MarkerFaceColor',mycolor{c},...
            'DisplayName',[lakes{c} ' gravel (rho = ' num2str(rho_s(s)) ')'])

    end
end

legend('show','Location','best')
grid on
box on

xlabel('Wind speed [m/s]')
ylabel('Maximum entrainment depth [m]')
xlim([0 4.5])

ax = gca;
ax.FontSize = 16;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Show some interesting values to console 

[~, idx_summer] = min(abs(test_speeds - summer_storm));
[~, idx_max]    = min(abs(test_speeds - u_max));
[~, idx_summer_max] = min(abs(test_speeds - summer_max));
grain_labels = {'organic-ice', 'ice', 'organic'};

disp('============================================================================')
fprintf('\nEntrainment depth at %.2f m/s (average southern storm)\n', test_speeds(idx_summer)); % average southern summer storm

% MAKE TABLE FOR SAND
fprintf('\nSAND (m)\n');
fprintf('%-20s', 'Lake');
for s = 1:numel(rho_s)
    fprintf('%15s', grain_labels{s});
end
fprintf('\n');
fprintf('%s\n', repmat('-', 1, 20 + 15*numel(rho_s)));
for c = 1:numel(lakes)
    fprintf('%-20s', lakes{c});
    for s = 1:numel(rho_s)
        sand_depth = compare_sand{s}(c, idx_summer);
        fprintf('%15.3f', sand_depth);
    end
    fprintf('\n');
end

% MAKE TABLE FOR GRAVEL
fprintf('\nGRAVEL (m)\n');
fprintf('%-20s', 'Lake');
for s = 1:numel(rho_s)
    fprintf('%15s', grain_labels{s});
end
fprintf('\n');
fprintf('%s\n', repmat('-', 1, 20 + 15*numel(rho_s)));
for c = 1:numel(lakes)
    fprintf('%-20s', lakes{c});
    for s = 1:numel(rho_s)
        grav_depth = compare_grav{s}(c, idx_summer);
        fprintf('%15.3f', grav_depth);
    end
    fprintf('\n');
end
disp('============================================================================')
disp('============================================================================')
fprintf('\n\nEntrainment depth at %.2f m/s (maximum summer storm)\n', summer_max); % southern storm maximum's extrainment depth

% MAKE SAND TABLE
fprintf('\nSAND (m)\n');
fprintf('%-20s', 'Lake');
for s = 1:numel(rho_s)
    fprintf('%15s', grain_labels{s});
end
fprintf('\n');
fprintf('%s\n', repmat('-', 1, 20 + 15*numel(rho_s)));
for c = 1:numel(lakes)
    fprintf('%-20s', lakes{c});
    for s = 1:numel(rho_s)
        sand_depth = compare_sand{s}(c, idx_summer_max);
        fprintf('%15.3f', sand_depth);
    end
    fprintf('\n');
end

% MAKE GRAVEL TABLE
fprintf('\nGRAVEL (m)\n');
fprintf('%-20s', 'Lake');
for s = 1:numel(rho_s)
    fprintf('%15s', grain_labels{s});
end
fprintf('\n');

fprintf('%s\n', repmat('-', 1, 20 + 15*numel(rho_s)));

for c = 1:numel(lakes)
    fprintf('%-20s', lakes{c});

    for s = 1:numel(rho_s)
        grav_depth = compare_grav{s}(c, idx_summer_max);
        fprintf('%15.3f', grav_depth);
    end

    fprintf('\n');
end
disp('============================================================================')
disp('============================================================================')
fprintf('\n\nEntrainment depth at %.2f m/s\n (maximum modeled winds over 10 Titan years)', test_speeds(idx_max)); % maximum wind's entrainment depth

% MAKE SAND TABLE
fprintf('\nSAND (m)\n');
fprintf('%-20s', 'Lake');
for s = 1:numel(rho_s)
    fprintf('%15s', grain_labels{s});
end
fprintf('\n');
fprintf('%s\n', repmat('-', 1, 20 + 15*numel(rho_s)));
for c = 1:numel(lakes)
    fprintf('%-20s', lakes{c});
    for s = 1:numel(rho_s)
        sand_depth = compare_sand{s}(c, idx_max);
        fprintf('%15.3f', sand_depth);
    end
    fprintf('\n');
end

% MAKE GRAVEL TABLE
fprintf('\nGRAVEL (m)\n');
fprintf('%-20s', 'Lake');
for s = 1:numel(rho_s)
    fprintf('%15s', grain_labels{s});
end
fprintf('\n');
fprintf('%s\n', repmat('-', 1, 20 + 15*numel(rho_s)));
for c = 1:numel(lakes)
    fprintf('%-20s', lakes{c});
    for s = 1:numel(rho_s)
        grav_depth = compare_grav{s}(c, idx_max);
        fprintf('%15.3f', grav_depth);
    end
    fprintf('\n');
end
disp('============================================================================')
disp('============================================================================')
avg_sand_diff = mean(compare_sand{2}(2,:)-compare_sand{2}(3,:),'omitnan');
avg_grav_diff = mean(compare_grav{2}(2,:)-compare_grav{2}(3,:),'omitnan');
std_sand_diff = std(compare_sand{2}(2,:)-compare_sand{2}(3,:),'omitnan');
std_grav_diff = std(compare_grav{2}(2,:)-compare_grav{2}(3,:),'omitnan');
fprintf('Average difference between depth of entrainment over varying surface winds:\n\t%f %c %f m (sand)\n\t%f %c %f (gravel)\n',avg_sand_diff,char(177),std_sand_diff,avg_grav_diff,char(177),std_grav_diff)
disp('============================================================================')
disp('============================================================================')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% PLOT TWO: ENTRAINMENT DEPTH VS GRAIN SIZE (w LAKE COMPOSITION)

figure('Name','d50 vs entrainment depth');
for c = 1:numel(lakes)
    entrainment_depth = d_crash{ice,c}(end,:);
    entrainment_depth(entrainment_depth==-999) = NaN;
    plot(d50,d_crash{ice,c}(end,:),'-','LineWidth',3,'Color',lakecolors{c},'DisplayName',strrep(lakes{i},'-',' '))
    hold on
end
legend('show')
xlabel('d50')
ylabel('entrainment depth')
grid on;
hold off
set(gca,'XScale','log')


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% PLOT 3: ENTRAINMENT DEPTH FOR SMALL ICE GRAINS IN ONTARIO LACUS
[~,summer_avg] = min(abs(test_speeds - summer_storm)); % use summer wind average (~1.8 m/s)
ice_entrain_summer_average = d_crash{ice,2}(summer_avg,1);
map_entrainment_depth_in_Ontario_Lacus(ice_entrain_summer_average)

fprintf('Fine sand ice grains in Ontario Lacus composition are entrained to depth %0.1f m for summer storm conditions\n',ice_entrain_summer_average)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOT 4: Entrainment Frequency PLot

% climate model results for surface wind speeds
load('OL_winds','mag_wind','angle_wind');

% Isolate southern summer winds
points_per_day = 64;
titan_days_per_year = 674;         
points_per_year = titan_days_per_year * points_per_day;
points_per_season = floor(points_per_year / 4);
years = floor(length(mag_wind) / points_per_year);
autumn_idx = cell(years,1);
winter_idx = cell(years,1);
spring_idx = cell(years,1);
summer_idx = cell(years,1);
for y = 1:years
    year_start = (y-1)*points_per_year + 1;
    autumn_idx{y} = year_start : year_start + points_per_season - 1;
    winter_idx{y} = year_start + points_per_season : year_start + 2*points_per_season - 1;
    spring_idx{y} = year_start + 2*points_per_season : year_start + 3*points_per_season - 1;
    summer_idx{y} = year_start + 3*points_per_season : year_start + 4*points_per_season - 1;
end
autumn_all = [autumn_idx{:}];
winter_all = [winter_idx{:}];
spring_all = [spring_idx{:}];
summer_all = [summer_idx{:}];
wind_S_summer = mag_wind(winter_all);                                      % northern winter = southern summer

% Calculate fraction of time for max entrainment
figure('Name','Rarity of observation');
hold on
grid on
ylabel('Minimum entrainment depth [m]', 'Interpreter', 'latex', 'FontSize',25)
xlabel('Fraction of time (\%)','Interpreter','latex','FontSize',25)
set(gca,'XScale','log')
xlim([10^-2 200])
ylim([0 1])
set(gca,'YDir','reverse')
yline(ice_entrain_summer_average,'-',sprintf('summer storm average (u$_{10}$ = %0.2f m/s)',summer_storm),'Color',[0.5 0.5 0.5],'LineWidth',2,'HandleVisibility','off','Interpreter','latex')
ax = gca;
ax.FontSize = 20; 

wind_label = {'All Seasons','Southern Summer'};
for wind_climate = 1:2                                                     % first loop is all winds, second is just the subset for southern summer

    %  Entrainment Depth vs Fraction of time
    if wind_climate == 1
        wind = mag_wind;
        linecolor = 'k';
    elseif wind_climate == 2
        wind = wind_S_summer;
        linecolor = 'r';
    end

    % make wind speed bins 
    bin_size = 0.1;                                                         % m/s
    edges_hist = 0.0:bin_size:max(wind)+bin_size;                           % edge of bins for histcount 
    [counts, ~] = histcounts(wind, edges_hist);                             % count up number of occurences within each bin
    

    frac_time_bins = counts / sum(counts);                                  % fraction of time per bin
    bin_centers = edges_hist(1:end-1) + diff(edges_hist)/2;                 % assign wind speed to value at center of bin
    

    depth_entrain_grav(isnan(depth_entrain_grav)) = 0;
    depth_entrain_sand(isnan(depth_entrain_sand)) = 0;
    depth_entrain_sand_interp  = interp1(test_speeds, depth_entrain_sand, bin_centers, 'linear', NaN);
    depth_entrain_grav_interp = interp1(test_speeds, depth_entrain_grav, bin_centers, 'linear', NaN);
    depth_entrain_sand_interp(isnan(depth_entrain_sand_interp)) = 0;
    depth_entrain_grav_interp(isnan(depth_entrain_grav_interp)) = 0;

    %cumulative time at least depth Y 
    cum_time_sand = flip(cumsum(flip(frac_time_bins)));
    cum_time_grav = cum_time_sand;  % same time distribution
    % Add zero-depth no-move time to beginning
    xvals = [1; cum_time_sand'];   % start at 100% at zero depth
    y_sand = [0; depth_entrain_sand_interp'];
    y_grav = [0; depth_entrain_grav_interp'];
    

    plot(xvals.*100, y_sand, ':', 'LineWidth', 3, 'Color', linecolor, 'DisplayName',['Fine Sand (63.5 $\mu$m), ', wind_label{wind_climate}]);
    plot(xvals.*100, y_grav, '-', 'LineWidth', 3, 'Color', linecolor,'DisplayName',['Cobbles (0.1 m), ', wind_label{wind_climate}]);

    [y_sand_unique,i_unique,~] = unique(y_sand);
    x_vals_sand_unique = xvals(i_unique).*100;
    [y_grav_unique,i_unique,~] = unique(y_grav);
    x_vals_grav_unique = xvals(i_unique).*100;

    time_at_1m_sand(wind_climate) = interp1(y_sand_unique,x_vals_sand_unique,1);
    time_at_1m_grav(wind_climate) = interp1(y_grav_unique,x_vals_grav_unique,1);
    time_at_avgsum_sand(wind_climate) = interp1(y_sand_unique,x_vals_sand_unique,ice_entrain_summer_average);
    time_at_avgsum_grav(wind_climate) = interp1(y_grav_unique,x_vals_grav_unique,ice_entrain_summer_average);
    
    
end

box on;
legend('show','Location','best','Interpreter','latex')
hold off

disp('============================================================================')
fprintf('Sand time at 1-m depth: %f (all) -- %f (southern summer) percent of time\n',time_at_1m_sand)
fprintf('Cobble time at 1-m depth: %f (all) -- %f (southern summer) percent of time\n',time_at_1m_grav)
fprintf('Sand time at %0.1f-m depth: %f (all) -- %f (southern summer) percent of time\n',ice_entrain_summer_average,time_at_avgsum_sand)
fprintf('Cobble time at %0.1f-m depth: %f (all) -- %f (southern summer) percent of time\n',ice_entrain_summer_average,time_at_avgsum_grav)
disp('============================================================================')

figure('Name','Wind climate and waves reference')
% wind speed histogram
edges = 0:0.01:max(mag_wind);
centers = edges(1:end-1) + diff(edges)/2;
no_waves = mag_wind < 0.5;
no_waves_count = histcounts(mag_wind(no_waves), edges)/ numel(mag_wind);
waves_count = histcounts(mag_wind(~no_waves), edges)/ numel(mag_wind);
subplot(2,1,1)
stairs(centers, no_waves_count, 'k', 'LineWidth', 1.5)
hold on
bar(centers, waves_count, 1, 'FaceColor','k','EdgeColor','k')
xlabel('wind speed, u$_{10}$ [m/s]','Interpreter','latex','FontSize',25)
ylabel('Fraction of time','Interpreter','latex','FontSize',25)
xlim([0 5])
grid on;
box on;
ax = gca;
ax.FontSize = 20; 

% wind speed vs wave height
subplot(2,1,2)
for i = 1:numel(lakecolors)
    H = H0(i,:);
    H(H==0) = NaN;
    plot(test_speeds,H,'-','LineWidth',5,'Color',lakecolors{i},'DisplayName',strrep(lakes{i},'-',' '))
    hold on;
end
xline(0.5,':k','HandleVisibility','off')
xlabel('wind speed, u$_{10}$ [m/s]','Interpreter','latex','FontSize',25)
ylabel('wave height [m]','Interpreter','latex','FontSize',25)
grid on
legend('show')
xlim([0 5])
box on;
ax = gca;
ax.FontSize = 20; 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOT 5: Boundary Layer Reynold's Number (Fig 6 Komar&Miller)

speed_color = winter(numel(test_speeds));
figure('Name','D vs Re')
hold on
yline(100)
for s = 2%1:numel(rho_s)

    if s == 1
        mycolor = organicicecolor;
    elseif s == 2
        mycolor = icecolor;
    elseif s == 3
        mycolor = organiccolor;
    end

    for c = 2%1:numel(lakes)

        for u = 1:numel(test_speeds)
            RE_waves = boundary_layer_RE{s, c}(u, :);
            plot(d50,RE_waves,'Color',speed_color(u,:));
        end

    end

end
xlabel('D50')
ylabel('Re = u_mD/v')
set(gca,'YScale','log')
set(gca,'XScale','log')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function crit_steepness = calculate_critical_steepness(breaking_angle_deg)
    crit_steepness = tan(deg2rad(breaking_angle_deg))./pi; 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% References:
% (1) Detelich+2026 = Detelich et al., (2026) "Modeling the Seasonality of Wind-Driven Hydrocarbon Waves in Titan's Polar Lakes" Journal of Geophysical Research: Planets
% (2) Komar&Miller  = Komar & Miller, (1973) "The Threshold of Sediment Movement Under Oscillatory Water Waves" Journal of Sedimentary Research