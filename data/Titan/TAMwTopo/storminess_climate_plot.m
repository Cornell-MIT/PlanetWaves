clc
clear
close all
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This script will produce plots of TAM wind speeds at Ligeia Mare and
% Ontario Lacus. It will also produce a table to the console of the daily
% average, storm average, and max storm across seasons and the Titan decade
% (as defined by Detelich et al. 2026, JGR:Planets)
%
% Author: Una Schneck (ugschneck@gmail.com)
% Last Modified: 11/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

all_lake = {'Ontario Lacus','Ligeia Mare'};   % lakes of interest 

%% --- Time Conversions --- %%
sec_per_Earth_day          = 86400;                                        % number of seconds in a single Earth day
Earth_days_per_year        = 365;                                          % number of Earth days in a single Earth year
TitanDay_EarthDays         = 15.945;                                       % number of Earth days in a single Titan day
TitanYear_EarthYears       = 29.5;                                         % number of Earth years in a single Titan year
TitanYear_EarthDays        = TitanYear_EarthYears * Earth_days_per_year;   % conversion bw Titan year and Earth year
Titan_days_per_Titan_year  = TitanYear_EarthDays / TitanDay_EarthDays;     % number of Titan days in a single Titan year
Hours_per_Titan_day        = TitanDay_EarthDays * 24;                      % number of hours in a Titan day

%% --- Modeling Sampling Info from Juan --- %%
years = 10;                                                                % data included 10 Titan years
sampling_freq = 1/6;                                                       % 1 sample per 6 hours
points_per_day = round(Hours_per_Titan_day * sampling_freq);
points_per_year = round(Titan_days_per_Titan_year * points_per_day);
total_points = years * points_per_year;
points_per_season = floor(points_per_year / 4);

get_original = 0;                                                          % 1 = pull original NC dataset which takes forever or 0 = load saved .mat

% pretty colors 
lake_colors = {'#DA344D','#3F88C5'};                                       % {Ontario Lacus, Ligeia Mare}

% Ontario Lacus (Southern Hemisphere)
season_names_s = {'Summer','Autumn','Winter','Spring'};

season_colors_s = {
    '#33FF99'  % Spring - Green
    '#FFE34D'  % Summer - Yellow
    '#FF4D6A'  % Autumn - Pink
    '#4DA6FF'  % Winter - Blue
};


% Ligeia Mare (Northern Hemisphere)
season_names_n = {'Autumn','Winter','Spring','Summer'};

season_colors_n = {
    '#FF4D6A'  % Autumn - Pink
    '#4DA6FF'  % Winter - Blue
    '#33FF99'  % Spring - Green
    '#FFE34D'  % Summer - Yellow
};

fig_fft = figure('Name','FFT of Wind Magnitude'); hold on; grid on; box on;
xlabel('Period (Titan Days)'); ylabel('|FFT|');
set(gca,'XScale','log','YScale','log','FontSize',20);

%% --- Loop over lakes --- %%
for p = 1:numel(all_lake)
    lake = all_lake{p};
    
    fig_mag = figure('Name',['Wind Mag Time Series at ',lake]); ax_mag = axes; hold on; grid on; box on;
    xlabel('Time (Titan Days)','Interpreter','latex'); ylabel('Wind speed, u$_{10}$ (m/s)','Interpreter','latex');

    fig_dir = figure('Name',['Wind Dir Time Series at ',lake]); ax_dir = axes; hold on; grid on; box on;
    xlabel('Time [Titan Days]'); ylabel('Wind direction [rad]');

    fig_pol = figure('Name',['Polar Plot of Wind Time Series at ',lake]); ax_pol = polaraxes; hold on;
    
    % Seasonally aligned composite time series
    fig_comp = figure('Name',['Seasonally Aligned Wind Time Series - ',lake]);
    ax_comp = axes;
    hold(ax_comp,'on');
    grid(ax_comp,'on');
    box(ax_comp,'on');
    
    xlabel(ax_comp,'Time within Seasonal Titan Year (Titan Days)');
    ylabel(ax_comp,'Wind speed, u_{10} (m/s)');
    
    % Reorder original seasons so Spring is first
    if strcmp(lake,'Ontario Lacus')
        season_order = [4 1 2 3];  % Spring, Summer, Autumn, Winter
    
    elseif strcmp(lake,'Ligeia Mare')
        season_order = [3 4 1 2];  % Spring, Summer, Autumn, Winter
    end
    
    composite_season_names = {'Spring','Summer','Autumn','Winter'};


    %% --- Load Wind Data --- %%
    if get_original
        warning('This will take forever to load, but here you go...');
        %fn = "C:\Users\Owner\OneDrive\Documents\00_Main\Work\MIT\External_Data\TAM.10mwinds.L24.table950.k1e-4.y181-190.6-hourly.nc";
        fn = fullfile(pwd, '..', '..', '..', '..', '..', 'MIT', 'External_Data', 'TAM.10mwinds.L24.table950.k1e-4.y181-190.6-hourly.nc');
        fileinfo = ncinfo(fn);
        lon = ncread(fn, 'lon');
        lat = ncread(fn, 'lat');
        uc = ncread(fn, 'ucomp',[1 1 1],[length(lon) length(lat) stopi]);
        vc = ncread(fn, 'vcomp',[1 1 1],[length(lon) length(lat) stopi]);

        if strcmp(lake,'Ontario Lacus')
            loni = 34;
            lati = 3; 
            season_colors = season_colors_s;
        elseif strcmp(lake,'Ligeia Mare')
            loni = 45; 
            lati = 31; 
            season_colors = season_colors_n;
        else
            error('need to specify a lake to load with coordinates')
        end
        u_ol = squeeze(uc(loni,lati,:));
        v_ol = squeeze(vc(loni,lati,:));
        mag_wind = sqrt(u_ol.^2 + v_ol.^2);                                % m/s
        angle_wind = deg2rad(mod(rad2deg(atan2(v_ol,u_ol)) + 360,360));    % radians

    else
        if strcmp(lake,'Ontario Lacus')
            load('OL_winds.mat','mag_wind','angle_wind')
            season_colors = season_colors_s;
        elseif strcmp(lake,'Ligeia Mare')
            load('LM_winds.mat','mag_wind','angle_wind')
            season_colors = season_colors_n;
        else
            error('Unknown lake');
        end
    end
    [wind_table,storm_thresh] = wind_statistics(mag_wind, points_per_day, points_per_year, years, lake);
    %% --- Seasonal & Time Indices --- %%
    L = length(mag_wind); 
    for yr = 1:years
        year_start = (yr-1)*points_per_year + 1;
        year_end   = min(year_start + points_per_year - 1, L);
        if year_start > L, break; end
        year_idx = year_start:year_end;
        mag_year = mag_wind(year_idx);
        t_start = (yr-1)*points_per_year;
        t = t_start + (1:length(year_idx));

        points_in_year = length(mag_year);
        
        season_edges = round(linspace(0, points_in_year, 5));
        
        for s = 1:4
        
            s_start = season_edges(s) + 1;
            s_end   = season_edges(s+1);
        
            idx = s_start:s_end;
            
            %% --- Seasonally aligned composite plot --- %%
            for q = 1:4
        
                % Original seasonal index
                s_comp = season_order(q);
        
                comp_start = season_edges(s_comp) + 1;
                comp_end   = season_edges(s_comp+1);
        
                comp_idx = comp_start:comp_end;
        
                % Position within the composite Titan year
                season_duration = Titan_days_per_Titan_year / 4;
        
                x_comp = (q-1)*season_duration + ...
                         (0:length(comp_idx)-1) / ...
                         max(length(comp_idx)-1,1) * season_duration;
        
                plot(ax_comp, x_comp, mag_year(comp_idx), ...
                    '.', ...
                    'Color', season_colors{s_comp}, ...
                    'HandleVisibility','off');
                yline(ax_comp,storm_thresh,'-k','Storm Threshold')
            end

            global_idx = year_idx(idx);

            plot(ax_mag, t(idx)/points_per_day, mag_year(idx), ...
                '.', 'Color', season_colors{s});
            
            plot(ax_dir, t(idx)/points_per_day, angle_wind(global_idx), ...
                '.', 'Color', season_colors{s});
            
            polarplot(ax_pol, angle_wind(global_idx), mag_year(idx), ...
                '.', 'Color', season_colors{s});
        end
        
        % Draw vertical line at year end
        if length(mag_year) == points_per_year
            xline(ax_mag,t(end)/points_per_day);
            xline(ax_dir,t(end)/points_per_day);
        end
    end
    
    %% --- Wind Rose --- %%
    figure('Name',['Wind Rose - ',lake]);
    h = wind_rose(wrapTo360(angle_wind + 180), mag_wind);  
   
    % fix up plot to look better
    for k = 1:length(h)
        if isprop(h(k), 'LineWidth')
            h(k).LineWidth = 2;         
        end
        if isprop(h(k), 'Color')
            h(k).Color = 'k';  
        end
    end
    ax = gca;
    ax.FontSize = 50;
    ax.FontWeight = 'bold';
    ax.GridLineStyle = '--';
    ax.GridAlpha = 0.7;
    
    %% --- Compute FFT --- %%
    dt = 6*3600;
    Fs = 1/dt;
    
    valid_idx = ~isnan(mag_wind);
    wind_fft = mag_wind(valid_idx);
    
    L_fft = length(wind_fft);
    
    Y = fft(wind_fft - mean(wind_fft));
    
    P2 = abs(Y/L_fft);
    P1 = P2(1:floor(L_fft/2)+1);
    
    if mod(L_fft,2) == 0
        P1(2:end-1) = 2*P1(2:end-1);
    else
        P1(2:end) = 2*P1(2:end);
    end
    
    f = Fs*(0:floor(L_fft/2))/L_fft;
    
    % Remove zero frequency
    period_seconds = 1 ./ f(2:end);
    period_Titan_days = period_seconds / ...
        (TitanDay_EarthDays*sec_per_Earth_day);
    
    figure(fig_fft);
    
    loglog(period_Titan_days, P1(2:end), ...
        'Color', lake_colors{p}, ...
        'LineWidth', 2, ...
        'DisplayName', lake);
end

figure(fig_fft);
xline(0.5,':k','1/2 Titan Day','LineWidth',1,'HandleVisibility','off','LabelVerticalAlignment','middle','FontSize',18,'LabelHorizontalAlignment','center');
OneTitanYr =  TitanYear_EarthDays / TitanDay_EarthDays;
xline(OneTitanYr,':k','1 Titan Year','LineWidth',1,'HandleVisibility','off','LabelVerticalAlignment','middle','FontSize',18,'LabelHorizontalAlignment','center');
legend('show','Location','southeast','FontSize',18);
xlim([1e-2 1e3]); % adjust period range
grid on;


% improve plot apperance globally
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

function [T,storm_threshold_all] = wind_statistics(mag_wind, points_per_day, points_per_year, years, lake)

    % Assign seasonal ordering based on hemisphere. Model starts in northern fall, which is southern summer
    if strcmp(lake,'Ontario Lacus')
        season_names = {'Spring','Summer','Autumn','Winter'};

    elseif strcmp(lake,'Ligeia Mare')
        season_names = {'Autumn','Winter','Spring','Summer'};

    else
        error('Unknown lake: specify Ontario Lacus or Ligeia Mare.');
    end

    mag_wind = mag_wind(:);
    L = length(mag_wind);

    valid_winds = mag_wind(~isnan(mag_wind));

    % Entire time series storm threshold
    wind_mean = mean(valid_winds);
    wind_std = std(valid_winds);
    storm_threshold_all = wind_mean + 3*wind_std;

    % Daily winds
    total_days = floor(L/points_per_day);

    daily_winds = reshape(mag_wind(1:total_days*points_per_day), ...
                          points_per_day, total_days);

    daily_mean = mean(daily_winds, 1, 'omitnan');

    % Calculate statistics
    results = NaN(5,3);
    storm_thresholds = NaN(5,1);

    for s = 1:4

        seasonal_winds = [];
        seasonal_daily = [];

        for yr = 1:years

            year_start = (yr-1)*points_per_year + 1;
            year_end = min(yr*points_per_year, L);

            if year_start > L
                break;
            end

            points_in_year = year_end - year_start + 1;

            season_edges = round(linspace(0, points_in_year, 5));
            
            s_start = year_start + season_edges(s);
            s_end   = year_start + season_edges(s+1) - 1;

            % Collect seasonal winds
            seasonal_winds = [seasonal_winds; mag_wind(s_start:s_end)];

            % Find all days within a season
            first_day = ceil((s_start-1)/points_per_day) + 1;
            last_day = floor(s_end/points_per_day);

            if first_day <= last_day
                seasonal_daily = [seasonal_daily, daily_mean(first_day:last_day)];
            end

        end

        % Average daily wind
        results(s,1) = mean(seasonal_daily, 'omitnan');

        % % Calculate season-specific storm threshold
        valid_seasonal_winds = seasonal_winds(~isnan(seasonal_winds));
        % 
        % seasonal_mean = mean(valid_seasonal_winds);
        % seasonal_std = std(valid_seasonal_winds);
        % 
        % storm_thresholds(s) = seasonal_mean + 3*seasonal_std;
        % Average storm wind using seasonal threshold
        %storm_winds = valid_seasonal_winds(valid_seasonal_winds > storm_thresholds(s));
        storm_winds = valid_seasonal_winds(valid_seasonal_winds > storm_threshold_all);
        results(s,2) = mean(storm_winds, 'omitnan');

        % Maximum storm wind
        results(s,3) = max(seasonal_winds, [], 'omitnan');

    end

    % Over all time
    results(5,1) = mean(daily_mean, 'omitnan');

    all_storm_winds = valid_winds(valid_winds > storm_threshold_all);

    results(5,2) = mean(all_storm_winds, 'omitnan');
    results(5,3) = max(valid_winds);

    storm_thresholds(5) = storm_threshold_all;

    % Print to table
    row_names = [season_names, {'Entire_Time_Series'}];

    T = array2table([results storm_thresholds], ...
    'VariableNames', {'Average_Daily_m_s', ...
                      'Average_Storm_m_s', ...
                      'Maximum_Storm_m_s', ...
                      'Storm_Threshold_m_s'}, ...
    'RowNames', row_names);

    % Print to console
    fprintf('\n');
    fprintf('============================================================\n');
    fprintf(' WIND STATISTICS: %s\n', lake);
    fprintf(' Hemisphere: %s\n', get_hemisphere(lake));
    fprintf('============================================================\n');

    for s = 1:5
        fprintf(' %s storm threshold: %.3f m/s\n', ...
                row_names{s}, storm_thresholds(s));
    end

    fprintf('============================================================\n');

    disp(T);

end

% Find hemisphere
function hemisphere = get_hemisphere(lake)

    if strcmp(lake,'Ontario Lacus')
        hemisphere = 'Southern';

    elseif strcmp(lake,'Ligeia Mare')
        hemisphere = 'Northern';

    else
        hemisphere = 'Unknown';
    end

end

