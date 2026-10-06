clc
clear
close all

% max fetch of Ontario Lacus = 2.2941e5 m

addpath(genpath(fullfile('..','..','planetwaves')))

lake = 'Titan-Saraswati-cold';

zDep = 100.*ones(25,300);
b1 = round(size(zDep,1)/2);
b2 = round(size(zDep,2)/2);
buoy_loc = [b2 b1];
grid_resolution = [1000 1000];
wind_speeds = 1:4;%0.3:0.1:4.6;
time_to_run = 60*10;  
wind_direction = deg2rad(0);

for i = 1:numel(wind_speeds)

    % populate model classes
    [Planet,Model,Wind,Uniflow,Etc] = initalize_model(lake,time_to_run,wind_direction,zDep,buoy_loc);

    % update model class
    Model.gridX = grid_resolution(1);                                              
    Model.gridY = grid_resolution(2);    
    Model.Dirdim = 8;
    Wind.speed = wind_speeds(i);
    Model = calc_cutoff_freq(Planet,Model,Wind);
    [~, htgrid, ~, ~, ~,~, PeakWave] = makeWaves(Planet, Model, Wind, Uniflow, Etc);  

    if ~isempty(htgrid{end})
        wave_heights{i} = htgrid{end}(:, b1);
        wave_period{i}  = PeakWave.T_weighted(:,b1);
        wave_length{i}  = PeakWave.L(:,b1);
    
        % figure;
        % imagesc(1:size(zDep,1),1:size(zDep,2),htgrid{end})
        % hold on
        % plot(b1,b2,'or')
        % axis image
        % set(gca, 'YDir', 'reverse');
        % xlabel('col')
        % ylabel('row')
        % title(num2str(wind_speeds(i)))
        % drawnow
        % 
        % FETCH = 1*Model.gridY:Model.gridY:size(zDep,2)*Model.gridY;
        % figure;
        % plot(FETCH,wave_heights{i})
        % xline(2.2941e5)
    else
        wave_heights{i} = zeros(size(zDep,2),1);
        wave_period{i}  = NaN(size(zDep,2),1);
        wave_length{i}  = NaN(size(zDep,2),1);
    end
end

% lookup table
%  Rows    = wind speed
%  Columns = fetch

Htable = NaN(numel(wind_speeds),numel(FETCH));
Ttable = NaN(numel(wind_speeds),numel(FETCH));
Ltable = NaN(numel(wind_speeds),numel(FETCH));

for i = 1:numel(wind_speeds)
    Htable(i,:) = wave_heights{i}(:)';
    Ttable(i,:) = wave_period{i}(:)';
    Ltable(i,:) = wave_length{i}(:)';
end

% interpolate and populate class
WAVE_LOOKUP.H = griddedInterpolant({wind_speeds,FETCH},Htable,'linear','nearest');
WAVE_LOOKUP.T = griddedInterpolant({wind_speeds,FETCH},Ttable,'linear','nearest');
WAVE_LOOKUP.L = griddedInterpolant({wind_speeds,FETCH},Ltable,'linear','nearest');

% example:
% for wind speed of 2.5 m/s and fetch of 100 km
% H = WAVE_LOOKUP.H(2.5,100000);
% T = WAVE_LOOKUP.T(2.5,100000);
% L = WAVE_LOOKUP.L(2.5,100000);

% Fine grid for interpolated H
wind_fine  = linspace(min(wind_speeds), max(wind_speeds), 100);
fetch_fine = linspace(min(FETCH), max(FETCH), 300);

[FETCH_GRID, WIND_GRID] = meshgrid(fetch_fine, wind_fine);

% Evaluate interpolant
H_interp = WAVE_LOOKUP.H(WIND_GRID, FETCH_GRID);

% Contour plot
figure;
contourf(FETCH_GRID/1000, WIND_GRID, H_interp, 20, 'LineColor', 'none');

colorbar;
xlabel('Fetch (km)');
ylabel('Wind speed (m/s)');
title('Wave Height H');

hold on;
xline(2.2941e5/1000, 'r--', 'LineWidth', 2);