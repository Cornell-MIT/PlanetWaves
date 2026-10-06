clc
clear
close all

% Calculating R on Ontario Lacus

addpath(genpath(fullfile('subroutines')));
addpath('C:\Users\Owner\OneDrive\Documents\00_Main\Work\Github_Repos\PlanetWaves\data\Titan\TitanLakes\shoreline')
addpath('C:\Users\Owner\OneDrive\Documents\00_Main\Work\Github_Repos\PlanetWaves\data\Titan\TAMwTopo')

load('ontariolacus_shoreline.mat','lon','lati')

x = lon(2:end);
y = lati(2:end);
Titan_Radius_m = 2575*1000;
[x, y] = deg2utm(y, x, Titan_Radius_m);

x = x(1:5:end);
y = y(1:5:end);

figure
scatter(x,y,10)
hold on

plot(x(69),y(69),'or','MarkerFaceColor','r')
plot(x(264),y(264),'og','MarkerFaceColor','g')

% TAM
load('OL_winds.mat','mag_wind','angle_wind')
wind_mag = mag_wind;
wind_angle_deg = wrapTo360(round((angle_wind))); % wind going from west to east = 0, positive CCW
step_size = 1;
end_size = numel(mag_wind);
wind_mag = wind_mag(1:step_size:end_size);
wind_angle_deg = wind_angle_deg(1:step_size:end_size);
wind_mag = round(wind_mag,1);
figure;
wind_rose(wind_angle_deg,wind_mag)
title('TAM, Ontario lacus')

%[x,y] = turn_into_circle(x,y);

% planet_to_run = "Titan";
% 
% % if strcmp(planet_to_run,"Earth")
% 
%     Planet.rho_s = 2.65*1000;
%     Planet.rho   = 998.21;
%     Planet.nu    = 1.2e-6;
%     Planet.g     = 9.81;
% 
% elseif strcmp(planet_to_run,"Titan")
% 
%     Planet.rho_s = 940;
%     Planet.rho   = 588.15;
%     Planet.nu    = 8.084e-7;
%     Planet.g     = 1.352;
% 
% end
% % run model for estimated river input
% [max_susload_dominated,max_bedload_dominated] = calc_riverine_flux(Planet,Titan_saraswati_max);
% [min_susload_dominated,min_bedload_dominated] = calc_riverine_flux(Planet,Titan_saraswati_min);

planet_name = 'titan_cold';

saraswati.slope = [4e-4 2e-3];
saraswati.width = [175 700];

bedload_D50 = NaN(1,2);
bedload_Q   = NaN(1,2);
bedload_Qs  = NaN(1,2);
bedload_H   = NaN(1,2);

suspended_D50 = NaN(1,2);
suspended_Q   = NaN(1,2);
suspended_Qs  = NaN(1,2);
suspended_H   = NaN(1,2);

for k = 1:2
    river.slope = saraswati.slope(k);
    river.width = saraswati.width(k);

    [bedload,suspended] = calc_river_flux_birch(planet_name, river);

    bedload_D50(k) = bedload.D50;
    bedload_Q(k)   = bedload.Q;
    bedload_Qs(k)  = bedload.Qs;
    bedload_H(k)   = bedload.H;

    suspended_D50(k) = suspended.D50;
    suspended_Q(k)   = suspended.Q;
    suspended_Qs(k)  = suspended.Qs;
    suspended_H(k)   = suspended.H;
end


intermittency_factor = [1e-4 1e-3 1e-2 1e-1 1];
max_River_Flux_suspended = intermittency_factor.*max(suspended_Qs);
max_River_Flux_bedload = intermittency_factor.*max(bedload_Qs);
min_River_Flux_suspended = intermittency_factor.*min(suspended_Qs);
min_River_Flux_bedload = intermittency_factor.*min(bedload_Qs);


Planet.rho = bedload.planet.rho;
Planet.nu  = bedload.planet.nu;
Planet.rho_s = bedload.planet.ps;
Planet.g     = bedload.planet.g;

% run model for max wave littoral transport
Qs_waves = calc_Qs_waves(x,y,wind_mag(:),wind_angle_deg(:),Planet.rho,Planet.nu,Planet.rho_s,Planet.g);

Qs_waves(Qs_waves==0) = NaN;


% close all

n = 256;  % Number of color steps

red = [ones(1, n/2), linspace(1, 0, n/2)]';  % Red channel: Blue -> White -> Red
green = [zeros(1, n/2), ones(1, n/2)]';      % Green channel: Blue -> White -> Red
blue = [linspace(1, 0, n/2), ones(1, n/2)]';  % Blue channel: Blue -> White -> Red

figure;
%plot(x,y,'-ok')
%hold on
%fill(x,y,[0 0.7 0.7],'FaceAlpha',0.2)
scatter(x,y,10,Qs_waves,'filled')
colorbar

title("Qs max from waves")
axis equal padded
set(gca,'YTickLabel',[]);
set(gca,'XTickLabel',[]);
title('Qs max from waves')

cmap1 = winter(128);
cmap2 = spring(128);
combined = [cmap1; cmap2];  

disp('==== MAXIMUM ==== ')
for i = 1:numel(intermittency_factor)

    max_R_susload = max_River_Flux_suspended(i)./Qs_waves;
    max_R_bedload = max_River_Flux_bedload(i)./Qs_waves;
    % pt == 69 || pt == 264
    fprintf('==== Intermittency:  %f   ======\n',intermittency_factor(i))
    fprintf('Bedload, at eastern shore: %f\n',max_R_bedload(69))
    fprintf('Susload, at eastern shore: %f\n',max_R_susload(69))
    fprintf('Bedload, at point western shore: %f\n',max_R_bedload(264))
    fprintf('Susload, at point western shore: %f\n',max_R_susload(264))

    biggest = max(abs(log10(max_R_susload)));

    figure('Name',['Max Suspended (Intermittency = ',num2str(intermittency_factor(i))]);
    %plot(x,y,'-ok')
    %hold on
    %fill(x,y,[0 0.7 0.7],'FaceAlpha',0.2)
    scatter(x,y,10,log10(max_R_susload),'filled')
    colormap(combined);
    cb = colorbar;
    ylabel(cb,'log10(R)','FontSize',16, 'Rotation',270)
    clim([-biggest biggest])
    title(sprintf("R (suspended load dominated river (Intermittency = %e)",intermittency_factor(i)));
    axis equal padded
    set(gca,'YTickLabel',[]);
    set(gca,'XTickLabel',[]);

    biggest = max(abs(log10(max_R_bedload)));
    
    figure('Name',['Max Bedload (Intermittency = ',num2str(intermittency_factor(i))]);
    %plot(x,y,'-ok')
    %hold on
    %fill(x,y,[0 0.7 0.7],'FaceAlpha',0.2)
    scatter(x,y,10,log10(max_R_bedload),'filled')
    colormap(combined)
    cb = colorbar;
    ylabel(cb,'log10(R)','FontSize',16, 'Rotation',270)
    clim([-biggest biggest])
    title(sprintf("R (bedload dominated river (Intermittency = %e)",intermittency_factor(i)));
    axis equal padded
    set(gca,'YTickLabel',[]);
    set(gca,'XTickLabel',[]);
end

disp('==== MINIMUM ==== ')
for i = 1:numel(intermittency_factor)

    min_R_susload = min_River_Flux_suspended(i)./Qs_waves;
    min_R_bedload = min_River_Flux_bedload(i)./Qs_waves;

    fprintf('==== Intermittency:  %f   ======\n',intermittency_factor(i))
    fprintf('Bedload, at eastern shore: %f\n',min_R_bedload(69))
    fprintf('Susload, at eastern shore: %f\n',min_R_susload(69))
    fprintf('Bedload, at point western shore: %f\n',min_R_bedload(264))
    fprintf('Susload, at point western shore: %f\n',min_R_susload(264))

    biggest = max(abs(log10(min_R_susload)));

    figure('Name',['Min Suspended (Intermittency = ',num2str(intermittency_factor(i))]);
    %plot(x,y,'-ok')
    %hold on
    %fill(x,y,[0 0.7 0.7],'FaceAlpha',0.2)
    scatter(x,y,10,log10(min_R_susload),'filled')
    colormap(combined);
    cb = colorbar;
    ylabel(cb,'log10(R)','FontSize',16, 'Rotation',270)
    clim([-biggest biggest])
    title(sprintf("R (suspended load dominated river (Intermittency = %e)",intermittency_factor(i)));
    axis equal padded
    set(gca,'YTickLabel',[]);
    set(gca,'XTickLabel',[]);

    biggest = max(abs(log10(min_R_bedload)));
    
    figure('Name',['Min Bedload (Intermittency = ',num2str(intermittency_factor(i))]);
    %plot(x,y,'-ok')
    %hold on
    %fill(x,y,[0 0.7 0.7],'FaceAlpha',0.2)
    scatter(x,y,10,log10(min_R_bedload),'filled')
    colormap(combined)
    cb = colorbar;
    ylabel(cb,'log10(R)','FontSize',16, 'Rotation',270)
    clim([-biggest biggest])
    title(sprintf("R (bedload dominated river (Intermittency = %e)",intermittency_factor(i)));
    axis equal padded
    set(gca,'YTickLabel',[]);
    set(gca,'XTickLabel',[]);
end