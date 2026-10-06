function [bedload,suspendedload] = calc_river_flux_birch(planet_name,river)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% riverine sediment flux based on Birch+2023 based on river's width and slope
% INPUTS:
%   planet_name    = name of planet to use (from Sam's paper)
%   river
%       width      = width of river cross-stream [m]
%       slope      = slope of river downstream [m/m]
% OUTPUTS:
%   bedload
%       D50    = grain size [m]
%       H      = river depth [m]
%       Q      = flow discharge [m3/s]
%       Qs     = sediment flux [m3/s]
%       Rep    = particle Reynolds number at D50
%       planet = planetary properties used
%   suspendedload
%       D50    = grain size [m]
%       H      = river depth [m]
%       Q      = flow discharge [m3/s]
%       Qs     = sediment flux [m3/s]
%       Rep    = particle Reynolds number at D50
%       planet = planetary properties used
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
addpath(genpath(fullfile('.','planetary_hydraulic_geometry-main')))             % https://github.com/sambirch-brown/planetary_hydraulic_geometry

channel_width = river.width;
channel_slope = river.slope;

bedload       = predict_bedload(channel_width,channel_slope,planet_name);
suspendedload = predict_suspended(channel_width,channel_slope,planet_name,'grain_size', 'invert');


end