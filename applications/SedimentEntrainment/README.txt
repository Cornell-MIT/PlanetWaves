Scripts for sediment entrainment under tides and waves

MAIN SCRIPTS
(1) RUN_tidal_entrainment                  : predictions for normalized shear from tidal flows in straits and nearshore on Shields diagram
(2) RUN_wave_entrainment                   : predictions for depth of entrainment under waves on Titan (bedload)
			                       - relies on wave model for deepwater wave properties from calc_Titan_OL_waves.m
			                         where past runs of this script are stored in past_runs/Titan_DeepwaterWaves.mat
			                       - for some plots with Ontario bathymetry, relies on map_entrainment_depth_in_Ontario_lacus
SUB-ROUTINES:
(1) calc_Titan_OL_waves                    : produces the deepwater waves used as inputs for the wave driven flow calculations 
(2) map_entrainment_depth_in_Ontario_Lacus : maps the contours of interest for sediment entrainment onto the bathymetry for Ontario Lacus for
                                             comparison with RADAR in ArcGIS
ADDITIONAL SCRIPTS
(1) RUN_max_settling_time                  : for a given depth, this script will make predictions for how long it will take grains of different
				             densities in Titan's lakes of varying composition to settle out of suspension (based on Dietrich's
				             still-water estimations)
(2) RUN_hydraulic_smoothness_sensitivity   : calculates the percent difference on the velocity profile with depth for different 
				             assumptions of hydraulic roughness
(3) boundary_layer_threshold               : estimating the oscillatory boundary layer threshold for laminar and turbulent flow from past 
	                                     labratory estimates (which have been digitized in the estimating_threshold_bounary folder)