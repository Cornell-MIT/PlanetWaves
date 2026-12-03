clc
clear
close all

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run this script to replicate the raw figures and in-text values used in
% Schneck et al. "Waves and tides could mobilize sediment in Titan's 
% hydrocarbon seas". 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% (1) FOR TIDES
RUN_tidal_entrainment; % Figure 3 (main text)
drawnow;
input('Done! press enter to continue, will close prev figures') 
RUN_tidal_flow_phase;  % Figure 4 (main text)
drawnow
input('Done! press enter to continue, will close prev figures') % press enter to continue, will close prev figures


% (2) WAVES
RUN_max_settling_time; % Figure 7 (main text) and Figure S2 (supplement)
drawnow;
input('Done! press enter to continue, will close prev figures') % press enter to continue, will close prev figures
RUN_wave_entrainment;  % Figure S1b-c, Figure 5 (main text), Figure S7, Figure S6, Figure 6a (main text), Figure S4
drawnow;
disp('done!') 
