function [myHsig,energy,wn,cg] = run_PlanetWaves_LakeSuperior(results_text)
    
    % RUNS PLANETWAVES TO WAVES IN LAKE SUPERIOR CONDITIONS (BUT UNIFORM DEPTH)
    
    warning('need to streamline process of moving outputs of find_fetch.py to matlab scripts to run model')
    
    save_name = 'PlanetWaves_LakeSuperior_boundarylimiter.mat'; % save results to be checked in validation against buoy data and UMWM results
     
    addpath(genpath(fullfile('..','planetwaves')))
    addpath(fullfile('..','data','Earth','GreatLakes','LakeSuperior'))
    % from find_fetch.py 
    load(fullfile('..','data','Earth','GreatLakes','LakeSuperior','BathyData','LakeSuperior_cleaned.mat'))
    zDep = -squeeze(LS);
    
    % Create/update text output file
    %results_text = 'MSS_HSIG_results_limit_kD.txt';
    fid = fopen(results_text, 'w');   % 'w' overwrites existing file
    
    fprintf(fid, 'WindSpeed\tMSS\tHSIG\n');
    fprintf(fid, '-----------------------------\n');

    % MODEL INPUTS
    planet_to_run = 'Earth';
    buoy_loc = [6618 1729];                                                    % grid location [x,y]
    % from find_fetch.py
    grid_resolution = [4542.948547909539 92.66280063299297];                   % pixel width and pixel height [m]
    test_speeds = 1:20;                                                        % wind speed
    time_to_run = 60*10;                                                       % time to run model
    wind_direction = 0;                                                        % wind direction
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % FILL MODEL
    % degrade depth profile so model doesnt take as long to run
    [zDep,buoy_loc,grid_resolution] = degrade_depth_resolution(zDep,buoy_loc,grid_resolution,0.02);
    zDep = 273.5.*ones(12,12);                                                % overwrite with water column depth at buoy
    % populate model classes
    [Planet,Model,Wind,Uniflow,Etc] = initalize_model(planet_to_run,time_to_run,wind_direction,zDep,buoy_loc);
    % adjust anenometer height to buoy
    Model.z_data = 3.6;
    
   
    % update grid resolution
    Model.gridX = 20*1000;                                              
    Model.gridY = 20*1000;                                               
    
    Model.long = 6;                                                  
    Model.lat = 6; 


    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % RUN MODEL
    
    % Preallocate cell arrays to store results
    myHsig = cell(1, numel(test_speeds));
    htgrid = cell(1, numel(test_speeds));
    E_spec = cell(1, numel(test_speeds));
    Cg = cell(1,numel(test_speeds));
    
    for i = 1:numel(test_speeds)
    
        Wind.speed = test_speeds(i);
        Model = calc_cutoff_freq(Planet,Model,Wind);
    
        [myHsig{i}, htgrid{i}, wn_e_spectrum, mean_slope, ~ , ~, ~] = makeWaves(Planet, Model, Wind, Uniflow, Etc);  
        if ~isempty(wn_e_spectrum{end})
            energy{i} = squeeze(sum(wn_e_spectrum{end}.E(Model.long,Model.lat,:,:),4));
            wn{i} = squeeze(sum(wn_e_spectrum{end}.k(Model.long,Model.lat,:,:),4));
            cg{i} = squeeze(sum(wn_e_spectrum{end}.cg(Model.long,Model.lat,:,:),4));
            MSS(i) = mean_slope(Model.long,Model.lat);
            HSIG(i) = htgrid{i}{end}(Model.long,Model.lat);
        else
            MSS(i) = -999;
            HSIG(i) = -999;
        end

        %save(save_name,'myHsig','energy','wn','cg','MEAN_SLOPE','-append')
        fprintf(fid, '%d\t%.6f\t%.6f\n', test_speeds(i), MSS(i), HSIG(i));
        fclose(fid);
        fid = fopen(results_text,'a');    % reopen in append mode so file is updated on disk
    end
    fclose(fid);
    T = table(test_speeds(:), MSS(:), HSIG(:),'VariableNames', {'U', 'MSS', 'HSIG'});

    disp(T)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %  PLOT RESULTS
    %make_plots(Planet,Model,Wind,test_speeds,myHsig, htgrid,energy,wn)

    disp('done')
end

