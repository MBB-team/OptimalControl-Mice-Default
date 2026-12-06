%% cleaning before starting
 
close all force
clear
clc

%% data transformations flags

%flag corresponding to RT transformation
log_rt_plt_flag = 0; % 1: log-transform RT/PLT, 0 otherwise

%flag corresponding to correcting RT for group mean and biases
mean_corrected_flag = 1;
corrected_for_response_side_flag = 1;
corrected_for_cue_side_flag = 1;

%flags corresponding to data subset sorting/selection
only_valid_flag = 1; %use only correct/wrong trials
only_prevalid_flag = 0; %use only trials that are themselves preceded by correct/wrong trials
only_non_corrective_flag = 1; %use only non-corrective trials (i.e. trials not following a wrong response)
only_corrective_flag = 0; %use only corrective trials (if the flag above is true, bypassed in the script)
exclude_max_difficulty_flag = 1; % exlude the trials corresponding to 5:5 difficulty

only_night_flag = 0; % 1: use only night-time data (btw 7pm and 7 am)
only_10s_max_flag = 0; %use only trials for which the RT was <= to 10s

nb_difficulty_levels = 6 - exclude_max_difficulty_flag; %nb of difficulty levels

%flags corresponding to the scale of data and displayed errors
zscore_flag = 1; % 1: zscore IVs and DVs when regressing task factors (allows direct comparison of reg weigths)
confidence_95_flag = 1; % 1: errorbars depict s.e.m., 1.96: errorbars depict 95% confidence interval

%% data extraction

data_struct_filename = 'data/preprocessing/preprocessed_data.mat';
data_struct = open(data_struct_filename);
data_struct = data_struct.results;

nb_mice = length(data_struct.ntrials.main);
nb_stage_5_trials = max(data_struct.ntrials.training); % max nb of trials in stage 5
nb_main_task_trials = max(data_struct.ntrials.main); % max nb of trials in main task

%% filter out irrelevant trials according to flagged criteria

%the applied mask correspond to keeping only the trials that are filling the flag-on
%conditions

%masked data struct

masked_data_struct = data_struct;
masked_data_struct.train_table = NaN(nb_mice,nb_stage_5_trials,16);%add 1 line : for mask
masked_data_struct.train_table(:,:,1:15) = data_struct.train_table(:,:,:);

masked_data_struct.main_table = NaN(nb_mice,nb_main_task_trials,20);%add 1 line : for mask
masked_data_struct.main_table(:,:,1:19) = data_struct.main_table(:,:,:);

masked_data_struct.main_table_varnames = {'perf_vec','rt_vec','response_side_vec',...
    'cue_side_vec','wsls_side_vec','perseveration_side_vec',...
    'wsls_vec','perseveration_vec','congruent_vec',...
    'corrective_vec','reward_vec','difficulty_vec',...
    'hour_vec','is_night_vec','is_shorter_than_10s_vec','is_max_diff_vec',...
    'valid_vec','prevalid_vec','plt_vec',...
    'mask_vec'};

%some arrays to fill to count the number of trials of each subtype

nb_total_vec = zeros(nb_mice,1);
nb_noncorrective_vec = zeros(nb_mice,1);
nb_valid_vec = zeros(nb_mice,1);
nb_noncorrective_valid_vec = zeros(nb_mice,1);
nb_noncorrective_valid_prevalid_vec = zeros(nb_mice,1);

wait_screen = waitbar(0,'Create masks and filter out trials for each mouse...');

for mouse_idx=1:nb_mice

    %update waiting screen
    waitbar(mouse_idx/nb_mice,wait_screen)

    %----------------%
    %TRAINING%
    %----------------%

    %compute mask%
    
    train_mask_for_mouse = zeros(nb_stage_5_trials,1);
    
    first_train_idx = nb_stage_5_trials - data_struct.ntrials.training(mouse_idx) + 1;
    last_train_idx  = nb_stage_5_trials;
    
    train_mask_for_mouse(first_train_idx:last_train_idx) = 1;

    % correct for circadian FXs?

    if only_night_flag

        isnt_night_ids = find(data_struct.train_table(mouse_idx,:,12)==0);
        train_mask_for_mouse(isnt_night_ids) = 0;

    end

    % exclude >10s trials ?

    if only_10s_max_flag

        is_longer_than_10s_ids = find(data_struct.train_table(mouse_idx,:,13)==0);
        train_mask_for_mouse(is_longer_than_10s_ids) = 0;

    end

    % keep only non-corrective trials ?

    if only_non_corrective_flag

        is_corrective_ids = find(data_struct.train_table(mouse_idx,:,10)==1);
        train_mask_for_mouse(is_corrective_ids) = 0;

    elseif only_corrective_flag

        is_noncorrective_ids = find(data_struct.train_table(mouse_idx,:,10)==0);
        train_mask_for_mouse(is_noncorrective_ids) = 0;

    end

    %if keep only valid (i.e. correct or wrong) trials ?

    if only_valid_flag

        invalid_ids = find(data_struct.train_table(mouse_idx,:,14)==0);
        train_mask_for_mouse(invalid_ids) = 0;

    end

    %if keep only pre-valid (i.e. previously correct or previously wrong trials ?

    if only_prevalid_flag

        preinvalid_ids = find(data_struct.train_table(mouse_idx,:,15)==0);
        train_mask_for_mouse(preinvalid_ids) = 0;

    end

    %store mask%

    masked_data_struct.train_table(mouse_idx,:,16) = train_mask_for_mouse;

    %----------------%
    %MAIN TASK%
    %----------------%

    %compute counts for each trial subtypes

    perf_vec = data_struct.main_table(mouse_idx,:,1);
    not_nan_ids = find(~isnan(perf_vec));
    noncorrective_ids = find(data_struct.main_table(mouse_idx,:,10)==0);
    valid_ids = find(data_struct.main_table(mouse_idx,:,17)==1);
    %since valid indices correspond to indices where the performance is
    %either correct or wrong (1 or -1), and these indices are the only ones
    %for which the perf vec is not a NaN, not_nan_ids and valid_ids should
    %have the same length... => ???
    prevalid_ids = find(data_struct.main_table(mouse_idx,:,18)==1);
    %prevalid indices should be of the same number as valid ids, or one
    %less maximum => checked

    disp([length(not_nan_ids) length(valid_ids) length(prevalid_ids)]);

    not_nan_noncorrective_ids = intersect(not_nan_ids,noncorrective_ids);
    not_nan_valid_ids = intersect(not_nan_ids,valid_ids);%should be the same as not NaN
    not_nan_noncorrective_valid_ids = intersect(not_nan_noncorrective_ids,valid_ids);
    not_nan_noncorrective_valid_prevalid_ids = intersect(not_nan_noncorrective_valid_ids,prevalid_ids);
    noncorrective_valid_ids = intersect(noncorrective_ids,valid_ids);
    noncorrective_valid_prevalid_ids = intersect(noncorrective_valid_ids,prevalid_ids);

    nb_total_for_mouse = data_struct.ntrials.main(mouse_idx);
    nb_noncorrective_for_mouse = length(noncorrective_ids);
    nb_valid_for_mouse = length(valid_ids);
    nb_noncorrective_valid_for_mouse = length(noncorrective_valid_ids);
    nb_noncorrective_valid_prevalid_for_mouse = length(noncorrective_valid_prevalid_ids);

    nb_total_vec(mouse_idx) = nb_total_for_mouse;
    nb_noncorrective_vec(mouse_idx) = nb_noncorrective_for_mouse;
    nb_valid_vec(mouse_idx) = nb_valid_for_mouse;
    nb_noncorrective_valid_vec(mouse_idx) = nb_noncorrective_valid_for_mouse;
    nb_noncorrective_valid_prevalid_vec(mouse_idx) = nb_noncorrective_valid_prevalid_for_mouse;

    %compute mask%

    main_mask_for_mouse = zeros(nb_main_task_trials,1);
    main_mask_for_mouse(1:data_struct.ntrials.main(mouse_idx)) = 1;

    % correct for circadian FXs?

    if only_night_flag

        isnt_night_ids = find(data_struct.main_table(mouse_idx,:,14)==0);
        main_mask_for_mouse(isnt_night_ids) = 0;

    end

    % exclude >10s trials ?

    if only_10s_max_flag

        is_longer_than_10s_ids = find(data_struct.main_table(mouse_idx,:,15)==0);
        main_mask_for_mouse(is_longer_than_10s_ids) = 0;

    end

    % keep only non-corrective trials ?

    if only_non_corrective_flag

        is_corrective_ids = find(data_struct.main_table(mouse_idx,:,10)==1);
        main_mask_for_mouse(is_corrective_ids) = 0;

    elseif only_corrective_flag

        is_noncorrective_ids = find(data_struct.main_table(mouse_idx,:,10)==0);
        main_mask_for_mouse(is_noncorrective_ids) = 0;

    end

    % exclude 5:5 trials ?

    if exclude_max_difficulty_flag

        is_max_diff_ids = find(data_struct.main_table(mouse_idx,:,16)==1);
        main_mask_for_mouse(is_max_diff_ids) = 0;

    end

    %if keep only valid (i.e. correct or wrong) trials ?

    if only_valid_flag

        invalid_ids = find(data_struct.main_table(mouse_idx,:,17)==0);
        main_mask_for_mouse(invalid_ids) = 0;

    end

    %if keep only pre-valid (i.e. previously correct or previously wrong trials ?

    if only_prevalid_flag

        preinvalid_ids = find(data_struct.main_table(mouse_idx,:,18)==0);
        main_mask_for_mouse(preinvalid_ids) = 0;

    end

    %store mask%

    masked_data_struct.main_table(mouse_idx,:,20) = main_mask_for_mouse;

end

close(wait_screen);

%save filtered structure

filter_str = '';

if only_valid_flag

    filter_str = strcat(filter_str,'_valid');

end

if only_prevalid_flag

    filter_str = strcat(filter_str,'_prevalid');

end

if only_non_corrective_flag

    filter_str = strcat(filter_str,'_noncorrective');

elseif only_corrective_flag

    filter_str = strcat(filter_str,'_corrective');   

end

if exclude_max_difficulty_flag

    filter_str = strcat(filter_str,'_nonambiguous');

end

save_filename = strcat('data/preprocessing/filtered',filter_str,'_preprocessed_data.mat');

save(save_filename,'masked_data_struct');
disp('filtered data structure saved.');

%% mean-correct RT at the level of the group (/!\ correction that depends on filter criteria)

%masked & mean-corrected data struct

mean_corrected_data_struct = masked_data_struct;
mean_corrected_data_struct.train_table = NaN(nb_mice,nb_stage_5_trials,17);%add 1 more line : for mean-corrected RTs
mean_corrected_data_struct.train_table(:,:,1:16) = masked_data_struct.train_table(:,:,:);

mean_corrected_data_struct.main_table = NaN(nb_mice,nb_main_task_trials,21);%add 1 more line : for mean-corrected RTs
mean_corrected_data_struct.main_table(:,:,1:20) = masked_data_struct.main_table(:,:,:);

mean_corrected_data_struct.main_table_varnames = {'perf_vec','rt_vec','response_side_vec',...
    'cue_side_vec','wsls_side_vec','perseveration_side_vec',...
    'wsls_vec','perseveration_vec','congruent_vec',...
    'corrective_vec','reward_vec','difficulty_vec',...
    'hour_vec','is_night_vec','is_shorter_than_10s_vec','is_max_diff_vec',...
    'valid_vec','prevalid_vec','plt_vec',...
    'mask_vec','mean_corrected_rt_vec'};

if mean_corrected_flag

    %----------------%
    %TRAINING%
    %----------------%

    %%%to complete

    %----------------%
    %MAIN TASK%
    %----------------%   

    wait_screen = waitbar(0,'Compute Grand Mean RT...');

    mean_RT_vec = NaN(nb_mice,1);

    for mouse_idx=1:nb_mice

        %update waiting screen
        waitbar(mouse_idx/nb_mice,wait_screen)

        %find filtered ids after mask application
        mask_vec_for_mouse = masked_data_struct.main_table(mouse_idx,:,20);
        conserved_ids = find(mask_vec_for_mouse==1);

        mean_RT_for_mouse = nanmean(masked_data_struct.main_table(mouse_idx,conserved_ids,2));
        mean_RT_vec(mouse_idx) = mean_RT_for_mouse;

    end

    close(wait_screen);

    grand_mean_RT = nanmean(mean_RT_vec);

    wait_screen = waitbar(0,'Mean-correct RT...');

    for mouse_idx=1:nb_mice

        %update waiting screen
        waitbar(mouse_idx/nb_mice,wait_screen)

        mean_corrected_data_struct.main_table(mouse_idx,:,21) = masked_data_struct.main_table(mouse_idx,:,2)-mean_RT_vec(mouse_idx)+grand_mean_RT;

    end

    close(wait_screen);

end

save_filename = strcat('data/preprocessing/mean_corrected_filtered',filter_str,'_preprocessed_data.mat');
save(save_filename,'mean_corrected_data_struct');
disp('mean-corrected and filtered data structure saved.');

%% correct for cue side bias in the remaining data

%masked & mean-corrected $ cue-side,response-side corrected data struct

cue_side_corrected_data_struct = mean_corrected_data_struct;
cue_side_corrected_data_struct.train_table = NaN(nb_mice,nb_stage_5_trials,19);%add 2 more lines : for cue side-corrected performance and RTs
cue_side_corrected_data_struct.train_table(:,:,1:17) = mean_corrected_data_struct.train_table(:,:,:);

cue_side_corrected_data_struct.main_table = NaN(nb_mice,nb_main_task_trials,23);%add 2 more lines : for cue side-corrected performance and RTs
cue_side_corrected_data_struct.main_table(:,:,1:21) = mean_corrected_data_struct.main_table(:,:,:);

cue_side_corrected_data_struct.main_table_varnames = {'perf_vec','rt_vec','response_side_vec',...
    'cue_side_vec','wsls_side_vec','perseveration_side_vec',...
    'wsls_vec','perseveration_vec','congruent_vec',...
    'corrective_vec','reward_vec','difficulty_vec',...
    'hour_vec','is_night_vec','is_shorter_than_10s_vec','is_max_diff_vec',...
    'valid_vec','prevalid_vec','plt_vec',...
    'mask_vec','mean_corrected_rt_vec','cue_side_corrected_perf_vec','cue_side_corrected_rt_vec'};

if corrected_for_cue_side_flag

    wait_screen = waitbar(0,'Correct perf and RT for response and cue side for each mouse...');

    for mouse_idx=1:nb_mice
    
        %update waiting screen
        waitbar(mouse_idx/nb_mice,wait_screen)
    
        %----------------%
        %TRAINING%
        %----------------%
    
        %%%to complete
    
        %----------------%
        %MAIN TASK%
        %----------------%

        %find filtered ids after mask application
        mask_vec_for_mouse = mean_corrected_data_struct.main_table(mouse_idx,:,20);
        conserved_ids = find(mask_vec_for_mouse==1);
    
        %compute the mean perf and RT on the masked and mean-corrected data structure%
    
        %mean_perf_for_mouse = nanmean(mean_corrected_data_struct.main_table(mouse_idx,conserved_ids,1));
        mean_RT_for_mouse = nanmean(mean_corrected_data_struct.main_table(mouse_idx,conserved_ids,21));%take the mean-corrected RTs
    
        %subtract mean RT on the masked and mean-corrected data structure%
    
        cue_side_corrected_data_struct.main_table(mouse_idx,:,21) = cue_side_corrected_data_struct.main_table(mouse_idx,:,21)-mean_RT_for_mouse;
    
        %compute cue side and response side design matrices%
    
        %cue side regressors
        cue_side_design_mtx = NaN(nb_main_task_trials,2);
    
        %first column : left side
        cue_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,4)==1),1) = 0.5;
        cue_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,4)==-1),1) = -0.5;
        %second column : right side
        cue_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,4)==1),2) = -0.5;
        cue_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,4)==-1),2) = 0.5;
    
        %compute regressors on RT for both design matrices%
    
        perf_vec = cue_side_corrected_data_struct.main_table(mouse_idx,:,1);
        rt_vec = cue_side_corrected_data_struct.main_table(mouse_idx,:,21);
    
        conserved_rt_vec = rt_vec(intersect(conserved_ids,find(~isnan(rt_vec))));
        conserved_cue_side_design_mtx = cue_side_design_mtx(intersect(conserved_ids,find(~isnan(rt_vec))),:);

        cue_side_NS_betas = (pinv(conserved_cue_side_design_mtx'*conserved_cue_side_design_mtx))*(conserved_cue_side_design_mtx'*conserved_rt_vec');

        %cue_side_NS_proj = (eye(length(conserved_ids))-conserved_cue_side_design_mtx *(pinv(conserved_cue_side_design_mtx'*conserved_cue_side_design_mtx))*conserved_cue_side_design_mtx');
    
        %project onto both nullspaces to get RT free of cue and
        %response side - explained variability%

        corrected_rt_vec = rt_vec-cue_side_NS_betas'*cue_side_design_mtx';
    
        %add back mean RT%
    
        corrected_rt_vec = corrected_rt_vec+mean_RT_for_mouse;
        cue_side_corrected_data_struct.main_table(mouse_idx,:,21) = cue_side_corrected_data_struct.main_table(mouse_idx,:,21)+mean_RT_for_mouse;
    
        %fill the two new rows of the masked data table
    
        %corrected_perf_vec = NaN(nb_main_task_trials,1);
        %corrected_perf_vec(valid_ids) = corrected_valid_perf_vec;
        cue_side_corrected_data_struct.main_table(mouse_idx,:,22) = perf_vec;%we don't correct the perf in this code
        cue_side_corrected_data_struct.main_table(mouse_idx,:,23) = corrected_rt_vec;
    
    end
    
    close(wait_screen);

    %save results structure

    save_filename = strcat('data/preprocessing/cue_side_mean_corrected_filtered',filter_str,'_preprocessed_data.mat');
    save(save_filename,'cue_side_corrected_data_struct');
    disp('cue side-corrected data structure saved.')    

end

%% correct for response side bias in the remaining data

response_side_corrected_data_struct = mean_corrected_data_struct;
response_side_corrected_data_struct.train_table = NaN(nb_mice,nb_stage_5_trials,19);%add 2 more lines : for response side-corrected performance and RTs
response_side_corrected_data_struct.train_table(:,:,1:17) = mean_corrected_data_struct.train_table(:,:,:);

response_side_corrected_data_struct.main_table = NaN(nb_mice,nb_main_task_trials,23);%add 2 more lines : for response side-corrected performance and RTs
response_side_corrected_data_struct.main_table(:,:,1:21) = mean_corrected_data_struct.main_table(:,:,:);

response_side_corrected_data_struct.main_table_varnames = {'perf_vec','rt_vec','response_side_vec',...
    'cue_side_vec','wsls_side_vec','perseveration_side_vec',...
    'wsls_vec','perseveration_vec','congruent_vec',...
    'corrective_vec','reward_vec','difficulty_vec',...
    'hour_vec','is_night_vec','is_shorter_than_10s_vec','is_max_diff_vec',...
    'valid_vec','prevalid_vec','plt_vec',...
    'mask_vec','mean_corrected_rt_vec','response_side_corrected_perf_vec','response_side_corrected_rt_vec'};

if corrected_for_response_side_flag

    wait_screen = waitbar(0,'Correct perf and RT for response and response side for each mouse...');

    for mouse_idx=1:nb_mice
    
        %update waiting screen
        waitbar(mouse_idx/nb_mice,wait_screen)
    
        %----------------%
        %TRAINING%
        %----------------%
    
        %%%to complete
    
        %----------------%
        %MAIN TASK%
        %----------------%

        %find filtered ids after mask application
        mask_vec_for_mouse = mean_corrected_data_struct.main_table(mouse_idx,:,20);
        conserved_ids = find(mask_vec_for_mouse==1);
    
        %compute the mean perf and RT on the masked and mean-corrected data structure%
    
        %mean_perf_for_mouse = nanmean(mean_corrected_data_struct.main_table(mouse_idx,conserved_ids,1));
        mean_RT_for_mouse = nanmean(mean_corrected_data_struct.main_table(mouse_idx,conserved_ids,21));%take the mean-corrected RTs
    
        %subtract mean RT on the masked and mean-corrected data structure%
    
        response_side_corrected_data_struct.main_table(mouse_idx,:,21) = response_side_corrected_data_struct.main_table(mouse_idx,:,21)-mean_RT_for_mouse;
    
        %compute cue side and response side design matrices%
    
        %response side regressors
        response_side_design_mtx = NaN(nb_main_task_trials,2);
    
        %first column : left side
        response_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,3)==1),1) = 0.5;
        response_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,3)==-1),1) = -0.5;    
        %second column : right side
        response_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,3)==1),2) = -0.5;
        response_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,3)==-1),2) = 0.5;
    
        %compute regressors on RT for both design matrices%
    
        perf_vec = response_side_corrected_data_struct.main_table(mouse_idx,:,1);
        rt_vec = response_side_corrected_data_struct.main_table(mouse_idx,:,21);
    
        conserved_rt_vec = rt_vec(intersect(conserved_ids,find(~isnan(rt_vec))));
        conserved_response_side_design_mtx = response_side_design_mtx(intersect(conserved_ids,find(~isnan(rt_vec))),:);

        response_side_NS_betas = (pinv(conserved_response_side_design_mtx'*conserved_response_side_design_mtx))*(conserved_response_side_design_mtx'*conserved_rt_vec');

        %cue_side_NS_proj = (eye(length(conserved_ids))-conserved_cue_side_design_mtx *(pinv(conserved_cue_side_design_mtx'*conserved_cue_side_design_mtx))*conserved_cue_side_design_mtx');
        %response_side_NS_proj = (eye(length(conserved_ids))-conserved_response_side_design_mtx *(pinv(conserved_response_side_design_mtx'*conserved_response_side_design_mtx))*conserved_response_side_design_mtx');
    
        %project onto both nullspaces to get RT free of cue and
        %response side - explained variability%

        corrected_rt_vec = rt_vec-response_side_NS_betas'*response_side_design_mtx';
    
        %add back mean RT%
    
        corrected_rt_vec = corrected_rt_vec+mean_RT_for_mouse;
        response_side_corrected_data_struct.main_table(mouse_idx,:,21) = response_side_corrected_data_struct.main_table(mouse_idx,:,21)+mean_RT_for_mouse;
    
        %fill the two new rows of the masked data table
    
        %corrected_perf_vec = NaN(nb_main_task_trials,1);
        %corrected_perf_vec(valid_ids) = corrected_valid_perf_vec;
        response_side_corrected_data_struct.main_table(mouse_idx,:,22) = perf_vec;%we don't correct the perf in this code
        response_side_corrected_data_struct.main_table(mouse_idx,:,23) = corrected_rt_vec;
    
    end
    
    close(wait_screen);

    %save results structure

    save_filename = strcat('data/preprocessing/response_side_mean_corrected_filtered',filter_str,'_preprocessed_data.mat');
    save(save_filename,'response_side_corrected_data_struct');
    disp('response side-corrected data structure saved.')    

end

%% correct for cue and response side biases in the remaining data

side_corrected_data_struct = mean_corrected_data_struct;
side_corrected_data_struct.train_table = NaN(nb_mice,nb_stage_5_trials,19);%add 2 more lines : for side-corrected performance and RTs
side_corrected_data_struct.train_table(:,:,1:17) = mean_corrected_data_struct.train_table(:,:,:);

side_corrected_data_struct.main_table = NaN(nb_mice,nb_main_task_trials,23);%add 2 more lines : for side-corrected performance and RTs
side_corrected_data_struct.main_table(:,:,1:21) = mean_corrected_data_struct.main_table(:,:,:);

side_corrected_data_struct.main_table_varnames = {'perf_vec','rt_vec','response_side_vec',...
    'cue_side_vec','wsls_side_vec','perseveration_side_vec',...
    'wsls_vec','perseveration_vec','congruent_vec',...
    'corrective_vec','reward_vec','difficulty_vec',...
    'hour_vec','is_night_vec','is_shorter_than_10s_vec','is_max_diff_vec',...
    'valid_vec','prevalid_vec','plt_vec',...
    'mask_vec','mean_corrected_rt_vec','side_corrected_perf_vec','side_corrected_rt_vec'};

if corrected_for_cue_side_flag && corrected_for_response_side_flag

    wait_screen = waitbar(0,'Correct perf and RT for response and cue side for each mouse...');
    
    for mouse_idx=1:nb_mice
    
        %update waiting screen
        waitbar(mouse_idx/nb_mice,wait_screen)
    
        %----------------%
        %TRAINING%
        %----------------%
    
        %%%to complete
    
        %----------------%
        %MAIN TASK%
        %----------------%

        %find filtered ids after mask application
        mask_vec_for_mouse = mean_corrected_data_struct.main_table(mouse_idx,:,20);
        conserved_ids = find(mask_vec_for_mouse==1);
    
        %compute the mean perf and RT on the masked and mean-corrected data structure%
    
        %mean_perf_for_mouse = nanmean(mean_corrected_data_struct.main_table(mouse_idx,conserved_ids,1));
        mean_RT_for_mouse = nanmean(mean_corrected_data_struct.main_table(mouse_idx,conserved_ids,21));%take the mean-corrected RTs
    
        %subtract mean RT on the masked and mean-corrected data structure%
    
        side_corrected_data_struct.main_table(mouse_idx,:,21) = side_corrected_data_struct.main_table(mouse_idx,:,21)-mean_RT_for_mouse;
    
        %compute cue side and response side design matrices%
    
        %cue side regressors
        cue_side_design_mtx = NaN(nb_main_task_trials,2);
    
        %first column : left side
        cue_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,4)==1),1) = 0.5;
        cue_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,4)==-1),1) = -0.5;
        %second column : right side
        cue_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,4)==1),2) = -0.5;
        cue_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,4)==-1),2) = 0.5;
    
        %response side regressors
        response_side_design_mtx = NaN(nb_main_task_trials,2);
    
        %first column : left side
        response_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,3)==1),1) = 0.5;
        response_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,3)==-1),1) = -0.5;    
        %second column : right side
        response_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,3)==1),2) = -0.5;
        response_side_design_mtx(find(mean_corrected_data_struct.main_table(mouse_idx,:,3)==-1),2) = 0.5;
    
        %compute regressors on RT for both design matrices%
    
        perf_vec = side_corrected_data_struct.main_table(mouse_idx,:,1);
        rt_vec = side_corrected_data_struct.main_table(mouse_idx,:,21);
    
        conserved_rt_vec = rt_vec(intersect(conserved_ids,find(~isnan(rt_vec))));
        conserved_cue_side_design_mtx = cue_side_design_mtx(intersect(conserved_ids,find(~isnan(rt_vec))),:);
        conserved_response_side_design_mtx = response_side_design_mtx(intersect(conserved_ids,find(~isnan(rt_vec))),:);

        cue_side_NS_betas = (pinv(conserved_cue_side_design_mtx'*conserved_cue_side_design_mtx))*(conserved_cue_side_design_mtx'*conserved_rt_vec');
        response_side_NS_betas = (pinv(conserved_response_side_design_mtx'*conserved_response_side_design_mtx))*(conserved_response_side_design_mtx'*conserved_rt_vec');

        %cue_side_NS_proj = (eye(length(conserved_ids))-conserved_cue_side_design_mtx *(pinv(conserved_cue_side_design_mtx'*conserved_cue_side_design_mtx))*conserved_cue_side_design_mtx');
        %response_side_NS_proj = (eye(length(conserved_ids))-conserved_response_side_design_mtx *(pinv(conserved_response_side_design_mtx'*conserved_response_side_design_mtx))*conserved_response_side_design_mtx');
    
        %project onto both nullspaces to get RT free of cue and
        %response side - explained variability%

        corrected_rt_vec = rt_vec-cue_side_NS_betas'*cue_side_design_mtx'-response_side_NS_betas'*response_side_design_mtx';
    
        %add back mean RT%
    
        corrected_rt_vec = corrected_rt_vec+mean_RT_for_mouse;
        side_corrected_data_struct.main_table(mouse_idx,:,21) = side_corrected_data_struct.main_table(mouse_idx,:,21)+mean_RT_for_mouse;
    
        %fill the two new rows of the masked data table
    
        %corrected_perf_vec = NaN(nb_main_task_trials,1);
        %corrected_perf_vec(valid_ids) = corrected_valid_perf_vec;
        side_corrected_data_struct.main_table(mouse_idx,:,22) = perf_vec;%we don't correct the perf in this code
        side_corrected_data_struct.main_table(mouse_idx,:,23) = corrected_rt_vec;
    
    end
    
    close(wait_screen);

    %save results structure

    save_filename = strcat('data/preprocessing/response_side_cue_side_mean_corrected_filtered',filter_str,'_preprocessed_data.mat');
    save(save_filename,'side_corrected_data_struct');
    disp('side-corrected data structure saved.')

end

%% Create data structure for model inversion

difficulty_levels = unique(masked_data_struct.main_table(1,:,12));
difficulty_levels(find(isnan(difficulty_levels))) = [];
reward_levels = unique(masked_data_struct.main_table(1,:,11));
reward_levels(find(isnan(reward_levels))) = [];
congruency_levels = [0 1];

%response_side_cue_side_mean_corrected

summary_data_array = NaN(nb_mice,nb_difficulty_levels,2,2,5,nb_main_task_trials);

for mouse_idx = 1:nb_mice

    mask_vec_for_mouse = side_corrected_data_struct.main_table(mouse_idx,:,20);
    nan_ids = find(mask_vec_for_mouse==0);

    perf_vec_for_mouse = side_corrected_data_struct.main_table(mouse_idx,:,1);%performance
    default_vec_for_mouse = side_corrected_data_struct.main_table(mouse_idx,:,7);%followed default
    raw_RT_vec_for_mouse = side_corrected_data_struct.main_table(mouse_idx,:,2);%raw RT
    mean_corrected_RT_vec_for_mouse = side_corrected_data_struct.main_table(mouse_idx,:,21);%mean-corrected RT
    mean_side_corrected_RT_vec_for_mouse = side_corrected_data_struct.main_table(mouse_idx,:,23);%cue and response side-corrected RT

    perf_vec_for_mouse(nan_ids)=NaN;
    default_vec_for_mouse(nan_ids)=NaN;
    raw_RT_vec_for_mouse(nan_ids)=NaN;
    mean_corrected_RT_vec_for_mouse(nan_ids)=NaN;
    mean_side_corrected_RT_vec_for_mouse(nan_ids)=NaN;

    for difficulty_idx = 1:nb_difficulty_levels

        ids_for_difficulty = find(side_corrected_data_struct.main_table(mouse_idx,:,12)==difficulty_levels(difficulty_idx));

        for reward_idx = 1:2

            ids_for_reward = find(side_corrected_data_struct.main_table(mouse_idx,:,11)==reward_levels(reward_idx));

            ids_for_motivational_condition = intersect(ids_for_difficulty,ids_for_reward);

            for congruency_idx = 1:2

                ids_for_congruency = find(side_corrected_data_struct.main_table(mouse_idx,:,9)==congruency_levels(congruency_idx));

                ids_for_congruency_and_motivation = intersect(ids_for_motivational_condition,ids_for_congruency);

                summary_data_array(mouse_idx,difficulty_idx,reward_idx,congruency_idx,1,ids_for_congruency_and_motivation) = perf_vec_for_mouse(ids_for_congruency_and_motivation);
                summary_data_array(mouse_idx,difficulty_idx,reward_idx,congruency_idx,2,ids_for_congruency_and_motivation) = default_vec_for_mouse(ids_for_congruency_and_motivation);
                summary_data_array(mouse_idx,difficulty_idx,reward_idx,congruency_idx,3,ids_for_congruency_and_motivation) = raw_RT_vec_for_mouse(ids_for_congruency_and_motivation);
                summary_data_array(mouse_idx,difficulty_idx,reward_idx,congruency_idx,4,ids_for_congruency_and_motivation) = mean_corrected_RT_vec_for_mouse(ids_for_congruency_and_motivation);
                summary_data_array(mouse_idx,difficulty_idx,reward_idx,congruency_idx,5,ids_for_congruency_and_motivation) = mean_side_corrected_RT_vec_for_mouse(ids_for_congruency_and_motivation);

                if ~only_prevalid_flag %if we have trials that are preceded by invalid ones, we have trials for which the default is undefined

                    ids_for_preinvalid = find(side_corrected_data_struct.main_table(mouse_idx,:,18)==0);%find those trials preceded by an invalid trial
                    disp('nb of weird trials for mouse :')
                    disp(find(~isnan(default_vec_for_mouse((ids_for_preinvalid)))));%sanity check, should have any non-NaN default entries in this subset of trials
                    ids_for_preinvalid_and_motivation = intersect(ids_for_motivational_condition,ids_for_preinvalid);

                    %random_atribution_vec = randi(2,length(ids_for_preinvalid_and_motivation),1);
                    random_atribution_vec = zeros(length(ids_for_preinvalid_and_motivation),1);
                    random_atribution_vec(1:floor(length(ids_for_preinvalid_and_motivation)/2))=1;
                    random_atribution_vec = random_atribution_vec(randperm(length(random_atribution_vec)));

                    attributed_congruent_ids = find(random_atribution_vec==0);
                    attributed_incongruent_ids = find(random_atribution_vec==1);
                    disp(length(attributed_congruent_ids)+length(attributed_incongruent_ids)==length(ids_for_preinvalid_and_motivation));

                    congruent_ids_for_motivation = ids_for_preinvalid_and_motivation(attributed_congruent_ids);
                    incongruent_ids_for_motivation = ids_for_preinvalid_and_motivation(attributed_incongruent_ids);

                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,1,1,congruent_ids_for_motivation)=perf_vec_for_mouse(congruent_ids_for_motivation);
                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,2,1,incongruent_ids_for_motivation)=perf_vec_for_mouse(incongruent_ids_for_motivation);

                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,1,2,congruent_ids_for_motivation)=default_vec_for_mouse(congruent_ids_for_motivation);%should be NaNs anyway
                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,2,2,incongruent_ids_for_motivation)=default_vec_for_mouse(incongruent_ids_for_motivation);%should be NaNs anyway

                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,1,3,congruent_ids_for_motivation)=raw_RT_vec_for_mouse(congruent_ids_for_motivation);
                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,2,3,incongruent_ids_for_motivation)=raw_RT_vec_for_mouse(incongruent_ids_for_motivation);

                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,1,4,congruent_ids_for_motivation)=mean_corrected_RT_vec_for_mouse(congruent_ids_for_motivation);
                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,2,4,incongruent_ids_for_motivation)=mean_corrected_RT_vec_for_mouse(incongruent_ids_for_motivation);

                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,1,5,congruent_ids_for_motivation)=mean_side_corrected_RT_vec_for_mouse(congruent_ids_for_motivation);
                    summary_data_array(mouse_idx,difficulty_idx,reward_idx,2,5,incongruent_ids_for_motivation)=mean_side_corrected_RT_vec_for_mouse(incongruent_ids_for_motivation);                   

                end

            end

        end

    end

end

%save results structure

save_filename = strcat('data/preprocessing/summary_data_table_allvalid.mat');
save(save_filename,'summary_data_array');
disp('summary data table saved.')

%% Compute summary statistics on the proportions of trials

fraction_noncorrective_vec = nb_noncorrective_vec./nb_total_vec;
fraction_valid_vec = nb_valid_vec./nb_total_vec;
fraction_noncorrective_valid_vec = nb_noncorrective_valid_vec./nb_total_vec;
fraction_noncorrective_valid_prevalid_vec = nb_noncorrective_valid_prevalid_vec./nb_total_vec;

mean_nb_total = mean(nb_total_vec);
std_nb_total = std(nb_total_vec);

mean_nb_noncorrective = mean(nb_noncorrective_vec);
std_nb_noncorrective = std(nb_noncorrective_vec);

mean_nb_valid = mean(nb_valid_vec);
std_nb_valid = std(nb_valid_vec);

mean_nb_noncorrective_valid = mean(nb_noncorrective_valid_vec);
std_nb_noncorrective_valid = std(nb_noncorrective_valid_vec);

mean_nb_noncorrective_valid_prevalid = mean(nb_noncorrective_valid_prevalid_vec);
std_nb_noncorrective_valid_prevalid = std(nb_noncorrective_valid_prevalid_vec);

mean_fraction_noncorrective = mean(fraction_noncorrective_vec);
std_fraction_noncorrective = std(fraction_noncorrective_vec);

mean_fraction_valid = mean(fraction_valid_vec);
std_fraction_valid = std(fraction_valid_vec);

mean_fraction_noncorrective_valid = mean(fraction_noncorrective_valid_vec);
std_fraction_noncorrective_valid = std(fraction_noncorrective_valid_vec);

mean_fraction_noncorrective_valid_prevalid = mean(fraction_noncorrective_valid_prevalid_vec);
std_fraction_noncorrective_valid_prevalid = std(fraction_noncorrective_valid_prevalid_vec);

%% Display proportions of trials

trial_types_fig = figure('name','Trial types');

%in proportion

ha = subplot(1,2,2,'parent',trial_types_fig,'nextplot','add');

bar([1 2 3 4],[mean_fraction_noncorrective mean_fraction_valid mean_fraction_noncorrective_valid mean_fraction_noncorrective_valid_prevalid],'parent',ha,'facecolor',[0.8,0.8,0.8]);
errorbar([1 2 3 4],...
    [mean_fraction_noncorrective mean_fraction_valid mean_fraction_noncorrective_valid mean_fraction_noncorrective_valid_prevalid],...
    [std_fraction_noncorrective std_fraction_valid std_fraction_noncorrective_valid std_fraction_noncorrective_valid_prevalid]./sqrt(nb_mice),...
    'color','k');
xlim([0,5]);
xticks([1 2 3 4]);
xticklabels({'non-corr.','valid','non-corr. & valid','non-corr. & valid & pre-valid'});
title('Fraction of trials');

%in absolute number

ha = subplot(1,2,1,'parent',trial_types_fig,'nextplot','add');

bar([1 2 3 4 5],[mean_nb_total mean_nb_noncorrective mean_nb_valid mean_nb_noncorrective_valid mean_nb_noncorrective_valid_prevalid],'parent',ha,'facecolor',[0.8,0.8,0.8]);
errorbar([1 2 3 4 5],...
    [mean_nb_total mean_nb_noncorrective mean_nb_valid mean_nb_noncorrective_valid mean_nb_noncorrective_valid_prevalid],...
    [std_nb_total std_nb_noncorrective std_nb_valid std_nb_noncorrective_valid std_nb_noncorrective_valid_prevalid]./sqrt(nb_mice),...
    'color','k');
xlim([0,6]);
xticks([1 2 3 4 5]);
xticklabels({'All','non-corr.','valid','non-corr. & valid','non-corr. & valid & pre-valid'});
title('Number of trials');

%% Save Figure

fig_filename = 'figures/trial_types.fig';
saveas(trial_types_fig,fig_filename);



