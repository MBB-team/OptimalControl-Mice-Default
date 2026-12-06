%% cleaning before starting
 
close all force
clear
clc

%IN MAIN (CORRECTED) TABLE :
%
%-1 : perf_vec
%-2 : rt_vec
%-3 : response_side_vec
%-4 : cue_side_vec
%-5 : wsls_side_vec
%-6 : perseveration_side_vec
%-7 : wsls_vec
%-8 : perseveration_vec
%-9 : congruent_vec
%-10 : corrective_vec
%-11 : reward_level_vec
%-12 : difficulty_level_vec
%-13 : hour_vec
%-14 : is_night_vec
%-15 : is_shorter_than_10s_vec
%-16 : is_max_diff_vec
%-17 : valid_vec
%-18 : corrected_perf_vec
%-19 : corrected_rt_vec
%-20 : mean_corrected_rt_vec
%-21 : side_corrected_perf_vec
%-22 : side_corrected_rt_vec
%

%% data transformations flags

%flag corresponding to RT transformation
%log_rt_plt_flag = 0; % 1: log-transform RT/PLT, 0 otherwise

%flag corresponding to correcting RT for group mean and biases
mean_corrected_flag = 1;
corrected_for_response_side_flag = 0;
corrected_for_cue_side_flag = 0;

%flags corresponding to data subset sorting/selection
only_valid_flag = 1; %use only correct/wrong trials - 1
only_prevalid_flag = 0; %use only trials that are themselves preceded by correct/wrong trials - 0
exclude_max_difficulty_flag = 0; % exlude the trials corresponding to 5:5 difficulty - 0

%only_night_flag = 0; % 1: use only night-time data (btw 7pm and 7 am)
%only_10s_max_flag = 0; %use only trials for which the RT was <= to 10s

nb_difficulty_levels = 6 - exclude_max_difficulty_flag; %nb of difficulty levels

%flags corresponding to the scale of data and displayed errors
%zscore_flag = 1; % 1: zscore IVs and DVs when regressing task factors (allows direct comparison of reg weigths)
%confidence_95_flag = 1; % 1: errorbars depict s.e.m., 1.96: errorbars depict 95% confidence interval

%% data extraction

correction_str = '';
corrective_excluded_correction_str = '';
corrective_correction_str = '';

if corrected_for_response_side_flag

    correction_str = strcat(correction_str,'response_side_');
    corrective_excluded_correction_str = strcat(corrective_excluded_correction_str,'response_side_');
    corrective_correction_str = strcat(corrective_correction_str,'response_side_');

end

if corrected_for_cue_side_flag

    correction_str = strcat(correction_str,'cue_side_');
    corrective_excluded_correction_str = strcat(corrective_excluded_correction_str,'cue_side_');
    corrective_correction_str = strcat(corrective_correction_str,'cue_side_');

end

if mean_corrected_flag

    correction_str = strcat(correction_str,'mean_corrected_');
    corrective_excluded_correction_str = strcat(corrective_excluded_correction_str,'mean_corrected_');
    corrective_correction_str = strcat(corrective_correction_str,'mean_corrected_');

end

filter_str = '';
corrective_excluded_filter_str = '';
corrective_filter_str = '';

if only_valid_flag
    filter_str = strcat(filter_str,'_valid');
    corrective_excluded_filter_str = strcat(corrective_excluded_filter_str,'_valid');
    corrective_filter_str = strcat(corrective_filter_str,'_valid');
end
if only_prevalid_flag
    filter_str = strcat(filter_str,'_prevalid');
    corrective_excluded_filter_str = strcat(corrective_excluded_filter_str,'_prevalid');
    corrective_filter_str = strcat(corrective_filter_str,'_prevalid');
end

corrective_excluded_filter_str = strcat(corrective_excluded_filter_str,'_noncorrective');
corrective_filter_str = strcat(corrective_filter_str,'_corrective');

if exclude_max_difficulty_flag
    filter_str = strcat(filter_str,'_nonambiguous');
    corrective_excluded_filter_str = strcat(corrective_excluded_filter_str,'_nonambiguous');
    corrective_filter_str = strcat(corrective_filter_str,'_nonambiguous');
end

data_struct_filename = strcat('data/preprocessing/',correction_str,'filtered',filter_str,'_preprocessed_data.mat');
data_struct = open(data_struct_filename);

corrective_excluded_data_struct_filename = strcat('data/preprocessing/',corrective_excluded_correction_str,'filtered',corrective_excluded_filter_str,'_preprocessed_data.mat');
corrective_excluded_data_struct = open(corrective_excluded_data_struct_filename);

corrective_data_struct_filename = strcat('data/preprocessing/',corrective_correction_str,'filtered',corrective_filter_str,'_preprocessed_data.mat');
corrective_data_struct = open(corrective_data_struct_filename);

perf_row_idx = 1;
rt_row_idx = 2;

if corrected_for_response_side_flag || corrected_for_cue_side_flag%if a correction for sides of response and cue was applied

    if corrected_for_response_side_flag && ~corrected_for_cue_side_flag

        data_struct = data_struct.response_side_corrected_data_struct;
        corrective_excluded_data_struct = corrective_excluded_data_struct.response_side_corrected_data_struct;
        corrective_data_struct = corrective_data_struct.response_side_corrected_data_struct;

    elseif ~corrected_for_response_side_flag && corrected_for_cue_side_flag

        data_struct = data_struct.cue_side_corrected_data_struct;
        corrective_excluded_data_struct = corrective_excluded_data_struct.cue_side_corrected_data_struct;
        corrective_data_struct = corrective_data_struct.cue_side_corrected_data_struct;

    else

        data_struct = data_struct.side_corrected_data_struct;
        corrective_excluded_data_struct = corrective_excluded_data_struct.side_corrected_data_struct;
        corrective_data_struct = corrective_data_struct.side_corrected_data_struct;

    end
    
    perf_row_idx = 22;
    rt_row_idx = 23;

elseif mean_corrected_flag%if not, if at least a correction of group mean was applied

    data_struct = data_struct.mean_corrected_data_struct;
    corrective_excluded_data_struct = corrective_excluded_data_struct.mean_corrected_data_struct;
    corrective_data_struct = corrective_data_struct.mean_corrected_data_struct;

    perf_row_idx = 1;
    rt_row_idx = 21;

else%if not

    data_struct = data_struct.masked_data_struct;
    corrective_excluded_data_struct = corrective_excluded_data_struct.masked_data_struct;
    corrective_data_struct = corrective_data_struct.masked_data_struct;

    perf_row_idx = 1;
    rt_row_idx = 2;

end

nb_mice = length(data_struct.ntrials.main);
nb_stage_5_trials = max(data_struct.ntrials.training); % max nb of trials in stage 5
nb_main_task_trials = max(data_struct.ntrials.main); % max nb of trials in main task

%% Analyze motivational effects on performance

performance_rate_per_condition = NaN(2,nb_difficulty_levels,nb_mice);
wsls_rate_per_condition = NaN(2,nb_difficulty_levels,nb_mice);
rt_per_condition = NaN(2,nb_difficulty_levels,nb_mice);

performance_rate_per_condition_noncorrective = NaN(2,nb_difficulty_levels,nb_mice);
wsls_rate_per_condition_noncorrective = NaN(2,nb_difficulty_levels,nb_mice);
rt_per_condition_noncorrective = NaN(2,nb_difficulty_levels,nb_mice);

performance_rate_per_condition_corrective = NaN(2,nb_difficulty_levels,nb_mice);
wsls_rate_per_condition_corrective = NaN(2,nb_difficulty_levels,nb_mice);
rt_per_condition_corrective = NaN(2,nb_difficulty_levels,nb_mice);

performance_rate_in_ambiguous_difficulty = NaN(nb_mice,1);
performance_rate_in_ambiguous_difficulty_noncorrective = NaN(nb_mice,1);
performance_rate_in_ambiguous_difficulty_corrective = NaN(nb_mice,1);

reward_levels = [1,3];
difficulty_levels = [0,1,2,3,4,5];

%ALL%

betas_reward_on_perf = NaN(2,nb_mice);
betas_difficulty_on_perf = NaN(2,nb_mice);
betas_reward_and_difficulty_on_perf = NaN(3,nb_mice);

betas_rew_diff_int_on_perf = NaN(4,nb_mice);
betas_rew_diff_int_on_wsls = NaN(4,nb_mice);
betas_rew_diff_int_on_RT = NaN(4,nb_mice);

%NON-CORRECTIVE ONLY%

betas_reward_on_perf_noncorrective = NaN(2,nb_mice);
betas_difficulty_on_perf_noncorrective = NaN(2,nb_mice);
betas_reward_and_difficulty_on_perf_noncorrective = NaN(3,nb_mice);

betas_rew_diff_int_on_perf_noncorrective = NaN(4,nb_mice);
betas_rew_diff_int_on_wsls_noncorrective = NaN(4,nb_mice);
betas_rew_diff_int_on_RT_noncorrective = NaN(4,nb_mice);

%CORRECTIVE ONLY%

betas_rew_diff_int_on_perf_corrective = NaN(4,nb_mice);
betas_rew_diff_int_on_wsls_corrective = NaN(4,nb_mice);
betas_rew_diff_int_on_RT_corrective = NaN(4,nb_mice);

for mouse_idx=1:nb_mice

    %update waiting screen
    %waitbar(mouse_idx/nb_mice,wait_screen)

    %----------------%
    %MAIN TASK%
    %----------------%

    %ALL%

    %performance and RT
    perf_vec_for_mouse = data_struct.main_table(mouse_idx,:,perf_row_idx);
    wsls_vec_for_mouse = data_struct.main_table(mouse_idx,:,7);
    rt_vec_for_mouse = data_struct.main_table(mouse_idx,:,rt_row_idx);

    %NaN-pad according to exclusion criteria

    mask_vec_for_mouse = data_struct.main_table(mouse_idx,:,20);
    nan_ids = find(mask_vec_for_mouse==0);

    perf_vec_for_mouse(nan_ids) = NaN;
    wsls_vec_for_mouse(nan_ids) = NaN;
    rt_vec_for_mouse(nan_ids) = NaN;

    %NON-CORRECTIVE ONLY%

    perf_vec_for_mouse_noncorrective = corrective_excluded_data_struct.main_table(mouse_idx,:,perf_row_idx);
    wsls_vec_for_mouse_noncorrective = corrective_excluded_data_struct.main_table(mouse_idx,:,7);
    rt_vec_for_mouse_noncorrective = corrective_excluded_data_struct.main_table(mouse_idx,:,rt_row_idx);

    %NaN-pad according to exclusion criteria

    mask_vec_for_mouse_noncorrective = corrective_excluded_data_struct.main_table(mouse_idx,:,20);
    nan_ids = find(mask_vec_for_mouse_noncorrective==0);

    perf_vec_for_mouse_noncorrective(nan_ids) = NaN;
    wsls_vec_for_mouse_noncorrective(nan_ids) = NaN;
    rt_vec_for_mouse_noncorrective(nan_ids) = NaN;

    %CORRECTIVE ONLY%

    perf_vec_for_mouse_corrective = corrective_data_struct.main_table(mouse_idx,:,perf_row_idx);
    wsls_vec_for_mouse_corrective = corrective_data_struct.main_table(mouse_idx,:,7);
    rt_vec_for_mouse_corrective = corrective_data_struct.main_table(mouse_idx,:,rt_row_idx);

    %NaN-pad according to exclusion criteria

    mask_vec_for_mouse_corrective = corrective_data_struct.main_table(mouse_idx,:,20);
    nan_ids = find(mask_vec_for_mouse_corrective==0);

    perf_vec_for_mouse_corrective(nan_ids) = NaN;
    wsls_vec_for_mouse_corrective(nan_ids) = NaN;
    rt_vec_for_mouse_corrective(nan_ids) = NaN;    

    %design matrices
    reward_design_matrix = zeros(nb_main_task_trials,2);
    reward_design_matrix(:,1) = ones(nb_main_task_trials,1);

    difficulty_design_matrix = zeros(nb_main_task_trials,2);
    difficulty_design_matrix(:,1) = ones(nb_main_task_trials,1);

    reward_and_difficulty_design_matrix = zeros(nb_main_task_trials,3);
    reward_and_difficulty_design_matrix(:,1) = ones(nb_main_task_trials,1);

    rew_diff_int_design_mtx = zeros(nb_main_task_trials,4);
    rew_diff_int_design_mtx(:,1) = ones(nb_main_task_trials,1);

    for reward_idx = 1:2

        reward_level = reward_levels(reward_idx);

        ids_for_reward = find(data_struct.main_table(mouse_idx,:,11)==reward_level);%doesn't change between corrective and noncorrective

        reward_design_matrix(ids_for_reward,2) = reward_idx-1;
        reward_and_difficulty_design_matrix(ids_for_reward,2) = reward_idx-1;
        rew_diff_int_design_mtx(ids_for_reward,2) = reward_idx-1;
        
        for difficulty_idx = 1:nb_difficulty_levels

            difficulty_level = difficulty_levels(difficulty_idx);

            ids_for_difficulty = find(data_struct.main_table(mouse_idx,:,12)==difficulty_level);%doesn't change between corrective and noncorrective

            difficulty_design_matrix(ids_for_difficulty,2) = difficulty_idx-1;
            reward_and_difficulty_design_matrix(ids_for_difficulty,3) = difficulty_idx-1;
            rew_diff_int_design_mtx(ids_for_difficulty,3) = difficulty_idx-1;

            ids_for_reward_and_difficulty = intersect(ids_for_reward,ids_for_difficulty);

            %CORRECTIVE AND NONCORRECTIVE

            mean_perf_for_condition = nanmean(perf_vec_for_mouse(ids_for_reward_and_difficulty));
            mean_wsls_rate_for_condition = nanmean(wsls_vec_for_mouse(ids_for_reward_and_difficulty));
            mean_rt_for_condition = nanmean(rt_vec_for_mouse(ids_for_reward_and_difficulty));

            wsls_rate_per_condition(reward_idx,difficulty_idx,mouse_idx) = mean_wsls_rate_for_condition;  
            performance_rate_per_condition(reward_idx,difficulty_idx,mouse_idx) = mean_perf_for_condition;
            rt_per_condition(reward_idx,difficulty_idx,mouse_idx) = mean_rt_for_condition;

            %NONCORRECTIVE ONLY

            mean_perf_for_condition_noncorrective = nanmean(perf_vec_for_mouse_noncorrective(ids_for_reward_and_difficulty));
            mean_wsls_rate_for_condition_noncorrective = nanmean(wsls_vec_for_mouse_noncorrective(ids_for_reward_and_difficulty));
            mean_rt_for_condition_noncorrective = nanmean(rt_vec_for_mouse_noncorrective(ids_for_reward_and_difficulty));

            wsls_rate_per_condition_noncorrective(reward_idx,difficulty_idx,mouse_idx) = mean_wsls_rate_for_condition_noncorrective;  
            performance_rate_per_condition_noncorrective(reward_idx,difficulty_idx,mouse_idx) = mean_perf_for_condition_noncorrective;
            rt_per_condition_noncorrective(reward_idx,difficulty_idx,mouse_idx) = mean_rt_for_condition_noncorrective;

            %CORRECTIVE ONLY

            mean_perf_for_condition_corrective = nanmean(perf_vec_for_mouse_corrective(ids_for_reward_and_difficulty));
            mean_wsls_rate_for_condition_corrective = nanmean(wsls_vec_for_mouse_corrective(ids_for_reward_and_difficulty));
            mean_rt_for_condition_corrective = nanmean(rt_vec_for_mouse_corrective(ids_for_reward_and_difficulty));

            wsls_rate_per_condition_corrective(reward_idx,difficulty_idx,mouse_idx) = mean_wsls_rate_for_condition_corrective;  
            performance_rate_per_condition_corrective(reward_idx,difficulty_idx,mouse_idx) = mean_perf_for_condition_corrective;
            rt_per_condition_corrective(reward_idx,difficulty_idx,mouse_idx) = mean_rt_for_condition_corrective;            

        end

    end

    if ~exclude_max_difficulty_flag

        ambiguous_difficulty_level = difficulty_levels(nb_difficulty_levels);
        ids_for_ambiguous_difficulty = find(data_struct.main_table(mouse_idx,:,12)==ambiguous_difficulty_level);

        %CORRECTIVE AND NONCORRECTIVE

        performance_rate_in_ambiguous_difficulty(mouse_idx) = nanmean(perf_vec_for_mouse(ids_for_ambiguous_difficulty));

        %NONCORRECTIVE ONLY

        performance_rate_in_ambiguous_difficulty_noncorrective(mouse_idx) = nanmean(perf_vec_for_mouse_noncorrective(ids_for_ambiguous_difficulty));

        %CORRECTIVE ONLY

        performance_rate_in_ambiguous_difficulty_corrective(mouse_idx) = nanmean(perf_vec_for_mouse_corrective(ids_for_ambiguous_difficulty));

    end

    rew_diff_int_design_mtx(:,4) = rew_diff_int_design_mtx(:,2).*rew_diff_int_design_mtx(:,2);

    %PERFORMANCE

    %CORRECTIVE AND NONCORRECTIVE

    valid_perf_ids = find(~isnan(perf_vec_for_mouse));
    valid_perf_vec = perf_vec_for_mouse(valid_perf_ids);

    %regression of perf on reward

    valid_reward_design_matrix = reward_design_matrix(valid_perf_ids,:);
    betas_reward_on_perf(:,mouse_idx) = pinv(valid_reward_design_matrix'*valid_reward_design_matrix)*(valid_reward_design_matrix'*valid_perf_vec');

    %regression of perf on difficulty

    valid_difficulty_design_matrix = difficulty_design_matrix(valid_perf_ids,:);
    betas_difficulty_on_perf(:,mouse_idx) = pinv(valid_difficulty_design_matrix'*valid_difficulty_design_matrix)*(valid_difficulty_design_matrix'*valid_perf_vec');

    %regression of perf on reward and difficulty

    valid_reward_and_difficulty_design_matrix = reward_and_difficulty_design_matrix(valid_perf_ids,:);
    betas_reward_and_difficulty_on_perf(:,mouse_idx) = pinv(valid_reward_and_difficulty_design_matrix'*valid_reward_and_difficulty_design_matrix)*(valid_reward_and_difficulty_design_matrix'*valid_perf_vec');    

    %regression of perf on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_perf_ids,:);
    betas_rew_diff_int_on_perf(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_perf_vec');

    %NONCORRECTIVE ONLY

    valid_perf_ids = find(~isnan(perf_vec_for_mouse_noncorrective));
    valid_perf_vec = perf_vec_for_mouse_noncorrective(valid_perf_ids);

    %regression of perf on reward

    valid_reward_design_matrix = reward_design_matrix(valid_perf_ids,:);
    betas_reward_on_perf_noncorrective(:,mouse_idx) = pinv(valid_reward_design_matrix'*valid_reward_design_matrix)*(valid_reward_design_matrix'*valid_perf_vec');

    %regression of perf on difficulty

    valid_difficulty_design_matrix = difficulty_design_matrix(valid_perf_ids,:);
    betas_difficulty_on_perf_noncorrective(:,mouse_idx) = pinv(valid_difficulty_design_matrix'*valid_difficulty_design_matrix)*(valid_difficulty_design_matrix'*valid_perf_vec');

    %regression of perf on reward and difficulty

    valid_reward_and_difficulty_design_matrix = reward_and_difficulty_design_matrix(valid_perf_ids,:);
    betas_reward_and_difficulty_on_perf_noncorrective(:,mouse_idx) = pinv(valid_reward_and_difficulty_design_matrix'*valid_reward_and_difficulty_design_matrix)*(valid_reward_and_difficulty_design_matrix'*valid_perf_vec');    

    %regression of perf on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_perf_ids,:);
    betas_rew_diff_int_on_perf_noncorrective(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_perf_vec');

    %CORRECTIVE ONLY

    valid_perf_ids = find(~isnan(perf_vec_for_mouse_corrective));
    valid_perf_vec = perf_vec_for_mouse_corrective(valid_perf_ids);

    %regression of perf on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_perf_ids,:);
    betas_rew_diff_int_on_perf_corrective(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_perf_vec');   

    %WSLS RATE

    %CORRECTIVE AND NONCORRECTIVE

    valid_wsls_ids = find(~isnan(wsls_vec_for_mouse));
    valid_wsls_vec = perf_vec_for_mouse(valid_wsls_ids);

    %regression of WSLS on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_wsls_ids,:);
    betas_rew_diff_int_on_wsls(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_wsls_vec');  

    %NONCORRECTIVE ONLY

    valid_wsls_ids = find(~isnan(wsls_vec_for_mouse_noncorrective));
    valid_wsls_vec = wsls_vec_for_mouse_noncorrective(valid_wsls_ids);

    %regression of WSLS on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_wsls_ids,:);
    betas_rew_diff_int_on_wsls_noncorrective(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_wsls_vec');   

    %CORRECTIVE ONLY

    valid_wsls_ids = find(~isnan(wsls_vec_for_mouse_corrective));
    valid_wsls_vec = wsls_vec_for_mouse_corrective(valid_wsls_ids);

    %regression of WSLS on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_wsls_ids,:);
    betas_rew_diff_int_on_wsls_corrective(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_wsls_vec');      

    %RESPONSE TIME

    %CORRECTIVE AND NONCORRECTIVE

    valid_rt_ids = find(~isnan(rt_vec_for_mouse));
    valid_rt_vec = rt_vec_for_mouse(valid_rt_ids);

    %regression of RT on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_rt_ids,:);
    betas_rew_diff_int_on_RT(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_rt_vec'); 

    %NONCORRECTIVE ONLY

    valid_rt_ids = find(~isnan(rt_vec_for_mouse_noncorrective));
    valid_rt_vec = rt_vec_for_mouse_noncorrective(valid_rt_ids);    

    %regression of RT on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_rt_ids,:);
    betas_rew_diff_int_on_RT_noncorrective(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_rt_vec');

    %CORRECTIVE ONLY

    valid_rt_ids = find(~isnan(rt_vec_for_mouse_corrective));
    valid_rt_vec = rt_vec_for_mouse_corrective(valid_rt_ids);    

    %regression of RT on reward and difficulty (+ interaction)

    valid_rew_diff_int_design_mtx = rew_diff_int_design_mtx(valid_rt_ids,:);
    betas_rew_diff_int_on_RT_corrective(:,mouse_idx) = pinv(valid_rew_diff_int_design_mtx'*valid_rew_diff_int_design_mtx)*(valid_rew_diff_int_design_mtx'*valid_rt_vec');   

end

% T-TESTS OF MOTIVATIONAL FACTORS

%CORRECTIVE AND NONCORRECTIVE

%p_reward_on_perf = GLM_contrast(ones([nb_mice,1]),betas_reward_on_perf(2,:)',1,'t');
%p_difficulty_on_perf = GLM_contrast(ones([nb_mice,1]),betas_difficulty_on_perf(2,:)',-1,'t');

%p_reward_in_R_d_on_perf = GLM_contrast(ones([nb_mice,1]),betas_reward_and_difficulty_on_perf(2,:)',1,'t');
%p_difficulty_in_R_d_on_perf = GLM_contrast(ones([nb_mice,1]),betas_reward_and_difficulty_on_perf(3,:)',-1,'t');

% R + d + Rxd

[p_reward_in_R_d_int_on_perf stat_reward_in_R_d_int_on_perf df_reward_in_R_d_int_on_perf all_reward_in_R_d_int_on_perf] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf(2,:)',1,'t');%direction predicted by model
[p_difficulty_in_R_d_int_on_perf stat_difficulty_in_R_d_int_on_perf df_difficulty_in_R_d_int_on_perf all_difficulty_in_R_d_int_on_perf] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf(3,:)',-1,'t');%direction predicted by model
[p_int_in_R_d_int_on_perf stat_int_in_R_d_int_on_perf df_int_in_R_d_int_on_perf all_int_in_R_d_int_on_perf] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf(4,:)',1,'F');

[p_reward_in_R_d_int_on_wsls stat_reward_in_R_d_int_on_wsls df_reward_in_R_d_int_on_wsls all_reward_in_R_d_int_on_wsls] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls(2,:)',1,'F');%ambiguous direction
[p_difficulty_in_R_d_int_on_wsls stat_difficulty_in_R_d_int_on_wsls df_difficulty_in_R_d_int_on_wsls all_difficulty_in_R_d_int_on_wsls] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls(3,:)',1,'F');%ambiguous direction
[p_difficulty_in_R_d_int_on_wsls_post stat_difficulty_in_R_d_int_on_wsls_post df_difficulty_in_R_d_int_on_wsls_post all_difficulty_in_R_d_int_on_wsls_post] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls(3,:)',-1,'t');%post-hoc t-test
[p_int_in_R_d_int_on_wsls stat_int_in_R_d_int_on_wsls df_int_in_R_d_int_on_wsls all_int_in_R_d_int_on_wsls] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls(4,:)',1,'F');%ambiguous direction

[p_reward_in_R_d_int_on_RT stat_reward_in_R_d_int_on_RT df_reward_in_R_d_int_on_RT all_reward_in_R_d_int_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT(2,:)',1,'t');%direction predicted by model
[p_difficulty_in_R_d_int_on_RT stat_difficulty_in_R_d_int_on_RT df_difficulty_in_R_d_int_on_RT all_difficulty_in_R_d_int_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT(3,:)',-1,'t');%direction predicted by model
[p_int_in_R_d_int_on_RT stat_int_in_R_d_int_on_RT df_int_in_R_d_int_on_RT all_int_in_R_d_int_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT(4,:)',1,'F');

%NONCORRECTIVE ONLY

p_reward_on_perf_noncorrective = GLM_contrast(ones([nb_mice,1]),betas_reward_on_perf_noncorrective(2,:)',1,'t');
%p_difficulty_on_perf_noncorrective = GLM_contrast(ones([nb_mice,1]),betas_difficulty_on_perf_noncorrective(2,:)',-1,'t');

p_reward_in_R_d_on_perf_noncorrective = GLM_contrast(ones([nb_mice,1]),betas_reward_and_difficulty_on_perf_noncorrective(2,:)',1,'t');
%p_difficulty_in_R_d_on_perf_noncorrective = GLM_contrast(ones([nb_mice,1]),betas_reward_and_difficulty_on_perf_noncorrective(3,:)',-1,'t');

% R + d + Rxd

[p_reward_in_R_d_int_on_perf_noncorrective stat_reward_in_R_d_int_on_perf_noncorrective df_reward_in_R_d_int_on_perf_noncorrective all_reward_in_R_d_int_on_perf_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf_noncorrective(2,:)',1,'t');%direction predicted by model
[p_difficulty_in_R_d_int_on_perf_noncorrective stat_difficulty_in_R_d_int_on_perf_noncorrective df_difficulty_in_R_d_int_on_perf_noncorrective all_difficulty_in_R_d_int_on_perf_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf_noncorrective(3,:)',-1,'t');%direction predicted by model
[p_int_in_R_d_int_on_perf_noncorrective stat_int_in_R_d_int_on_perf_noncorrective df_int_in_R_d_int_on_perf_noncorrective all_int_in_R_d_int_on_perf_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf_noncorrective(4,:)',1,'F');

[p_reward_in_R_d_int_on_wsls_noncorrective stat_reward_in_R_d_int_on_wsls_noncorrective df_reward_in_R_d_int_on_wsls_noncorrective all_reward_in_R_d_int_on_wsls_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls_noncorrective(2,:)',-1,'t');%direction predicted by model
[p_difficulty_in_R_d_int_on_wsls_noncorrective stat_difficulty_in_R_d_int_on_wsls_noncorrective df_difficulty_in_R_d_int_on_wsls_noncorrective all_difficulty_in_R_d_int_on_wsls_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls_noncorrective(3,:)',1,'t');%direction predicted by model
[p_int_in_R_d_int_on_wsls_noncorrective stat_int_in_R_d_int_on_wsls_noncorrective df_int_in_R_d_int_on_wsls_noncorrective all_int_in_R_d_int_on_wsls_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls_noncorrective(4,:)',1,'F');

[p_reward_in_R_d_int_on_RT_noncorrective stat_reward_in_R_d_int_on_RT_noncorrective df_reward_in_R_d_int_on_RT_noncorrective all_reward_in_R_d_int_on_RT_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT_noncorrective(2,:)',1,'t');%direction predicted by model
[p_difficulty_in_R_d_int_on_RT_noncorrective stat_difficulty_in_R_d_int_on_RT_noncorrective df_difficulty_in_R_d_int_on_RT_noncorrective all_difficulty_in_R_d_int_on_RT_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT_noncorrective(3,:)',-1,'t');%direction predicted by model
[p_int_in_R_d_int_on_RT_noncorrective stat_int_in_R_d_int_on_RT_noncorrective df_int_in_R_d_int_on_RT_noncorrective all_int_in_R_d_int_on_RT_noncorrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT_noncorrective(4,:)',1,'F');
[p_int_in_R_d_int_on_RT_noncorrective_post stat_int_in_R_d_int_on_RT_noncorrective_post df_int_in_R_d_int_on_RT_noncorrective_post all_int_in_R_d_int_on_RT_noncorrective_post] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT_noncorrective(4,:)',1,'t');%post-hoc t-test

%CORRECTIVE ONLY

[p_reward_in_R_d_int_on_perf_corrective stat_reward_in_R_d_int_on_perf_corrective df_reward_in_R_d_int_on_perf_corrective all_reward_in_R_d_int_on_perf_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf_corrective(2,:)',1,'t');%direction predicted by model
[p_difficulty_in_R_d_int_on_perf_corrective stat_difficulty_in_R_d_int_on_perf_corrective df_difficulty_in_R_d_int_on_perf_corrective all_difficulty_in_R_d_int_on_perf_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf_corrective(3,:)',-1,'t');%direction predicted by model
[p_int_in_R_d_int_on_perf_corrective stat_int_in_R_d_int_on_perf_corrective df_int_in_R_d_int_on_perf_corrective all_int_in_R_d_int_on_perf_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_perf_corrective(4,:)',1,'F');

[p_reward_in_R_d_int_on_wsls_corrective stat_reward_in_R_d_int_on_wsls_corrective df_reward_in_R_d_int_on_wsls_corrective all_reward_in_R_d_int_on_wsls_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls_corrective(2,:)',1,'t');%direction predicted by model
[p_difficulty_in_R_d_int_on_wsls_corrective stat_difficulty_in_R_d_int_on_wsls_corrective df_difficulty_in_R_d_int_on_wsls_corrective all_difficulty_in_R_d_int_on_wsls_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls_corrective(3,:)',-1,'t');%direction predicted by model
[p_int_in_R_d_int_on_wsls_corrective stat_int_in_R_d_int_on_wsls_corrective df_int_in_R_d_int_on_wsls_corrective all_int_in_R_d_int_on_wsls_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_wsls_corrective(4,:)',1,'F');

[p_reward_in_R_d_int_on_RT_corrective stat_reward_in_R_d_int_on_RT_corrective df_reward_in_R_d_int_on_RT_corrective all_reward_in_R_d_int_on_RT_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT_corrective(2,:)',1,'t');%direction predicted by model
[p_difficulty_in_R_d_int_on_RT_corrective stat_difficulty_in_R_d_int_on_RT_corrective df_difficulty_in_R_d_int_on_RT_corrective all_difficulty_in_R_d_int_on_RT_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT_corrective(3,:)',-1,'t');%direction predicted by model
[p_int_in_R_d_int_on_RT_corrective stat_int_in_R_d_int_on_RT_corrective df_int_in_R_d_int_on_RT_corrective all_int_in_R_d_int_on_RT_corrective] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT_corrective(4,:)',1,'F');
[p_int_in_R_d_int_on_RT_corrective_post stat_int_in_R_d_int_on_RT_corrective_post df_int_in_R_d_int_on_RT_corrective_post all_int_in_R_d_int_on_RT_corrective_post] = GLM_contrast(ones([nb_mice,1]),betas_rew_diff_int_on_RT_corrective(4,:)',1,'t');%post-hoc t-test

%T-TESTS OF LAST DIFFICULTY

%CORRECTIVE AND NONCORRECTIVE

if ~exclude_max_difficulty_flag

    [p_perf_in_ambiguous_difficulty_low_reward stat_perf_in_ambiguous_difficulty_low_reward df_perf_in_ambiguous_difficulty_low_reward all_perf_in_ambiguous_difficulty_low_reward] = GLM_contrast(ones([nb_mice,1]),squeeze(performance_rate_per_condition(1,nb_difficulty_levels,:))-0.5,1,'t');
    [p_perf_in_ambiguous_difficulty_high_reward stat_perf_in_ambiguous_difficulty_high_reward df_perf_in_ambiguous_difficulty_high_reward all_perf_in_ambiguous_difficulty_high_reward] = GLM_contrast(ones([nb_mice,1]),squeeze(performance_rate_per_condition(2,nb_difficulty_levels,:))-0.5,1,'t');
    
    [p_perf_in_ambiguous_difficulty stat_perf_in_ambiguous_difficulty df_perf_in_ambiguous_difficulty all_perf_in_ambiguous_difficulty] = GLM_contrast(ones([nb_mice,1]),performance_rate_in_ambiguous_difficulty-0.5,1,'t');

end

%NONCORRECTIVE ONLY

if ~exclude_max_difficulty_flag

    [p_perf_in_ambiguous_difficulty_low_reward_noncorrective stat_perf_in_ambiguous_difficulty_low_reward_noncorrective df_perf_in_ambiguous_difficulty_low_reward_noncorrective all_perf_in_ambiguous_difficulty_low_reward_noncorrective] = GLM_contrast(ones([nb_mice,1]),squeeze(performance_rate_per_condition_noncorrective(1,nb_difficulty_levels,:))-0.5,1,'t');
    [p_perf_in_ambiguous_difficulty_high_reward_noncorrective stat_perf_in_ambiguous_difficulty_high_reward_noncorrective df_perf_in_ambiguous_difficulty_high_reward_noncorrective all_perf_in_ambiguous_difficulty_high_reward_noncorrective] = GLM_contrast(ones([nb_mice,1]),squeeze(performance_rate_per_condition_noncorrective(2,nb_difficulty_levels,:))-0.5,1,'t');
    
    [p_perf_in_ambiguous_difficulty_noncorrective stat_perf_in_ambiguous_difficulty_noncorrective df_perf_in_ambiguous_difficulty_noncorrective all_perf_in_ambiguous_difficulty_noncorrective] = GLM_contrast(ones([nb_mice,1]),performance_rate_in_ambiguous_difficulty_noncorrective-0.5,1,'t');

end

%CORRECTIVE ONLY

if ~exclude_max_difficulty_flag

    [p_perf_in_ambiguous_difficulty_low_reward_corrective stat_perf_in_ambiguous_difficulty_low_reward_corrective df_perf_in_ambiguous_difficulty_low_reward_corrective all_perf_in_ambiguous_difficulty_low_reward_corrective] = GLM_contrast(ones([nb_mice,1]),squeeze(performance_rate_per_condition_corrective(1,nb_difficulty_levels,:))-0.5,1,'t');
    [p_perf_in_ambiguous_difficulty_high_reward_corrective stat_perf_in_ambiguous_difficulty_high_reward_corrective df_perf_in_ambiguous_difficulty_high_reward_corrective all_perf_in_ambiguous_difficulty_high_reward_corrective] = GLM_contrast(ones([nb_mice,1]),squeeze(performance_rate_per_condition_corrective(2,nb_difficulty_levels,:))-0.5,1,'t');
    
    [p_perf_in_ambiguous_difficulty_corrective stat_perf_in_ambiguous_difficulty_corrective df_perf_in_ambiguous_difficulty_corrective all_perf_in_ambiguous_difficulty_corrective] = GLM_contrast(ones([nb_mice,1]),performance_rate_in_ambiguous_difficulty_corrective-0.5,1,'t');

end