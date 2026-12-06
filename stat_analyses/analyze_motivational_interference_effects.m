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
corrected_for_cue_side_flag = 1;

%flags corresponding to data subset sorting/selection
only_valid_flag = 1; %use only correct/wrong trials
only_prevalid_flag = 1; %use only trials that are themselves preceded by correct/wrong trials
only_non_corrective_flag = 1; %use only non-corrective trials (i.e. trials not following a wrong response)
exclude_max_difficulty_flag = 1; % exlude the trials corresponding to 5:5 difficulty

%only_night_flag = 0; % 1: use only night-time data (btw 7pm and 7 am)
%only_10s_max_flag = 0; %use only trials for which the RT was <= to 10s

nb_difficulty_levels = 6 - exclude_max_difficulty_flag; %nb of difficulty levels

%flags corresponding to the scale of data and displayed errors
%zscore_flag = 1; % 1: zscore IVs and DVs when regressing task factors (allows direct comparison of reg weigths)
%confidence_95_flag = 1; % 1: errorbars depict s.e.m., 1.96: errorbars depict 95% confidence interval

%% data extraction

correction_str = '';

if corrected_for_response_side_flag

    correction_str = strcat(correction_str,'response_side_');

end

if corrected_for_cue_side_flag

    correction_str = strcat(correction_str,'cue_side_');

end

if mean_corrected_flag

    correction_str = strcat(correction_str,'mean_corrected_');

end

filter_str = '';

if only_valid_flag
    filter_str = strcat(filter_str,'_valid');
end
if only_prevalid_flag
    filter_str = strcat(filter_str,'_prevalid');
end
if only_non_corrective_flag
    filter_str = strcat(filter_str,'_noncorrective');
end
if exclude_max_difficulty_flag
    filter_str = strcat(filter_str,'_nonambiguous');
end

data_struct_filename = strcat('data/preprocessing/',correction_str,'filtered',filter_str,'_preprocessed_data.mat');
data_struct = open(data_struct_filename);

perf_row_idx = 1;
rt_row_idx = 2;

if corrected_for_response_side_flag || corrected_for_cue_side_flag%if a correction for sides of response and cue was applied

    if corrected_for_response_side_flag && ~corrected_for_cue_side_flag

        data_struct = data_struct.response_side_corrected_data_struct;

    elseif ~corrected_for_response_side_flag && corrected_for_cue_side_flag

        data_struct = data_struct.cue_side_corrected_data_struct;

    else

        data_struct = data_struct.side_corrected_data_struct;

    end
    
    perf_row_idx = 22;
    rt_row_idx = 23;

elseif mean_corrected_flag%if not, if at least a correction of group mean was applied

    data_struct = data_struct.mean_corrected_data_struct;

    perf_row_idx = 1;
    rt_row_idx = 21;

else%if not

    data_struct = data_struct.masked_data_struct;

    perf_row_idx = 1;
    rt_row_idx = 2;

end

nb_mice = length(data_struct.ntrials.main);
nb_stage_5_trials = max(data_struct.ntrials.training); % max nb of trials in stage 5
nb_main_task_trials = max(data_struct.ntrials.main); % max nb of trials in main task

%% Analyze motivational effects on performance, wsls rate and RT (including subdivisions)

%DATA%(line 1060)

%RT interference by difficulty

RT_interference_per_difficulty = NaN(nb_difficulty_levels,nb_mice);
correct_RT_interference_per_difficulty = NaN(nb_difficulty_levels,nb_mice);
wrong_RT_interference_per_difficulty = NaN(nb_difficulty_levels,nb_mice);

%performance interference by difficulty

performance_interference_per_difficulty = NaN(nb_difficulty_levels,nb_mice);

%RT interference by reward

RT_interference_per_reward = NaN(2,nb_mice);
correct_RT_interference_per_reward = NaN(2,nb_mice);
wrong_RT_interference_per_reward = NaN(2,nb_mice);

%performance interference by reward

performance_interference_per_reward = NaN(2,nb_mice);

%REGRESSORS%

%regressors computed for performance interference%

betas_reward_on_performance_interference = NaN(4,nb_mice);
betas_difficulty_on_performance_interference = NaN(4,nb_mice);

betas_full_on_performance_interference = NaN(8,nb_mice);

%regressors computed for RT interference%

betas_reward_on_RT_interference = NaN(4,nb_mice);
betas_difficulty_on_RT_interference = NaN(4,nb_mice);

betas_full_on_RT_interference = NaN(8,nb_mice);

%condition levels

reward_levels = [1,3];
difficulty_levels = [0,1,2,3,4,5];

for mouse_idx=1:nb_mice % loop through mice

    %FILL OUT ARRAYS%

    perf_vec_for_mouse = data_struct.main_table(mouse_idx,:,perf_row_idx);%corrected performance
    RT_vec_for_mouse = data_struct.main_table(mouse_idx,:,rt_row_idx);%corrected RT
    congruent_vec_for_mouse = data_struct.main_table(mouse_idx,:,9);%congruent (yes=1 or no=0)

    %NaN-pad according to exclusion criteria

    mask_vec_for_mouse = data_struct.main_table(mouse_idx,:,20);
    nan_ids = find(mask_vec_for_mouse==0);

    perf_vec_for_mouse(nan_ids) = NaN;
    RT_vec_for_mouse(nan_ids) = NaN;

    %congruent and incongruent indices

    congruent_ids = find(congruent_vec_for_mouse==1);
    incongruent_ids = find(congruent_vec_for_mouse==0);

    %DIFFICULTY-WISE ANALYSIS%

    for difficulty_idx = 1:nb_difficulty_levels

        %global perf and RT for difficulty level

        difficulty_level = difficulty_levels(difficulty_idx);
        ids_for_difficulty = find(data_struct.main_table(mouse_idx,:,12)==difficulty_level);

        congruent_ids_for_difficulty = intersect(congruent_ids,ids_for_difficulty);
        incongruent_ids_for_difficulty = intersect(incongruent_ids,ids_for_difficulty);

        nb_correct_in_congruent = length(find(perf_vec_for_mouse(congruent_ids_for_difficulty)==1));
        nb_wrong_in_congruent = length(find(perf_vec_for_mouse(congruent_ids_for_difficulty)==0));

        correct_rate_in_congruent_for_difficulty = nb_correct_in_congruent/(nb_correct_in_congruent+nb_wrong_in_congruent);

        nb_correct_in_incongruent = length(find(perf_vec_for_mouse(incongruent_ids_for_difficulty)==1));
        nb_wrong_in_incongruent = length(find(perf_vec_for_mouse(incongruent_ids_for_difficulty)==0));

        correct_rate_in_incongruent_for_difficulty = nb_correct_in_incongruent/(nb_correct_in_incongruent+nb_wrong_in_incongruent);

        correct_and_congruent_ids_for_difficulty = intersect(congruent_ids_for_difficulty,find(perf_vec_for_mouse==1));
        wrong_and_congruent_ids_for_difficulty = intersect(congruent_ids_for_difficulty,find(perf_vec_for_mouse==0));
        correct_and_incongruent_ids_for_difficulty = intersect(incongruent_ids_for_difficulty,find(perf_vec_for_mouse==1));
        wrong_and_incongruent_ids_for_difficulty = intersect(incongruent_ids_for_difficulty,find(perf_vec_for_mouse==0));

        mean_congruent_RT_for_difficulty = nanmean(RT_vec_for_mouse(congruent_ids_for_difficulty));
        mean_congruent_correct_RT_for_difficulty = nanmean(RT_vec_for_mouse(correct_and_congruent_ids_for_difficulty));
        mean_congruent_wrong_RT_for_difficulty = nanmean(RT_vec_for_mouse(wrong_and_congruent_ids_for_difficulty));

        mean_incongruent_RT_for_difficulty = nanmean(RT_vec_for_mouse(incongruent_ids_for_difficulty));
        mean_incongruent_correct_RT_for_difficulty = nanmean(RT_vec_for_mouse(correct_and_incongruent_ids_for_difficulty));
        mean_incongruent_wrong_RT_for_difficulty = nanmean(RT_vec_for_mouse(wrong_and_incongruent_ids_for_difficulty));
    
        performance_interference_per_difficulty(difficulty_idx,mouse_idx) = correct_rate_in_congruent_for_difficulty-correct_rate_in_incongruent_for_difficulty;
        RT_interference_per_difficulty(difficulty_idx,mouse_idx) = mean_incongruent_RT_for_difficulty-mean_congruent_RT_for_difficulty;

        correct_RT_interference_per_difficulty(difficulty_idx,mouse_idx) = mean_incongruent_correct_RT_for_difficulty-mean_congruent_correct_RT_for_difficulty;
        wrong_RT_interference_per_difficulty(difficulty_idx,mouse_idx) = mean_incongruent_wrong_RT_for_difficulty-mean_congruent_wrong_RT_for_difficulty;


    end

    %REWARD-WISE ANALYSIS%

    for reward_idx = 1:2

        %global perf and RT for reward level

        reward_level = reward_levels(reward_idx);
        ids_for_reward = find(data_struct.main_table(mouse_idx,:,11)==reward_level);

        congruent_ids_for_reward = intersect(congruent_ids,ids_for_reward);
        incongruent_ids_for_reward = intersect(incongruent_ids,ids_for_reward);

        nb_correct_in_congruent = length(find(perf_vec_for_mouse(congruent_ids_for_reward)==1));
        nb_wrong_in_congruent = length(find(perf_vec_for_mouse(congruent_ids_for_reward)==0));

        correct_rate_in_congruent_for_reward = nb_correct_in_congruent/(nb_correct_in_congruent+nb_wrong_in_congruent);

        correct_and_congruent_ids_for_reward = intersect(congruent_ids_for_reward,find(perf_vec_for_mouse==1));
        wrong_and_congruent_ids_for_reward = intersect(congruent_ids_for_reward,find(perf_vec_for_mouse==0));
        correct_and_incongruent_ids_for_reward = intersect(incongruent_ids_for_reward,find(perf_vec_for_mouse==1));
        wrong_and_incongruent_ids_for_reward = intersect(incongruent_ids_for_reward,find(perf_vec_for_mouse==0));

        nb_correct_in_incongruent = length(find(perf_vec_for_mouse(incongruent_ids_for_reward)==1));
        nb_wrong_in_incongruent = length(find(perf_vec_for_mouse(incongruent_ids_for_reward)==0));

        correct_rate_in_incongruent_for_reward = nb_correct_in_incongruent/(nb_correct_in_incongruent+nb_wrong_in_incongruent);

        mean_congruent_RT_for_reward = nanmean(RT_vec_for_mouse(congruent_ids_for_reward));
        mean_congruent_correct_RT_for_reward = nanmean(RT_vec_for_mouse(correct_and_congruent_ids_for_reward));
        mean_congruent_wrong_RT_for_reward = nanmean(RT_vec_for_mouse(wrong_and_congruent_ids_for_reward));

        mean_incongruent_RT_for_reward = nanmean(RT_vec_for_mouse(incongruent_ids_for_reward));
        mean_incongruent_correct_RT_for_reward = nanmean(RT_vec_for_mouse(correct_and_incongruent_ids_for_reward));
        mean_incongruent_wrong_RT_for_reward = nanmean(RT_vec_for_mouse(wrong_and_incongruent_ids_for_reward));
    
        performance_interference_per_reward(reward_idx,mouse_idx) = correct_rate_in_congruent_for_reward-correct_rate_in_incongruent_for_reward;
        RT_interference_per_reward(reward_idx,mouse_idx) = mean_incongruent_RT_for_reward-mean_congruent_RT_for_reward;

        correct_RT_interference_per_reward(reward_idx,mouse_idx) = mean_incongruent_correct_RT_for_reward-mean_congruent_correct_RT_for_reward;
        wrong_RT_interference_per_reward(reward_idx,mouse_idx) = mean_incongruent_wrong_RT_for_reward-mean_congruent_wrong_RT_for_reward;


    end

    %COMPUTE REGRESSORS FOR STATISTICAL ANALYSES%

    %DIFFICULTY-WISE%

    %design matrix%

    %[1 d congruence d x congruence]%

    difficulty_design_mtx = NaN(nb_main_task_trials,4);
    difficulty_design_mtx(:,1) = ones(nb_main_task_trials,1);

    difficulty_vec_for_mouse = data_struct.main_table(mouse_idx,:,12);
    %NaN-pad according to exclusion criteria
    difficulty_vec_for_mouse(nan_ids) = NaN;
    centered_difficulty_vec_for_mouse = difficulty_vec_for_mouse-nanmean(difficulty_vec_for_mouse);

    difficulty_design_mtx(:,2) = centered_difficulty_vec_for_mouse;
    difficulty_design_mtx(:,3) = congruent_vec_for_mouse-0.5;
    difficulty_design_mtx(:,4) = difficulty_design_mtx(:,2).*difficulty_design_mtx(:,3);

    %betas of difficulty x congruence on perf%

    valid_ids = find(~isnan(perf_vec_for_mouse));

    valid_perf_vec_for_mouse = perf_vec_for_mouse(valid_ids);
    valid_difficulty_design_mtx = difficulty_design_mtx(valid_ids,:);

    betas_difficulty_on_performance_interference(:,mouse_idx) = pinv(valid_difficulty_design_mtx'*valid_difficulty_design_mtx)*(valid_difficulty_design_mtx'*valid_perf_vec_for_mouse');

    %betas of difficulty x congruence on RT%

    valid_ids = find(~isnan(RT_vec_for_mouse));

    valid_RT_vec_for_mouse = RT_vec_for_mouse(valid_ids);
    valid_difficulty_design_mtx = difficulty_design_mtx(valid_ids,:);

    betas_difficulty_on_RT_interference(:,mouse_idx) = pinv(valid_difficulty_design_mtx'*valid_difficulty_design_mtx)*(valid_difficulty_design_mtx'*valid_RT_vec_for_mouse');

    %REWARD-WISE%

    %design matrix%

    %[1 R congruence R x congruence]%

    reward_design_mtx = NaN(nb_main_task_trials,4);
    reward_design_mtx(:,1) = ones(nb_main_task_trials,1);

    reward_vec_for_mouse = data_struct.main_table(mouse_idx,:,11);
    %NaN-pad according to exclusion criteria
    reward_vec_for_mouse(nan_ids) = NaN;
    centered_reward_vec_for_mouse = reward_vec_for_mouse-nanmean(reward_vec_for_mouse);

    reward_design_mtx(:,2) = centered_reward_vec_for_mouse;
    reward_design_mtx(:,3) = congruent_vec_for_mouse-0.5;
    reward_design_mtx(:,4) = reward_design_mtx(:,2).*reward_design_mtx(:,3);

    %betas of reward x congruence on perf%

    valid_ids = find(~isnan(perf_vec_for_mouse));

    valid_perf_vec_for_mouse = perf_vec_for_mouse(valid_ids);
    valid_reward_design_mtx = reward_design_mtx(valid_ids,:);

    betas_reward_on_performance_interference(:,mouse_idx) = pinv(valid_reward_design_mtx'*valid_reward_design_mtx)*(valid_reward_design_mtx'*valid_perf_vec_for_mouse');

    %betas of reward x congruence on RT%

    valid_ids = find(~isnan(RT_vec_for_mouse));

    valid_RT_vec_for_mouse = RT_vec_for_mouse(valid_ids);
    valid_reward_design_mtx = reward_design_mtx(valid_ids,:);

    betas_reward_on_RT_interference(:,mouse_idx) = pinv(valid_reward_design_mtx'*valid_reward_design_mtx)*(valid_reward_design_mtx'*valid_RT_vec_for_mouse');

    %FULL FACTORIAL GLM%

    %design matrix%

    %[1 , R , d , congruence , R x congruence , d x congruence , R x d , R x d x congruence]% 

    full_design_mtx = NaN(nb_main_task_trials,8);
    full_design_mtx(:,1) = ones(nb_main_task_trials,1);

    full_design_mtx(:,2) = centered_reward_vec_for_mouse;
    full_design_mtx(:,3) = centered_difficulty_vec_for_mouse;
    full_design_mtx(:,4) = congruent_vec_for_mouse-0.5;

    full_design_mtx(:,5) = full_design_mtx(:,2).*full_design_mtx(:,4);
    full_design_mtx(:,6) = full_design_mtx(:,3).*full_design_mtx(:,4);
    full_design_mtx(:,7) = full_design_mtx(:,2).*full_design_mtx(:,3);

    full_design_mtx(:,8) = full_design_mtx(:,7).*full_design_mtx(:,4);

    %betas of task factors on perf%

    valid_ids = find(~isnan(perf_vec_for_mouse));

    valid_perf_vec_for_mouse = perf_vec_for_mouse(valid_ids);
    valid_full_design_mtx = full_design_mtx(valid_ids,:);

    betas_full_on_performance_interference(:,mouse_idx) = pinv(valid_full_design_mtx'*valid_full_design_mtx)*(valid_full_design_mtx'*valid_perf_vec_for_mouse');

    %betas of task factors on RT%

    valid_ids = find(~isnan(RT_vec_for_mouse));

    valid_RT_vec_for_mouse = RT_vec_for_mouse(valid_ids);
    valid_full_design_mtx = full_design_mtx(valid_ids,:);

    betas_full_on_RT_interference(:,mouse_idx) = pinv(valid_full_design_mtx'*valid_full_design_mtx)*(valid_full_design_mtx'*valid_RT_vec_for_mouse');


end

%% Test statistical significance of effects

%effect of difficulty on performance interference%

[p_difficulty_on_delta_perf stat_difficulty_on_delta_perf df_difficulty_on_delta_perf all_difficulty_on_delta_perf] = GLM_contrast(ones([nb_mice,1]),betas_difficulty_on_performance_interference(4,:)',1,'t');

[p_difficulty_on_delta_perf_full stat_difficulty_on_delta_perf_full df_difficulty_on_delta_perf_full all_difficulty_on_delta_perf_full] = GLM_contrast(ones([nb_mice,1]),betas_full_on_performance_interference(6,:)',1,'t');

%effect of difficulty on RT interference%

[p_difficulty_on_delta_RT stat_difficulty_on_delta_RT df_difficulty_on_delta_RT all_difficulty_on_delta_RT] = GLM_contrast(ones([nb_mice,1]),betas_difficulty_on_RT_interference(4,:)',1,'t');

[p_difficulty_on_delta_RT_full stat_difficulty_on_delta_RT_full df_difficulty_on_delta_RT_full all_difficulty_on_delta_RT_full] = GLM_contrast(ones([nb_mice,1]),betas_full_on_RT_interference(6,:)',1,'t');

%effect of reward on performance interference%

[p_reward_on_delta_perf stat_reward_on_delta_perf df_reward_on_delta_perf all_reward_on_delta_perf] = GLM_contrast(ones([nb_mice,1]),betas_reward_on_performance_interference(4,:)',-1,'t');

[p_reward_on_delta_perf_full stat_reward_on_delta_perf_full df_reward_on_delta_perf_full all_reward_on_delta_perf_full] = GLM_contrast(ones([nb_mice,1]),betas_full_on_performance_interference(5,:)',-1,'t');

%effect of reward on RT interference%

[p_reward_on_delta_RT stat_reward_on_delta_RT df_reward_on_delta_RT all_reward_on_delta_RT] = GLM_contrast(ones([nb_mice,1]),betas_reward_on_RT_interference(4,:)',-1,'t');

[p_reward_on_delta_RT_full stat_reward_on_delta_RT_full df_reward_on_delta_RT_full all_reward_on_delta_RT_full] = GLM_contrast(ones([nb_mice,1]),betas_full_on_RT_interference(5,:)',-1,'t');