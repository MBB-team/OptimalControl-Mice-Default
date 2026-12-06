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
%-18 : prevalid_vec
%-19 : plt_vec
%-20 : mask_vec
%-21 : mean_corrected_rt_vec
%-22 : side_corrected_perf_vec
%-23 : side_corrected_rt_vec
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

%% Analyze interference effects in performance and RT, and slow errors / slow non-wsls response effects

side_values = [1,0];%left then right

%DATA%(line 7000)

%%%

resp1_rate_per_congruences = NaN(4,nb_mice);

RT_per_congruences = NaN(4,nb_mice);
resp1_RT_per_congruences = NaN(4,nb_mice);
resp0_RT_per_congruences = NaN(4,nb_mice);

RT_per_resp_congruences = NaN(4,nb_main_task_trials,nb_mice);%used to compute slow errors and slow non-wsls response effects

%REGRESSORS%

%regressors computed for left response rate%

betas_cue_on_resp1_rate = NaN(2,nb_mice);
betas_wsls_on_resp1_rate = NaN(2,nb_mice);
betas_cue_wsls_on_resp1_rate = NaN(3,nb_mice);
betas_cue_wsls_int_on_resp1_rate = NaN(4,nb_mice);

betas_cue_wsls_int_on_perf = NaN(4,nb_mice);

%regressors computed for response times%

betas_cue_on_RT = NaN(2,nb_mice);
betas_wsls_on_RT = NaN(2,nb_mice);
betas_cue_wsls_int_on_RT = NaN(4,nb_mice);

%response-wise regressors computed for response times%

betas_follow_cue_follow_wsls_int_on_RT = NaN(4,nb_mice);

for mouse_idx=1:nb_mice % loop through mice

    %FILL OUT ARRAYS%

    perf_vec_for_mouse = data_struct.main_table(mouse_idx,:,perf_row_idx);%corrected performance
    RT_vec_for_mouse = data_struct.main_table(mouse_idx,:,rt_row_idx);%corrected RT

    response_side_vec_for_mouse = data_struct.main_table(mouse_idx,:,3);%response side
    cue_side_vec_for_mouse = data_struct.main_table(mouse_idx,:,4);%cue side
    wsls_side_vec_for_mouse = data_struct.main_table(mouse_idx,:,5);%wsls side

    %NaN-pad according to exclusion criteria

    mask_vec_for_mouse = data_struct.main_table(mouse_idx,:,20);
    nan_ids = find(mask_vec_for_mouse==0);

    perf_vec_for_mouse(nan_ids) = NaN;
    RT_vec_for_mouse(nan_ids) = NaN;
    response_side_vec_for_mouse(nan_ids) = NaN;
    cue_side_vec_for_mouse(nan_ids) = NaN;
    wsls_side_vec_for_mouse(nan_ids) = NaN;

    %sides of default (WSLS) and cue

    resp1_ids_for_mouse = find(response_side_vec_for_mouse==1);
    resp0_ids_for_mouse = find(response_side_vec_for_mouse==-1);

    mean_resp1_rate_for_mouse = length(resp1_ids_for_mouse)/(length(resp1_ids_for_mouse)+length(resp0_ids_for_mouse));

    cue1_ids_for_mouse = find(cue_side_vec_for_mouse==1);
    cue0_ids_for_mouse = find(cue_side_vec_for_mouse==-1);

    wsls1_ids_for_mouse = find(wsls_side_vec_for_mouse==1);
    wsls0_ids_for_mouse = find(wsls_side_vec_for_mouse==-1);

    %all possible combinations of cue and wsls directions
    cue1_wsls1_ids_for_mouse = intersect(cue1_ids_for_mouse,wsls1_ids_for_mouse);
    cue1_wsls0_ids_for_mouse = intersect(cue1_ids_for_mouse,wsls0_ids_for_mouse);
    cue0_wsls1_ids_for_mouse = intersect(cue0_ids_for_mouse,wsls1_ids_for_mouse);
    cue0_wsls0_ids_for_mouse = intersect(cue0_ids_for_mouse,wsls0_ids_for_mouse);

    %all possible combinations of cue, wsls, and actual response directions
    cue1_wsls1_resp1_ids_for_mouse = intersect(resp1_ids_for_mouse,cue1_wsls1_ids_for_mouse);
    cue1_wsls0_resp1_ids_for_mouse = intersect(resp1_ids_for_mouse,cue1_wsls0_ids_for_mouse);
    cue0_wsls1_resp0_ids_for_mouse = intersect(resp0_ids_for_mouse,cue0_wsls1_ids_for_mouse);
    cue0_wsls0_resp0_ids_for_mouse = intersect(resp0_ids_for_mouse,cue0_wsls0_ids_for_mouse);

    cue1_wsls1_resp0_ids_for_mouse = intersect(resp0_ids_for_mouse,cue1_wsls1_ids_for_mouse);
    cue1_wsls0_resp0_ids_for_mouse = intersect(resp0_ids_for_mouse,cue1_wsls0_ids_for_mouse);
    cue0_wsls1_resp1_ids_for_mouse = intersect(resp1_ids_for_mouse,cue0_wsls1_ids_for_mouse);
    cue0_wsls0_resp1_ids_for_mouse = intersect(resp1_ids_for_mouse,cue0_wsls0_ids_for_mouse);

    %response-wise combinations of cue and wsls

    cue_following_wsls_following_ids_for_mouse = union(cue1_wsls1_resp1_ids_for_mouse,cue0_wsls0_resp0_ids_for_mouse);
    cue_following_wsls_nonfollowing_ids_for_mouse = union(cue1_wsls0_resp1_ids_for_mouse,cue0_wsls1_resp0_ids_for_mouse);
    cue_nonfollowing_wsls_following_ids_for_mouse = union(cue0_wsls1_resp1_ids_for_mouse,cue1_wsls0_resp0_ids_for_mouse);
    cue_nonfollowing_wsls_nonfollowing_ids_for_mouse = union(cue0_wsls0_resp1_ids_for_mouse,cue1_wsls1_resp0_ids_for_mouse);

    %left rate for each congruence

    cue1_wsls1_resp1_rate = length(cue1_wsls1_resp1_ids_for_mouse(~isnan(cue1_wsls1_resp1_ids_for_mouse)))/length(cue1_wsls1_ids_for_mouse(~isnan(cue1_wsls1_ids_for_mouse)));
    cue1_wsls0_resp1_rate = length(cue1_wsls0_resp1_ids_for_mouse(~isnan(cue1_wsls0_resp1_ids_for_mouse)))/length(cue1_wsls0_ids_for_mouse(~isnan(cue1_wsls0_ids_for_mouse)));
    cue0_wsls1_resp1_rate = length(cue0_wsls1_resp1_ids_for_mouse(~isnan(cue0_wsls1_resp1_ids_for_mouse)))/length(cue0_wsls1_ids_for_mouse(~isnan(cue0_wsls1_ids_for_mouse)));
    cue0_wsls0_resp1_rate = length(cue0_wsls0_resp1_ids_for_mouse(~isnan(cue0_wsls0_resp1_ids_for_mouse)))/length(cue0_wsls0_ids_for_mouse(~isnan(cue0_wsls0_ids_for_mouse)));

    resp1_rate_per_congruences(:,mouse_idx) = [cue1_wsls1_resp1_rate cue1_wsls0_resp1_rate cue0_wsls1_resp1_rate cue0_wsls0_resp1_rate]-mean_resp1_rate_for_mouse;

    %correct for bias

    %resp1_rate_for_mouse = length(resp1_ids_for_mouse(~isnan(resp1_ids_for_mouse)))/(length(resp1_ids_for_mouse(~isnan(resp1_ids_for_mouse)))+length(resp0_ids_for_mouse(~isnan(resp0_ids_for_mouse))));
    %resp1_rate_per_congruences(:,mouse_idx) = resp1_rate_per_congruences(:,mouse_idx)-resp1_rate_for_mouse;

    %global mean RT for each congruence

    cue1_wsls1_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue1_wsls1_ids_for_mouse));
    cue1_wsls0_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue1_wsls0_ids_for_mouse));
    cue0_wsls1_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue0_wsls1_ids_for_mouse));
    cue0_wsls0_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue0_wsls0_ids_for_mouse));

    RT_per_congruences(:,mouse_idx) = [cue1_wsls1_mean_RT_for_mouse cue1_wsls0_mean_RT_for_mouse cue0_wsls1_mean_RT_for_mouse cue0_wsls0_mean_RT_for_mouse];

    %left response mean RT for each congruence

    cue1_wsls1_resp1_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue1_wsls1_resp1_ids_for_mouse));
    cue1_wsls0_resp1_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue1_wsls0_resp1_ids_for_mouse));
    cue0_wsls1_resp1_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue0_wsls1_resp1_ids_for_mouse));
    cue0_wsls0_resp1_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue0_wsls0_resp1_ids_for_mouse));

    resp1_RT_per_congruences(:,mouse_idx) = [cue1_wsls1_resp1_mean_RT_for_mouse cue1_wsls0_resp1_mean_RT_for_mouse cue0_wsls1_resp1_mean_RT_for_mouse cue0_wsls0_resp1_mean_RT_for_mouse];

    %right response mean RT for each congruence

    cue1_wsls1_resp0_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue1_wsls1_resp0_ids_for_mouse));
    cue1_wsls0_resp0_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue1_wsls0_resp0_ids_for_mouse));
    cue0_wsls1_resp0_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue0_wsls1_resp0_ids_for_mouse));
    cue0_wsls0_resp0_mean_RT_for_mouse = nanmean(RT_vec_for_mouse(cue0_wsls0_resp0_ids_for_mouse));

    resp0_RT_per_congruences(:,mouse_idx) = [cue1_wsls1_resp0_mean_RT_for_mouse cue1_wsls0_resp0_mean_RT_for_mouse cue0_wsls1_resp0_mean_RT_for_mouse cue0_wsls0_resp0_mean_RT_for_mouse];

    valid_perf_ids = find(~isnan(perf_vec_for_mouse));
    valid_response_side_vec = response_side_vec_for_mouse(valid_perf_ids);
    valid_rt_vec = RT_vec_for_mouse(valid_perf_ids);

    %COMPUTE REGRESSORS FOR STATISTICAL ANALYSES%

    %design matrices

    %[1 wsls]%

    cue_design_mtx = zeros(nb_main_task_trials,2);

    cue_design_mtx(:,1) = ones(nb_main_task_trials,1);

    cue_design_mtx(cue1_ids_for_mouse,2) = 1;
    cue_design_mtx(cue0_ids_for_mouse,2) = -1;

    %regress left response

    valid_cue_design_mtx = cue_design_mtx(valid_perf_ids,:);
    betas_cue_on_resp1_rate(:,mouse_idx) = pinv(valid_cue_design_mtx'*valid_cue_design_mtx)*(valid_cue_design_mtx'*valid_response_side_vec');

    %regress RT

    betas_cue_on_RT(:,mouse_idx) = pinv(valid_cue_design_mtx'*valid_cue_design_mtx)*(valid_cue_design_mtx'*valid_rt_vec');

    %[1 wsls]%

    wsls_design_mtx = zeros(nb_main_task_trials,2);

    wsls_design_mtx(:,1) = ones(nb_main_task_trials,1);

    wsls_design_mtx(wsls1_ids_for_mouse,2) = 1;
    wsls_design_mtx(wsls0_ids_for_mouse,2) = -1;

    %regress left response

    valid_wsls_design_mtx = wsls_design_mtx(valid_perf_ids,:);
    betas_wsls_on_resp1_rate(:,mouse_idx) = pinv(valid_wsls_design_mtx'*valid_wsls_design_mtx)*(valid_wsls_design_mtx'*valid_response_side_vec');

    %regress RT

    betas_wsls_on_RT(:,mouse_idx) = pinv(valid_wsls_design_mtx'*valid_wsls_design_mtx)*(valid_wsls_design_mtx'*valid_rt_vec');

    %[1 cue wsls]%

    cue_wsls_design_mtx = zeros(nb_main_task_trials,3);

    cue_wsls_design_mtx(:,1) = ones(nb_main_task_trials,1);

    cue_wsls_design_mtx(cue1_ids_for_mouse,2) = 1;
    cue_wsls_design_mtx(cue0_ids_for_mouse,2) = -1;
    cue_wsls_design_mtx(wsls1_ids_for_mouse,3) = 1;
    cue_wsls_design_mtx(wsls0_ids_for_mouse,3) = -1;

    %regress left response

    valid_cue_wsls_design_mtx = cue_wsls_design_mtx(valid_perf_ids,:);
    betas_cue_wsls_on_resp1_rate(:,mouse_idx) = pinv(valid_cue_wsls_design_mtx'*valid_cue_wsls_design_mtx)*(valid_cue_wsls_design_mtx'*valid_response_side_vec');

    %[1 cue wsls cue x wsls]%

    cue_wsls_int_design_mtx = zeros(nb_main_task_trials,4);

    cue_wsls_int_design_mtx(:,1) = ones(nb_main_task_trials,1);

    cue_wsls_int_design_mtx(cue1_ids_for_mouse,2) = 1;
    cue_wsls_int_design_mtx(cue0_ids_for_mouse,2) = -1;
    cue_wsls_int_design_mtx(wsls1_ids_for_mouse,3) = 1;
    cue_wsls_int_design_mtx(wsls0_ids_for_mouse,3) = -1;

    cue_wsls_int_design_mtx(:,4) = cue_wsls_int_design_mtx(:,2).*cue_wsls_int_design_mtx(:,3);%interaction between cue and wsls sides

    %regress left response

    valid_cue_wsls_int_design_mtx = cue_wsls_int_design_mtx(valid_perf_ids,:);
    betas_cue_wsls_int_on_resp1_rate(:,mouse_idx) = pinv(valid_cue_wsls_int_design_mtx'*valid_cue_wsls_int_design_mtx)*(valid_cue_wsls_int_design_mtx'*valid_response_side_vec');

    %regress performance

    valid_perf_vec = perf_vec_for_mouse(valid_perf_ids);
    betas_cue_wsls_int_on_perf(:,mouse_idx) = pinv(valid_cue_wsls_int_design_mtx'*valid_cue_wsls_int_design_mtx)*(valid_cue_wsls_int_design_mtx'*valid_perf_vec');

    %regress RT

    betas_cue_wsls_int_on_RT(:,mouse_idx) = pinv(valid_cue_wsls_int_design_mtx'*valid_cue_wsls_int_design_mtx)*(valid_cue_wsls_int_design_mtx'*valid_rt_vec');

    %[1 follow_cue follow_wsls follow_cue x follow_wsls]%

    follow_cue_follow_wsls_int_design_mtx = zeros(nb_main_task_trials,4);

    follow_cue_follow_wsls_int_design_mtx(:,1) = ones(nb_main_task_trials,1);

    follow_cue_follow_wsls_int_design_mtx(cue_following_wsls_following_ids_for_mouse,2) = 1;
    follow_cue_follow_wsls_int_design_mtx(cue_following_wsls_following_ids_for_mouse,3) = 1;
    follow_cue_follow_wsls_int_design_mtx(cue_following_wsls_following_ids_for_mouse,4) = 1;

    follow_cue_follow_wsls_int_design_mtx(cue_following_wsls_nonfollowing_ids_for_mouse,2) = 1;
    follow_cue_follow_wsls_int_design_mtx(cue_following_wsls_nonfollowing_ids_for_mouse,3) = -1;
    follow_cue_follow_wsls_int_design_mtx(cue_following_wsls_nonfollowing_ids_for_mouse,4) = -1;

    follow_cue_follow_wsls_int_design_mtx(cue_nonfollowing_wsls_following_ids_for_mouse,2) = -1;
    follow_cue_follow_wsls_int_design_mtx(cue_nonfollowing_wsls_following_ids_for_mouse,3) = 1;
    follow_cue_follow_wsls_int_design_mtx(cue_nonfollowing_wsls_following_ids_for_mouse,4) = -1;

    follow_cue_follow_wsls_int_design_mtx(cue_nonfollowing_wsls_nonfollowing_ids_for_mouse,2) = -1;
    follow_cue_follow_wsls_int_design_mtx(cue_nonfollowing_wsls_nonfollowing_ids_for_mouse,3) = -1;
    follow_cue_follow_wsls_int_design_mtx(cue_nonfollowing_wsls_nonfollowing_ids_for_mouse,4) = 1;

    %regress RT

    valid_follow_cue_follow_wsls_int_design_mtx = follow_cue_follow_wsls_int_design_mtx(valid_perf_ids,:);
    betas_follow_cue_follow_wsls_int_on_RT(:,mouse_idx) = pinv(valid_follow_cue_follow_wsls_int_design_mtx'*valid_follow_cue_follow_wsls_int_design_mtx)*(valid_follow_cue_follow_wsls_int_design_mtx'*valid_rt_vec');

end

%% Test statistical significance of effects

%response side and performance

%p_cue_side_on_side = GLM_contrast(ones([nb_mice,1]),betas_cue_on_resp1_rate(2,:)',1,'t');
%p_wsls_side_on_side = GLM_contrast(ones([nb_mice,1]),betas_wsls_on_resp1_rate(2,:)',1,'t');

%p_cue_side_in_cue_and_wsls_on_side = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_on_resp1_rate(2,:)',1,'t');
%p_wsls_side_in_cue_and_wsls_on_side = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_on_resp1_rate(3,:)',1,'t');

[p_cue_side_in_cue_and_wsls_int_on_side stat_cue_side_in_cue_and_wsls_int_on_side df_cue_side_in_cue_and_wsls_int_on_side all_cue_side_in_cue_and_wsls_int_on_side] = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_resp1_rate(2,:)',1,'t');
[p_wsls_side_in_cue_and_wsls_int_on_side stat_wsls_side_in_cue_and_wsls_int_on_side df_wsls_side_in_cue_and_wsls_int_on_side all_wsls_side_in_cue_and_wsls_int_on_side] = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_resp1_rate(3,:)',1,'t');
[p_congruence_in_cue_and_wsls_int_on_side stat_congruence_in_cue_and_wsls_int_on_side df_congruence_in_cue_and_wsls_int_on_side all_congruence_in_cue_and_wsls_int_on_side] = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_resp1_rate(4,:)',1,'F');

%p_cue_side_on_perf = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_perf(2,:)',-1,'t');
%p_wsls_side_on_perf = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_perf(3,:)',1,'t');
[p_congruence_on_perf stat_congruence_on_perf df_congruence_on_perf all_congruence_on_perf]= GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_perf(4,:)',1,'t');

%response time

%p_cue_side_on_RT = GLM_contrast(ones([nb_mice,1]),betas_cue_on_RT(2,:)',1,'t');
%p_wsls_side_on_RT = GLM_contrast(ones([nb_mice,1]),betas_wsls_on_RT(2,:)',-1,'t');

[p_cue_side_in_cue_wsls_int_on_RT stat_cue_side_in_cue_wsls_int_on_RT df_cue_side_in_cue_wsls_int_on_RT all_cue_side_in_cue_wsls_int_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_RT(2,:)',1,'F');
[p_wsls_side_in_cue_wsls_int_on_RT stat_wsls_side_in_cue_wsls_int_on_RT df_wsls_side_in_cue_wsls_int_on_RT all_wsls_side_in_cue_wsls_int_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_RT(3,:)',1,'F');
[p_congruence_in_cue_wsls_int_on_RT stat_congruence_in_cue_wsls_int_on_RT df_congruence_in_cue_wsls_int_on_RT all_congruence_in_cue_wsls_int_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_cue_wsls_int_on_RT(4,:)',-1,'t');

[p_follow_cue_on_RT stat_follow_cue_on_RT df_follow_cue_on_RT all_follow_cue_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_follow_cue_follow_wsls_int_on_RT(2,:)',-1,'t');
[p_follow_wsls_on_RT stat_follow_wsls_on_RT df_follow_wsls_on_RT all_follow_wsls_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_follow_cue_follow_wsls_int_on_RT(3,:)',-1,'t');
[p_int_in_folow_cue_follow_wsls_on_RT stat_int_in_folow_cue_follow_wsls_on_RT df_int_in_folow_cue_follow_wsls_on_RT all_int_in_folow_cue_follow_wsls_on_RT] = GLM_contrast(ones([nb_mice,1]),betas_follow_cue_follow_wsls_int_on_RT(4,:)',1,'F');