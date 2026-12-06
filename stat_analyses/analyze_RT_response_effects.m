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
corrected_for_cue_side_flag = 0;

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
plt_row_idx = 19;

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

%% Analyze RT effects on performance and wsls rate (with/without correcting for task factors)

nb_time_bins = 6;%6

%DATA%(line 4809)

%correct rate and wsls rate%

%not corrected for reward and difficulty effects%
correct_points = NaN(nb_time_bins,nb_mice);
valid_perf_RT_points = NaN(nb_time_bins,nb_mice);
wsls_points = NaN(nb_time_bins,nb_mice);
valid_wsls_RT_points = NaN(nb_time_bins,nb_mice);

valid_plt_RT_points = NaN(nb_time_bins,nb_mice);
plt_points = NaN(nb_time_bins,nb_mice);

%corrected for reward and difficulty effects as linear regressors%
correct_points_task_NS = NaN(nb_time_bins,nb_mice);
valid_perf_RT_points_task_NS = NaN(nb_time_bins,nb_mice);
wsls_points_task_NS = NaN(nb_time_bins,nb_mice);
valid_wsls_RT_points_task_NS = NaN(nb_time_bins,nb_mice);

valid_plt_RT_points_task_NS = NaN(nb_time_bins,nb_mice);
plt_points_task_NS = NaN(nb_time_bins,nb_mice);

%corrected for reward and difficulty effects as categorical regressors%
correct_points_task_binNS = NaN(nb_time_bins,nb_mice);
valid_perf_RT_points_task_binNS = NaN(nb_time_bins,nb_mice);
wsls_points_task_binNS = NaN(nb_time_bins,nb_mice);
valid_wsls_RT_points_task_binNS = NaN(nb_time_bins,nb_mice);

%performance interference%

%not corrected for reward and difficulty effects%
correct_in_congruent_points= NaN(nb_time_bins,nb_mice);
congruent_RT_points = NaN(nb_time_bins,nb_mice);
correct_in_incongruent_points = NaN(nb_time_bins,nb_mice);
incongruent_RT_points = NaN(nb_time_bins,nb_mice);

congruent_RT_points_for_plt = NaN(nb_time_bins,nb_mice);
plt_in_congruent_points= NaN(nb_time_bins,nb_mice);
incongruent_RT_points_for_plt = NaN(nb_time_bins,nb_mice);
plt_in_incongruent_points = NaN(nb_time_bins,nb_mice);

%corrected for reward and difficulty effects as linear regressors%
correct_in_congruent_points_task_NS = NaN(nb_time_bins,nb_mice);
congruent_RT_points_task_NS = NaN(nb_time_bins,nb_mice);
correct_in_incongruent_points_task_NS = NaN(nb_time_bins,nb_mice);
incongruent_RT_points_task_NS = NaN(nb_time_bins,nb_mice);

%corrected for reward and difficulty effects as categorical regressors%
correct_in_congruent_points_task_binNS = NaN(nb_time_bins,nb_mice);
congruent_RT_points_task_binNS = NaN(nb_time_bins,nb_mice);
correct_in_incongruent_points_task_binNS = NaN(nb_time_bins,nb_mice);
incongruent_RT_points_task_binNS = NaN(nb_time_bins,nb_mice);

%REGRESSORS%

betas_RT_on_correct = NaN(2,nb_mice);%effect of RT on the proportion of correct
betas_RT_on_correct_task_NS = NaN(2,nb_mice);%effect of RT on the proportion of correct (reward and difficulty linear nullspace)
betas_RT_on_correct_task_binNS = NaN(2,nb_mice);%effect of RT on the proportion of correct (reward and difficulty categorical nullspace)

betas_RT_on_wsls = NaN(2,nb_mice);%effect of RT on the proportion of WSLS
betas_RT_on_wsls_task_NS = NaN(2,nb_mice);%effect of RT on the proportion of WSLS (reward and difficulty linear nullspace)
betas_RT_on_wsls_task_binNS = NaN(2,nb_mice);%effect of RT on the proportion of WSLS (reward and difficulty categorical nullspace)

betas_congruence_RT_on_correct = NaN(4,nb_mice);%effect of RT, congruence, and interaction on the poportion of correct
betas_congruence_RT_on_correct_task_NS = NaN(4,nb_mice);%effect of RT, congruence, and interaction on the poportion of correct (reward and difficulty linear nullspace)
betas_congruence_RT_on_correct_task_binNS = NaN(4,nb_mice);%effect of RT, congruence, and interaction on the poportion of correct (reward and difficulty categorical nullspace)

%condition levels

reward_levels = [1,3];
difficulty_levels = [0,1,2,3,4,5];

wait_screen = waitbar(0,'Relationship btw RT and perf/WSLS/interference...');

for mouse_idx=1:nb_mice % loop through mice
    
    waitbar(mouse_idx/nb_mice,wait_screen)

    %FILL OUT ARRAYS%

    %---correct rate and wsls rate---%

    perf_vec_for_mouse = data_struct.main_table(mouse_idx,:,perf_row_idx);%corrected performance
    wsls_vec_for_mouse = data_struct.main_table(mouse_idx,:,7);%wsls (yes=1 or no=0)
    RT_vec_for_mouse = data_struct.main_table(mouse_idx,:,rt_row_idx);%corrected RT

    plt_vec_for_mouse = data_struct.main_table(mouse_idx,:,plt_row_idx);%PLT

    %NaN-pad according to exclusion criteria

    mask_vec_for_mouse = data_struct.main_table(mouse_idx,:,20);
    nan_ids = find(mask_vec_for_mouse==0);

    perf_vec_for_mouse(nan_ids) = NaN;
    wsls_vec_for_mouse(nan_ids) = NaN;
    RT_vec_for_mouse(nan_ids) = NaN;
    
    plt_vec_for_mouse(nan_ids) = NaN;

    %not corrected for reward and difficulty effects%

    out = VBA_plotxy(RT_vec_for_mouse',perf_vec_for_mouse',nb_time_bins,[]);
    correct_points(:,mouse_idx) = out.my;
    valid_perf_RT_points(:,mouse_idx) = out.mx;

    out = VBA_plotxy(RT_vec_for_mouse',wsls_vec_for_mouse',nb_time_bins,[]);
    wsls_points(:,mouse_idx) = out.my;
    valid_wsls_RT_points(:,mouse_idx) = out.mx;

    out = VBA_plotxy(RT_vec_for_mouse',plt_vec_for_mouse',nb_time_bins,[]);
    plt_points(:,mouse_idx) = out.my;
    valid_plt_RT_points(:,mouse_idx) = out.mx;

    %corrected for reward and difficulty effects as linear regressors%

    reward_levels_vec_for_mouse = data_struct.main_table(mouse_idx,:,11);%reward levels
    difficulty_levels_vec_for_mouse = data_struct.main_table(mouse_idx,:,12);%difficulty levels

    %design matrix of with linear regressors
    NS_design_mtx = NaN([nb_main_task_trials,4]);
    NS_design_mtx(:,1) = ones(nb_main_task_trials,1);%constant
    NS_design_mtx(:,2) = reward_levels_vec_for_mouse-nanmean(reward_levels_vec_for_mouse);%centered reward level
    NS_design_mtx(:,3) = difficulty_levels_vec_for_mouse-nanmean(difficulty_levels_vec_for_mouse);%centered difficulty level
    NS_design_mtx(:,4) = (NS_design_mtx(:,2)).*(NS_design_mtx(:,3));% reward x difficulty interaction

    valid_ids = find(~isnan(perf_vec_for_mouse));
    nb_valid_ids = length(valid_ids);
    valid_NS_design_mtx = NS_design_mtx(valid_ids,:);

    NS_betas_on_perf = (pinv(valid_NS_design_mtx'*valid_NS_design_mtx))*(valid_NS_design_mtx'*perf_vec_for_mouse(valid_ids)');
    %NS_projector = (eye(nb_valid_ids)-valid_NS_design_mtx*(pinv(valid_NS_design_mtx'*valid_NS_design_mtx))*valid_NS_design_mtx');

    NS_perf_vec_for_mouse = perf_vec_for_mouse(valid_ids)-NS_betas_on_perf'*valid_NS_design_mtx';

    out = VBA_plotxy(RT_vec_for_mouse(valid_ids),NS_perf_vec_for_mouse',nb_time_bins,[]);
    correct_points_task_NS(:,mouse_idx) = out.my;
    valid_perf_RT_points_task_NS(:,mouse_idx) = out.mx;    

    valid_ids = find(~isnan(wsls_vec_for_mouse));
    nb_valid_ids = length(valid_ids);
    valid_NS_design_mtx = NS_design_mtx(valid_ids,:);

    NS_betas_on_wsls = (pinv(valid_NS_design_mtx'*valid_NS_design_mtx))*(valid_NS_design_mtx'*wsls_vec_for_mouse(valid_ids)');
    %NS_projector = (eye(nb_valid_ids)-valid_NS_design_mtx*(pinv(valid_NS_design_mtx'*valid_NS_design_mtx))*valid_NS_design_mtx');
    
    NS_wsls_vec_for_mouse = wsls_vec_for_mouse(valid_ids)-NS_betas_on_wsls'*valid_NS_design_mtx';

    out = VBA_plotxy(RT_vec_for_mouse(valid_ids),NS_wsls_vec_for_mouse',nb_time_bins,[]);
    wsls_points_task_NS(:,mouse_idx) = out.my;
    valid_wsls_RT_points_task_NS(:,mouse_idx) = out.mx;

    valid_ids = find(~isnan(plt_vec_for_mouse));
    nb_valid_ids = length(valid_ids);
    valid_NS_design_mtx = NS_design_mtx(valid_ids,:);

    NS_betas_on_plt = (pinv(valid_NS_design_mtx'*valid_NS_design_mtx))*(valid_NS_design_mtx'*plt_vec_for_mouse(valid_ids)');

    NS_plt_vec_for_mouse = plt_vec_for_mouse(valid_ids)-NS_betas_on_plt'*valid_NS_design_mtx';

    if ~isempty(NS_plt_vec_for_mouse)
        out = VBA_plotxy(RT_vec_for_mouse(valid_ids),NS_plt_vec_for_mouse',nb_time_bins,[]);
        plt_points_task_NS(:,mouse_idx) = out.my;
        valid_plt_RT_points_task_NS(:,mouse_idx) = out.mx;
    end

    %corrected for reward and difficulty effects as categorical regressors%

    %design matrix of with categorical regressors
    binNS_design_mtx = NaN([nb_main_task_trials,nb_difficulty_levels*2+1]);
    binNS_design_mtx(:,1) = ones(nb_main_task_trials,1);

    for reward_idx = 1:2
        
        ids_for_reward = find(reward_levels_vec_for_mouse==reward_levels(reward_idx));
        
        for difficulty_idx = 1:nb_difficulty_levels
            
            design_mtx_col_idx = (reward_idx-1)*nb_difficulty_levels+difficulty_idx+1;
            
            ids_for_difficulty = find(difficulty_levels_vec_for_mouse==difficulty_levels(difficulty_idx));
            
            ids_for_condition = intersect(ids_for_reward,ids_for_difficulty);
            
            binNS_design_mtx(ids_for_condition,design_mtx_col_idx) = ones([length(ids_for_condition),1]);
            binNS_design_mtx(setdiff(1:nb_main_task_trials,ids_for_condition),design_mtx_col_idx) = zeros(nb_main_task_trials-length(ids_for_condition),1);
            
        end
        
    end

    valid_ids = find(~isnan(perf_vec_for_mouse));
    nb_valid_ids = length(valid_ids);
    valid_binNS_design_mtx = binNS_design_mtx(valid_ids,:);
    
    binNS_betas_on_perf = (pinv(valid_binNS_design_mtx'*valid_binNS_design_mtx))*(valid_binNS_design_mtx'*perf_vec_for_mouse(valid_ids)');
    %binNS_projector = (eye(nb_valid_ids)-valid_binNS_design_mtx*(pinv(valid_binNS_design_mtx'*valid_binNS_design_mtx))*valid_binNS_design_mtx')
    binNS_perf_vec_for_mouse = perf_vec_for_mouse(valid_ids)-binNS_betas_on_perf'*valid_binNS_design_mtx';

    binNS_betas_on_RT = (pinv(valid_binNS_design_mtx'*valid_binNS_design_mtx))*(valid_binNS_design_mtx'*RT_vec_for_mouse(valid_ids)');
    binNS_RT_vec_for_mouse = NaN(length(RT_vec_for_mouse),1);
    binNS_RT_vec_for_mouse(valid_ids) = RT_vec_for_mouse(valid_ids)-binNS_betas_on_RT'*valid_binNS_design_mtx';

    out = VBA_plotxy(binNS_RT_vec_for_mouse(valid_ids),binNS_perf_vec_for_mouse',nb_time_bins,[]);
    correct_points_task_binNS(:,mouse_idx) = out.my;
    valid_perf_RT_points_task_binNS(:,mouse_idx) = out.mx;

    valid_ids = find(~isnan(wsls_vec_for_mouse));
    nb_valid_ids = length(valid_ids);
    valid_binNS_design_mtx = binNS_design_mtx(valid_ids,:);
    
    binNS_betas_on_wsls = (pinv(valid_binNS_design_mtx'*valid_binNS_design_mtx))*(valid_binNS_design_mtx'*wsls_vec_for_mouse(valid_ids)');
    %binNS_projector = (eye(nb_valid_ids)-valid_binNS_design_mtx*(pinv(valid_binNS_design_mtx'*valid_binNS_design_mtx))*valid_binNS_design_mtx');
    binNS_wsls_vec_for_mouse = wsls_vec_for_mouse(valid_ids)-binNS_betas_on_wsls'*valid_binNS_design_mtx';

    out = VBA_plotxy(binNS_RT_vec_for_mouse(valid_ids),binNS_wsls_vec_for_mouse',nb_time_bins,[]);
    wsls_points_task_binNS(:,mouse_idx) = out.my;
    valid_wsls_RT_points_task_binNS(:,mouse_idx) = out.mx;    

    %---interference---%

    %not corrected for reward and difficulty effects%

    congruent_vec_for_mouse = data_struct.main_table(mouse_idx,:,9);%congruent (yes=1 or no=0)

    congruent_ids = find(congruent_vec_for_mouse==1);
    incongruent_ids = find(congruent_vec_for_mouse==0);

    congruent_perf_vec_for_mouse = perf_vec_for_mouse(congruent_ids);
    congruent_RT_vec_for_mouse = RT_vec_for_mouse(congruent_ids);
    out = VBA_plotxy(congruent_RT_vec_for_mouse',congruent_perf_vec_for_mouse',nb_time_bins,[]);
    correct_in_congruent_points(:,mouse_idx) = out.my;
    congruent_RT_points(:,mouse_idx) = out.mx;  

    incongruent_perf_vec_for_mouse = perf_vec_for_mouse(incongruent_ids);
    incongruent_RT_vec_for_mouse = RT_vec_for_mouse(incongruent_ids);
    out = VBA_plotxy(incongruent_RT_vec_for_mouse',incongruent_perf_vec_for_mouse',nb_time_bins,[]);
    correct_in_incongruent_points(:,mouse_idx) = out.my;
    incongruent_RT_points(:,mouse_idx) = out.mx;

    congruent_plt_vec_for_mouse = plt_vec_for_mouse(congruent_ids);
    congruent_RT_vec_for_mouse = RT_vec_for_mouse(congruent_ids);
    out = VBA_plotxy(congruent_RT_vec_for_mouse',congruent_plt_vec_for_mouse',nb_time_bins,[]);
    plt_in_congruent_points(:,mouse_idx) = out.my;
    congruent_RT_points_for_plt(:,mouse_idx) = out.mx; 

    incongruent_plt_vec_for_mouse = plt_vec_for_mouse(incongruent_ids);
    incongruent_RT_vec_for_mouse = RT_vec_for_mouse(incongruent_ids);
    out = VBA_plotxy(incongruent_RT_vec_for_mouse',incongruent_plt_vec_for_mouse',nb_time_bins,[]);
    plt_in_incongruent_points(:,mouse_idx) = out.my;
    incongruent_RT_points_for_plt(:,mouse_idx) = out.mx;   

    %corrected for reward and difficulty effects as linear regressors%

    congruent_valid_ids = intersect(find(~isnan(perf_vec_for_mouse)),congruent_ids);
    nb_congruent_valid_ids = length(congruent_valid_ids);
    congruent_valid_NS_design_mtx = NS_design_mtx(congruent_valid_ids,:);

    %congruent_NS_projector = (eye(nb_congruent_valid_ids)-congruent_valid_NS_design_mtx*(pinv(congruent_valid_NS_design_mtx'*congruent_valid_NS_design_mtx))*congruent_valid_NS_design_mtx');
    %reuse the beta on whole perf previously computed 
    NS_congruent_perf_vec_for_mouse = perf_vec_for_mouse(congruent_valid_ids)-NS_betas_on_perf'*congruent_valid_NS_design_mtx';

    out = VBA_plotxy(RT_vec_for_mouse(congruent_valid_ids),NS_congruent_perf_vec_for_mouse',nb_time_bins,[]);
    correct_in_congruent_points_task_NS(:,mouse_idx) = out.my;
    congruent_RT_points_task_NS(:,mouse_idx) = out.mx; 

    incongruent_valid_ids = intersect(find(~isnan(perf_vec_for_mouse)),incongruent_ids);
    nb_incongruent_valid_ids = length(incongruent_valid_ids);
    incongruent_valid_NS_design_mtx = NS_design_mtx(incongruent_valid_ids,:);

    %incongruent_NS_projector = (eye(nb_incongruent_valid_ids)-incongruent_valid_NS_design_mtx*(pinv(incongruent_valid_NS_design_mtx'*incongruent_valid_NS_design_mtx))*incongruent_valid_NS_design_mtx');
    %reuse the beta on whole perf previously computed
    NS_incongruent_perf_vec_for_mouse = perf_vec_for_mouse(incongruent_valid_ids)-NS_betas_on_perf'*incongruent_valid_NS_design_mtx';

    out = VBA_plotxy(RT_vec_for_mouse(incongruent_valid_ids),NS_incongruent_perf_vec_for_mouse',nb_time_bins,[]);
    correct_in_incongruent_points_task_NS(:,mouse_idx) = out.my;
    incongruent_RT_points_task_NS(:,mouse_idx) = out.mx;     

    %corrected for reward and difficulty effects as categorical regressors%

    congruent_valid_ids = intersect(find(~isnan(perf_vec_for_mouse)),congruent_ids);
    nb_congruent_valid_ids = length(congruent_valid_ids);
    congruent_valid_binNS_design_mtx = binNS_design_mtx(congruent_valid_ids,:);

    %congruent_binNS_projector = (eye(nb_congruent_valid_ids)-congruent_valid_binNS_design_mtx*(pinv(congruent_valid_binNS_design_mtx'*congruent_valid_binNS_design_mtx))*congruent_valid_binNS_design_mtx');
    %reuse the beta on whole perf previously computed
    binNS_congruent_perf_vec_for_mouse = perf_vec_for_mouse(congruent_valid_ids)-binNS_betas_on_perf'*congruent_valid_binNS_design_mtx';

    out = VBA_plotxy(binNS_RT_vec_for_mouse(congruent_valid_ids),binNS_congruent_perf_vec_for_mouse',nb_time_bins,[]);
    correct_in_congruent_points_task_binNS(:,mouse_idx) = out.my;
    congruent_RT_points_task_binNS(:,mouse_idx) = out.mx;

    incongruent_valid_ids = intersect(find(~isnan(perf_vec_for_mouse)),incongruent_ids);
    nb_incongruent_valid_ids = length(incongruent_valid_ids);
    incongruent_valid_binNS_design_mtx = binNS_design_mtx(incongruent_valid_ids,:);

    %incongruent_binNS_projector = (eye(nb_incongruent_valid_ids)-incongruent_valid_binNS_design_mtx*(pinv(incongruent_valid_binNS_design_mtx'*incongruent_valid_binNS_design_mtx))*incongruent_valid_binNS_design_mtx');
    %reuse the beta on whole perf previously computed
    binNS_incongruent_perf_vec_for_mouse = perf_vec_for_mouse(incongruent_valid_ids)-binNS_betas_on_perf'*incongruent_valid_binNS_design_mtx';

    out = VBA_plotxy(binNS_RT_vec_for_mouse(incongruent_valid_ids),binNS_incongruent_perf_vec_for_mouse',nb_time_bins,[]);
    correct_in_incongruent_points_task_binNS(:,mouse_idx) = out.my;
    incongruent_RT_points_task_binNS(:,mouse_idx) = out.mx;

    %COMPUTE REGRESSORS FOR STATISTICAL ANALYSES%

    %design matrices%

    %[1 RT]%

    rt_design_mtx = zeros(nb_main_task_trials,2);
    rt_design_mtx(:,1) = ones(nb_main_task_trials,1);
    centered_RT_vec_for_mouse = RT_vec_for_mouse-nanmean(RT_vec_for_mouse);%center response time regressor
    rt_design_mtx(:,2) = centered_RT_vec_for_mouse;

    %[1 congruence RT congruencexRT]%

    rt_congruence_int_design_mtx = zeros(nb_main_task_trials,4);
    rt_congruence_int_design_mtx(:,1) = ones(nb_main_task_trials,1);
    rt_congruence_int_design_mtx(:,2) = congruent_vec_for_mouse-0.5;
    rt_congruence_int_design_mtx(:,3) = centered_RT_vec_for_mouse;
    rt_congruence_int_design_mtx(:,4) = rt_congruence_int_design_mtx(:,2).*rt_congruence_int_design_mtx(:,3);

    %betas of [1 RT] on non-corrected perf%

    valid_ids = find(~isnan(perf_vec_for_mouse));
    valid_perf_vec_for_mouse = perf_vec_for_mouse(valid_ids);
    valid_rt_design_mtx = rt_design_mtx(valid_ids,:);

    betas_RT_on_correct(:,mouse_idx) = pinv(valid_rt_design_mtx'*valid_rt_design_mtx)*(valid_rt_design_mtx'*valid_perf_vec_for_mouse');

    %betas of [1 RT] on non-corrected wsls rate%

    valid_ids = find(~isnan(wsls_vec_for_mouse));
    valid_wsls_vec_for_mouse = wsls_vec_for_mouse(valid_ids);
    valid_rt_design_mtx = rt_design_mtx(valid_ids,:);

    betas_RT_on_wsls(:,mouse_idx) = pinv(valid_rt_design_mtx'*valid_rt_design_mtx)*(valid_rt_design_mtx'*valid_wsls_vec_for_mouse');

    %betas of [1 RT] on NS corrected perf%

    valid_ids = find(~isnan(perf_vec_for_mouse));
    valid_NS_perf_vec_for_mouse = NS_perf_vec_for_mouse;%already has the NaN indices filtered out
    valid_rt_design_mtx = rt_design_mtx(valid_ids,:);

    betas_RT_on_correct_task_NS(:,mouse_idx) = pinv(valid_rt_design_mtx'*valid_rt_design_mtx)*(valid_rt_design_mtx'*valid_NS_perf_vec_for_mouse');

    %betas of [1 RT] on NS corrected wsls rate%

    valid_ids = find(~isnan(wsls_vec_for_mouse));
    valid_NS_wsls_vec_for_mouse = NS_wsls_vec_for_mouse;%already has the NaN indices filtered out
    valid_rt_design_mtx = rt_design_mtx(valid_ids,:);

    betas_RT_on_wsls_task_NS(:,mouse_idx) = pinv(valid_rt_design_mtx'*valid_rt_design_mtx)*(valid_rt_design_mtx'*valid_NS_wsls_vec_for_mouse');

    %betas of [1 RT] on binNS corrected perf%

    valid_ids = find(~isnan(perf_vec_for_mouse));
    valid_binNS_perf_vec_for_mouse = binNS_perf_vec_for_mouse;%already has the NaN indices filtered out
    valid_rt_design_mtx = rt_design_mtx(valid_ids,:);

    betas_RT_on_correct_task_binNS(:,mouse_idx) = pinv(valid_rt_design_mtx'*valid_rt_design_mtx)*(valid_rt_design_mtx'*valid_binNS_perf_vec_for_mouse');

    %betas of [1 RT] on binNS corrected wsls rate% 

    valid_ids = find(~isnan(wsls_vec_for_mouse));
    valid_binNS_wsls_vec_for_mouse = binNS_wsls_vec_for_mouse;%already has the NaN indices filtered out
    valid_rt_design_mtx = rt_design_mtx(valid_ids,:);

    betas_RT_on_wsls_task_binNS(:,mouse_idx) = pinv(valid_rt_design_mtx'*valid_rt_design_mtx)*(valid_rt_design_mtx'*valid_binNS_wsls_vec_for_mouse');

    %betas of [1 congruence RT congruencexRT] on non-corrected perf%

    valid_ids = find(~isnan(perf_vec_for_mouse));
    valid_perf_vec_for_mouse = perf_vec_for_mouse(valid_ids);
    valid_rt_congruence_int_design_mtx = rt_congruence_int_design_mtx(valid_ids,:);

    betas_congruence_RT_on_correct(:,mouse_idx) = pinv(valid_rt_congruence_int_design_mtx'*valid_rt_congruence_int_design_mtx)*(valid_rt_congruence_int_design_mtx'*valid_perf_vec_for_mouse');

    %betas of [1 congruence RT congruencexRT] on NS corrected perf%

    valid_NS_perf_vec_for_mouse = NaN(nb_main_task_trials,1);
    valid_NS_perf_vec_for_mouse(congruent_valid_ids) = NS_congruent_perf_vec_for_mouse;
    valid_NS_perf_vec_for_mouse(incongruent_valid_ids) = NS_incongruent_perf_vec_for_mouse;
    valid_ids = find(~isnan(valid_NS_perf_vec_for_mouse));
    valid_NS_perf_vec_for_mouse = valid_NS_perf_vec_for_mouse(valid_ids);
    valid_rt_congruence_int_design_mtx = rt_congruence_int_design_mtx(valid_ids,:);

    betas_congruence_RT_on_correct_task_NS(:,mouse_idx) = pinv(valid_rt_congruence_int_design_mtx'*valid_rt_congruence_int_design_mtx)*(valid_rt_congruence_int_design_mtx'*valid_NS_perf_vec_for_mouse);

    %betas of [1 congruence RT congruencexRT] on binNS corrected perf%

    valid_binNS_perf_vec_for_mouse = NaN(nb_main_task_trials,1);
    valid_binNS_perf_vec_for_mouse(congruent_valid_ids) = binNS_congruent_perf_vec_for_mouse;
    valid_binNS_perf_vec_for_mouse(incongruent_valid_ids) = binNS_incongruent_perf_vec_for_mouse;
    valid_ids = find(~isnan(valid_binNS_perf_vec_for_mouse));
    valid_binNS_perf_vec_for_mouse = valid_binNS_perf_vec_for_mouse(valid_ids);
    valid_rt_congruence_int_design_mtx = rt_congruence_int_design_mtx(valid_ids,:);

    betas_congruence_RT_on_correct_task_binNS(:,mouse_idx) = pinv(valid_rt_congruence_int_design_mtx'*valid_rt_congruence_int_design_mtx)*(valid_rt_congruence_int_design_mtx'*valid_binNS_perf_vec_for_mouse);

end

close(wait_screen)

%% Test statistical significance of effects

%effect of RT on performance and WSLS rate%

%not corrected for task factors

[p_RT_on_perf stat_RT_on_perf df_RT_on_perf all_RT_on_perf] = GLM_contrast(ones([nb_mice,1]),betas_RT_on_correct(2,:)',-1,'t');%0.0022 - **
[p_RT_on_wsls stat_RT_on_wsls df_RT_on_wsls all_RT_on_wsls] = GLM_contrast(ones([nb_mice,1]),betas_RT_on_wsls(2,:)',-1,'t');%3.4487e-05 - ***

%corrected for task factors (linear regressors)

[p_RT_on_perf_task_NS stat_RT_on_perf_task_NS df_RT_on_perf_task_NS all_RT_on_perf_task_NS] = GLM_contrast(ones([nb_mice,1]),betas_RT_on_correct_task_NS(2,:)',-1,'t');
[p_RT_on_wsls_task_NS stat_RT_on_wsls_task_NS df_RT_on_wsls_task_NS all_RT_on_wsls_task_NS] = GLM_contrast(ones([nb_mice,1]),betas_RT_on_wsls_task_NS(2,:)',-1,'t');

%corrected for task factors (categorical regressors)

[p_RT_on_perf_task_binNS stat_RT_on_perf_task_binNS df_RT_on_perf_task_binNS all_RT_on_perf_task_binNS] = GLM_contrast(ones([nb_mice,1]),betas_RT_on_correct_task_binNS(2,:)',-1,'t');%5.3275e-04 - ***
[p_RT_on_wsls_task_binNS stat_RT_on_wsls_task_binNS df_RT_on_wsls_task_binNS all_RT_on_wsls_task_binNS] = GLM_contrast(ones([nb_mice,1]),betas_RT_on_wsls_task_binNS(2,:)',-1,'t');%2.7221e-04 - ***

%effect of RT on congruent and incongruent performance%

%not corrected for task factors

[p_congruence_on_perf_in_RT_x_congruence stat_congruence_on_perf_in_RT_x_congruence df_congruence_on_perf_in_RT_x_congruence all_congruence_on_perf_in_RT_x_congruence] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct(2,:)',1,'t');
[p_RT_on_perf_in_RT_x_congruence stat_RT_on_perf_in_RT_x_congruence df_RT_on_perf_in_RT_x_congruence all_RT_on_perf_in_RT_x_congruence] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct(3,:)',-1,'t');
[p_RT_x_congruence_on_perf stat_RT_x_congruence_on_perf df_RT_x_congruence_on_perf all_RT_x_congruence_on_perf] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct(4,:)',-1,'t');%4.1993e-06 - ***

%corrected for task factors (linear regressors)

[p_congruence_on_perf_in_RT_x_congruence_task_NS stat_congruence_on_perf_in_RT_x_congruence_task_NS df_congruence_on_perf_in_RT_x_congruence_task_NS all_congruence_on_perf_in_RT_x_congruence_task_NS] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct_task_NS(2,:)',1,'t');
[p_RT_on_perf_in_RT_x_congruence_task_NS stat_RT_on_perf_in_RT_x_congruence_task_NS df_RT_on_perf_in_RT_x_congruence_task_NS all_RT_on_perf_in_RT_x_congruence_task_NS] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct_task_NS(3,:)',-1,'t');
[p_RT_x_congruence_on_perf_task_NS stat_RT_x_congruence_on_perf_task_NS df_RT_x_congruence_on_perf_task_NS all_RT_x_congruence_on_perf_task_NS] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct_task_NS(4,:)',-1,'t');

%corrected for task factors (categorical regressors)

[p_congruence_on_perf_in_RT_x_congruence_task_binNS stat_congruence_on_perf_in_RT_x_congruence_task_binNS df_congruence_on_perf_in_RT_x_congruence_task_binNS all_congruence_on_perf_in_RT_x_congruence_task_binNS] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct_task_binNS(2,:)',1,'t');
[p_RT_on_perf_in_RT_x_congruence_task_binNS stat_RT_on_perf_in_RT_x_congruence_task_binNS df_RT_on_perf_in_RT_x_congruence_task_binNS all_RT_on_perf_in_RT_x_congruence_task_binNS] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct_task_binNS(3,:)',-1,'t');
[p_RT_x_congruence_on_perf_task_binNS stat_RT_x_congruence_on_perf_task_binNS df_RT_x_congruence_on_perf_task_binNS all_RT_x_congruence_on_perf_task_binNS] = GLM_contrast(ones([nb_mice,1]),betas_congruence_RT_on_correct_task_binNS(4,:)',-1,'t');%1.1999e-05 - ***