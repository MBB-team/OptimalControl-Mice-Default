%% cleaning before starting
 
close all force
clear
clc

%% data extraction

filename = 'DECIMOTIV_wt_20220705.xlsx';
[DATA] = read_mouseData_basic(filename); % load DATA

%% basic checks

nb_mice = length(DATA.mice); % nb of mice

%Create an empty "results" struct with all relevant info about the dataset

% "ntrials" substructure contains number of trials for each mouse, in
% training and main phase

%number of trials

results.ntrials.training = NaN(nb_mice,1); % nb of trial in last training stage
results.ntrials.main = NaN(nb_mice,1); % nb of trial in main task

% "check" substructure contains various mouse-specific information :
% -the box and batch of each mouse
% -the mouse-specific mean of main behavioral measures 
% -the rates of corrective trials, for both training and main

%box and batch ids

results.check.box = NaN(nb_mice,1); % box index for each mouse
results.check.batch = NaN(nb_mice,1); % batch index for each mouse

%training behavioral data

results.check.training.perf = NaN(nb_mice,1); % mean perf for each mouse (last training stage)
results.check.training.rt = NaN(nb_mice,1); % mean RT for each mouse (last training stage)
results.check.training.plt = NaN(nb_mice,1); % mean PLT for each mouse (last training stage)

results.check.training.left_p_rate = NaN(nb_mice,1); % mean rate of left responses for each mouse (last training stage)
results.check.training.left_cue_rate = NaN(nb_mice,1); % mean rate of left cue for each mouse (last training stage)

%main task behavioral data

results.check.main.perf = NaN(nb_mice,1); % mean perf for each mouse (main task)
results.check.main.rt = NaN(nb_mice,1); % mean RT for each mouse (main task)
results.check.main.plt = NaN(nb_mice,1); % mean PLT for each mouse (main task)

results.check.main.left_p_rate = NaN(nb_mice,1); % mean rate of left responses for each mouse (main task)
results.check.main.left_cue_rate = NaN(nb_mice,1); % mean rate of left cue for each mouse (main task)

%rates of previously wrong answers

results.check.PWArate.training = NaN(nb_mice,1); % mean rate of prev. wrong answers among attempted trials (training)
results.check.PWArate.main = NaN(nb_mice,1); % mean rate of prev. wrong answers among attempted trials (main task)

%fill the "results" structure
%i.e. loop through mice :

for mouse_idx=1:nb_mice

    % get number of trials for each mouse, in both traning and main

    results.ntrials.training(mouse_idx) = length(DATA.training(mouse_idx).perf);
    results.ntrials.main(mouse_idx) = length(DATA.main(mouse_idx).perf);

    % get the box and batch for each mouse

    results.check.box(mouse_idx) = DATA.mice(mouse_idx).box; % box index
    results.check.batch(mouse_idx) = DATA.mice(mouse_idx).batch; % batch index

    %TRAINING-SPECIFIC VARIABLES%

    % training: btw-subject FXs (DVs) %

    %mean perf for each mouse
    results.check.training.perf(mouse_idx) = nanmean(DATA.training(mouse_idx).perf);
    %mean rt for each mouse
    results.check.training.rt(mouse_idx) = nanmean(DATA.training(mouse_idx).rt);
    %mean plt for each mouse
    results.check.training.plt(mouse_idx) = nanmean(DATA.training(mouse_idx).plt);
    %rate of answering left for each mouse
    results.check.training.left_p_rate(mouse_idx) = nanmean(DATA.training(mouse_idx).side);
    %rate of having the cue presented on the left for each mouse
    non_nan_cue_side_ids = find(~isnan(DATA.training(mouse_idx).side));
    results.check.training.left_cue_rate(mouse_idx) = nanmean(DATA.training(mouse_idx).cue(non_nan_cue_side_ids));

    % effective data loss due to previously wrong answers %

    wrong_trial_ids = find(DATA.training(mouse_idx).type==-1); % wrong answers
    wrong_trial_ids(wrong_trial_ids==results.ntrials.training(mouse_idx)) = []; % remove last trial
    without_previoulsy_wrong_ids = setdiff(non_nan_cue_side_ids,wrong_trial_ids+1); % attempted trials wo prev. wrong answers
    results.check.PWArate.training(mouse_idx) = 1-(length(without_previoulsy_wrong_ids)./length(non_nan_cue_side_ids)); % rate of preserved trials

    %MAIN-SPECIFIC VARIABLES%

    % main task: btw-subject FXs (DVs)
    
    %mean perf for each mouse
    results.check.main.perf(mouse_idx) = nanmean(DATA.main(mouse_idx).perf);
    %mean rt for each mouse
    results.check.main.rt(mouse_idx) = nanmean(DATA.main(mouse_idx).rt);
    %mean plt for each mouse
    results.check.main.plt(mouse_idx) = nanmean(DATA.main(mouse_idx).plt);
    %rate of answering left for each mouse
    results.check.main.left_p_rate(mouse_idx) = nanmean(DATA.main(mouse_idx).side);
    %rate of having the cue presented on the left for each mouse
    non_nan_cue_side_ids = find(~isnan(DATA.main(mouse_idx).side));
    results.check.main.left_cue_rate(mouse_idx) = nanmean(DATA.main(mouse_idx).cue(non_nan_cue_side_ids));

    % effective data loss due to previously wrong answers
    
    wrong_trial_ids = find(DATA.main(mouse_idx).type==-1); % wrong answers
    wrong_trial_ids(wrong_trial_ids==results.ntrials.main(mouse_idx)) = []; % remove last trial
    without_previoulsy_wrong_ids = setdiff(non_nan_cue_side_ids,wrong_trial_ids+1); % attempted trials wo prev. wrong answers
    results.check.PWArate.main(mouse_idx) = 1-(length(without_previoulsy_wrong_ids)./length(non_nan_cue_side_ids)); % rate of lost trials

end

nb_stage_5_trials = max(results.ntrials.training); % max nb of trials in stage 5
nb_main_task_trials = max(results.ntrials.main); % max nb of trials in main task

difficulty_levels = unique(DATA.main(1).diff);
reward_levels = unique(DATA.main(1).rew);

%% Extract all contextual and behavioral variables of interest

wait_screen = waitbar(0,'Extract all contextual and behavioral variables of interest...');

results.train_table = NaN(nb_mice,nb_stage_5_trials,15);
results.main_table = NaN(nb_mice,nb_main_task_trials,19);

results.main_table_varnames = {'perf_vec','rt_vec','response_side_vec',...
    'cue_side_vec','wsls_side_vec','perseveration_side_vec',...
    'wsls_vec','perseveration_vec','congruent_vec',...
    'corrective_vec','reward_vec','difficulty_vec',...
    'hour_vec','is_night_vec','is_shorter_than_10s_vec','is_max_diff_vec',...
    'valid_vec','prevalid_vec','plt_vec'};

results.train_table_varnames = {'perf_vec','rt_vec','response_side_vec',...
    'cue_side_vec','wsls_side_vec','perseveration_side_vec',...
    'wsls_vec','perseveration_vec','congruent_vec',...
    'corrective_vec','hour_vec','is_night_vec',...
    'is_shorter_than_10s_vec','valid_vec','prevalid_vec'};

for mouse_idx=1:nb_mice % loop through mice

    %update waiting screen
    waitbar(mouse_idx/nb_mice,wait_screen)
    
    %----------------%
    %TRAINING%
    %----------------%

    nb_training_trials_for_mouse = results.ntrials.training(mouse_idx);
    
    % training: response sides specified by wsls, perseveration and cue (-1 or 1)
    [wsls_side_vec,perseveration_side_vec,cue_side_vec,corrective_vec] = return_default_sides(DATA.training(mouse_idx).side,DATA.training(mouse_idx).cue,DATA.training(mouse_idx).type);

    %actual sides picked by the mouse (1=left, -1=right)
    response_side_vec = 2*DATA.training(mouse_idx).side-1;

    %valid trials
    valid_ids = union(find(DATA.training(mouse_idx).type==1),find(DATA.training(mouse_idx).type==-1));
    valid_vec = zeros(nb_training_trials_for_mouse,1);
    valid_vec(valid_ids)=1;

    %previously valid trials

    prevalid_ids = valid_ids;
    prevalid_ids(prevalid_ids==nb_training_trials_for_mouse) = [];
    prevalid_ids = prevalid_ids+1;
    prevalid_vec = zeros(nb_training_trials_for_mouse,1);
    prevalid_vec(prevalid_ids)=1;    

    %wsls-following trials
    wsls_ids = find(response_side_vec==wsls_side_vec);
    nonwsls_ids = find(response_side_vec==-wsls_side_vec);
    wsls_vec = NaN(nb_training_trials_for_mouse,1);
    wsls_vec(intersect(wsls_ids,valid_ids)) = 1;
    wsls_vec(intersect(nonwsls_ids,valid_ids)) = 0;

    %perseveration-following trials
    perseveration_ids = find(response_side_vec==perseveration_side_vec);
    nonperseveration_ids = find(response_side_vec==-perseveration_side_vec);
    perseveration_vec = NaN(nb_training_trials_for_mouse,1);
    perseveration_vec(intersect(perseveration_ids,valid_ids)) = 1;
    perseveration_vec(intersect(nonperseveration_ids,valid_ids)) = 0;

    %congruent trials
    congruent_ids = find(wsls_side_vec==cue_side_vec);
    incongruent_ids = find(wsls_side_vec==-cue_side_vec);
    congruent_vec = NaN(nb_training_trials_for_mouse,1);
    congruent_vec(congruent_ids) = 1;
    congruent_vec(incongruent_ids) = 0;

    %reward levels
    %reward_level_vec = DATA.training(mouse_idx).rew;
    %difficulty levels
    %difficulty_level_vec = DATA.training(mouse_idx).diff;

    %perf per trials
    perf_vec = NaN(nb_training_trials_for_mouse,1);

    correct_ids = find(DATA.training(mouse_idx).type==1);
    wrong_ids = find(DATA.training(mouse_idx).type==-1);
    no_answer_ids = find(DATA.training(mouse_idx).type==0);
    no_retrieved_ids = find(DATA.training(mouse_idx).type==-2);
    aborted_ids = find(DATA.training(mouse_idx).type==-3);

    perf_vec(wrong_ids) = 0;
    perf_vec(correct_ids) = 1;

    %rt per trials
    rt_vec = DATA.training(mouse_idx).rt;

    %hour per trials
    %hour_vec = DATA.training(mouse_idx).hour;

    %night per trials
    %is_night_ids = find(DATA.training(mouse_idx).hour<=8 | DATA.training(mouse_idx).hour>=20);
    %is_night_vec = zeros(nb_training_trials_for_mouse,1);
    %is_night_vec(is_night_ids) = 1;

    %short (<10s) rt per trials
    is_shorter_than_10s_ids = find(DATA.training(mouse_idx).rt<=10);
    is_shorter_than_10s_vec = zeros(nb_training_trials_for_mouse,1);
    is_shorter_than_10s_vec(is_shorter_than_10s_ids) = 1;

    %{
    disp(size(valid_vec))
    disp(size(wsls_vec))
    disp(size(perseveration_vec))
    disp(size(congruent_vec))
    disp(size(corrective_vec))
    disp(size(response_side_vec))
    disp(size(cue_side_vec))
    disp(size(wsls_side_vec))
    disp(size(perseveration_side_vec))
    %disp(size(reward_level_vec))
    %disp(size(difficulty_level_vec))
    disp(size(perf_vec))
    disp(size(rt_vec))
    disp(size(hour_vec))
    disp(size(is_night_vec))
    disp(size(is_shorter_than_10s_vec))
    disp('---------------')
    %}

    %fill train table%

    %rows relative to response sides and rt

    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,1) = perf_vec;
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,2) = rt_vec;

    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,3) = response_side_vec;
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,4) = cue_side_vec;
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,5) = wsls_side_vec;
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,6) = perseveration_side_vec;

    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,7) = wsls_vec;
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,8) = perseveration_vec;
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,9) = congruent_vec;

    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,10) = corrective_vec;

    %rows relative to task factors

    %results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,11) = reward_level_vec;
    %results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,12) = difficulty_level_vec;

    %rows relative to potential restrictions

    %results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,11) = hour_vec;
    %results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,12) = is_night_vec;
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,13) = is_shorter_than_10s_vec;
    
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,14) = valid_vec;
    results.train_table(mouse_idx,(nb_stage_5_trials-nb_training_trials_for_mouse+1):nb_stage_5_trials,15) = prevalid_vec;

    %----------------%
    %MAIN TASK%
    %----------------%

    nb_main_trials_for_mouse = results.ntrials.main(mouse_idx);
    
    % main task: response sides specified by wsls, perseveration and cue
    [wsls_side_vec,perseveration_side_vec,cue_side_vec,corrective_vec] = return_default_sides(DATA.main(mouse_idx).side,DATA.main(mouse_idx).cue,DATA.main(mouse_idx).type);
    
    %actual sides picked by the mouse
    response_side_vec = 2*DATA.main(mouse_idx).side-1;

    %valid trials
    valid_ids = union(find(DATA.main(mouse_idx).type==1),find(DATA.main(mouse_idx).type==-1));
    valid_vec = zeros(nb_main_trials_for_mouse,1);
    valid_vec(valid_ids)=1;

    %previously valid trials

    prevalid_ids = valid_ids;
    prevalid_ids(prevalid_ids==nb_main_trials_for_mouse) = [];
    prevalid_ids = prevalid_ids+1;
    prevalid_vec = zeros(nb_main_trials_for_mouse,1);
    prevalid_vec(prevalid_ids)=1;    

    %wsls-following trials
    wsls_ids = find(response_side_vec==wsls_side_vec);
    nonwsls_ids = find(response_side_vec==-wsls_side_vec);
    wsls_vec = NaN(nb_main_trials_for_mouse,1);
    wsls_vec(intersect(wsls_ids,valid_ids)) = 1;
    wsls_vec(intersect(nonwsls_ids,valid_ids)) = 0;

    %perseveration_following trials
    perseveration_ids = find(response_side_vec==perseveration_side_vec);
    nonperseveration_ids = find(response_side_vec==-perseveration_side_vec);
    perseveration_vec = NaN(nb_main_trials_for_mouse,1);
    perseveration_vec(intersect(perseveration_ids,valid_ids)) = 1;
    perseveration_vec(intersect(nonperseveration_ids,valid_ids)) = 0;

    %congruent trials
    congruent_ids = find(wsls_side_vec==cue_side_vec);
    incongruent_ids = find(wsls_side_vec==-cue_side_vec);
    congruent_vec = NaN(nb_main_trials_for_mouse,1);
    congruent_vec(congruent_ids) = 1;
    congruent_vec(incongruent_ids) = 0;

    %reward levels
    reward_level_vec = DATA.main(mouse_idx).rew;
    %difficulty levels
    difficulty_level_vec = floor(DATA.main(mouse_idx).diff);

    %perf per trials
    perf_vec = NaN(nb_main_trials_for_mouse,1);

    correct_ids = find(DATA.main(mouse_idx).type==1);
    wrong_ids = find(DATA.main(mouse_idx).type==-1);
    no_answer_ids = find(DATA.main(mouse_idx).type==0);
    no_retrieved_ids = find(DATA.main(mouse_idx).type==-2);
    aborted_ids = find(DATA.main(mouse_idx).type==-3);

    perf_vec(wrong_ids) = 0;
    perf_vec(correct_ids) = 1;

    %rt per trials
    rt_vec = DATA.main(mouse_idx).rt;

    %plt per trials
    plt_vec = DATA.main(mouse_idx).plt;

    %hour per trials
    hour_vec = DATA.main(mouse_idx).hour;

    %night per trials
    is_night_ids = find(DATA.main(mouse_idx).hour<=8 | DATA.main(mouse_idx).hour>=20);
    is_night_vec = zeros(nb_main_trials_for_mouse,1);
    is_night_vec(is_night_ids) = 1;

    %short (<10s) rt per trials
    is_shorter_than_10s_ids = find(DATA.main(mouse_idx).rt<=10);
    is_shorter_than_10s_vec = zeros(nb_main_trials_for_mouse,1);
    is_shorter_than_10s_vec(is_shorter_than_10s_ids) = 1;

    %max dificulty trials
    is_max_diff_vec = zeros(nb_main_trials_for_mouse,1);
    is_max_diff_ids = find(difficulty_level_vec==floor(max(difficulty_levels)));
    is_max_diff_vec(is_max_diff_ids) = 1;

    %fill test table%

    %rows relative to response sides and rt

    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,1) = perf_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,2) = rt_vec;

    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,3) = response_side_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,4) = cue_side_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,5) = wsls_side_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,6) = perseveration_side_vec;

    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,7) = wsls_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,8) = perseveration_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,9) = congruent_vec;

    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,10) = corrective_vec;

    %rows relative to task factors

    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,11) = reward_level_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,12) = difficulty_level_vec;

    %rows relative to potential restrictions

    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,13) = hour_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,14) = is_night_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,15) = is_shorter_than_10s_vec;
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,16) = is_max_diff_vec;

    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,17) = valid_vec;  
    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,18) = prevalid_vec;

    results.main_table(mouse_idx,1:nb_main_trials_for_mouse,19) = plt_vec;

end

close(wait_screen);

%save results structure

save_filename = 'data/preprocessing/preprocessed_data.mat';
save(save_filename,'results');

disp('preprocessed data structure saved.')
