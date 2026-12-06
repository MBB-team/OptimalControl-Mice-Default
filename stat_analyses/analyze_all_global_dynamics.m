%% cleaning before starting
 
close all force
clear
clc

all_data_struct_filename = strcat('data/preprocessing/filtered','_valid_prevalid_nonambiguous','_preprocessed_data.mat');
all_data_struct = open(all_data_struct_filename);
all_data_struct = all_data_struct.masked_data_struct;

%corrective trials = all_data_struct(mouse_idx,:,10); 
% i.e. the trials that are preceded by an incorrect one are marked with a 1
% and the trials preced by a correct one are marked with a 0
%there are only these two alternative, since we focus on prevalid trials

%win-stay : corrective_vec = 0 and wsls_vec = 1
%lose-shift : corrective_vec = 1 and wsls_vec = 1

noncorrective_data_struct_filename = strcat('data/preprocessing/filtered','_valid_prevalid_noncorrective_nonambiguous','_preprocessed_data.mat');
noncorrective_data_struct = open(noncorrective_data_struct_filename);
noncorrective_data_struct = noncorrective_data_struct.masked_data_struct;

corrective_data_struct_filename = strcat('data/preprocessing/filtered','_valid_prevalid_corrective_nonambiguous','_preprocessed_data.mat');
corrective_data_struct = open(corrective_data_struct_filename);
corrective_data_struct = corrective_data_struct.masked_data_struct;

perf_row_idx = 1;
nb_mice = length(all_data_struct.ntrials.main);
nb_stage_5_trials = max(all_data_struct.ntrials.training); % max nb of trials in stage 5
nb_main_task_trials = max(all_data_struct.ntrials.main); % max nb of trials in main task

train_start_ids_per_mouse = nb_stage_5_trials-all_data_struct.ntrials.training;
main_stop_ids_per_mouse = nb_stage_5_trials+all_data_struct.ntrials.main;

all_wsls_rate_in_main_per_mouse = NaN(nb_mice,1);
all_perf_rate_in_main_per_mouse = NaN(nb_mice,1);
all_stay_rate_in_main_per_mouse = NaN(nb_mice,1);

noncorrective_ws_rate_in_main_per_mouse = NaN(nb_mice,1);
noncorrective_perf_rate_in_main_per_mouse = NaN(nb_mice,1);

corrective_ls_rate_in_main_per_mouse = NaN(nb_mice,1);
corrective_perf_rate_in_main_per_mouse = NaN(nb_mice,1);

all_wsls_rate_in_train_per_mouse = NaN(nb_mice,1);
all_perf_rate_in_train_per_mouse = NaN(nb_mice,1);
all_stay_rate_in_train_per_mouse = NaN(nb_mice,1);

noncorrective_ws_rate_in_train_per_mouse = NaN(nb_mice,1);
noncorrective_perf_rate_in_train_per_mouse = NaN(nb_mice,1);

corrective_ls_rate_in_train_per_mouse = NaN(nb_mice,1);
corrective_perf_rate_in_train_per_mouse = NaN(nb_mice,1);

%step 1 : Reshape training and main task data table in suitable form for the following analysis%

all_performance_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);
all_ws_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);
all_ls_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);
all_wsls_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);
all_stay_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);

noncorrective_performance_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);
noncorrective_ws_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);

corrective_performance_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);
corrective_ls_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);

for mouse_idx=1:nb_mice%loop through mice

    %number of trials in main and train for mouse

    nb_main_trials_for_mouse = all_data_struct.ntrials.main(mouse_idx);
    nb_train_trials_for_mouse = all_data_struct.ntrials.training(mouse_idx);

    %ALL TRIALS

    %performance and wsls rate vec in main and train for mouse

    all_perf_vec_for_mouse_in_main = all_data_struct.main_table(mouse_idx,:,perf_row_idx);
    all_perf_vec_for_mouse_in_train = all_data_struct.train_table(mouse_idx,:,perf_row_idx);

    all_wsls_vec_for_mouse_in_main = all_data_struct.main_table(mouse_idx,:,7);
    all_wsls_vec_for_mouse_in_train = all_data_struct.train_table(mouse_idx,:,7);

    all_stay_vec_for_mouse_in_main = all_data_struct.main_table(mouse_idx,:,8);
    all_stay_vec_for_mouse_in_train = all_data_struct.train_table(mouse_idx,:,8);    

    %filter masks in main and train for mouse - NaN-pad according to exclusion criteria

    all_mask_vec_for_mouse_in_main = all_data_struct.main_table(mouse_idx,:,20);
    all_nan_ids_in_main = find(all_mask_vec_for_mouse_in_main==0);

    all_perf_vec_for_mouse_in_main(all_nan_ids_in_main) = NaN;
    all_wsls_vec_for_mouse_in_main(all_nan_ids_in_main) = NaN;
    all_stay_vec_for_mouse_in_main(all_nan_ids_in_main) = NaN;

    all_mask_vec_for_mouse_in_train = all_data_struct.train_table(mouse_idx,:,16);
    all_nan_ids_in_train = find(all_mask_vec_for_mouse_in_train==0);

    all_perf_vec_for_mouse_in_train(all_nan_ids_in_train) = NaN;
    all_wsls_vec_for_mouse_in_train(all_nan_ids_in_train) = NaN;
    all_stay_vec_for_mouse_in_train(all_nan_ids_in_train) = NaN;

    %compute mean wsls rate for statistical test later

    all_wsls_rate_in_main_per_mouse(mouse_idx) = nanmean(all_wsls_vec_for_mouse_in_main);
    all_perf_rate_in_main_per_mouse(mouse_idx) = nanmean(all_perf_vec_for_mouse_in_main);
    all_stay_rate_in_main_per_mouse(mouse_idx) = nanmean(all_stay_vec_for_mouse_in_main);

    all_wsls_rate_in_train_per_mouse(mouse_idx) = nanmean(all_wsls_vec_for_mouse_in_train);
    all_perf_rate_in_train_per_mouse(mouse_idx) = nanmean(all_perf_vec_for_mouse_in_train);
    all_stay_rate_in_train_per_mouse(mouse_idx) = nanmean(all_stay_vec_for_mouse_in_train);

    %fill out the big matrices

    all_performance_mtx(1:nb_stage_5_trials,mouse_idx) = all_perf_vec_for_mouse_in_train;
    all_performance_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = all_perf_vec_for_mouse_in_main;

    all_wsls_mtx(1:nb_stage_5_trials,mouse_idx) = all_wsls_vec_for_mouse_in_train;
    all_wsls_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = all_wsls_vec_for_mouse_in_main;

    all_ws_vec_for_mouse_in_main = NaN(length(all_wsls_vec_for_mouse_in_main),1);
    all_ls_vec_for_mouse_in_main = NaN(length(all_wsls_vec_for_mouse_in_main),1);
    all_ws_vec_for_mouse_in_train = NaN(length(all_wsls_vec_for_mouse_in_train),1);
    all_ls_vec_for_mouse_in_train = NaN(length(all_wsls_vec_for_mouse_in_train),1);

    prewrong_ids_for_mouse_in_main = find(all_data_struct.main_table(mouse_idx,:,10)==1);
    precorrect_ids_for_mouse_in_main = find(all_data_struct.main_table(mouse_idx,:,10)==0);
    prewrong_ids_for_mouse_in_train = find(all_data_struct.train_table(mouse_idx,:,10)==1);
    precorrect_ids_for_mouse_in_train = find(all_data_struct.train_table(mouse_idx,:,10)==0);
    
    all_ws_vec_for_mouse_in_main(precorrect_ids_for_mouse_in_main)=all_wsls_vec_for_mouse_in_main(precorrect_ids_for_mouse_in_main);
    all_ls_vec_for_mouse_in_main(prewrong_ids_for_mouse_in_main)=all_wsls_vec_for_mouse_in_main(prewrong_ids_for_mouse_in_main);
    all_ws_vec_for_mouse_in_train(precorrect_ids_for_mouse_in_train)=all_wsls_vec_for_mouse_in_train(precorrect_ids_for_mouse_in_train);
    all_ls_vec_for_mouse_in_train(prewrong_ids_for_mouse_in_train)=all_wsls_vec_for_mouse_in_train(prewrong_ids_for_mouse_in_train);

    all_ws_mtx(1:nb_stage_5_trials,mouse_idx) = all_ws_vec_for_mouse_in_train;
    all_ws_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = all_ws_vec_for_mouse_in_main;    

    all_ls_mtx(1:nb_stage_5_trials,mouse_idx) = all_ls_vec_for_mouse_in_train;
    all_ls_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = all_ls_vec_for_mouse_in_main;   

    all_stay_mtx(1:nb_stage_5_trials,mouse_idx) = all_stay_vec_for_mouse_in_train;
    all_stay_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = all_stay_vec_for_mouse_in_main;    

    %NONCORRECTIVE TRIALS

    %performance and WS rate vec in main and train for mouse

    noncorrective_perf_vec_for_mouse_in_main = noncorrective_data_struct.main_table(mouse_idx,:,perf_row_idx);
    noncorrective_perf_vec_for_mouse_in_train = noncorrective_data_struct.train_table(mouse_idx,:,perf_row_idx);

    noncorrective_ws_vec_for_mouse_in_main = noncorrective_data_struct.main_table(mouse_idx,:,7);
    noncorrective_ws_vec_for_mouse_in_train = noncorrective_data_struct.train_table(mouse_idx,:,7);

    %filter masks in main and train for mouse - NaN-pad according to exclusion criteria

    noncorrective_mask_vec_for_mouse_in_main = noncorrective_data_struct.main_table(mouse_idx,:,20);
    noncorrective_nan_ids_in_main = find(noncorrective_mask_vec_for_mouse_in_main==0);

    noncorrective_perf_vec_for_mouse_in_main(noncorrective_nan_ids_in_main) = NaN;
    noncorrective_ws_vec_for_mouse_in_main(noncorrective_nan_ids_in_main) = NaN;

    noncorrective_mask_vec_for_mouse_in_train = noncorrective_data_struct.train_table(mouse_idx,:,16);
    noncorrective_nan_ids_in_train = find(noncorrective_mask_vec_for_mouse_in_train==0);

    noncorrective_perf_vec_for_mouse_in_train(noncorrective_nan_ids_in_train) = NaN;
    noncorrective_ws_vec_for_mouse_in_train(noncorrective_nan_ids_in_train) = NaN;  

    %compute mean WS rate for statistical test later

    noncorrective_ws_rate_in_main_per_mouse(mouse_idx) = nanmean(noncorrective_ws_vec_for_mouse_in_main);
    noncorrective_perf_rate_in_main_per_mouse(mouse_idx) = nanmean(noncorrective_perf_vec_for_mouse_in_main);

    noncorrective_ws_rate_in_train_per_mouse(mouse_idx) = nanmean(noncorrective_ws_vec_for_mouse_in_train);
    noncorrective_perf_rate_in_train_per_mouse(mouse_idx) = nanmean(noncorrective_perf_vec_for_mouse_in_train);

    %fill out the big matrices

    noncorrective_performance_mtx(1:nb_stage_5_trials,mouse_idx) = noncorrective_perf_vec_for_mouse_in_train;
    noncorrective_performance_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = noncorrective_perf_vec_for_mouse_in_main;

    noncorrective_ws_mtx(1:nb_stage_5_trials,mouse_idx) = noncorrective_ws_vec_for_mouse_in_train;
    noncorrective_ws_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = noncorrective_ws_vec_for_mouse_in_main;

    %CORRECTIVE TRIALS

    %performance and LS rate vec in main and train for mouse

    corrective_perf_vec_for_mouse_in_main = corrective_data_struct.main_table(mouse_idx,:,perf_row_idx);
    corrective_perf_vec_for_mouse_in_train = corrective_data_struct.train_table(mouse_idx,:,perf_row_idx);

    corrective_ls_vec_for_mouse_in_main = corrective_data_struct.main_table(mouse_idx,:,7);
    corrective_ls_vec_for_mouse_in_train = corrective_data_struct.train_table(mouse_idx,:,7);   

    %filter masks in main and train for mouse - NaN-pad according to exclusion criteria

    corrective_mask_vec_for_mouse_in_main = corrective_data_struct.main_table(mouse_idx,:,20);
    corrective_nan_ids_in_main = find(corrective_mask_vec_for_mouse_in_main==0);

    corrective_perf_vec_for_mouse_in_main(corrective_nan_ids_in_main) = NaN;
    corrective_ls_vec_for_mouse_in_main(corrective_nan_ids_in_main) = NaN;

    corrective_mask_vec_for_mouse_in_train = corrective_data_struct.train_table(mouse_idx,:,16);
    corrective_nan_ids_in_train = find(corrective_mask_vec_for_mouse_in_train==0);

    corrective_perf_vec_for_mouse_in_train(corrective_nan_ids_in_train) = NaN;
    corrective_ls_vec_for_mouse_in_train(corrective_nan_ids_in_train) = NaN;      

    %compute mean LS rate for statistical test later

    corrective_ls_rate_in_main_per_mouse(mouse_idx) = nanmean(corrective_ls_vec_for_mouse_in_main);
    corrective_perf_rate_in_main_per_mouse(mouse_idx) = nanmean(corrective_perf_vec_for_mouse_in_main);

    corrective_ls_rate_in_train_per_mouse(mouse_idx) = nanmean(corrective_ls_vec_for_mouse_in_train);
    corrective_perf_rate_in_train_per_mouse(mouse_idx) = nanmean(corrective_perf_vec_for_mouse_in_train);

    %fill out the big matrices

    corrective_performance_mtx(1:nb_stage_5_trials,mouse_idx) = corrective_perf_vec_for_mouse_in_train;
    corrective_performance_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = corrective_perf_vec_for_mouse_in_main;

    corrective_ls_mtx(1:nb_stage_5_trials,mouse_idx) = corrective_ls_vec_for_mouse_in_train;
    corrective_ls_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = corrective_ls_vec_for_mouse_in_main;  

end

%step 2 : Compute rates per time bin%

nb_trials_per_bin = 200;
nb_bins = ceil((nb_stage_5_trials+nb_main_task_trials)/nb_trials_per_bin);
main_start_bin = ceil(nb_stage_5_trials/nb_trials_per_bin);

all_performance_per_bin_mtx = NaN(nb_bins,nb_mice);
all_ws_per_bin_mtx = NaN(nb_bins,nb_mice);
all_ls_per_bin_mtx = NaN(nb_bins,nb_mice);
all_wsls_per_bin_mtx = NaN(nb_bins,nb_mice);
all_stay_per_bin_mtx = NaN(nb_bins,nb_mice);

noncorrective_performance_per_bin_mtx = NaN(nb_bins,nb_mice);
noncorrective_ws_per_bin_mtx = NaN(nb_bins,nb_mice);

corrective_performance_per_bin_mtx = NaN(nb_bins,nb_mice);
corrective_ls_per_bin_mtx = NaN(nb_bins,nb_mice);

all_nb_mice_per_bin = NaN(nb_bins,1);
noncorrective_nb_mice_per_bin = NaN(nb_bins,1);
corrective_nb_mice_per_bin = NaN(nb_bins,1);

wait_screen = waitbar(0,'Global performance / wsls rate through the task...');

for bin_idx = 1:nb_bins

    %update waiting screen
    waitbar(bin_idx/nb_bins,wait_screen)

    min_trial_idx_for_bin = (bin_idx-1)*nb_trials_per_bin+1;%minimal trial index to belong to this bin
    max_trial_idx_for_bin = min(nb_stage_5_trials+nb_main_task_trials,(bin_idx)*nb_trials_per_bin);%maximal trial index to belong to this bin

    disp([min_trial_idx_for_bin max_trial_idx_for_bin])

    %ALL TRIALS

    all_nb_mice_for_bin = 0;%initiate the counter of mice that have data for this bin

    for mouse_idx=1:nb_mice%loop through mice

        all_correct_rate = nanmean(all_performance_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%correct rate for bin and mouse
        all_wsls_rate = nanmean(all_wsls_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%wsls rate for bin and mouse

        all_ws_rate = nanmean(all_ws_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%wsls rate for bin and mouse
        all_ls_rate = nanmean(all_ls_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%wsls rate for bin and mouse

        all_stay_rate = nanmean(all_stay_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%stay rate for bin and mouse

        all_performance_per_bin_mtx(bin_idx,mouse_idx) = all_correct_rate;
        all_wsls_per_bin_mtx(bin_idx,mouse_idx) = all_wsls_rate;

        all_ws_per_bin_mtx(bin_idx,mouse_idx) = all_ws_rate;
        all_ls_per_bin_mtx(bin_idx,mouse_idx) = all_ls_rate;

        all_stay_per_bin_mtx(bin_idx,mouse_idx) = all_stay_rate;

        bin_past_mouse_training_start = max_trial_idx_for_bin >= train_start_ids_per_mouse(mouse_idx);%does the mouse already started training in this bin ?
        bin_before_mouse_main_stop = min_trial_idx_for_bin <= main_stop_ids_per_mouse(mouse_idx);%is the mouse still doing the main task in this bin ?
        
        all_nb_mice_for_bin = all_nb_mice_for_bin+(bin_past_mouse_training_start && bin_before_mouse_main_stop);%if both conditions are positive, add 1 to the mice counter for bin

    end

    all_nb_mice_per_bin(bin_idx) = all_nb_mice_for_bin;

    %NONCORRECTIVE TRIALS

    noncorrective_nb_mice_for_bin = 0;%initiate the counter of mice that have data for this bin

    for mouse_idx=1:nb_mice%loop through mice

        noncorrective_correct_rate = nanmean(noncorrective_performance_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%correct rate for bin and mouse
        noncorrective_ws_rate = nanmean(noncorrective_ws_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%WS rate for bin and mouse

        noncorrective_performance_per_bin_mtx(bin_idx,mouse_idx) = noncorrective_correct_rate;
        noncorrective_ws_per_bin_mtx(bin_idx,mouse_idx) = noncorrective_ws_rate;

        bin_past_mouse_training_start = max_trial_idx_for_bin >= train_start_ids_per_mouse(mouse_idx);%does the mouse already started training in this bin ?
        bin_before_mouse_main_stop = min_trial_idx_for_bin <= main_stop_ids_per_mouse(mouse_idx);%is the mouse still doing the main task in this bin ?
        
        noncorrective_nb_mice_for_bin = noncorrective_nb_mice_for_bin+(bin_past_mouse_training_start && bin_before_mouse_main_stop);%if both conditions are positive, add 1 to the mice counter for bin

    end

    noncorrective_nb_mice_per_bin(bin_idx) = noncorrective_nb_mice_for_bin;

    %CORRECTIVE TRIALS

    corrective_nb_mice_for_bin = 0;%initiate the counter of mice that have data for this bin

    for mouse_idx=1:nb_mice%loop through mice

        corrective_correct_rate = nanmean(corrective_performance_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%correct rate for bin and mouse
        corrective_ls_rate = nanmean(corrective_ls_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%LS rate for bin and mouse

        corrective_performance_per_bin_mtx(bin_idx,mouse_idx) = corrective_correct_rate;
        corrective_ls_per_bin_mtx(bin_idx,mouse_idx) = corrective_ls_rate;

        bin_past_mouse_training_start = max_trial_idx_for_bin >= train_start_ids_per_mouse(mouse_idx);%does the mouse already started training in this bin ?
        bin_before_mouse_main_stop = min_trial_idx_for_bin <= main_stop_ids_per_mouse(mouse_idx);%is the mouse still doing the main task in this bin ?
        
        corrective_nb_mice_for_bin = corrective_nb_mice_for_bin+(bin_past_mouse_training_start && bin_before_mouse_main_stop);%if both conditions are positive, add 1 to the mice counter for bin

    end

    corrective_nb_mice_per_bin(bin_idx) = corrective_nb_mice_for_bin;

end

close(wait_screen)

all_fraction_mice_per_bin = all_nb_mice_per_bin/nb_mice;
noncorrective_fraction_mice_per_bin = noncorrective_nb_mice_per_bin/nb_mice;
corrective_fraction_mice_per_bin = corrective_nb_mice_per_bin/nb_mice;

%% Group-Average data

%ALL TRIALS

mean_all_correct_rate_vec = squeeze(nanmean(all_performance_per_bin_mtx,2));
std_all_correct_rate_vec = squeeze(nanstd(all_performance_per_bin_mtx,1,2));

mean_all_wsls_rate_vec = squeeze(nanmean(all_wsls_per_bin_mtx,2));
std_all_wsls_rate_vec = squeeze(nanstd(all_wsls_per_bin_mtx,1,2));

mean_all_ws_rate_vec = squeeze(nanmean(all_ws_per_bin_mtx,2));
std_all_ws_rate_vec = squeeze(nanstd(all_ws_per_bin_mtx,1,2));

mean_all_ls_rate_vec = squeeze(nanmean(all_ls_per_bin_mtx,2));
std_all_ls_rate_vec = squeeze(nanstd(all_ls_per_bin_mtx,1,2));

mean_all_stay_rate_vec = squeeze(nanmean(all_stay_per_bin_mtx,2));
std_all_stay_rate_vec = squeeze(nanstd(all_stay_per_bin_mtx,1,2));

%NONCORRECTIVE TRIALS

mean_noncorrective_correct_rate_vec = squeeze(nanmean(noncorrective_performance_per_bin_mtx,2));
std_noncorrective_correct_rate_vec = squeeze(nanstd(noncorrective_performance_per_bin_mtx,1,2));

mean_noncorrective_ws_rate_vec = squeeze(nanmean(noncorrective_ws_per_bin_mtx,2));
std_noncorrective_ws_rate_vec = squeeze(nanstd(noncorrective_ws_per_bin_mtx,1,2));

%CORRECTIVE TRIALS

mean_corrective_correct_rate_vec = squeeze(nanmean(corrective_performance_per_bin_mtx,2));
std_corrective_correct_rate_vec = squeeze(nanstd(corrective_performance_per_bin_mtx,1,2));

mean_corrective_ls_rate_vec = squeeze(nanmean(corrective_ls_per_bin_mtx,2));
std_corrective_ls_rate_vec = squeeze(nanstd(corrective_ls_per_bin_mtx,1,2));

%% Compute lower and upper confidence bounds

confidence_factor = 1;

%ALL TRIALS

upper_bound_all_correct_rate_vec = mean_all_correct_rate_vec;
lower_bound_all_correct_rate_vec = mean_all_correct_rate_vec;

upper_bound_all_wsls_rate_vec = mean_all_wsls_rate_vec;
lower_bound_all_wsls_rate_vec = mean_all_wsls_rate_vec;

upper_bound_all_ws_rate_vec = mean_all_ws_rate_vec;
lower_bound_all_ws_rate_vec = mean_all_ws_rate_vec;

upper_bound_all_ls_rate_vec = mean_all_ls_rate_vec;
lower_bound_all_ls_rate_vec = mean_all_ls_rate_vec;

upper_bound_all_stay_rate_vec = mean_all_stay_rate_vec;
lower_bound_all_stay_rate_vec = mean_all_stay_rate_vec;

%NONCORRECTIVE TRIALS

upper_bound_noncorrective_correct_rate_vec = mean_noncorrective_correct_rate_vec;
lower_bound_noncorrective_correct_rate_vec = mean_noncorrective_correct_rate_vec;

upper_bound_noncorrective_ws_rate_vec = mean_noncorrective_ws_rate_vec;
lower_bound_noncorrective_ws_rate_vec = mean_noncorrective_ws_rate_vec;

%CORRECTIVE TRIALS

upper_bound_corrective_correct_rate_vec = mean_corrective_correct_rate_vec;
lower_bound_corrective_correct_rate_vec = mean_corrective_correct_rate_vec;

upper_bound_corrective_ls_rate_vec = mean_corrective_ls_rate_vec;
lower_bound_corrective_ls_rate_vec = mean_corrective_ls_rate_vec;

for bin_idx = 1:nb_bins

    %ALL TRIALS

    %number of mice

    all_nb_mice_for_bin = all_nb_mice_per_bin(bin_idx);

    %correct rate

    mean_all_correct_rate_for_bin = mean_all_correct_rate_vec(bin_idx);
    std_all_correct_rate_for_bin = std_all_correct_rate_vec(bin_idx);

    %wsls rate

    mean_all_wsls_rate_for_bin = mean_all_wsls_rate_vec(bin_idx);
    std_all_wsls_rate_for_bin = std_all_wsls_rate_vec(bin_idx);

    mean_all_ws_rate_for_bin = mean_all_ws_rate_vec(bin_idx);
    std_all_ws_rate_for_bin = std_all_ws_rate_vec(bin_idx);

    mean_all_ls_rate_for_bin = mean_all_ls_rate_vec(bin_idx);
    std_all_ls_rate_for_bin = std_all_ls_rate_vec(bin_idx);

    mean_all_stay_rate_for_bin = mean_all_stay_rate_vec(bin_idx);
    std_all_stay_rate_for_bin = std_all_stay_rate_vec(bin_idx);

    if all_nb_mice_for_bin > 0%if there are mice in this bin, we can actually compute a standard error

       lower_bound_all_correct_rate_vec(bin_idx) = mean_all_correct_rate_for_bin-confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_correct_rate_for_bin;
       upper_bound_all_correct_rate_vec(bin_idx) = mean_all_correct_rate_for_bin+confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_correct_rate_for_bin;

       lower_bound_all_wsls_rate_vec(bin_idx) = mean_all_wsls_rate_for_bin-confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_wsls_rate_for_bin;
       upper_bound_all_wsls_rate_vec(bin_idx) = mean_all_wsls_rate_for_bin+confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_wsls_rate_for_bin;

       lower_bound_all_ws_rate_vec(bin_idx) = mean_all_ws_rate_for_bin-confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_ws_rate_for_bin;
       upper_bound_all_ws_rate_vec(bin_idx) = mean_all_ws_rate_for_bin+confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_ws_rate_for_bin;

       lower_bound_all_ls_rate_vec(bin_idx) = mean_all_ls_rate_for_bin-confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_ls_rate_for_bin;
       upper_bound_all_ls_rate_vec(bin_idx) = mean_all_ls_rate_for_bin+confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_ls_rate_for_bin;

       lower_bound_all_stay_rate_vec(bin_idx) = mean_all_stay_rate_for_bin-confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_stay_rate_for_bin;
       upper_bound_all_stay_rate_vec(bin_idx) = mean_all_stay_rate_for_bin+confidence_factor/sqrt(all_nb_mice_for_bin)*std_all_stay_rate_for_bin;

    end

    %NONCORRECTIVE TRIALS

    %number of mice

    noncorrective_nb_mice_for_bin = noncorrective_nb_mice_per_bin(bin_idx);

    %correct rate

    mean_noncorrective_correct_rate_for_bin = mean_noncorrective_correct_rate_vec(bin_idx);
    std_noncorrective_correct_rate_for_bin = std_noncorrective_correct_rate_vec(bin_idx);

    %WS rate

    mean_noncorrective_ws_rate_for_bin = mean_noncorrective_ws_rate_vec(bin_idx);
    std_noncorrective_ws_rate_for_bin = std_noncorrective_ws_rate_vec(bin_idx);

    if noncorrective_nb_mice_for_bin > 0%if there are mice in this bin, we can actually compute a standard error

       lower_bound_noncorrective_correct_rate_vec(bin_idx) = mean_noncorrective_correct_rate_for_bin-confidence_factor/sqrt(noncorrective_nb_mice_for_bin)*std_noncorrective_correct_rate_for_bin;
       upper_bound_noncorrective_correct_rate_vec(bin_idx) = mean_noncorrective_correct_rate_for_bin+confidence_factor/sqrt(noncorrective_nb_mice_for_bin)*std_noncorrective_correct_rate_for_bin;

       lower_bound_noncorrective_ws_rate_vec(bin_idx) = mean_noncorrective_ws_rate_for_bin-confidence_factor/sqrt(noncorrective_nb_mice_for_bin)*std_noncorrective_ws_rate_for_bin;
       upper_bound_noncorrective_ws_rate_vec(bin_idx) = mean_noncorrective_ws_rate_for_bin+confidence_factor/sqrt(noncorrective_nb_mice_for_bin)*std_noncorrective_ws_rate_for_bin;

    end    

    %CORRECTIVE TRIALS

    %number of mice

    corrective_nb_mice_for_bin = corrective_nb_mice_per_bin(bin_idx);

    %correct rate

    mean_corrective_correct_rate_for_bin = mean_corrective_correct_rate_vec(bin_idx);
    std_corrective_correct_rate_for_bin = std_corrective_correct_rate_vec(bin_idx);

    %LS rate

    mean_corrective_ls_rate_for_bin = mean_corrective_ls_rate_vec(bin_idx);
    std_corrective_ls_rate_for_bin = std_corrective_ls_rate_vec(bin_idx);

    if corrective_nb_mice_for_bin > 0%if there are mice in this bin, we can actually compute a standard error

       lower_bound_corrective_correct_rate_vec(bin_idx) = mean_corrective_correct_rate_for_bin-confidence_factor/sqrt(corrective_nb_mice_for_bin)*std_corrective_correct_rate_for_bin;
       upper_bound_corrective_correct_rate_vec(bin_idx) = mean_corrective_correct_rate_for_bin+confidence_factor/sqrt(corrective_nb_mice_for_bin)*std_corrective_correct_rate_for_bin;

       lower_bound_corrective_ls_rate_vec(bin_idx) = mean_corrective_ls_rate_for_bin-confidence_factor/sqrt(corrective_nb_mice_for_bin)*std_corrective_ls_rate_for_bin;
       upper_bound_corrective_ls_rate_vec(bin_idx) = mean_corrective_ls_rate_for_bin+confidence_factor/sqrt(corrective_nb_mice_for_bin)*std_corrective_ls_rate_for_bin;

    end     

end

%% Statistical test

%rates in main

[p_noncorrective_ws_more_than_chance stat_noncorrective_ws_more_than_chance df_noncorrective_ws_more_than_chance all_noncorrective_ws_more_than_chance] = GLM_contrast(ones([nb_mice,1]),noncorrective_ws_rate_in_main_per_mouse-0.5,1,'t');
[p_noncorrective_perf_more_than_chance stat_noncorrective_perf_more_than_chance df_noncorrective_perf_more_than_chance all_noncorrective_perf_more_than_chance] = GLM_contrast(ones([nb_mice,1]),noncorrective_perf_rate_in_main_per_mouse-0.5,1,'t');

[p_all_perf_more_than_chance stat_all_perf_more_than_chance df_all_perf_more_than_chance all_all_perf_more_than_chance] = GLM_contrast(ones([nb_mice,1]),all_perf_rate_in_main_per_mouse-0.5,1,'t');
[p_all_wsls_more_than_chance stat_all_wsls_more_than_chance df_all_wsls_more_than_chance all_all_wsls_more_than_chance] = GLM_contrast(ones([nb_mice,1]),all_wsls_rate_in_main_per_mouse-0.5,1,'t');
[p_all_stay_less_than_chance stat_all_stay_less_than_chance df_all_stay_less_than_chance all_all_stay_less_than_chance] = GLM_contrast(ones([nb_mice,1]),all_stay_rate_in_main_per_mouse-0.5,-1,'t');

[p_corrective_ls_more_than_chance stat_corrective_ls_more_than_chance df_corrective_ls_more_than_chance all_corrective_ls_more_than_chance] = GLM_contrast(ones([nb_mice,1]),corrective_ls_rate_in_main_per_mouse-0.5,1,'F');
[p_corrective_perf_more_than_chance stat_corrective_perf_more_than_chance df_corrective_perf_more_than_chance all_corrective_perf_more_than_chance] = GLM_contrast(ones([nb_mice,1]),corrective_perf_rate_in_main_per_mouse-0.5,1,'F');

%effects of phase on rate

[p_noncorrective_phase_on_ws stat_noncorrective_phase_on_ws df_noncorrective_phase_on_ws all_noncorrective_phase_on_ws] = GLM_contrast(ones([nb_mice,1]),noncorrective_ws_rate_in_main_per_mouse-noncorrective_ws_rate_in_train_per_mouse,1,'F');
[p_noncorrective_phase_on_perf stat_noncorrective_phase_on_perf df_noncorrective_phase_on_perf all_noncorrective_phase_on_perf] = GLM_contrast(ones([nb_mice,1]),noncorrective_perf_rate_in_main_per_mouse-noncorrective_perf_rate_in_train_per_mouse,1,'F');

[p_all_phase_on_perf stat_all_phase_on_perf df_all_phase_on_perf all_all_phase_on_perf] = GLM_contrast(ones([nb_mice,1]),all_perf_rate_in_main_per_mouse-all_perf_rate_in_train_per_mouse,1,'F');
[p_all_phase_on_wsls stat_all_phase_on_wsls df_all_phase_on_wsls all_all_phase_on_wsls] = GLM_contrast(ones([nb_mice,1]),all_wsls_rate_in_main_per_mouse-all_wsls_rate_in_train_per_mouse,1,'F');
[p_all_phase_on_stay stat_all_phase_on_stay df_all_phase_on_stay all_all_phase_on_stay] = GLM_contrast(ones([nb_mice,1]),all_stay_rate_in_main_per_mouse-all_stay_rate_in_train_per_mouse,1,'F');

[p_corrective_phase_on_ls stat_corrective_phase_on_ls df_corrective_phase_on_ls all_corrective_phase_on_ls] = GLM_contrast(ones([nb_mice,1]),corrective_ls_rate_in_main_per_mouse-corrective_ls_rate_in_train_per_mouse,1,'F');
[p_corrective_phase_on_perf stat_corrective_phase_on_perf df_corrective_phase_on_perf all_corrective_phase_on_perf] = GLM_contrast(ones([nb_mice,1]),corrective_perf_rate_in_main_per_mouse-corrective_perf_rate_in_train_per_mouse,1,'F');

%effects of phase on perf-WSLS

[p_all_phase_on_perf_minus_wsls stat_all_phase_on_perf_minus_wsls df_all_phase_on_perf_minus_wsls all_all_phase_on_perf_minus_wsls] = GLM_contrast(ones([nb_mice,1]),(all_perf_rate_in_main_per_mouse-all_wsls_rate_in_main_per_mouse)-(all_perf_rate_in_train_per_mouse-all_wsls_rate_in_train_per_mouse),1,'F');

%effects of phase on perf-stay

[p_all_phase_on_perf_minus_stay stat_all_phase_on_perf_minus_stay df_all_phase_on_perf_minus_stay all_all_phase_on_perf_minus_stay] = GLM_contrast(ones([nb_mice,1]),(all_perf_rate_in_main_per_mouse-all_stay_rate_in_main_per_mouse)-(all_perf_rate_in_train_per_mouse-all_stay_rate_in_train_per_mouse),1,'F');

%effects of phase on perf-WS

[p_noncorrective_phase_on_perf_minus_ws stat_noncorrective_phase_on_perf_minus_ws df_noncorrective_phase_on_perf_minus_ws all_noncorrective_phase_on_perf_minus_ws] = GLM_contrast(ones([nb_mice,1]),(noncorrective_perf_rate_in_main_per_mouse-noncorrective_ws_rate_in_main_per_mouse)-(noncorrective_perf_rate_in_train_per_mouse-noncorrective_ws_rate_in_train_per_mouse),1,'F');

%% Plot data

response_types_rate_fig = figure('name','Rates of default and correct over time');

%ALL TRIALS

ha = subplot(3,1,1,'parent',response_types_rate_fig,'nextplot','add');

for bin_idx = 1:nb_bins-1

    %color_for_bin = (1-(all_fraction_mice_per_bin(bin_idx)+all_fraction_mice_per_bin(bin_idx+1))/2)*ones(3,1);

    % fill([bin_idx bin_idx+1 bin_idx+1 bin_idx], [all_fraction_mice_per_bin(bin_idx) all_fraction_mice_per_bin(bin_idx+1) 0 0],...
    %     color_for_bin','FaceAlpha', 0.2, 'EdgeColor', 'k','LineStyle',':');
    % hold on;
    % plot([bin_idx bin_idx+1],[all_fraction_mice_per_bin(bin_idx) all_fraction_mice_per_bin(bin_idx+1)],'Color','k','LineStyle',':','LineWidth',2);
    % hold on;

    color_for_bin = ((corrective_fraction_mice_per_bin(bin_idx)+corrective_fraction_mice_per_bin(bin_idx+1))/2)*ones(3,1);

    fill([bin_idx bin_idx+1 bin_idx+1 bin_idx], [1 1 0 0],...
    color_for_bin','FaceAlpha', 0.2, 'EdgeColor', 'k','LineStyle',':');

end

colormap(gray);
cb_all = colorbar();
cb_all.Limits = [0.5 1];
cb_all.Ticks = [0.5 1];
cb_all.TickLabels = {'0%','100%'};
cb_all.Label.String = 'Mice Proportion';

%plot performance and WSLS rates

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_all_correct_rate_vec; flip(lower_bound_all_correct_rate_vec)]', 'red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
all_perf_curve = plot(1:nb_bins,mean_all_correct_rate_vec,'Color','red','LineWidth',1.5);
hold on;

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_all_wsls_rate_vec; flip(lower_bound_all_wsls_rate_vec)]', 'blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
all_wsls_curve = plot(1:nb_bins,mean_all_wsls_rate_vec,'Color','blue','LineWidth',1.5);
hold on;

% fill([1:nb_bins flip(1:nb_bins)], [upper_bound_all_ws_rate_vec; flip(lower_bound_all_ws_rate_vec)]', [0,1,1], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
% hold on;
% all_ws_curve = plot(1:nb_bins,mean_all_ws_rate_vec,'Color',[0,1,1],'LineWidth',1.5);
% hold on;

% fill([1:nb_bins flip(1:nb_bins)], [upper_bound_all_ls_rate_vec; flip(lower_bound_all_ls_rate_vec)]', [1,0,1], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
% hold on;
% all_ls_curve = plot(1:nb_bins,mean_all_ls_rate_vec,'Color',[1,0,1],'LineWidth',1.5);
% hold on;

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_all_stay_rate_vec; flip(lower_bound_all_stay_rate_vec)]',[0.8,0.8,0], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
all_stay_curve = plot(1:nb_bins,mean_all_stay_rate_vec,'Color',[0.8,0.8,0],'LineWidth',1.5);
hold on;


%chance level

plot(1:nb_bins,0.5*ones(nb_bins,1),'Color','k','LineStyle','--','LineWidth',1);

%start of the main phase

plot([main_start_bin main_start_bin],[0 1],'Color','k','LineWidth',2);

%cosmetics

ylim([0,1]);
xlim([1,46]);

title('Fig. 4b (corrective & non-corrective)');
ylabel('Trial proportion');
xlabel('Bin');

legend([all_perf_curve,all_wsls_curve,all_stay_curve],'%correct','%WSLS','%stay');

%NONCORRECTIVE TRIALS

ha = subplot(3,1,2,'parent',response_types_rate_fig,'nextplot','add');

for bin_idx = 1:nb_bins-1

    %color_for_bin = (1-(noncorrective_fraction_mice_per_bin(bin_idx)+noncorrective_fraction_mice_per_bin(bin_idx+1))/2)*ones(3,1);

    % fill([bin_idx bin_idx+1 bin_idx+1 bin_idx], [noncorrective_fraction_mice_per_bin(bin_idx) noncorrective_fraction_mice_per_bin(bin_idx+1) 0 0],...
    %     color_for_bin','FaceAlpha', 0.2, 'EdgeColor', 'k','LineStyle',':');
    % hold on;
    % plot([bin_idx bin_idx+1],[noncorrective_fraction_mice_per_bin(bin_idx) noncorrective_fraction_mice_per_bin(bin_idx+1)],'Color','k','LineStyle',':','LineWidth',2);
    % hold on;

    color_for_bin = ((corrective_fraction_mice_per_bin(bin_idx)+corrective_fraction_mice_per_bin(bin_idx+1))/2)*ones(3,1);

    fill([bin_idx bin_idx+1 bin_idx+1 bin_idx], [1 1 0 0],...
    color_for_bin','FaceAlpha', 0.2, 'EdgeColor', 'k','LineStyle',':');

end

colormap(gray);
cb_noncorrective = colorbar();
cb_noncorrective.Limits = [0.5 1];
cb_noncorrective.Ticks = [0.5 1];
cb_noncorrective.TickLabels = {'0%','100%'};
cb_noncorrective.Label.String = 'Mice Proportion';

%plot performance and WS rates

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_noncorrective_correct_rate_vec; flip(lower_bound_noncorrective_correct_rate_vec)]', 'red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
noncorrective_perf_curve = plot(1:nb_bins,mean_noncorrective_correct_rate_vec,'Color','red','LineWidth',1.5);
hold on;

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_noncorrective_ws_rate_vec; flip(lower_bound_noncorrective_ws_rate_vec)]', 'blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
noncorrective_ws_curve = plot(1:nb_bins,mean_noncorrective_ws_rate_vec,'Color','blue','LineWidth',1.5);
hold on;

%chance level

plot(1:nb_bins,0.5*ones(nb_bins,1),'Color','k','LineStyle','--','LineWidth',1);

%start of the main phase

plot([main_start_bin main_start_bin],[0 1],'Color','k','LineWidth',2);

%cosmetics

ylim([0,1]);
xlim([1,46]);

title('Fig. 4b (non-corrective only)');
ylabel('Trial proportion');
xlabel('Bin');

legend([noncorrective_perf_curve,noncorrective_ws_curve],'%correct','%win-stay');

%CORRECTIVE TRIALS

ha = subplot(3,1,3,'parent',response_types_rate_fig,'nextplot','add');

for bin_idx = 1:nb_bins-1

    %color_for_bin = (1-(corrective_fraction_mice_per_bin(bin_idx)+corrective_fraction_mice_per_bin(bin_idx+1))/2)*ones(3,1);

    % fill([bin_idx bin_idx+1 bin_idx+1 bin_idx], [corrective_fraction_mice_per_bin(bin_idx) corrective_fraction_mice_per_bin(bin_idx+1) 0 0],...
    %     color_for_bin','FaceAlpha', 0.2, 'EdgeColor', 'k','LineStyle',':');
    % hold on;
    % plot([bin_idx bin_idx+1],[corrective_fraction_mice_per_bin(bin_idx) corrective_fraction_mice_per_bin(bin_idx+1)],'Color','k','LineStyle',':','LineWidth',2);
    % hold on;

    color_for_bin = ((corrective_fraction_mice_per_bin(bin_idx)+corrective_fraction_mice_per_bin(bin_idx+1))/2)*ones(3,1);

    fill([bin_idx bin_idx+1 bin_idx+1 bin_idx], [1 1 0 0],...
    color_for_bin','FaceAlpha', 0.2, 'EdgeColor', 'k','LineStyle',':');

end

colormap(gray);
cb_corrective = colorbar();
cb_corrective.Limits = [0.5 1];
cb_corrective.Ticks = [0.5 1];
cb_corrective.TickLabels = {'0%','100%'};
cb_corrective.Label.String = 'Mice Proportion';

%plot performance and LS rates

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_corrective_correct_rate_vec; flip(lower_bound_corrective_correct_rate_vec)]', 'red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
corrective_perf_curve = plot(1:nb_bins,mean_corrective_correct_rate_vec,'Color','red','LineWidth',2);
hold on;

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_corrective_ls_rate_vec; flip(lower_bound_corrective_ls_rate_vec)]', 'blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
corrective_ls_curve = plot(1:nb_bins,mean_corrective_ls_rate_vec,'Color','blue','LineWidth',1);
hold on;

%chance level

plot(1:nb_bins,0.5*ones(nb_bins,1),'Color','k','LineStyle','--','LineWidth',1);

%start of the main phase

plot([main_start_bin main_start_bin],[0 1],'Color','k','LineWidth',2);

%cosmetics

ylim([0,1]);
xlim([1,46]);

title('Fig. 4b (corrective only)');
ylabel('Trial proportion');
xlabel('Bin');

legend([corrective_perf_curve,corrective_ls_curve],'%correct','%lose-switch');
