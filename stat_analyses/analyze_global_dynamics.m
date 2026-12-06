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

%IN TRAIN (CORRECTED) TABLE :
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
%-11 : hour_vec
%-12 : is_night_vec
%-13 : is_shorter_than_10s_vec
%-14 : is_max_diff_vec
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

%we don't care about RTs in this analysis, so these correction flags are not used
%mean_corrected_flag = 1;
%corrected_for_response_side_flag = 0;
%corrected_for_cue_side_flag = 1;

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

data_struct_filename = strcat('data/preprocessing/filtered',filter_str,'_preprocessed_data.mat');
data_struct = open(data_struct_filename);
data_struct = data_struct.masked_data_struct;

perf_row_idx = 1;

nb_mice = length(data_struct.ntrials.main);
nb_stage_5_trials = max(data_struct.ntrials.training); % max nb of trials in stage 5
nb_main_task_trials = max(data_struct.ntrials.main); % max nb of trials in main task

train_start_ids_per_mouse = nb_stage_5_trials-data_struct.ntrials.training;
main_stop_ids_per_mouse = nb_stage_5_trials+data_struct.ntrials.main;

%% Analyze performance and wsls rate dynamics in training phase and main task phase

%(line 9668)

wsls_rate_in_main_per_mouse = NaN(nb_mice,1);

%step 1 : Reshape training and main task data table in suitable form for the following analysis%

performance_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);
wsls_mtx = NaN(nb_stage_5_trials+nb_main_task_trials,nb_mice);

for mouse_idx=1:nb_mice%loop through mice

    %number of trials in main and train for mouse

    nb_main_trials_for_mouse = data_struct.ntrials.main(mouse_idx);
    nb_train_trials_for_mouse = data_struct.ntrials.training(mouse_idx);

    %performance and wsls rate vec in main and train for mouse

    perf_vec_for_mouse_in_main = data_struct.main_table(mouse_idx,:,perf_row_idx);
    perf_vec_for_mouse_in_train = data_struct.train_table(mouse_idx,:,perf_row_idx);

    wsls_vec_for_mouse_in_main = data_struct.main_table(mouse_idx,:,7);
    wsls_vec_for_mouse_in_train = data_struct.train_table(mouse_idx,:,7);

    %filter masks in main and train for mouse - NaN-pad according to exclusion criteria

    mask_vec_for_mouse_in_main = data_struct.main_table(mouse_idx,:,20);
    nan_ids_in_main = find(mask_vec_for_mouse_in_main==0);

    perf_vec_for_mouse_in_main(nan_ids_in_main) = NaN;
    wsls_vec_for_mouse_in_main(nan_ids_in_main) = NaN;

    mask_vec_for_mouse_in_train = data_struct.train_table(mouse_idx,:,16);
    nan_ids_in_train = find(mask_vec_for_mouse_in_train==0);

    perf_vec_for_mouse_in_train(nan_ids_in_train) = NaN;
    wsls_vec_for_mouse_in_train(nan_ids_in_train) = NaN;

    %compute mean wsls rate for statistical test later

    wsls_rate_in_main_per_mouse(mouse_idx) = nanmean(wsls_vec_for_mouse_in_main);

    %fill out the big matrices

    performance_mtx(1:nb_stage_5_trials,mouse_idx) = perf_vec_for_mouse_in_train;
    performance_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = perf_vec_for_mouse_in_main;

    wsls_mtx(1:nb_stage_5_trials,mouse_idx) = wsls_vec_for_mouse_in_train;
    wsls_mtx((nb_stage_5_trials+1):(nb_stage_5_trials+nb_main_task_trials),mouse_idx) = wsls_vec_for_mouse_in_main;

end

%step 2 : Compute rates per time bin%

nb_trials_per_bin = 200;
nb_bins = ceil((nb_stage_5_trials+nb_main_task_trials)/nb_trials_per_bin);
main_start_bin = ceil(nb_stage_5_trials/nb_trials_per_bin);

performance_per_bin_mtx = NaN(nb_bins,nb_mice);
wsls_per_bin_mtx = NaN(nb_bins,nb_mice);

nb_mice_per_bin = NaN(nb_bins,1);

wait_screen = waitbar(0,'Global performance / wsls rate through the task...');

for bin_idx = 1:nb_bins

    %update waiting screen
    waitbar(bin_idx/nb_bins,wait_screen)

    min_trial_idx_for_bin = (bin_idx-1)*nb_trials_per_bin+1;%minimal trial index to belong to this bin
    max_trial_idx_for_bin = min(nb_stage_5_trials+nb_main_task_trials,(bin_idx)*nb_trials_per_bin);%maximal trial index to belong to this bin

    disp([min_trial_idx_for_bin max_trial_idx_for_bin])

    nb_mice_for_bin = 0;%initiate the counter of mice that have data for this bin

    for mouse_idx=1:nb_mice%loop through mice

        correct_rate = nanmean(performance_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%correct rate for bin and mouse
        wsls_rate = nanmean(wsls_mtx(min_trial_idx_for_bin:max_trial_idx_for_bin,mouse_idx));%wsls rate for bin and mouse

        performance_per_bin_mtx(bin_idx,mouse_idx) = correct_rate;
        wsls_per_bin_mtx(bin_idx,mouse_idx) = wsls_rate;

        bin_past_mouse_training_start = max_trial_idx_for_bin >= train_start_ids_per_mouse(mouse_idx);%does the mouse already started training in this bin ?
        bin_before_mouse_main_stop = min_trial_idx_for_bin <= main_stop_ids_per_mouse(mouse_idx);%is the mouse still doing the main task in this bin ?
        
        nb_mice_for_bin = nb_mice_for_bin+(bin_past_mouse_training_start && bin_before_mouse_main_stop);%if both conditions are positive, add 1 to the mice counter for bin

    end

    nb_mice_per_bin(bin_idx) = nb_mice_for_bin;

end

close(wait_screen)

fraction_mice_per_bin = nb_mice_per_bin/nb_mice;

%% Group-Average data

mean_correct_rate_vec = squeeze(nanmean(performance_per_bin_mtx,2));
std_correct_rate_vec = squeeze(nanstd(performance_per_bin_mtx,1,2));

mean_wsls_rate_vec = squeeze(nanmean(wsls_per_bin_mtx,2));
std_wsls_rate_vec = squeeze(nanstd(wsls_per_bin_mtx,1,2));

%% Compute lower and upper confidence bounds

confidence_factor = 1;

upper_bound_correct_rate_vec = mean_correct_rate_vec;
lower_bound_correct_rate_vec = mean_correct_rate_vec;

upper_bound_wsls_rate_vec = mean_wsls_rate_vec;
lower_bound_wsls_rate_vec = mean_wsls_rate_vec;

for bin_idx = 1:nb_bins

    %number of mice

    nb_mice_for_bin = nb_mice_per_bin(bin_idx);

    %correct rate

    mean_correct_rate_for_bin = mean_correct_rate_vec(bin_idx);
    std_correct_rate_for_bin = std_correct_rate_vec(bin_idx);

    %wsls rate

    mean_wsls_rate_for_bin = mean_wsls_rate_vec(bin_idx);
    std_wsls_rate_for_bin = std_wsls_rate_vec(bin_idx);    

    if nb_mice_for_bin > 0%if there are mice in this bin, we can actually compute a standard error

       lower_bound_correct_rate_vec(bin_idx) = mean_correct_rate_for_bin-confidence_factor/sqrt(nb_mice_for_bin)*std_correct_rate_for_bin;
       upper_bound_correct_rate_vec(bin_idx) = mean_correct_rate_for_bin+confidence_factor/sqrt(nb_mice_for_bin)*std_correct_rate_for_bin;

       lower_bound_wsls_rate_vec(bin_idx) = mean_wsls_rate_for_bin-confidence_factor/sqrt(nb_mice_for_bin)*std_wsls_rate_for_bin;
       upper_bound_wsls_rate_vec(bin_idx) = mean_wsls_rate_for_bin+confidence_factor/sqrt(nb_mice_for_bin)*std_wsls_rate_for_bin;

    end

end

%% Statistical test

[p_wsls_more_than_chance stat_wsls_more_than_chance df_wsls_more_than_chance all_wsls_more_than_chance] = GLM_contrast(ones([nb_mice,1]),wsls_rate_in_main_per_mouse-0.5,1,'t');

%% Plot data

response_types_rate_fig = figure('name','Rates of default and correct over time');

ha = subplot(1,1,1,'parent',response_types_rate_fig,'nextplot','add');

for bin_idx = 1:nb_bins-1

    color_for_bin = (1-(fraction_mice_per_bin(bin_idx)+fraction_mice_per_bin(bin_idx+1))/2)*ones(3,1);

    fill([bin_idx bin_idx+1 bin_idx+1 bin_idx], [fraction_mice_per_bin(bin_idx) fraction_mice_per_bin(bin_idx+1) 0 0],...
        color_for_bin','FaceAlpha', 0.2, 'EdgeColor', 'k','LineStyle',':');
    hold on;
    plot([bin_idx bin_idx+1],[fraction_mice_per_bin(bin_idx) fraction_mice_per_bin(bin_idx+1)],'Color','k','LineStyle',':','LineWidth',2);
    hold on;

end

%plot performance and WSLS rates

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_correct_rate_vec; flip(lower_bound_correct_rate_vec)]', 'red', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
plot(1:nb_bins,mean_correct_rate_vec,'Color','red','LineWidth',1.5);
hold on;

fill([1:nb_bins flip(1:nb_bins)], [upper_bound_wsls_rate_vec; flip(lower_bound_wsls_rate_vec)]', 'blue', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
plot(1:nb_bins,mean_wsls_rate_vec,'Color','blue','LineWidth',1.5);
hold on;

%chance level

plot(1:nb_bins,0.5*ones(nb_bins,1),'Color','k','LineStyle','--','LineWidth',1);

%start of the main phase

plot([main_start_bin main_start_bin],[0 1],'Color','k','LineWidth',2);

%cosmetics

ylim([0,1]);
xlim([1,46]);

title('Corresponding Figure : Fig. 4b (non-corrective only)');
ylabel('Trial proportion');
xlabel('Bin');