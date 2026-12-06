function [wsls_side,perseveration_side,cue_side,corrective_vec] = return_default_sides(side,correct_side,type)

% IN:
%   - side: nb_trials*1 binary vector or response side, where nb_trials is the nb of
%   trials (1: left, 0: right)
%
%   - correct_side: nb_trials*1 binary vector of cue side, which indicates the
%   correct response side (1: left, 0: right).
%
%   - type: nb_trials*1 vector of response type (1:Correct 0:No answer -1:Wrong
%   -2:Pellet not retrieved -3:Trial aborted).
%
% OUT:
%   - wsls_side: nb_trials*1 vector of win-stay/lose-switch pressure (1: towards left, -1: towards right)
%   - perseveration_side: nb_trials*1 vector of perseveration pressure (1: towards left, -1: towards right)
%   - cue_side: nb_trials*1 vector of cue-pressure (1: towards left, -1: towards right)

%check if there is non-nan input
if all(isnan(side)) && all(isnan(correct_side)) && all(isnan(type))
    wsls_side = NaN(length(side),1);
    cue_side = NaN(length(side),1);
    return
end

%check if the inputs have the same size
if length(unique([length(side),length(correct_side),length(type)]))>1
    disp('Entry vectors do not have the same side!!!')
    keyboard
else
    nb_trials = length(side); % nb of trials (=size of the inputs)
end

%% find accuracy-dependent responses

correct_ids = find(type==1); % indices of correct responses
correct_ids(correct_ids==nb_trials) = []; % remove last trial
wrong_ids = find(type==-1); % indices of wrong responses
wrong_ids(wrong_ids==nb_trials) = []; % remove last trial

%% corrective flag

corrective_ids = wrong_ids+1;
corrective_vec = zeros(nb_trials,1);
corrective_vec(corrective_ids) = 1;

%% find lateralization indices
left_response_ids = find(side==1); % indices of trials where the left option was chosen
left_response_ids(left_response_ids==nb_trials) = []; % remove last trial
right_response_ids = find(side==0); % indices of trials where the right option was chosen
right_response_ids(right_response_ids==nb_trials) = []; % remove last trial

%% cue pressure
cue_side = correct_side;
cue_side(cue_side==0) = -1; % cue pressure towards the right option is -1

%% win-stay/lose-switch pressure

%win-stay case

win_stay_side = zeros(nb_trials,1); % encode the win-stay pressure on chosing the left option

left_response_and_correct_ids = intersect(left_response_ids,correct_ids); % indices of trials where the left option was correctly chosen
win_stay_side(left_response_and_correct_ids+1) = 1; % win-stay pressure towards the left option

right_response_and_correct_ids = intersect(right_response_ids,correct_ids); % indices of trials where the right option was correctly chosen
win_stay_side(right_response_and_correct_ids+1) = -1; % win-stay pressure towards the right option

%lose-switch case

lose_switch_side = zeros(nb_trials,1); % encode the lose-switch pressure on chosing the left option

left_response_and_wrong_ids = intersect(left_response_ids,wrong_ids); % indices of trials where the left option was incorrectly chosen
lose_switch_side(left_response_and_wrong_ids+1) = -1; % lose-switch pressure towards the right option

right_response_and_wrong_ids = intersect(right_response_ids,wrong_ids); % indices of trials where the right option was incorrectly chosen
lose_switch_side(right_response_and_wrong_ids+1) = 1; % lose-switch pressure towards the left option

%fusion of both cases

wsls_side = win_stay_side+lose_switch_side;

%check that trials are either WS or LS
if ~isequal(sum(win_stay_side.*lose_switch_side,1),0)
    disp('Some trials are both win-stay and lose-switch!!!')
    keyboard
end

%% perseveration pressure

perseveration_side = zeros(nb_trials,1); % encode the perseveration pressure on chosing the left option

perseveration_side(left_response_ids+1) = 1; % perseveration pressure towards the left option
perseveration_side(right_response_ids+1) = -1; % perseveration pressure towards the right option

