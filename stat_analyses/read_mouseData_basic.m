function [DATA] = read_mouseData_basic(filename)
% basic mouse data extraction (25/10/2022)
% function [DATA] = read_mouseData_basic(filename)
% IN:
%   - filename: excel data File (*.xls)
% OUT:
%   - DATA: output structure, containing the following fields:
%       .options: dummy data extraction parameters
%       .mice: a Nx1 structure (where N is the nb of mice), containing the
%       following subfields:
%           .id: mouse identification nb
%           .box: box identification number
%       .training: a Nx1 structure, containing the following subfields:
%           .perf: a ntx1 vector (where nt is the number of trials in the
%           training phase) encoding the correctness of the mouse responses
%           (1: correct, 0: wrong)
%           .rt: a ntx1 vector encoding the RT (only for correct/wrong
%           answers)
%           .side: a ntx1 vector encoding the side of the mouse responses
%           (only for correct/wrong answers, 1: left, 0: right)
%           .plt: a ntx1 vector encoding the PLT (only for correct/wrong
%           answers)
%           .type: a ntx1 vector encoding the type of the mouse responses
%           .cue: a ntx1 vector encoding the cued side of the correct
%           response (1: left, 0: right)
%       .main:  a Nx1 structure, containing the following subfields:
%           .perf: a ntx1 vector (where nt is the number of trials in the
%           main task) encoding the correctness of the mouse responses
%           (1: correct, 0: wrong)
%           .rt: a ntx1 vector encoding the RT (only for correct/wrong
%           answers)
%           .side: a ntx1 vector encoding the side of the mouse responses
%           (only for correct/wrong answers, 1: left, 0: right)
%           .plt: a ntx1 vector encoding the PLT (only for correct/wrong
%           answers)
%           .type: a ntx1 vector encoding the type of the mouse responses
%           .cue: a ntx1 vector encoding the cued side of the correct
%           response (1: left, 0: right)
%           .diff: a ntx1 vector encoding the difficulty level of the trial
%           .rew: a ntx1 vector encoding the reward level of the trial

dbstop if error

DATA = [];

% extract data from xls file
try
    fprintf(['Loading datafile ',filename,'... '])
    [numbers, strings, raw] = xlsread(filename,1);
    fprintf('OK.')
    fprintf('\n')
catch
    if ischar(filename)
        disp(['Error: cannot extract data from file ',filename,' !'])
    else
        disp(['Error: input should be a valid filename, you dumb !'])
    end
    return
end

%------Column indices-------%
% change these to adapt to datafile format!!!
id.BoxNumber = 1;
id.Timestamp = 2;
id.MouseNumber = 3;
id.TrialNumber = 4;
id.StageNumber = 5;
id.blockNumber = 6;
id.AmountReward = 7;
id.SuccessRate = 8;
id.Correctness = 9; % 1:Success 0:Failure
id.TypeOfResponse = 10; % 1:Correct 0:No answer -1:Wrong -2:Pellet not retrieved -3:Trial aborted
id.ResponseTime = 11;
id.PelletRecoveryTime = 12;
id.CorrectiveTrial = 13;
id.Difficulty = 14;
id.CorrectSide = 15;
id.MouseAnswer = 16;
id.NbOfPellets = 17;
id.Batch_Nb = 18;
id.code = 19; % [not used]
id.give_up_time = 20; % [not used]
id.setup_side = 21; % [not used]
id.contingencies = 22;
id.compound = 23; % DREADD condition

DATA.options.stages = {1,3,5};
DATA.options.responseTypes = [1;-1;0;-2;-3];
DATA.options.responseStrings = {'Correct','Wrong','No answer','Unrewarded','Aborted'};


% boxes = unique(numbers(:,id.BoxNumber));
mice = unique(numbers(:,id.MouseNumber));
mice(isnan(mice)) = [];
hw = waitbar(0,'Loading data...');

for i=1:length(mice)
    
    waitbar(i/length(mice),hw,['Loading data (mouse ',num2str(i),'/',num2str(length(mice)),')...']);
    
    %% Display basic stuff on each mouse experiment
    
    % find relevant data
    mouseInd = find(numbers(:,id.MouseNumber)==mice(i));
    data = numbers(mouseInd,:);
    timeStamp = strings(mouseInd+1,id.Timestamp);
%     stagenumber = strings(mouseInd+1,id.StageNumber);
    stagenumber = data(:,id.StageNumber);
    
    DATA.mice(i).id = mice(i);
    DATA.mice(i).box = unique(data(:,id.BoxNumber));
    DATA.mice(i).batch = unique(data(:,id.Batch_Nb));
    
    % display basic info
    disp(' ')
    disp(' ')
    disp('-------------------------------------')
    disp(['Mouse number: ',num2str(DATA.mice(i).id)])
    disp(['Box number(s): ',num2str(DATA.mice(i).box')])
    
    % training phases
    for js=1:length(DATA.options.stages)
        indStage = find(ismember(stagenumber,DATA.options.stages{js}));
        stagej = [min(indStage),max(indStage)];
        STR = ['Training stage ',num2str(DATA.options.stages{js}),': ',timeStamp2str(timeStamp{stagej(1)}),' to ',timeStamp2str(timeStamp{stagej(2)}),' (',num2str(length(indStage)),' trials)' ];
        disp(STR)
    end
    
    % main task
    main = (max(stagej)+1):length(mouseInd); % trial indices for main task
    STRmain = ['Main task: ',timeStamp2str(timeStamp{min(main)}),' to ',timeStamp2str(timeStamp{max(main)}),' (',num2str(length(main)),' trials)' ];
    disp(STRmain)
    DATA.main(i).dates = STRmain; % string with data and #trials for main task
    
    
    %% Analysis of training phase 5
        
    n5 = length(indStage); % nb of trials in stage #5
    type = data(indStage,id.TypeOfResponse); % response type for main task
    correct = find(type==1); % indices of correct responses
    wrong = find(type==-1); % indices of wrong responses
    
    DATA.training(i).perf = NaN(n5,1); % correct or wrong responses
    DATA.training(i).perf(correct) = 1;
    DATA.training(i).perf(wrong) = 0;
    
    rt = data(indStage,id.ResponseTime);
    rt(rt<=0) = NaN; % set nonsense RT to NaNs
    DATA.training(i).rt = NaN(n5,1); % response times for correct&wrong responses (NaN-padded)
    DATA.training(i).rt(correct) = rt(correct); % RT for correct responses
    DATA.training(i).rt(wrong) = rt(wrong); % RT for wrong responses
    
    side = data(indStage,id.MouseAnswer);
    DATA.training(i).side = NaN(n5,1); % answer side
    DATA.training(i).side(correct) = side(correct);
    DATA.training(i).side(wrong) = side(wrong);
    
    plt = data(indStage,id.PelletRecoveryTime);
    plt(plt<=0) = NaN; % set nonsense PLT to NaNs
    DATA.training(i).plt = plt;
    
    DATA.training(i).type = type;
    DATA.training(i).cue = data(indStage,id.CorrectSide);
    
    [str,hour,tsec] = timeStamp2str(timeStamp(indStage)); % hour (0-23)
    DATA.training(i).hour = hour;
    
    %% Main task: extract basic features
    nmain = length(main);
    type = data(main,id.TypeOfResponse); % response type for main task
    correct = find(type==1); % indices of correct responses
    wrong = find(type==-1); % indices of wrong responses
    
    DATA.main(i).perf = NaN(nmain,1); % correct vs wrong trials (NaN-padded)
    DATA.main(i).perf(correct) = 1; % set perf=1 when response is correct
    DATA.main(i).perf(wrong) = 0; % set perf=-1 when response if wrong
    
    rt = data(main,id.ResponseTime); % response times
    rt(rt<=0) = NaN; % set nonsense RT to NaNs
    DATA.main(i).rt = NaN(nmain,1); % response times for correct&wrong responses (NaN-padded)
    DATA.main(i).rt(correct) = rt(correct); % RT for correct responses
    DATA.main(i).rt(wrong) = rt(wrong); % RT for wrong responses
    
    side = data(main,id.MouseAnswer);
    DATA.main(i).side = NaN(nmain,1); % answer side
    DATA.main(i).side(correct) = side(correct);
    DATA.main(i).side(wrong) = side(wrong);
    
    plt = data(main,id.PelletRecoveryTime);
    plt(plt<=0) = NaN; % set nonsense PLT to NaNs
    DATA.main(i).plt = plt;
    
    DATA.main(i).type = type;
    DATA.main(i).cue = data(main,id.CorrectSide);
    
    DATA.main(i).diff = data(main,id.Difficulty); % difficulty level
    DATA.main(i).rew = data(main,id.AmountReward); % reward level
    
    [str,hour,tsec] = timeStamp2str(timeStamp(main)); % hour (0-23)
    DATA.main(i).hour = hour;
    DATA.main(i).ITI = [NaN;tsec(2:end)-tsec(1:end-1)]; % inter-trial intervals
    DATA.main(i).type = type;
    

    try % if dreadd column
        tmp = raw(mouseInd+1,id.compound);
        tmp = tmp(main);
        DATA.main(i).dreadd = zeros(length(main),1);
        for t=1:length(tmp)
            if ~isnan(tmp{t})
                switch tmp{t}
                    case 'saline'
                        DATA.main(i).dreadd(t) = -1;
                    case 'cmp21'
                        DATA.main(i).dreadd(t) = 1;
                    case 'cmp21_sticky'
                        DATA.main(i).dreadd(t) = 2;
                    case 'J60WS'
                        DATA.main(i).dreadd(t) = 3;
                    otherwise
                        DATA.main(i).dreadd(t) = NaN;
                        keyboard
                end
            end
        end
    end % if dreadd column
end

close(hw)

function [str,hour,dt] = timeStamp2str(timeStamp)
if ~iscell(timeStamp)
%     it = find(timeStamp=='T');
    str = [timeStamp(7:8),'-',timeStamp(5:6),'-',timeStamp(1:4)];
    hour = str2num(timeStamp(9:10));
    str = [str,'-',num2str(hour),':',timeStamp(11:12)];
    dt = [];
else
    str = [];
    n = length(timeStamp);
    hour = NaN(n,1);
    dt = NaN(n,1);
    for i=1:n
%         it = find(timeStamp{i}=='T');
%         if ~isequal(it,9)
%             keyboard
%         end
        hour(i) = str2num(timeStamp{i}(9:10));
        dt(i) = timeStamp2Dt(timeStamp{i},timeStamp{1});
    end
end


function dt = timeStamp2Dt(timeStamp,timeStamp0)
y0 = str2num(timeStamp0(1:4));
t0 = months2sec(str2num(timeStamp0(5:6)));
c0 = [...
    str2num(timeStamp0(7:8));...
    str2num(timeStamp0(10:11));...
    str2num(timeStamp0(12:13));...
    str2num(timeStamp0(14:15))];
t0 = t0 + [24*3600,3600,60,1]*c0;
y = str2num(timeStamp(1:4));
m = str2num(timeStamp(5:6));
if y==y0+1
    m = m+12;
end
t = months2sec(m);
c = [...
    str2num(timeStamp(7:8));...
    str2num(timeStamp(10:11));...
    str2num(timeStamp(12:13));...
    str2num(timeStamp(14:15))];
t = t + [24*3600,3600,60,1]*c;
dt = t - t0;

function dt = months2sec(mm)
dt = 0;
ndays = [31;28;31;30;31;30;31;31;30;31;30;31];
ndays = [ndays;[31;28;31;30;31;30;31;31;30;31;30;31]];
for i=1:mm-1
    dt = dt + ndays(i)*24*3600;
end
