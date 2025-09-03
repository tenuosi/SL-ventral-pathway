%% Seeg_data_prepro
% rongqi lin 12.30.2020
% revise 1.23.2021
% Final 11.4.2022

tic
clc,clear
reference_condition = 'common' %% common or bioplar
clear EEG
filepath= 'L:\feature size\feature\sub31'
filename = '31_zz_4drf.edf';
EEG = pop_biosig([filepath filesep filename]);



data_save_folde = 'G:\feature search'
reject_noise_channel = 1;
read_noise_chhanel =0;
reject_channel_folder = [ data_save_folde filesep '\reject channel']
if ~exist(reject_channel_folder)
    mkdir(reject_channel_folder)
end 

reject_prctile=0;

%%  find the trigger 
EEG = creat_event_ROI(EEG); %%

no_relate_channle = {'POL DC01';'POL DC02';'POL DC03';'POL DC04';'POL DC05';'POL DC06';'POL DC07';
                   'POL DC08';'POL DC09';'POL DC10';'POL DC11';'POL DC12';'POL DC13';'POL DC14';'POL DC15';
                    'POL DC16';'POL E';'POL';'POL EKG1';'POL EKG2';'POL LDELT1';'EDF Annotations';
                    'POL LDELT2';
                    'POL RDELT1';
                    'POL RDELT2';
                    'POL BP1';
                    'POL BP2';
                    'POL BP3';
                    'POL BP4';
                    'POL $B''11';
                    'POL $B''12';
                    'POL $A11';
                    'POL $A12'
                    'POL ECG1';
                    'POL ECG2';'POL EMG1'
                    'POL EMG2';'POL EMG3';'POL EMG4';'POL EKG3'
                    ;'POL EKG4';'POL -';'POL  ECG2';'POL SpO2';
                    'POL CH1';'POL CH2';'POL AB1';'POL AB2';
                    'EEG AF1-Ref';'EEG AF2-Ref';'POL  ECG-1';'POL ECG-2';'POL ECG-1';
                    'POL EOG1';'POL EOG2';'POL EMGZ';'POL MM1';'POL MM2'};
                   %'POL I9';'POL I10'; 'POL M7';'POL M8'};
                    %'POL M5';'POL M6';'POL M7';'POL M8'};
EEG = pop_select(EEG,'nochannel',no_relate_channle);

%% exclude noise channel

all_rejcet_channel=[];

if read_noise_chhanel==1
    rejet_channel_path = [reject_channel_folder filesep 'non prob' filesep filename(1:end-9) '_none'];
    load(rejet_channel_path)
end



if reject_noise_channel == 1
flagged_electrodes=[];
key = 1;
fs = EEG.srate;
epoch_duration = 1; % 1秒
num_epochs = floor(EEG.pnts./ (fs * epoch_duration));
EEGb = pop_select(EEG,'nochannel',flagged_electrodes);

while key
    ele_labels = {EEGb.chanlocs.labels};
    EEGb = pop_select(EEGb,'nochannel',flagged_electrodes);
    reject_ele=[];
    ele_amplit=[];
    ele_var=[];
    for ele = 1:EEGb.nbchan
    
    
    %data_ele = squeeze(EEGb.data(ele,:));
    try
        epochs = reshape(EEGb.data(ele,1:num_epochs*fs*epoch_duration),[num_epochs,single(fs*epoch_duration)]);
    catch
        epochs = reshape(EEGb.data(ele,1:num_epochs*fs*epoch_duration+1),[num_epochs,single(fs*epoch_duration)]);
    end
    
    amplitudes = max(epochs,[],2) - min(epochs,[],2);
    variances= var(epochs,0,2);
    
    
    mean_amplitude = mean(amplitudes,1);
    mean_variance = mean(variances,1);
    ele_amplit(ele) = mean_amplitude;
    ele_var(ele) = mean_variance;
    
    end



    ele_mean_var = mean(ele_var,2);
    ele_mean_amplit = mean(ele_amplit,2);

    std_amplitude = std(ele_amplit');
    std_variance = std(ele_var');
    
    amplitude_outliers = abs(ele_amplit - ele_mean_amplit) > 3 * std_amplitude;
    variance_outliers = abs(ele_var - ele_mean_var) > 3 * std_variance;
    
    flagged_electrodes = find(amplitude_outliers==1 | variance_outliers==1);

    reject_channel = ele_labels(flagged_electrodes);
    all_rejcet_channel = cat(2,all_rejcet_channel,reject_channel);
    if length(flagged_electrodes)==0
        key = 0
        break
    end

end
all_rejcet_channel = unique(all_rejcet_channel);

rejet_channel_path = [reject_channel_folder filesep  filename(1:end-4) ];
    save(rejet_channel_path,'all_rejcet_channel')
end


EEG = pop_select(EEG,'nochannel',all_rejcet_channel);


eeg_labels =  {EEG.chanlocs.labels};
elelabel = {EEG.chanlocs.labels};

if strcmpi(reference_condition,'common')
    fprintf('using common reference\n')
%% common_reference
ele_refernce_labels = eeg_labels;
common_reference = mean(EEG.data);
refernece_data = EEG.data - repmat(common_reference,[EEG.nbchan,1]); 
EEG.data = refernece_data;
else
%% bioplar reference
ele_labels_name=[];
for ele = 1:length(elelabel)
      ele_name = elelabel{ele};
      ele_name(1:4)=[];
      elelabel{ele} = ele_name;
end
for ele = 1:length(elelabel)
    ele_name = elelabel{ele};
    name_length = length(ele_name);
    number = 0;
    key = 1;
    while key
        labels_name = ele_name(1:name_length-number);
        pattern = '\d';
        hasNumbers = ~isempty(regexp(labels_name, pattern, 'once'));
        if hasNumbers
            number = number+1;
        else
            key = 0;
        end
    end
    
    ele_labels_name{ele} = labels_name;
end
ele_labels_uniq = unique(ele_labels_name);
eeg_data = [];
ele_refernce_labels=[];
  refence_number = 1;
for x= 1:length(ele_labels_uniq)
    
    ele_index = find(ismember(ele_labels_name,ele_labels_uniq{x}));
    
    refrence_ele_labels = eeg_labels(ele_index);
    pattern = '\d+';
    numbers_cell = regexp(refrence_ele_labels, pattern, 'match');
    numbers=[];
    for z = 1:length(refrence_ele_labels)
        numbers(z) = str2num((cell2mat(numbers_cell{z})));
    end
  
     for z = 1:length(refrence_ele_labels)-1
        ele_number = numbers(z);
        reference_number = ele_number+1;
        reference_index = find(numbers==reference_number);
        if length(reference_index)>0
            ele_labels = refrence_ele_labels{z};
            reference_labels = refrence_ele_labels{reference_index};

            ele_labels_index = find(strcmpi(eeg_labels,ele_labels));
            reference_labels_index = find(strcmpi(eeg_labels,reference_labels));


            eeg_data(refence_number,:) = EEG.data(ele_labels_index,:) - EEG.data(reference_labels_index,:);
            ele_refernce_labels{refence_number} = ele_labels;

            refence_number = refence_number+1;
        end
     end
end

EEG.data = eeg_data;
EEG.nbchan = length(ele_refernce_labels);

end


%% time
reasample = 1000;
EEG = pop_resample(EEG,reasample);
%% bandstop
EEG  = pop_basicfilter( EEG,  1:EEG.nbchan , 'Cutoff',  50, 'Design', 'notch', 'Filter', 'PMnotch', 'Order',  180 );

EEG  = pop_basicfilter( EEG,  1:EEG.nbchan , 'Cutoff',  100, 'Design', 'notch', 'Filter', 'PMnotch', 'Order',  180 );

EEG  = pop_basicfilter( EEG,  1:EEG.nbchan , 'Cutoff',  150, 'Design', 'notch', 'Filter', 'PMnotch', 'Order',  180 );


%%  bandpass

bandcut = [0.3 200];                % low high 
fltord = 2; 

EEG = pop_basicfilter(EEG,1:EEG.nbchan,'Filter','bandpass','Design','butter','Cutoff',bandcut,'Order',fltord,'RemoveDC','on'); 
%% epoch
 triggers = {'tar_1' {'1'};
     'tar_2' {'2'};
     'tar_3' {'3'};
     'tar_4' {'4'};
%     'tar_5' {'5'};
%      'tar_6' {'6'};
%      'tar_7' {'7'};
      %'tar_8' {'8'};
      };

triggers_64 = {'begin' {'64'}};
epochtime   = [-5 2]; % Epoch for time frequency analysis ERP 

artcutoff   = 12;         % Standard for automatically cutting off the artifacts with fieldtrip 12

trigger_subtract = [];    % depending on physical lab settings, sometimes weird high numbers get added to the trigger values specified in your experiment script
inspect_chans = true;     % if true, pauses function and shows figures with topomaps of variance, to highlight bad channels
%% Epoch the data

EEGc = EEG;



if reject_prctile ==1
    EEG = pop_epoch( EEGc, [triggers{:,2}],[-2 5]);
    ele_rejet_trial=[];
    channel_voltage=[];
    for n = 1:EEG.nbchan
        ele_data = squeeze(EEG.data(n,:,:));
    
        ele_voltage = mean(ele_data,1);
        sortedMeanVoltage = sort(ele_voltage);
        Q1 = prctile(sortedMeanVoltage, 25);
        Q3 = prctile(sortedMeanVoltage, 75);
        
 
        w = 2.3; % 
        threshold = Q3 + w*(Q3 - Q1);
        outlierTrials = find(ele_voltage > threshold);
        ele_rejet_trial(n) = length(outlierTrials);
        channel_voltage(n)=max(sortedMeanVoltage);
    end
    
    ele_voltage = mean(channel_voltage,1);
    sortedMeanVoltage = sort(ele_voltage);
    Q1 = prctile(sortedMeanVoltage, 25);
    Q3 = prctile(sortedMeanVoltage, 75);
    
    % Step 3: 
    w = 2.3; % 
    threshold = Q3 + w*(Q3 - Q1);
    outlier_channel = find(ele_voltage > threshold);

    outlier_channel_name = ele_refernce_labels(outlier_channel);
    
    reject_path = [reject_channel_folder filesep filename(1:end-4)];
    save(reject_path,'outlier_channel_name','all_rejcet_channel')

end
outlier_channel=[];
if read_noise_chhanel==1
    outlier_channel=[];
    for x =1:length(outlier_channel_name)
        ele_name = outlier_channel_name{x};
        outlier_channel(x) = find(strcmpi(ele_refernce_labels,ele_name));
    end
end

EEGb  = pop_select(EEGc,'nochannel',outlier_channel);

if strcmpi(reference_condition,'bipolar')
    
ele_refernce_labels_clean = ele_refernce_labels;
ele_refernce_labels_clean(outlier_channel)=[];
end

search_folder = [ data_save_folde filesep '\commmon'];

if ~exist(search_folder)
    mkdir(search_folder)
end

EEG = pop_epoch( EEGb, [triggers{:,2}],[-2 5]);
data_path = [search_folder filesep filename(1:end-4)];
save(data_path,'EEG','-v7.3');

clc,clear


% 
