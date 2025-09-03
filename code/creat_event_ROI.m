%% creat_event
% Rongqi lin
% 2021.1.23

function EEG = creat_event_ROI(EEG)
    for n=1:size(EEG.data,1)
               elelabel{n,1}=EEG.chanlocs(n).labels;
    end
    dc09=find(ismember(elelabel,[{'POL DC09'}])==1);      %找到dc02的导数
    dc10=find(ismember(elelabel,[{'POL DC10'}])==1);      %找到dc03的导数
    dc11=find(ismember(elelabel,[{'POL DC11'}])==1);      %找到dc04的导数
    dc12=find(ismember(elelabel,[{'POL DC12'}])==1);      %找到dc02的导数
    dc13=find(ismember(elelabel,[{'POL DC13'}])==1);      %找到dc03的导数
    dc14=find(ismember(elelabel,[{'POL DC14'}])==1);      %找到dc04的导数
    dc15=find(ismember(elelabel,[{'POL DC15'}])==1);      %找到dc02的导数
    dc16=find(ismember(elelabel,[{'POL DC16'}])==1);      %找到dc03的导数

 
    dc_channle = [dc09,dc10,dc11,dc12,dc13,dc14];

    channle_peak =cell(1,length(dc_channle));

    for dc_number = 1:length(dc_channle)

        channle_index = dc_channle(dc_number);
        data = EEG.data(channle_index,:);
        
        Z_data = zscore(EEG.data(channle_index,:));


        nomolize_data = Z_data/max(Z_data);
 
        nomolize_data(nomolize_data<0.6) = 0;
        %channle_1 = find(nomolize_data > 0.8);
        islands = bwconncomp( logical(nomolize_data) );
        clustNs = cellfun(@length,islands.PixelIdxList);
     
        for i = 1:length(islands.PixelIdxList)
            if i +1 <= length(islands.PixelIdxList)
                pre = islands.PixelIdxList{i}(1);
                post = islands.PixelIdxList{i+1}(1);
                diff = abs(pre - post);
                if diff <= 5
                    islands.PixelIdxList{i+1}(1) = islands.PixelIdxList{i}(1);
                end
                
            end
        end
        channle_1_dip = [];
        for i =1:length(clustNs)
            channle_1_dip(i) =islands.PixelIdxList{i}(1); 
        end
        channle_1_dip = unique(channle_1_dip);
           
        channle_1_peak_index = channle_1_dip(1,:);
        if dc_number==6
            channle_1_peak_index=[];
        end
        channle_peak{dc_number} = channle_1_peak_index;
    end
    trial_length = max(cellfun(@length,channle_peak));
    trigger = nan(length(dc_channle),trial_length);
    for dc_number = 1:length(dc_channle)
        trigger_data = channle_peak{dc_number};
        len = length(trigger_data);
        if len ==trial_length
            trigger(dc_number,:) = trigger_data;
        elseif  len ~=trial_length
            trigger(dc_number,1:len) = trigger_data;
            trigger(dc_number,len+1:end) = NaN;
        end
    end

%% Integrate time points within 5 ms
labels_number=1;
marker_copy = trigger;
code_time = unique(sort(trigger(:)));
code_time(isnan(code_time)) =[];
labels=[];
duration = 5;
npoint = EEG.srate/1000;
time_copy = code_time; % Backup
for i = 1:length(code_time)
    marker_1 = time_copy(i); 
    labels(i) = labels_number;
    if i+1 <= length(code_time)
        marker_2 = time_copy(i+1);
        distance = abs(marker_1-marker_2);
        if distance <= duration*npoint
            labels(i+1) = labels_number;
            else
            labels_number = labels_number+1;
        end
    end
end

%%
labels = labels';
for i =1:length(time_copy)
    marker_labels = labels(i);
    index = find(labels == marker_labels);
    if length(index)>1
        marker_begin = time_copy(index(1));
        marker_else = time_copy(index(2:end));
  
         [I,J] = find(ismember(trigger,marker_else));
        for number = 1:length(I)
            marker_copy(I(number),J(number)) = marker_begin;
        end
    end
end
trigger = marker_copy;
    
    
    
    
    
    
    
    

    clear erp
    channel_number = length(dc_channle);
    event_data = [2^0 2^1 2^2 2^3 2^4 2^5 2^6 2^7];
    event_data(channel_number+1:end) = [];
    code_time = unique(sort(trigger(:)));
    code_time(isnan(code_time)) =[];
    code_length = length(code_time);
    for i = 1:code_length
        code_spike = zeros(1,length(dc_channle));
        latency = code_time(i);
        [I,J] = find(trigger==latency);
        code_spike(I) = 1;
        event = event_data*code_spike';
       
        %event = 2^0*code_spike(1)+2^1*code_spike(2)+2^2*code_spike(3)+2^3*code_spike(4)+2^4*code_spike(5)+2^5*code_spike(6)+2^6*code_spike(7);%2^7*code_spike(8);
        %event_str = num2str(event)
        if isnan(latency)
            latency = 1;
        end
        erp(i).type=event;
        erp(i).duration = 1;
        erp(i).latency = latency;
        erp(i).code = 'Stimulus';
        erp(i).channel = 0;
        erp(i).bvtime = [];
        erp(i).urevent = 1;
    end
    mtable=tabulate([erp.type]);mtable(mtable(:,2)==0,:)=[];mtable=mtable(:,[1 2]);disp(mtable)
disp('Make sure the triggers and their number of ocurrence in the experiment make sense! If not press Ctrl+C, stop!')
    EEG.event = erp;
    EEG.urevent = EEG.event;
end