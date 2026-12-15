function props = calculate_cluster_properties(units_struct)
    % This function calculates various physiological properties for a group of neurons.
    % INPUT: units_struct - A struct array where each element is a neuron.
    % OUTPUT: props - A struct containing all the calculated metrics with corrected field names.
    
    props = struct(); % Initialize output struct
    
    % --- Return empty fields with CORRECT names if input is empty ---
    if isempty(units_struct)
        props.burstProp_all   = [];
        props.medianBurstProp = NaN;
        props.meanBurstProp   = NaN;
        props.burst15_all     = [];
        props.medianBurst15   = NaN;
        props.FR_all          = [];
        props.meanFR          = NaN;
        props.depth_all       = [];
        props.minDepth        = NaN;
        props.maxDepth        = NaN;
        props.medianDepth     = NaN;
        props.meanDepth       = NaN;
        props.moduleExtension = NaN;
        props.NUnits          = 0;
        props.hdmvl = NaN;
        props.gscore = NaN;
        props.si = NaN;
        return;
    end

    %% --- CALCULATE PROPERTIES AND ASSIGN TO CORRECTED FIELDS ---
    
    % --- Burstiness Calculation (Event-based, ISI < 7ms) ---
    num_units = numel(units_struct);
    burst_prop = zeros(num_units, 1);
    isi_threshold = 0.007; % 7 ms threshold
    
    for i = 1:num_units
        spk_times = units_struct(i).spikeTimes;
        spk_times = spk_times(:)'; % Ensure row vector for concatenation
        n_total_spikes = numel(spk_times);
        
        if n_total_spikes >= 2 
            isi = diff(spk_times);
            short_isi = (isi < isi_threshold);
            
            % Count burst events
            burst_starts = diff([0, short_isi]) == 1;
            n_burst_events = sum(burst_starts);
            
            % Count single spike events
            is_burst_spike = [false, short_isi] | [short_isi, false];
            n_single_events = sum(~is_burst_spike);
            
            % Calculate event proportion
            total_events = n_burst_events + n_single_events;
            if total_events > 0
                burst_prop(i) = n_burst_events / total_events;
            else
                burst_prop(i) = 0;
            end
        else
            burst_prop(i) = 0;
        end
    end
    
    props.burstProp_all   = burst_prop;
    props.medianBurstProp = median(burst_prop); 
    props.meanBurstProp   = mean(burst_prop);   
    
    % --- Other pre-calculated properties ---
    props.burst15_all   = extractfield(units_struct, 'burstScore15');
    props.medianBurst15 = median(props.burst15_all);
    
    props.FR_all = extractfield(units_struct, 'meanRate');
    props.meanFR = mean(props.FR_all); 
    
    % --- Depth and Module Extension ---
    props.depth_all       = extractfield(units_struct, 'depth');
    props.minDepth        = prctile(props.depth_all, 5);  
    props.maxDepth        = prctile(props.depth_all, 95); 
    props.medianDepth     = median(props.depth_all);      
    props.meanDepth       = mean(props.depth_all);        
    props.moduleExtension = props.maxDepth - props.minDepth;
    
    % --- Unit Count ---
    props.NUnits = num_units; 
    
    % --- Spatial properties ---
    props.hdmvl       = extractfield(units_struct, 'hdmvl');
    props.gscore      = extractfield(units_struct, 'gscore');
    props.si          = extractfield(units_struct, 'si');
end