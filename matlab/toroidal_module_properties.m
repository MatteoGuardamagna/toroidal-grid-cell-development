%% TOROIDAL vs NON-TOROIDAL MODULE PROPERTIES AND INTER-MODULE SPACING
% Part 1: aggregate properties (burst proportion, depth, module extension,
%         firing rate, ...) of every cluster/module, split into toroidal and
%         non-toroidal using a manual classification list.
%         Run once with type = 1 (semichronic) and once with type ~= 1
%         (chronic): Parts 2 and 3 need both outputs.
% Part 2: compare toroidal vs non-toroidal modules (chronic + semichronic
%         pooled): boxcharts, median [IQR] and rank-sum tests.
% Part 3: spacing between co-recorded toroidal modules along the probe axis,
%         with a size-matched permutation test against chance.
%
% Input ([data here]):
%   <session folder>/cluster_results.mat   fields 'unitsClusterN' (units of module N)
%   toroidal_list_semichronic.mat / toroidal_list_chronic.mat
%                                          column 1 = 1 if the cluster is toroidal,
%                                          one entry per cluster, in the order the
%                                          clusters are processed below
% Output (in analysisPath):
%   ToroidalProperties{Semichronic,Chronic}.mat
%   NonToroidalProperties{Semichronic,Chronic}.mat
%   ToroidalModuleSpacing.mat, ToroidalModuleSpacing_perSession.csv
% External function: calculate_cluster_properties(units)  [data here]
% Requires: MATLAB R2020b+ (boxchart, local functions in scripts),
%           Statistics and Machine Learning Toolbox (ranksum, prctile).

%% PART 1 - Aggregate module properties (toroidal / non-toroidal)
clc; clear;

%% 1.1 Setup
type = 1; % 1 = semichronic; else chronic

if type == 1
    % Semichronic session folders (P8 x4, P9 x4, P10 x3, P11 x3, P12 x1)
    folders = {
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
    };
else
    % Chronic session folders (P10, P11, P12 for each of three chronic animals)
    folders = {
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
        '[data here]'
    };
end

% Path to the classification file and where to save final results
analysisPath = '[data here]';

if type == 1
    load(fullfile(analysisPath, 'toroidal_list_semichronic.mat')); % semichronic list
    is_toroidal = toroidal_list_semichronic(:,1); % data is in the first column
else
    load(fullfile(analysisPath, 'toroidal_list_chronic.mat')); % chronic list
    is_toroidal = toroidal_list_chronic(:,1); % data is in the first column
end

nFolders = length(folders);
max_modules = 8; % pre-allocated modules per session (nFolders x max_modules); adjust if needed

%% 1.2 Initialize storage
% Toroidal results
Torus.burstProp_all       = cell(nFolders, max_modules);
Torus.medianBurstProp     = nan(nFolders, max_modules);
Torus.meanBurstProp       = nan(nFolders, max_modules);
Torus.NUnits              = nan(nFolders, max_modules);
Torus.depth_all           = cell(nFolders, max_modules);
Torus.minDepth            = nan(nFolders, max_modules);
Torus.maxDepth            = nan(nFolders, max_modules);
Torus.medianDepth         = nan(nFolders, max_modules);
Torus.meanDepth           = nan(nFolders, max_modules);
Torus.moduleExtension     = nan(nFolders, max_modules);
Torus.burst15_all         = cell(nFolders, max_modules);
Torus.medianBurst15       = nan(nFolders, max_modules);
Torus.FR_all              = cell(nFolders, max_modules);
Torus.meanFR              = nan(nFolders, max_modules);

% Non-toroidal results
NonTorus = Torus; % same structure

%% 1.3 Aggregation loop
cluster_master_idx = 1; % master index for the 'is_toroidal' list
fprintf('Starting data aggregation across %d folders...\n', nFolders);

% Loop through each folder
for i = 1:nFolders
    current_folder = folders{i};
    fprintf('\nProcessing Folder %d/%d: %s\n', i, nFolders, current_folder);

    % Define and load the cluster results file
    results_file = fullfile(current_folder, 'cluster_results.mat');

    if ~isfile(results_file)
        warning('File "cluster_results.mat" not found in this folder. Skipping.');
        continue;
    end

    % Load data into a struct to avoid workspace clutter
    cluster_data = load(results_file);

    % Find all 'unitsCluster*' fields in the loaded data
    all_fields = fieldnames(cluster_data);
    unit_fields = all_fields(startsWith(all_fields, 'unitsCluster'));

    % Process each module found in the file
    for j = 1:length(unit_fields)
        field_name = unit_fields{j};
        % Extract module number. Module numbers in the files might start from 0
        % if 'unitsCluster0' exists. If so, mod_num will be 0.
        % The pre-allocation uses mod_num+1, which correctly handles 0-based
        % module numbers by putting them in the first column (index 1).
        mod_num = sscanf(field_name, 'unitsCluster%d');

        % Check if master index is out of bounds
        if cluster_master_idx > length(is_toroidal)
             error('Ran out of entries in the toroidal list. Check for mismatches between the number of clusters found and entries in toroidal_list_semichronic.mat.');
        end

        % Get the units for the current module
        current_units = cluster_data.(field_name);

        % Calculate properties using the helper function
        props = calculate_cluster_properties(current_units);

        % Classify and store results
        if is_toroidal(cluster_master_idx) == 1 % TOROIDAL cluster
            fprintf('  -> Module %d is TOROIDAL. Storing results.\n', mod_num);
            Torus.burstProp_all{i, mod_num+1}   = props.burstProp_all;
            Torus.medianBurstProp(i, mod_num+1) = props.medianBurstProp;
            Torus.meanBurstProp(i, mod_num+1)   = props.meanBurstProp;
            Torus.NUnits(i, mod_num+1)          = props.NUnits;
            Torus.depth_all{i, mod_num+1}       = props.depth_all;
            Torus.minDepth(i, mod_num+1)        = props.minDepth;
            Torus.maxDepth(i, mod_num+1)        = props.maxDepth;
            Torus.medianDepth(i, mod_num+1)     = props.medianDepth;
            Torus.meanDepth(i, mod_num+1)       = props.meanDepth;
            Torus.moduleExtension(i, mod_num+1) = props.moduleExtension;
            Torus.burst15_all{i, mod_num+1}     = props.burst15_all;
            Torus.medianBurst15(i, mod_num+1)   = props.medianBurst15;
            Torus.FR_all{i, mod_num+1}          = props.FR_all;
            Torus.meanFR(i, mod_num+1)          = props.meanFR;

        else % NON-TOROIDAL cluster
            fprintf('  -> Module %d is NON-TOROIDAL. Storing results.\n', mod_num);
            NonTorus.burstProp_all{i, mod_num+1}   = props.burstProp_all;
            NonTorus.medianBurstProp(i, mod_num+1) = props.medianBurstProp;
            NonTorus.meanBurstProp(i, mod_num+1)   = props.meanBurstProp;
            NonTorus.NUnits(i, mod_num+1)          = props.NUnits;
            NonTorus.depth_all{i, mod_num+1}       = props.depth_all;
            NonTorus.minDepth(i, mod_num+1)        = props.minDepth;
            NonTorus.maxDepth(i, mod_num+1)        = props.maxDepth;
            NonTorus.medianDepth(i, mod_num+1)     = props.medianDepth;
            NonTorus.meanDepth(i, mod_num+1)       = props.meanDepth;
            NonTorus.moduleExtension(i, mod_num+1) = props.moduleExtension;
            NonTorus.burst15_all{i, mod_num+1}     = props.burst15_all;
            NonTorus.medianBurst15(i, mod_num+1)   = props.medianBurst15;
            NonTorus.FR_all{i, mod_num+1}          = props.FR_all;
            NonTorus.meanFR(i, mod_num+1)          = props.meanFR;
        end

        % Increment the master index for the next cluster
        cluster_master_idx = cluster_master_idx + 1;
    end
end

%% 1.4 Save results
cd(analysisPath);

if type == 1
    % Save results into two separate files using the '-struct' flag
    save('ToroidalPropertiesSemichronic.mat', '-struct', 'Torus');
    save('NonToroidalPropertiesSemichronic.mat', '-struct', 'NonTorus');
    fprintf('\n\n✅ Aggregation complete! Results saved to:\n');
    fprintf('%s\n', fullfile(analysisPath, 'ToroidalPropertiesSemichronic.mat'));
    fprintf('%s\n', fullfile(analysisPath, 'NonToroidalPropertiesSemichronic.mat'));

else
    % Save results into two separate files using the '-struct' flag
    save('ToroidalPropertiesChronic.mat', '-struct', 'Torus');
    save('NonToroidalPropertiesChronic.mat', '-struct', 'NonTorus');
    fprintf('\n\n✅ Aggregation complete! Results saved to:\n');
    fprintf('%s\n', fullfile(analysisPath, 'ToroidalPropertiesChronic.mat'));
    fprintf('%s\n', fullfile(analysisPath, 'NonToroidalPropertiesChronic.mat'));

end


%% PART 2 - Toroidal vs non-toroidal properties (chronic + semichronic combined)
clear, clc
close all

%% 2.1 Load and combine chronic and semichronic data
% Path where the aggregated data files are saved
analysisPath = '[data here]';

% Load Chronic data
torus_chronic_loaded = load(fullfile(analysisPath, 'ToroidalPropertiesChronic.mat'));
notorus_chronic_loaded = load(fullfile(analysisPath, 'NonToroidalPropertiesChronic.mat'));

% Load Semichronic data
torus_semichronic_loaded = load(fullfile(analysisPath, 'ToroidalPropertiesSemichronic.mat'));
notorus_semichronic_loaded = load(fullfile(analysisPath, 'NonToroidalPropertiesSemichronic.mat'));

% Access the actual data structs
TorusChronic = torus_chronic_loaded;
NonTorusChronic = notorus_chronic_loaded;
TorusSemichronic = torus_semichronic_loaded;
NonTorusSemichronic = notorus_semichronic_loaded;

% Initialize combined structs
TorusCombined = struct();
NonTorusCombined = struct();

% Get all field names from one of the structs (assuming they are consistent)
fields = fieldnames(TorusChronic);

for i = 1:numel(fields)
    fieldName = fields{i};

    % Ensure the field exists and is numeric in both chronic and semichronic structs
    if isfield(TorusSemichronic, fieldName) && isnumeric(TorusChronic.(fieldName)) && isnumeric(TorusSemichronic.(fieldName)) && ...
       isfield(NonTorusSemichronic, fieldName) && isnumeric(NonTorusChronic.(fieldName)) && isnumeric(NonTorusSemichronic.(fieldName))

        % Get sizes to handle potential column mismatch (different number of modules)
        sizeChronicTorus = size(TorusChronic.(fieldName));
        sizeSemichronicTorus = size(TorusSemichronic.(fieldName));
        sizeChronicNonTorus = size(NonTorusChronic.(fieldName));
        sizeSemichronicNonTorus = size(NonTorusSemichronic.(fieldName));

        % Determine max columns for padding
        maxColsTorus = max(sizeChronicTorus(2), sizeSemichronicTorus(2));
        maxColsNonTorus = max(sizeChronicNonTorus(2), sizeSemichronicNonTorus(2));

        % Pad Toroidal data if column count differs
        if sizeChronicTorus(2) < maxColsTorus
            paddedChronicTorus = nan(sizeChronicTorus(1), maxColsTorus);
            paddedChronicTorus(:, 1:sizeChronicTorus(2)) = TorusChronic.(fieldName);
        else
            paddedChronicTorus = TorusChronic.(fieldName);
        end

        if sizeSemichronicTorus(2) < maxColsTorus
            paddedSemichronicTorus = nan(sizeSemichronicTorus(1), maxColsTorus);
            paddedSemichronicTorus(:, 1:sizeSemichronicTorus(2)) = TorusSemichronic.(fieldName);
        else
            paddedSemichronicTorus = TorusSemichronic.(fieldName);
        end

        % Concatenate Toroidal data
        TorusCombined.(fieldName) = [paddedChronicTorus; paddedSemichronicTorus];

        % Pad Non-Toroidal data if column count differs
        if sizeChronicNonTorus(2) < maxColsNonTorus
            paddedChronicNonTorus = nan(sizeChronicNonTorus(1), maxColsNonTorus);
            paddedChronicNonTorus(:, 1:sizeChronicNonTorus(2)) = NonTorusChronic.(fieldName);
        else
            paddedChronicNonTorus = NonTorusChronic.(fieldName);
        end

        if sizeSemichronicNonTorus(2) < maxColsNonTorus
            paddedSemichronicNonTorus = nan(sizeSemichronicNonTorus(1), maxColsNonTorus);
            paddedSemichronicNonTorus(:, 1:sizeSemichronicNonTorus(2)) = NonTorusSemichronic.(fieldName);
        else
            paddedSemichronicNonTorus = NonTorusSemichronic.(fieldName);
        end

        % Concatenate Non-Toroidal data
        NonTorusCombined.(fieldName) = [paddedChronicNonTorus; paddedSemichronicNonTorus];
    else
        warning('Field ''%s'' not found or not numeric in one of the structs. Skipping combination for this field.', fieldName);
    end
end

% The rest of this part uses the combined structs
Torus = TorusCombined;
NonTorus = NonTorusCombined;

% Categories for the boxchart (categorical X-data)
group_labels = categorical({'Toroidal', 'Non-Toroidal'});

%% 2.2 Plot 1 - Number of Units
current_torus_matrix = Torus.NUnits;
current_notorus_matrix = NonTorus.NUnits;
title_str = 'Number of Units';
y_label_str = 'Number of Units';

figure('Name', title_str);
hold on;

% Flatten the matrices into single vectors, removing NaNs
all_torus_values = current_torus_matrix(:);
all_torus_values = all_torus_values(~isnan(all_torus_values));

all_notorus_values = current_notorus_matrix(:);
all_notorus_values = all_notorus_values(~isnan(all_notorus_values));

% Create the X-data as a categorical array
x_group_data = [repmat(group_labels(1), size(all_torus_values)); ...
                repmat(group_labels(2), size(all_notorus_values))];

% Combine the Y-data
y_plot_data = [all_torus_values; all_notorus_values];

% Create the boxchart using categorical X-data
b = boxchart(x_group_data, y_plot_data);
xlabel('Module Type');
ylabel(y_label_str);
title(title_str);
grid on;
hold off;

% Stats: median & IQR + rank-sum test
fprintf('\n--- Statistics for %s ---\n', title_str);
if ~isempty(all_torus_values)
    median_torus = median(all_torus_values);
    q1_torus = prctile(all_torus_values, 25);
    q3_torus = prctile(all_torus_values, 75);
    fprintf('Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_torus, q1_torus, q3_torus);
else
    fprintf('Toroidal: No valid data.\n');
end

if ~isempty(all_notorus_values)
    median_notorus = median(all_notorus_values);
    q1_notorus = prctile(all_notorus_values, 25);
    q3_notorus = prctile(all_notorus_values, 75);
    fprintf('Non-Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_notorus, q1_notorus, q3_notorus);
else
    fprintf('Non-Toroidal: No valid data.\n');
end

% Rank-sum test
if ~isempty(all_torus_values) && ~isempty(all_notorus_values)
    [p, h, stats] = ranksum(all_torus_values, all_notorus_values);
    fprintf('Rank-sum test (Toroidal vs Non-Toroidal): p = %.4f\n', p);

    if isfield(stats, 'zval')
        fprintf('  Z-value = %.4f\n', stats.zval);
    end

    if h == 1
        fprintf('  --> Statistically significant difference (alpha = 0.05)\n');
    else
        fprintf('  --> No statistically significant difference (alpha = 0.05)\n');
    end
else
    fprintf('  Cannot perform rank-sum test due to insufficient data.\n');
end

%% 2.3 Plot 2 - Median Burst Proportion
current_torus_matrix = Torus.medianBurstProp;
current_notorus_matrix = NonTorus.medianBurstProp;
title_str = 'Median Burst Proportion';
y_label_str = 'Median Burst Proportion';

figure('Name', title_str);
hold on;

all_torus_values = current_torus_matrix(:);
all_torus_values = all_torus_values(~isnan(all_torus_values));

all_notorus_values = current_notorus_matrix(:);
all_notorus_values = all_notorus_values(~isnan(all_notorus_values));

x_group_data = [repmat(group_labels(1), size(all_torus_values)); ...
                repmat(group_labels(2), size(all_notorus_values))];

y_plot_data = [all_torus_values; all_notorus_values];

b = boxchart(x_group_data, y_plot_data);
xlabel('Module Type');
ylabel(y_label_str);
title(title_str);
grid on;
hold off;

% Stats: median & IQR + rank-sum test
fprintf('\n--- Statistics for %s ---\n', title_str);
if ~isempty(all_torus_values)
    median_torus = median(all_torus_values);
    q1_torus = prctile(all_torus_values, 25);
    q3_torus = prctile(all_torus_values, 75);
    fprintf('Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_torus, q1_torus, q3_torus);
else
    fprintf('Toroidal: No valid data.\n');
end

if ~isempty(all_notorus_values)
    median_notorus = median(all_notorus_values);
    q1_notorus = prctile(all_notorus_values, 25);
    q3_notorus = prctile(all_notorus_values, 75);
    fprintf('Non-Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_notorus, q1_notorus, q3_notorus);
else
    fprintf('Non-Toroidal: No valid data.\n');
end

% Rank-sum test
if ~isempty(all_torus_values) && ~isempty(all_notorus_values)
    [p_burst, h, statsBP] = ranksum(all_torus_values, all_notorus_values);
    fprintf('Rank-sum test (Toroidal vs Non-Toroidal): p = %.4f\n', p_burst);

    if isfield(statsBP, 'zval')
        fprintf('  Z-value = %.4f\n', statsBP.zval);
    end

    if h == 1
        fprintf('  --> Statistically significant difference (alpha = 0.05)\n');
    else
        fprintf('  --> No statistically significant difference (alpha = 0.05)\n');
    end
else
    fprintf('  Cannot perform rank-sum test due to insufficient data.\n');
end

%% 2.4 Plot 3 - Module Extension
current_torus_matrix = Torus.moduleExtension;
current_notorus_matrix = NonTorus.moduleExtension;
title_str = 'Module Extension';
y_label_str = 'Module Extension (microns)';

figure('Name', title_str);
hold on;

all_torus_values = current_torus_matrix(:);
all_torus_values = all_torus_values(~isnan(all_torus_values));

all_notorus_values = current_notorus_matrix(:);
all_notorus_values = all_notorus_values(~isnan(all_notorus_values));

x_group_data = [repmat(group_labels(1), size(all_torus_values)); ...
                repmat(group_labels(2), size(all_notorus_values))];

y_plot_data = [all_torus_values; all_notorus_values];

b = boxchart(x_group_data, y_plot_data);
xlabel('Module Type');
ylabel(y_label_str);
title(title_str);
grid on;
hold off;

% Stats: median & IQR + rank-sum test
fprintf('\n--- Statistics for %s ---\n', title_str);
if ~isempty(all_torus_values)
    median_torus = median(all_torus_values);
    q1_torus = prctile(all_torus_values, 25);
    q3_torus = prctile(all_torus_values, 75);
    fprintf('Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_torus, q1_torus, q3_torus);
else
    fprintf('Toroidal: No valid data.\n');
end

if ~isempty(all_notorus_values)
    median_notorus = median(all_notorus_values);
    q1_notorus = prctile(all_notorus_values, 25);
    q3_notorus = prctile(all_notorus_values, 75);
    fprintf('Non-Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_notorus, q1_notorus, q3_notorus);
else
    fprintf('Non-Toroidal: No valid data.\n');
end

% Rank-sum test
if ~isempty(all_torus_values) && ~isempty(all_notorus_values)
    [p_ext, h, statsME] = ranksum(all_torus_values, all_notorus_values);
    fprintf('Rank-sum test (Toroidal vs Non-Toroidal): p = %.4f\n', p_ext);

    if isfield(statsME, 'zval')
        fprintf('  Z-value = %.4f\n', statsME.zval);
    end

    if h == 1
        fprintf('  --> Statistically significant difference (alpha = 0.05)\n');
    else
        fprintf('  --> No statistically significant difference (alpha = 0.05)\n');
    end
else
    fprintf('  Cannot perform rank-sum test due to insufficient data.\n');
end

%% 2.5 Plot 4 - Median Burst Score 15
current_torus_matrix = Torus.medianBurst15;
current_notorus_matrix = NonTorus.medianBurst15;
title_str = 'Median Burst Score 15';
y_label_str = 'Median Burst Score 15';

figure('Name', title_str);
hold on;

all_torus_values = current_torus_matrix(:);
all_torus_values = all_torus_values(~isnan(all_torus_values));

all_notorus_values = current_notorus_matrix(:);
all_notorus_values = all_notorus_values(~isnan(all_notorus_values));

x_group_data = [repmat(group_labels(1), size(all_torus_values)); ...
                repmat(group_labels(2), size(all_notorus_values))];

y_plot_data = [all_torus_values; all_notorus_values];

b = boxchart(x_group_data, y_plot_data);
xlabel('Module Type');
ylabel(y_label_str);
title(title_str);
grid on;
hold off;

% Stats: median & IQR + rank-sum test
fprintf('\n--- Statistics for %s ---\n', title_str);
if ~isempty(all_torus_values)
    median_torus = median(all_torus_values);
    q1_torus = prctile(all_torus_values, 25);
    q3_torus = prctile(all_torus_values, 75);
    fprintf('Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_torus, q1_torus, q3_torus);
else
    fprintf('Toroidal: No valid data.\n');
end

if ~isempty(all_notorus_values)
    median_notorus = median(all_notorus_values);
    q1_notorus = prctile(all_notorus_values, 25);
    q3_notorus = prctile(all_notorus_values, 75);
    fprintf('Non-Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_notorus, q1_notorus, q3_notorus);
else
    fprintf('Non-Toroidal: No valid data.\n');
end

% Rank-sum test
if ~isempty(all_torus_values) && ~isempty(all_notorus_values)
    [p, h, stats] = ranksum(all_torus_values, all_notorus_values);
    fprintf('Rank-sum test (Toroidal vs Non-Toroidal): p = %.4f\n', p);

    if isfield(stats, 'zval')
        fprintf('  Z-value = %.4f\n', stats.zval);
    end

    if h == 1
        fprintf('  --> Statistically significant difference (alpha = 0.05)\n');
    else
        fprintf('  --> No statistically significant difference (alpha = 0.05)\n');
    end
else
    fprintf('  Cannot perform rank-sum test due to insufficient data.\n');
end

%% 2.6 Plot 5 - Mean Firing Rate
current_torus_matrix = Torus.meanFR;
current_notorus_matrix = NonTorus.meanFR;
title_str = 'Mean Firing Rate';
y_label_str = 'Mean Firing Rate (Hz)';

figure('Name', title_str);
hold on;

all_torus_values = current_torus_matrix(:);
all_torus_values = all_torus_values(~isnan(all_torus_values));

all_notorus_values = current_notorus_matrix(:);
all_notorus_values = all_notorus_values(~isnan(all_notorus_values));

x_group_data = [repmat(group_labels(1), size(all_torus_values)); ...
                repmat(group_labels(2), size(all_notorus_values))];

y_plot_data = [all_torus_values; all_notorus_values];

b = boxchart(x_group_data, y_plot_data);
xlabel('Module Type');
ylabel(y_label_str);
title(title_str);
grid on;
hold off;

% Stats: median & IQR + rank-sum test
fprintf('\n--- Statistics for %s ---\n', title_str);
if ~isempty(all_torus_values)
    median_torus = median(all_torus_values);
    q1_torus = prctile(all_torus_values, 25);
    q3_torus = prctile(all_torus_values, 75);
    fprintf('Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_torus, q1_torus, q3_torus);
else
    fprintf('Toroidal: No valid data.\n');
end

if ~isempty(all_notorus_values)
    median_notorus = median(all_notorus_values);
    q1_notorus = prctile(all_notorus_values, 25);
    q3_notorus = prctile(all_notorus_values, 75);
    fprintf('Non-Toroidal: Median = %.4f [IQR: %.4f - %.4f]\n', median_notorus, q1_notorus, q3_notorus);
else
    fprintf('Non-Toroidal: No valid data.\n');
end

% Rank-sum test
if ~isempty(all_torus_values) && ~isempty(all_notorus_values)
    [p_fr, h, statsFR] = ranksum(all_torus_values, all_notorus_values);
    fprintf('Rank-sum test (Toroidal vs Non-Toroidal): p = %.4f\n', p_fr);

    if isfield(statsFR, 'zval')
        fprintf('  Z-value = %.4f\n', statsFR.zval);
    end

    if h == 1
        fprintf('  --> Statistically significant difference (alpha = 0.05)\n');
    else
        fprintf('  --> No statistically significant difference (alpha = 0.05)\n');
    end
else
    fprintf('  Cannot perform rank-sum test due to insufficient data.\n');
end


%% PART 3 - Inter-module spacing of TOROIDAL clusters + permutation test against chance
%
% Anatomical centre of mass of each module (meanDepth, from the probe/shank
% positions of its constituent units) is used to measure how far apart
% co-recorded modules sit along the probe axis.
%
% Chronic and semichronic recordings are pooled: every session (one folder =
% one row of the aggregated matrices) contributes its own within-session gaps,
% and those gaps are combined into a single grand estimate. Spacing is NEVER
% computed across sessions - different probes/insertions share no depth
% reference.
%
% NULL MODEL
% Within each session, the units belonging to the toroidal modules are pooled
% and randomly re-partitioned into groups of exactly the same sizes as the real
% modules. Each surrogate group gets a centre of mass, the groups are sorted by
% depth, and the mean adjacent gap is recomputed. Repeating this builds the
% distribution of spacing expected if module identity carried no anatomical
% information, holding session, unit depths and module sizes fixed.
%
% Requires: ToroidalProperties{Chronic,Semichronic}.mat from Part 1
%           (needs both meanDepth and depth_all).

clear; clc; close all;

%% 3.1 Setup
analysisPath = '[data here]';

depthField    = 'meanDepth';   % 'meanDepth' (centre of mass) or 'medianDepth'
compareNonTor = true;          % also analyse non-toroidal modules
nPerm         = 10000;         % permutations
rngSeed       = 42;            % reproducibility
saveOutputs   = true;

%% 3.2 Load and pool chronic + semichronic
TorChr  = load(fullfile(analysisPath, 'ToroidalPropertiesChronic.mat'));
TorSemi = load(fullfile(analysisPath, 'ToroidalPropertiesSemichronic.mat'));

torDepth = local_stackPad(TorChr.(depthField), TorSemi.(depthField));
torUnits = local_stackPadCell(TorChr.depth_all, TorSemi.depth_all);

sessionType = [ones(size(TorChr.(depthField),1),1); ...
               2*ones(size(TorSemi.(depthField),1),1)];   % 1 = chronic, 2 = semichronic

if compareNonTor
    NonChr  = load(fullfile(analysisPath, 'NonToroidalPropertiesChronic.mat'));
    NonSemi = load(fullfile(analysisPath, 'NonToroidalPropertiesSemichronic.mat'));
    nonDepth = local_stackPad(NonChr.(depthField), NonSemi.(depthField));
    nonUnits = local_stackPadCell(NonChr.depth_all, NonSemi.depth_all);
end

%% 3.3 Observed spacing
Tor = local_spacing(torDepth);
if compareNonTor
    Non = local_spacing(nonDepth);
end

% Headline combined estimate
fprintf('==========================================================\n');
fprintf(' TOROIDAL MODULE SPACING - chronic + semichronic combined\n');
fprintf('==========================================================\n');
fprintf('Sessions contributing (>=2 toroidal modules): %d of %d\n', ...
    Tor.nSessionsWithPairs, numel(Tor.nModules));
fprintf('Toroidal modules total                     : %d\n', sum(Tor.nModules));
fprintf('Adjacent gaps total                        : %d\n\n', numel(Tor.adjacent));

grandMean_pooled  = mean(Tor.adjacent);
grandMean_session = mean(Tor.sessionMeanAdj, 'omitnan');

fprintf('>>> AVERAGE SPACING = %.1f microns  (pooled over all gaps)\n', grandMean_pooled);
fprintf('>>> AVERAGE SPACING = %.1f microns  (mean of per-session means)\n\n', grandMean_session);

local_describe('Adjacent spacing, all gaps pooled', Tor.adjacent, 'microns');
local_describe('Adjacent spacing, per-session means', Tor.sessionMeanAdj(~isnan(Tor.sessionMeanAdj)), 'microns');
local_describe('Pairwise spacing, all module pairs', Tor.pairwise, 'microns');

% Sanity check that the two recording types are not wildly different before
% treating the combined number as one population.
chrGaps  = Tor.adjacent(sessionType(Tor.pairSession) == 1);
semiGaps = Tor.adjacent(sessionType(Tor.pairSession) == 2);
fprintf('\nBy preparation (check before pooling):\n');
fprintf('  Chronic     : n = %3d gaps, median = %.1f microns\n', numel(chrGaps),  median(chrGaps));
fprintf('  Semichronic : n = %3d gaps, median = %.1f microns\n', numel(semiGaps), median(semiGaps));
if ~isempty(chrGaps) && ~isempty(semiGaps)
    p_prep = ranksum(chrGaps, semiGaps);
    fprintf('  Rank-sum chronic vs semichronic: p = %.4f\n', p_prep);
end

%% 3.4 Permutation test vs chance
fprintf('\n==========================================================\n');
fprintf(' PERMUTATION TEST (%d shuffles, size-matched, within session)\n', nPerm);
fprintf('==========================================================\n');

PT = local_permTest(torUnits, nPerm, rngSeed);
local_reportPerm('TOROIDAL', PT);

if compareNonTor
    PTn = local_permTest(nonUnits, nPerm, rngSeed);
    local_reportPerm('NON-TOROIDAL', PTn);
end

%% 3.5 Plots
% 1. Null distribution vs observed
figure('Name','Permutation test - toroidal spacing');
histogram(PT.nullSessionMean, 'BinMethod','fd', 'FaceColor',[0.65 0.65 0.65], 'EdgeColor','none');
hold on;
xline(PT.obsSessionMean, 'r-', 'LineWidth',2, 'Label','observed');
xline(prctile(PT.nullSessionMean,95), 'k--', 'LineWidth',1.2, 'Label','95th pct of null');
hold off;
xlabel('Mean adjacent spacing, session-weighted (microns)'); ylabel('Count');
title(sprintf('Observed vs size-matched shuffle (p = %.4g)', PT.pSessionMean));
grid on;

% Consistency check: spacing recomputed from depth_all should reproduce the
% value derived from the stored meanDepth. Large discrepancies mean depth_all
% and meanDepth were built from different unit sets.
discrep = max(abs(PT.obsPerSession - Tor.sessionMeanAdj), [], 'omitnan');
fprintf('\nMax per-session discrepancy (depth_all vs %s): %.4f microns\n', depthField, discrep);

% 2. Per-session observed vs null
figure('Name','Per-session observed vs null');
valid = find(~isnan(PT.obsPerSession));
hold on;
for k = 1:numel(valid)
    r = valid(k);
    nd = PT.nullPerSession(r,:);
    plot([k k], prctile(nd,[2.5 97.5]), '-', 'Color',[0.7 0.7 0.7], 'LineWidth',3);
    plot(k, median(nd), 'o', 'MarkerFaceColor',[0.4 0.4 0.4], 'MarkerEdgeColor','none');
    plot(k, PT.obsPerSession(r), 'o', 'MarkerFaceColor',[0.85 0.2 0.2], 'MarkerEdgeColor','k', 'MarkerSize',7);
end
hold off;
xlabel('Session (with >=2 toroidal modules)');
ylabel('Mean adjacent spacing (microns)');
title('Red = observed, grey = shuffled null (median, 95% CI)');
xticks(1:numel(valid)); xticklabels(string(valid)); grid on;

% 3. Distribution of observed gaps
figure('Name','Toroidal adjacent spacing');
histogram(Tor.adjacent, 'BinMethod','fd', 'FaceColor',[0.2 0.4 0.7]);
xline(mean(Tor.adjacent), 'r-',  'LineWidth',1.5, 'Label','mean');
xline(median(Tor.adjacent),'k--','LineWidth',1.5, 'Label','median');
xlabel(sprintf('Adjacent module spacing (microns, %s)', depthField));
ylabel('Count'); title('Spacing between consecutive toroidal modules'); grid on;

% 4. Toroidal vs non-toroidal
if compareNonTor && ~isempty(Non.adjacent)
    figure('Name','Spacing by module type');
    grp = [repmat(categorical({'Toroidal'}),     size(Tor.adjacent)); ...
           repmat(categorical({'Non-Toroidal'}), size(Non.adjacent))];
    boxchart(grp, [Tor.adjacent; Non.adjacent]);
    ylabel('Adjacent module spacing (microns)'); xlabel('Module type');
    title('Inter-module spacing'); grid on;

    [p_tn, h_tn, st_tn] = ranksum(Tor.adjacent, Non.adjacent);
    fprintf('\nRank-sum, adjacent spacing Toroidal vs Non-Toroidal: p = %.4f\n', p_tn);
    if isfield(st_tn,'zval'); fprintf('  Z = %.4f\n', st_tn.zval); end
    if h_tn; fprintf('  --> significant (alpha = 0.05)\n');
    else;     fprintf('  --> not significant (alpha = 0.05)\n'); end
end

% 5. Per-session module positions
figure('Name','Toroidal module depths per session');
hold on;
for r = 1:numel(Tor.perSession)
    d = Tor.perSession{r};
    if isempty(d); continue; end
    if numel(d) >= 2
        plot([r r], [min(d) max(d)], '-', 'Color',[0.6 0.6 0.6]);
    end
    plot(repmat(r, size(d)), d, 'o', 'MarkerFaceColor',[0.2 0.4 0.7], ...
        'MarkerEdgeColor','k', 'MarkerSize',6);
end
hold off;
xlabel('Session index'); ylabel(sprintf('Module %s (microns)', depthField));
title('Toroidal module centres of mass, by session'); grid on;

%% 3.6 Save
if saveOutputs
    ToroidalSpacing             = Tor;
    ToroidalSpacing.depthField  = depthField;
    ToroidalSpacing.sessionType = sessionType;
    ToroidalSpacing.grandMean_pooledGaps    = grandMean_pooled;
    ToroidalSpacing.grandMean_sessionMeans  = grandMean_session;
    ToroidalSpacing.perm                    = PT;
    save(fullfile(analysisPath,'ToroidalModuleSpacing.mat'), '-struct', 'ToroidalSpacing');

    T = table((1:numel(Tor.nModules))', sessionType, Tor.nModules, ...
              Tor.sessionMeanAdj, Tor.sessionMinAdj, Tor.sessionMaxAdj, Tor.sessionRange, ...
              PT.obsPerSession, PT.nullMedianPerSession, PT.pPerSession, PT.zPerSession, ...
        'VariableNames', {'session','type_1chr_2semi','nToroidalModules', ...
                          'meanAdjSpacing','minAdjSpacing','maxAdjSpacing','depthRange', ...
                          'obsSpacing','nullMedianSpacing','p_perm','z_perm'});
    writetable(T, fullfile(analysisPath,'ToroidalModuleSpacing_perSession.csv'));

    fprintf('\nSaved:\n  %s\n  %s\n', ...
        fullfile(analysisPath,'ToroidalModuleSpacing.mat'), ...
        fullfile(analysisPath,'ToroidalModuleSpacing_perSession.csv'));
end


%% LOCAL FUNCTIONS (used by Part 3)

function M = local_stackPad(A, B)
% Vertically concatenate two numeric matrices, NaN-padding to the wider one.
maxCols = max(size(A,2), size(B,2));
Ap = nan(size(A,1), maxCols); Ap(:,1:size(A,2)) = A;
Bp = nan(size(B,1), maxCols); Bp(:,1:size(B,2)) = B;
M = [Ap; Bp];
end

function C = local_stackPadCell(A, B)
% Same, for cell arrays of per-unit depth vectors (pad with empty cells).
maxCols = max(size(A,2), size(B,2));
Ap = cell(size(A,1), maxCols); Ap(:,1:size(A,2)) = A;
Bp = cell(size(B,1), maxCols); Bp(:,1:size(B,2)) = B;
C = [Ap; Bp];
end

function S = local_spacing(depthMat)
% Per-session spacing between module centres of mass.
nSess = size(depthMat,1);

S.perSession     = cell(nSess,1);
S.nModules       = zeros(nSess,1);
S.sessionMeanAdj = nan(nSess,1);
S.sessionMinAdj  = nan(nSess,1);
S.sessionMaxAdj  = nan(nSess,1);
S.sessionRange   = nan(nSess,1);
S.adjacent       = [];
S.pairwise       = [];
S.pairSession    = [];

for r = 1:nSess
    d = sort(depthMat(r, ~isnan(depthMat(r,:)))', 'ascend');

    S.perSession{r} = d;
    S.nModules(r)   = numel(d);
    if numel(d) < 2; continue; end

    adj = diff(d);
    S.adjacent          = [S.adjacent; adj];
    S.pairSession       = [S.pairSession; repmat(r, numel(adj), 1)];
    S.sessionMeanAdj(r) = mean(adj);
    S.sessionMinAdj(r)  = min(adj);
    S.sessionMaxAdj(r)  = max(adj);
    S.sessionRange(r)   = d(end) - d(1);

    pw = abs(d - d.');
    S.pairwise = [S.pairwise; pw(triu(true(numel(d)),1))];
end

S.nSessionsWithPairs = sum(S.nModules >= 2);
end

function w = local_col(v)
% Flatten one module's stored unit depths to a NaN-free column vector.
if istable(v);  v = table2array(v); end
if iscell(v);   v = cell2mat(v(:)); end
v = double(v);
if ~isvector(v) && ~isempty(v)
    % stored as a matrix (e.g. [x depth] per unit) - take the last column,
    % which is the depth axis in the aggregation
    v = v(:, end);
end
w = v(:);
w = w(~isnan(w));
end

function P = local_permTest(unitCells, nPerm, rngSeed)
% Size-matched within-session shuffle of unit -> module assignment.
%
% For each session: pool the depths of all units belonging to that session's
% modules, randomly re-partition them into groups of the observed module sizes,
% take each group's centre of mass, sort, and average the adjacent gaps.

rng(rngSeed, 'twister');
nSess = size(unitCells,1);

P.nPerm                 = nPerm;
P.obsPerSession         = nan(nSess,1);
P.nullPerSession        = nan(nSess, nPerm);
P.nullMedianPerSession  = nan(nSess,1);
P.pPerSession           = nan(nSess,1);
P.zPerSession           = nan(nSess,1);
P.moduleSizes           = cell(nSess,1);

sumObsGaps = 0; nGaps = 0;
sumNullGaps = zeros(1, nPerm);

for r = 1:nSess
    row   = unitCells(r,:);
    keep  = ~cellfun(@isempty, row);
    if sum(keep) < 2; continue; end

    % force every cell to a clean column vector - depth_all mixes row and
    % column orientations, which breaks vertcat further down
    groups = cellfun(@local_col, row(keep), 'UniformOutput', false);
    sizes  = cellfun(@numel, groups);
    keep2  = sizes > 0;
    groups = groups(keep2); sizes = sizes(keep2);
    if numel(sizes) < 2; continue; end

    pool = vertcat(groups{:});
    N    = numel(pool);
    P.moduleSizes{r} = sizes;

    % Observed statistic, recomputed from unit depths for internal consistency
    obsMeans = cellfun(@mean, groups)';
    obsGaps  = diff(sort(obsMeans, 'ascend'));
    P.obsPerSession(r) = mean(obsGaps);

    sumObsGaps = sumObsGaps + sum(obsGaps);
    nGaps      = nGaps + numel(obsGaps);

    % Boundaries for splitting the shuffled pool into size-matched groups
    edges = [0, cumsum(sizes)];

    nullStat = nan(1, nPerm);
    for p = 1:nPerm
        shuffled = pool(randperm(N));
        gm = nan(numel(sizes),1);
        for g = 1:numel(sizes)
            gm(g) = mean(shuffled(edges(g)+1 : edges(g+1)));
        end
        gaps = diff(sort(gm, 'ascend'));
        nullStat(p) = mean(gaps);
        sumNullGaps(p) = sumNullGaps(p) + sum(gaps);
    end

    P.nullPerSession(r,:)       = nullStat;
    P.nullMedianPerSession(r)   = median(nullStat);
    % one-sided: is the real separation LARGER than chance?
    P.pPerSession(r) = (1 + sum(nullStat >= P.obsPerSession(r))) / (nPerm + 1);
    P.zPerSession(r) = (P.obsPerSession(r) - mean(nullStat)) / std(nullStat);
end

% ---- combined statistics across all sessions (chronic + semichronic) ----
% (a) gap-weighted: mean of every adjacent gap in the dataset
P.obsPooled  = sumObsGaps / nGaps;
P.nullPooled = sumNullGaps / nGaps;
P.pPooled    = (1 + sum(P.nullPooled >= P.obsPooled)) / (nPerm + 1);
P.zPooled    = (P.obsPooled - mean(P.nullPooled)) / std(P.nullPooled);
P.effectPooled = P.obsPooled / median(P.nullPooled);

% (b) session-weighted: mean across sessions of the per-session mean gap
P.obsSessionMean  = mean(P.obsPerSession, 'omitnan');
P.nullSessionMean = mean(P.nullPerSession, 1, 'omitnan');
P.pSessionMean    = (1 + sum(P.nullSessionMean >= P.obsSessionMean)) / (nPerm + 1);
P.zSessionMean    = (P.obsSessionMean - mean(P.nullSessionMean)) / std(P.nullSessionMean);

P.nSessionsTested = sum(~isnan(P.obsPerSession));
P.nGaps           = nGaps;
end

function local_reportPerm(label, P)
fprintf('\n--- %s ---\n', label);
fprintf('Sessions tested: %d   adjacent gaps: %d\n', P.nSessionsTested, P.nGaps);

fprintf('\n>>> Combined, session-weighted (matches "per-session means" above):\n');
fprintf('  observed    = %.1f microns\n', P.obsSessionMean);
fprintf('  null        = %.1f microns [95%%: %.1f - %.1f]\n', ...
    median(P.nullSessionMean), prctile(P.nullSessionMean,2.5), prctile(P.nullSessionMean,97.5));
fprintf('  ratio       = %.2fx chance\n', P.obsSessionMean / median(P.nullSessionMean));
fprintf('  Z           = %.2f\n', P.zSessionMean);
fprintf('  p (one-sided, observed > chance) = %s\n', local_pstr(P.pSessionMean, P.nPerm));

fprintf('\nCombined, gap-weighted (secondary):\n');
fprintf('  observed    = %.1f microns\n', P.obsPooled);
fprintf('  null        = %.1f microns [95%%: %.1f - %.1f]\n', ...
    median(P.nullPooled), prctile(P.nullPooled,2.5), prctile(P.nullPooled,97.5));
fprintf('  ratio       = %.2fx chance\n', P.effectPooled);
fprintf('  Z           = %.2f\n', P.zPooled);
fprintf('  p (one-sided, observed > chance) = %s\n', local_pstr(P.pPooled, P.nPerm));

valid = ~isnan(P.pPerSession);
fprintf('\nPer-session: %d of %d sessions individually p < 0.05\n', ...
    sum(P.pPerSession(valid) < 0.05), sum(valid));
end

function s = local_pstr(p, nPerm)
if p <= 1/(nPerm+1)
    s = sprintf('< %.2g (floor of %d permutations)', 1/(nPerm+1), nPerm);
else
    s = sprintf('%.4g', p);
end
end

function local_describe(label, v, units)
fprintf('\n%s\n', label);
if isempty(v)
    fprintf('  no valid data (need >=2 modules in a session)\n'); return;
end
fprintf('  n      = %d\n', numel(v));
fprintf('  mean   = %.1f +/- %.1f SD %s\n', mean(v), std(v), units);
fprintf('  median = %.1f [IQR: %.1f - %.1f] %s\n', ...
    median(v), prctile(v,25), prctile(v,75), units);
fprintf('  range  = %.1f - %.1f %s\n', min(v), max(v), units);
end