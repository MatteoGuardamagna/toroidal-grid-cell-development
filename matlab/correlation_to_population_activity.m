%% POPULATION ACTIVITY ACROSS DEVELOPMENT (P8-P12, 24 SESSIONS)
% Pairwise correlation (PCC) and synchrony (SYNC, correlation of each unit
% with the population activity) of simultaneously recorded units, compared
% across postnatal days.
%
% Part 1: all units of each session; group comparisons (P8-9 vs P10-12),
%         pairwise day comparisons (BH-FDR) and a Spearman trend test.

% Input (per session folder, [data here]):
%   results/D.mat        recording info (D.t = time vector, D.nt)
%   results/units.mat    struct 'units' (fields: spikeTimes, depth)
% Output : figures and statistics printed to the console.
% External function: permutationTest(sample1, sample2, nPerm, ...)  [data here]
% Requires: MATLAB R2020b+ (boxchart, sgtitle), Statistics and Machine
%           Learning Toolbox (ranksum, corr, ecdf), Parallel Computing
%           Toolbox (parfor, Part 2).
%
% Sessions: P8 = 1-4, P9 = 5-8, P10 = 9-14, P11 = 15-20, P12 = 21-24.

%% All units per session
clear, clc
close all

% Initialize results structure to store outputs for each BINN
Results = struct();

for BINN = 2
    fprintf('\n========================================\n');
    fprintf('PROCESSING BINN %d\n', BINN);
    fprintf('========================================\n');

    % Set bin size based on BINN
    switch BINN
        case 1
            binsize = 0.05; % 50ms
        case 2
            binsize = 0.1; % 100ms
        case 3
            binsize = 0.2; % 200ms
        case 4
            binsize = 0.5; % 500ms
        case 5
            binsize = 1; % 1000ms
    end

    % ---- 1.1 Initialize arrays ----
    total_sessions = 24;
    PCC_all = cell(1, total_sessions);
    PPC_median_all = zeros(1, total_sessions);
    SYNC_all = cell(1, total_sessions);
    SYNC_median_all = zeros(1, total_sessions);

    % ---- 1.2 PCC and SYNC for every session ----
    for ICX = 1:total_sessions

        switch ICX
            % P8 Sessions (1-4)
            case 1, cd '[data here]'
            case 2, cd '[data here]'
            case 3, cd '[data here]'
            case 4, cd '[data here]'

            % P9 Sessions (5-8)
            case 5, cd '[data here]'
            case 6, cd '[data here]'
            case 7, cd '[data here]'
            case 8, cd '[data here]'

            % P10 Sessions (9-14)
            case 9,  cd '[data here]'
            case 10, cd '[data here]'
            case 11, cd '[data here]'
            case 12, cd '[data here]'
            case 13, cd '[data here]'
            case 14, cd '[data here]'

            % P11 Sessions (15-20)
            case 15, cd '[data here]'
            case 16, cd '[data here]'
            case 17, cd '[data here]'
            case 18, cd '[data here]'
            case 19, cd '[data here]'
            case 20, cd '[data here]'

            % P12 Sessions (21-24)
            case 21, cd '[data here]'
            case 22, cd '[data here]'
            case 23, cd '[data here]'
            case 24, cd '[data here]'
        end

        cd([pwd '\results\']);

        % Load data with error handling
        try
            load('D.mat');
            load('units.mat');
        catch e
            warning('Failed to load files for ICX=%d: %s', ICX, e.message);
            continue;
        end

        timeRange = [0 D.nt];
        spk_countall = [];
        SMOOTH = 2;

        % Filter units for ICX == 1
        if ICX == 1
            IXX = find([units.depth] < 3500);
            units = units(IXX);
        end

        % Compute spike counts
        for ix = 1:numel(units)
            cell = units(ix).spikeTimes;
            timevec = D.t;
            tbin_edges = timevec(1):binsize:timevec(end);
            spk_count = histc(cell, tbin_edges);
            spk_count = spk_count(1:end-1);
            spk_countall(:, ix) = spk_count;
        end

        % Population vectors
        m_data_mean = mean(spk_countall, 2);
        m_data_sum = sum(spk_countall, 2);
        m_data_all = zscore(m_data_sum);
        m_data_all_smooth = smoothdata(m_data_all, "movmedian", SMOOTH);

        % PCC computation
        MTX = corrcoef(spk_countall);
        PPC_median = median(MTX, 'all');
        PPC = reshape(MTX, [], 1);
        PCC_all{ICX} = PPC;
        PPC_median_all(ICX) = PPC_median;

        % Synchrony computation
        binSize = binsize;
        numNeurons = length(units);
        all_spikes = [];
        for i = 1:numNeurons
            all_spikes = [all_spikes; units(i).spikeTimes(:)];
        end
        maxTime = max(all_spikes);
        edges = 0:binSize:maxTime;
        popVector = zeros(1, length(edges) - 1);
        neuronActivity = zeros(numNeurons, length(edges) - 1);
        for i = 1:numNeurons
            neuronActivity(i, :) = histcounts(units(i).spikeTimes, edges);
            popVector = popVector + neuronActivity(i, :);
        end
        synchronyIndex = zeros(1, numNeurons);
        for i = 1:numNeurons

            % zscore
            neuronActivity_z = zscore(neuronActivity, 0, 2);
            popVector_z = sum(neuronActivity_z, 1);
            r = corrcoef(neuronActivity(i,:), popVector_z);
            %             r = corrcoef(neuronActivity(i, :), popVector);
            synchronyIndex(i) = r(1, 2);
        end
        SYNC_all{ICX} = synchronyIndex;
        SYNC_median_all(ICX) = median(synchronyIndex);
    end

    % ---- 1.3 Aggregate PCC across sessions and group by age ----
    [s, d] = cellfun(@size, PCC_all);
    out = max([s, d]);
    PCC_ALL = zeros(total_sessions, out);
    for i = 1:total_sessions
        if ~isempty(PCC_all{i})
            PCC_ALL(i, 1:size(PCC_all{i})) = PCC_all{i};
        end
    end
    PCC_ALL(PCC_ALL == 0) = NaN;

    % Group by age (P8-P12) for ECDF
    P8_pcc = reshape(PCC_ALL(1:4, :), [], 1);
    P9_pcc = reshape(PCC_ALL(5:8, :), [], 1);
    P10_pcc = reshape(PCC_ALL(9:14, :), [], 1);
    P11_pcc = reshape(PCC_ALL(15:20, :), [], 1);
    P12_pcc = reshape(PCC_ALL(21:24, :), [], 1);

    [F1, X1] = ecdf(P8_pcc);
    [F2, X2] = ecdf(P9_pcc);
    [F3, X3] = ecdf(P10_pcc);
    [F4, X4] = ecdf(P11_pcc);
    [F5, X5] = ecdf(P12_pcc);

    % Median PCC by age (P8-P12)
    max_sessions_per_day = 6;
    PCC_MedianAll = zeros(5, max_sessions_per_day);
    PCC_MedianAll(1, 1:4) = PPC_median_all(1:4);
    PCC_MedianAll(2, 1:4) = PPC_median_all(5:8);
    PCC_MedianAll(3, 1:6) = PPC_median_all(9:14);
    PCC_MedianAll(4, 1:6) = PPC_median_all(15:20);
    PCC_MedianAll(5, 1:4) = PPC_median_all(21:24);
    PCC_MedianAll(PCC_MedianAll == 0) = NaN;

    % ---- 1.4 Figure: PCC by age ----
    figure('Name', sprintf('PCC_Age_Bin%d', BINN));
    subplot(1, 3, 1)

    boxchart(PCC_MedianAll', 'BoxFaceColor', [100/255 1/255 44/255], 'MarkerStyle', 'none');
    hold on
    jitterWidth = 0.25;
    numGroups = size(PCC_MedianAll, 1);
    for i = 1:numGroups
        y_data = PCC_MedianAll(i, :);
        y_data = y_data(~isnan(y_data));
        x_center = i;
        x_jittered = x_center + (rand(size(y_data)) - 0.5) * jitterWidth;
        plot(x_jittered, y_data, '.', 'MarkerSize', 10, 'MarkerEdgeColor', [0.3 0.3 0.3]);
    end
    hold off

    ylim([0 0.3])
    xticklabels({'P8', 'P9', 'P10', 'P11', 'P12'});
    xlabel('Days');
    ylabel('PCC');

    guy11 = PCC_MedianAll(1:2, :);
    guy22 = PCC_MedianAll(3:5, :);
    [p_PCC, ~] = ranksum(guy11(:), guy22(:));
    title(['PCC Age 8-9 vs 10-12 / pvalue: ' num2str(p_PCC)])

    subplot(1, 3, 2)
    bar(PPC_median_all)
    labels = [repmat({'P8'}, 1, 4), repmat({'P9'}, 1, 4), repmat({'P10'}, 1, 6), repmat({'P11'}, 1, 6), repmat({'P12'}, 1, 4)];
    xticklabels(labels);
    title(['PCC all Ages Bin' num2str(BINN)])

    subplot(1, 3, 3)
    num_permutations = 3000;
    sample1 = PPC_median_all(1:8);
    sample2 = PPC_median_all(9:24);
    [p, ~, ~] = permutationTest(sample1, sample2, num_permutations, 'exact', 1, 'plotresult', 1, 'showprogress', 100);
    title(['PPC Age Bin' num2str(BINN)])
    valuesPerm(BINN) = p;

    % ---- Figure: SYNC by age ----
    % Median SYNC by age (P8-P12)
    SYNC_MedianAll = zeros(5, max_sessions_per_day);
    SYNC_MedianAll(1, 1:4) = SYNC_median_all(1:4);
    SYNC_MedianAll(2, 1:4) = SYNC_median_all(5:8);
    SYNC_MedianAll(3, 1:6) = SYNC_median_all(9:14);
    SYNC_MedianAll(4, 1:6) = SYNC_median_all(15:20);
    SYNC_MedianAll(5, 1:4) = SYNC_median_all(21:24);
    SYNC_MedianAll(SYNC_MedianAll == 0) = NaN;

    figure('Name', sprintf('SYNC_Age_Bin%d', BINN));
    subplot(1, 2, 1)

    boxchart(SYNC_MedianAll', 'BoxFaceColor', [100/255 1/255 44/255], 'MarkerStyle', 'none');
    hold on
    for i = 1:numGroups
        y_data = SYNC_MedianAll(i, :);
        y_data = y_data(~isnan(y_data));
        x_center = i;
        x_jittered = x_center + (rand(size(y_data)) - 0.5) * jitterWidth;
        plot(x_jittered, y_data, '.', 'MarkerSize', 10, 'MarkerEdgeColor', [0.3 0.3 0.3]);
    end
    hold off

    xticklabels({'P8', 'P9', 'P10', 'P11', 'P12'});
    xlabel('Days');
    ylabel('Correlation to Population Activity');
    ylim([0 0.55])

    subplot(1, 2, 2)
    sample01 = SYNC_median_all(1:8);
    sample02 = SYNC_median_all(9:24);
    [ps, ~, ~] = permutationTest(sample01, sample02, num_permutations, 'exact', 1, 'plotresult', 1, 'showprogress', 100);
    title(['Synch to Pop Age Bin' num2str(BINN)])
    valuesPermSync(BINN) = ps;

    % Store results
    Results(BINN).PCC_ALL = PCC_ALL;
    Results(BINN).PPC_median_all = PPC_median_all;
    Results(BINN).SYNC_median_all = SYNC_median_all;
    Results(BINN).valuesPerm = valuesPerm(BINN);
    Results(BINN).valuesPermSync = valuesPermSync(BINN);

    % ---- 1.5 Statistics ----
    fprintf('\n--- STATS FOR BINN %d ---\n', BINN);

    % -------------------------------------------------------------
    % (a) P8-P9 (grouped) vs P10-P12 (grouped)
    % -------------------------------------------------------------
    idx_young_grouped = 1:8;
    idx_older_grouped = 9:24;

    fprintf('\n>>> GROUP COMPARISON: P8+P9 vs P10+P11+P12 <<<\n');

    % PCC Comparison
    pcc_g1 = PPC_median_all(idx_young_grouped); pcc_g1 = pcc_g1(~isnan(pcc_g1));
    pcc_g2 = PPC_median_all(idx_older_grouped); pcc_g2 = pcc_g2(~isnan(pcc_g2));

    [p_pcc_group, ~, eff_pcc_group] = permutationTest(pcc_g1, pcc_g2, num_permutations, 'exact', 1, 'plotresult', 0);
    fprintf('PCC  | p-value: %.4f | effect size: %.4f\n', p_pcc_group, eff_pcc_group);

    % SYNC Comparison
    sync_g1 = SYNC_median_all(idx_young_grouped); sync_g1 = sync_g1(~isnan(sync_g1));
    sync_g2 = SYNC_median_all(idx_older_grouped); sync_g2 = sync_g2(~isnan(sync_g2));

    [p_sync_group, ~, eff_sync_group] = permutationTest(sync_g1, sync_g2, num_permutations, 'exact', 1, 'plotresult', 0);
    fprintf('SYNC | p-value: %.4f | effect size: %.4f\n', p_sync_group, eff_sync_group);

    % -------------------------------------------------------------
    % (b) Pairwise comparisons (P8-P12), Benjamini-Hochberg FDR
    % -------------------------------------------------------------
    day_indices = {1:4, 5:8, 9:14, 15:20, 21:24};
    day_labels = {'P8', 'P9', 'P10', 'P11', 'P12'};
    num_days = length(day_labels);
    alpha_target = 0.05;

    for i = 1:num_days
        PCC_by_day{i} = PPC_median_all(day_indices{i});
        SYNC_by_day{i} = SYNC_median_all(day_indices{i});
    end

    % FDR phase 1: collect all raw p-values for PCC and SYNC
    pcc_res = struct('name', {}, 'p_raw', {}, 'eff', {});
    sync_res = struct('name', {}, 'p_raw', {}, 'eff', {});
    counter = 1;

    for i = 1:num_days
        for j = (i + 1):num_days
            % PCC Test
            s_i_pcc = PCC_by_day{i}(~isnan(PCC_by_day{i}));
            s_j_pcc = PCC_by_day{j}(~isnan(PCC_by_day{j}));
            [p_pcc, ~, eff_pcc] = permutationTest(s_i_pcc, s_j_pcc, num_permutations, 'exact', 1, 'plotresult', 0);

            pcc_res(counter).name = sprintf('%s vs %s', day_labels{i}, day_labels{j});
            pcc_res(counter).p_raw = p_pcc;
            pcc_res(counter).eff = eff_pcc;

            % SYNC Test
            s_i_sync = SYNC_by_day{i}(~isnan(SYNC_by_day{i}));
            s_j_sync = SYNC_by_day{j}(~isnan(SYNC_by_day{j}));
            [p_sync, ~, eff_sync] = permutationTest(s_i_sync, s_j_sync, num_permutations, 'exact', 1, 'plotresult', 0);

            sync_res(counter).name = sprintf('%s vs %s', day_labels{i}, day_labels{j});
            sync_res(counter).p_raw = p_sync;
            sync_res(counter).eff = eff_sync;

            counter = counter + 1;
        end
    end

    m_tests = length(pcc_res); % Both have same number of comparisons (10)
    bh_crit_vals = (1:m_tests) / m_tests * alpha_target;

    % FDR phase 2: sort, threshold, and print for PCC
    fprintf('\n>>> PAIRWISE COMPARISONS (PCC) - FDR Corrected <<<\n');
    p_raw_pcc_arr = [pcc_res.p_raw];
    [sorted_p_pcc, sort_idx_pcc] = sort(p_raw_pcc_arr);

    k_pcc = find(sorted_p_pcc <= bh_crit_vals, 1, 'last');
    if isempty(k_pcc), k_pcc = 0; end

    for idx = 1:m_tests
        orig_idx = sort_idx_pcc(idx);
        p_val = sorted_p_pcc(idx);
        thresh = bh_crit_vals(idx);

        if idx <= k_pcc
            res_str = '(Reject H0)';
        else
            res_str = '(Fail to reject H0)';
        end
        fprintf('%s: p-value = %.4f | BH Threshold = %.4f | eff = %.4f %s\n', ...
            pcc_res(orig_idx).name, p_val, thresh, pcc_res(orig_idx).eff, res_str);
    end

    % FDR phase 3: sort, threshold, and print for SYNC
    fprintf('\n>>> PAIRWISE COMPARISONS (SYNC) - FDR Corrected <<<\n');
    p_raw_sync_arr = [sync_res.p_raw];
    [sorted_p_sync, sort_idx_sync] = sort(p_raw_sync_arr);

    k_sync = find(sorted_p_sync <= bh_crit_vals, 1, 'last');
    if isempty(k_sync), k_sync = 0; end

    for idx = 1:m_tests
        orig_idx = sort_idx_sync(idx);
        p_val = sorted_p_sync(idx);
        thresh = bh_crit_vals(idx);

        if idx <= k_sync
            res_str = '(Reject H0)';
        else
            res_str = '(Fail to reject H0)';
        end
        fprintf('%s: p-value = %.4f | BH Threshold = %.4f | eff = %.4f %s\n', ...
            sync_res(orig_idx).name, p_val, thresh, sync_res(orig_idx).eff, res_str);
    end

    % -------------------------------------------------------------
    % (c) Non-linear trend: Spearman correlation of SYNC with age
    % -------------------------------------------------------------
    fprintf('\n>>> TREND ANALYSIS (Spearman Correlation) for SYNC <<<\n');

    ages_vector = [repmat(8,1,4), repmat(9,1,4), repmat(10,1,6), repmat(11,1,6), repmat(12,1,4)];
    sync_vector_corr = SYNC_median_all(1:24);

    valid_mask = ~isnan(sync_vector_corr);
    x_corr = ages_vector(valid_mask)';
    y_corr = sync_vector_corr(valid_mask)';

    [rho_val, p_val_corr] = corr(x_corr, y_corr, 'Type', 'Spearman');

    fprintf('Correlation (Age vs Sync): Rho = %.4f | p-value = %.4f\n', rho_val, p_val_corr);
    if rho_val < 0
        fprintf('Interpretation: Negative trend (Decreasing SYNC with Age)\n');
    elseif rho_val > 0
        fprintf('Interpretation: Positive trend (Increasing SYNC with Age)\n');
    else
        fprintf('Interpretation: No monotonic trend\n');
    end
    fprintf('\n----------------------------------------\n\n');
end
fprintf('Analysis Complete.\n');


