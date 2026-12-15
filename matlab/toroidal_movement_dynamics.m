%% STEP SIZE STD DEV & KL-DIVERGENCE ANALYSIS (3 GROUPS)
%  KL reference = pooled toroidal step sizes, LEAVE-ONE-OUT for toroidal clusters
%  Overflow bin added so that large steps (> 99.5th prctile) are retained.
%  Step-size variance is not tested: it is the square of the SD, so it gives
%  identical rank-based statistics.
clear; clc; close all;
fprintf('\n--- STARTING ANALYSIS ---\n');

% --- DATA FOLDER ---
data_dir = '[data here]';   % folder containing the *_coords.mat files
out_dir  = data_dir;        % where the figure PDF is saved
fprintf('Data folder: %s\n', data_dir);

% --- PARAMETERS ---
ds      = 5;      % Downsample factor (50 ms bins)
n_bins  = 49;     % Equal-width bins between 0 and robust max (+1 overflow bin)
epsilon = 1e-10;  % Smoothing constant to prevent log(0)
alpha   = 0.05;   % Significance level (omnibus and post-hoc)

% 1. DEFINE FILE LISTS (one *_coords.mat file per module)
files_toroidal = { ...
    '[data here]' ...        % toroidal modules
};
files_nontoroidal8_9 = { ...
    '[data here]' ...        % non-toroidal modules, P8-P9
};
files_nontoroidal10_12 = { ...
    '[data here]' ...        % non-toroidal modules, P10-P12
};

% Batch queue with Group IDs: 1 (Toroidal), 2 (NonTor 8-9), 3 (NonTor 10-12)
batch_queue = [files_toroidal,         repmat({1}, size(files_toroidal)); ...
               files_nontoroidal8_9,   repmat({2}, size(files_nontoroidal8_9)); ...
               files_nontoroidal10_12, repmat({3}, size(files_nontoroidal10_12))];
group_ids = cell2mat(batch_queue(:,2));   % column vector
n_files   = size(batch_queue, 1);

% Geometry Constants (rhombic unit cell, side 360 deg, angle 60 deg)
side_len = 360; angle_deg = 60;
T = [1, cosd(angle_deg); 0, sind(angle_deg)];
v1_vec = [side_len, 0];
v2_vec = [side_len * cosd(angle_deg), side_len * sind(angle_deg)];
a_vec = v2_vec; b_vec = v1_vec;

% Storage (indexed by file, so rows stay aligned with batch_queue)
step_std_all  = nan(n_files, 1);
kl_all        = nan(n_files, 1);
raw_steps_storage  = cell(n_files, 1);
valid_file_indices = false(n_files, 1);

% 2. STEP SIZES PER CLUSTER
for f = 1:n_files
    fname = fullfile(data_dir, batch_queue{f, 1});
    try
        if ~isfile(fname), fprintf('Missing: %s\n', fname); continue; end
        dat = load(fname);
        if ~isfield(dat, 'coords_mod0')
            fprintf('Skipped (no ''coords_mod0'' field): %s\n', fname);
            continue;
        end
        raw_c = dat.coords_mod0;

        % Radians -> degrees if needed
        max_v = max(raw_c(:));
        if max_v < 7 && max_v > 0, raw_c = rad2deg(raw_c); end

        % Downsample, wrap, map onto rhombic cell
        c_final = mod(raw_c(1:ds:end, :), 360);
        c_phys  = c_final * T';

        % Step sizes: minimum over 9 periodic images
        delta_p = diff(c_phys, 1, 1);
        n_st = size(delta_p, 1);
        p_shifts = zeros(n_st, 2, 9);
        idx_s = 1;
        for a = -1:1
            for b = -1:1
                p_shifts(:,:,idx_s) = repmat(a*a_vec + b*b_vec, n_st, 1);
                idx_s = idx_s + 1;
            end
        end
        cand = repmat(delta_p, 1, 1, 9) + p_shifts;
        d1_steps = squeeze(min(sqrt(sum(cand.^2, 2)), [], 3));

        step_std_all(f) = std(d1_steps, 'omitnan');
        raw_steps_storage{f} = d1_steps(~isnan(d1_steps));
        valid_file_indices(f) = true;
    catch ME
        fprintf('Error processing %s: %s\n', fname, ME.message);
    end
end

if ~any(valid_file_indices), error('No valid data processed.'); end

% 3. KL DIVERGENCE (pooled toroidal reference, leave-one-out for toroidal)
all_steps_concat = vertcat(raw_steps_storage{valid_file_indices});
max_step  = prctile(all_steps_concat, 99.5);           % robust max
bin_edges = [linspace(0, max_step, n_bins + 1), Inf];  % + overflow bin

tor_valid = find(group_ids == 1 & valid_file_indices);
tor_counts = zeros(numel(tor_valid), numel(bin_edges) - 1);
for k = 1:numel(tor_valid)
    tor_counts(k, :) = histcounts(raw_steps_storage{tor_valid(k)}, bin_edges);
end
counts_ref_all = sum(tor_counts, 1);   % pooled toroidal counts

for f = find(valid_file_indices)'
    % Reference Q: pooled toroidal, excluding file f if it is toroidal
    counts_ref = counts_ref_all;
    k_self = find(tor_valid == f);
    if ~isempty(k_self)
        counts_ref = counts_ref - tor_counts(k_self, :);
    end
    Q = counts_ref / sum(counts_ref);
    Q = (Q + epsilon); Q = Q / sum(Q);

    % Cluster distribution P
    counts_i = histcounts(raw_steps_storage{f}, bin_edges);
    P = counts_i / sum(counts_i);
    P = (P + epsilon); P = P / sum(P);

    kl_all(f) = sum(P .* log2(P ./ Q));   % bits
end

% Summary table: [Group, StdDev, KL] (valid clusters only)
v = valid_file_indices;
summary_data = [group_ids(v), step_std_all(v), kl_all(v)];

idx_G1 = summary_data(:,1) == 1;
idx_G2 = summary_data(:,1) == 2;
idx_G3 = summary_data(:,1) == 3;
fprintf('\nn clusters: Toroidal = %d | Non-Tor 8-9 = %d | Non-Tor 10-12 = %d\n', ...
    sum(idx_G1), sum(idx_G2), sum(idx_G3));

% 4. PLOTS (exploratory)
grp_labels = {'Toroidal', 'Non-Tor 8-9', 'Non-Tor 10-12'};
cols = {'b', 'r', 'm'};
idxs = {idx_G1, idx_G2, idx_G3};
metrics = {2, 3};
ylabs   = {'Step Size Std Dev (degrees)', 'KL Divergence (bits)'};
titles  = {'Step Standard Deviation', {'Distribution Distance', 'from Pooled Toroidal (LOO)'}};
n_metrics = numel(metrics);

figure('Color', 'w', 'Position', [50, 200, 1000, 500], 'Name', 'Movement Irregularity & Distribution');
p_vals = zeros(1, n_metrics); tbls = cell(1, n_metrics); stats_all = cell(1, n_metrics);
for m = 1:n_metrics
    col = metrics{m};
    subplot(1, n_metrics, m); hold on;
    boxplot(summary_data(:,col), summary_data(:,1), 'Labels', grp_labels, 'Symbol', '');
    for g = 1:3
        ng = sum(idxs{g});
        scatter(g + (rand(ng,1) - 0.5) * 0.2, summary_data(idxs{g}, col), 50, cols{g}, ...
            'filled', 'MarkerFaceAlpha', 0.6);
    end
    ylabel(ylabs{m}); title(titles{m}); grid on;

    [p_vals(m), tbls{m}, stats_all{m}] = kruskalwallis(summary_data(:,col), summary_data(:,1), 'off');
    yl = ylim;
    text(2, yl(2)*0.9, sprintf('K-W p = %.2g', p_vals(m)), ...
        'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
end

% 5. STATISTICS
metric_names = {'Step Std Dev', 'KL Divergence'};
fprintf('\n------------------------------------------------\n');
fprintf('OMNIBUS STATISTICAL RESULTS (Kruskal-Wallis)\n');
fprintf('------------------------------------------------\n');
for m = 1:n_metrics
    fprintf('%-14s: Chi-sq(%.0f) = %7.4f, p = %.3g\n', metric_names{m}, ...
        tbls{m}{2,3}, tbls{m}{2,5}, p_vals(m));
end

fprintf('\n------------------------------------------------\n');
fprintf('POST-HOC PAIRWISE COMPARISONS (Bonferroni, mean ranks)\n');
fprintf('------------------------------------------------\n');
for m = 1:n_metrics
    fprintf('\n[%s]\n', metric_names{m});
    if p_vals(m) < alpha
        c = multcompare(stats_all{m}, 'Display', 'off', 'CType', 'bonferroni');
        fprintf('%-28s | %-14s | %-22s | %-10s\n', 'Comparison', 'Mean rank diff', '95% CI [Lower, Upper]', 'p-value');
        fprintf('%s\n', repmat('-', 1, 84));
        for i = 1:size(c, 1)
            comp_name = sprintf('%s vs %s', grp_labels{c(i,1)}, grp_labels{c(i,2)});
            sig_flag = ''; if c(i,6) < alpha, sig_flag = '*'; end
            fprintf('%-28s | %14.4f | [%8.4f, %8.4f] | %.3g %s\n', ...
                comp_name, c(i,4), c(i,3), c(i,5), c(i,6), sig_flag);
        end
    else
        fprintf('Kruskal-Wallis p >= %.2f. No post-hoc testing required.\n', alpha);
    end
end
fprintf('\n* indicates statistical significance (p < %.2f)\n', alpha);
fprintf('------------------------------------------------\n');

% 6. PUBLICATION FIGURE (panels b & c) + STATS FOR LEGENDS
grp_cols   = [0.47 0.33 0.62;   % Toroidal (purple)
              0.82 0.82 0.82;   % Non-Toroidal P8-9 (light grey)
              0.45 0.45 0.45];  % Non-Toroidal P10-12 (dark grey)
pub_labels = {'Toroidal', 'Non-Toroidal\newlineP8-9', 'Non-Toroidal\newlineP10-12'};
plain_lbls = {'Toroidal', 'Non-Toroidal P8-9', 'Non-Toroidal P10-12'};

panels = struct( ...
    'tag',   {'b', 'c'}, ...
    'col',   {2, 3}, ...          % column in summary_data
    'm',     {1, 2}, ...          % index into p_vals / tbls / stats_all
    'ylab',  {'Step Size Std Dev (degrees)', 'KL Divergence (bits)'}, ...
    'name',  {'Step-size standard deviation', 'KL divergence (LOO pooled toroidal reference)'});

fig_pub = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 9]);
rng(1);   % reproducible jitter
for k = 1:numel(panels)
    pn = panels(k);
    ax = subplot(1, 2, k); hold(ax, 'on');
    y = summary_data(:, pn.col);
    g = summary_data(:, 1);

    draw_box_panel(ax, y, g, grp_cols);

    % Pairwise Bonferroni comparisons (computed for the printed stats)
    cmp = multcompare(stats_all{pn.m}, 'Display', 'off', 'CType', 'bonferroni');

    % Brackets only when the omnibus test is significant
    if p_vals(pn.m) < alpha
        add_sig_brackets(ax, y, cmp, alpha);
    else
        text(ax, 0.5, 1.02, 'Kruskal-Wallis n.s.', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
    end

    set(ax, 'XTick', 1:3, 'XTickLabel', pub_labels, 'TickLabelInterpreter', 'tex', ...
        'XLim', [0.4 3.6], 'TickDir', 'out', 'Box', 'off', 'FontSize', 9, 'LineWidth', 0.75);
    ylabel(ax, pn.ylab);
    text(ax, -0.22, 1.05, pn.tag, 'Units', 'normalized', 'FontSize', 12, 'FontWeight', 'bold');

    print_panel_stats(pn.tag, pn.name, y, g, tbls{pn.m}, p_vals(pn.m), cmp, plain_lbls, alpha);
end

out_file = fullfile(out_dir, 'Fig_stepsize_b_c.pdf');
try
    exportgraphics(fig_pub, out_file, 'ContentType', 'vector');
catch
    print(fig_pub, out_file, '-dpdf', '-painters');
end
fprintf('\nSaved: %s\n', out_file);

% ===================== LOCAL FUNCTIONS =====================
function draw_box_panel(ax, y, g, cols)
% Box = IQR, line = median, whiskers = 1.5 x IQR, open circles = outliers,
% filled dots = individual clusters (jittered).
w = 0.25;
for k = 1:3
    yk = y(g == k); yk = yk(~isnan(yk));
    if isempty(yk), continue; end
    q   = prctile(yk, [25 50 75]);
    iqk = q(3) - q(1);
    is_out = yk < q(1) - 1.5*iqk | yk > q(3) + 1.5*iqk;
    lo = min(yk(~is_out)); hi = max(yk(~is_out));
    ec = cols(k,:) * 0.75;

    plot(ax, [k k], [lo q(1)], '--', 'Color', ec, 'LineWidth', 0.75);
    plot(ax, [k k], [q(3) hi], '--', 'Color', ec, 'LineWidth', 0.75);
    plot(ax, k + [-w w]/2, [lo lo], '-', 'Color', ec, 'LineWidth', 0.75);
    plot(ax, k + [-w w]/2, [hi hi], '-', 'Color', ec, 'LineWidth', 0.75);
    patch(ax, k + [-w w w -w], [q(1) q(1) q(3) q(3)], cols(k,:), ...
        'FaceAlpha', 0.55, 'EdgeColor', ec, 'LineWidth', 0.75);
    plot(ax, k + [-w w], [q(2) q(2)], '-', 'Color', cols(k,:)*0.55, 'LineWidth', 1.5);

    yin = yk(~is_out);
    scatter(ax, k + (rand(numel(yin),1) - 0.5)*0.3, yin, 18, cols(k,:)*0.85, ...
        'filled', 'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
    yo = yk(is_out);
    scatter(ax, k + (rand(numel(yo),1) - 0.5)*0.3, yo, 22, ec, 'LineWidth', 0.75);
end
end

function add_sig_brackets(ax, y, cmp, alpha)
% Stacked brackets for pairs (1,2), (2,3), (1,3)
order = [1 2; 2 3; 1 3];
ymax  = max(y); rng_y = max(y) - min(y);
step  = 0.09 * rng_y; tick = 0.02 * rng_y;
for i = 1:size(order, 1)
    r = find(cmp(:,1) == order(i,1) & cmp(:,2) == order(i,2));
    if isempty(r), continue; end
    p  = cmp(r, 6);
    yb = ymax + step * i;
    plot(ax, [order(i,1) order(i,1) order(i,2) order(i,2)], [yb-tick yb yb yb-tick], ...
        'k-', 'LineWidth', 0.75);
    lbl = p_to_stars(p, alpha);
    if strcmp(lbl, 'n.s.'), dy = 0.6*tick; fs = 8; else, dy = -0.2*tick; fs = 11; end
    text(ax, mean(order(i,:)), yb + dy, lbl, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', fs);
end
end

function s = p_to_stars(p, alpha)
if p <= 0.001, s = '***';
elseif p <= 0.01, s = '**';
elseif p <= alpha, s = '*';
else, s = 'n.s.';
end
end

function s = fmt_p(p)
if p < 0.001, s = sprintf('%.1e', p); else, s = sprintf('%.3f', p); end
end

function print_panel_stats(tag, name, y, g, tbl, p_kw, cmp, lbls, alpha)
fprintf('\n================ PANEL %s: %s ================\n', tag, name);
for k = 1:3
    yk = y(g == k); yk = yk(~isnan(yk));
    q = prctile(yk, [25 50 75]);
    fprintf('  %-22s n = %2d | median = %.4f | IQR = [%.4f, %.4f]\n', ...
        lbls{k}, numel(yk), q(2), q(1), q(3));
end
fprintf('  Kruskal-Wallis: chi2(%d) = %.2f, P = %s\n', tbl{2,3}, tbl{2,5}, fmt_p(p_kw));
fprintf('  Bonferroni-corrected pairwise (Dunn-type, mean ranks):\n');
for i = 1:size(cmp, 1)
    fprintf('    %-22s vs %-22s P = %-9s %s\n', lbls{cmp(i,1)}, lbls{cmp(i,2)}, ...
        fmt_p(cmp(i,6)), p_to_stars(cmp(i,6), alpha));
end
if p_kw >= alpha
    fprintf('  (Omnibus n.s.: pairwise shown for completeness only, not drawn on the figure)\n');
end
end