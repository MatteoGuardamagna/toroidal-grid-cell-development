%% RING vs TORUS COORDINATION -- with statistics
% Compares the phase of a ring (head-direction-like) manifold with the
% movement direction on each simultaneously recorded toroidal module.
%
% For each day, the RING phase is compared against EACH torus module
% separately (Ring vs Torus 1, Ring vs Torus 2, ...). Torus modules are
% never compared with each other. Every ring-torus pair gets its own,
% independent phase-inversion check and phase alignment.
%
% PER RING-TORUS PAIR
%   1. Ring phase and torus coordinates are length-matched and smoothed
%      (circular moving average).
%   2. Torus movement direction = direction of the frame-to-frame
%      displacement on the torus (atan2 of the two coordinate steps).
%   3. Inversion check: if the ring phase is better coupled to the mirrored
%      movement direction (higher mean resultant length R), the torus
%      direction is flipped.
%   4. Phase alignment: the torus direction is rotated to the peak of the
%      ring - torus offset distribution.
%   5. Both signals are averaged (circular mean) in bins of P.bin_width
%      samples; the binned offset (torus - ring) is computed.
%
% STATISTICS
%   Coupling statistic  S = max(R_std, R_inv)
%       R = mean resultant length of the ring-torus offset (0 = no coupling,
%       1 = perfectly fixed offset). Rotation-invariant, so the peak
%       alignment does not change it; max() reproduces the inversion choice,
%       so the null pays the same selection cost as the data.
%   Null    Circular time shift of the torus series against the ring by a
%           random lag (>= P.min_shift_frac of the recording). Preserves the
%           autocorrelation of both signals, breaks only their temporal
%           alignment.  p = (1 + #{S_null >= S_obs}) / (1 + N_shuffle).
%   Effect  R_excess = S_obs - mean(S_null) (removes the finite-sample bias
%           of R, which depends on recording length). 95% CI by circular
%           block bootstrap over time.
%   Pairwise differences in R_excess:
%           within day  -> paired block bootstrap (same time blocks for both
%                          modules, which share the ring and the time base);
%           across days -> independent block bootstraps.
%   Multiple comparisons: Holm correction (sessions; pairwise differences).
%
% OUTPUT
%   Per day  - Figure A: ring phase vs torus movement direction
%                        (scatter + density), one row per ring-torus pair
%            - Figure B: aligned offset probability density, one line per pair
%   All days - Figure C: density panels for every pair, shared colour scale
%            - Figure D: aligned offset density (relative to uniform) with
%                        95% time-shift null envelope
%   Stats    - Figure E: offset density vs null envelope, per pair
%            - Figure F: coupling strength (R_excess, 95% CI) per pair
%   Console  - inversion check, applied phase shift, per-pair statistics,
%              summary table and pairwise-difference table
%   Files    - optional CSV export of both tables (P.export_tables)
%
% INPUT FILES (set in section 1)
%   Ring file  : .mat with the ring phase vector (variable 'ring1', else the
%                first variable whose name contains 'ring', else the first
%                numeric vector); radians or degrees.
%   Torus file : .mat with an N x 2 matrix of torus coordinates (variable
%                'coords_mod0', else the first variable whose name contains
%                'coord', else the first N x 2 numeric matrix); radians,
%                degrees or Cartesian. The module number is read from
%                'mod_<n>' in the file name and used for figure labels.
%   Ring and torus files of the same day must come from the same recording
%   (same time base and sampling).
%
% REQUIREMENTS
%   MATLAB R2022a or later (tiledlayout, binscatter, xline/yline). No toolboxes.

close all; clear; clc;

%% 1. DATA CONFIGURATION
% One entry per day: one RING file and a cell array of one or more TORUS
% files. Add or remove days (days(2), days(3), ...) or torus files here;
% nothing else needs to change.
days(1).name  = '[data here]';                       % e.g. 'P10'
days(1).ring  = '[data here]';                       % ring phase file (.mat)
days(1).torus = { '[data here]', ...                 % torus module file(s) (.mat)
                  '[data here]' };

%% 2. ANALYSIS PARAMETERS
P.bin_width          = 50;    % samples per binned point
P.smooth_coords      = true;  P.smooth_window      = 10;   % torus coordinate smoothing (samples)
P.smooth_ring        = true;  P.smooth_ring_window = 20;   % ring smoothing (samples)
P.offset_bins        = 36;    % bins for the offset distribution (-180..180 deg)
P.offset_line_smooth = 3;     % circular moving average on the offset line (1 = none)
P.density_clim       = [0 20];% shared colour scale (point count) for Figure C

% Statistics
P.n_shuffle      = 1000;      % time-shift surrogates per pair
P.min_shift_frac = 0.10;      % minimum |lag| as fraction of the recording
P.n_boot         = 1000;      % block-bootstrap resamples
P.block_bins     = 20;        % bootstrap block length in BINNED samples
                              % (= block_bins*bin_width raw samples); must exceed
                              % the autocorrelation time of the offset.
                              % Check robustness with 10 / 20 / 50.
P.seed           = 1;         % random seed (reproducibility)
P.export_tables  = true;      % write statistics tables as CSV to the current folder

rng(P.seed);

% Colours for the per-day offset lines (cycled if there are more pairs)
line_cols = [0.20 0.55 0.25;   % green
             0.60 0.45 0.20;   % olive/brown
             0.10 0.20 0.60;   % blue
             0.70 0.30 0.30];  % red-brown
edges   = linspace(-180, 180, P.offset_bins + 1);
centers = (edges(1:end-1) + edges(2:end)) / 2;

%% 3. MAIN LOOP: every day, every ring-torus pair
ALL = [];   % all pairs from all days, for the combined figures

for d = 1:numel(days)
    dayName  = days(d).name;
    ring_raw = load_ring(days(d).ring);

    fprintf('\n================ %s ================\n', dayName);

    clear res_day
    for c = 1:numel(days(d).torus)
        torus_fp   = days(d).torus{c};
        coords_raw = load_torus(torus_fp);

        R          = analyze_ring_torus(ring_raw, coords_raw, P);
        R.label    = torus_label(torus_fp);   % e.g. "Torus (mod 1)"
        res_day(c) = R; %#ok<SAGROW>

        fprintf('--- Ring vs %s ---\n', R.label);
        if R.inverted
            fprintf('  Inversion detected: torus direction flipped (*-1).  (R_std = %.3f, R_inv = %.3f)\n', R.R_std, R.R_inv);
        else
            fprintf('  No inversion.  (R_std = %.3f, R_inv = %.3f)\n', R.R_std, R.R_inv);
        end
        fprintf('  Phase shift applied to torus: %.2f deg\n', R.peak_offset);
    end

    % Statistics for this day. One set of bootstrap blocks per day, so that
    % modules recorded simultaneously are resampled at the SAME time points
    % (paired within-day comparison).
    nDay = min(arrayfun(@(r) numel(r.bR), res_day));
    B    = make_boot(nDay, P.block_bins, P.n_boot);
    for c = 1:numel(res_day)
        st = coord_stats(res_day(c).bR, res_day(c).bT0, B, P);
        res_day(c).stats = st;
        fprintf('  [%s] R = %.3f | null mean = %.3f, 95th = %.3f | R_excess = %.3f [%.3f %.3f] | z = %.1f | p = %.4f\n', ...
            res_day(c).label, st.S, st.R_null_mean, st.R_null95, st.R_exc, st.ci(1), st.ci(2), st.z, st.p);
    end

    % ---- FIGURE A: ring phase vs torus movement direction ----
    nComp = numel(res_day);
    figure('Color','w','Name',sprintf('%s - Ring phase vs Torus movement',dayName), ...
           'Position',[80 80 760 300*max(nComp,1)]);
    t = tiledlayout(nComp, 2, 'TileSpacing','compact','Padding','compact');
    title(t, sprintf('%s  -  Ring phase vs. torus movement direction', dayName), ...
          'FontWeight','bold','FontSize',13);

    for c = 1:nComp
        Rc = res_day(c);

        nexttile;   % scatter
        scatter(Rc.binned_ring, Rc.binned_torus, 10, 'k', 'filled', 'MarkerFaceAlpha', 0.4);
        axis square; xlim([0 360]); ylim([0 360]);
        xticks([0 180 360]); yticks([0 180 360]);
        xlabel('Ring phase (^\circ)'); ylabel('Torus movement direction (^\circ)');
        title(sprintf('%s - Scatter', Rc.label));
        set(gca,'FontSize',11,'LineWidth',1.5,'TickDir','out','Box','off');

        nexttile;   % density
        binscatter(Rc.binned_ring, Rc.binned_torus, [40 40]);
        colormap(gca,'parula'); cb = colorbar; ylabel(cb,'Count');
        axis square; xlim([0 360]); ylim([0 360]);
        xticks([0 180 360]); yticks([0 180 360]);
        xlabel('Ring phase (^\circ)'); ylabel('Torus movement direction (^\circ)');
        title(sprintf('%s - Density', Rc.label));
        set(gca,'FontSize',11,'LineWidth',1.5,'TickDir','out','Box','off');
    end

    % ---- FIGURE B: aligned offset probability density ----
    figure('Color','w','Name',sprintf('%s - Offset PDF',dayName), ...
           'Position',[860 80 460 420]);
    hold on;
    h = gobjects(nComp,1);
    for c = 1:nComp
        col  = line_cols(mod(c-1, size(line_cols,1)) + 1, :);
        h(c) = plot(centers, res_day(c).stats.pdf_obs * 1e3, '-', 'Color', col, 'LineWidth', 2);
    end
    xline(0, '--k', 'LineWidth', 1.2);
    xlim([-180 180]); xticks([-180 -90 0 90 180]);
    xlabel('Angular offset (^\circ)');
    ylabel('Probability density (\times10^{-3} deg^{-1})');
    title(sprintf('%s  -  Aligned angular offset', dayName));
    legend(h, {res_day.label}, 'Location', 'northeast');
    axis square;
    set(gca,'FontSize',12,'LineWidth',1.5,'TickDir','out','Box','off');

    for c = 1:numel(res_day)
        res_day(c).day = dayName;
    end
    if isempty(ALL), ALL = res_day; else, ALL = [ALL, res_day]; end %#ok<AGROW>
end

fprintf('\n=== ALL DAYS COMPLETE ===\n');

%% 4. COMBINED FIGURES (all days, all ring-torus pairs)
nAll         = numel(ALL);
S_all        = [ALL.stats];
combo_labels = arrayfun(@(r) sprintf('%s %s', r.day, r.label), ALL, 'UniformOutput', false);
combo_cols   = lines(nAll);
nCols = ceil(sqrt(nAll)); nRows = ceil(nAll / nCols);

% ---- FIGURE C: density panels, shared colour scale ----
figure('Color','w','Name','All Days - Ring phase vs Torus movement (density)', ...
       'Position',[60 60 360*nCols 320*nRows]);
tA = tiledlayout(nRows, nCols, 'TileSpacing','compact','Padding','compact');
title(tA, sprintf('All days - ring phase vs. torus movement direction (colour scale %g-%g)', ...
      P.density_clim(1), P.density_clim(2)), 'FontWeight','bold','FontSize',13);
for k = 1:nAll
    nexttile;
    binscatter(ALL(k).binned_ring, ALL(k).binned_torus, [40 40]);
    colormap(gca,'parula'); caxis(P.density_clim);
    cb = colorbar; ylabel(cb,'Count');
    axis square; xlim([0 360]); ylim([0 360]);
    xticks([0 180 360]); yticks([0 180 360]);
    xlabel('Ring phase (^\circ)'); ylabel('Torus movement direction (^\circ)');
    title(combo_labels{k});
    set(gca,'FontSize',11,'LineWidth',1.5,'TickDir','out','Box','off');
end

% ---- FIGURE D: overlaid aligned offset densities + 95% time-shift null ----
% Density is expressed relative to a uniform distribution (pdf * 360):
% 1 = no preferred offset; e.g. 1.5 = 50% above chance.
sc = 360;
null_lo_all  = mean(vertcat(S_all.pdf_null_lo),  1) * sc;
null_med_all = mean(vertcat(S_all.pdf_null_med), 1) * sc;
null_hi_all  = mean(vertcat(S_all.pdf_null_hi),  1) * sc;

figure('Color','w','Name','All Days - Aligned offset density', 'Position',[60 60 520 460]);
hold on;
fill([centers fliplr(centers)], [null_lo_all fliplr(null_hi_all)], ...
     [0.85 0.85 0.85], 'EdgeColor','none', 'HandleVisibility','off');   % mean of per-pair 95% envelopes
plot(centers, null_med_all, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2, 'HandleVisibility','off');

hA = gobjects(nAll,1);
for k = 1:nAll
    hA(k) = plot(centers, ALL(k).stats.pdf_obs * sc, '-', 'Color', combo_cols(k,:), 'LineWidth', 2);
end
yline(1, ':k', 'LineWidth', 1, 'HandleVisibility','off');     % uniform (chance)
xline(0, '--k', 'LineWidth', 1.2, 'HandleVisibility','off');
xlim([-180 180]); xticks([-180 -90 0 90 180]);
ylim([0.4 1.7]);  yticks(0.4:0.2:1.6);
xlabel('Angular offset (^\circ)');
ylabel('Density (relative to uniform)');
title('All days - aligned angular offset (grey: 95% time-shift null)');
legend(hA, combo_labels, 'Location', 'northeast', 'Box', 'off');
axis square;
set(gca,'FontSize',12,'LineWidth',1.5,'TickDir','out','Box','off');

%% 5. STATISTICS: SUMMARY TABLES AND FIGURES
p_raw  = [S_all.p]';
p_holm = holm(p_raw);
CI     = vertcat(S_all.ci);

T = table(string(combo_labels(:)), [S_all.S]', [S_all.R_null_mean]', [S_all.R_null95]', ...
          [S_all.R_exc]', CI(:,1), CI(:,2), [S_all.z]', p_raw, p_holm, [ALL.inverted]', ...
    'VariableNames', {'Session','R_obs','R_null_mean','R_null_95','R_excess', ...
                      'CI_lo','CI_hi','z','p_shift','p_Holm','inverted'});
fprintf('\n=== PER-PAIR COUPLING vs TIME-SHIFT NULL (%d shifts) ===\n', P.n_shuffle);
disp(T);
if P.export_tables, writetable(T, 'ring_torus_coupling_stats.csv'); end

% ---- Pairwise differences in R_excess (within-day paired, across-day independent)
if nAll >= 2
    pairs = nchoosek(1:nAll, 2); np = size(pairs,1);
    dR = zeros(np,1); dlo = dR; dhi = dR; pd = dR; within = false(np,1);
    for q = 1:np
        i = pairs(q,1); j = pairs(q,2);
        db = ALL(i).stats.R_exc_boot - ALL(j).stats.R_exc_boot;
        dR(q)  = ALL(i).stats.R_exc - ALL(j).stats.R_exc;
        ci_q   = pctl(db, [2.5 97.5]); dlo(q) = ci_q(1); dhi(q) = ci_q(2);
        pd(q)  = min(1, 2 * (1 + min(sum(db <= 0), sum(db >= 0))) / (1 + P.n_boot));
        within(q) = strcmp(ALL(i).day, ALL(j).day);
    end
    cmp_type = repmat("across-day (indep.)", np, 1); cmp_type(within) = "within-day (paired)";
    Tpair = table(string(combo_labels(pairs(:,1)))', string(combo_labels(pairs(:,2)))', cmp_type, ...
                  dR, dlo, dhi, pd, holm(pd), ...
        'VariableNames', {'A','B','type','dR_excess','CI_lo','CI_hi','p_boot','p_Holm'});
    fprintf('\n=== PAIRWISE DIFFERENCES IN COUPLING (R_excess A - B), block bootstrap ===\n');
    disp(Tpair);
    if P.export_tables, writetable(Tpair, 'ring_torus_pairwise_stats.csv'); end
end

% ---- FIGURE E: aligned offset density vs time-shift null envelope ----
figure('Color','w','Name','STATS - Offset vs null', 'Position',[80 80 360*nCols 320*nRows]);
tS = tiledlayout(nRows, nCols, 'TileSpacing','compact','Padding','compact');
title(tS, 'Aligned offset distribution vs. time-shift null (grey: 95% envelope)', ...
      'FontWeight','bold','FontSize',13);
for k = 1:nAll
    st = ALL(k).stats;
    nexttile; hold on;
    fill([centers fliplr(centers)], [st.pdf_null_lo fliplr(st.pdf_null_hi)] * 1e3, ...
         [0.80 0.80 0.80], 'EdgeColor','none');
    plot(centers, st.pdf_null_med * 1e3, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
    plot(centers, st.pdf_obs * 1e3, '-', 'Color', combo_cols(k,:), 'LineWidth', 2);
    xline(0, ':k');
    xlim([-180 180]); xticks([-180 -90 0 90 180]);
    xlabel('Angular offset (^\circ)'); ylabel('Probability density (\times10^{-3} deg^{-1})');
    title(sprintf('%s\nR=%.3f, R_{exc}=%.3f, p_{Holm}=%s', combo_labels{k}, st.S, st.R_exc, ...
          fmt_p(p_holm(k), P.n_shuffle)), 'FontSize',10);
    axis square;
    set(gca,'FontSize',10,'LineWidth',1.2,'TickDir','out','Box','off');
end

% ---- FIGURE F: coupling strength per pair (effect size + CI) ----
figure('Color','w','Name','STATS - Coupling strength', 'Position',[650 80 560 440]);
hold on;
x = 1:nAll;
null_exc95 = [S_all.R_null95] - [S_all.R_null_mean];
plot(x, null_exc95, '_', 'Color', [0.5 0.5 0.5], 'MarkerSize', 20, 'LineWidth', 2);
for k = 1:nAll
    errorbar(x(k), S_all(k).R_exc, S_all(k).R_exc - CI(k,1), CI(k,2) - S_all(k).R_exc, ...
             'o', 'Color', combo_cols(k,:), 'MarkerFaceColor', combo_cols(k,:), ...
             'LineWidth', 1.8, 'CapSize', 8, 'MarkerSize', 8);
    text(x(k), CI(k,2), sig_stars(p_holm(k)), 'HorizontalAlignment','center', ...
         'VerticalAlignment','bottom', 'FontSize', 14);
end
yline(0, '-k');
xlim([0.5 nAll+0.5]); xticks(x); xticklabels(combo_labels); xtickangle(30);
ylabel('R_{excess} = R_{obs} - mean(R_{null})');
title('Ring-torus coupling (95% block-bootstrap CI; grey = null 95th pct.)');
set(gca,'FontSize',11,'LineWidth',1.5,'TickDir','out','Box','off');


%% LOCAL FUNCTIONS

% -------------------------------------------------------------------------
% Core analysis: one independent ring-torus comparison
% -------------------------------------------------------------------------
function res = analyze_ring_torus(ring_raw, coords_raw, P)
    % Match lengths (ring and torus should come from the same recording)
    n = min(numel(ring_raw), size(coords_raw,1));
    if numel(ring_raw) ~= size(coords_raw,1)
        warning('Ring (%d) and Torus (%d) lengths differ. Truncating to %d.', ...
                numel(ring_raw), size(coords_raw,1), n);
    end
    ring_raw   = ring_raw(1:n);
    coords_raw = coords_raw(1:n, :);

    % A. Ring: radians -> degrees, optional smoothing
    if max(ring_raw(:)) < 10
        ring_deg = rad2deg(ring_raw(:));
    else
        ring_deg = ring_raw(:);
    end
    if P.smooth_ring
        ring_deg = smooth_circular_data(ring_deg, P.smooth_ring_window);
    end

    % B. Torus coordinate type + optional smoothing
    coord_max    = max(abs(coords_raw(:)));
    is_cartesian = coord_max > 50;
    coords = coords_raw;
    if P.smooth_coords
        if is_cartesian
            coords(:,1) = movmean(coords_raw(:,1), P.smooth_window);
            coords(:,2) = movmean(coords_raw(:,2), P.smooth_window);
        else
            coords(:,1) = smooth_circular_data(coords_raw(:,1), P.smooth_window);
            coords(:,2) = smooth_circular_data(coords_raw(:,2), P.smooth_window);
        end
    end

    % C. Torus movement direction
    d = diff(coords);
    if is_cartesian
        torus_move = mod(rad2deg(atan2(d(:,2), d(:,1))), 360);
    elseif coord_max < 10   % angular, radians
        dth = mod(d(:,1) + pi, 2*pi) - pi;
        dph = mod(d(:,2) + pi, 2*pi) - pi;
        torus_move = mod(rad2deg(atan2(dph, dth)), 360);
    else                    % angular, degrees
        dth = mod(d(:,1) + 180, 360) - 180;
        dph = mod(d(:,2) + 180, 360) - 180;
        torus_move = mod(atan2d(dph, dth), 360);
    end
    ring_cut       = ring_deg(1:end-1);
    torus_move_raw = torus_move;          % before inversion/alignment (used by the statistics)

    % D. Phase-inversion check (mean resultant length)
    R_std = abs(mean(exp(1i * deg2rad(ring_cut - torus_move))));
    R_inv = abs(mean(exp(1i * deg2rad(ring_cut + torus_move))));
    res.inverted = R_inv > R_std;
    if res.inverted
        torus_move = mod(-torus_move, 360);
    end
    res.R_std = R_std; res.R_inv = R_inv;

    % E. Phase alignment (rotate torus to the peak of the offset distribution)
    raw_offset = mod(ring_cut - torus_move + 180, 360) - 180;
    a_edges = linspace(-180, 180, 361);
    a_cts   = circ_movmean(histcounts(raw_offset, a_edges), 15);
    [~, pk] = max(a_cts);
    peak_offset = (a_edges(pk) + a_edges(pk+1)) / 2;
    torus_move  = mod(torus_move + peak_offset, 360);
    res.peak_offset = peak_offset;

    % F. Binning (circular mean per bin)
    nb = floor(numel(torus_move) / P.bin_width);
    bT = zeros(nb,1); bR = zeros(nb,1); bT0 = zeros(nb,1);
    for k = 1:nb
        idx = (k-1)*P.bin_width + 1 : k*P.bin_width;
        bT(k)  = get_circ_mean(torus_move(idx));
        bR(k)  = get_circ_mean(ring_cut(idx));
        bT0(k) = get_circ_mean(torus_move_raw(idx));
    end
    res.binned_ring  = bR;
    res.binned_torus = bT;

    % Unaligned, un-inverted binned series used by the statistics
    ok = ~isnan(bR) & ~isnan(bT0);
    res.bR  = bR(ok);
    res.bT0 = bT0(ok);

    % G. Offset (torus movement - ring phase, binned)
    res.offset = mod(bT - bR + 180, 360) - 180;
end

% -------------------------------------------------------------------------
% Statistics
% -------------------------------------------------------------------------
function st = coord_stats(bR, bT0, B, P)
% Coupling statistic, time-shift null and block-bootstrap CI for one pair.
    zr = exp(1i * deg2rad(bR(:)));
    zt = exp(1i * deg2rad(bT0(:)));
    n  = numel(zr);
    edges = linspace(-180, 180, P.offset_bins + 1);

    % Observed (inversion choice included in the statistic)
    [st.S, st.sgn] = coupling_stat(zr, zt);
    st.pdf_obs     = aligned_offset_pdf(zr, zt, st.sgn, edges, P);

    % Null: circular time shift of torus relative to ring, passed through the
    % same pipeline as the data (inversion choice + peak alignment).
    lo = max(1, round(P.min_shift_frac * n)); hi = n - lo;
    sh = randi([lo hi], P.n_shuffle, 1);
    S0   = zeros(P.n_shuffle, 1);
    pdf0 = zeros(P.n_shuffle, P.offset_bins);
    for k = 1:P.n_shuffle
        zts = circshift(zt, sh(k));
        [S0(k), s] = coupling_stat(zr, zts);
        pdf0(k,:)  = aligned_offset_pdf(zr, zts, s, edges, P);
    end
    st.S_null      = S0;
    st.R_null_mean = mean(S0);
    st.R_null95    = pctl(S0, 95);
    st.z           = (st.S - mean(S0)) / std(S0);
    st.p           = (1 + sum(S0 >= st.S)) / (1 + P.n_shuffle);
    env = pctl(pdf0, [2.5 50 97.5]);
    st.pdf_null_lo = env(1,:); st.pdf_null_med = env(2,:); st.pdf_null_hi = env(3,:);

    % Circular block bootstrap (blocks shared across modules of the same day)
    off = 0:B.L-1;
    Sb  = zeros(size(B.starts,1), 1);
    for b = 1:size(B.starts,1)
        ii = mod(B.starts(b,:).' + off - 1, B.n) + 1;   % nblk x L
        ii = reshape(ii.', [], 1); ii = ii(1:B.n);
        Sb(b) = coupling_stat(zr(ii), zt(ii));
    end
    st.R_exc      = st.S - st.R_null_mean;
    st.R_exc_boot = Sb - st.R_null_mean;
    st.ci         = reshape(pctl(st.R_exc_boot, [2.5 97.5]), 1, 2);
end

function [S, sgn] = coupling_stat(zr, zt)
% Mean resultant length of the ring-torus offset, best of the two directions.
    Rs = abs(mean(zr .* conj(zt)));   % ring - torus
    Ri = abs(mean(zr .* zt));         % ring + torus (inverted torus)
    if Ri > Rs, S = Ri; sgn = -1; else, S = Rs; sgn = 1; end
end

function pdf = aligned_offset_pdf(zr, zt, sgn, edges, P)
% Offset (torus - ring) distribution, rotated so its peak sits at 0 (as in the
% per-pair figures), returned as a probability density (1/deg).
    if sgn < 0, zt = conj(zt); end
    off = rad2deg(angle(zt .* conj(zr)));
    c   = circ_movmean(histcounts(off, -180:180), 15);    % 1-deg bins, 15-deg smoothing
    [~, pk] = max(c);
    off = mod(off - (-180 + pk - 0.5) + 180, 360) - 180;
    cnt = histcounts(off, edges);
    if P.offset_line_smooth > 1, cnt = circ_movmean(cnt, P.offset_line_smooth); end
    pdf = cnt / sum(cnt) / (edges(2) - edges(1));
end

function B = make_boot(n, L, nboot)
% Random block start points for a circular block bootstrap of length n.
    B.L = min(L, n); B.n = n;
    B.starts = randi(n, nboot, ceil(n / B.L));
end

function y = circ_movmean(x, w)
% Circular moving average of a vector (window w samples).
    h  = floor(w / 2); x = x(:).';
    xx = [x(end-h+1:end), x, x(1:h)];
    y  = movmean(xx, w);
    y  = y(h+1 : h+numel(x));
end

function y = pctl(x, p)
% Percentiles (same convention as prctile; no toolbox needed).
% x: vector or n x m matrix (percentiles along dim 1); p in [0,100].
% Returns numel(p) x m.
    if isvector(x), x = x(:); end
    x   = sort(x, 1); n = size(x, 1);
    pos = min(max(p(:) / 100 * n + 0.5, 1), n);
    lo  = floor(pos); hi = ceil(pos); w = pos - lo;
    y   = x(lo,:) .* (1 - w) + x(hi,:) .* w;
end

function padj = holm(p)
% Holm-Bonferroni adjusted p-values.
    p = p(:); m = numel(p);
    [ps, o] = sort(p);
    adj = min(1, cummax((m - (1:m)' + 1) .* ps));
    padj = zeros(m,1); padj(o) = adj;
end

function s = sig_stars(p)
    if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end

function s = fmt_p(p, nperm)
    if p <= 1/(nperm+1) * 1.0001, s = sprintf('<%.0e', 1/nperm); else, s = sprintf('%.3g', p); end
end

% -------------------------------------------------------------------------
% Loaders (robust to variable-name differences across files)
% -------------------------------------------------------------------------
function v = load_ring(fp)
    assert(isfile(fp), 'Ring file not found:\n%s', fp);
    S  = load(fp); fn = fieldnames(S);
    idx = find(strcmpi(fn,'ring1'), 1);
    if isempty(idx), idx = find(contains(lower(fn),'ring'), 1); end
    if isempty(idx)                        % fall back: first numeric vector
        for i = 1:numel(fn)
            if isnumeric(S.(fn{i})) && isvector(S.(fn{i})), idx = i; break; end
        end
    end
    assert(~isempty(idx), 'No ring vector found in %s', fp);
    v = S.(fn{idx}); v = v(:);
end

function v = load_torus(fp)
    assert(isfile(fp), 'Torus file not found:\n%s', fp);
    S  = load(fp); fn = fieldnames(S);
    idx = find(strcmpi(fn,'coords_mod0'), 1);
    if isempty(idx), idx = find(contains(lower(fn),'coord'), 1); end
    if isempty(idx)                        % fall back: first N x 2 numeric matrix
        for i = 1:numel(fn)
            x = S.(fn{i});
            if isnumeric(x) && ismatrix(x) && min(size(x)) == 2, idx = i; break; end
        end
    end
    assert(~isempty(idx), 'No 2D coordinate matrix found in %s', fp);
    v = S.(fn{idx});
    if size(v,1) == 2 && size(v,2) ~= 2, v = v'; end   % ensure N x 2
end

function lbl = torus_label(fp)
    tok = regexp(fp, 'mod_(\d+)', 'tokens', 'once');
    if isempty(tok), lbl = 'Torus'; else, lbl = sprintf('Torus (mod %s)', tok{1}); end
end

% -------------------------------------------------------------------------
% Circular-statistics helpers
% -------------------------------------------------------------------------
function theta_mean = get_circ_mean(angles_deg)
    angles_deg = angles_deg(~isnan(angles_deg));
    if isempty(angles_deg), theta_mean = NaN; return; end
    r = deg2rad(angles_deg);
    theta_mean = mod(rad2deg(atan2(mean(sin(r)), mean(cos(r)))), 360);
end

function smoothed = smooth_circular_data(angles, window_size)
    n = numel(angles); smoothed = zeros(n,1);
    half = floor(window_size / 2);
    use_rad = max(abs(angles)) < 10;
    for i = 1:n
        w = angles(max(1,i-half) : min(n,i+half));
        if use_rad
            smoothed(i) = atan2(mean(sin(w)), mean(cos(w)));
        else
            smoothed(i) = atan2d(mean(sind(w)), mean(cosd(w)));
        end
    end
    if min(angles) >= 0
        if use_rad, smoothed = mod(smoothed, 2*pi); else, smoothed = mod(smoothed, 360); end
    end
end