%% SPECTROGRAM OVER TIME

%% ========================================================================
%  LFP ANALYSIS ACROSS DEVELOPMENTAL DAYS (P10 / P11 / P12)
%  FOOOF / specparam PARAMETERISATION
%  ------------------------------------------------------------------------
%  TWO PARALLEL WAYS OF REPORTING THE SAME FITTED PEAKS:
%
%   (A) UNSPLIT  (new, and the one to trust)
%       Every peak whose centre falls in a single 1-12 Hz window is reported,
%       with no band boundary anywhere. Per session you get:
%           lf_npeaks         how many peaks were found in 1-12 Hz
%           dom_cf/pw/bw      the STRONGEST peak, wherever it sits
%           pk1_*, pk2_*, ... all peaks ordered by frequency
%       Plus a long-format CSV with one row per peak, and Figure 8, which
%       plots every peak as a point (CF vs PW) so you can SEE whether a
%       session has one broad low-frequency bump or two separate rhythms.
%
%       WHY THIS MATTERS: in the band-split version, theta_cf is by
%       definition the CF of the strongest peak at or above 4 Hz, so that
%       column CANNOT contain a value below 4 Hz. If a session has a single
%       broad bump sitting on the 4 Hz line (typical at P10), whether its
%       fitted centre lands at 3.95 or 4.05 is fit noise, but the label flips
%       between "slow" and "theta". The resulting theta_cf distribution is
%       truncated at 4 Hz, and part of any apparent developmental increase is
%       just that floor. dom_cf has no such floor.
%
%   (B) BAND-SPLIT  (kept, so you can compare the two directly)
%       slow [1 4] vs theta [4 12], as before. If dom_cf and theta_cf tell
%       the same story, the split was harmless. If they disagree, believe the
%       unsplit numbers and report the split as a secondary analysis.
%
%  Also changed: peak_width_limits(1) lowered 0.8 -> 0.4 Hz, because slow BW
%  was hitting the old 0.8 floor in most P10/P11 sessions (those were not
%  measurements). 0.4 Hz is still >2x the ~0.15 Hz effective resolution.
%
%  Animal ID is parsed from the folder path into the table so you can fit a
%  mixed model (fitlme: metric ~ Day + (1|Animal)) instead of a one-way
%  ANOVA - several animals appear at all three ages, so sessions are NOT
%  independent observations.
% ========================================================================
clear; clc; close all;

% --- 1. CONFIGURATION ---------------------------------------------------
folders_by_day = {

    % ---- P10 ----
    {
    'G:\10_29023_mirtillo\2023-08-31_17-46-58_P10Chornic'
    'G:\15_29316_taro\2024-02-02_19-24-17_P10Chronic'
    'G:\13_29078_MooseTrack\2023-10-19_17-00-06_P10Shank4'
    'G:\semichronic_recordings\P10\28801\2023-05-12_15-23-41_P10Chronic'
    'G:\semichronic_recordings\P10\28854\2023-05-25_17-04-13_P10Chronic'
    'G:\semichronic_recordings\P10\29298\2024-01-24_12-17-30_P10_semichronic'
    }

    % ---- P11 ----
    {
    'G:\10_29023_mirtillo\2023-09-01_15-25-00_P11\2023-09-01_15-22-48_P11ChronicAfternoon'
    'G:\15_29316_taro\2024-02-03_15-38-52_P11afternoon'
    'G:\13_29078_MooseTrack\2023-10-20_17-49-22_P11afternoon_Shank4'
    'G:\semichronic_recordings\P11\28793\2023-05-01_17-49-56_P11Chronic'
    'G:\semichronic_recordings\P11\28901\2023-06-22_20-00-0_P11Chronic'
    }

    % ---- P12 ----
    {
    'G:\semichronic_recordings\P12\28794_wrong\2023-05-02_14-24-26_P12Chronic'
    'G:\15_29316_taro\2024-02-04_16-04-49_P12'
    'G:\13_29078_MooseTrack\2023-10-21_17-12-03_P12Shank4'
    'G:\10_29023_mirtillo\2023-09-02_14-25-18_P12'
    }
 };

day_labels = {'P10', 'P11', 'P12'};
day_colors = [0.00 0.45 0.74;    % blue   - P10
              0.85 0.33 0.10;    % orange - P11
              0.93 0.69 0.13];   % yellow - P12

band_colors = [0.10 0.55 0.20;   % green  - slow  (1-4 Hz)
               0.85 0.33 0.10];  % orange - theta (4-12 Hz)

% Analysis / spectral parameters
Fs         = 500;
window_sec = 10;                  % 0.061 Hz bins, ~0.15 Hz effective resolution
window     = window_sec * Fs;
noverlap   = window / 2;
nfft       = 2^nextpow2(window);

% --- Classic (trapz) bands: unchanged, for backward comparability -------
cfg.theta   = [4 12];
cfg.delta   = [2 4];
cfg.lowfrq  = [2 20];             % band used by RECAP_CHANNEL = 'best_low_frq'
cfg.total   = [2 45];
cfg.ap_fit  = [2 45];
cfg.ap_excl = [2 14];
cfg.line    = [48 52];

% ---- FOOOF / specparam settings ----------------------------------------
cfg.fooof.range             = [0.5 45];  % headroom below the lowest band edge
cfg.fooof.peak_width_limits = [0.5 8];   % min lowered from 0.8 (was hitting floor)
cfg.fooof.max_n_peaks       = 6;
cfg.fooof.min_peak_height   = 0.05;
cfg.fooof.peak_threshold    = 1.5;
cfg.fooof.prox_threshold    = 1.5;
cfg.fooof.aperiodic_mode    = 'knee';   % 'fixed' or 'knee'
cfg.fooof.edge_tol          = 0.3;       % CF this close to the fit floor = edge

% (A) UNSPLIT reporting window - no internal boundary
cfg.fooof.window            = [1 12];
cfg.fooof.report_max_peaks  = 3;         % pk1..pk3, ordered by frequency

% (B) BAND-SPLIT reporting, kept for comparison
cfg.fooof.bands = { 'slow' , [1  4] ; ...
                    'theta', [4 12] };

% Raw-trace / spectrogram parameters
cfg.trace_dur_sec = 4;
cfg.spec_dur_sec  = 60;

ERR_TYPE       = 'sem';
DO_SPECTROGRAM = true;
RECAP_CHANNEL  = 'best_low_frq';  % 'all_mean' | 'best_theta_delta' | 'best_theta' | 'best_low_frq'

num_days = numel(folders_by_day);

theta_filt = designfilt('bandpassiir', 'FilterOrder', 4, ...
    'HalfPowerFrequency1', cfg.theta(1), 'HalfPowerFrequency2', cfg.theta(2), ...
    'SampleRate', Fs);

fprintf('Resolution %.3f Hz | fit range %.2f-%g Hz | unsplit window %g-%g Hz | split at %g Hz\n', ...
    Fs/nfft, cfg.fooof.range(1), cfg.fooof.range(2), ...
    cfg.fooof.window(1), cfg.fooof.window(2), cfg.fooof.bands{1,2}(2));

% --- 2. PER-SESSION SPECTRA + METRICS -----------------------------------
day_mean_pxx = cell(num_days, 1);
day_err_pxx  = cell(num_days, 1);
day_nsess    = zeros(num_days, 1);
day_sessions = cell(num_days, 1);
freq_axis    = [];

for d = 1:num_days
    sessions = folders_by_day{d};
    n_sess   = numel(sessions);
    session_spectra = [];
    sess_structs    = struct([]);

    for s = 1:n_sess
        current_dir = sessions{s};
        fprintf('[%s] (%d/%d) %s\n', day_labels{d}, s, n_sess, current_dir);

        % --- 2a. Load (or generate) LFP ---
        mat_file_path = fullfile(current_dir, 'lfp_all.mat');
        try
            if exist(mat_file_path, 'file')
                raw = load(mat_file_path);
                if isfield(raw, 'lfp_data')
                    lfp_data = raw.lfp_data;
                elseif isfield(raw, 'lfp_all')
                    lfp_data = raw.lfp_all;
                else
                    error('No ''lfp_data''/''lfp_all'' field in %s', mat_file_path);
                end
            else
                npx_data = npx_load(current_dir, 'lfpChannels', 'all');
                lfp_data = npx_data.probes.lfp;
                save(mat_file_path, 'lfp_data', '-v7.3');
            end
        catch ME
            warning('Skipping %s: %s', current_dir, ME.message);
            continue;
        end

        % --- 2b. Per-channel PSDs ---
        num_channels = size(lfp_data.y, 2);
        [pxx1, f]      = pwelch(lfp_data.y(:, 1), window, noverlap, nfft, Fs);
        pxx_all        = zeros(numel(f), num_channels);
        pxx_all(:, 1)  = pxx1;
        for ix = 2:num_channels
            pxx_all(:, ix) = pwelch(lfp_data.y(:, ix), window, noverlap, nfft, Fs);
        end
        theta_idx = f >= cfg.theta(1) & f <= cfg.theta(2);
        delta_idx = f >= cfg.delta(1) & f <= cfg.delta(2);

       chan_theta = trapz(f(theta_idx), pxx_all(theta_idx, :), 1);
        chan_delta = trapz(f(delta_idx), pxx_all(delta_idx, :), 1);
        chan_td    = chan_theta ./ chan_delta;

        low_idx    = f >= cfg.lowfrq(1) & f <= cfg.lowfrq(2);
        chan_low   = trapz(f(low_idx), pxx_all(low_idx, :), 1);   % 2-12 Hz power

        session_mean = mean(pxx_all, 2);
        if isempty(freq_axis), freq_axis = f; end

     [~, best_ch]    = max(chan_theta);
        [~, best_ch_td] = max(chan_td);
        [~, best_ch_low]= max(chan_low);      % highest 2-12 Hz power

        % --- 2c. PSD feeding the recap metrics ---
        switch lower(RECAP_CHANNEL)
            case 'all_mean'
                recap_psd = session_mean;            recap_ch = NaN;
            case 'best_theta_delta'
                recap_psd = pxx_all(:, best_ch_td);  recap_ch = best_ch_td;
            case 'best_theta'
                recap_psd = pxx_all(:, best_ch);     recap_ch = best_ch;
            case 'best_low_frq'
                recap_psd = pxx_all(:, best_ch_low); recap_ch = best_ch_low;
            otherwise
                error('Unknown RECAP_CHANNEL: %s', RECAP_CHANNEL);
        end
        m = compute_theta_metrics(f, recap_psd, cfg);

        % --- 2c-bis. FOOOF fit, then BOTH reporting schemes ---
        fm  = fooof_fit(f, recap_psd, cfg.fooof);
        wpk = fooof_window_peaks(fm, cfg.fooof);   % (A) unsplit 1-12 Hz
        bpk = fooof_band_peaks(fm, cfg.fooof);     % (B) band-split
        fprintf(['        R2=%.3f exp=%.2f | UNSPLIT: %d peak(s) in %g-%g, ', ...
                 'dominant CF=%.2f PW=%.2f BW=%.2f | SPLIT: slow CF=%.2f, theta CF=%.2f\n'], ...
                fm.r2, fm.exponent, wpk.lf_npeaks, cfg.fooof.window(1), cfg.fooof.window(2), ...
                wpk.dom_cf, wpk.dom_pw, wpk.dom_bw, bpk.slow_cf, bpk.theta_cf);

        % --- 2d. Raw theta snippet + spectrogram segment ---
        seg = extract_theta_snippet(lfp_data.y(:, best_ch), theta_filt, Fs, cfg.trace_dur_sec);
        Nspec   = min(round(cfg.spec_dur_sec * Fs), size(lfp_data.y, 1));
        specseg = lfp_data.y(1:Nspec, best_ch);

        % --- 2e. Store ---
        rec = struct();
        rec.day        = day_labels{d};
        rec.day_idx    = d;
        rec.sess_idx   = s;
        rec.animal     = parse_animal_id(current_dir);   % for mixed models
        rec.folder     = current_dir;
        rec.nchan      = num_channels;
        rec.best_ch    = best_ch;
        rec.recap_ch   = recap_ch;
        rec.recap_basis= RECAP_CHANNEL;
        % classic band metrics
        rec.peak_freq  = m.peak_freq;
        rec.centroid   = m.centroid;
        rec.spread     = m.spread;
        rec.P_theta    = m.P_theta;
        rec.rel_theta  = m.rel_theta;
        rec.theta_delta= m.theta_delta;
        rec.theta_over_ap = m.theta_over_ap;
        rec.ap_exponent= m.ap_exponent;
        % FOOOF aperiodic + model quality
        rec.ff_offset  = fm.offset;
        rec.ff_knee    = fm.knee;
        rec.ff_exponent= fm.exponent;
        rec.ff_r2      = fm.r2;
        rec.ff_error   = fm.error;
        rec.ff_npeaks  = size(fm.peak_params, 1);
        % (A) UNSPLIT window metrics
        wfn = fieldnames(rmfield(wpk, 'peaks'));
        for q = 1:numel(wfn), rec.(wfn{q}) = wpk.(wfn{q}); end
        % (B) BAND-SPLIT metrics
        bfn = fieldnames(bpk);
        for q = 1:numel(bfn), rec.(bfn{q}) = bpk.(bfn{q}); end
        rec.pw_diff    = bpk.theta_pw - bpk.slow_pw;
        rec.pw_ratio   = 10^(rec.pw_diff);
        rec.cf_gap     = bpk.theta_cf - bpk.slow_cf;
        % heavy fields (stripped before the table)
        rec.lf_peaks   = wpk.peaks;   % all peaks in the window, [CF PW BW]
        rec.fm         = fm;
        rec.seg        = seg;
        rec.specseg    = specseg;

        if isempty(sess_structs), sess_structs = rec; else, sess_structs(end+1) = rec; end %#ok<SAGROW>
        session_spectra = [session_spectra, recap_psd]; %#ok<AGROW>
    end

    % --- 2f. Average across sessions of this day ---
    if isempty(session_spectra)
        warning('No usable sessions for %s.', day_labels{d});
        day_mean_pxx{d} = []; day_err_pxx{d} = [];
    else
        n  = size(session_spectra, 2);
        day_mean_pxx{d} = mean(session_spectra, 2);
        sd = std(session_spectra, 0, 2);
        if strcmpi(ERR_TYPE, 'sem'), day_err_pxx{d} = sd / sqrt(n);
        else,                        day_err_pxx{d} = sd; end
        day_nsess(d) = n;
    end
    day_sessions{d} = sess_structs;
    fprintf('  -> %s averaged over %d session(s)\n', day_labels{d}, day_nsess(d));
end

all_sessions = struct([]);
for d = 1:num_days
    if ~isempty(day_sessions{d})
        if isempty(all_sessions), all_sessions = day_sessions{d};
        else, all_sessions = [all_sessions, day_sessions{d}]; end %#ok<AGROW>
    end
end

switch lower(RECAP_CHANNEL)
    case 'all_mean',         basis_str = 'all-channel mean';
    case 'best_theta_delta', basis_str = 'single ch: max theta/delta';
    case 'best_theta',       basis_str = 'single ch: max theta power';
    otherwise,               basis_str = RECAP_CHANNEL;
end

% --- 2g. EXPORT: wide (one row per session) + long (one row per peak) ----
if ~isempty(all_sessions)
    T = struct2table(rmfield(all_sessions, {'seg','specseg','fm','lf_peaks'}));
    writetable(T, 'fooof_metrics_by_session.csv');

    % Long format: every peak in the 1-12 Hz window gets its own row.
    % This is the table to use for a mixed model or for plotting the peak cloud.
    Lday = {}; Lanimal = {}; Lsess = []; Lcf = []; Lpw = []; Lbw = []; Lrank = [];
    for i = 1:numel(all_sessions)
        P = all_sessions(i).lf_peaks;
        if isempty(P), continue; end
        [~, ord] = sort(P(:,2), 'descend');   % rank 1 = strongest
        P = P(ord, :);
        for k = 1:size(P, 1)
            Lday{end+1,1}    = all_sessions(i).day;    %#ok<SAGROW>
            Lanimal{end+1,1} = all_sessions(i).animal; %#ok<SAGROW>
            Lsess(end+1,1)   = all_sessions(i).sess_idx; %#ok<SAGROW>
            Lcf(end+1,1)     = P(k,1); %#ok<SAGROW>
            Lpw(end+1,1)     = P(k,2); %#ok<SAGROW>
            Lbw(end+1,1)     = P(k,3); %#ok<SAGROW>
            Lrank(end+1,1)   = k;      %#ok<SAGROW>
        end
    end
    TL = table(Lday, Lanimal, Lsess, Lcf, Lpw, Lbw, Lrank, ...
        'VariableNames', {'day','animal','sess_idx','CF','PW','BW','rank'});
    writetable(TL, 'fooof_peaks_long.csv');

    save('fooof_metrics_by_session.mat', 'T', 'TL', 'all_sessions', 'day_sessions', ...
         'day_mean_pxx', 'day_err_pxx', 'freq_axis', 'cfg');
end

% --- 2h. QUALITY CONTROL + BOUNDARY DIAGNOSTIC --------------------------
fprintf('\n--- FOOOF quality control ---\n');
if ~isempty(all_sessions)
    r2v = [all_sessions.ff_r2];
    fprintf('Model R^2: min %.3f | median %.3f | %d session(s) below 0.90\n', ...
        min(r2v), median(r2v), nnz(r2v < 0.90));
    npv = [all_sessions.lf_npeaks];
    fprintf('Peaks in %g-%g Hz: %d session(s) with 0, %d with 1, %d with 2, %d with 3+\n', ...
        cfg.fooof.window(1), cfg.fooof.window(2), ...
        nnz(npv==0), nnz(npv==1), nnz(npv==2), nnz(npv>=3));

    % How many peaks sit suspiciously close to the old 4 Hz split? Those are
    % the sessions where the band-split label was decided by fit noise.
    split_f = cfg.fooof.bands{1,2}(2);
    near = 0; tot = 0;
    for i = 1:numel(all_sessions)
        P = all_sessions(i).lf_peaks;
        if isempty(P), continue; end
        near = near + nnz(abs(P(:,1) - split_f) < 0.5);
        tot  = tot + size(P,1);
    end
    fprintf(['BOUNDARY DIAGNOSTIC: %d/%d peaks lie within 0.5 Hz of the %g Hz split.\n' ...
             '  For those, "slow" vs "theta" was decided by fit noise, not biology.\n' ...
             '  Use dom_cf (unsplit) as the primary measure.\n'], near, tot, split_f);

    for b = 1:size(cfg.fooof.bands, 1)
        nm = cfg.fooof.bands{b,1};
        cfv = [all_sessions.([nm '_cf'])];
        edv = [all_sessions.([nm '_edge'])];
        fprintf('%-6s (split): %d/%d with no peak | %d edge-pinned\n', ...
            nm, nnz(isnan(cfv)), numel(cfv), nnz(edv == 1));
    end
end

% --- 3. FIGURE 1: MEAN POWER SPECTRUM BY DAY ----------------------------
figure('Color', 'w', 'Name', 'Mean Power Spectrum by Day', 'Position', [80 300 460 460]); hold on;
valid  = ~cellfun(@isempty, day_mean_pxx);
all_hi = cellfun(@(m,e) m + e, day_mean_pxx(valid), day_err_pxx(valid), 'UniformOutput', false);
all_hi = [all_hi{:}];
mask   = freq_axis >= 1 & freq_axis <= 13;
ymax   = max(max(all_hi(mask, :)));
ylim([0 ymax * 1.10]); yl = ylim;
patch([cfg.fooof.window(1) cfg.fooof.window(1) cfg.fooof.window(2) cfg.fooof.window(2)], ...
      [yl(1) yl(2) yl(2) yl(1)], [0.85 0.85 0.85], 'FaceAlpha', 0.35, ...
      'EdgeColor', 'none', 'HandleVisibility', 'off');
plotted_labels = {};
for d = 1:num_days
    if isempty(day_mean_pxx{d}), continue; end
    mu = day_mean_pxx{d}; err = day_err_pxx{d};
    lo = max(mu - err, 0); hi = mu + err;
    fill([freq_axis; flipud(freq_axis)], [hi; flipud(lo)], day_colors(d,:), ...
         'FaceAlpha', 0.20, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(freq_axis, mu, 'Color', day_colors(d,:), 'LineWidth', 1.5);
    plotted_labels{end+1} = sprintf('%s (n=%d)', day_labels{d}, day_nsess(d)); %#ok<SAGROW>
end
xlim([0 13]); xlabel('Frequency (Hz)'); ylabel('Power Density (\muV^2/Hz)');
title({sprintf('Mean Power Spectrum (\\pm %s)', upper(ERR_TYPE)), ...
       sprintf('basis: %s', basis_str)});
legend(plotted_labels, 'Location', 'northeast'); grid on; box on;

% --- 4. FIGURE 2: RAW THETA TRACES BY AGE -------------------------------
rep = nan(num_days, 1);
for d = 1:num_days
    S = day_sessions{d};
    if isempty(S), continue; end
    pth = [S.P_theta];
    [~, order] = sort(pth);
    rep(d) = order(ceil(numel(order)/2));
end

ybroad = 0;
for d = 1:num_days
    if isnan(rep(d)), continue; end
    ybroad = max(ybroad, prctile(abs(day_sessions{d}(rep(d)).seg.broad), 99.9));
end
if ybroad == 0, ybroad = 1; end

figure('Color', 'w', 'Name', 'Raw theta traces by age', 'Position', [560 250 560 520]);
for d = 1:num_days
    subplot(num_days, 1, d); hold on;
    if isnan(rep(d))
        title(sprintf('%s: no data', day_labels{d})); axis off; continue;
    end
    seg = day_sessions{d}(rep(d)).seg;
    plot(seg.t, seg.broad, 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
    plot(seg.t, seg.theta, 'Color', day_colors(d,:), 'LineWidth', 1.2);
    ylim([-ybroad ybroad]); xlim([0 cfg.trace_dur_sec]);
    ylabel('\muV'); box on;
    title(sprintf('%s  (ch %d, theta 4-12 Hz overlaid on broadband)', ...
        day_labels{d}, day_sessions{d}(rep(d)).best_ch));
    if d == num_days, xlabel('Time (s)'); end
end

% --- 5. FIGURE 3: SPECTROGRAMS BY AGE (optional) ------------------------
if DO_SPECTROGRAM
    figure('Color', 'w', 'Name', 'Spectrograms by age', 'Position', [560 250 560 520]);
    winS = round(4 * Fs); ovS = round(3 * Fs); nfS = 2^nextpow2(winS);
    for d = 1:num_days
        subplot(num_days, 1, d);
        if isnan(rep(d)), title(sprintf('%s: no data', day_labels{d})); axis off; continue; end
        x = day_sessions{d}(rep(d)).specseg;
        [Sx, F, Tt] = spectrogram(x, hann(winS), ovS, nfS, Fs);
        imagesc(Tt, F, 10*log10(abs(Sx).^2 + eps)); axis xy; ylim([0 15]);
        hold on;
        yline(1, 'w:'); yline(cfg.theta(1), 'w--'); yline(cfg.theta(2), 'w--');
        ylabel('Freq (Hz)'); colorbar; colormap(parula);
        title(sprintf('%s spectrogram (ch %d)', day_labels{d}, day_sessions{d}(rep(d)).best_ch));
        if d == num_days, xlabel('Time (s)'); end
    end
end

% --- 6. FIGURE 4: CLASSIC BAND METRICS ACROSS DAYS ----------------------
vals = @(field) collect_by_day(day_sessions, field, num_days);

figure('Color', 'w', 'Name', 'Classic band metrics by age', 'Position', [120 80 1000 520]);
panels = {
    'peak_freq'    , 'Peak theta freq (Hz)';
    'centroid'     , 'Theta centroid (Hz)';
    'spread'       , 'Theta spread (Hz)';
    'P_theta'      , 'Abs theta power (\muV^2)';
    'rel_theta'    , 'Relative theta power';
    'theta_delta'  , 'Theta / Delta ratio (2-4)';
    'theta_over_ap', 'Theta peak / aperiodic';
    'ap_exponent'  , 'Aperiodic exponent (log-log)';
    };
for p = 1:size(panels, 1)
    ax = subplot(2, 4, p);
    plot_metric(ax, vals(panels{p,1}), day_labels, day_colors, panels{p,2});
end
sgtitle(sprintf('Classic band metrics by day (mean \\pm SEM; points = sessions)  |  basis: %s', basis_str));

% --- 7. FIGURE 5: FOOOF DECOMPOSITION (representative session per day) --
figure('Color', 'w', 'Name', 'FOOOF decomposition by age', ...
       'Position', [60 40 1150 max(300, 260*num_days)]);
for d = 1:num_days
    if isnan(rep(d)), continue; end
    fm = day_sessions{d}(rep(d)).fm;
    if isempty(fm.f), continue; end
    col = day_colors(d, :);

    subplot(num_days, 3, (d-1)*3 + 1); hold on;
    plot(fm.f, 10.^fm.ps, 'k-', 'LineWidth', 1.2);
    xlim([0 20]); box on; ylabel('Power (\muV^2/Hz)');
    title(sprintf('%s  measured PSD (ch %d)', day_labels{d}, day_sessions{d}(rep(d)).recap_ch));
    if d == num_days, xlabel('Frequency (Hz)'); end

    % >>> inspect the LEFT EDGE here for a hardware high-pass roll-off <<<
    subplot(num_days, 3, (d-1)*3 + 2); hold on;
    plot(log10(fm.f), fm.ps,      'k-',  'LineWidth', 1.0);
    plot(log10(fm.f), fm.ap_fit,  ':',   'Color', [0.55 0.55 0.55], 'LineWidth', 2.5);
    plot(log10(fm.f), fm.fooofed, '-',   'Color', col, 'LineWidth', 1.4);
    box on; ylabel('Log power');
    legend({'data','aperiodic','full model'}, 'Location', 'southwest', 'Box', 'off', 'FontSize', 7);
    title(sprintf('exponent = %.2f | R^2 = %.3f', fm.exponent, fm.r2), 'FontWeight', 'normal');
    if d == num_days, xlabel('Log frequency'); end

    % Flattened spectrum: ALL peaks in the unsplit window are labelled, and
    % the old 4 Hz split is drawn as a reference line only.
    subplot(num_days, 3, (d-1)*3 + 3); hold on;
    yl2 = [min(-0.02, min(fm.flat)), max(fm.flat)*1.45 + 0.05];
    patch([cfg.fooof.window(1) cfg.fooof.window(1) cfg.fooof.window(2) cfg.fooof.window(2)], ...
          [yl2(1) yl2(2) yl2(2) yl2(1)], [0.85 0.85 0.85], ...
          'FaceAlpha', 0.25, 'EdgeColor', 'none');
    plot(fm.f, fm.flat,     'k-', 'LineWidth', 1.0);
    plot(fm.f, fm.peak_fit, '-',  'Color', col, 'LineWidth', 1.6);
    yline(0, 'k:');
    xline(cfg.fooof.range(1), 'k--');                       % fit floor
    xline(cfg.fooof.bands{1,2}(2), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2, ...
          'Label', 'old split', 'LabelVerticalAlignment', 'bottom', 'FontSize', 7);
    annotate_window_peaks(fm, cfg.fooof);
    xlim([0 20]); ylim(yl2); box on;
    ylabel('Log power - aperiodic');
    title(sprintf('all peaks in %g-%g Hz (no band split)', ...
        cfg.fooof.window(1), cfg.fooof.window(2)), 'FontWeight', 'normal');
    if d == num_days, xlabel('Frequency (Hz)'); end
end
sgtitle('FOOOF / specparam decomposition (representative session per age)');

% --- 8. FIGURE 6: PEAK PARAMETERS ACROSS DAYS ---------------------------
day_sessions_clean = mask_edge_peaks(day_sessions, cfg.fooof);
valsc = @(field) collect_by_day(day_sessions_clean, field, num_days);

figure('Color', 'w', 'Name', 'FOOOF peak parameters by age', 'Position', [100 40 1250 640]);
panels_ff = {
    'dom_cf'     , 'DOMINANT CF (Hz, 1-12)';      % <- primary, no boundary
    'dom_pw'     , 'DOMINANT PW (log10 over 1/f)';
    'dom_bw'     , 'DOMINANT BW (Hz)';
    'lf_npeaks'  , 'N peaks in 1-12 Hz';
    'ff_exponent', 'Aperiodic exponent (FOOOF)';
    'slow_cf'    , 'Slow CF (Hz, split 1-4)';
    'slow_pw'    , 'Slow PW (log10 over 1/f)';
    'slow_bw'    , 'Slow BW (Hz)';
    'theta_cf'   , 'Theta CF (Hz, split 4-12)';   % <- truncated at 4 Hz
    'ff_offset'  , 'Aperiodic offset';
    'theta_pw'   , 'Theta PW (log10 over 1/f)';
    'theta_bw'   , 'Theta BW (Hz)';
    'theta_fold' , 'Theta peak (x above 1/f)';
    'pw_diff'    , 'Theta PW - Slow PW (log10)';
    'ff_r2'      , 'Model R^2';
    };
for p = 1:size(panels_ff, 1)
    ax = subplot(3, 5, p);
    plot_metric(ax, valsc(panels_ff{p,1}), day_labels, day_colors, panels_ff{p,2});
end
sgtitle(sprintf(['Top row = UNSPLIT (primary). Rows 2-3 = band-split (secondary, ' ...
                 'theta CF is truncated at %g Hz)  |  basis: %s'], ...
                 cfg.fooof.bands{1,2}(2), basis_str));

% --- 9. FIGURE 7: PAIRED SLOW vs THETA WITHIN SESSION -------------------
figure('Color', 'w', 'Name', 'Slow vs Theta (paired)', 'Position', [140 100 980 400]);
pair_fields = {'pw' , 'Peak power above 1/f (log10)'; ...
               'cf' , 'Center frequency (Hz)'; ...
               'bw' , 'Bandwidth (Hz)'};
for q = 1:size(pair_fields, 1)
    ax = subplot(1, 3, q); hold(ax, 'on');
    xt = []; xl = {};
    for d = 1:num_days
        S = day_sessions_clean{d};
        if isempty(S), continue; end
        a = [S.(['slow_'  pair_fields{q,1}])];
        b = [S.(['theta_' pair_fields{q,1}])];
        ok = ~isnan(a) & ~isnan(b);
        x1 = (d-1)*3 + 1; x2 = (d-1)*3 + 2;
        for i = find(ok)
            plot(ax, [x1 x2], [a(i) b(i)], '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);
        end
        scatter(ax, repmat(x1, 1, nnz(ok)), a(ok), 32, band_colors(1,:), 'filled', ...
                'MarkerFaceAlpha', 0.7);
        scatter(ax, repmat(x2, 1, nnz(ok)), b(ok), 32, band_colors(2,:), 'filled', ...
                'MarkerFaceAlpha', 0.7);
        if nnz(ok) > 0
            plot(ax, [x1-0.25 x1+0.25], [mean(a(ok)) mean(a(ok))], 'k-', 'LineWidth', 2);
            plot(ax, [x2-0.25 x2+0.25], [mean(b(ok)) mean(b(ok))], 'k-', 'LineWidth', 2);
        end
        xt = [xt x1 x2]; %#ok<AGROW>
        xl = [xl, {'slow'}, {'theta'}]; %#ok<AGROW>
    end
    set(ax, 'XTick', xt, 'XTickLabel', xl, 'XTickLabelRotation', 45);
    xlim(ax, [0.3 num_days*3 - 0.3]);
    ylabel(ax, pair_fields{q,2}); box(ax, 'on');
    title(ax, sprintf('%s  (P10 | P11 | P12)', pair_fields{q,2}), 'FontWeight', 'normal');
end
sgtitle(['Slow vs Theta, paired within session (DESCRIPTIVE ONLY - ' ...
         'n is too small for a meaningful paired test)']);

% --- 10. FIGURE 8: PEAK CLOUD (the unsplit view) ------------------------
% Every peak found in 1-12 Hz is one point. No band assignment anywhere.
% If a day shows two frequency clusters, there are two rhythms; if one broad
% smear straddling 4 Hz, the band split was arbitrary for those sessions.
figure('Color', 'w', 'Name', 'Peak cloud (unsplit 1-12 Hz)', 'Position', [100 60 1050 620]);

subplot(2, 2, [1 2]); hold on;
split_f = cfg.fooof.bands{1,2}(2);
h_leg = []; leg_lbl = {};
for d = 1:num_days
    S = day_sessions{d};
    if isempty(S), continue; end
    for i = 1:numel(S)
        P = S(i).lf_peaks;
        if isempty(P), continue; end
        sz = 30 + 120 ./ max(P(:,3), 0.4);       % smaller marker = broader peak
        hh = scatter(P(:,1), P(:,2), sz, day_colors(d,:), 'filled', ...
                     'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
        if numel(h_leg) < d
            h_leg(d) = hh; leg_lbl{d} = day_labels{d}; %#ok<SAGROW>
        end
    end
end
xline(split_f, 'k--', 'LineWidth', 1.2, 'Label', 'old 4 Hz split');
xlim(cfg.fooof.window); xlabel('Peak center frequency (Hz)');
ylabel('Peak power above 1/f (log10)');
title('Every fitted peak, 1-12 Hz (marker size \propto narrowness)');
legend(h_leg(h_leg~=0), leg_lbl(~cellfun(@isempty, leg_lbl)), 'Location', 'northeast');
box on; grid on;

subplot(2, 2, 3); hold on;
edges = cfg.fooof.window(1):0.5:cfg.fooof.window(2);
for d = 1:num_days
    S = day_sessions{d};
    if isempty(S), continue; end
    cfs = [];
    for i = 1:numel(S)
        if ~isempty(S(i).lf_peaks), cfs = [cfs; S(i).lf_peaks(:,1)]; end %#ok<AGROW>
    end
    if isempty(cfs), continue; end
    histogram(cfs, edges, 'FaceColor', day_colors(d,:), 'FaceAlpha', 0.45, ...
              'EdgeColor', 'none', 'DisplayName', day_labels{d});
end
xline(split_f, 'k--');
xlabel('Peak center frequency (Hz)'); ylabel('Count');
title('Where do peaks actually sit?'); legend('Location', 'northeast'); box on;

subplot(2, 2, 4); hold on;
% Dominant CF per session: the unsplit answer to "has the main rhythm sped up?"
for d = 1:num_days
    S = day_sessions{d};
    if isempty(S), continue; end
    v = [S.dom_cf]; v = v(~isnan(v));
    if isempty(v), continue; end
    xj = d + (rand(size(v)) - 0.5) * 0.16;
    scatter(xj, v, 40, day_colors(d,:), 'filled', 'MarkerFaceAlpha', 0.7);
    plot([d-0.22 d+0.22], [mean(v) mean(v)], 'k-', 'LineWidth', 2);
    plot([d d], mean(v) + [-1 1]*std(v)/sqrt(numel(v)), 'k-', 'LineWidth', 1);
end
yline(split_f, 'k--');
set(gca, 'XTick', 1:num_days, 'XTickLabel', day_labels);
xlim([0.5 num_days+0.5]); ylabel('Dominant peak CF (Hz)');
title('Dominant CF - no 4 Hz floor'); box on;
sgtitle('Unsplit peak reporting: is there one low-frequency bump or two rhythms?');

% --- 11. CONSOLE SUMMARY ------------------------------------------------
all_panels = [panels_ff; panels; {'pw_ratio','Theta/Slow peak ratio'}; {'cf_gap','CF gap (Hz)'}];
fprintf('\n=== Summary (mean +/- SEM across sessions)  [basis: %s] ===\n', basis_str);
for p = 1:size(all_panels, 1)
    v = valsc(all_panels{p,1});
    fprintf('%-34s', all_panels{p,2});
    for d = 1:num_days
        x = v{d}(~isnan(v{d}));
        if isempty(x), fprintf('  %s: n/a', day_labels{d});
        else, fprintf('  %s: %.3g+/-%.2g (n=%d)', day_labels{d}, mean(x), std(x)/sqrt(numel(x)), numel(x)); end
    end
    fprintf('\n');
end
fprintf('\nSaved: fooof_metrics_by_session.csv (wide) / fooof_peaks_long.csv (one row per peak) / .mat\n');
fprintf('Mixed model example:  lme = fitlme(T, ''dom_cf ~ day + (1|animal)'');\n');

% ========================================================================
%  LOCAL FUNCTIONS - classic metrics
% ========================================================================
function m = compute_theta_metrics(f, P, cfg)
    f = f(:); P = P(:);
    ti  = f >= cfg.theta(1) & f <= cfg.theta(2);
    di  = f >= cfg.delta(1) & f <= cfg.delta(2);
    tot = f >= cfg.total(1) & f <= cfg.total(2);

    m.P_theta   = trapz(f(ti),  P(ti));
    P_delta     = trapz(f(di),  P(di));
    P_total     = trapz(f(tot), P(tot));
    m.rel_theta = m.P_theta / P_total;
    m.theta_delta = m.P_theta / P_delta;

    w        = P(ti); fr = f(ti);
    m.centroid = sum(fr .* w) / sum(w);
    m.spread   = sqrt(sum(((fr - m.centroid).^2) .* w) / sum(w));

    tf = find(ti); [~, ri] = max(P(tf)); i0 = tf(ri);
    if i0 > 1 && i0 < numel(f)
        y1 = P(i0-1); y2 = P(i0); y3 = P(i0+1);
        den = (y1 - 2*y2 + y3);
        if den ~= 0, dlt = 0.5*(y1 - y3)/den; else, dlt = 0; end
        dlt = max(min(dlt, 1), -1);
        df  = f(i0+1) - f(i0);
        m.peak_freq = f(i0) + dlt*df;
        m.peak_pow  = y2 - 0.25*(y1 - y3)*dlt;
    else
        m.peak_freq = f(i0); m.peak_pow = P(i0);
    end

    ex = f >= cfg.ap_fit(1) & f <= cfg.ap_fit(2) & P > 0 ...
         & ~(f >= cfg.ap_excl(1) & f <= cfg.ap_excl(2)) ...
         & ~(f >= cfg.line(1)    & f <= cfg.line(2));
    if nnz(ex) >= 5
        pco = polyfit(log10(f(ex)), log10(P(ex)), 1);
        m.ap_exponent   = -pco(1);
        bg              = 10.^polyval(pco, log10(m.peak_freq));
        m.theta_over_ap = m.peak_pow / bg;
    else
        m.ap_exponent = NaN; m.theta_over_ap = NaN;
    end
end

function seg = extract_theta_snippet(x, tfilt, Fs, dur_sec)
    x = double(x(:)); N = numel(x);
    xf  = filtfilt(tfilt, x);
    env = movmean(abs(hilbert(xf)), round(Fs));
    w   = min(round(dur_sec * Fs), N);
    half = floor(w/2);
    lo = half + 1; hi = N - half;
    if hi < lo, lo = 1; hi = N; end
    e = env; e([1:lo-1, hi+1:end]) = -inf;
    [~, c] = max(e);
    a = max(1, c - half); b = min(N, a + w - 1); a = max(1, b - w + 1);
    idx = a:b;
    seg.t     = (0:numel(idx)-1) / Fs;
    seg.broad = x(idx);
    seg.theta = xf(idx);
end

function id = parse_animal_id(pth)
% Pull the animal identifier out of the folder path (the 5-digit code).
    tok = regexp(pth, '(?<!\d)(\d{5})(?!\d)', 'match');
    if isempty(tok), id = 'unknown'; else, id = tok{1}; end
end

function v = collect_by_day(day_sessions, field, num_days)
    v = cell(num_days, 1);
    for d = 1:num_days
        S = day_sessions{d};
        if isempty(S) || ~isfield(S, field), v{d} = []; else, v{d} = [S.(field)]; end
    end
end

function DS = mask_edge_peaks(day_sessions, o)
% NaN out any peak whose centre was pinned to the bottom of the fit range.
    DS = day_sessions;
    names = [o.bands(:,1)', {'dom'}];
    for d = 1:numel(DS)
        S = DS{d};
        if isempty(S), continue; end
        for i = 1:numel(S)
            for b = 1:numel(names)
                nm = names{b};
                if isfield(S, [nm '_edge']) && S(i).([nm '_edge']) == 1
                    S(i).([nm '_cf']) = NaN;
                    S(i).([nm '_pw']) = NaN;
                    S(i).([nm '_bw']) = NaN;
                    if isfield(S, [nm '_fold']), S(i).([nm '_fold']) = NaN; end
                    if strcmp(nm, 'slow') || strcmp(nm, 'theta')
                        S(i).pw_diff = NaN; S(i).pw_ratio = NaN; S(i).cf_gap = NaN;
                    end
                end
            end
        end
        DS{d} = S;
    end
end

function plot_metric(ax, vals, labels, colors, ylab)
    axes(ax); hold(ax, 'on');
    allx = []; grp = [];
    for d = 1:numel(vals)
        vv = vals{d}(:); vv = vv(~isnan(vv));
        if ~isempty(vv)
            xj = d + (rand(size(vv)) - 0.5) * 0.16;
            h  = scatter(ax, xj, vv, 34, colors(d,:), 'filled');
            h.MarkerFaceAlpha = 0.65;
            mu = mean(vv); se = std(vv)/sqrt(numel(vv));
            plot(ax, [d-0.22 d+0.22], [mu mu], 'k-', 'LineWidth', 2);
            plot(ax, [d d], [mu-se mu+se], 'k-', 'LineWidth', 1);
        end
        allx = [allx; vv]; grp = [grp; repmat(d, numel(vv), 1)]; %#ok<AGROW>
    end
    set(ax, 'XTick', 1:numel(vals), 'XTickLabel', labels);
    xlim(ax, [0.5 numel(vals)+0.5]); ylabel(ax, ylab); box(ax, 'on');
    p_an = NaN; p_kw = NaN;
    try, p_an = anova1(allx, grp, 'off'); catch, end
    try, p_kw = kruskalwallis(allx, grp, 'off'); catch, end
    title(ax, sprintf('ANOVA p=%.3g | KW p=%.3g', p_an, p_kw), 'FontWeight', 'normal');
end

function annotate_window_peaks(fm, o)
% Label every peak inside the unsplit window, strongest one highlighted.
    if isempty(fm.peak_params), return; end
    in = fm.peak_params(:,1) >= o.window(1) & fm.peak_params(:,1) <= o.window(2);
    if ~any(in), return; end
    P = fm.peak_params(in, :);
    [~, kdom] = max(P(:,2));
    for k = 1:size(P, 1)
        cf = P(k,1); pw = P(k,2); bw = P(k,3);
        if k == kdom, col = [0.85 0.10 0.10]; lw = 1.8; else, col = [0.35 0.35 0.35]; lw = 1.1; end
        is_edge = cf < fm.f(1) + o.edge_tol;
        ls = '-'; if is_edge, ls = ':'; end
        plot([cf cf], [0 pw], ls, 'Color', col, 'LineWidth', lw);
        plot(cf, pw, 'v', 'MarkerSize', 5, 'MarkerFaceColor', col, 'MarkerEdgeColor', col);
        plot([cf-bw/2 cf+bw/2], [pw/2 pw/2], ls, 'Color', col, 'LineWidth', 1.0);
        lbl = sprintf('  %.2f Hz\n  PW %.2f\n  BW %.2f', cf, pw, bw);
        if is_edge, lbl = [lbl sprintf('\n  EDGE')]; end
        text(cf, pw, lbl, 'Color', col, 'FontSize', 7, 'VerticalAlignment', 'bottom');
    end
end

% ========================================================================
%  LOCAL FUNCTIONS - FOOOF / specparam implementation
% ========================================================================
function fm = fooof_fit(freqs, psd, o)
% Parameterise a power spectrum as aperiodic (1/f) + Gaussian peaks.
%   fm.peak_params : [CF, PW, BW] per peak, where PW is the height above the
%                    aperiodic fit at CF and BW = 2*sigma.
    freqs = freqs(:); psd = psd(:);
    sel = freqs >= o.range(1) & freqs <= o.range(2) & psd > 0 & isfinite(psd);
    f   = freqs(sel);
    ps  = log10(psd(sel));

    fm = struct('f', f, 'ps', ps, 'ap_fit', nan(size(f)), 'peak_fit', zeros(size(f)), ...
                'fooofed', nan(size(f)), 'flat', nan(size(f)), ...
                'aperiodic_params', [], 'gaussian_params', zeros(0,3), ...
                'peak_params', zeros(0,3), 'offset', NaN, 'knee', NaN, ...
                'exponent', NaN, 'r2', NaN, 'error', NaN, 'mode', o.aperiodic_mode);
    if numel(f) < 10, return; end

    ap    = ff_robust_ap(f, ps, o.aperiodic_mode);
    flat0 = ps - ff_ap_model(f, ap, o.aperiodic_mode);

    G = ff_fit_peaks_iter(f, flat0, o);
    G = ff_drop_overlap(G, o);
    if ~isempty(G), G = ff_refit_peaks(f, flat0, G, o); end

    pk  = ff_peak_model(f, G);
    ap  = ff_simple_ap(f, ps - pk, o.aperiodic_mode);
    apf = ff_ap_model(f, ap, o.aperiodic_mode);

    fm.aperiodic_params = ap;
    fm.offset = ap(1);
    if strcmpi(o.aperiodic_mode, 'knee')
        fm.knee = ap(2); fm.exponent = ap(3);
    else
        fm.knee = NaN;   fm.exponent = ap(2);
    end
    fm.gaussian_params = G;
    fm.ap_fit   = apf;
    fm.peak_fit = pk;
    fm.fooofed  = apf + pk;
    fm.flat     = ps - apf;

    res      = ps - fm.fooofed;
    fm.r2    = 1 - sum(res.^2) / sum((ps - mean(ps)).^2);
    fm.error = mean(abs(res));

    if ~isempty(G)
        pw = interp1(f, pk, G(:,1), 'linear', 'extrap');
        P  = [G(:,1), pw, 2*G(:,3)];
        [~, ord] = sort(P(:,1));
        fm.peak_params     = P(ord, :);
        fm.gaussian_params = G(ord, :);
    end
end

function s = fooof_window_peaks(fm, o)
% (A) UNSPLIT reporting: every peak in a single window, no band boundary.
%   lf_npeaks     how many peaks fall in the window
%   dom_*         the strongest peak, wherever in the window it sits
%   pk1_*..pkK_*  all peaks ordered by ASCENDING frequency, NaN-padded
%   s.peaks       full [CF PW BW] matrix (stripped before the wide table)
    win = o.window; K = o.report_max_peaks;
    s = struct();
    P = zeros(0, 3);
    if ~isempty(fm.peak_params)
        in = fm.peak_params(:,1) >= win(1) & fm.peak_params(:,1) <= win(2);
        P  = fm.peak_params(in, :);
    end
    s.lf_npeaks = size(P, 1);

    if isempty(P)
        s.dom_cf = NaN; s.dom_pw = NaN; s.dom_bw = NaN; s.dom_fold = NaN;
    else
        [~, k] = max(P(:,2));
        s.dom_cf = P(k,1); s.dom_pw = P(k,2); s.dom_bw = P(k,3);
        s.dom_fold = 10^P(k,2);
    end
    s.dom_edge = double(~isnan(s.dom_cf) && ~isempty(fm.f) && ...
                        s.dom_cf < fm.f(1) + o.edge_tol);

    [~, ord] = sort(P(:,1));
    Ps = P(ord, :);
    for k = 1:K
        if k <= size(Ps, 1), cf = Ps(k,1); pw = Ps(k,2); bw = Ps(k,3);
        else,                cf = NaN;     pw = NaN;     bw = NaN; end
        s.(sprintf('pk%d_cf', k)) = cf;
        s.(sprintf('pk%d_pw', k)) = pw;
        s.(sprintf('pk%d_bw', k)) = bw;
    end
    s.peaks = P;
end

function s = fooof_band_peaks(fm, o)
% (B) BAND-SPLIT reporting, kept for comparison with the unsplit version.
% CAUTION: each band's CF is truncated at the band edges by construction.
    bands = o.bands;
    nb    = size(bands, 1);
    s     = struct();
    for b = 1:nb
        nm = bands{b,1}; rg = bands{b,2};
        cf = NaN; pw = NaN; bw = NaN;
        if ~isempty(fm.peak_params)
            in = ff_in_band(fm.peak_params(:,1), rg, b, nb);
            if any(in)
                pp = fm.peak_params(in, :);
                [~, k] = max(pp(:,2));
                cf = pp(k,1); pw = pp(k,2); bw = pp(k,3);
            end
        end
        s.([nm '_cf'])   = cf;
        s.([nm '_pw'])   = pw;
        s.([nm '_bw'])   = bw;
        s.([nm '_fold']) = 10^pw;
        s.([nm '_edge']) = double(~isnan(cf) && ~isempty(fm.f) && ...
                                  cf < fm.f(1) + o.edge_tol);
    end
end

function in = ff_in_band(cf, rg, band_idx, n_bands)
    if band_idx < n_bands
        in = cf >= rg(1) & cf <  rg(2);   % half-open: no double counting
    else
        in = cf >= rg(1) & cf <= rg(2);
    end
end

function L = ff_ap_model(f, p, mode)
    if strcmpi(mode, 'knee')
        L = p(1) - log10(abs(p(2)) + f.^p(3));
    else
        L = p(1) - p(2) * log10(f);
    end
end

function p = ff_simple_ap(f, ps, mode)
    off0 = ps(1);
    exp0 = -(ps(end) - ps(1)) / (log10(f(end)) - log10(f(1)));
    if strcmpi(mode, 'knee'), p0 = [off0, 0, exp0]; else, p0 = [off0, exp0]; end
    obj  = @(p) sum((ps - ff_ap_model(f, p, mode)).^2);
    opts = optimset('Display','off','MaxFunEvals',5e3,'MaxIter',5e3,'TolX',1e-8,'TolFun',1e-10);
    p    = fminsearch(obj, p0, opts);
    if strcmpi(mode, 'knee'), p(2) = abs(p(2)); end
end

function p = ff_robust_ap(f, ps, mode)
% Re-fit the 1/f line using only the lower envelope, so strong oscillations
% do not drag the aperiodic component upward.
    p    = ff_simple_ap(f, ps, mode);
    flat = ps - ff_ap_model(f, p, mode);
    flat(flat < 0) = 0;
    thr  = ff_pct(flat, 2.5);
    keep = flat <= thr;
    if nnz(keep) >= 8
        p = ff_simple_ap(f(keep), ps(keep), mode);
    end
end

function G = ff_fit_peaks_iter(f, flat, o)
% Greedy search: take the tallest bump, fit a Gaussian, subtract, repeat.
    G    = zeros(0, 3);
    fres = median(diff(f));
    work = flat;
    n    = numel(f);
    for k = 1:o.max_n_peaks
        [mx, i0] = max(work);
        if mx <= o.peak_threshold * std(work) || mx <= o.min_peak_height, break; end
        cf   = f(i0);
        half = mx / 2;
        il = i0; while il > 1 && work(il) > half, il = il - 1; end
        ir = i0; while ir < n && work(ir) > half, ir = ir + 1; end
        dl = i0 - il; dr = ir - i0;
        if work(il) > half, dl = NaN; end
        if work(ir) > half, dr = NaN; end
        ss = min([dl dr]);
        if isnan(ss) || ss == 0, ss = max([dl dr 1]); end
        if isnan(ss), ss = 1; end
        fwhm = ss * 2 * fres;
        gs   = fwhm / (2 * sqrt(2*log(2)));
        gs   = min(max(gs, o.peak_width_limits(1)/2), o.peak_width_limits(2)/2);
        G(end+1, :) = [cf, mx, gs]; %#ok<AGROW>
        work = work - ff_gauss(f, cf, mx, gs);
    end
end

function G = ff_drop_overlap(G, o)
    if size(G, 1) < 2, return; end
    [~, ord] = sort(G(:,1)); G = G(ord, :);
    drop = false(size(G,1), 1);
    for i = 1:size(G,1)-1
        if (G(i+1,1) - o.prox_threshold*G(i+1,3)) < (G(i,1) + o.prox_threshold*G(i,3))
            if G(i,2) < G(i+1,2), drop(i) = true; else, drop(i+1) = true; end
        end
    end
    G = G(~drop, :);
end

function G = ff_refit_peaks(f, flat, G0, o)
    p0   = reshape(G0', 1, []);
    obj  = @(p) sum((flat - ff_peak_model(f, ff_clamp(reshape(p,3,[])', f, o))).^2);
    opts = optimset('Display','off','MaxFunEvals',600*numel(p0), ...
                    'MaxIter',600*numel(p0),'TolX',1e-6,'TolFun',1e-8);
    p = fminsearch(obj, p0, opts);
    G = ff_clamp(reshape(p, 3, [])', f, o);
    G = G(G(:,2) > 0.5*o.min_peak_height, :);
end

function G = ff_clamp(G, f, o)
    G(:,1) = min(max(G(:,1), f(1)), f(end));
    G(:,2) = max(G(:,2), 0);
    G(:,3) = min(max(abs(G(:,3)), o.peak_width_limits(1)/2), o.peak_width_limits(2)/2);
end

function y = ff_peak_model(f, G)
    y = zeros(size(f));
    for i = 1:size(G, 1)
        y = y + ff_gauss(f, G(i,1), G(i,2), G(i,3));
    end
end

function y = ff_gauss(f, cf, h, s)
    y = h * exp(-((f - cf).^2) ./ (2 * s^2));
end

function q = ff_pct(x, p)
    x = sort(x(:)); n = numel(x);
    if n == 0, q = NaN; return; end
    idx = max(1, min(n, round(p/100 * n)));
    q = x(idx);
end
