% BATCH ACGs + FIRST TWO OSCILLATORY PEAKS + BLOCK-SHUFFLE TEST
% Self-contained (local functions at the bottom; needs R2016b+).
%
% WHAT THIS DOES
%   Per unit: ACG -> PSD -> the FIRST TWO local maxima inside the search band,
%   each taken after its own preceding trough (the trough for peak 2 is the
%   minimum between peak 1 and peak 2), each gated by a relative prominence.
%   A unit may have 0, 1 or 2 peaks; nothing is forced.
%   Per peak: the observed power is tested against the block-shuffled null.
%   Per developmental day: how many units have peak 1 / peak 2, how many of
%   those exceed their own shuffles, and how often the SAME detector fires on
%   the shuffles (the chance rate).
%
%   A second, band-agnostic pass then asks whether each unit has ANY peak in
%   2-10 Hz standing above its own local baseline, and where that peak sits.
%
% WHY THERE ARE SEVERAL BLOCK LENGTHS
%   Block-shuffling with window W preserves a fraction (1 - tau/W) of the spike
%   pairs at lag tau, so the shuffled ACG carries an excess that decays linearly
%   to zero at tau = W. That is a triangular pulse of half-width W, and its
%   spectrum is a lobe whose first zero sits at 1/W. With W = 0.5 s the lobe
%   covers 0-2 Hz, i.e. the null has MORE power there than the data and no slow
%   peak can ever be significant. So each peak is tested against a shuffle whose
%   W is long enough to move that lobe below the peak: W >= wPeriods / f_peak.
%   The p-value under every W is stored (pByW) so the choice can be audited.
%
% ---------------------------------------------------------------------------
% CHANGES IN THIS VERSION (five fixes)
%
% [1] RNG. The stream is now seeded ONCE, by the caller, before the unit loop.
%     Previously thetaPSD called rng(prm.rngSeed) on every unit, and because
%     nBlocks is identical for all units of a session, every unit received the
%     IDENTICAL sequence of block permutations. Per-unit p-values survived that,
%     but the pooled "pseudo-population" null did not: pooling shuffle k across
%     units assumes those shuffles are independent, and they were not.
%
% [2] CHANCE RATE + CALIBRATED TEST. The old test compared the observed power at
%     the winning frequency against the shuffles AT THAT SAME FREQUENCY. That is
%     the correct null only for a frequency fixed a priori; here the frequency is
%     the argmax over a wide band, so the test was anti-conservative. Two things
%     are now reported next to each other:
%       .sig    - the original fixed-frequency test  (liberal, kept for continuity)
%       .sigMax - observed peak vs the MAX-OVER-BAND of each shuffle (calibrated)
%     and nullFracMean, the rate at which the identical detector fires on the
%     shuffles, is printed as its own column together with the excess over it.
%     Report fracSig against nullFracMean, and fracSigMax as the strict number.
%
% [3] THRESHOLD. sigPct is now 95, which nShuf = 100 can actually support (the
%     99th percentile of 100 draws sits on the second-largest value). Raising
%     nShuf to 200-500 is still worthwhile for the final run; the guard in
%     psdDefaults now checks nShuf*(1-sigPct/100) >= 5 rather than a fixed 100.
%
% [4] MATCHED DURATIONS. Block-shuffling truncates the train to whole blocks
%     (Tuse = floor(T/W)*W), so the shuffles previously used slightly fewer
%     spikes than the observed data. Fewer spikes lower the ACG amplitude and
%     therefore the raw power at every frequency, and since the test compares
%     raw values, that bias pointed one way: towards significance. The observed
%     spectrum is now recomputed per block length on EXACTLY the truncated train
%     the shuffles use (PobsW), and the test uses that. The full-length spectrum
%     is still what peak frequencies and the stored Pn are taken from.
%
%   Also fixed in passing: units that fail the block-count check for a given W
%   used to contribute zeros to the pooled null (pulling it down silently); the
%   null is now normalised by the number of units that actually contributed at
%   that W. nanmean/nanstd replaced by mean/std with 'omitnan' (no toolbox).
%
% [5] THE DIP CONTROL IS GONE. The local-baseline rhythmicity pass used to
%     estimate its own chance level by running the detector upside down and
%     counting local MINIMA below -threshold. That estimate was useless in
%     practice: it came out at 60-80 % against a 2-10 % detection rate.
%
%     The reason is that the ACG here is built by mirroring the positive half,
%     so the FFT is real up to a linear phase and the periodogram is the square
%     of a single real variable -- roughly one degree of freedom per resolution
%     element. Squared quantities have a hard floor at zero, so wherever the
%     underlying amplitude crosses zero the power collapses and log10 of it
%     spikes downward without bound, while the upper tail is compressed by the
%     log. A threshold of +/- nSD*scale is therefore not a mirror of anything:
%     it sits near the 5th percentile of the lower tail and past the 99.9th of
%     the upper one. Across the ~30 independent resolution elements in 2-10 Hz
%     that turns into ~79 % "any dip" against ~3 % "any peak" -- which is the
%     gap that was observed. It measured the skew of the estimator, not the
%     false-positive rate of the detector.
%
%     The chance level now comes from each unit's OWN block-shuffled spectra,
%     which are already computed inside thetaPSD and returned as q.Pshn. They
%     share the observed spectrum's degrees of freedom, its skew and its
%     bin-to-bin correlation, so no symmetry assumption is needed. Two levels of
%     inference come out of it: a per-unit p-value (observed band maximum vs the
%     surrogates' band maxima, which accounts for the frequency having been
%     searched for) and a population-level test (the fraction of units detected
%     on surrogate k, pooled across units, gives a confidence interval on the
%     chance level and a direct p-value for the observed fraction).
%
%     Read the note above isiSurrogateSpectra at the bottom before writing this
%     up: the block-shuffle chance level is an UPPER bound, because a shuffle
%     with window W retains a fraction (1 - tau/W) of the rhythm it is meant to
%     destroy. An ISI-permutation alternative is provided.
% ---------------------------------------------------------------------------
%
% ON Z-SCORING: the activity vector is never z-scored because it is never built
%   -- the ACG comes straight from spike times. It would change nothing:
%   z-scoring a binned rate vector shifts its ACG by a constant and scales it by
%   1/var, and both are already removed (mean subtraction before the FFT,
%   per-unit normalisation by broadband power after it).

clear; clc; close all

RUN_DEMO = false;   % true -> synthetic sanity check only, then stop

% 1. Parameters

% ---- Display-ACG parameters --------------------------------------------
binSize     = 0.010;    % 10 ms bins -> fs = 100 Hz
lagLimit    = 1;        % +/- 1 s
smoothSigma = 0.010;

smoothWindow = -3*smoothSigma:binSize:3*smoothSigma;
gaussKernel  = exp(-(smoothWindow.^2)/(2*smoothSigma^2));
gaussKernel  = gaussKernel / sum(gaussKernel);

t_axis = [];

% ---- PSD / detection / shuffle parameters ------------------------------
psdPrm = struct();
psdPrm.binSize        = binSize;      % fs = 1/binSize = 100 Hz
psdPrm.lagLimit       = 2.0;          % -> 0.25 Hz real resolution
psdPrm.nfft           = 4096;         % grid only: 100/4096 = 0.024 Hz
psdPrm.searchBand     = [1 10];       % where peaks may be found (NOT forced)
psdPrm.nPeaks         = 2;            % first two peaks
psdPrm.minProm        = 0.05;         % each peak must exceed its trough by 5 %
psdPrm.refBand        = [1 20];       % broadband normaliser (per unit)
psdPrm.nShuf          = 100;          % 200-500 recommended for the final run
psdPrm.shuffleWindows = [1 2 4];      % s, ascending; one shuffle set per value
psdPrm.wPeriods       = 3;            % W must span >= this many peak periods
psdPrm.detrend        = 'highpass';   % 'highpass' | 'mean'
psdPrm.hpSigma        = 0.15;         % s; corner near 1 Hz -- do NOT interpret
                                      % the rising flank below ~2 Hz
psdPrm.zeroLagBins    = 0;
psdPrm.minSpikes      = 100;
psdPrm.minBlocks      = 20;
psdPrm.fmaxStore      = 20;
psdPrm.sigPct         = 95;           % [3] 95th percentile
psdPrm.rngSeed        = 1;            % [1] used ONCE below, not inside thetaPSD
psdPrm.tRange         = [];

% [1] Seed the stream once, here, for the whole run. Every unit now draws its
%     own permutations, so the pooled null is a pool of independent surrogates.
if ~isempty(psdPrm.rngSeed), rng(psdPrm.rngSeed); end

% RUNTIME: cost scales as nShuf x numel(shuffleWindows), plus one extra ACG per
% block length for the duration-matched observed spectrum (~3 % overhead), plus
% the per-unit surrogate baseline pass of fix [5] (~1 min per 15k units).

if RUN_DEMO
    runSyntheticCheck(psdPrm);
    return
end

% ---- Sessions grouped by day -------------------------------------------
days(1).name = 'P10';
days(1).paths = { ...
    'G:\semichronic_recordings\P10\29298\2024-01-24_12-17-30_P10_semichronic', ...
    'G:\semichronic_recordings\P10\28854\2023-05-25_17-04-13_P10Chronic', ...
    'G:\semichronic_recordings\P10\28801\2023-05-12_15-23-41_P10Chronic', ...
    'G:\10_29023_mirtillo\2023-08-31_17-46-58_P10Chornic', ...
    'G:\15_29316_taro\2024-02-02_19-24-17_P10Chronic', ...
    'G:\13_29078_MooseTrack\2023-10-19_17-00-06_P10Shank4'};

days(2).name = 'P11';
days(2).paths = { ...
    'G:\semichronic_recordings\P11\28793\2023-05-01_17-49-56_P11Chronic', ...
    'G:\semichronic_recordings\P11\28901\2023-06-22_20-00-0_P11Chronic', ...
    'G:\semichronic_recordings\P11\29301\2024-01-25_11-14-15_P11_semichronic_joined', ...
    'G:\10_29023_mirtillo\2023-09-01_15-25-00_P11\2023-09-01_15-22-48_P11ChronicAfternoon', ...
    'G:\15_29316_taro\2024-02-03_15-38-52_P11afternoon', ...
    'G:\13_29078_MooseTrack\2023-10-20_17-49-22_P11afternoon_Shank4'};

days(3).name = 'P12';
days(3).paths = { ...
    'G:\10_29023_mirtillo\2023-09-02_14-25-18_P12', ...
    'G:\15_29316_taro\2024-02-04_16-04-49_P12', ...
    'G:\13_29078_MooseTrack\2023-10-21_17-12-03_P12Shank4', ...
    'G:\semichronic_recordings\P12\28794_wrong\2023-05-02_14-24-26_P12Chronic'};

% 2. Loop over days and sessions
F_psd = psdFreqAxis(psdPrm);
nF    = numel(F_psd);
nShuf = psdPrm.nShuf;
nP    = psdPrm.nPeaks;
Ws    = sort(psdPrm.shuffleWindows);
nW    = numel(Ws);

% ---- local-baseline rhythmicity parameters -----------------------------
% [5] These live up here, before the loop, because the surrogate chance level
%     is computed per unit inside it.
bp = struct();
bp.fitRange   = [1 20];        % Hz, range the baseline is built on
bp.searchBand = [2 10];        % where peaks may be found
bp.bwOctaves  = 1.5;           % baseline window width (2^1.5 = 2.8x in f)
bp.gridN      = 240;
bp.maxPeaks   = 3;             % keep up to this many peaks per cell
bp.nSD        = 2;             % peak > nSD * residual scale
bp.minRatio   = 1.05;          % ...and >= 5 % above the local baseline
bp.chanceW    = 1;             % s, block length used for the chance level

% Which shuffle set the chance level is drawn from. Two constraints pull in
% opposite directions:
%   - the shuffle's own artefact lobe reaches up to 1/W, so W must be long
%     enough that the lobe sits below searchBand(1);
%   - the shuffle retains a fraction (1 - tau/W) of any real rhythm, so W must
%     be as SHORT as possible for the null to be clean.
% W = 1 s is the shortest window in shuffleWindows that satisfies the first.
wChance = find(Ws == bp.chanceW, 1);
if isempty(wChance)
    wChance = 1;
    warning('bp:chanceW', 'W = %g s is not in shuffleWindows; falling back to W = %g s.', ...
            bp.chanceW, Ws(1));
end
if 1/Ws(wChance) > bp.searchBand(1)
    warning('bp:lobe', ['W = %g s puts the shuffle''s own artefact lobe (0-%.2f Hz) inside ' ...
        'the %g-%g Hz search band. The chance rate will be inflated at the low edge; ' ...
        'use a shorter W or raise searchBand(1) above %.2f Hz.'], ...
        Ws(wChance), 1/Ws(wChance), bp.searchBand(1), bp.searchBand(2), 1/Ws(wChance));
end

results = struct('name', {}, 'acg_all', {}, 'sess_mean', {}, 'sess_label', {}, 'sess_nUnits', {});

U = struct('day', {}, 'session', {}, 'unit', {}, 'nSpikes', {}, 'rate', {}, ...
           'hasPeak1', {}, 'freq1', {}, 'prom1', {}, 'p1', {}, 'sig1', {}, ...
           'pMax1', {}, 'sigMax1', {}, 'W1', {}, ...
           'hasPeak2', {}, 'freq2', {}, 'prom2', {}, 'p2', {}, 'sig2', {}, ...
           'pMax2', {}, 'sigMax2', {}, 'W2', {});

Pn_all = zeros(0, nF);           % observed normalised spectra (full length)
HP     = false(0, nP);           % peak detected
SG     = false(0, nP);           % peak above threshold, fixed-frequency null
SGM    = false(0, nP);           % [2] peak above threshold, band-max null
FQ     = nan(0, nP);             % peak frequency
PRM    = nan(0, nP);             % prominence

% [5] per-unit chance accumulators, one row per unit in the SAME order as
%     Pn_all, so every mask built on tbl / qualified applies to them unchanged
CHhit  = false(0, nShuf);        % detector fired on surrogate k
CHrate = nan(0, 1);              % fraction of usable surrogates it fired on
CHp    = nan(0, 1);              % observed band max vs surrogate band maxima
CHsig  = false(0, 1);            % detector fired on the observed spectrum
CHnUse = zeros(0, 1);            % surrogates that produced a usable baseline

sessAcc = struct('day', {}, 'label', {}, 'n', {}, 'nW', {}, ...
                 'PshSum', {}, 'HPshSum', {}, 'PobsSumW', {});

tStart = tic;
for d = 1:numel(days)
    fprintf('\n=== %s ===\n', days(d).name);
    acg_all = []; sess_mean = []; sess_label = {}; sess_nUnits = [];

    for s = 1:numel(days(d).paths)
        sPath = days(d).paths{s};
        label = sessionLabel(sPath);

        unitsFile = findUnitsFile(sPath);
        if isempty(unitsFile)
            warning('No units.mat found in: %s  -> skipped', sPath); continue
        end
        S = load(unitsFile);
        if ~isfield(S, 'units')
            warning('No "units" variable in: %s  -> skipped', unitsFile); continue
        end
        units  = S.units;
        nUnits = numel(units);

        tMin = inf; tMax = -inf;
        for u = 1:nUnits
            st = units(u).spikeTimes;
            if isempty(st), continue; end
            tMin = min(tMin, min(st)); tMax = max(tMax, max(st));
        end
        prmS = psdPrm; prmS.tRange = [tMin tMax];
        fprintf('  %-45s %3d units, %.0f s\n', label, nUnits, tMax - tMin);

        acg_sess = [];
        PshSum   = zeros(nF, nShuf, nW);    % pseudo-population accumulators
        HPshSum  = zeros(nP, nShuf, nW);
        PobsSumW = zeros(nF, nW);           % [4] duration-matched observed
        nAcc     = 0;
        nAccW    = zeros(1, nW);            % units contributing at each W

        for u = 1:nUnits
            st = units(u).spikeTimes;
            if numel(st) < 2, continue; end

            % ---------- display ACG ----------
            acg_half     = calcAcorr(st, binSize, lagLimit);
            acg_half     = acg_half(:);
            acg_negative = flip(acg_half);
            acg_full_raw = [acg_negative(1:end-1); acg_half];
            smooth_acg   = conv(acg_full_raw, gaussKernel, 'same');

            if isempty(t_axis)
                t_axis = linspace(-lagLimit, lagLimit, numel(smooth_acg));
            end
            if numel(smooth_acg) ~= numel(t_axis)
                warning('Unit %d in %s has an unexpected ACG length -> skipped', u, label);
                continue
            end
            if max(smooth_acg) > 0
                acg_norm = smooth_acg / max(smooth_acg);
            else
                acg_norm = smooth_acg;
            end
            acg_sess(end+1, :) = acg_norm(:)';  %#ok<SAGROW>

            % ---------- per-unit PSD, two peaks, shuffles ----------
            q = thetaPSD(st, prmS);

            U(end+1) = struct('day', days(d).name, 'session', label, 'unit', u, ...
                'nSpikes', q.nSpikes, 'rate', q.rate, ...
                'hasPeak1', q.hasPeak(1), 'freq1', q.peakFreq(1), ...
                'prom1', q.prominence(1), 'p1', q.p(1), 'sig1', q.sig(1), ...
                'pMax1', q.pMax(1), 'sigMax1', q.sigMax(1), 'W1', q.wUsed(1), ...
                'hasPeak2', q.hasPeak(2), 'freq2', q.peakFreq(2), ...
                'prom2', q.prominence(2), 'p2', q.p(2), 'sig2', q.sig(2), ...
                'pMax2', q.pMax(2), 'sigMax2', q.sigMax(2), 'W2', q.wUsed(2));  %#ok<SAGROW>

            % ---------- [5] surrogate chance level for the local-baseline
            %                detector, from this unit's own shuffles ----------
            % Runs for EVERY unit that appends a row to Pn_all, including the
            % ones that fail, or the rows stop lining up.
            if isempty(q.Pn) || isempty(q.Pshn) || ~q.okW(wChance)
                CHhit(end+1,:)  = false(1, nShuf);  %#ok<SAGROW>
                CHrate(end+1,1) = NaN;              %#ok<SAGROW>
                CHp(end+1,1)    = NaN;              %#ok<SAGROW>
                CHsig(end+1,1)  = false;            %#ok<SAGROW>
                CHnUse(end+1,1) = 0;                %#ok<SAGROW>
            else
                Cu = unitChanceFromShuffles(q.Pn, q.Pshn(:,:,wChance), F_psd, bp);
                CHhit(end+1,:)  = Cu.hit;           %#ok<SAGROW>
                CHrate(end+1,1) = Cu.rate;          %#ok<SAGROW>
                CHp(end+1,1)    = Cu.p;             %#ok<SAGROW>
                CHsig(end+1,1)  = Cu.obsSig;        %#ok<SAGROW>
                CHnUse(end+1,1) = Cu.nShufUsed;     %#ok<SAGROW>
            end

            if isempty(q.Pn)     % did not qualify (too few spikes / too short)
                Pn_all(end+1,:) = nan(1, nF);      %#ok<SAGROW>
                HP(end+1,:)  = false(1, nP);       %#ok<SAGROW>
                SG(end+1,:)  = false(1, nP);       %#ok<SAGROW>
                SGM(end+1,:) = false(1, nP);       %#ok<SAGROW>
                FQ(end+1,:)  = nan(1, nP);         %#ok<SAGROW>
                PRM(end+1,:) = nan(1, nP);         %#ok<SAGROW>
                continue
            end

            Pn_all(end+1,:) = q.Pn(:)';   %#ok<SAGROW>
            HP(end+1,:)  = q.hasPeak;     %#ok<SAGROW>
            SG(end+1,:)  = q.sig;         %#ok<SAGROW>
            SGM(end+1,:) = q.sigMax;      %#ok<SAGROW>
            FQ(end+1,:)  = q.peakFreq;    %#ok<SAGROW>
            PRM(end+1,:) = q.prominence;  %#ok<SAGROW>

            PshSum  = PshSum  + q.Pshn;
            HPshSum = HPshSum + q.hasPeakSh;
            nAcc    = nAcc + 1;

            % [4] only accumulate the block lengths this unit actually ran, and
            %     accumulate the matching observed spectrum alongside them
            for w = 1:nW
                if q.okW(w)
                    PobsSumW(:,w) = PobsSumW(:,w) + q.PnW(:,w);
                    nAccW(w)      = nAccW(w) + 1;
                end
            end
        end

        if isempty(acg_sess), continue; end
        acg_all            = [acg_all; acg_sess];         %#ok<AGROW>
        sess_mean(end+1,:) = mean(acg_sess, 1, 'omitnan');%#ok<SAGROW>
        sess_label{end+1}  = label;                       %#ok<SAGROW>
        sess_nUnits(end+1) = size(acg_sess, 1);           %#ok<SAGROW>
        sessAcc(end+1) = struct('day', days(d).name, 'label', label, 'n', nAcc, ...
                                'nW', nAccW, 'PshSum', PshSum, 'HPshSum', HPshSum, ...
                                'PobsSumW', PobsSumW);    %#ok<SAGROW>
    end

    results(d).name        = days(d).name;
    results(d).acg_all     = acg_all;
    results(d).sess_mean   = sess_mean;
    results(d).sess_label  = sess_label;
    results(d).sess_nUnits = sess_nUnits;
end
fprintf('\nDone in %.1f min (%d units).\n', toc(tStart)/60, numel(U));

tbl = struct2table(U);
tbl.day     = categorical(tbl.day);
tbl.session = categorical(tbl.session);
dayNames    = {results.name};
qualified   = ~isnan(Pn_all(:,1));

% 3. Group-level statistics
Gday = struct('name', {}, 'stats', {});
for d = 1:numel(dayNames)
    m = (tbl.day == dayNames{d}) & qualified;
    if ~any(m), continue; end
    PshSum = zeros(nF, nShuf, nW); HPshSum = zeros(nP, nShuf, nW);
    PobsSumW = zeros(nF, nW); nA = 0; nAW = zeros(1, nW);
    for k = 1:numel(sessAcc)
        if strcmp(sessAcc(k).day, dayNames{d})
            PshSum   = PshSum   + sessAcc(k).PshSum;
            HPshSum  = HPshSum  + sessAcc(k).HPshSum;
            PobsSumW = PobsSumW + sessAcc(k).PobsSumW;
            nA       = nA  + sessAcc(k).n;
            nAW      = nAW + sessAcc(k).nW;
        end
    end
    Gday(end+1) = struct('name', dayNames{d}, 'stats', groupStats(Pn_all(m,:), ...
        PshSum, HPshSum, PobsSumW, nA, nAW, F_psd, psdPrm, ...
        HP(m,:), SG(m,:), SGM(m,:), FQ(m,:), PRM(m,:)));  %#ok<SAGROW>
end

Gsess = struct('day', {}, 'label', {}, 'stats', {});
for k = 1:numel(sessAcc)
    m = (tbl.session == sessAcc(k).label) & (tbl.day == sessAcc(k).day) & qualified;
    if sum(m) < 5, continue; end
    Gsess(end+1) = struct('day', sessAcc(k).day, 'label', sessAcc(k).label, ...
        'stats', groupStats(Pn_all(m,:), sessAcc(k).PshSum, sessAcc(k).HPshSum, ...
        sessAcc(k).PobsSumW, sessAcc(k).n, sessAcc(k).nW, F_psd, psdPrm, ...
        HP(m,:), SG(m,:), SGM(m,:), FQ(m,:), PRM(m,:)));  %#ok<SAGROW>
end

% ---- console summary ---------------------------------------------------
fprintf('\n============ UNITS WITH AN OSCILLATORY PEAK (search %g-%g Hz) ============\n', ...
        psdPrm.searchBand(1), psdPrm.searchBand(2));
fprintf('sig      = observed > %gth pct of %d shuffles AT THE PEAK FREQUENCY (liberal:\n', ...
        psdPrm.sigPct, nShuf);
fprintf('           the frequency was chosen from the data, so read it against "chance")\n');
fprintf('sigMax   = observed > %gth pct of the shuffles'' MAXIMUM over %g-%g Hz (calibrated)\n', ...
        psdPrm.sigPct, psdPrm.searchBand(1), psdPrm.searchBand(2));
fprintf('chance   = how often the identical detector fires on the shuffles\n');
fprintf('excess   = detected-and-sig minus chance\n\n');
for j = 1:nP
    fprintf('--- PEAK %d ---\n', j);
    fprintf('%-6s %7s %15s %15s %14s %9s %9s %14s %7s\n', 'day', 'nUnits', ...
            'detected', 'sig', 'sigMax', 'chance', 'excess', 'medFreq [IQR]', 'W (s)');
    for d = 1:numel(Gday)
        g = Gday(d).stats;
        fprintf('%-6s %7d %6d (%5.1f%%) %6d (%5.1f%%) %5d (%5.1f%%) %8.1f%% %8.1f%% %6.2f [%4.2f-%4.2f] %6.2f\n', ...
            Gday(d).name, g.n, g.nPeak(j), 100*g.fracPeak(j), ...
            g.nSig(j), 100*g.fracSig(j), g.nSigMax(j), 100*g.fracSigMax(j), ...
            100*g.nullFracMean(j), 100*g.excess(j), ...
            g.medFreq(j), g.iqrFreq(j,1), g.iqrFreq(j,2), g.medW(j));
    end
    fprintf('\n');
end

fprintf('PER SESSION (detected / sig / sigMax)\n%-45s %6s %16s %16s\n', ...
        'session', 'nUnits', 'peak1', 'peak2');
for k = 1:numel(Gsess)
    g = Gsess(k).stats;
    fprintf('%-45s %6d %4d/%-4d/%-4d %4d/%-4d/%-4d\n', Gsess(k).label, g.n, ...
        g.nPeak(1), g.nSig(1), g.nSigMax(1), g.nPeak(2), g.nSig(2), g.nSigMax(2));
end

% 4. Population-average ACG per day, annotated
for d = 1:numel(results)
    if isempty(results(d).acg_all)
        warning('No data for %s -> no figure.', results(d).name); continue
    end
    gi = find(strcmp({Gday.name}, results(d).name), 1);

    mean_acg = mean(results(d).acg_all, 1, 'omitnan');
    sem_acg  = std(results(d).acg_all, 0, 1, 'omitnan') ./ sqrt(size(results(d).acg_all, 1));

    figure('Name', ['Population Average - ' results(d).name], 'Color', 'w');
    fill([t_axis fliplr(t_axis)], [mean_acg+sem_acg fliplr(mean_acg-sem_acg)], ...
         [0.8 0.8 0.8], 'EdgeColor', 'none');
    hold on;
    plot(t_axis, mean_acg, 'k', 'LineWidth', 2);
    xline(0, 'r--');

    if ~isempty(gi)
        g = Gday(gi).stats;
        subtitle(sprintf(['peak1 %.2f Hz: %d/%d detected, %d sig (%d strict, chance %.1f%%)  |  ' ...
                          'peak2 %.2f Hz: %d/%d detected, %d sig (%d strict, chance %.1f%%)'], ...
                 g.medFreq(1), g.nPeak(1), g.n, g.nSig(1), g.nSigMax(1), 100*g.nullFracMean(1), ...
                 g.medFreq(2), g.nPeak(2), g.n, g.nSig(2), g.nSigMax(2), 100*g.nullFracMean(2)), ...
                 'FontSize', 8);
    end
    xlim([-lagLimit lagLimit]);
    xlabel('Lag (s)'); ylabel('Normalized Coincidence');
    title(sprintf('%s - Population Average ACG (%d units, %d sessions)', ...
        results(d).name, size(results(d).acg_all,1), numel(results(d).sess_label)));
    box off; set(gca, 'TickDir', 'out'); hold off;
end

% 5. Session curves by day
figure('Name', 'Session curves by day', 'Color', 'w', 'Position', [100 100 1400 420]);
tl = tiledlayout(1, numel(results), 'TileSpacing', 'compact', 'Padding', 'compact');
for d = 1:numel(results)
    nexttile; hold on;
    if isempty(results(d).sess_mean), title([results(d).name ' (no data)']); continue; end
    nS = size(results(d).sess_mean, 1); cmap = lines(nS);
    for s = 1:nS
        plot(t_axis, results(d).sess_mean(s,:), 'LineWidth', 1.5, 'Color', cmap(s,:), ...
             'DisplayName', sprintf('%s (n=%d)', results(d).sess_label{s}, results(d).sess_nUnits(s)));
    end
    xline(0, 'k--', 'HandleVisibility', 'off');
    xlim([-lagLimit lagLimit]); xlabel('Lag (s)'); title(results(d).name);
    box off; set(gca, 'TickDir', 'out');
    legend('Location', 'south', 'Box', 'off', 'FontSize', 7, 'Interpreter', 'none');
    hold off;
end
ylabel(tl, 'Normalized Coincidence');
title(tl, 'Session-averaged autocorrelograms per day');

% 6. Group spectrum vs the null of EVERY block length
% The lobe that each W injects below 1/W is visible here: the short-W null
% overshoots the data at low frequency, the long-W nulls do not.
% [4] The thin dashed line of each colour is the observed spectrum computed on
%     exactly the truncated train that W's shuffles used -- it should sit on top
%     of the black curve, which is the visual check that the truncation bias is
%     negligible for display even though it mattered for the test.
figure('Name', 'Group PSD vs null', 'Color', 'w', 'Position', [100 100 1400 400]);
tl2 = tiledlayout(1, numel(Gday), 'TileSpacing', 'compact', 'Padding', 'compact');
cmapW = copper(nW + 1);
for d = 1:numel(Gday)
    g = Gday(d).stats;
    nexttile; hold on
    for w = 1:nW
        if all(isnan(g.nullMean(w,:))), continue; end
        fill([F_psd; flipud(F_psd)]', [g.null99(w,:) fliplr(g.null05(w,:))], ...
             cmapW(w,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(F_psd, g.nullMean(w,:), 'Color', cmapW(w,:), 'LineWidth', 1, ...
             'DisplayName', sprintf('null W = %g s', Ws(w)));
        plot(F_psd, g.PobsW(w,:), '--', 'Color', cmapW(w,:), 'LineWidth', 0.6, ...
             'HandleVisibility', 'off');
    end
    plot(F_psd, g.Pobs, 'k', 'LineWidth', 2, 'DisplayName', 'observed');
    for j = 1:nP
        if g.hasGroupPeak(j)
            plot(g.groupPeakFreq(j), g.groupPeakPSD(j), 'v', 'Color', [0.85 0.2 0.2], ...
                 'MarkerFaceColor', [0.85 0.2 0.2], 'HandleVisibility', 'off');
            text(g.groupPeakFreq(j), g.groupPeakPSD(j), sprintf('  %d', j), 'FontSize', 8);
        end
    end
    set(gca, 'YScale', 'log', 'TickDir', 'out'); box off
    xlim(psdPrm.searchBand + [-0.5 2]); xlabel('Frequency (Hz)');
    title(Gday(d).name);
    if d == 1, legend('Box', 'off', 'Location', 'southwest', 'FontSize', 7); end
end
ylabel(tl2, 'Normalized PSD (group mean, log)');
title(tl2, 'Group-mean ACG spectrum vs block-shuffled pseudo-populations');

% 7. Counts per day, for each peak
figure('Name', 'Peak counts', 'Color', 'w', 'Position', [100 100 1150 380]);
for j = 1:nP
    subplot(1, nP+1, j); hold on
    for d = 1:numel(Gday)
        g = Gday(d).stats;
        bar(d, 100*g.fracPeak(j),   0.62, 'FaceColor', [0.62 0.62 0.62], 'EdgeColor', 'none');
        bar(d, 100*g.fracSig(j),    0.40, 'FaceColor', [0.2 0.35 0.7],  'EdgeColor', 'none');
        bar(d, 100*g.fracSigMax(j), 0.20, 'FaceColor', [0.1 0.15 0.35], 'EdgeColor', 'none');
        plot(d + [-0.35 0.35], 100*[g.nullFracMean(j) g.nullFracMean(j)], 'r-', 'LineWidth', 1.4);
        text(d, 100*g.fracPeak(j), sprintf(' %d/%d\n %d sig\n %d strict', ...
             g.nPeak(j), g.n, g.nSig(j), g.nSigMax(j)), ...
             'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
    set(gca, 'XTick', 1:numel(Gday), 'XTickLabel', {Gday.name}, 'TickDir', 'out');
    ylabel('Units (%)'); box off
    title(sprintf('Peak %d  (red = chance)', j), 'FontSize', 9);
end
subplot(1, nP+1, nP+1); hold on   % frequency distributions
edges = psdPrm.searchBand(1):0.5:psdPrm.searchBand(2);
sty   = {'-', ':'};
cmapD = lines(numel(Gday));
for d = 1:numel(Gday)
    for j = 1:nP
        m = (tbl.day == Gday(d).name) & qualified & HP(:,j);
        if sum(m) < 3, continue; end
        histogram(FQ(m,j), edges, 'Normalization', 'probability', 'DisplayStyle', 'stairs', ...
            'EdgeColor', cmapD(d,:), 'LineStyle', sty{j}, 'LineWidth', 1.4, ...
            'DisplayName', sprintf('%s p%d (n=%d)', Gday(d).name, j, sum(m)));
    end
end
xlabel('Peak frequency (Hz)'); ylabel('Fraction'); box off
set(gca, 'TickDir', 'out'); legend('Box', 'off', 'FontSize', 6);
title('grey = detected, blue = sig, dark = strict', 'FontSize', 8);

% 8. Example units: verify the two-peak detection by eye
exIdx = find(qualified & HP(:,1) & HP(:,2));
nEx   = min(12, numel(exIdx));
if nEx > 0
    [~, ord] = sort(PRM(exIdx,2), 'descend');
    exIdx = exIdx(ord(round(linspace(1, numel(ord), nEx))));
    figure('Name', 'Example units', 'Color', 'w', 'Position', [80 80 1200 700]);
    tl3 = tiledlayout(3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    for i = 1:nEx
        r = exIdx(i);
        nexttile; hold on
        plot(F_psd, Pn_all(r,:), 'k', 'LineWidth', 1.2);
        for j = 1:nP
            if HP(r,j)
                plot(FQ(r,j), interp1(F_psd, Pn_all(r,:), FQ(r,j)), 'v', ...
                     'Color', [0.85 0.2 0.2], 'MarkerFaceColor', [0.85 0.2 0.2]);
            end
        end
        set(gca, 'YScale', 'log', 'TickDir', 'out'); box off
        xlim(psdPrm.searchBand + [-0.5 2]);
        title(sprintf('%s u%d: %.2f / %.2f Hz', char(tbl.day(r)), tbl.unit(r), ...
              FQ(r,1), FQ(r,2)), 'FontSize', 8, 'Interpreter', 'none');
    end
    xlabel(tl3, 'Frequency (Hz)'); ylabel(tl3, 'Normalized PSD (log)');
    title(tl3, 'Example units with two detected peaks');
end

%
% ===== RHYTHMICITY ACROSS 2-10 Hz (local baseline, surrogate chance) =====
%
% A cell counts as rhythmic if its ACG power spectrum has ANY peak between 2
% and 10 Hz that rises above its own local baseline. No band is privileged and
% no frequency is assumed; the preferred frequency is whatever the strongest
% qualifying peak sits at, and the distribution of those frequencies is the
% main output.
%
% BASELINE
%   Moving median of log10(PSD) over a fixed width in log-frequency
%   (bwOctaves). Narrower than the window -> stands above it; broader ->
%   absorbed. Same operation the block shuffle performs implicitly (a shuffle
%   with epoch W smooths the spectrum on a ~1/W scale), so the two agree.
%
% CHANCE LEVEL  [5]
%   The same detector, run on each unit's own block-shuffled spectra at
%   W = bp.chanceW. Two levels of inference come out of it:
%     per unit       CHp, the observed band maximum of log10(obs/baseline)
%                    against the surrogates' band maxima. This is the
%                    calibrated per-unit test: it accounts for the frequency
%                    having been searched for across the whole band, which a
%                    fixed-frequency comparison does not.
%     per population nullFrac(k) = fraction of units whose surrogate k was
%                    detected. Pooling surrogate k across units is only valid
%                    because the RNG is seeded once for the run, so surrogate
%                    k of unit A is independent of surrogate k of unit B. The
%                    spread of nullFrac over k is the confidence interval on
%                    the chance level, and the observed fraction is tested
%                    against it directly.
%   Lead with the population test. With nShuf = 100 the smallest attainable
%   per-unit p is 1/101, so BH across this many units has little power until
%   nShuf is raised.

fprintf('Local baselines for %d units... ', size(Pn_all,1)); tic
BL = movBaselinePeaks(Pn_all, F_psd, bp);
fprintf('%.1f s\n', toc);

dayNames = categories(removecats(tbl.day));
nD = numel(dayNames);
ok = BL.valid & isfinite(CHrate);      % needs both a spectrum and a chance level
cmapD = lines(nD);

nDrop = sum(BL.valid & ~isfinite(CHrate));
if nDrop > 0
    fprintf('%d unit(s) had a usable spectrum but no usable surrogates -> excluded.\n', nDrop);
end

% The observed spectrum is scored twice: once here on the whole population, and
% once inside the loop alongside that unit's surrogates. movBaselinePeaks treats
% rows independently, so the two must agree exactly.
nMis = sum(BL.sigAny(ok) ~= CHsig(ok));
if nMis > 0
    warning('chance:consistency', ...
        '%d/%d units disagree between the two detector calls (expected 0).', nMis, sum(ok));
end

% ---- per-unit calibrated p-values + Benjamini-Hochberg ------------------
BL.pSurr  = CHp;
BL.qSurr  = nan(size(CHp));
BL.sigFDR = false(size(CHp));
BL.qSurr(ok)  = bhFDR(CHp(ok));
BL.sigFDR(ok) = BL.qSurr(ok) <= 0.05;

% ---- console summary ---------------------------------------------------
sub = [2 4; 4 6; 6 8; 8 10];      % sub-bands, for a numeric breakdown
fprintf('\n===== RHYTHMIC CELLS, %g-%g Hz (%.1f-octave baseline) =====\n', ...
        bp.searchBand(1), bp.searchBand(2), bp.bwOctaves);
fprintf('chance = the same detector on each unit''s own W = %g s block-shuffled spectra\n', ...
        Ws(wChance));
fprintf('p      = observed fraction vs the %d pseudo-population surrogate fractions\n', nShuf);
fprintf('p floor for the per-unit test is 1/%d = %.4f\n\n', nShuf+1, 1/(nShuf+1));
fprintf('%-6s %8s %16s %20s %9s %8s %16s %10s %11s\n', 'day', 'nUnits', 'rhythmic', ...
        'chance [95% CI]', 'p', 'p<=.05', 'bestFreq [IQR]', 'med ratio', 'med spikes');
for d = 1:nD
    m  = ok & (tbl.day == dayNames{d});
    if ~any(m), continue; end
    obsFrac  = mean(BL.sigAny(m));
    nullFrac = mean(CHhit(m,:), 1);                       % 1 x nShuf
    pPop     = (1 + sum(nullFrac >= obsFrac)) / (numel(nullFrac) + 1);
    ci       = [pctl(nullFrac,2.5) pctl(nullFrac,97.5)];
    fv = BL.bestF(m & BL.sigAny); rv = BL.bestRatio(m & BL.sigAny);
    if isempty(fv), fv = NaN; rv = NaN; end
    fprintf('%-6s %8d %7d (%5.1f%%) %6.2f%% [%4.2f-%4.2f] %9.4f %8d %6.2f [%4.2f-%4.2f] %9.2f %11.0f\n', ...
        dayNames{d}, sum(m), sum(m & BL.sigAny), 100*obsFrac, ...
        100*mean(nullFrac), 100*ci(1), 100*ci(2), pPop, ...
        sum(m & (BL.pSurr <= 0.05)), ...
        median(fv,'omitnan'), pctl(fv,25), pctl(fv,75), median(rv,'omitnan'), ...
        median(tbl.nSpikes(m),'omitnan'));
end
fprintf(['NOTE: detection scales with spike count. If median spikes differ across\n' ...
         'days, part of the rise in "rhythmic" is statistical power, not biology --\n' ...
         'subsample to a matched spike count before claiming the developmental effect.\n']);

fprintf('\nBREAKDOWN BY SUB-BAND (%% of all units with their best peak there)\n');
fprintf('%-6s', 'day'); fprintf('%11s', "2-4 Hz","4-6 Hz","6-8 Hz","8-10 Hz"); fprintf('\n');
for d = 1:nD
    m = ok & (tbl.day == dayNames{d});
    fprintf('%-6s', dayNames{d});
    for b = 1:size(sub,1)
        inb = BL.sigAny & BL.bestF >= sub(b,1) & BL.bestF < sub(b,2);
        fprintf('%10.1f%%', 100*mean(inb(m)));
    end
    fprintf('\n');
end

save('theta_twopeak_results.mat', 'tbl', 'Gday', 'Gsess', 'F_psd', 'psdPrm', 'bp', ...
     'results', 'Pn_all', 'HP', 'SG', 'SGM', 'FQ', 'PRM', 'BL', ...
     'CHhit', 'CHrate', 'CHp', 'CHsig', 'CHnUse', 'wChance', '-v7.3');

% ---- FIGURE 1: distribution of rhythmic cells across the band ---------
figure('Name','Rhythmicity 2-10 Hz','Color','w','Position',[60 300 1250 400]);
tiledlayout(1, 3, 'TileSpacing','compact','Padding','compact');

nexttile; hold on                                  % (a) how many are rhythmic
for d = 1:nD
    m = ok & (tbl.day == dayNames{d});
    if ~any(m), continue; end
    obsFrac  = mean(BL.sigAny(m));
    nullFrac = mean(CHhit(m,:), 1);
    lo = pctl(nullFrac, 2.5); hi = pctl(nullFrac, 97.5);
    bar(d, 100*obsFrac, 0.62, 'FaceColor', cmapD(d,:), 'EdgeColor','none');
    % chance: line at the mean, band spanning the central 95 % of the
    % pseudo-population surrogates
    fill(d + [-0.35 0.35 0.35 -0.35], 100*[lo lo hi hi], [0.25 0.25 0.25], ...
         'FaceAlpha', 0.25, 'EdgeColor','none');
    plot(d + [-0.35 0.35], 100*[1 1]*mean(nullFrac), 'k-', 'LineWidth', 1.5);
    text(d, 100*obsFrac, sprintf(' %d/%d', sum(m & BL.sigAny), sum(m)), ...
         'FontSize', 8, 'HorizontalAlignment','center','VerticalAlignment','bottom');
end
set(gca,'XTick',1:nD,'XTickLabel',dayNames,'TickDir','out'); box off
ylabel('Rhythmic units (%)');
title(sprintf('Any peak %g-%g Hz (black = chance, W = %g s shuffles)', ...
      bp.searchBand(1), bp.searchBand(2), Ws(wChance)),'FontSize',9);

nexttile; hold on                                  % (b) where, as % of all units
edges = bp.searchBand(1):0.5:bp.searchBand(2);
ctr   = edges(1:end-1) + diff(edges)/2;
for d = 1:nD
    m = ok & (tbl.day == dayNames{d});
    if ~any(m), continue; end
    h = histcounts(BL.bestF(m & BL.sigAny), edges) / sum(m) * 100;
    plot(ctr, h, '-', 'Color', cmapD(d,:), 'LineWidth', 1.8, ...
         'DisplayName', sprintf('%s (n=%d)', dayNames{d}, sum(m)));
end
set(gca,'TickDir','out'); box off
xlabel('Preferred frequency (Hz)'); ylabel('% of all units');
legend('Box','off','FontSize',7); title('Prevalence across the band','FontSize',9);

nexttile; hold on                                  % (c) shape only
for d = 1:nD
    m = ok & (tbl.day == dayNames{d}) & BL.sigAny;
    if sum(m) < 10, continue; end
    h = histcounts(BL.bestF(m), edges, 'Normalization','probability') * 100;
    plot(ctr, h, '-', 'Color', cmapD(d,:), 'LineWidth', 1.8, ...
         'DisplayName', sprintf('%s (n=%d)', dayNames{d}, sum(m)));
end
set(gca,'TickDir','out'); box off
xlabel('Preferred frequency (Hz)'); ylabel('% of rhythmic units');
legend('Box','off','FontSize',7);
title('Distribution among rhythmic cells only','FontSize',9);

% ---- FIGURE 2: every rhythmic cell, sorted by preferred frequency -----
figure('Name','Rhythmic cells sorted','Color','w','Position',[60 60 1250 420]);
tiledlayout(1, nD, 'TileSpacing','compact','Padding','compact');
inB = F_psd >= bp.searchBand(1) & F_psd <= bp.searchBand(2);
for d = 1:nD
    m = find(ok & (tbl.day == dayNames{d}) & BL.sigAny);
    nexttile; hold on
    if isempty(m), title([dayNames{d} ' (none)']); continue; end
    [fs, ord] = sort(BL.bestF(m));
    imagesc(F_psd(inB), 1:numel(m), BL.flat(m(ord), inB));
    plot(fs, 1:numel(m), 'k-', 'LineWidth', 1);
    set(gca,'YDir','normal','TickDir','out','CLim',[-0.15 0.30]);
    axis tight; box off
    xlabel('Frequency (Hz)');
    title(sprintf('%s  (%d rhythmic)', dayNames{d}, numel(m)));
    if d == 1, ylabel('Unit (sorted by preferred frequency)'); end
    if d == nD
        c = colorbar; c.Label.String = 'log_{10}(obs / baseline)';
    end
end
colormap(parula);

% ---- FIGURE 3: group spectra and baselines (sanity) -------------------
xt = [1 2 3 4 5 7 10];
figure('Name','Group spectra','Color','w','Position',[60 500 1150 340]);
tiledlayout(1, nD, 'TileSpacing','compact','Padding','compact');
for d = 1:nD
    m = ok & (tbl.day == dayNames{d});
    nexttile; hold on
    plot(F_psd, 10.^median(BL.logP(m,:),1,'omitnan'), 'k', 'LineWidth', 2);
    plot(F_psd, 10.^median(BL.logBase(m,:),1,'omitnan'), '--', ...
         'Color',[.85 .25 .15], 'LineWidth', 1.5);
    xline(bp.searchBand(1), ':', 'Color',[.5 .5 .5]);
    xline(bp.searchBand(2), ':', 'Color',[.5 .5 .5]);
    set(gca,'XScale','log','YScale','log','XTick',xt,'TickDir','out'); box off
    xlim([bp.fitRange(1) 12]);
    title(sprintf('%s   (n = %d)', dayNames{d}, sum(m)));
    if d == 1
        ylabel('PSD (group median)');
        legend({'observed','local baseline'},'Box','off','Location','southwest','FontSize',7);
    end
    xlabel('Frequency (Hz)');
end

% ---- FIGURE 4: detection vs spike count (power control) ---------------
% Cheap check that the developmental rise is not a spike-count effect. The
% chance level is drawn alongside, because it moves with spike count too.
figure('Name','Detection vs spike count','Color','w','Position',[60 120 560 380]);
hold on
qEdges = [0 prctileLocal(tbl.nSpikes(ok), [20 40 60 80]) inf];
ctrN   = nan(1, numel(qEdges)-1);
for d = 1:nD
    m  = ok & (tbl.day == dayNames{d});
    y  = nan(1, numel(qEdges)-1);
    yc = nan(1, numel(qEdges)-1);
    for b = 1:numel(qEdges)-1
        mb = m & tbl.nSpikes >= qEdges(b) & tbl.nSpikes < qEdges(b+1);
        if sum(mb) < 10, continue; end
        y(b)    = 100*mean(BL.sigAny(mb));
        yc(b)   = 100*mean(CHrate(mb), 'omitnan');
        ctrN(b) = median(tbl.nSpikes(mb), 'omitnan');
    end
    plot(ctrN, y, '-o', 'Color', cmapD(d,:), 'LineWidth', 1.6, 'MarkerFaceColor', cmapD(d,:), ...
         'DisplayName', dayNames{d});
    plot(ctrN, yc, ':', 'Color', cmapD(d,:), 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
set(gca, 'XScale', 'log', 'TickDir', 'out'); box off
xlabel('Spikes per unit (quintile median)'); ylabel('Rhythmic units (%)');
legend('Box','off','Location','northwest','FontSize',8);
title({'Solid = observed, dotted = chance.', ...
       'If the day curves separate at matched spike count,', ...
       'the effect is not a power artefact'}, 'FontSize', 9);


% ======================================================================= %
%                            LOCAL FUNCTIONS                              %
%  ======================================================================= %

function f = findUnitsFile(sPath)
    f = '';
    direct = fullfile(sPath, 'units.mat');
    if isfile(direct), f = direct; return; end
    hits = dir(fullfile(sPath, '**', 'units.mat'));
    if ~isempty(hits)
        f = fullfile(hits(1).folder, hits(1).name);
        if numel(hits) > 1
            warning('%d units.mat found under %s -> using %s', numel(hits), sPath, f);
        end
    end
end

% ----------------------------------------------------------------------- %
function label = sessionLabel(sPath)
    parts = strsplit(strrep(sPath, '/', '\'), '\');
    parts = parts(~cellfun(@isempty, parts));
    label = parts{end};
end

% ----------------------------------------------------------------------- %
function out = thetaPSD(spikeTimes, prm)
%THETAPSD  Per-unit ACG spectrum, first nPeaks peaks, and their shuffle tests.
%
%   .hasPeak/.peakFreq/.peakPSD/.troughFreq/.prominence   1 x nPeaks
%   .p/.sig       fixed-frequency test  (liberal; frequency chosen from data)
%   .pMax/.sigMax band-max test         (calibrated for the frequency search)
%   .wUsed                                                1 x nPeaks
%   .pByW/.pMaxByW                                        nPeaks x nW
%   .hasPeakSh                                            nPeaks x nShuf x nW
%   .Pn/.Pshn/.PnW/.okW                                   normalised spectra
%
% Observed and shuffled data go through byte-identical processing AND, since
% fix [4], through identical amounts of data.
%
% The RNG is NOT touched here. Seed once in the caller: reseeding per unit made
% every unit draw the same permutations, which broke the pooled null.
%
% No toolboxes required (no pwelch / findpeaks / prctile).

if nargin < 2 || isempty(prm), prm = struct(); end
prm = psdDefaults(prm);
out = psdEmptyOut(prm);
Ws  = sort(prm.shuffleWindows);
nW  = numel(Ws);
nP  = prm.nPeaks;

st = sort(spikeTimes(:)); st = st(isfinite(st));
if numel(st) < 2, return; end

if isempty(prm.tRange)
    t0 = min(st); t1 = max(st);
else
    t0 = prm.tRange(1); t1 = prm.tRange(2);
end
st = st(st >= t0 & st <= t1) - t0;
T  = t1 - t0;

out.nSpikes  = numel(st);
out.duration = T;
out.rate     = out.nSpikes / max(T, eps);
if out.nSpikes < prm.minSpikes || floor(T/max(Ws)) < prm.minBlocks, return; end

% --------------------------------------------------------------- observed
% Full-length spectrum: this is what peak FREQUENCIES and the stored Pn come
% from. The duration-matched versions below are what the TEST uses.
acgObs    = acgFromSpikeTimes(st, prm.binSize, prm.lagLimit);
[Pobs, F] = acg2psd(acgObs, prm);

refIdx = F >= prm.refBand(1) & F <= prm.refBand(2);
nrm    = mean(Pobs(refIdx));      % one normaliser per unit, reused for its
                                  % own shuffles
inBand = F >= prm.searchBand(1) & F <= prm.searchBand(2);

[hp, fp, pp, ft, pr, ip] = peaksAfterTroughs(Pobs, F, prm.searchBand, prm.minProm, nP);
out.hasPeak    = hp(:)';
out.peakFreq   = fp(:)';
out.peakPSD    = pp(:)';
out.troughFreq = ft(:)';
out.prominence = pr(:)';
out.relPeak    = pp(:)' / nrm;

keep   = F <= prm.fmaxStore;
out.F  = F(keep);
out.Pn = Pobs(keep) / nrm;

if prm.nShuf < 1, return; end

% --------------------------------------------------------------- shuffles
% One independent shuffle set per block length. The lobe a given W injects
% below 1/W is why more than one W is needed; see the header.
out.Pshn      = zeros(sum(keep), prm.nShuf, nW);
out.PnW       = zeros(sum(keep), nW);
out.hasPeakSh = false(nP, prm.nShuf, nW);
out.okW       = false(1, nW);
shAtPeak      = nan(nP, prm.nShuf, nW);   % shuffle power at the peak bin
obsAtPeakW    = nan(nP, nW);              % [4] duration-matched observed there
maxBandSh     = nan(prm.nShuf, nW);       % [2] max over the band, per shuffle

for w = 1:nW
    W       = Ws(w);
    nBlocks = floor(T / W);
    Tuse    = nBlocks * W;
    stW     = st(st < Tuse);
    if nBlocks < prm.minBlocks || numel(stW) < prm.minSpikes, continue; end
    out.okW(w) = true;

    % [4] observed spectrum on EXACTLY the train the shuffles will use
    acgObsW      = acgFromSpikeTimes(stW, prm.binSize, prm.lagLimit);
    PobsW        = acg2psd(acgObsW, prm);
    out.PnW(:,w) = PobsW(keep) / nrm;
    obsAtPeakW(hp, w) = PobsW(ip(hp));

    acgSh = zeros(numel(acgObs), prm.nShuf);
    for k = 1:prm.nShuf
        acgSh(:,k) = acgFromSpikeTimes(blockShuffleSpikeTimes(stW, W, nBlocks), ...
                                       prm.binSize, prm.lagLimit);
    end
    Psh = acg2psd(acgSh, prm);                 % one FFT call per block length

    hpS = peaksAfterTroughs(Psh, F, prm.searchBand, prm.minProm, nP);
    out.hasPeakSh(:,:,w) = hpS;
    out.Pshn(:,:,w)      = Psh(keep,:) / nrm;

    % [2] the null for a frequency that was SEARCHED for is the distribution of
    %     the shuffles' band maxima, not of the shuffles at one fixed bin
    maxBandSh(:,w) = max(Psh(inBand,:), [], 1)';

    for j = 1:nP
        if hp(j), shAtPeak(j,:,w) = Psh(ip(j), :); end
    end
end

% ---- test each peak against the shuffle set whose W is long enough -------
for j = 1:nP
    if ~hp(j), continue; end
    for w = 1:nW
        if ~out.okW(w), continue; end
        obs = obsAtPeakW(j,w);
        v   = squeeze(shAtPeak(j,:,w));
        if isnan(obs) || all(isnan(v)), continue; end
        out.pByW(j,w)    = (1 + sum(v >= obs))               / (prm.nShuf + 1);
        out.pMaxByW(j,w) = (1 + sum(maxBandSh(:,w)' >= obs)) / (prm.nShuf + 1);
    end
    % W must span at least wPeriods periods of this peak, otherwise the
    % shuffle's own low-frequency lobe overlaps the peak being tested
    need = prm.wPeriods / fp(j);
    w    = find(Ws >= need & ~isnan(out.pByW(j,:)), 1, 'first');
    if isempty(w)
        w = find(~isnan(out.pByW(j,:)), 1, 'last');
        out.wAdequate(j) = false;
    else
        out.wAdequate(j) = true;
    end
    if isempty(w), continue; end

    obs = obsAtPeakW(j,w);
    v   = squeeze(shAtPeak(j,:,w));
    out.wUsed(j)  = Ws(w);
    out.obsUsed(j) = obs;
    out.p(j)      = out.pByW(j,w);
    out.thr(j)    = prctileLocal(v, prm.sigPct);
    out.z(j)      = (obs - mean(v, 'omitnan')) / max(std(v, 'omitnan'), eps);
    out.sig(j)    = obs > out.thr(j);
    % calibrated version
    out.pMax(j)   = out.pMaxByW(j,w);
    out.thrMax(j) = prctileLocal(maxBandSh(:,w), prm.sigPct);
    out.sigMax(j) = obs > out.thrMax(j);
end
end

% ----------------------------------------------------------------------- %
function [hasPk, fPk, pPk, fTr, prom, iPk] = peaksAfterTroughs(P, F, band, minProm, nPeaks)
% The first nPeaks interior LOCAL MAXIMA inside band, each preceded by its own
% trough, for one spectrum (column) or many (columns = realisations).
%
% Peak 1's trough is the minimum from the band start up to peak 1; peak 2's
% trough is the minimum BETWEEN peak 1 and peak 2, so the two peaks are scored
% independently and a peak riding on the shoulder of the previous one is only
% kept if it genuinely re-rises. Each peak must exceed its trough by minProm
% (relative), which is what stops a side lobe on the 1/f slope from counting.
%
% Returns nPeaks x nColumns matrices.

nM    = size(P, 2);
hasPk = false(nPeaks, nM); fPk = nan(nPeaks, nM); pPk = nan(nPeaks, nM);
fTr   = nan(nPeaks, nM);   prom = nan(nPeaks, nM); iPk = nan(nPeaks, nM);

inB = find(F >= band(1) & F <= band(2));
if numel(inB) < 5, return; end
Fb = F(inB);

for m = 1:nM
    p     = P(inB, m);
    isMax = [false; p(2:end-1) > p(1:end-2) & p(2:end-1) >= p(3:end); false];
    cand  = find(isMax)';
    if isempty(cand), continue; end

    startIdx = 1; nFound = 0;
    for c = cand
        if c <= startIdx, continue; end
        [tv, ti] = min(p(startIdx:c));
        ti = ti + startIdx - 1;
        if ti == c, continue; end
        pr = (p(c) - tv) / max(tv, eps);
        if pr < minProm, continue; end

        nFound = nFound + 1;
        hasPk(nFound,m) = true;
        fPk(nFound,m)   = Fb(c);   pPk(nFound,m) = p(c);
        fTr(nFound,m)   = Fb(ti);  prom(nFound,m) = pr;
        iPk(nFound,m)   = inB(c);
        startIdx = c;                 % next trough is searched after this peak
        if nFound == nPeaks, break; end
    end
end
end

% ----------------------------------------------------------------------- %
function g = groupStats(Pn, PshSum, HPshSum, PobsSumW, nU, nAccW, F, prm, HP, SG, SGM, FQ, PRM)
% Counts and averages over the per-unit estimates, plus the null obtained by
% pooling shuffle k of every unit into pseudo-population k.
%
% [1] That pooling is only meaningful because the caller now seeds once, so
%     shuffle k of unit A and shuffle k of unit B are independent draws.
% [4] Nulls are normalised by the number of units that actually ran at that
%     block length (nAccW), not by nU: units skipped at a given W used to
%     contribute zeros and drag the null down.
nP    = prm.nPeaks;
nShuf = size(PshSum, 2);
nW    = size(PshSum, 3);
g.n   = nU;
g.nW  = nAccW;

g.nPeak    = sum(HP, 1);
g.fracPeak = g.nPeak / nU;
g.nSig     = sum(SG, 1);
g.fracSig  = g.nSig / nU;
g.nSigMax    = sum(SGM, 1);
g.fracSigMax = g.nSigMax / nU;

g.medFreq  = nan(1, nP); g.iqrFreq = nan(nP, 2); g.medProm = nan(1, nP);
g.medW     = nan(1, nP); g.nullFracMean = nan(1, nP); g.nullFracHi = nan(1, nP);
g.excess   = nan(1, nP);
for j = 1:nP
    f = FQ(HP(:,j), j);
    if ~isempty(f)
        g.medFreq(j)   = median(f, 'omitnan');
        g.iqrFreq(j,:) = [prctileLocal(f, 25) prctileLocal(f, 75)];
        g.medProm(j)   = median(PRM(HP(:,j), j), 'omitnan');
        % block length actually used for this peak, in the same units
        need = prm.wPeriods / g.medFreq(j);
        Ws   = sort(prm.shuffleWindows);
        w    = find(Ws >= need, 1, 'first'); if isempty(w), w = nW; end
        g.medW(j) = Ws(w);
    else
        w = nW;
    end
    % [2] chance rate of the DETECTION rule, from the matching block length
    w  = min(w, nW);
    nd = max(nAccW(w), 1);
    nullFrac = squeeze(HPshSum(j,:,w)) / nd;
    g.nullFracMean(j) = mean(nullFrac);
    g.nullFracHi(j)   = prctileLocal(nullFrac, 95);
    g.excess(j)       = g.fracSig(j) - g.nullFracMean(j);
end

% ---- group-mean spectrum and its nulls, one per block length ----
g.Pobs     = mean(Pn, 1, 'omitnan');
g.nullMean = nan(nW, size(Pn,2));
g.null99   = nan(nW, size(Pn,2));
g.null05   = nan(nW, size(Pn,2));
g.PobsW    = nan(nW, size(Pn,2));
for w = 1:nW
    if nAccW(w) == 0, continue; end
    nullSpec = (PshSum(:,:,w) ./ nAccW(w))';   % nShuf x nF
    g.nullMean(w,:) = mean(nullSpec, 1);
    g.null99(w,:)   = prctileLocal(nullSpec, prm.sigPct);
    g.null05(w,:)   = prctileLocal(nullSpec, 5);
    g.PobsW(w,:)    = PobsSumW(:,w)' ./ nAccW(w);   % [4] matched observed
end

[hp, fp, pp] = peaksAfterTroughs(g.Pobs(:), F, prm.searchBand, prm.minProm, nP);
g.hasGroupPeak  = hp(:)';
g.groupPeakFreq = fp(:)';
g.groupPeakPSD  = pp(:)';
end

% ----------------------------------------------------------------------- %
function acg = acgFromSpikeTimes(st, binSize, lagLimit)
% Two-sided ACG straight from spike times. Pairwise differences are accumulated
% shift by shift and the loop exits once no pair at that shift is still inside
% lagLimit, so cost scales with rate*lagLimit, not with recording length.
nLag = round(lagLimit / binSize);
n    = numel(st);
if n < 2, acg = zeros(2*nLag+1, 1); return; end

c = cell(1, 0);
for k = 1:n-1
    dk = st(k+1:end) - st(1:end-k);
    m  = dk <= lagLimit;
    if ~any(m), break; end
    c{end+1} = dk(m); %#ok<AGROW>
end

h = zeros(nLag+1, 1);
if ~isempty(c)
    edges = (-0.5:1:(nLag+0.5))' * binSize;
    h = histcounts(vertcat(c{:}), edges)';
end
acg = [flipud(h(2:end)); 2*h(1); h(2:end)];   % self-pairs excluded, so there
end                                           % is no delta at lag 0

% ----------------------------------------------------------------------- %
function stS = blockShuffleSpikeTimes(st, W, nBlocks)
% Permute epochs of length W, preserving spike order inside each epoch.
b    = min(floor(st / W) + 1, nBlocks);
perm = randperm(nBlocks);
newStart = zeros(nBlocks, 1);
newStart(perm) = (0:nBlocks-1)' * W;
stS = sort((st - (b-1)*W) + newStart(b));
end

% ----------------------------------------------------------------------- %
function [P, F] = acg2psd(acg, prm)
% One-sided PSD of one ACG (column) or many (matrix, columns = realisations).
%
% detrend = 'mean'     removes only the constant offset. The raw ACG of a spike
%                      train sits on a plateau (r^2 * binSize * T) plus a slow
%                      envelope from minute-scale rate drift; removing the
%                      constant leaves the envelope, which is the 1/f wall.
% detrend = 'highpass' additionally subtracts a Gaussian-smoothed copy
%                      (sigma = hpSigma), a high pass with a corner near
%                      1/(2*pi*sigma). At sigma = 0.15 s that is ~1 Hz, which
%                      is INSIDE the search band -- the rising flank below
%                      ~2 Hz is partly this filter and should not be
%                      interpreted. Applied to shuffles too, so the test itself
%                      is unaffected.
fs = 1 / prm.binSize;
x  = double(acg);

if prm.zeroLagBins > 0
    c   = (size(x,1) + 1) / 2;
    idx = max(1, c - prm.zeroLagBins) : min(size(x,1), c + prm.zeroLagBins);
    x(idx, :) = 0;
end

switch lower(prm.detrend)
    case 'mean'
        x = x - mean(x, 1);
    case 'highpass'
        wlen = max(3, round(5 * prm.hpSigma / prm.binSize));
        x = x - smoothdata(x, 1, 'gaussian', wlen);
        x = x - mean(x, 1);
    otherwise
        error('thetaPSD:detrend', 'prm.detrend must be ''mean'' or ''highpass''.');
end

N = size(x, 1);
w = 0.5 - 0.5*cos(2*pi*(0:N-1)'/(N-1));       % Hann taper, no toolbox
X = fft(w .* x, prm.nfft, 1);

nOne = floor(prm.nfft/2) + 1;
P    = abs(X(1:nOne, :)).^2 / (fs * sum(w.^2));
if mod(prm.nfft, 2) == 0
    P(2:end-1, :) = 2 * P(2:end-1, :);
else
    P(2:end, :)   = 2 * P(2:end, :);
end
F = (0:nOne-1)' * (fs / prm.nfft);
end

% ----------------------------------------------------------------------- %
function F = psdFreqAxis(prm)
prm  = psdDefaults(prm);
fs   = 1 / prm.binSize;
nOne = floor(prm.nfft/2) + 1;
F    = (0:nOne-1)' * (fs / prm.nfft);
F    = F(F <= prm.fmaxStore);
end

% ----------------------------------------------------------------------- %
function v = prctileLocal(x, p)
%PRCTILELOCAL Linear-interpolation percentile(s), NaNs removed.
% Vector x  -> returns values shaped like p.
% Matrix x  -> operates column-wise, returns numel(p) x size(x,2).
pShape = size(p);
p = p(:)';
if isvector(x), x = x(:); end
x = sort(x, 1);
x = x(~any(isnan(x), 2), :);
n = size(x, 1); m = size(x, 2);
if n == 0
    v = nan(numel(p), m);
elseif n == 1
    v = repmat(x, numel(p), 1);
else
    pos = min(max(p/100*n + 0.5, 1), n);
    lo  = floor(pos);  hi = ceil(pos);
    v   = x(lo,:) + (pos - lo)' .* (x(hi,:) - x(lo,:));
end
if m == 1, v = reshape(v, pShape); end
end

% ----------------------------------------------------------------------- %
function prm = psdDefaults(prm)
d.binSize        = 0.010;
d.lagLimit       = 2.0;
d.nfft           = 4096;
d.searchBand     = [1 10];
d.nPeaks         = 2;
d.minProm        = 0.05;
d.refBand        = [1 20];
d.nShuf          = 200;
d.shuffleWindows = [1 2 4];
d.wPeriods       = 3;
d.detrend        = 'highpass';
d.hpSigma        = 0.15;
d.zeroLagBins    = 0;
d.minSpikes      = 100;
d.minBlocks      = 20;
d.tRange         = [];
d.fmaxStore      = 20;
d.sigPct         = 95;
d.rngSeed        = [];   % seeded ONCE by the caller; thetaPSD never calls rng

f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(prm, f{i}), prm.(f{i}) = d.(f{i}); end
end
% [3] a percentile is only stable if enough draws sit above it
tailN = prm.nShuf * (1 - prm.sigPct/100);
if tailN < 5
    warning('thetaPSD:nShuf', ...
        ['The %gth percentile of %d shuffles rests on only %.1f draws. ' ...
         'Use nShuf >= %d, or lower sigPct.'], ...
        prm.sigPct, prm.nShuf, tailN, ceil(5 / (1 - prm.sigPct/100)));
end
end

% ----------------------------------------------------------------------- %
function out = psdEmptyOut(prm)
nP = prm.nPeaks; nW = numel(prm.shuffleWindows);
out = struct('hasPeak', false(1,nP), 'peakFreq', nan(1,nP), 'peakPSD', nan(1,nP), ...
             'troughFreq', nan(1,nP), 'prominence', nan(1,nP), 'relPeak', nan(1,nP), ...
             'p', nan(1,nP), 'sig', false(1,nP), 'thr', nan(1,nP), 'z', nan(1,nP), ...
             'pMax', nan(1,nP), 'sigMax', false(1,nP), 'thrMax', nan(1,nP), ...
             'obsUsed', nan(1,nP), 'wUsed', nan(1,nP), 'wAdequate', true(1,nP), ...
             'pByW', nan(nP,nW), 'pMaxByW', nan(nP,nW), ...
             'hasPeakSh', false(nP, prm.nShuf, nW), 'okW', false(1,nW), ...
             'nSpikes', 0, 'rate', NaN, 'duration', NaN, ...
             'F', [], 'Pn', [], 'PnW', [], 'Pshn', [], 'prm', prm);
end

% ----------------------------------------------------------------------- %
function runSyntheticCheck(prm)
% Ground truths:
%   (a) a cell modulated at 2 AND 6 Hz must yield both peaks, in that order
%   (b) a flat Poisson cell must yield none
%   (c) a Poisson cell with slow drift must yield none -- the 1/f wall and the
%       shuffle's own low-frequency lobe must not be read as tuning
%
% (b) and (c) are also the false-positive check for fix [2]: with sigPct = 95
% the STRICT test (sigMax) should fire on roughly 5 % of null cells, while the
% old fixed-frequency test fires more often. Run this with several seeds.
rng(1);
T = 900; rate = 8; dt = 0.001;
prm.tRange = [0 T];
t = (0:dt:T-dt)';

lam = rate * (1 + 0.35*sin(2*pi*2*t) + 0.35*sin(2*pi*6*t));
q1  = thetaPSD(t(rand(size(t)) < lam*dt), prm);
q2  = thetaPSD(t(rand(size(t)) < rate*dt*ones(size(t))), prm);
q3  = thetaPSD(t(rand(size(t)) < rate*dt*(1 + 0.8*sin(2*pi*0.02*t))), prm);

nm = {'2 + 6 Hz', 'flat Poisson', 'slow drift'};
qq = {q1, q2, q3};
for i = 1:3
    fprintf('%-14s peaks: ', nm{i});
    for j = 1:prm.nPeaks
        if qq{i}.hasPeak(j)
            fprintf('[%d] %.2f Hz prom %.2f p %.3f pMax %.3f W %g sig %d sigMax %d   ', j, ...
                qq{i}.peakFreq(j), qq{i}.prominence(j), qq{i}.p(j), qq{i}.pMax(j), ...
                qq{i}.wUsed(j), qq{i}.sig(j), qq{i}.sigMax(j));
        else
            fprintf('[%d] none   ', j);
        end
    end
    fprintf('\n');
end

figure('Color', 'w', 'Position', [100 100 900 300]);
for i = 1:3
    subplot(1,3,i); hold on
    plot(qq{i}.F, qq{i}.Pn, 'k', 'LineWidth', 1.3);
    for j = 1:prm.nPeaks
        if qq{i}.hasPeak(j), xline(qq{i}.peakFreq(j), 'r-'); end
    end
    set(gca, 'YScale', 'log', 'TickDir', 'out'); box off
    xlim(prm.searchBand + [-0.5 2]); xlabel('Hz'); title(nm{i});
    if i == 1, ylabel('Normalized PSD (log)'); end
end

end

% ----------------------------------------------------------------------- %
function C = unitChanceFromShuffles(Pobs, Psh, F, bp)
%UNITCHANCEFROMSHUFFLES  Chance level for the local-baseline detector, taken
% from this unit's own block-shuffled spectra. Replaces the dip control.
%
%   Pobs  nF x 1       observed normalised spectrum
%   Psh   nF x nShuf   surrogate spectra, same frequency grid
%
% The observed spectrum is passed to movBaselinePeaks in the SAME call as the
% surrogates, as row 1. Baseline, residual scale and threshold are therefore
% produced by identical code for both, and since movBaselinePeaks treats rows
% independently, row 1 is identical to what the population-level call returns
% (the caller checks this and warns if it ever is not).
%
% Normalisation is irrelevant here: the detector works on
% log10(obs) - movmedian(log10(obs)), so any per-unit scale factor cancels.
% That is what allows an unnormalised surrogate set (isiSurrogateSpectra) to be
% dropped in without further bookkeeping.
%
%   C.hit        1 x nShuf  detector fired on that surrogate
%   C.rate       fraction of usable surrogates it fired on
%   C.obsSig     detector fired on the observed spectrum
%   C.obsH       observed max of log10(obs / baseline) over the search band
%   C.p          (1 + #{surrogate band max >= observed band max}) / (n + 1)
%   C.nShufUsed  surrogates that produced a usable baseline

nShuf = size(Psh, 2);
C = struct('hit', false(1,nShuf), 'rate', NaN, 'p', NaN, ...
           'obsSig', false, 'obsH', NaN, 'nShufUsed', 0);
if isempty(Pobs) || isempty(Psh), return; end

B = movBaselinePeaks([Pobs(:), Psh]', F(:), bp);      % row 1 = observed

% Band maximum of the flattened spectrum. This is the statistic the per-unit
% p-value is built on: it is the max over the SEARCHED band, so it prices in
% the frequency search in the way a fixed-frequency comparison does not.
inS = F(:)' >= bp.searchBand(1) & F(:)' <= bp.searchBand(2);
mx  = max(B.flat(:, inS), [], 2, 'omitnan');

vld      = B.valid(:);
C.obsSig = vld(1) && B.sigAny(1);
C.obsH   = mx(1);

shOK        = vld(2:end);
C.nShufUsed = sum(shOK);
if C.nShufUsed == 0, return; end

h      = false(nShuf, 1);
idx    = find(shOK);
h(idx) = B.sigAny(idx + 1);
C.hit  = h(:)';
C.rate = sum(h) / C.nShufUsed;

if vld(1) && isfinite(C.obsH)
    v = mx(idx + 1);
    v = v(isfinite(v));
    if ~isempty(v)
        C.p = (1 + sum(v >= C.obsH)) / (numel(v) + 1);
    end
end
end

% ----------------------------------------------------------------------- %
function q = bhFDR(p)
%BHFDR  Benjamini-Hochberg adjusted p-values (monotone step-up), NaN-safe.
q  = nan(size(p));
gd = find(isfinite(p));
if isempty(gd), return; end
[ps, ord] = sort(p(gd));
n  = numel(ps);
qs = ps(:) .* n ./ (1:n)';
qs = min(1, flipud(cummin(flipud(qs))));   % enforce monotonicity
tmp      = nan(n,1);
tmp(ord) = qs;
q(gd)    = tmp;
end

% ----------------------------------------------------------------------- %
function BL = movBaselinePeaks(P, F, bp)
% Local baseline + peak detection anywhere in the search band.
%
% [5] DIP CONTROL REMOVED. The chance level now comes from block-shuffled
%     surrogates (unitChanceFromShuffles), which share the spectrum's degrees of
%     freedom and skew instead of assuming the residual is symmetric about its
%     baseline. Nothing is inferred from downward excursions any more.
F  = F(:);
nU = size(P,1); nF = numel(F);

use = F >= bp.fitRange(1) & F <= bp.fitRange(2);
lf  = log10(F(use));
xg  = linspace(lf(1), lf(end), bp.gridN)';
dx  = xg(2) - xg(1);
K   = max(3, 2*round(bp.bwOctaves*log10(2)/(2*dx)) + 1);

% the search band must be inset from the fit range by half a baseline window,
% otherwise peaks near the edges are scored against a truncated baseline
inset = 2^(bp.bwOctaves/2);
if bp.searchBand(1) < bp.fitRange(1)*inset || bp.searchBand(2) > bp.fitRange(2)/inset
    warning('movBaseline:edge', ...
        'searchBand should sit within [%.2f %.2f] Hz for fitRange [%g %g] and a %.1f-octave window.', ...
        bp.fitRange(1)*inset, bp.fitRange(2)/inset, bp.fitRange(1), bp.fitRange(2), bp.bwOctaves);
end

Y    = log10(max(P(:,use)', realmin));         % nUse x nU
good = all(isfinite(Y), 1);

Yg = interp1(lf, Y, xg, 'linear', 'extrap');
Bg = movmedian(Yg, K, 1, 'Endpoints','shrink');
Bu = interp1(xg, Bg, lf, 'linear', 'extrap');
Flat = Y - Bu;

% Residual scale from the sub-baseline residuals only, so that real peaks do
% not inflate it. It is still a one-sided estimate on a left-skewed
% distribution, which is exactly why the threshold is no longer applied
% symmetrically.
R = Flat; R(R > 0) = NaN;
s = 1.4826 * median(abs(R), 1, 'omitnan');
s(~isfinite(s) | s <= 0) = NaN;

BL.valid = good(:) & isfinite(s(:));
BL.logP    = nan(nU,nF); BL.logBase = nan(nU,nF); BL.flat = nan(nU,nF);
BL.logP(:,use) = Y'; BL.logBase(:,use) = Bu'; BL.flat(:,use) = Flat';
BL.sd = s(:);

fu   = F(use);
srch = find(fu >= bp.searchBand(1) & fu <= bp.searchBand(2));
FL   = Flat(srch,:);
thr  = max(bp.nSD*s, log10(bp.minRatio));      % 1 x nU

isM = false(size(FL));                          % local maxima
isM(2:end-1,:) = FL(2:end-1,:) > FL(1:end-2,:) & FL(2:end-1,:) >= FL(3:end,:);
cand = isM & (FL > thr);

BL.fpk   = nan(nU,bp.maxPeaks); BL.hgt = nan(nU,bp.maxPeaks);
BL.nPk   = zeros(nU,1);
BL.sigAny = false(nU,1);
BL.bestF = nan(nU,1); BL.bestH = nan(nU,1);
BL.bestRatio = nan(nU,1); BL.bestZ = nan(nU,1);

for u = find(BL.valid)'
    k = find(cand(:,u));
    if isempty(k), continue; end
    BL.sigAny(u) = true;
    BL.nPk(u)    = numel(k);

    [~, ord] = sort(FL(k,u), 'descend');         % strongest peak = preferred
    kk = k(ord(1:min(numel(k), bp.maxPeaks)));
    BL.fpk(u,1:numel(kk)) = fu(srch(kk));
    BL.hgt(u,1:numel(kk)) = FL(kk,u);

    BL.bestF(u)     = fu(srch(k(ord(1))));
    BL.bestH(u)     = FL(k(ord(1)),u);
    BL.bestRatio(u) = 10^BL.bestH(u);
    BL.bestZ(u)     = BL.bestH(u) / s(u);
end
end

% ----------------------------------------------------------------------- %
function Psh = isiSurrogateSpectra(st, prm, nShuf)
%ISISURROGATESPECTRA  Optional stricter null: permuted inter-spike intervals.
%
% WHY YOU MIGHT WANT ONE
%   Block shuffling keeps a fraction (1 - tau/W) of the pairs at lag tau, so at
%   W = 1 s a 5 Hz rhythm survives in the surrogate with roughly 80 % of its
%   amplitude at one period, tapering to zero at 1 s. The surrogate spectrum
%   still carries that peak, broadened by ~1/W = 1 Hz, which is narrow compared
%   with the 1.5-octave baseline window and can therefore still be detected.
%   The chance level in the main analysis is consequently an UPPER BOUND: it
%   inherits some of the very rhythmicity it is meant to exclude. Safe for a
%   claim of "above chance", but awkward for a developmental comparison, since
%   the chance level itself drifts upward with age simply because the older
%   units are more rhythmic.
%
%   Permuting inter-spike intervals removes that residual. It preserves the
%   firing rate and the whole ISI distribution (refractoriness, burstiness) and
%   destroys all structure above the single-interval timescale, so nothing of
%   the rhythm survives. It also destroys slow rate drift, which the 0.15 s
%   high-pass and the local baseline already handle, so that is not a loss.
%
% HOW TO USE
%   Report both. The block shuffle is the conservative null, the ISI
%   permutation the strict one; if the developmental effect holds under both,
%   the choice of surrogate is not carrying the result. Swap the call in the
%   unit loop for:
%
%       Cu = unitChanceFromShuffles(q.Pn, isiSurrogateSpectra(st, prmS, nShuf), ...
%                                   F_psd, bp);
%
%   Cost is one extra ACG + FFT set per unit, about +33 % on top of the three
%   block lengths thetaPSD already runs.
%
% Returns nF x nShuf on the grid returned by psdFreqAxis(prm), unnormalised.
prm = psdDefaults(prm);
st  = sort(st(:)); st = st(isfinite(st));
if ~isempty(prm.tRange)
    st = st(st >= prm.tRange(1) & st <= prm.tRange(2));
end
Fk  = psdFreqAxis(prm); nF = numel(Fk);
Psh = zeros(nF, nShuf);
if numel(st) < 3, return; end

st = st - st(1);
d  = diff(st);
for k = 1:nShuf
    s2 = [0; cumsum(d(randperm(numel(d))))];
    A  = acgFromSpikeTimes(s2, prm.binSize, prm.lagLimit);
    Pk = acg2psd(A, prm);
    Psh(:,k) = Pk(1:nF);
end
end

% ----------------------------------------------------------------------- %
function v = pctl(x, p)
x = sort(x(~isnan(x)));
if isempty(x), v = NaN; return; end
if numel(x) == 1, v = x; return; end
pos = min(max(p/100*numel(x)+0.5, 1), numel(x));
lo = floor(pos); hi = ceil(pos);
v = x(lo) + (pos-lo)*(x(hi)-x(lo));
end