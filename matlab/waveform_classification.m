%% WAVEFORM-BASED CELL CLASSIFICATION (FS vs RS) ACROSS DEVELOPMENT (P8-P12)
% Part 1: for each recording session, extract the peak-channel waveform of
%         every unit, compute waveform duration (trough-to-peak), firing rate
%         and burst score, and save everything to results/wave_info.mat.
% Part 2: pool sessions per postnatal day, classify fast-spiking (FS) and
%         regular-spiking (RS) cells with percentile thresholds, plot the
%         distributions, and test FS proportion Early (P8-9) vs Late (P10-12).
%
% Input (per session folder, [data here]):
%   probe_1/ks2.5_01/rez.mat   Kilosort 2.5 output (rez.dWU = templates)
%   results/units.mat          struct 'units' (fields: id, ks2Label, meanRate, spikeTimes)
% Output (per session folder):
%   results/wave_all.mat       peak-channel waveform of every template
%   results/wave_info.mat      FR, scoreDiff, acorr, WW_duration, wave_cl, ...
% External function: burstScore(spikeTimes)  [data here]
% Requires: MATLAB R2018b+ (xline/yline), Statistics and Machine Learning Toolbox
%           (prctile, fishertest, fitglme), boxchart (R2020a+).

%% PART 1 - Extract waveform properties, burst score and firing rate per session
clear
clc

for ICX = 1:24
    clearvars -except ICX

    % Session folders, in order:
    %   P8 (1-4), P9 (5-8), P10 (9-14), P11 (15-20), P12 (21-24)
    switch ICX

        % --- P8 ---
        case 1
            cd '[data here]'
        case 2
            cd '[data here]'
        case 3
            cd '[data here]'
        case 4
            cd '[data here]'

        % --- P9 ---
        case 5
            cd '[data here]'
        case 6
            cd '[data here]'
        case 7
            cd '[data here]'
        case 8
            cd '[data here]'

        % --- P10 ---
        case 9
            cd '[data here]'
        case 10
            cd '[data here]'
        case 11
            cd '[data here]'
        case 12
            cd '[data here]'
        case 13
            cd '[data here]'
        case 14
            cd '[data here]'

        % --- P11 ---
        case 15
            cd '[data here]'
        case 16
            cd '[data here]'
        case 17
            cd '[data here]'
        case 18
            cd '[data here]'
        case 19
            cd '[data here]'
        case 20
            cd '[data here]'

        % --- P12 ---
        case 21
            cd '[data here]'
        case 22
            cd '[data here]'
        case 23
            cd '[data here]'
        case 24
            cd '[data here]'
    end

    ICX

    recdir = pwd
    savedir = ([pwd '\results\'])

    %% 1.1 Peak-channel waveform of every template
    % rez is found in probe_1\ks2.5_01 folder
    load ([pwd '\probe_1\ks2.5_01\rez.mat'])
    % Waveforms (samples x channels x units)
    cl = rez.dWU;

    % pre-allocate
    wave_all = zeros(numel(cl(:,1,1)), numel(cl(1,1,:)));

    for ix = 1:numel(cl(1,1,:))

        % % Plot test
        % figure(1),clf
        %     imagesc(abs(cl(:,:,ix)'))
        %     colorbar

        % find best channel (highest amplitude)
        [value,jj]= max(abs(cl(:,:,ix)),[],1);
        [~,iv] =max(value);

        % %Plot waveform
        % figure(2),clf
        % plot(cl(:,iv,ix),'k')

        wave_all(:,ix) = cl(:,iv,ix);
        % pause
    end

    save([savedir 'wave_all'],'wave_all');
    cd ([pwd '\results\'])

    %% 1.2 Waveform duration, firing rate and burst score of good units
    clear
    clc

    load('units.mat')
    load('wave_all.mat')

    % Select only units that pass selection
    % (converts the id string of the 'units' structure to a number)
    for tt = 1:numel(units)
        stringToSplit = units(tt).id;

        split = strsplit(stringToSplit, '_');
        number = str2double(split(2));
        ind(tt) = number;
    end
    wave_cl = wave_all(:,ind);

    % Take only good units; units2 is only good cells
    idx2 = find([units.ks2Label] == 'good');
    wave_cl = wave_cl(:,idx2);
    units2 = units(idx2);

    % Waveform info
    clear ii
    WW_Width = zeros(numel(wave_cl(:,1), numel(wave_cl(1,:))));
    % Width & peak to trough
    timevec = [0:61]*(1/30000)*1000;
    % More precision for ww width
    timevec_wv = [0:0.1:61]*(1/30000)*1000;
    timevec_wv = timevec_wv(1:601);

    for nn=1:numel(wave_cl(1,:))
        WW=wave_cl(:,nn);
        % interpolate waveform for more precision
        WW_m=interp1(1:61,WW,1:0.1:61);

        % max and min of all waveform
        [maxV,maxIall] = max(WW_m);
        [minV,minI] = min(WW_m);

        % peak after the trough
        ww_pos =  WW_m(minI:end);
        [maxV,maxI] = max(ww_pos);
        maxI = maxI+(minI-1);

        tempWW = [];
        tempWW= timevec_wv(minI:maxI);
        WW_duration(nn) = tempWW(end)-tempWW(1);


    end

    % %peak to trough (we can also make a ratio if we need)
    % [imin,~]=find(WW==min(WW,[],'all'));
    % [imaxall,~]=find(WW==max(WW,[],'all'));
    % ww_pos =  WW(imin:end);
    % [imax,~]=find(ww_pos==max(ww_pos,[],'all'));
    % imax = imax+imin;
    % %consider all waveform
    % WW_tempall=timevec_wv(imaxall)-timevec_wv(imin);
    % %consider waveform from trough
    % WW_temp=timevec_wv(imax)-timevec_wv(imin);
    % WW_temp=imax-imin;
    % WW_ptall(nn) = x;
    % WW_pt(nn) = x

    % Firing rates
    for tx = 1:numel(units2)
        FR(tx) = units2(tx).meanRate;
    end

    % Auto-correlogram burst score
    % [0.002, 0.010];  % "bursty" time range
    % [0.013, 0.050];  % "nonbursty" time range
    % Negative = non-bursty
    for idx = 1:numel(units2)
        [scoreDiff(idx), scoreRatio(idx), acorr(idx)] = burstScore(units2(idx).spikeTimes);
    end

    figure(20),clf
    TEST = scatter3(scoreDiff,WW_duration,FR,50,'filled','k');
    % xlabel('WW Width (ms)')
    xlabel('mean of aCorr') %(Negative = non-bursty)'
    ylabel('Peak-to-Trough (ms)') %max-min; negative value = peak before trough
    zlabel('Firing Rate (Hz)')

    %% 1.3 Preliminary classification (fixed thresholds)
    % positive peak-to-trough P8-P11
    index_inh = find(FR>5 & WW_duration<=0.4); %0.06
    index_exct = find(FR<5 & WW_duration>=0.4);

    % positive peak-to-trough P15-P21
    % index_inh = find(FR>10 & WW_duration<=0.4); %0.06
    % index_exct = find(FR<10 & WW_duration>=0.4);

    inh =  wave_cl(:,index_inh);
    exct = wave_cl(:,index_exct);

    inh_mean = mean(inh,2);
    exct_mean = mean(exct,2);

    figure(220),clf
    subplot(1,2,1)
    TEST = scatter3(scoreDiff,WW_duration,FR,50,'filled','k');
    hold on
    scatter3(scoreDiff(index_inh),WW_duration(index_inh),FR(index_inh),50,'filled','b');
    hold on
    scatter3(scoreDiff(index_exct),WW_duration(index_exct),FR(index_exct),50,'filled','r');
    % xlabel('WW Width (ms)')
    xlabel('BurstScore (Negative = non-bursty)')
    ylabel('Peak-to-Trough (ms)') %max-min; negative value = peak before trough
    zlabel('Firing Rate (Hz)')
    zlim([0 120])
    % ylim([0 0.14])
    grid on
    % legend('All cells','PV-like','excitatory-like')

    save(['wave_info'],'FR','scoreDiff','acorr','WW_duration','wave_cl','inh','exct','index_inh','index_exct','units2')

end


%% PART 2 - FS / RS classification per postnatal day (percentile thresholds)

%% 2.1 Load and pool sessions per day
close all
clear, clc

% pre-allocate
WW_duration_p8 = []; WW_duration_p9 = []; WW_duration_p10 = []; WW_duration_p11 = []; WW_duration_p12 = [];
fr_p8 = []; fr_p9 = []; fr_p10 = []; fr_p11 = []; fr_p12 = [];
wave_cl8  = []; wave_cl9 = []; wave_cl10 = []; wave_cl11  = []; wave_cl12  = [];

% animal ID per session
animal_ids = [29387 29404 29501 29508 ...              % P8  (1-4)
              29416 29468 29541 29729 ...              % P9  (5-8)
              29298 28854 28801 29023 29316 29078 ...  % P10 (9-14)
              28793 28901 29301 29023 29316 29078 ...  % P11 (15-20)
              29023 29316 29078 28794];                % P12 (21-24)
anim_all = [];

for ICX = 1:24
    switch ICX
        % --- P8 Sessions (1-4) ---
        case 1
            cd '[data here]'
        case 2
            cd '[data here]'
        case 3
            cd '[data here]'
        case 4
            cd '[data here]'

        % --- P9 Sessions (5-8) ---
        case 5
            cd '[data here]'
        case 6
            cd '[data here]'
        case 7
            cd '[data here]'
        case 8
            cd '[data here]'

        % --- P10 Sessions (9-14) ---
        case 9
            cd '[data here]'
        case 10
            cd '[data here]'
        case 11
            cd '[data here]'
        case 12
            cd '[data here]'
        case 13
            cd '[data here]'
        case 14
            cd '[data here]'

        % --- P11 Sessions (15-20) ---
        case 15
            cd '[data here]'
        case 16
            cd '[data here]'
        case 17
            cd '[data here]'
        case 18
            cd '[data here]'
        case 19
            cd '[data here]'
        case 20
            cd '[data here]'

        % --- P12 Sessions (21-24) ---
        case 21
            cd '[data here]'
        case 22
            cd '[data here]'
        case 23
            cd '[data here]'
        case 24
            cd '[data here]'
    end

    % Navigate to results and load
    cd ([pwd '\results\'])
    load wave_info.mat

    % track animal ID for every cell (same order as concatenation below)
    anim_all = [anim_all, repmat(animal_ids(ICX), 1, numel(FR))];

    % concatenate ww duration, firing rate and waveform shape
    if ICX >= 1 && ICX <= 4
        WW_duration_p8 = cat(2,WW_duration_p8,WW_duration);
        fr_p8 = cat(2,fr_p8,FR);
        wave_cl8 = cat(2,wave_cl8,wave_cl);
    elseif ICX >= 5 && ICX <= 8
        WW_duration_p9 = cat(2,WW_duration_p9,WW_duration);
        fr_p9 = cat(2,fr_p9,FR);
        wave_cl9 = cat(2,wave_cl9,wave_cl);
    elseif ICX >= 9 && ICX <= 14
        WW_duration_p10 = cat(2,WW_duration_p10,WW_duration);
        fr_p10 = cat(2,fr_p10,FR);
        wave_cl10 = cat(2,wave_cl10,wave_cl);
    elseif ICX >= 15 && ICX <= 20
        WW_duration_p11 = cat(2,WW_duration_p11,WW_duration);
        fr_p11 = cat(2,fr_p11,FR);
        wave_cl11 = cat(2,wave_cl11,wave_cl);
    elseif ICX >= 21 && ICX <= 24
        WW_duration_p12 = cat(2,WW_duration_p12,WW_duration);
        fr_p12 = cat(2,fr_p12,FR);
        wave_cl12 = cat(2,wave_cl12,wave_cl);
    end
end

%% 2.2 Percentile thresholds per day
% set thr for prctile function
perc1 = 10;
perc2 = 90;

THR_wwp8 = prctile(WW_duration_p8,perc1,'all');
THR_fp8 = prctile(fr_p8,perc2,'all');

THR_wwp9 = prctile(WW_duration_p9,perc1,'all');
THR_fp9 = prctile(fr_p9,perc2,'all');

THR_wwp10 = prctile(WW_duration_p10,perc1,'all');
THR_fp10 = prctile(fr_p10,perc2,'all');

THR_wwp11 = prctile(WW_duration_p11,perc1,'all');
THR_fp11 = prctile(fr_p11,perc2,'all');

THR_wwp12 = prctile(WW_duration_p12,perc1,'all');
THR_fp12 = prctile(fr_p12,perc2,'all');

%% 2.3 Figure: FS (red) and RS (blue) cells per day
figure()
% Subplot 1: P8
subplot(1,5,1)
index_FS8 = find(fr_p8>=THR_fp8 & WW_duration_p8<=THR_wwp8);
index_RS8 = find(fr_p8<=THR_fp8 & WW_duration_p8>=THR_wwp8);
hold on
scatter(WW_duration_p8(index_FS8),fr_p8(index_FS8),50,'filled','r');
scatter(WW_duration_p8(index_RS8),fr_p8(index_RS8),50,'filled','b');
title('P8 - FS & RS Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp8, 'r')
yline(THR_fp8, 'r')

% Subplot 2: P9
subplot(1,5,2)
index_FS9 = find(fr_p9>=THR_fp9 & WW_duration_p9<=THR_wwp9);
index_RS9 = find(fr_p9<=THR_fp9 & WW_duration_p9>=THR_wwp9);
hold on
scatter(WW_duration_p9(index_FS9),fr_p9(index_FS9),50,'filled','r');
scatter(WW_duration_p9(index_RS9),fr_p9(index_RS9),50,'filled','b');
title('P9 - FS & RS Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp9, 'r')
yline(THR_fp9, 'r')

% Subplot 3: P10
subplot(1,5,3)
index_FS10 = find(fr_p10>=THR_fp10 & WW_duration_p10<=THR_wwp10);
index_RS10 = find(fr_p10<=THR_fp10 & WW_duration_p10>=THR_wwp10);
hold on
scatter(WW_duration_p10(index_FS10),fr_p10(index_FS10),50,'filled','r');
scatter(WW_duration_p10(index_RS10),fr_p10(index_RS10),50,'filled','b');
title('P10 - FS & RS Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp10, 'r')
yline(THR_fp10, 'r')

% Subplot 4: P11
subplot(1,5,4)
index_FS11 = find(fr_p11>=THR_fp11 & WW_duration_p11<=THR_wwp11);
index_RS11 = find(fr_p11<=THR_fp11 & WW_duration_p11>=THR_wwp11);
hold on
scatter(WW_duration_p11(index_FS11),fr_p11(index_FS11),50,'filled','r');
scatter(WW_duration_p11(index_RS11),fr_p11(index_RS11),50,'filled','b');
title('P11 - FS & RS Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp11, 'r')
yline(THR_fp11, 'r')

% Subplot 5: P12
subplot(1,5,5)
index_FS12 = find(fr_p12>=THR_fp12 & WW_duration_p12<=THR_wwp12);
index_RS12 = find(fr_p12<=THR_fp12 & WW_duration_p12>=THR_wwp12);
hold on
scatter(WW_duration_p12(index_FS12),fr_p12(index_FS12),50,'filled','r');
scatter(WW_duration_p12(index_RS12),fr_p12(index_RS12),50,'filled','b');
title('P12 - FS & RS Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp12, 'r')
yline(THR_fp12, 'r')

%% 2.4 Figure: "Other" cells (black) per day
figure()

% Subplot 1: P8
subplot(1,5,1)
index_Other8 = find((fr_p8 < THR_fp8 & WW_duration_p8 < THR_wwp8) | ...
                    (fr_p8 > THR_fp8 & WW_duration_p8 > THR_wwp8));
scatter(WW_duration_p8(index_Other8),fr_p8(index_Other8),50,'filled','k');
hold on
title('P8 - Other Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp8, 'r')
yline(THR_fp8, 'r')

% Subplot 2: P9
subplot(1,5,2)
index_Other9 = find((fr_p9 < THR_fp9 & WW_duration_p9 < THR_wwp9) | ...
                    (fr_p9 > THR_fp9 & WW_duration_p9 > THR_wwp9));
scatter(WW_duration_p9(index_Other9),fr_p9(index_Other9),50,'filled','k');
hold on
title('P9 - Other Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp9, 'r')
yline(THR_fp9, 'r')

% Subplot 3: P10
subplot(1,5,3)
index_Other10 = find((fr_p10 < THR_fp10 & WW_duration_p10 < THR_wwp10) | ...
                     (fr_p10 > THR_fp10 & WW_duration_p10 > THR_wwp10));
scatter(WW_duration_p10(index_Other10),fr_p10(index_Other10),50,'filled','k');
hold on
title('P10 - Other Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp10, 'r')
yline(THR_fp10, 'r')

% Subplot 4: P11
subplot(1,5,4)
index_Other11 = find((fr_p11 < THR_fp11 & WW_duration_p11 < THR_wwp11) | ...
                     (fr_p11 > THR_fp11 & WW_duration_p11 > THR_wwp11));
scatter(WW_duration_p11(index_Other11),fr_p11(index_Other11),50,'filled','k');
hold on
title('P11 - Other Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp11, 'r')
yline(THR_fp11, 'r')

% Subplot 5: P12
subplot(1,5,5)
index_Other12 = find((fr_p12 < THR_fp12 & WW_duration_p12 < THR_wwp12) | ...
                     (fr_p12 > THR_fp12 & WW_duration_p12 > THR_wwp12));
scatter(WW_duration_p12(index_Other12),fr_p12(index_Other12),50,'filled','k');
hold on
title('P12 - Other Only')
ylim([0 25])
xlim([0 1.4])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
xline(THR_wwp12, 'r')
yline(THR_fp12, 'r')

%% 2.5 Figure: thresholds per day (bar plot)
figure()
ww_all = [THR_wwp8, THR_wwp9, THR_wwp10, THR_wwp11,THR_wwp12];
fr_all = [THR_fp8, THR_fp9, THR_fp10, THR_fp11, THR_fp12];
subplot(1,2,1)
bar(ww_all,'k')
title([num2str(perc1) 'th; Distribution HF Waveform'])
xticklabels({'P8','P9','P10','P11','P12'})
ylabel('WV Duration')
subplot(1,2,2)
bar(fr_all, 'k')
title([num2str(perc2) 'th; Distribution FR'])
xticklabels({'P8','P9','P10','P11','P12'})
ylabel('Firing Rate (Hz)')

%% 2.6 Waveforms of FS and RS cells, FS/RS ratio
% Find neurons based on populations thr
inhP8 =  (wave_cl8(:,index_FS8));
exctP8 = (wave_cl8(:,index_RS8));
inhP9 =  (wave_cl9(:,index_FS9));
exctP9 = (wave_cl9(:,index_RS9));
inhP10 =  (wave_cl10(:,index_FS10));
exctP10 = (wave_cl10(:,index_RS10));
inhP11 =  (wave_cl11(:,index_FS11));
exctP11 = (wave_cl11(:,index_RS11));
inhP12 =  (wave_cl12(:,index_FS12));
exctP12 = (wave_cl12(:,index_RS12));

% Ratio N of FS cells
R_P8 = numel(index_FS8)/numel(index_RS8)
R_P9 = numel(index_FS9)/numel(index_RS9)
R_P10 = numel(index_FS10)/numel(index_RS10)
R_P11 = numel(index_FS11)/numel(index_RS11)
R_P12 = numel(index_FS12)/numel(index_RS12)

%% 2.7 Figure: boxcharts per day
disp('Creating boxcharts for each day...')
category_order = {'P8', 'P9', 'P10', 'P11', 'P12'};
% Data for Waveform Duration (WW) subplot
ww_data_all = [WW_duration_p8, WW_duration_p9, WW_duration_p10, WW_duration_p11, WW_duration_p12];
group_ww_strings = [repmat({'P8'}, 1, numel(WW_duration_p8)), ...
                    repmat({'P9'}, 1, numel(WW_duration_p9)), ...
                    repmat({'P10'}, 1, numel(WW_duration_p10)), ...
                    repmat({'P11'}, 1, numel(WW_duration_p11)), ...
                    repmat({'P12'}, 1, numel(WW_duration_p12))];
group_ww = categorical(group_ww_strings, category_order);

% Data for Firing Rate (FR) subplot
fr_data_all = [fr_p8, fr_p9, fr_p10, fr_p11, fr_p12];
group_fr_strings = [repmat({'P8'}, 1, numel(fr_p8)), ...
                    repmat({'P9'}, 1, numel(fr_p9)), ...
                    repmat({'P10'}, 1, numel(fr_p10)), ...
                    repmat({'P11'}, 1, numel(fr_p11)), ...
                    repmat({'P12'}, 1, numel(fr_p12))];
group_fr = categorical(group_fr_strings, category_order);

figure()
% Subplot 1: Waveform Duration
subplot(1, 2, 1)
boxchart(group_ww, ww_data_all, 'BoxFaceColor', 'k', 'MarkerStyle', 'o', 'MarkerColor', [0.5 0.5 0.5]);
hold on
plot(1, THR_wwp8, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot(2, THR_wwp9, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot(3, THR_wwp10, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot(4, THR_wwp11, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot(5, THR_wwp12, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
hold off
title([num2str(perc1) 'th Percentile - Waveform Duration'])
ylabel('WV Duration')
ylim([0 1.5])
% Subplot 2: Firing Rate
subplot(1, 2, 2)
boxchart(group_fr, fr_data_all, 'BoxFaceColor', 'k', 'MarkerStyle', 'o', 'MarkerColor', [0.5 0.5 0.5]);
hold on
plot(1, THR_fp8, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot(2, THR_fp9, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot(3, THR_fp10, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot(4, THR_fp11, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot(5, THR_fp12, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
hold off
title([num2str(perc2) 'th Percentile - Firing Rate'])
ylabel('Firing Rate (Hz)')
ylim([0 25])

%% 2.8 Figure: waveform duration histograms per day
figure('Name', 'Waveform Duration Distributions')
edges = 0:0.05:1.5;

subplot(1,5,1)
histogram(WW_duration_p8, edges, 'FaceColor', 'k', 'EdgeColor', 'w')
title('P8')
xlabel('WV Duration')
ylabel('Count')
xlim([0 1.5])

subplot(1,5,2)
histogram(WW_duration_p9, edges, 'FaceColor', 'k', 'EdgeColor', 'w')
title('P9')
xlabel('WV Duration')
xlim([0 1.5])

subplot(1,5,3)
histogram(WW_duration_p10, edges, 'FaceColor', 'k', 'EdgeColor', 'w')
title('P10')
xlabel('WV Duration')
xlim([0 1.5])

subplot(1,5,4)
histogram(WW_duration_p11, edges, 'FaceColor', 'k', 'EdgeColor', 'w')
title('P11')
xlabel('WV Duration')
xlim([0 1.5])

subplot(1,5,5)
histogram(WW_duration_p12, edges, 'FaceColor', 'k', 'EdgeColor', 'w')
title('P12')
xlabel('WV Duration')
xlim([0 1.5])

%% PART 3 - Grouped analysis: Early (P8+P9) vs Late (P10+P11+P12)

%% 3.1 Pool days into groups and compute group thresholds
% Concatenate data into groups
WW_Early = [WW_duration_p8, WW_duration_p9];
FR_Early = [fr_p8, fr_p9];

WW_Late  = [WW_duration_p10, WW_duration_p11, WW_duration_p12];
FR_Late  = [fr_p10, fr_p11, fr_p12];

% Group-specific percentile thresholds (for plotting only)
THR_ww_Early = prctile(WW_Early, perc1, 'all');
THR_fr_Early = prctile(FR_Early, perc2, 'all');

THR_ww_Late  = prctile(WW_Late, perc1, 'all');
THR_fr_Late  = prctile(FR_Late, perc2, 'all');

%% 3.2 Figure: grouped FS (red) and RS (blue)
figure('Name', 'Grouped Comparison: FS & RS')

subplot(1,2,1)
idx_FS_Early = find(FR_Early >= THR_fr_Early & WW_Early <= THR_ww_Early);
idx_RS_Early = find(FR_Early <= THR_fr_Early & WW_Early >= THR_ww_Early);
hold on
scatter(WW_Early(idx_FS_Early), FR_Early(idx_FS_Early), 50, 'filled', 'r');
scatter(WW_Early(idx_RS_Early), FR_Early(idx_RS_Early), 50, 'filled', 'b');
xline(THR_ww_Early, 'r', 'LineWidth', 1.5)
yline(THR_fr_Early, 'r', 'LineWidth', 1.5)
title(['Early (P8+P9) (n=' num2str(length(WW_Early)) ')'])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
ylim([0 30]); xlim([0 1.5]);
box on

subplot(1,2,2)
idx_FS_Late = find(FR_Late >= THR_fr_Late & WW_Late <= THR_ww_Late);
idx_RS_Late = find(FR_Late <= THR_fr_Late & WW_Late >= THR_ww_Late);
hold on
scatter(WW_Late(idx_FS_Late), FR_Late(idx_FS_Late), 50, 'filled', 'r');
scatter(WW_Late(idx_RS_Late), FR_Late(idx_RS_Late), 50, 'filled', 'b');
xline(THR_ww_Late, 'r', 'LineWidth', 1.5)
yline(THR_fr_Late, 'r', 'LineWidth', 1.5)
title(['Late (P10-P12) (n=' num2str(length(WW_Late)) ')'])
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
ylim([0 30]); xlim([0 1.5]);
box on

%% 3.3 Figure: grouped "Other" (black)
figure('Name', 'Grouped Comparison: Other')

subplot(1,2,1)
idx_Other_Early = find((FR_Early < THR_fr_Early & WW_Early < THR_ww_Early) | ...
                       (FR_Early > THR_fr_Early & WW_Early > THR_ww_Early));
hold on
scatter(WW_Early(idx_Other_Early), FR_Early(idx_Other_Early), 50, 'filled', 'k');
xline(THR_ww_Early, 'r', 'LineWidth', 1.5)
yline(THR_fr_Early, 'r', 'LineWidth', 1.5)
title('Early (P8+P9) - Other')
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
ylim([0 30]); xlim([0 1.5]);
box on

subplot(1,2,2)
idx_Other_Late = find((FR_Late < THR_fr_Late & WW_Late < THR_ww_Late) | ...
                      (FR_Late > THR_fr_Late & WW_Late > THR_ww_Late));
hold on
scatter(WW_Late(idx_Other_Late), FR_Late(idx_Other_Late), 50, 'filled', 'k');
xline(THR_ww_Late, 'r', 'LineWidth', 1.5)
yline(THR_fr_Late, 'r', 'LineWidth', 1.5)
title('Late (P10-P12) - Other')
ylabel('Firing Rate (Hz)')
xlabel('WV Duration')
ylim([0 30]); xlim([0 1.5]);
box on

%% 3.4 Figure: grouped histograms
figure('Name', 'Grouped Comparison: Histograms')
edges = 0:0.08:1.5;

median_Early = median(WW_Early, 'all');
median_Late = median(WW_Late, 'all');

subplot(1,2,1)
histogram(WW_Early, edges, 'FaceColor', [0.2 0.2 0.2], 'EdgeColor', 'w')
hold on
xline(median_Early, '-r', ['Median: ' num2str(median_Early, '%.2f')], 'LineWidth', 2, 'LabelVerticalAlignment', 'top');
hold off
title('Early (P8+P9)')
xlabel('WV Duration (ms)')
ylabel('Count')
xlim([0 1.5])
box on

subplot(1,2,2)
histogram(WW_Late, edges, 'FaceColor', [0.2 0.2 0.2], 'EdgeColor', 'w')
hold on
xline(median_Late, '-r', ['Median: ' num2str(median_Late, '%.2f')], 'LineWidth', 2, 'LabelVerticalAlignment', 'top');
hold off
title('Late (P10-P12)')
xlabel('WV Duration (ms)')
ylabel('Count')
xlim([0 1.5])
box on

%% PART 4 - Statistics: FS proportion Early vs Late

% Step 1: FS classification per age, each with its own thresholds (index_FS8...12)
isFS_p8  = false(1, numel(fr_p8));  isFS_p8(index_FS8)   = true;
isFS_p9  = false(1, numel(fr_p9));  isFS_p9(index_FS9)   = true;
isFS_p10 = false(1, numel(fr_p10)); isFS_p10(index_FS10) = true;
isFS_p11 = false(1, numel(fr_p11)); isFS_p11(index_FS11) = true;
isFS_p12 = false(1, numel(fr_p12)); isFS_p12(index_FS12) = true;

% Step 2: group ages (order matches anim_all)
isFS_E = [isFS_p8, isFS_p9];
isFS_L = [isFS_p10, isFS_p11, isFS_p12];

% Step 3: stats on grouped counts
nE = numel(isFS_E); nFS_E = sum(isFS_E);
nL = numel(isFS_L); nFS_L = sum(isFS_L);

% --- Test 1: Fisher's exact test, one-sided (H1: FS proportion higher in Late) ---
%            FS      non-FS
tbl = [nFS_L, nL - nFS_L;    % Late
       nFS_E, nE - nFS_E];   % Early
[~, p_fisher, st] = fishertest(tbl, 'Tail', 'right');

% --- Test 2: Binomial GLMM with animal random effect (cells nested in animals) ---
T = table(double([isFS_E, isFS_L])', ...
          categorical([zeros(1,nE), ones(1,nL)])', ...
          categorical(anim_all'), ...
          'VariableNames', {'FS','Late','Animal'});
glme = fitglme(T, 'FS ~ Late + (1|Animal)', 'Distribution', 'Binomial', 'Link', 'logit');
b_glme  = glme.Coefficients.Estimate(2);
p2_glme = glme.Coefficients.pValue(2);
p_glme  = (b_glme > 0) * p2_glme/2 + (b_glme <= 0) * (1 - p2_glme/2);   % one-sided

% --- Report ---
fprintf('\n===== FS proportion: Early (P8-9) vs Late (P10-12) =====\n');
fprintf('FS classified per age (P8..P12 thresholds), then grouped\n');
fprintf('Early: %d/%d FS (%.1f%%)\n', nFS_E, nE, 100*nFS_E/nE);
fprintf('Late : %d/%d FS (%.1f%%)\n', nFS_L, nL, 100*nFS_L/nL);
fprintf('Fisher exact (one-sided): OR = %.2f, 95%% CI [%.2f %.2f], p = %.4g\n', ...
        st.OddsRatio, st.ConfidenceInterval(1), st.ConfidenceInterval(2), p_fisher);
fprintf('GLMM (one-sided):         log-OR = %.2f, p = %.4g\n', b_glme, p_glme);

% --- Plot ---
figure('Name', 'FS proportion: Early vs Late')
bar(categorical({'Early (P8-9)','Late (P10-12)'}, {'Early (P8-9)','Late (P10-12)'}), ...
    100*[nFS_E/nE, nFS_L/nL], 'k')
ylabel('% FS cells')
title(sprintf('Fisher p = %.3g | GLMM p = %.3g', p_fisher, p_glme))
box on