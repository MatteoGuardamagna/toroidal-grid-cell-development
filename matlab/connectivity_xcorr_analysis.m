%% PAIRWISE CONNECTIVITY FROM CROSS-CORRELOGRAMS (INHIBITION / EXCITATION)
% Estimates putative inhibitory (dips) and excitatory (peaks) connections
% between all pairs of simultaneously recorded units, for each session.
%
% Input (per session folder, [data here]):
%   results/wave_info.mat      output of the waveform classification script
%                              (contains units2 = good units)
% Output (per session folder):
%   results/conn_infoINH.mat   resINH (inhibition), resPK (excitation),
%                              connDat (xcorrs, lags, acorrs), C (pair metrics)
% External function: calc_connection_metrics(units, [], kernelWidth=, connTimeRange=)  [data here]
% Requires: MATLAB R2021a+ (name=value arguments), Statistics and Machine
%           Learning Toolbox (icdf).

%% 0. Setup
disp('Starting batch analysis...');
for ICX = 1

    fprintf('\n--- Starting processing for session %d of 10 ---\n', ICX);

    % Clear everything except the loop counter, to avoid reusing the
    % previous session's data
    clearvars -except ICX

    %% 1. Select session
    % Sessions: 1 = P8, 2-3 = P10, 4-6 = P11, 7-10 = P12
    sessionPath = '';

    switch ICX
        case 1
            sessionPath = '[data here]';
        case 2
            sessionPath = '[data here]';
        case 3
            sessionPath = '[data here]';
        case 4
            sessionPath = '[data here]';
        case 5
            sessionPath = '[data here]';
        case 6
            sessionPath = '[data here]';
        case 7
            sessionPath = '[data here]';
        case 8
            sessionPath = '[data here]';
        case 9
            sessionPath = '[data here]';
        case 10
            sessionPath = '[data here]';
    end

    % Change to the session directory
    try
        cd(sessionPath);
        disp(['Working directory set to: ' sessionPath]);
    catch
        warning(['Could not access folder: ' sessionPath '. Skipping this session.']);
        continue; % skip to the next session
    end

    recName = sessionPath;                                % recording name
    resultsPath = fullfile(sessionPath, 'results');       % input and output folder

    %% 2. Load data (good units from wave_info.mat)
    try
        disp('Loading wave_info.mat...');
        load(fullfile(resultsPath, 'wave_info.mat'));
    catch
        warning(['wave_info.mat not found in: ' resultsPath '. Skipping this session.']);
        continue;
    end

    if exist('units2', 'var')
        units = units2;
        disp('Variable ''units'' set from ''units2''.');
    else
        warning('''units2'' not found in wave_info.mat. Skipping this session.');
        continue;
    end

    % Prepare the 'results' folder for the output
    if ~exist(resultsPath, 'dir')
        mkdir(resultsPath);
        disp('''results'' folder created.');
    end

    %% 3. Parameters
    % thr how long the dip from minimum must be
    dipL = 2; %3

    % Parameters for peak
    peakMeanThresh = 2; %3; % excess peak height as fraction of raw xcorr baseline (peak/dip compared to baseline)
    peakZScoreThresh = 2; %-3; % zscore of xcorr excess peak (positive = peak / negative = dip)

    % % Parameters for dip
    % minMeanThresh = 0;
    % minZScoreThresh = 0;

    % parameters for N spikes and how close on probe
    totalCntThresh = 1000; % number of counts inside of crosscorrelograms
    uDistThresh = 1;       % how far away from shank
    nu = numel(units);

    % Parameters for the pairwise xcorrs
    connTimeRange = [.01, 8]*1e-3;   % valid time range
    kernelWidth = 25;                % for "jittering" xcorr. Controls green line of smoothing (higher = more smooth)

    %% 4. Compute all pairwise cross-correlograms
    connDat = struct();
    [connDat.conns, connDat.tlags, connDat.xcorrs, acorrs] = ...
        calc_connection_metrics(units, [], ...
        kernelWidth=kernelWidth, connTimeRange=connTimeRange);

    connDat.acorrs = acorrs{1};
    connDat.unitIds = [units.id]';
    connDat.kernelWidth = kernelWidth;

    % assert(isequal([units.id]', connDat.unitIds));
    % [cellTypes, ~, burstScores] = classifyGridCellType(units);
    % [units.cellType] = dealArr(cellTypes);
    % [units.burstScore] = dealArr(burstScores);
    % units = rmfield(units, ["spikeTimes", "spikeInds"]);

    C = connDat.conns; % select unitsID from connDat
    C.nspk_i = repmat(C.nspk_i, 1, nu);
    C.nspk_j = repmat(C.nspk_j, nu, 1);

    hasDistantUnits = isnan(C.uDist) | (C.uDist >= uDistThresh); % automatically excludes same-cell pairs
    hasEnoughEvents = C.totalCnt>totalCntThresh;
    isValidXcorr = hasDistantUnits & hasEnoughEvents;
    [iAll, jAll] = find(isValidXcorr);

    %% 5. Prediction intervals (1% and 99%) of the predicted xcorr
    % pre-allocate
    clear predInt
    predInt = zeros(101,numel(C.ipeak(1,:)),numel(C.ipeak(1,:)));
    predIntTop = zeros(101,numel(C.ipeak(1,:)),numel(C.ipeak(1,:)));

    % Two sided poisson test
    % %  C.ipeak(isnan(C.ipeak))=0;
    % for ix=1:numel( C.ipeak(1,:))
    % for iz=1:numel( C.ipeak(1,:))
    %     if any(isnan( C.imin(iz,ix)), 'all')
    %     continue
    %     else
    %
    % %     peakvalue_deconv = connDat.xcorrs.deconv(C.ipeak(iz,ix),iz,ix);
    % %     peakvalue_pred = connDat.xcorrs.pred(C.ipeak(iz,ix),iz,ix);
    % %     pvaluePeakLOW(ix,iz) = poisscdf(peakvalue_deconv, peakvalue_pred);
    % %     pvalue(ix,iz) = min(pvaluePeakLOW(ix,iz) , (1-pvaluePeakLOW(ix,iz)));
    %
    %
    %     minvalue_deconv = connDat.xcorrs.deconv(C.imin(iz,ix),iz,ix);
    %     minkvalue_pred = connDat.xcorrs.pred(C.imin(iz,ix),iz,ix);
    %     pvalueMinLOW(ix,iz) = poisscdf(minvalue_deconv, minkvalue_pred);
    %     pvalueMin(ix,iz) = min(pvalueMinLOW(ix,iz) , (1-pvalueMinLOW(ix,iz)));
    %
    % %     %find minimum of xcorr
    % %     A = connDat.xcorrs.excess(:,iz,ix);
    % %     [value, I ]= min(A);
    % %    %put within the timerage
    %
    %
    %     end
    % end
    % end

    % find prediction interval (lower and upper bound)
    for ix=1:numel( C.ipeak(1,:))
        for iz=1:numel( C.ipeak(1,:))
            % calculate prediction interval of pred distribution (1%)
            clear X Xtop
            for iw=1:101
                X(iw) = icdf('Poisson',0.01,connDat.xcorrs.pred(iw,ix,iz));
                Xtop(iw) = icdf('Poisson',0.99,connDat.xcorrs.pred(iw,ix,iz));
            end
            predInt(:,ix,iz)= X;
            predIntTop(:,ix,iz)= Xtop;
        end
    end

    %% 6. Dips: minimum below prediction interval and long enough
    % Pre-allocate matrices to avoid errors
    validDip = zeros(nu, nu);
    minlenDip = zeros(nu, nu);

    for ix=1:numel(C.imin(1,:))
        for iz=1:numel(C.imin(1,:))

            % remove nans
            if any(isnan(C.imin(ix,iz)))
                validDip(ix,iz) = 0;
                minlenDip(ix,iz) = 0 ;
            else
                % find minimum below predicted thr
                if (connDat.xcorrs.deconv(C.imin(ix,iz),ix,iz)) < predInt(C.imin(ix,iz),ix,iz)
                    validDip(ix,iz) = 1;
                    % count amount of events below predicted thr
                    %lenDip(ix,iz) = sum(connDat.xcorrs.deconv(:,ix,iz) < predInt(:,ix,iz));
                end

                % count amount of events below predicted thr and around Min
                %       if (connDat.xcorrs.deconv((C.imin(ix,iz))-1,ix,iz)) < predInt((C.imin(ix,iz))-1,ix,iz) && (connDat.xcorrs.deconv((C.imin(ix,iz))+3,ix,iz)) < predInt((C.imin(ix,iz))+3,ix,iz)

                % Safety check to avoid index errors
                range_start = C.imin(ix,iz);
                range_end = C.imin(ix,iz) + dipL;
                if range_start > 0 && range_end <= size(connDat.xcorrs.deconv, 1)
                    if all(connDat.xcorrs.deconv(range_start:range_end,ix,iz) < predInt(range_start:range_end,ix,iz))
                        minlenDip(ix,iz) = 1;
                    else
                        minlenDip(ix,iz) = 0 ;
                    end
                else
                    minlenDip(ix,iz) = 0; % Index out of bounds
                end
            end
        end
    end

    % Add new variables to structure
    connDat.xcorrs.('predInterval') = predInt;
    connDat.xcorrs.('predIntervalTop') = predIntTop;

    %% 7. Thresholds for peaks and dips
    % 1) Apply peak thr
    hasPeakMn = abs(C.pkvalM) >= (peakMeanThresh); % peak is at least X times the height of the mean *raw* xcorr
    hasPeakZ = abs(C.pkvalZ) >= (peakZScoreThresh); % peak is at least X times the standard deviation of the *excess* xcorr
    % Find units thr
    isValidPeak = hasPeakMn & hasPeakZ;

    % 2) Apply dip thr
    % hasMinMn = (C.minvalM) < (minMeanThresh);
    % hasMinZ = (C.minvalZ) < (minZScoreThresh);
    % % Find units thr
    % isValidDip = hasMinZ;

    % 3) Find dips that are below interval thr (1%) and long enough dip
    hasDip = validDip ==1 & minlenDip ==1 ;

    %% 8. Connected pairs
    % ***** Inhibition *****
    isConnectedINH = isValidXcorr & hasDip;
    ipair = find(isConnectedINH);
    [i, j] = find(isConnectedINH);
    resINH = struct();
    resINH.recName = recName;
    resINH.xcorrs = structfun(@(x) x(:, ipair), connDat.xcorrs, "uni", 0);
    resINH.conns = structfun(@(x) x(ipair), C, "uni", 0);
    resINH.conns.unitIds = connDat.unitIds([i, j]);
    resINH.isValidXcorr = isValidXcorr;
    resINH.isConnected = isConnectedINH;
    resINH.units = units;

    % ***** Excitation *****
    isConnectedPK = isValidXcorr & isValidPeak;
    ipair = find(isConnectedPK);
    [i, j] = find(isConnectedPK);
    resPK = struct();
    resPK.recName = recName;
    resPK.xcorrs = structfun(@(x) x(:, ipair), connDat.xcorrs, "uni", 0);
    resPK.conns = structfun(@(x) x(ipair), C, "uni", 0);
    resPK.conns.unitIds = connDat.unitIds([i, j]);
    resPK.isValidXcorr = isValidXcorr;
    resPK.isConnected = isConnectedPK;
    resPK.units = units;

    %% 9. Save
    savePath = fullfile(resultsPath, 'conn_infoINH.mat');
    save(savePath, 'resINH','resPK', 'connDat','C', '-v7.3')

    fprintf('--- Session %d complete. File saved to: %s ---\n', ICX, savePath);

end

disp('Batch analysis completed for all sessions.');