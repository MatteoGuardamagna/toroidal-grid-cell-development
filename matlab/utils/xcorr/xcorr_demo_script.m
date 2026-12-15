
%% Load units
recName = []; % Path to npx recording folder
D = npx_load(recName);
units = D.probes.units(1:400);

%% Compute all pairwise xcorrs
% Set parameters
connTimeRange = [.8, 8]*1e-3;   % valid time range
kernelWidth = 21;               % for "jittering" xcorr

connDat = struct();
[connDat.conns, connDat.tlags, connDat.xcorrs, acorrs] = ...
    calc_connection_metrics(units, [], ...
    kernelWidth=kernelWidth, ...
    connTimeRange=connTimeRange);
connDat.acorrs = acorrs{1};
connDat.unitIds = [units.id]';
connDat.kernelWidth = kernelWidth;

%% Find connected pairs

% Parameters
peakMeanThresh = -0.2; % excess peak height as fraction of raw xcorr baseline
peakZScoreThresh = -5; % zscore of xcorr excess peak
totalCntThresh = 1000;
uDistThresh = 50;

nu = numel(units);
% assert(isequal([units.id]', connDat.unitIds));
% [cellTypes, ~, burstScores] = classifyGridCellType(units);
% [units.cellType] = dealArr(cellTypes);
% [units.burstScore] = dealArr(burstScores);
% units = rmfield(units, ["spikeTimes", "spikeInds"]);

C = connDat.conns;
C.nspk_i = repmat(C.nspk_i, 1, nu);
C.nspk_j = repmat(C.nspk_j, nu, 1);

hasDistantUnits = isnan(C.uDist) | (C.uDist >= uDistThresh); % automatically excludes same-cell pairs
hasEnoughEvents = C.totalCnt>totalCntThresh;
isValidXcorr = hasDistantUnits & hasEnoughEvents;
[iAll, jAll] = find(isValidXcorr);

hasPeakMn = C.pkvalM <= peakMeanThresh; % peak is at least X times the height of the mean *raw* xcorr
hasPeakZ = C.pkvalZ <= peakZScoreThresh; % peak is at least X times the standard deviation of the *excess* xcorr
isValidPeak = hasPeakMn & hasPeakZ;

isConnected = isValidXcorr & isValidPeak;
ipair = find(isConnected);
[i, j] = find(isConnected);

res = struct();
res.recName = recName;
res.xcorrs = structfun(@(x) x(:, ipair), connDat.xcorrs, "uni", 0);
res.conns = structfun(@(x) x(ipair), C, "uni", 0);
res.conns.unitIds = connDat.unitIds([i, j]);
res.isValidXcorr = isValidXcorr;
res.isConnected = isConnected;
res.units = units;

%% Plot some examples
tlags = connDat.tlags;
tl = tiledlayout('flow');
[~, order] = sort(res.conns.conn, 'ascend');
for p = 1:10
nexttile; 
bar(tlags, res.xcorrs.deconv(:, order(p)), 1, 'FaceColor', 'k'); 
hold on
plot(tlags, res.xcorrs.pred(:, order(p)), 'g', 'LineWidth',2); % Add convolved xcorr
% Add time window
% Add peak value
% Add metrics in title
xline(0,'r')
end