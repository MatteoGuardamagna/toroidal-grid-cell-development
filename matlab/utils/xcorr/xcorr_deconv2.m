function [res, P] = xcorr_deconv2(t1, t2, acorr1, acorr2, P)
% xcorr deconvolved by acorrs
arguments
    t1
    t2
    acorr1
    acorr2
    P.binSize = 2/30e3 * 10; % should be a whole number of Npx samples (avoid aliasing)
    P.nBins = 101; %change to maxlag in ms
    P.kernelType = "median"
    P.kernelWidth = 21; %change to ms
%     P.normMethod = "mean"
    % opts.peakTimeRange = [-10, 10]*1e-3; % time range for detecting peak
    P.peakTimeRange = []; % time range for detecting peak
%     P.ignoreExact = false; % Don't ignore center bin for xcorrs by default
end

[xc.raw, tlags] = xcpp(t1, t2, P.binSize, P.nBins, 0);
xc.deconv       = cchdeconv(xc.raw, acorr1, numel(t1), acorr2, numel(t2));
[~, xc.pred, ~] = cch_conv(xc.deconv, P.kernelWidth, P.kernelType);

xc.excess = xc.deconv-xc.pred;
xc.excessZ = xc.excess / std(xc.excess);
xc.excessM = xc.excess / mean(xc.deconv);

% Check if we have a peak above the significance threshold
cpk = xc.excess;
if ~isempty(P.peakTimeRange)
    % Optionally exclude parts of xcg which we're not interested in.
    vtrng = restrictq(tlags, P.peakTimeRange);
    cpk(~vtrng) = nan;
end

[~, imx] = max(abs(cpk));
res.pkvalM = xc.excessM(imx);
res.pkvalZ = xc.excessZ(imx);
res.ipeak = imx;

[~, imin] = min((cpk));
res.minvalM = xc.excessM(imin);
res.minvalZ = xc.excessZ(imin);
res.imin = imin;

res.totalCnt = sum(xc.raw);
res.tlags = tlags;
res.xc = xc;
res.nspk_i = numel(t1);
res.nspk_j = numel(t2);
end
