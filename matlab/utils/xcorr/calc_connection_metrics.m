function [conns, tlags, xcorrs, acorrs, resAll] = calc_connection_metrics(Us1, Us2, P)
%CALC_CONNECTION_METRICS Summary of this function goes here
%{
stg (excitatory, inhibitory)
connection yes/no (excitatory, inhibitory)
zscore peak height and lag
pairwise distance on shank
waveform similarity
%}

arguments
    Us1
    Us2
    P.binSize = 1/30e3 * 20
    P.nBins = 101
    P.connTimeRange = [.01, 8]*1e-3
    P.kernelWidth = 25
    P.useParfor = true
    %     P.normMethod = "mean"
end

% conns = struct;
samePairing = nargin < 2 || isempty(Us2) || isequal(Us1, Us2);
if samePairing
    Us2 = Us1;
end

nu1 = numel(Us1);
nu2 = numel(Us2);

uDists = getDists(Us1, Us2);
% wfCorrs = getWfSimilarity(units);

collectXcs = false;
collectRes = false;
if nargout > 2
    c0 = zeros(P.nBins, nu1, nu2);
    xcR = uint32(c0);
    xcD = single(c0);
    xcP = single(c0);
    xcE = single(c0);
    collectXcs = true;
    if nargout == 5
        collectRes = true;
    end
end

acorrs{1} = zeros(P.nBins, nu1);
acorrs{2} = zeros(P.nBins, nu2);
for i = 1:nu1
    [acorrs{1}(:, i), tlags] = acpp(Us1(i).spikeTimes, P.binSize, P.nBins, 0);
end

for j = 1:nu2
    [acorrs{2}(:, j), tlags] = acpp(Us2(j).spikeTimes, P.binSize, P.nBins, 0);
end

if P.useParfor
    parfor i = 1:nu1
        fprintf("Iter %u of %u\n", i, nu1);
        t1 = Us1(i).spikeTimes;
        acorr1 = acorrs{1}(:, i);
        for j = 1:nu2

            t2 = Us2(j).spikeTimes;
            acorr2 = acorrs{2}(:, j);

            samePairing = i==j;
            [C, xc, res] = runOnePair(t1, t2, acorr1, acorr2, P, samePairing);
            C.uDist  = uDists(i,j);
            conns0(i, j) = C;
            if collectXcs
                xcR(:, i, j) = xc.raw;
                xcD(:, i, j) = xc.deconv;
                xcP(:, i, j) = xc.pred;
                xcE(:, i, j) = xc.excess;
            end

            if collectRes, resAll(i, j) = res; end

        end
    end
else
    parfor i = 1:nu1
        fprintf("Iter %u of %u\n", i, nu1);
        t1 = Us1(i).spikeTimes;
        acorr1 = acorrs{1}(:, i);
        for j = 1:nu2

            t2 = Us2(j).spikeTimes;
            acorr2 = acorrs{2}(:, j);

            samePairing = i==j;
            [C, xc, res] = runOnePair(t1, t2, acorr1, acorr2, P, samePairing);
            C.uDist  = uDists(i,j);
            conns0(i, j) = C;
            if collectXcs
                xcR(:, i, j) = xc.raw;
                xcD(:, i, j) = xc.deconv;
                xcP(:, i, j) = xc.pred;
                xcE(:, i, j) = xc.excess;
            end

            if collectRes, resAll(i, j) = res; end

        end
    end
end

% Output as a scalar struct
conns = struct();
intFields = ["nspk_i", "nspk_j", "totalCnt"];
fds = string(fieldnames(conns0))';
for fd = fds%fieldnamesstr(conns0)
    val = reshape([conns0.(fd)], size(conns0));
    if any(fd == intFields)
        if all(val(:)<=intmax("uint32"))
            val = uint16(val);
        else
            val = uint32(val);
        end
    else
        val = single(val);
    end
    conns.(fd) = val;
end

conns.nspk_i = conns.nspk_i(:, 1);
conns.nspk_j = conns.nspk_j(1, :);

if collectXcs
    xcorrs = struct( ...
        "raw", xcR, ...
        "deconv", xcD,  ...
        "pred", xcP, ...
        "excess", xcE );
end

end

function [C, xc, res] = runOnePair(t1, t2, acorr1, acorr2, P, samePairing)

C = struct();
% C.uDist  = uDists(i,j);

% assign peak time and height
res = xcorr_deconv2(t1, t2, acorr1, acorr2, ...
    nBins=P.nBins, ...
    binSize=P.binSize, ...
    kernelWidth=P.kernelWidth);

%finding troughs
imin = res.imin;
tmin = res.tlags(imin);
xc = res.xc;
if tmin>=P.connTimeRange(1) && tmin<=P.connTimeRange(2)
    C.minvalM = res.minvalM;
    C.minvalZ = res.minvalZ;
    C.('imin') = imin;
    C.('tmin') = tmin;
else
    C.minvalM = nan;
    C.minvalZ = nan;
    C.('imin') = nan;
    C.('tmin') = nan; 
end

%finding peaks
ipeak = res.ipeak;
tpeak = res.tlags(ipeak);
xc = res.xc;
if tpeak>=P.connTimeRange(1) && tpeak<=P.connTimeRange(2)
    C.pkvalM = res.pkvalM;
    C.pkvalZ = res.pkvalZ;
    C.ipeak = ipeak;
    C.tpeak = tpeak; 
else
    C.pkvalM = nan;
    C.pkvalZ = nan;
    C.ipeak = nan;
    C.tpeak = nan;
end


%calc connectivity
if samePairing
    C.conn = nan;
else
    C.conn = calc_connectivity(res, P.connTimeRange);
end
C.nspk_i = res.nspk_i;
C.nspk_j = res.nspk_j;
C.totalCnt = sum(xc.raw);

end

% functions
function uDists = getDists(units1, units2)
    p1 = cat(1, units1.posMax) + 99999 * cat(1, units1.probeId);
    p2 = cat(1, units2.posMax) + 99999 * cat(1, units2.probeId);
    % p2 = cat(1, Us2.posMax) + 99999 * cat(1, Us2.probeId);
    uDists = pdist2(p1, p2);
    % uDists(uDists>10000) = nan;
end

function conn_ij = calc_connectivity(res, connTimeRange)
excess = res.xc.excess;
tlags = res.tlags;
[bounds] = prctile(excess, [5, 95]);
inBounds = restrictq(excess, bounds);

% Calc conn from i to j
vbins = restrictq(tlags, connTimeRange) & ~inBounds;
conn_ij = sum(excess(vbins));

end


