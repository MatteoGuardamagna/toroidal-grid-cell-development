function [tacorr,t] = calcAcorr(st, binSize, maxlag)
%CALCACORR calculates autocorrelogram of spike train
nBins = rndeven(maxlag*2/binSize);
%%
[y, t] = xCorrPointProcess(st, st, binSize, nBins, 1, 1);
tacorr = y(nBins/2+1:end);
t = t(nBins/2+1:end);
end

