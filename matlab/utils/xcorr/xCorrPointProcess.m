% function [xcY, xcT] = xCorrPointProcess(t1, t2, binSize, nBins, norm, ignoreExact)
% %XCORRPOINTPROCESS calculates the crosscorrelation histogram of two 
% point-process timeseries signals t1 and t2, using the series of bins
% defined by "binSize" and "nBins".
% 
% INPUTS
% t1/t2       - vectors of event times in seconds
% binSize     - size of time bins in seconds
% nBins       - number of time bins to be used (should be an odd-valued integer)
% norm        - 0 performs no normalization; 1 normalizes to the rate of t1
%               (default 1)
% ignoreExact - 0 to count all events; 1 to ignore events with exactly
%               matching values (default 0)
% 
