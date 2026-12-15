function varargout = acpp(varargin)
%ACPP autocorrelation histogram for point-process data.
% Usage: acpp(eventTimes, binSize, nBins, normalize)
[varargout{1:nargout}] = aCorrPointProcess(varargin{:});
end