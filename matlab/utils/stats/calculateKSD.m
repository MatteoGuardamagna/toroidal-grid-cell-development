function [KSD_peaks, KSD_density] = calculateKSD(grid_spacing_data)
    % Calculates Kernel Smoothed Density (KSD) and detects peaks.
    % Based on the provided method.
    
    % Constants from the text
    a = 10;
    b = 105;
    
    % Number of data points (n) and bandwidth (sigma)
    n = length(grid_spacing_data);
    if n < 1
        KSD_peaks = 0;
        KSD_density = [];
        return
    end
    sigma = a / (n + b);
    
    % Use ksdensity for a robust implementation of KSD
    [KSD_density, xi] = ksdensity(grid_spacing_data, 'Bandwidth', sigma);
    
    % Peak detection: Find local maxima above a threshold (0.15)
    threshold = 0.15;
    
    % Find local maxima
    is_peak = islocalmax(KSD_density);
    
    % Filter peaks by threshold
    peaks_above_threshold = KSD_density(is_peak) > threshold;
    KSD_peaks = sum(peaks_above_threshold);
    
    % You can also return the density estimate if you want to plot it
    % KSD_density contains the y-values, xi contains the x-values
end