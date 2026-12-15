
function analysisResults = analyzeRateMap(rmap, varargin)
% Analyzes a rate map or autocorrelogram.
% For 'RateMap' type: Analyzes individual peak properties (shape, location, etc.).
% For 'Acorr' type: Performs all 'RateMap' analyses AND fits an ellipse to
% the++
% inner 6 peaks to analyze the grid pattern, and calculates grid scale.
%
% Args:
%   rmap (matrix): A 2D matrix (rate map or autocorrelogram).
%
% Optional Name-Value Pair Args:
%   'AnalysisType' (char): 'RateMap' or 'Acorr'. Determines if grid analysis is performed. Default is 'RateMap'.
%   'Plot' (char): 'on' or 'off'. Default is 'off'.
%   'PeakThreshold' (double): Minimum value in reconstructed map to be part of a peak. Default is 1e-6.
%   'ArenaSizeCM' (double array): [width_cm, height_cm] of the arena. Default is [100 100].
%   'FieldProxThresholdCM' (double): Distance threshold in cm for 'fieldProxScore'. Default is 10.
%   'SubplotHandle' (axes handle): Handle to a specific subplot axis to plot on. Default is [].
% BORDER
% A score of 1 means that all detected firing fields are within the specified distance from a border.
% A score of 0 means that none of the detected firing fields are within the specified distance from a border.

    %% --- Input Parser ---
    p = inputParser;
    addRequired(p, 'rmap', @ismatrix);
    addParameter(p, 'AnalysisType', 'RateMap', @(x) ismember(lower(x), {'ratemap', 'acorr'}));
    addParameter(p, 'Plot', 'off', @(x) ismember(lower(x), {'on', 'off'}));
    addParameter(p, 'PeakThreshold', 1e-6, @(x) isnumeric(x) && isscalar(x) && x>=0);
    addParameter(p, 'ArenaSizeCM', [100 100], @(x) isnumeric(x) && numel(x)==2);
    addParameter(p, 'FieldProxThresholdCM', 10, @(x) isnumeric(x) && isscalar(x));
    % NEW parameter to control plotting on a specific subplot
    addParameter(p, 'SubplotHandle', [], @(x) isempty(x) || ishghandle(x));
    parse(p, rmap, varargin{:});
    % Get the value of the optional parameters
    analysisType = p.Results.AnalysisType;
    plotFlag = strcmpi(p.Results.Plot, 'on');
    objectThreshold = p.Results.PeakThreshold;
    arenaSize_cm = p.Results.ArenaSizeCM;
    fieldProxThreshold_cm = p.Results.FieldProxThresholdCM;
    subplotHandle = p.Results.SubplotHandle;
    
    analysisResults = struct(); % Initialize results struct
    [mapRows, mapCols] = size(rmap);
    
    %% --- Step 1: Peak Detection & Individual Peak Analysis ---
    if ~isa(rmap, 'double')
        rmap = double(rmap);
    end
%     fprintf('Step 1: Detecting peaks and analyzing individual field properties...\n');
    se = strel('disk', 1);
    erodedMap = imerode(rmap, se);
    reconstructedMap = imreconstruct(erodedMap, rmap);
    analysisResults.reconstructedMap = reconstructedMap;
%     fprintf('Using a peak threshold of %.4f to define peak areas.\n', objectThreshold);
    binaryObjectsMap = reconstructedMap > objectThreshold; 
    cc = bwconncomp(binaryObjectsMap);
    peakStats = regionprops(cc, reconstructedMap, 'WeightedCentroid', 'Area', 'PixelList', ...
                            'MajorAxisLength', 'MinorAxisLength', 'Eccentricity', 'Orientation');
    numPeaks = cc.NumObjects;
%     fprintf('Found %d potential peak(s).\n', numPeaks);
    
    peaks = struct(); 
    if numPeaks > 0
        for i = 1:numPeaks
            peaks(i).id = i;
            peaks(i).centroid_xy = peakStats(i).WeightedCentroid;
            row_idx = round(peaks(i).centroid_xy(2)); col_idx = round(peaks(i).centroid_xy(1));
            row_idx = max(1, min(row_idx, size(rmap, 1))); col_idx = max(1, min(col_idx, size(rmap, 2)));
            peaks(i).value_at_centroid = rmap(row_idx, col_idx);
            peaks(i).area = peakStats(i).Area;
            peaks(i).major_axis_length = peakStats(i).MajorAxisLength;
            peaks(i).minor_axis_length = peakStats(i).MinorAxisLength;
            peaks(i).eccentricity = peakStats(i).Eccentricity;
            peaks(i).orientation_deg = peakStats(i).Orientation;
            if peaks(i).major_axis_length > 0
                peaks(i).ellipticity = peaks(i).minor_axis_length / peaks(i).major_axis_length;
            else
                peaks(i).ellipticity = NaN;
            end
        end
    end
    analysisResults.peaks = peaks;
    
    %% --- Step 2: Border Measures ---
%     fprintf('Step 2: Calculating border measures...\n');
    cm_per_pixel_X = arenaSize_cm(1) / mapCols;
    cm_per_pixel_Y = arenaSize_cm(2) / mapRows;
    num_fields_proximal = 0;
    if numPeaks > 0
        for i = 1:numPeaks
            min_dist_cm = min([(peaks(i).centroid_xy(1)-1)*cm_per_pixel_X, (mapCols-peaks(i).centroid_xy(1))*cm_per_pixel_X, ...
                               (peaks(i).centroid_xy(2)-1)*cm_per_pixel_Y, (mapRows-peaks(i).centroid_xy(2))*cm_per_pixel_Y]);
            analysisResults.peaks(i).distance_to_border_cm = min_dist_cm;
            if min_dist_cm <= fieldProxThreshold_cm
                num_fields_proximal = num_fields_proximal + 1;
            end
        end
    end
    analysisResults.fieldProximity.threshold_cm = fieldProxThreshold_cm;
    analysisResults.fieldProximity.num_fields_proximal = num_fields_proximal;
    analysisResults.fieldProximity.total_fields = numPeaks;
    if numPeaks > 0
        analysisResults.fieldProximity.fieldProxScore = num_fields_proximal / numPeaks;
    else
        analysisResults.fieldProximity.fieldProxScore = 0;
    end
    
%% --- Step 3: Grid Pattern Analysis (only for 'Acorr' type) ---
    analysisResults.gridProperties = []; % Initialize as empty
    if strcmpi(analysisType, 'acorr')
%         fprintf('Step 3: Performing grid analysis for Acorr...\n');
        
        % --- REFINEMENT 1: Restrict peak selection to the central part of the map ---
        centralRegionFrac = 0.90; % Use central 80% to avoid border artifacts
        x_center_lims = [mapCols * (1-centralRegionFrac)/2, mapCols * (1-(1-centralRegionFrac)/2)];
        y_center_lims = [mapRows * (1-centralRegionFrac)/2, mapRows * (1-(1-centralRegionFrac)/2)];
        
        allPeaks_xy = cat(1, analysisResults.peaks.centroid_xy);
        central_mask = allPeaks_xy(:,1) > x_center_lims(1) & allPeaks_xy(:,1) < x_center_lims(2) & ...
                       allPeaks_xy(:,2) > y_center_lims(1) & allPeaks_xy(:,2) < y_center_lims(2);
        
        central_peaks_xy = allPeaks_xy(central_mask, :);
%         fprintf('Restricting grid analysis to %d peaks in the central %d%% of the map.\n', size(central_peaks_xy, 1), centralRegionFrac*100);
        % Minimum is 1 central + 4 surrounding peaks.
        if size(central_peaks_xy, 1) < 5
            warning('Found fewer than 5 peaks in the central region. Cannot perform grid analysis.');
        else
            % Identify central peak from the central region
            mapCenter = [mapCols/2, mapRows/2];
            distToCenter = vecnorm(central_peaks_xy - mapCenter, 2, 2);
            [~, centralPeakRelativeIdx] = min(distToCenter);
            centralPeak_xy = central_peaks_xy(centralPeakRelativeIdx, :);
            
            otherPeaks_xy = central_peaks_xy;
            otherPeaks_xy(centralPeakRelativeIdx, :) = [];
            
            distToCentralPeak = vecnorm(otherPeaks_xy - centralPeak_xy, 2, 2);
            [~, sortedIdx] = sort(distToCentralPeak, 'ascend');
            
            % --- MODIFICATION: Check for at least 4 peaks, but use up to 6 ---
            num_available_surrounding = numel(sortedIdx);
            if num_available_surrounding < 4
                warning('Not enough surrounding peaks for grid analysis. Need at least 4, found %d.', num_available_surrounding);
            else
                num_peaks_to_use = min(6, num_available_surrounding);
                if num_peaks_to_use < 6
%                     fprintf('INFO: Using %d surrounding peaks for grid analysis (fewer than 6).\n', num_peaks_to_use);
                end
                innerPeaks_xy = otherPeaks_xy(sortedIdx(1:num_peaks_to_use), :);
                
                % --- Ellipse Fitting ---
%                 fprintf('Fitting ellipse to inner %d peaks...\n', num_peaks_to_use);
                x = innerPeaks_xy(:, 1); y = innerPeaks_xy(:, 2);
                
                fit_successful = false;
                % Direct conic fitting is only stable with at least 5 points
                if num_peaks_to_use >= 5
                    D_matrix = [x.^2, x.*y, y.^2, x, y, ones(size(x))];
                    [~, ~, V] = svd(D_matrix, 'econ');
                    coeffs = V(:, end);
                    A = coeffs(1); B = coeffs(2); C = coeffs(3);
                    if (B^2 - 4*A*C < 0) % Check if it's an ellipse
                        D_c = coeffs(4); E_c = coeffs(5); F_c = coeffs(6);
                        xc = (2*C*D_c - B*E_c) / (B^2 - 4*A*C); yc = (2*A*E_c - B*D_c) / (B^2 - 4*A*C);
                        num = 2*(A*xc^2 + B*xc*yc + C*yc^2 - F_c); term1 = sqrt((A-C)^2 + B^2);
                        alpha = sqrt(abs(num / (A+C+term1))); beta = sqrt(abs(num / (A+C-term1)));
                        orientation_rad = 0.5 * atan2(B, A - C);
                        fit_successful = true;
                    end
                end
                if ~fit_successful
                    warning('Primary grid fit failed or not enough points (<5). Using robust covariance-based method.');
                    center_xy = mean(innerPeaks_xy, 1);
                    xc = center_xy(1); yc = center_xy(2);
                    if rank(cov(innerPeaks_xy)) < 2
                         warning('Cannot compute ellipse from co-linear points. Skipping grid analysis.');
                         analysisResults.gridProperties = []; % Ensure it remains empty
                         return; % Exit from the function
                    end
                    [eigenvectors, eigenvalues] = eig(cov(innerPeaks_xy - center_xy));
                    eigvals = diag(eigenvalues); [max_eig, max_idx] = max(eigvals);
                    alpha = 2 * sqrt(max_eig); beta = 2 * sqrt(eigvals(eigvals~=max_eig));
                    orientation_rad = atan2(eigenvectors(2, max_idx), eigenvectors(1, max_idx));
                end
                
                gridProps.innerPeaks_xy = innerPeaks_xy; % Using generic name now
                gridProps.ellipseFit.alpha = max(alpha, beta);
                gridProps.ellipseFit.beta = min(alpha, beta);
                gridProps.ellipseFit.ellipticity = min(alpha, beta) / max(alpha, beta);
                gridProps.ellipseFit.orientation_deg = orientation_rad * 180 / pi;
                gridProps.ellipseFit.center_xy = [xc, yc];
                
                % --- Grid Scale Calculation (made robust for 4-6 peaks) ---
%                 fprintf('Calculating grid scale based on 3-axis method...\n');
                vectors = innerPeaks_xy - centralPeak_xy;
                angles_rad = atan2(vectors(:,2), vectors(:,1));
                
                % Axis 1
                [~, axis1_idx] = min(min(abs(angles_rad), abs(pi - abs(angles_rad))));
                
                % Axes 2 & 3
                angle_axis1 = angles_rad(axis1_idx);
                angular_diffs = mod(angles_rad - angle_axis1 + pi, 2*pi) - pi;
                angular_diffs(axis1_idx) = NaN;
                
                positive_diffs = angular_diffs; positive_diffs(positive_diffs <= 1e-9) = NaN;
                [~, axis2_idx] = min(positive_diffs);
                
                negative_diffs = angular_diffs; negative_diffs(negative_diffs >= -1e-9) = NaN;
                [~, axis3_idx] = max(negative_diffs);
                
                % Robustly build axes list in case some are not found
                axes_indices = [axis1_idx];
                if ~isempty(axis2_idx); axes_indices = [axes_indices; axis2_idx]; end
                if ~isempty(axis3_idx); axes_indices = [axes_indices; axis3_idx]; end
                axes_indices = unique(axes_indices); % Ensure no duplicates
                
                axes_peaks_xy = innerPeaks_xy(axes_indices, :);
                
                distances_pixels = vecnorm(axes_peaks_xy - centralPeak_xy, 2, 2);
                grid_scale_pixels = mean(distances_pixels);
                
                cm_per_pixel_avg = mean(arenaSize_cm ./ [mapCols, mapRows]);
                grid_scale_cm = grid_scale_pixels * cm_per_pixel_avg;
                
                gridProps.gridScale.scale_cm = grid_scale_cm;
                gridProps.gridScale.scale_pixels = grid_scale_pixels;
                gridProps.gridScale.axes_peaks_xy = axes_peaks_xy;
                
                analysisResults.gridProperties = gridProps;
            end
        end
    end
%     fprintf('Analysis complete.\n');
   %% --- Step 4: Plotting ---
if plotFlag && numPeaks > 0
    % Check if a subplot handle was provided.
    % If not, create a new figure as before.
    if isempty(subplotHandle)
        fprintf('Generating plots...\n');
        figure('Name', 'Rate Map/Acorr Analysis Results', 'NumberTitle', 'off', 'Color', 'w');
        % --- Plot 1: Original Map (with Acorr overlay) ---
        ax1 = subplot(1, 3, 1);
        imagesc(rmap); axis image; colormap(ax1, 'jet'); colorbar;
        hold on;
        all_centroids = cat(1, analysisResults.peaks.centroid_xy);
        plot(ax1, all_centroids(:,1), all_centroids(:,2), 'k+', 'MarkerSize', 8, 'LineWidth', 1.5);
        if strcmpi(analysisType, 'acorr') && ~isempty(analysisResults.gridProperties)
            gp = analysisResults.gridProperties;
            plot(ax1, gp.innerPeaks_xy(:,1), gp.innerPeaks_xy(:,2), 'wo', 'MarkerSize', 8, 'LineWidth', 1.5);
            % Plot fitted ellipse
            t = linspace(0, 2*pi, 100);
            o_rad = gp.ellipseFit.orientation_deg * pi/180;
            x_e = gp.ellipseFit.center_xy(1) + gp.ellipseFit.alpha*cos(t)*cos(o_rad) - gp.ellipseFit.beta*sin(t)*sin(o_rad);
            y_e = gp.ellipseFit.center_xy(2) + gp.ellipseFit.alpha*cos(t)*sin(o_rad) + gp.ellipseFit.beta*sin(t)*cos(o_rad);
            plot(ax1, x_e, y_e, 'w-', 'LineWidth', 2);
            % Plot the 3 peaks used for grid scale
            plot(ax1, gp.gridScale.axes_peaks_xy(:,1), gp.gridScale.axes_peaks_xy(:,2), 'm*', 'MarkerSize', 10, 'LineWidth', 1.5);
            title(ax1, 'Acorr, Grid Fit & Scale');
            legend(ax1, {'All Centroids', 'Inner Peaks', 'Fitted Ellipse', 'Grid Scale Axes'}, 'TextColor', 'w', 'Location', 'southoutside', 'Color', [0.2 0.2 0.2]);
        else
            title(ax1, 'Original Map & Centroids');
        end
        hold off;
        % --- Plot 2 & 3 ---
        ax2 = subplot(1, 3, 2);
        imagesc(reconstructedMap); axis image; colormap(ax2, 'jet'); colorbar; title('Reconstructed Map');
        ax3 = subplot(1, 3, 3);
        labelMap = labelmatrix(cc); bg_color = [0 0 0.5]; peak_colors = lines(numPeaks);
        custom_cmap = [bg_color; peak_colors]; imagesc(labelMap); axis image; colormap(ax3, custom_cmap);
        title({'Detected Peak Regions', sprintf('(Threshold = %.2e)', objectThreshold)}); hold on;
        t = linspace(0, 2*pi, 100);
        for k = 1:numPeaks
            pk = analysisResults.peaks(k); xc = pk.centroid_xy(1); yc = pk.centroid_xy(2);
            a = pk.major_axis_length / 2; b = pk.minor_axis_length / 2;
            theta_rad = -pk.orientation_deg * pi / 180;
            x_ellipse = xc + a * cos(t) * cos(theta_rad) - b * sin(t) * sin(theta_rad);
            y_ellipse = yc + a * cos(t) * sin(theta_rad) + b * sin(t) * cos(theta_rad);
            plot(ax3, x_ellipse, y_ellipse, 'w-', 'LineWidth', 1.5);
            text(ax3, xc, yc, num2str(k), 'Color', 'k', 'FontSize', 10, 'FontWeight', 'bold');
        end
        hold off;
    else
        % If a subplot handle was provided, plot only the main map with overlays
        axes(subplotHandle); % Make the specified subplot the active one.
        imagesc(rmap); 
        axis image; 
        colormap(subplotHandle, 'jet');
        hold on;
        
        all_centroids = cat(1, analysisResults.peaks.centroid_xy);
        if ~isempty(all_centroids)
            plot(subplotHandle, all_centroids(:,1), all_centroids(:,2), 'k+', 'MarkerSize', 8, 'LineWidth', 1.5);
        end
        
        if strcmpi(analysisType, 'acorr') && ~isempty(analysisResults.gridProperties)
            gp = analysisResults.gridProperties;
            if ~isempty(gp.innerPeaks_xy)
                plot(subplotHandle, gp.innerPeaks_xy(:,1), gp.innerPeaks_xy(:,2), 'wo', 'MarkerSize', 8, 'LineWidth', 1.5);
            end
            
            % Plot fitted ellipse
            t = linspace(0, 2*pi, 100);
            o_rad = gp.ellipseFit.orientation_deg * pi/180;
            x_e = gp.ellipseFit.center_xy(1) + gp.ellipseFit.alpha*cos(t)*cos(o_rad) - gp.ellipseFit.beta*sin(t)*sin(o_rad);
            y_e = gp.ellipseFit.center_xy(2) + gp.ellipseFit.alpha*cos(t)*sin(o_rad) + gp.ellipseFit.beta*sin(t)*cos(o_rad);
            plot(subplotHandle, x_e, y_e, 'w-', 'LineWidth', 2);
        end
        hold off;
        
        % The 'title' is now handled by the calling script
        set(subplotHandle, 'XTickLabel', [], 'YTickLabel', []);
    end
end

% function analysisResults = analyzeRateMap(rmap, varargin)
% % Analyzes a rate map to detect peaks, check border proximity, and estimate ellipticity.
% % Includes enhanced plotting of fitted ellipses and a physical distance-based border score.
% %
% % Args:
% %   rmap (matrix): A 2D matrix representing the firing rate map.
% %
% % Optional Name-Value Pair Args:
% %   'Plot' (char): 'on' or 'off'. Default is 'off'.
% %   'PeakThreshold' (double): Minimum value in reconstructed map to be part of a peak. Default is 1e-6.
% %   'ArenaSizeCM' (double array): [width_cm, height_cm] of the arena. Default is [100 100].
% %   'FieldProxThresholdCM' (double): Distance threshold in cm for the 'fieldProxScore'. Default is 10.
% %
% % Returns:
% %   analysisResults (struct): A structure containing the analysis results.
% 
%     % --- Input Parser for optional arguments ---
%     p = inputParser;
%     addRequired(p, 'rmap', @ismatrix);
%     addParameter(p, 'Plot', 'off', @(x) ismember(lower(x), {'on', 'off'}));
%     addParameter(p, 'PeakThreshold', 1e-6, @(x) isnumeric(x) && isscalar(x) && x>=0);
%     addParameter(p, 'ArenaSizeCM', [100 100], @(x) isnumeric(x) && numel(x)==2);
%     addParameter(p, 'FieldProxThresholdCM', 10, @(x) isnumeric(x) && isscalar(x));
%     parse(p, rmap, varargin{:});
% 
%     % Get the value of the optional parameters
%     plotFlag = strcmpi(p.Results.Plot, 'on');
%     objectThreshold = p.Results.PeakThreshold;
%     arenaSize_cm = p.Results.ArenaSizeCM;
%     fieldProxThreshold_cm = p.Results.FieldProxThresholdCM;
%     
%     % --- Analysis Code ---
%     % ... (The core analysis from Step 1 and 3 remains the same) ...
%     % For brevity, the unchanged peak detection and shape analysis code is not repeated.
%     % Assume 'cc', 'numPeaks', and the initial 'analysisResults.peaks' struct are generated here as before.
%     
%     % --- This block represents the peak detection and property calculation from before ---
%     if ~isa(rmap, 'double')
%         rmap = double(rmap);
%     end
%     fprintf('Step 1: Detecting peaks...\n');
%     se = strel('disk', 1);
%     erodedMap = imerode(rmap, se);
%     reconstructedMap = imreconstruct(erodedMap, rmap);
%     analysisResults.reconstructedMap = reconstructedMap;
%     fprintf('Using a peak threshold of %.4f to define peak areas.\n', objectThreshold);
%     binaryObjectsMap = reconstructedMap > objectThreshold; 
%     cc = bwconncomp(binaryObjectsMap);
%     % We need 'Orientation' for plotting the ellipses later
%     peakStats = regionprops(cc, reconstructedMap, 'WeightedCentroid', 'Area', 'PixelList', ...
%                             'MajorAxisLength', 'MinorAxisLength', 'Eccentricity', 'Orientation');
%     numPeaks = cc.NumObjects;
%     fprintf('Found %d potential peak(s) after reconstruction and thresholding.\n', numPeaks);
%     peaks = struct(); % Initialize struct
%     if numPeaks > 0
%         centroids = cat(1, peakStats.WeightedCentroid);
%         for i = 1:numPeaks
%             peaks(i).id = i;
%             peaks(i).centroid_xy = centroids(i, :);
%             row_idx = round(centroids(i, 2)); col_idx = round(centroids(i, 1));
%             row_idx = max(1, min(row_idx, size(rmap, 1))); col_idx = max(1, min(col_idx, size(rmap, 2)));
%             peaks(i).value_at_centroid = rmap(row_idx, col_idx);
%             peaks(i).area = peakStats(i).Area;
%             peaks(i).pixel_list = peakStats(i).PixelList;
%             peaks(i).major_axis_length = peakStats(i).MajorAxisLength;
%             peaks(i).minor_axis_length = peakStats(i).MinorAxisLength;
%             peaks(i).eccentricity = peakStats(i).Eccentricity;
%             peaks(i).orientation_deg = peakStats(i).Orientation; % Angle in degrees
%             if peaks(i).major_axis_length > 0
%                 peaks(i).ellipticity = peaks(i).minor_axis_length / peaks(i).major_axis_length;
%             else
%                 peaks(i).ellipticity = NaN;
%             end
%         end
%     end
%     analysisResults.peaks = peaks;
%     % --- End of representative block ---
% 
% 
%     %% --- Border Measures ---
%     fprintf('Step 2: Calculating border measures...\n');
%     [mapRows, mapCols] = size(rmap);
% 
%     % --- Measure 1: Original Border Score (based on pixel margin) ---
%     borderMargin = 3; 
%     numBorderPeaks = 0;
%     if numPeaks > 0
%         % ... (Calculation for numBorderPeaks as before) ...
%     end
%     analysisResults.borderMarginScore.score = numBorderPeaks / numPeaks;
%     % ... (Store other related values) ...
% 
%     % --- Measure 2: New Proximity Score (based on cm) ---
%     cm_per_pixel_X = arenaSize_cm(1) / mapCols;
%     cm_per_pixel_Y = arenaSize_cm(2) / mapRows;
% 
%     num_fields_proximal = 0;
%     if numPeaks > 0
%         for i = 1:numPeaks
%             px = analysisResults.peaks(i).centroid_xy(1); % col
%             py = analysisResults.peaks(i).centroid_xy(2); % row
% 
%             % Distances to each border in pixels
%             dist_left_px = px - 1;
%             dist_right_px = mapCols - px;
%             dist_top_px = py - 1;
%             dist_bottom_px = mapRows - py;
%             
%             % Convert to cm
%             dist_left_cm = dist_left_px * cm_per_pixel_X;
%             dist_right_cm = dist_right_px * cm_per_pixel_X;
%             dist_top_cm = dist_top_px * cm_per_pixel_Y;
%             dist_bottom_cm = dist_bottom_px * cm_per_pixel_Y;
% 
%             % Find minimum distance to any border in cm
%             min_dist_cm = min([dist_left_cm, dist_right_cm, dist_top_cm, dist_bottom_cm]);
%             analysisResults.peaks(i).distance_to_border_cm = min_dist_cm;
% 
%             if min_dist_cm <= fieldProxThreshold_cm
%                 num_fields_proximal = num_fields_proximal + 1;
%             end
%         end
%     end
% 
%     % Store the results
%     analysisResults.fieldProximity.threshold_cm = fieldProxThreshold_cm;
%     analysisResults.fieldProximity.num_fields_proximal = num_fields_proximal;
%     analysisResults.fieldProximity.total_fields = numPeaks;
%     if numPeaks > 0
%         analysisResults.fieldProximity.fieldProxScore = num_fields_proximal / numPeaks;
%     else
%         analysisResults.fieldProximity.fieldProxScore = NaN;
%     end
%     fprintf('%d of %d fields are <= %.1f cm from the nearest border.\n', ...
%             num_fields_proximal, numPeaks, fieldProxThreshold_cm);
%             
%     fprintf('Analysis complete.\n');
% 
%   %% --- Optional Plotting Section (CORRECTED) ---
%     if plotFlag && numPeaks > 0
%         fprintf('Generating plots...\n');
%         
%         % First, correctly gather the N x 2 matrix of centroid coordinates for plotting
%         centroids_for_plotting = cat(1, analysisResults.peaks.centroid_xy);
% 
%         figure('Name', 'Rate Map Analysis Results', 'NumberTitle', 'off', 'Color', 'w');
%         
%         % --- Plot 1: Original Map with Detected Centroids (Now Corrected) ---
%         ax1 = subplot(1, 3, 1);
%         imagesc(rmap);
%         axis image;
%         colormap(ax1, 'jet');
%         colorbar;
%         title({'Original Map & Centroids'});
%         hold on;
%         
%         % CORRECTED PLOT COMMAND:
%         % Plot the first column of centroids (X) vs. the second column (Y)
%         plot(ax1, centroids_for_plotting(:,1), centroids_for_plotting(:,2), 'k+', 'MarkerSize', 10, 'LineWidth', 2);
%         
%         hold off;
% 
%         % --- Plot 2: Reconstructed Map ---
%         ax2 = subplot(1, 3, 2);
%         imagesc(reconstructedMap);
%         axis image;
%         colormap(ax2, 'jet');
%         colorbar;
%         title('Reconstructed Map');
%         
%         % --- Plot 3: Detected Peak Regions with Ellipse Overlay (No changes here) ---
%         ax3 = subplot(1, 3, 3);
%         labelMap = labelmatrix(cc);
%         bg_color = [0 0 0.5];
%         peak_colors = lines(numPeaks);
%         custom_cmap = [bg_color; peak_colors];
%         imagesc(labelMap);
%         axis image;
%         colormap(ax3, custom_cmap);
%         title({'Detected Peak Regions', sprintf('(Threshold = %.2f)', objectThreshold)});
%         hold on;
% 
%         t = linspace(0, 2*pi, 100);
%         for k = 1:numPeaks
%             pk = analysisResults.peaks(k);
%             xc = pk.centroid_xy(1);
%             yc = pk.centroid_xy(2);
%             a = pk.major_axis_length / 2;
%             b = pk.minor_axis_length / 2;
%             theta_rad = -pk.orientation_deg * pi / 180;
% 
%             x_ellipse = xc + a * cos(t) * cos(theta_rad) - b * sin(t) * sin(theta_rad);
%             y_ellipse = yc + a * cos(t) * sin(theta_rad) + b * sin(t) * cos(theta_rad);
%             plot(ax3, x_ellipse, y_ellipse, 'w-', 'LineWidth', 1.5);
% 
%             x_major_1 = xc + a * cos(theta_rad); y_major_1 = yc + a * sin(theta_rad);
%             x_major_2 = xc - a * cos(theta_rad); y_major_2 = yc - a * sin(theta_rad);
%             plot(ax3, [x_major_1, x_major_2], [y_major_1, y_major_2], 'w-', 'LineWidth', 1);
% 
%             x_minor_1 = xc + b * cos(theta_rad + pi/2); y_minor_1 = yc + b * sin(theta_rad + pi/2);
%             x_minor_2 = xc - b * cos(theta_rad + pi/2); y_minor_2 = yc - b * sin(theta_rad + pi/2);
%             plot(ax3, [x_minor_1, x_minor_2], [y_minor_1, y_minor_2], 'w-', 'LineWidth', 1);
% 
%             text(ax3, xc, yc, num2str(k), 'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
%         end
%         hold off;
%     elseif plotFlag
%         fprintf('Plotting skipped as no peaks were detected.\n');
%     end
% end 


