%% --- HELPER FUNCTION (from previous response, unchanged) ---
function outputProperties = processUnitList(unitList, params)
    % This helper function processes a list of units, avoiding code duplication.
    numUnits = numel(unitList);
    outputProperties.fieldProxScores = NaN(numUnits, 1);
    
    for i = 1:numUnits
        map = unitList(i).rmap;
        results_rmap = analyzeRateMap(map, params.rateMap{:});
        if isfield(results_rmap, 'fieldProximity') && isfield(results_rmap.fieldProximity, 'fieldProxScore')
            outputProperties.fieldProxScores(i) = results_rmap.fieldProximity.fieldProxScore;
        end
    end
    % Clean up by removing NaNs from units where analysis was not possible
    outputProperties.fieldProxScores(isnan(outputProperties.fieldProxScores)) = [];
end
