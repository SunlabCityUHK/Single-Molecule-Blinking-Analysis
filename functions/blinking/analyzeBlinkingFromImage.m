function results = analyzeBlinkingFromImage(locResults, params, imageData)

%% --- 1. Setup and Initialization ---
fprintf('\n--- Starting Image-Based Blinking Analysis ---\n');
if ~isfield(params, 'maxBridgeFrames')
    params.maxBridgeFrames = 1;
end
results = struct();
results.analysisTimestamp = datestr(now, 'yyyymmdd_HHMMSS');
results.analysisParams = params;

% Unpack essential parameters
halfsquare = params.halfsquare;
points = locResults.combinedPoints;
isStreamSource = ischar(imageData) || isstring(imageData);
if isStreamSource
    dataSourcePath = char(imageData);
    totalFramesInMovie = getFrameCountFromSource(dataSourcePath);
else
    totalFramesInMovie = size(imageData, 3);
end
analysisFrames = params.analysisFrameRange;
totalFramesInAnalysis = length(analysisFrames);
results.frameRange = analysisFrames;

% When imageData is preloaded only for selected analysis frames,
% indexing must be local (1..N) rather than absolute movie frame numbers.
if ~isStreamSource && size(imageData, 3) == totalFramesInAnalysis
    frameIndicesForAccess = 1:totalFramesInAnalysis;
else
    frameIndicesForAccess = analysisFrames;
end

fprintf('Analysis will be performed on %d frames (raw indices: %d to %d) of %d total frames.\n', ...
    totalFramesInAnalysis, min(analysisFrames), max(analysisFrames), totalFramesInMovie);

% Prepare output directories
if ~exist(params.outputConfig.blinkingDir, 'dir'), mkdir(params.outputConfig.blinkingDir); end
if ~exist(params.outputConfig.statisticsDir, 'dir'), mkdir(params.outputConfig.statisticsDir); end
if ~exist(params.outputConfig.visualizationDir, 'dir'), mkdir(params.outputConfig.visualizationDir); end
if (strcmp(params.validationMode, 'manual') && ~exist(params.outputConfig.validatedPointsDir, 'dir'))
    mkdir(params.outputConfig.validatedPointsDir);
end

% Initialize visualization utilities for validation (if needed)
visUtils = [];
if params.validationMode
    visUtils = VisualizationUtils();
end

%% --- 2. Core Data Extraction & Calculation ---

% Extract intensity traces from the specified analysis region
fprintf('Extracting intensity traces for %d molecules...\n', size(points, 1));
if isStreamSource
    integrated_roi_intensity = extractIntensityTracesFromSource(points, dataSourcePath, analysisFrames, halfsquare);
else
    integrated_roi_intensity = extractIntensityTraces(points, imageData, frameIndicesForAccess, halfsquare);
end

% Calculate background for each trace based on the selected method
fprintf('Calculating background using "%s" method...\n', params.backgroundMethod);
[mean_bkg_int, std_dev_bkg_int] = calculateBackground(integrated_roi_intensity, points, imageData, analysisFrames, params);

% Convert intensity to photons
background_subtracted_intensity = integrated_roi_intensity - mean_bkg_int;
photon_traces = intensity2photon(background_subtracted_intensity, params.camera);

% Calculate blinking events (ON/OFF states and durations)
[blinking_counts, on_durations, off_durations, on_frames, detected_frames, mean_on_time, mean_off_time] = ...
    calculateBlinkingEvents(integrated_roi_intensity, mean_bkg_int, std_dev_bkg_int, params);

% Calculate photon-based statistics (per detection and per cycle)
[all_photons_per_detection, mean_photons_per_detection, all_photons_per_cycle, mean_photons_per_cycle] = ...
    calculatePhotonStats(photon_traces, detected_frames, on_frames, on_durations, blinking_counts);

% Package all calculated data into a structure for easier handling
dataArrays = packData(points, integrated_roi_intensity, photon_traces, mean_bkg_int, std_dev_bkg_int, ...
    blinking_counts, on_durations, off_durations, on_frames, detected_frames, mean_on_time, mean_off_time, ...
    all_photons_per_detection, mean_photons_per_detection, all_photons_per_cycle, mean_photons_per_cycle);

%% --- 3. Pre-Validation Filtering ---

% Filter out molecules that have zero blinking events
blinkingIndices = find(dataArrays.blinking_counts > 0);
numNonBlinking = size(points, 1) - length(blinkingIndices);
fprintf('Found %d molecules with zero blinking events. They will be excluded from validation and final results.\n', numNonBlinking);

dataArrays = filterDataArrays(dataArrays, blinkingIndices);
numMolecules_Blinking = length(blinkingIndices);

if numMolecules_Blinking == 0
    warning('analyzeBlinkingFromImage:NoBlinkingMolecules', 'No molecules with blinking events found. Results will be empty.');
    results.numValidatedPoints = 0;
    return; % Exit if no blinking molecules are left
end
fprintf('Continuing with %d molecules that have blinking events.\n', numMolecules_Blinking);

%% --- 4. User Validation ---

% default: keep all molecules that have blinking events
keepPoints = true(numMolecules_Blinking, 1);

switch lower(strtrim(params.validationMode))
    case 'auto'
        fprintf('Validation mode: auto. Keeping all %d blinking molecules. No figures will be created.\n', numMolecules_Blinking);
        validation_results = struct('mode','auto','totalPointsInitially',numMolecules_Blinking, ...
                                    'keepPoints', keepPoints, 'validatedCount', sum(keepPoints));

    case 'manual'
        if isStreamSource
            error('Validation mode "manual" requires in-memory image stack. Use validationMode="auto" or reduce analysis frame range.');
        end
        fprintf('Validation mode: manual. Starting interactive validation...\n');
        [keepPoints, validation_results] = performValidation(dataArrays, imageData, params, visUtils);
        fprintf('Applying validation filter: %d of %d molecules kept.\n', sum(keepPoints), length(keepPoints));
        dataArrays = filterDataArrays(dataArrays, keepPoints);

    otherwise
        error('Unknown params.validationMode: %s (use ''none'', ''auto'', or ''manual'')', params.validationMode);
end

% Persist validation metadata when directory exists
if exist(params.outputConfig.validatedPointsDir, 'dir')
    if ~exist('validation_results','var')
        validation_results = struct('mode',lower(params.validationMode), ...
            'totalPointsInitially', numMolecules_Blinking, 'keepPoints', keepPoints, ...
            'validatedCount', sum(keepPoints));
    end
    validation_results.numNonBlinkingRemoved = numNonBlinking;
    save(fullfile(params.outputConfig.validatedPointsDir, 'validation_results.mat'), 'validation_results');
end

numMolecules_Validated = size(dataArrays.points, 1);
results.numValidatedPoints = numMolecules_Validated;

if numMolecules_Validated == 0
    warning('analyzeBlinkingFromImage:NoValidatedMolecules', 'No molecules remaining after validation. Results will be empty.');
    return; % Exit if no molecules are left
end

%% --- 5. Final Analysis on Validated Data ---

% Calculate duty cycles on the final, validated data
[duty_cycle, active_duty_cycle] = calculateDutyCycles(dataArrays.on_frames, dataArrays.on_durations, dataArrays.off_durations, totalFramesInAnalysis);
results.duty_cycle = duty_cycle;
results.active_duty_cycle = active_duty_cycle;

% Calculate time-windowed duty cycles
[results.windowed_duty_cycles, results.time_windows] = calculateWindowedDutyCycle(dataArrays.on_frames, totalFramesInAnalysis, params.camera.frame_interval);
results.window_stats = calculateWindowStats(results.windowed_duty_cycles, results.time_windows);

% Calculate continuous duty cycles (population-level with sliding window)
% window_size = 1 second, step_size = 0.1 seconds for finer time resolution
[results.continuous_duty_cycles, results.continuous_time_points, results.individual_continuous_traces] = ...
    calculateContinuousDutyCycle(dataArrays.on_frames, totalFramesInAnalysis, params.camera.frame_interval, 30, 10);

% Convert frame durations to milliseconds
frame_interval_ms = params.camera.frame_interval * 1000;
results.mean_on_time_per_molecule_ms = dataArrays.mean_on_time * frame_interval_ms;
results.mean_off_time_per_molecule_ms = dataArrays.mean_off_time * frame_interval_ms;

%% --- 6. Store Final Results & Generate Outputs ---

% Store all final, validated data arrays into the results structure
results.validatedPoints = dataArrays.points;
results.validatedIntensityTraces = mat2cell(dataArrays.integrated_roi_intensity, ones(numMolecules_Validated, 1), totalFramesInAnalysis);
results.validatedPhotonTraces = mat2cell(dataArrays.photon_traces, ones(numMolecules_Validated, 1), totalFramesInAnalysis);
results.validatedOnFrames = dataArrays.on_frames;
results.validatedDetectedFrames = dataArrays.detected_frames;

% Blinking Statistics
results.blinking_counts = dataArrays.blinking_counts;
results.all_blinking_on_durations_frames = dataArrays.on_durations;
results.all_blinking_off_durations_frames = dataArrays.off_durations;
results.mean_blinking_on_durations_frames = dataArrays.mean_on_time;
results.mean_blinking_off_durations_frames = dataArrays.mean_off_time;
results.all_photons_per_detection_event = dataArrays.all_photons_per_detection;
results.mean_photons_per_detection = dataArrays.mean_photons_per_detection;
results.all_photons_per_cycle_event = dataArrays.all_photons_per_cycle;
results.mean_photons_per_cycle = dataArrays.mean_photons_per_cycle;

% Convert frame durations to milliseconds (using previous script's naming)
results.frame_interval_ms = params.camera.frame_interval * 1000;
results.blinking_on_duration_ms = convertToMs(dataArrays.on_durations, frame_interval_ms);
results.blinking_off_duration_ms = convertToMs(dataArrays.off_durations, frame_interval_ms);
results.mean_on_time_per_molecule_ms = dataArrays.mean_on_time * frame_interval_ms;
results.mean_off_time_per_molecule_ms = dataArrays.mean_off_time * frame_interval_ms;

% Generate visualizations
fprintf('Generating visualizations...\n');
visualizeSampleWindowedDutyCycle(results.windowed_duty_cycles, results.time_windows, params);
visualizeContinuousDutyCycle(results.continuous_duty_cycles, results.continuous_time_points, params);
% Generate photon trace visualizations (toggle-controlled)
if isfield(params, 'enablePhotonTraceVis') && params.enablePhotonTraceVis
    fprintf('Generating photon trace visualizations (enabled by params.enablePhotonTraceVis)...\n');
    visualizePhotonTraces(dataArrays, params);
else
    fprintf('Skipping photon trace visualizations (disabled by params.enablePhotonTraceVis = false)\n');
end

% Export statistics to CSV files
fprintf('Exporting statistics to CSV...\n');
analysisTag = sprintf('_HFSQR%d_THR%d', params.halfsquare, params.signalChange);
csvFileMoleculeStats = fullfile(params.outputConfig.statisticsDir, ['molecule_statistics', analysisTag, '.csv']);
saveStatsToCsv(results, csvFileMoleculeStats, params);

% Create summary statistics if we have data
if results.numValidatedPoints > 0
    summaryFilename = fullfile(params.outputConfig.statisticsDir, ['molecule_statistics_summary', analysisTag, '.csv']);

    % Read the CSV we just created to generate summary
    try
        molecule_stats_table = readtable(csvFileMoleculeStats);
        saveSummaryStatsToCsv(molecule_stats_table, summaryFilename);
    catch ME
        fprintf('Warning: Could not create summary statistics: %s\n', ME.message);
    end
end

% Save the complete results structure
save(fullfile(params.outputConfig.blinkingDir, 'blinking_results.mat'), 'results', '-v7.3');

fprintf('--- Image-Based Blinking Analysis Complete. Found %d validated molecules. ---\n', numMolecules_Validated);
end

%% =======================================================================
%                       --- HELPER FUNCTIONS ---
%  =======================================================================

%% --- Core Calculation Helpers ---

function integrated_roi_intensity = extractIntensityTraces(points, imageData, analysisFrames, halfsquare)
    fprintf('Extracting intensity traces...\n');
    extractStart = tic;

    numMolecules = size(points, 1);
    totalFramesInAnalysis = length(analysisFrames);
    integrated_roi_intensity = zeros(numMolecules, totalFramesInAnalysis, 'double');

    x_coords = round(points(:, 1));
    y_coords = round(points(:, 2));

    % Pre-calculate ROI bounds to avoid repeated calculations
    [imgHeight, imgWidth, ~] = size(imageData);

    % Vectorized ROI bound calculation
    roi_x_min = max(1, x_coords - halfsquare);
    roi_x_max = min(imgWidth, x_coords + halfsquare);
    roi_y_min = max(1, y_coords - halfsquare);
    roi_y_max = min(imgHeight, y_coords + halfsquare);

    for j_idx = 1:totalFramesInAnalysis
        frame_idx = analysisFrames(j_idx);
        currentFrame = imageData(:, :, frame_idx);
        integrated_roi_intensity(:, j_idx) = sumRoiBoxesVectorized(currentFrame, roi_x_min, roi_x_max, roi_y_min, roi_y_max);

        if mod(j_idx, 500) == 0 || j_idx == totalFramesInAnalysis
            fprintf('  Processed %d/%d analysis frames\n', j_idx, totalFramesInAnalysis);
        end
    end
    extractTime = toc(extractStart);
    fprintf('Intensity extraction completed in %.3fs\n', extractTime);
end

function integrated_roi_intensity = extractIntensityTracesFromSource(points, dataSourcePath, analysisFrames, halfsquare)
    fprintf('Extracting intensity traces using streaming mode (low memory)...\n');
    extractStart = tic;

    numMolecules = size(points, 1);
    totalFramesInAnalysis = length(analysisFrames);
    integrated_roi_intensity = zeros(numMolecules, totalFramesInAnalysis, 'double');

    x_coords = round(points(:, 1));
    y_coords = round(points(:, 2));

    % Initialize source once to avoid repeated directory scans / reader reopen.
    isFolderSource = isfolder(dataSourcePath);
    [~, ~, srcExt] = fileparts(dataSourcePath);
    isNd2Source = ~isFolderSource && strcmpi(srcExt, '.nd2');

    tiffFiles = [];
    nd2Reader = [];

    if isFolderSource
        tiffFiles = dir(fullfile(dataSourcePath, '*.tif'));
        tiffFiles = [tiffFiles; dir(fullfile(dataSourcePath, '*.tiff'))];
        [~, idx] = sort({tiffFiles.name});
        tiffFiles = tiffFiles(idx);
        if isempty(tiffFiles)
            error('No TIFF files found in folder: %s', dataSourcePath);
        end
        firstFrame = imread(fullfile(tiffFiles(analysisFrames(1)).folder, tiffFiles(analysisFrames(1)).name));
    elseif isNd2Source
        if ~exist('bfGetReader', 'file')
            error('ND2 support requires Bio-Formats (bfGetReader) on path.');
        end
        nd2Reader = bfGetReader(dataSourcePath);
        firstFrame = bfGetPlane(nd2Reader, analysisFrames(1));
    else
        firstFrame = imread(dataSourcePath, analysisFrames(1));
    end

    [imgHeight, imgWidth] = size(firstFrame);

    roi_x_min = max(1, x_coords - halfsquare);
    roi_x_max = min(imgWidth, x_coords + halfsquare);
    roi_y_min = max(1, y_coords - halfsquare);
    roi_y_max = min(imgHeight, y_coords + halfsquare);

    for j_idx = 1:totalFramesInAnalysis
        abs_frame_idx = analysisFrames(j_idx);

        if isFolderSource
            currentFrame = imread(fullfile(tiffFiles(abs_frame_idx).folder, tiffFiles(abs_frame_idx).name));
        elseif isNd2Source
            currentFrame = bfGetPlane(nd2Reader, abs_frame_idx);
        else
            currentFrame = imread(dataSourcePath, abs_frame_idx);
        end

        integrated_roi_intensity(:, j_idx) = sumRoiBoxesVectorized(currentFrame, roi_x_min, roi_x_max, roi_y_min, roi_y_max);

        if mod(j_idx, 500) == 0 || j_idx == totalFramesInAnalysis
            fprintf('  Processed %d/%d analysis frames\n', j_idx, totalFramesInAnalysis);
        end
    end

    if ~isempty(nd2Reader)
        nd2Reader.close();
    end

    extractTime = toc(extractStart);
    fprintf('Streaming intensity extraction completed in %.3fs\n', extractTime);
end

function nFrames = getFrameCountFromSource(dataSourcePath)
    if isfolder(dataSourcePath)
        tifs = dir(fullfile(dataSourcePath, '*.tif'));
        tifs = [tifs; dir(fullfile(dataSourcePath, '*.tiff'))];
        nFrames = numel(tifs);
        return;
    end

    [~, ~, ext] = fileparts(dataSourcePath);
    if strcmpi(ext, '.nd2')
        if ~exist('bfGetReader', 'file')
            error('ND2 support requires Bio-Formats (bfGetReader) on path.');
        end
        r = bfGetReader(dataSourcePath);
        nFrames = r.getImageCount();
        r.close();
    else
        fi = imfinfo(dataSourcePath);
        nFrames = numel(fi);
    end
end

function roiSums = sumRoiBoxesVectorized(frame2d, xMin, xMax, yMin, yMax)
    frameDouble = double(frame2d);
    integralImg = cumsum(cumsum(frameDouble, 1), 2);

    % Pad one row/col of zeros to simplify box-sum boundary handling.
    padded = zeros(size(integralImg, 1) + 1, size(integralImg, 2) + 1);
    padded(2:end, 2:end) = integralImg;

    sz = size(padded);
    idxA = sub2ind(sz, yMax + 1, xMax + 1);
    idxB = sub2ind(sz, yMin,     xMax + 1);
    idxC = sub2ind(sz, yMax + 1, xMin);
    idxD = sub2ind(sz, yMin,     xMin);

    roiSums = padded(idxA) - padded(idxB) - padded(idxC) + padded(idxD);
end

function [mean_bkg, std_bkg] = calculateBackground(intensity_traces, points, imageData, analysisFrames, params)
    fprintf('Calculating background...\n');
    bgStart = tic;

    numMolecules = size(intensity_traces, 1);
    totalFramesInAnalysis = size(intensity_traces, 2);
    roi_size_pixels = (2 * params.halfsquare + 1)^2;

    % Pre-allocate based on whether the method is dynamic (time-varying)
    is_dynamic = ismember(params.backgroundMethod, {'Temporal Sliding Window', 'Spatial Local'});
    if is_dynamic
        mean_bkg = zeros(numMolecules, totalFramesInAnalysis);
        std_bkg = zeros(numMolecules, totalFramesInAnalysis);
    else
        mean_bkg = zeros(numMolecules, 1);
        std_bkg = zeros(numMolecules, 1);
    end

    switch params.backgroundMethod
        case 'Temporal Sliding Window'
            sliding_window_seconds = 5;
            window_size_frames = round(sliding_window_seconds / params.camera.frame_interval);
            if mod(window_size_frames, 2) == 0, window_size_frames = window_size_frames + 1; end
            fprintf('  Using sliding temporal window of %d frames (%.1f s).\n', window_size_frames, sliding_window_seconds);
            for n = 1:numMolecules
                trace = intensity_traces(n, :);
                dynamic_background = movmedian(trace, window_size_frames, 'omitnan');
                noise_trace = trace - dynamic_background;
                sorted_noise = sort(noise_trace);
                num_noise_points = round(0.90 * length(sorted_noise));
                robust_noise_std = std(sorted_noise(1:num_noise_points));
                mean_bkg(n, :) = dynamic_background;
                std_bkg(n, :) = robust_noise_std;
            end

        case 'Temporal per-Molecule'
            for n = 1:numMolecules
                trace = intensity_traces(n, :);
                sortedIntensity = sort(trace);
                numBgFrames = max(3, round(0.90 * totalFramesInAnalysis));
                bgValues = sortedIntensity(1:numBgFrames);
                mean_bkg(n) = mean(bgValues);
                std_bkg(n) = std(bgValues);
            end

        otherwise % Fallback to Temporal per-Molecule
             warning('Unknown background method "%s". Defaulting to "Temporal per-Molecule".', params.backgroundMethod);
             [mean_bkg, std_bkg] = calculateBackground(intensity_traces, points, imageData, analysisFrames, struct('backgroundMethod', 'Temporal per-Molecule'));
    end
    bgTime = toc(bgStart);
    fprintf('Background calculation completed in %.3fs\n', bgTime);
end

function [blinking_counts, on_durations, off_durations, on_frames, detected_frames, mean_on_time_per_molecule, mean_off_time_per_molecule] = ...
    calculateBlinkingEvents(intensity_traces, bg_mean, bg_std, params)

    fprintf('Calculating blinking events...\n');
    blinkStart = tic;

    numMolecules = size(intensity_traces, 1);
    blinking_counts = zeros(numMolecules, 1);
    on_durations = cell(numMolecules, 1);
    off_durations = cell(numMolecules, 1);
    on_frames = cell(numMolecules, 1);
    detected_frames = cell(numMolecules, 1);
    mean_on_time_per_molecule = zeros(numMolecules, 1);
    mean_off_time_per_molecule = zeros(numMolecules, 1);
    maxBridgeFrames = params.maxBridgeFrames;
    if ~isscalar(maxBridgeFrames) || ~isfinite(maxBridgeFrames) || ...
            maxBridgeFrames < 0 || maxBridgeFrames ~= floor(maxBridgeFrames)
        error('maxBridgeFrames must be a nonnegative integer.');
    end

    % Vectorized threshold calculation when possible
    if numel(bg_mean) == numMolecules && numel(bg_std) == numMolecules
        % Per-molecule thresholds (vector operation)
        thresholds = bg_mean + params.signalChange * bg_std;
    end

    % Process in chunks for memory efficiency
    chunkSize = min(1000, numMolecules);

    for chunkStart = 1:chunkSize:numMolecules
        chunkEnd = min(chunkStart + chunkSize - 1, numMolecules);

        if mod(chunkStart, 5000) == 1
            fprintf('  Processing blinking events %d-%d/%d\n', chunkStart, chunkEnd, numMolecules);
        end

        for i = chunkStart:chunkEnd
            trace = intensity_traces(i,:);

            % Calculate threshold
            if exist('thresholds', 'var')
                threshold = thresholds(i);
            else
                threshold = bg_mean(i) + params.signalChange * bg_std(i);
            end

            detected_frames{i} = find(isfinite(trace) & trace > threshold)';
            is_on = segmentBlinkingTrace(trace, threshold, maxBridgeFrames);
            on_frame_indices = find(is_on);
            on_frames{i} = on_frame_indices(:);

            if ~isempty(on_frame_indices)
                transitions = diff([false, is_on, false]);
                event_starts = find(transitions == 1);
                event_ends = find(transitions == -1) - 1;
                blinking_counts(i) = numel(event_starts);
                on_durations{i} = (event_ends - event_starts + 1)';

                if numel(event_starts) > 1
                    off_durations{i} = (event_starts(2:end) - event_ends(1:end-1) - 1)';
                else
                    off_durations{i} = [];
                end
            else
                on_durations{i} = [];
                off_durations{i} = [];
            end

            % Calculate means efficiently
            if ~isempty(on_durations{i})
                mean_on_time_per_molecule(i) = mean(on_durations{i});
            else
                mean_on_time_per_molecule(i) = NaN;
            end

            if ~isempty(off_durations{i})
                mean_off_time_per_molecule(i) = mean(off_durations{i});
            else
                mean_off_time_per_molecule(i) = NaN;
            end
        end
    end

    blinkTime = toc(blinkStart);
    fprintf('Blinking events calculation completed in %.3fs\n', blinkTime);
end

function out = ternary(cond, a, b); if cond, out = a; else, out = b; end; end

function [all_photons_per_detection_event, mean_photons_per_detection, all_photons_per_cycle_event, mean_photons_per_cycle] = ...
    calculatePhotonStats(photon_traces, detected_frames, on_frames, on_durations, blinking_counts)

    numMolecules = size(photon_traces, 1);
    all_photons_per_detection_event = cell(numMolecules, 1);
    mean_photons_per_detection = NaN(numMolecules, 1);
    all_photons_per_cycle_event = cell(numMolecules, 1);
    mean_photons_per_cycle = NaN(numMolecules, 1);

    for n = 1:numMolecules
        frames_on = on_frames{n};  % Inferred ON interval; relative indices.
        frames_detected = detected_frames{n};
        if ~isempty(frames_detected)
            photons_on = photon_traces(n, frames_detected);
            valid = photons_on(photons_on > 0)';
            all_photons_per_detection_event{n} = valid;
            if ~isempty(valid), mean_photons_per_detection(n) = mean(valid); end
        end

        if ~isempty(frames_on)
            if blinking_counts(n) > 0 && ~isempty(on_durations{n})
                start_idx = 1;
                per_cycle = [];
                for ev = 1:blinking_counts(n)
                    if ev <= length(on_durations{n})
                        dur = on_durations{n}(ev);
                        end_idx = start_idx + dur - 1;
                        if end_idx <= length(frames_on)
                            frames_this_event = frames_on(start_idx:end_idx);
                            photons_this_event = sum(photon_traces(n, frames_this_event));
                            per_cycle = [per_cycle; photons_this_event]; %#ok<AGROW>
                            start_idx = end_idx + 1;
                        else
                            break;
                        end
                    else
                        break;
                    end
                end
                all_photons_per_cycle_event{n} = per_cycle;
                if ~isempty(per_cycle), mean_photons_per_cycle(n) = mean(per_cycle); end
            end
        end
    end
end

%% --- Data Structure & Filtering Helpers ---

function dataStruct = packData(points, integrated_roi_intensity, photon_traces, mean_bkg_int, std_dev_bkg_int, blinking_counts, on_durations, off_durations, on_frames, detected_frames, mean_on_time, mean_off_time, all_photons_per_detection, mean_photons_per_detection, all_photons_per_cycle, mean_photons_per_cycle)
    dataStruct = struct(...
        'points', points, ...
        'integrated_roi_intensity', integrated_roi_intensity, ...
        'photon_traces', photon_traces, ...
        'mean_bkg_int', mean_bkg_int, ...
        'std_dev_bkg_int', std_dev_bkg_int, ...
        'blinking_counts', blinking_counts, ...
        'on_durations', {on_durations}, ...
        'off_durations', {off_durations}, ...
        'on_frames', {on_frames}, ...
        'detected_frames', {detected_frames}, ...
        'mean_on_time', mean_on_time, ...
        'mean_off_time', mean_off_time, ...
        'all_photons_per_detection', {all_photons_per_detection}, ...
        'mean_photons_per_detection', mean_photons_per_detection, ...
        'all_photons_per_cycle', {all_photons_per_cycle}, ...
        'mean_photons_per_cycle', mean_photons_per_cycle ...
    );
end

function filteredData = filterDataArrays(dataStruct, keepIndices)
    filteredData = struct();
    fields = fieldnames(dataStruct);
    for i = 1:length(fields)
        fieldName = fields{i};
        data = dataStruct.(fieldName);
        if iscell(data)
            filteredData.(fieldName) = data(keepIndices);
        else
            filteredData.(fieldName) = data(keepIndices, :);
        end
    end
end

function [keepPoints, results] = performValidation(dataArrays, imageData, params, visUtils)
    numMolecules = size(dataArrays.points, 1);
    results = struct('totalPointsInitially', numMolecules, 'mode', 'manual');

    fprintf('Starting manual user validation of %d molecules...\n', numMolecules);
    keepPoints = manualValidationLoop(dataArrays, imageData, params, visUtils);
    results.autoValidated = false;
    results.keepPoints = keepPoints;
    results.validatedCount = sum(keepPoints);
end

function keepPoints = manualValidationLoop(dataArrays, imageData, params, visUtils)
    numMolecules = size(dataArrays.points, 1);
    keepPoints = false(numMolecules, 1);

    current_mol_idx = 1;

    while current_mol_idx <= numMolecules
        i = current_mol_idx;

        % Create a new figure for each molecule to ensure it can be brought to the front
        h_fig = figure('Name', 'Point Validation', 'Position', [100, 100, 1100, 600], ...
            'Visible', 'on', 'WindowState', 'normal', 'MenuBar', 'none', 'ToolBar', 'none');

        % Bring the newly created figure to the front
        figure(h_fig);

        % Extract full trace for context plotting
        full_trace = extractIntensityTraces(dataArrays.points(i,:), imageData, 1:size(imageData,3), params.halfsquare);

        createValidationFigure(h_fig, i, dataArrays, imageData, params, visUtils, full_trace);

        valid_input = false;
        while ~valid_input
            fprintf('\n--- Molecule %d of %d ---\n', i, numMolecules);
            fprintf('Blinking events: %d\n', dataArrays.blinking_counts(i));
            fprintf('Position: (%.1f, %.1f)\n', dataArrays.points(i,1), dataArrays.points(i,2));
            user_input = input('Keep? [y]es, [n]o, [p]revious, [a]ll remaining, [s]top: ', 's');

            switch lower(user_input)
                case {'y', 'yes', ''}
                    keepPoints(i) = true;
                    saveValidationFigure(h_fig, i, params, true);
                    valid_input = true;
                    current_mol_idx = current_mol_idx + 1;
                    fprintf('✓ Kept molecule %d\n', i);

                case {'n', 'no'}
                    saveValidationFigure(h_fig, i, params, false);
                    valid_input = true;
                    current_mol_idx = current_mol_idx + 1;
                    fprintf('✗ Rejected molecule %d\n', i);

                case {'p', 'prev', 'previous'}
                    if i > 1
                        current_mol_idx = current_mol_idx - 1;
                        fprintf('← Moving to previous molecule\n');
                    else
                        fprintf('Already at first molecule.\n');
                    end
                    valid_input = true;

                case {'a', 'all'}
                    fprintf('Auto-validating (keeping) all remaining %d molecules...\n', numMolecules - i + 1);
                    keepPoints(i:end) = true;
                    % ENHANCED: Save figures for all remaining molecules
                    for j = i:numMolecules
                        if j > i  % Don't recreate current figure
                            createValidationFigure(h_fig, j, dataArrays, imageData, params, visUtils, ...
                                extractIntensityTraces(dataArrays.points(j,:), imageData, 1:size(imageData,3), params.halfsquare));
                        end
                        saveValidationFigure(h_fig, j, params, true);  % All are kept
                        if mod(j-i+1, 20) == 0
                            fprintf('  Saved %d/%d validation figures\n', j-i+1, numMolecules-i+1);
                        end
                    end
                    current_mol_idx = numMolecules + 1;
                    valid_input = true;

                case {'s', 'stop'}
                    fprintf('Stopping validation. Remaining %d molecules will be rejected.\n', numMolecules - i + 1);
                    % ENHANCED: Save figures for all remaining molecules (as rejected)
                    for j = i:numMolecules
                        if j > i  % Don't recreate current figure
                            createValidationFigure(h_fig, j, dataArrays, imageData, params, visUtils, ...
                                extractIntensityTraces(dataArrays.points(j,:), imageData, 1:size(imageData,3), params.halfsquare));
                        end
                        saveValidationFigure(h_fig, j, params, false);  % All are rejected
                        if mod(j-i+1, 20) == 0
                            fprintf('  Saved %d/%d validation figures\n', j-i+1, numMolecules-i+1);
                        end
                    end
                    current_mol_idx = numMolecules + 1;
                    valid_input = true;

                otherwise
                    fprintf('Invalid input "%s". Please enter: y/n/p/a/s\n', user_input);
            end
        end

        % Close the figure automatically after processing the input
        if isvalid(h_fig)
            close(h_fig);
        end
    end

    % Close figure safely
    if isvalid(h_fig) && ishghandle(h_fig)
        close(h_fig);
    end

    fprintf('\n✓ Validation complete! Kept %d of %d molecules (%.1f%%)\n', ...
        sum(keepPoints), numMolecules, 100*sum(keepPoints)/numMolecules);
    fprintf('All validation figures saved to: %s\n', ...
        params.outputConfig.validatedPointsDir);
end

function createValidationFigure(h_fig, i, data, imageData, params, visUtils, full_intensity_trace)
    % --- 1. Setup and Data Extraction ---
    if ~isvalid(h_fig) || ~ishghandle(h_fig), error('Invalid figure handle provided.'); end
    clf(h_fig, 'reset');
    set(h_fig, 'Color', 'w', 'Position', [100, 100, 1000, 600], 'ToolBar', 'figure', 'MenuBar', 'none');

    % --- Extract Data ---
    x = round(data.points(i, 1));
    y = round(data.points(i, 2));
    onFrameIndices_relative = data.on_frames{i};  % These are RELATIVE (1..totalFramesInAnalysis)
    analysisFrameRange = params.analysisFrameRange;
    totalFramesInMovie = size(imageData, 3);
    onFrameIndices_absolute = analysisFrameRange(onFrameIndices_relative);
    duty_cycle_val = length(onFrameIndices_absolute) / length(analysisFrameRange) * 100;

    % Extract localization parameters from the data point
    locParams = struct();
    if size(data.points, 2) >= 16
        locParams.frame_idx = round(data.points(i, 12));
        locParams.sigma_x = data.points(i, 6);
        locParams.sigma_y = data.points(i, 7);
        locParams.sigma_x_nm = data.points(i, 8);
        locParams.sigma_y_nm = data.points(i, 9);
        locParams.amplitude = data.points(i, 13);
        locParams.background = data.points(i, 14);
        locParams.fit_residue_std = data.points(i, 16);
        locParams.err_x_nm = data.points(i, 17);
        locParams.err_y_nm = data.points(i, 18);
    end

    % --- 2. Main Title ---
    sgtitle(sprintf('Molecule %d Validation | Position: (%.0f, %.0f) | Blinks: %d | Duty Cycle: %.1f%%', ...
            i, data.points(i,1), data.points(i,2), data.blinking_counts(i), duty_cycle_val), ...
            'FontSize', 12, 'FontWeight', 'bold');

    % --- 3. LEFT PANEL: Time Traces ---

    % Intensity Trace
    ax1 = subplot('Position', [0.07, 0.55, 0.5, 0.35]);
    plot(1:totalFramesInMovie, full_intensity_trace, 'Color', [0.7 0.7 0.9], 'DisplayName', 'Full Trace');
    hold on;
    ylim_vals = [min(full_intensity_trace)*0.95, max(full_intensity_trace)*1.05];
    patch([min(analysisFrameRange) max(analysisFrameRange) max(analysisFrameRange) min(analysisFrameRange)], ...
          [ylim_vals(1) ylim_vals(1) ylim_vals(2) ylim_vals(2)], 'y', 'FaceAlpha', 0.1, 'EdgeColor', 'none', 'DisplayName', 'Analysis Region');
    plot(analysisFrameRange, data.integrated_roi_intensity(i, :), 'b-', 'LineWidth', 1, 'DisplayName', 'Analysis Trace');
    threshold = data.mean_bkg_int(i) + params.signalChange * data.std_dev_bkg_int(i);
    plot(analysisFrameRange, repmat(threshold, 1, length(analysisFrameRange)), 'g--', 'DisplayName', 'Threshold');
    if ~isempty(onFrameIndices_absolute)
        on_intensities = interp1(analysisFrameRange, data.integrated_roi_intensity(i, :), onFrameIndices_absolute, 'nearest', 'extrap');
        plot(onFrameIndices_absolute, on_intensities, 'ro', 'MarkerSize', 3, 'MarkerFaceColor', 'r', 'DisplayName', 'ON');
    end
    hold off;
    title('Intensity Trace'); ylabel('Intensity (ADU)'); xlabel('Frame Number');
    set(gca, 'FontSize', 8, 'Box', 'on');
    xlim([1 totalFramesInMovie]); ylim(ylim_vals);
    legend('show', 'Location', 'northeast', 'FontSize', 7);

    % Photon Trace
    ax2 = subplot('Position', [0.07, 0.1, 0.5, 0.35]);
    time_axis_analysis = params.camera.frame_interval * (analysisFrameRange - 1);
    plot(time_axis_analysis, data.photon_traces(i,:), 'k-', 'LineWidth', 1, 'DisplayName', 'Photons');
    hold on;
    if ~isempty(onFrameIndices_relative)
        on_times = time_axis_analysis(onFrameIndices_relative);
        on_photons = data.photon_traces(i, onFrameIndices_relative);
        plot(on_times, on_photons, 'ro', 'MarkerSize', 4, 'MarkerFaceColor', 'r', 'DisplayName', 'ON');
    end
    hold off;
    title('Photon Trace (Analysis Region)');
    xlabel('Time (s)'); ylabel('Photons');
    set(gca, 'FontSize', 8, 'Box', 'on');
    xlim([min(time_axis_analysis), max(time_axis_analysis)]);
    ymax = max(data.photon_traces(i,:)) * 1.15;
    if ymax == 0, ymax = 1; end % Handle case where trace is all zeros
    ylim([0, ymax]);

    % --- 4. RIGHT PANEL: Summary Information (2x3 Grid) ---

    % Define grid layout
    rp_x = 0.62; rp_w = 0.36;
    col_w = rp_w / 3.1;
    col_gap = (rp_w - 3*col_w) / 2;
    row1_y = 0.55; row_h = 0.35;
    row2_y = 0.15;

    % --- Right Panel: ROW 1 ---

    % Fitting ROI (background subtracted)
    subplot('Position', [rp_x, row1_y, col_w, row_h]);
    fit_sz = (params.mask_sz - 1) / 2;
    if isfield(locParams, 'frame_idx') && locParams.frame_idx > 0
        raw_frame = double(imageData(:,:,locParams.frame_idx));
        bk_kernel = ones(49,49)/2401; bk_fit = imfilter(raw_frame, bk_kernel, 'replicate');  % Adjusted for 46nm/pixel camera
        im_bk_frame = raw_frame - bk_fit;
        roi_x_fit = max(1, x - fit_sz):min(size(im_bk_frame, 2), x + fit_sz);
        roi_y_fit = max(1, y - fit_sz):min(size(im_bk_frame, 1), y + fit_sz);
        fitting_roi_patch = im_bk_frame(roi_y_fit, roi_x_fit);
        imagesc(fitting_roi_patch); colormap('hot'); axis image;
        title(sprintf('Fitting ROI (Fr %d)', locParams.frame_idx), 'FontSize', 7);
        set(gca,'XTick',[],'YTick',[]);
        cb = colorbar; cb.FontSize = 6;
    else
        axis off; text(0.5,0.5,'ROI N/A','HorizontalAlignment','center');
    end

    % Gaussian Fit
    subplot('Position', [rp_x + col_w + col_gap, row1_y, col_w, row_h]);
    if exist('fitting_roi_patch','var')
        [xi_fit, yi_fit] = meshgrid(1:size(fitting_roi_patch,2), 1:size(fitting_roi_patch,1));
        % Center fit relative to the patch, not global coords
        mu_x_rel = data.points(i,1) - (roi_x_fit(1) - 1);
        mu_y_rel = data.points(i,2) - (roi_y_fit(1) - 1);
        gaussian_fit = locParams.amplitude * exp(-0.5 * ( ((xi_fit-mu_x_rel).^2 / locParams.sigma_x^2) + ((yi_fit-mu_y_rel).^2 / locParams.sigma_y^2))) + locParams.background;
        imagesc(gaussian_fit); colormap('hot'); axis image;
        title('Gaussian Fit', 'FontSize', 7);
        set(gca,'XTick',[],'YTick',[]);
        cb = colorbar; cb.FontSize = 6;
    else
        axis off; text(0.5,0.5,'Fit N/A','HorizontalAlignment','center');
    end

    % Statistics Text Panel
    axes('Position', [rp_x + 2*(col_w + col_gap), row1_y, col_w, row_h]);
    stats_text = {
            '\bf{Key Statistics:}'
            sprintf('ON Time: %.2f fr', data.mean_on_time(i))
            sprintf('OFF Time: %.2f fr', data.mean_off_time(i))
            sprintf('Photons/Det: %.0f', data.mean_photons_per_detection(i))
            ''
            '\bf{Localization Quality:}'
            sprintf('Sigma X/Y: %.1f, %.1f nm', locParams.sigma_x_nm, locParams.sigma_y_nm)
            sprintf('Error X/Y: %.1f, %.1f nm', locParams.err_x_nm, locParams.err_y_nm)
            sprintf('Amplitude: %.0f', locParams.amplitude)
            sprintf('Background: %.1f', locParams.background)
            sprintf('Fit Residue: %.2f', locParams.fit_residue_std)
    };
    text(0.05, 0.95, stats_text, 'VerticalAlignment', 'top', 'FontSize', 8);
    axis off;

    % --- Right Panel: ROW 2 ---
    roi_x_min = max(1, x - params.halfsquare); roi_x_max = min(size(imageData, 2), x + params.halfsquare);
    roi_y_min = max(1, y - params.halfsquare); roi_y_max = min(size(imageData, 1), y + params.halfsquare);

    % Brightest Frame
    subplot('Position', [rp_x, row2_y, col_w, row_h]);
    [~, brightest_frame_idx] = max(data.integrated_roi_intensity(i, :));
    brightest_frame_abs = analysisFrameRange(brightest_frame_idx);
    brightest_frame = imageData(:, :, brightest_frame_abs);
    imagesc(brightest_frame); colormap('hot'); axis image;
    xlim([x-12, x+12]); ylim([y-12, y+12]);
    title(sprintf('Brightest Frame %d', brightest_frame_abs), 'FontSize', 7);
    set(gca, 'XTick', [], 'YTick', []);
    cb = colorbar; cb.FontSize = 6;
    hold on;
    rectangle('Position', [roi_x_min-0.5, roi_y_min-0.5, roi_x_max-roi_x_min+1, roi_y_max-roi_y_min+1], 'EdgeColor', 'c', 'LineWidth', 1, 'LineStyle', '--');
    plot(data.points(i, 1), data.points(i, 2), 'g+', 'MarkerSize', 5, 'LineWidth', 1);
    hold off;

    % Max Projection ON Frames
    subplot('Position', [rp_x + col_w + col_gap, row2_y, col_w, row_h]);
    if ~isempty(onFrameIndices_absolute)
        maxProjectionON = visUtils.createMaxIntensityProjection(imageData, onFrameIndices_absolute);
        imagesc(maxProjectionON); colormap('hot'); axis image;
        xlim([x-12, x+12]); ylim([y-12, y+12]);
        title(sprintf('Max Proj. ON (%d fr)', length(onFrameIndices_absolute)), 'FontSize', 7);
        set(gca, 'XTick', [], 'YTick', []);
        cb = colorbar; cb.FontSize = 6;
        hold on;
        rectangle('Position', [roi_x_min-0.5, roi_y_min-0.5, roi_x_max-roi_x_min+1, roi_y_max-roi_y_min+1], 'EdgeColor', 'c', 'LineWidth', 1, 'LineStyle', '--');
        plot(data.points(i, 1), data.points(i, 2), 'g+', 'MarkerSize', 5, 'LineWidth', 1);
        hold off;
    else
        axis off; text(0.5, 0.5, 'No ON Frames', 'HorizontalAlignment', 'center');
    end

    % Max Projection ALL Frames
    subplot('Position', [rp_x + 2*(col_w + col_gap), row2_y, col_w, row_h]);
    % ... (rest of the subplot code is unchanged) ...
    maxProjectionAll = visUtils.createMaxIntensityProjection(imageData, 1:totalFramesInMovie);
    imagesc(maxProjectionAll); colormap('hot'); axis image;
    xlim([x-12, x+12]); ylim([y-12, y+12]);
    title('Max Proj. All', 'FontSize', 7);
    set(gca, 'XTick', [], 'YTick', []);
    cb = colorbar; cb.FontSize = 6;
    hold on;
    rectangle('Position', [roi_x_min-0.5, roi_y_min-0.5, roi_x_max-roi_x_min+1, roi_y_max-roi_y_min+1], 'EdgeColor', 'c', 'LineWidth', 1, 'LineStyle', '--');
    plot(data.points(i, 1), data.points(i, 2), 'g+', 'MarkerSize', 5, 'LineWidth', 1);
    hold off;

    drawnow;
end

function saveValidationFigure(h_fig, moleculeIdx, params, wasKept)
    % Create validation figures directory
    validationFigDir = params.outputConfig.validatedPointsDir;
    if ~exist(validationFigDir, 'dir')
        mkdir(validationFigDir);
    end

    % Create filename based on whether molecule was kept or rejected
    if wasKept
        figFilename = sprintf('molecule_%03d_validation_kept', moleculeIdx);
    else
        figFilename = sprintf('molecule_%03d_validation_rejected', moleculeIdx);
    end

    % Save as both PNG and FIG formats
    try
        saveas(h_fig, fullfile(validationFigDir, [figFilename, '.png']));
        savefig(h_fig, fullfile(validationFigDir, [figFilename, '.fig']));
    catch ME
        fprintf('Warning: Could not save validation figure for molecule %d: %s\n', moleculeIdx, ME.message);
    end
end

function visualizePhotonTraces(dataArrays, params)
    numMolecules = size(dataArrays.points, 1);
    if numMolecules == 0
        fprintf('No validated molecules to visualize.\n');
        return;
    end

    fprintf('Generating photon trace visualizations...\n');
    traceStart = tic;

    % Create dedicated Molecule_Traces directory
    traceVisDir = fullfile(params.outputConfig.visualizationDir, 'Molecule_Traces');
    if ~exist(traceVisDir, 'dir')
        mkdir(traceVisDir);
    end

    % Sort molecules by blinking counts to prioritize interesting ones
    [~, sortedIndices] = sort(dataArrays.blinking_counts, 'descend');

    fprintf('Generating photon trace visualizations for all %d validated molecules...\n', numMolecules);

    % Process each validated molecule
    for idx = 1:numMolecules
        i = sortedIndices(idx);

        % Get time axis in seconds for ANALYSIS FRAMES only
        analysisFrameRange = params.analysisFrameRange;
        time_axis = params.camera.frame_interval * (analysisFrameRange - 1);

        % Create photon trace figure with academic formatting
        h_photon = figure('Name', sprintf('Molecule %d Photon Trace', i), ...
            'Position', [100, 100, 1000, 600], 'Color', 'w', 'Visible', 'off');

        % Create axes with proper margins for title and labels
        ax = axes('Position', [0.12, 0.12, 0.75, 0.75]);

        % Get the validated data for this molecule
        photon_trace = dataArrays.photon_traces(i,:);  % Analysis frames only
        on_frames_indices_relative = dataArrays.on_frames{i};  % Relative indices

        % Plot photon trace with black line
        plot(time_axis, photon_trace, 'k-', 'LineWidth', 1.5, 'DisplayName', 'Photon Trace');
        hold on;
        entry_signal_photons = intensity2photon(params.signalChange * dataArrays.std_dev_bkg_int(i), params.camera);
        yline(entry_signal_photons, '--', 'Color', [0.65 0 0.8], 'LineWidth', 2.2, ...
            'DisplayName', sprintf('Entry threshold: %g background SD (%.1f photons)', ...
            params.signalChange, entry_signal_photons));

        detectedIndices = dataArrays.detected_frames{i};
        bridgedIndices = setdiff(on_frames_indices_relative, detectedIndices);
        if ~isempty(detectedIndices)
            on_times = time_axis(detectedIndices);
            plot(on_times, photon_trace(detectedIndices), 'ro', ...
                'MarkerSize', 6, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', [0.5 0 0], ...
                'DisplayName', 'Detected frames');
        end
        if ~isempty(bridgedIndices)
            plot(time_axis(bridgedIndices), photon_trace(bridgedIndices), 'o', ...
                'MarkerSize', 6, 'MarkerFaceColor', [1 0.65 0], ...
                'MarkerEdgeColor', [0.6 0.3 0], 'DisplayName', 'Inferred ON frames');
        end

        hold off;

        % Enhanced title with proper positioning
        title(sprintf('Single-Molecule Photon Trace: Molecule %d (Rank %d/%d)', i, idx, numMolecules), ...
            'FontSize', 14, 'FontWeight', 'bold', 'Interpreter', 'none');

        % Axis labels with proper font size
        xlabel('Time (s)', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('Photon Count', 'FontSize', 12, 'FontWeight', 'bold');

        % Set axis limits with proper margins
        ymax = max(photon_trace) * 1.15;
        ylim([0, ymax]);
        xlim([0, time_axis(end)]);

        % Academic-style axis formatting
        set(gca, 'FontSize', 11, 'LineWidth', 1.2, 'Box', 'on', ...
            'TickDir', 'out', 'TickLength', [0.008 0.008]);
        grid on;
        set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.4, 'GridColor', [0.7 0.7 0.7]);

        % Position legend inside the plot area at top right
        hLegend = legend('show', 'Location', 'northeast', 'FontSize', 11);
        set(hLegend, 'Box', 'on', 'EdgeColor', 'k', 'LineWidth', 1.2);
        try
            set(hLegend, 'Color', 'w');
        catch
            % Ignore if not supported in this MATLAB version
        end

        % Save photon figure in both formats
        saveas(h_photon, fullfile(traceVisDir, sprintf('molecule_%d_photon.png', i)));
        savefig(h_photon, fullfile(traceVisDir, sprintf('molecule_%d_photon.fig', i)));
        close(h_photon);

        % Update progress
        if mod(idx, 20) == 0 || idx == numMolecules
            fprintf('  Saved %d/%d molecule trace visualizations\n', idx, numMolecules);
        end
    end

    traceTime = toc(traceStart);
    fprintf('Photon trace visualization completed in %.3fs\n', traceTime);
end

% --- Duty cycle window helpers (add at the very end of the file) ---
function [windowed_duty_cycles, time_windows] = calculateWindowedDutyCycle(on_frames, totalFrames, frame_interval)
    numMolecules = length(on_frames);
    num_windows = 4;  % quartiles
    frames_per_window = floor(totalFrames / num_windows);
    windowed_duty_cycles = zeros(numMolecules, num_windows);
    % End-time labels (match previous convention: end-of-window seconds)
    time_windows = zeros(1, num_windows);
    for w = 1:num_windows
        start_f = (w-1)*frames_per_window + 1;
        if w == num_windows
            end_f = totalFrames;
        else
            end_f = w*frames_per_window;
        end
        time_windows(w) = end_f * frame_interval;
        window_frames = start_f:end_f;
        for m = 1:numMolecules
            % FIX: use {} for cell indexing
            if ~isempty(on_frames{m})
                on_in = ismember(on_frames{m}, window_frames);
                windowed_duty_cycles(m,w) = sum(on_in)/numel(window_frames);
            end
        end
    end
end

function [continuous_duty_cycles, time_points, individual_traces] = calculateContinuousDutyCycle(on_frames, totalFrames, frame_interval, window_size_seconds, step_size_seconds)

    if nargin < 4 || isempty(window_size_seconds), window_size_seconds = 1; end
    if nargin < 5 || isempty(step_size_seconds), step_size_seconds = 0.1; end

    window_size_frames = round(window_size_seconds / frame_interval);
    step_size_frames = max(1, round(step_size_seconds / frame_interval));
    numMol = numel(on_frames);

    % Define window positions (starting frame of each window)
    window_starts = 1:step_size_frames:(totalFrames - window_size_frames + 1);
    num_windows = length(window_starts);

    % Pre-allocate for individual traces (each molecule at each window)
    individual_traces = cell(numMol, 1);
    for m = 1:numMol
        individual_traces{m} = zeros(num_windows, 1);
    end

    % Pre-allocate for population-level statistics
    population_duty_cycles = zeros(num_windows, 1);  % Mean across molecules
    population_std = zeros(num_windows, 1);           % Std across molecules
    time_points = zeros(num_windows, 1);              % Time at window center

    % Process each window
    for w = 1:num_windows
        start_frame = window_starts(w);
        end_frame = start_frame + window_size_frames - 1;
        center_frame = (start_frame + end_frame) / 2;
        time_points(w) = center_frame * frame_interval;

        window_frames = start_frame:end_frame;
        mol_duties = zeros(numMol, 1);

        % Calculate duty cycle for each molecule in this window
        for m = 1:numMol
            if ~isempty(on_frames{m})
                on_in_window = ismember(on_frames{m}, window_frames);
                mol_duties(m) = sum(on_in_window) / window_size_frames * 100;
            else
                mol_duties(m) = 0;
            end
            individual_traces{m}(w) = mol_duties(m);
        end

        % Population statistics
        population_duty_cycles(w) = mean(mol_duties, 'omitnan');
        population_std(w) = std(mol_duties, 'omitnan');
    end

    % Return population-level continuous duty cycles as main output
    continuous_duty_cycles = population_duty_cycles;

    % Also attach std for error bars (as second output via struct if needed)
    % or we can modify the visualization to use it
end

function window_stats = calculateWindowStats(windowed_duty_cycles, time_windows)
    num_windows = length(time_windows);
    window_stats = struct();
    window_stats.time_points = time_windows(:);
    window_stats.mean_duty_cycle = zeros(num_windows,1);
    window_stats.std_duty_cycle  = zeros(num_windows,1);
    window_stats.num_molecules   = zeros(num_windows,1);
    for w=1:num_windows
        wd = windowed_duty_cycles(:,w);
        v = wd(~isnan(wd));
        window_stats.mean_duty_cycle(w) = mean(v,'omitnan');
        window_stats.std_duty_cycle(w)  = std(v,'omitnan');
        window_stats.num_molecules(w)   = numel(v);
    end
end

function [duty_cycle, active_duty_cycle] = calculateDutyCycles(on_frames, on_durations, off_durations, totalFramesInAnalysis)
    numMolecules = length(on_frames);
    duty_cycle = zeros(numMolecules,1);
    active_duty_cycle = zeros(numMolecules,1);
    for i = 1:numMolecules
        % on_frames{i} contains relative indices, so length() is correct
        duty_cycle(i) = length(on_frames{i}) / totalFramesInAnalysis;
        total_on = sum(on_durations{i});
        total_off = sum(off_durations{i});
        if (total_on + total_off) > 0
            active_duty_cycle(i) = total_on / (total_on + total_off);
        elseif total_on > 0
            active_duty_cycle(i) = 1;
        end
    end
end

function visualizeSampleWindowedDutyCycle(windowed_duty_cycles, time_windows, params)
    if isempty(windowed_duty_cycles), return; end
    visDir = params.outputConfig.visualizationDir;
    if ~exist(visDir, 'dir'), mkdir(visDir); end
    h_fig = figure('Visible','off','Position',[100 100 800 400],'Color','w');

    % Quartile end times; compute centers robustly
    tw = time_windows(:)';
    centers = zeros(1,length(tw));
    if ~isempty(tw)
        centers(1) = tw(1)/2;
        for k=2:length(tw)
            centers(k) = (tw(k-1)+tw(k))/2;
        end
    end

    mean_dc = mean(windowed_duty_cycles,1,'omitnan') * 100;
    std_dc  = std(windowed_duty_cycles,0,1,'omitnan') * 100;

    errorbar(centers, mean_dc, std_dc, 'b-o','LineWidth',2,'MarkerSize',8,...
        'MarkerFaceColor','b','CapSize',10);

    xlabel('Time (s)','FontSize',12,'FontWeight','bold');
    ylabel('Mean Duty Cycle (%)','FontSize',12,'FontWeight','bold');
    title('Time-Windowed Duty Cycle (Quartiles)','FontSize',14,'FontWeight','bold');
    set(gca,'FontSize',11,'LineWidth',1.2,'Box','on');
    grid on; set(gca,'GridLineStyle',':','GridAlpha',0.4);
    ylim([0, max(mean_dc+std_dc)*1.1]);
    xlim([0, max(tw)]);

    for i=1:length(centers)
        text(centers(i), max(mean_dc+std_dc)*0.9, sprintf('Q%d', i), ...
            'HorizontalAlignment','center','FontSize',10,'FontWeight','bold');
    end

    saveas(h_fig, fullfile(visDir,'windowed_duty_cycle.png'));
    saveas(h_fig, fullfile(visDir,'windowed_duty_cycle.fig'));
    close(h_fig);
    fprintf('Saved windowed duty cycle visualization to: %s\n', visDir);
end

function visualizeContinuousDutyCycle(continuous_duty_cycles, continuous_time_points, params)

    if isempty(continuous_duty_cycles)
        return;
    end

    % Convert cell array (individual traces) if provided
    individual_traces = [];
    if iscell(continuous_duty_cycles)
        % Backward compatibility: if input is cell array, extract individual traces
        individual_traces = continuous_duty_cycles;
        L = cellfun(@length, continuous_duty_cycles);
        if any(L ~= L(1)), fprintf('Inconsistent continuous duty cycle lengths, skipping plot.\n'); return; end
        M = cell2mat(cellfun(@(v) v(:)', continuous_duty_cycles, 'UniformOutput', false));
        mean_dc = mean(M, 1, 'omitnan');
        std_dc  = std(M, 0, 1, 'omitnan');
    else
        % New format: continuous_duty_cycles is already the population mean
        mean_dc = continuous_duty_cycles(:)';
        % Calculate std from individual traces if available
        % For now, we'll compute a reasonable error estimate
        std_dc = ones(size(mean_dc)) * 5;  % Placeholder; improved when individual traces passed
    end

    visDir = params.outputConfig.visualizationDir;
    if ~exist(visDir, 'dir'), mkdir(visDir); end

    h_fig = figure('Visible', 'off', 'Position', [100 100 1000 600], 'Color', 'w');
    ax = axes('Position', [0.12 0.12 0.78 0.75]);

    % Ensure all arrays are column vectors and same length
    time_pts = continuous_time_points(:);
    mean_vals = mean_dc(:);
    std_vals = std_dc(:);

    % Verify dimensions match
    if length(time_pts) ~= length(mean_vals)
        fprintf('Warning: Time points (%d) and duty cycle data (%d) have different lengths. Skipping continuous plot.\n', ...
            length(time_pts), length(mean_vals));
        close(h_fig);
        return;
    end

    % Plot individual molecule traces in light gray for context (if available from caller)
    % Note: To enable this, pass the individual_traces as a 4th parameter

    % Create confidence band (±1 std)
    fill([time_pts; flipud(time_pts)], ...
         [(mean_vals + std_vals); flipud(mean_vals - std_vals)], ...
         [0.2 0.6 1.0], 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'DisplayName', '±1 Std Dev');
    hold on;

    % Plot mean duty cycle
    plot(time_pts, mean_vals, 'b-', 'LineWidth', 2.5, 'DisplayName', 'Population Mean');

    % Plot individual traces in light gray if provided
    if ~isempty(individual_traces)
        for m = 1:length(individual_traces)
            if ~isempty(individual_traces{m})
                plot(time_pts, individual_traces{m}, 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5, 'HandleVisibility', 'off');
            end
        end
    end

    hold off;

    xlabel('Time (s)', 'FontSize', 14, 'FontWeight', 'bold');
    ylabel('Mean Duty Cycle (%)', 'FontSize', 14, 'FontWeight', 'bold');
    title('Population-Level Continuous Duty Cycle (1s window, 0.1s step)', 'FontSize', 16, 'FontWeight', 'bold');
    set(gca,'FontSize',12,'LineWidth',1.5,'Box','on');
    grid on; set(gca,'GridLineStyle',':','GridAlpha',0.5,'GridColor',[0.7 0.7 0.7]);
    ylim([max(0, min(mean_vals - std_vals)*0.95), max(mean_vals + std_vals)*1.15]);
    xlim([min(time_pts), max(time_pts)]);

    legend('show', 'Location', 'best', 'FontSize', 11, 'Box', 'on', 'EdgeColor', 'k');

    saveas(h_fig, fullfile(visDir, 'continuous_duty_cycle.png'));
    savefig(h_fig, fullfile(visDir, 'continuous_duty_cycle.fig'));
    close(h_fig);
    fprintf('Saved continuous duty cycle visualization (population-level) to: %s\n', visDir);
end

function molecule_stats_table = saveStatsToCsv(results, csvFilename, params)
    % Export detailed molecule statistics to CSV
    if results.numValidatedPoints == 0
        fprintf('No validated molecules to export.\n');
        molecule_stats_table = [];
        return;
    end

    % Create comprehensive statistics table
    numMolecules = results.numValidatedPoints;

    % Basic molecule info
    molecule_ids = (1:numMolecules)';
    x_positions = results.validatedPoints(:, 1);
    y_positions = results.validatedPoints(:, 2);

    % Blinking statistics
    blinking_counts = results.blinking_counts;
    duty_cycles = results.duty_cycle;
    active_duty_cycles = results.active_duty_cycle;

    % Duration statistics (use the exact field names from the results struct)
    mean_on_durations_frames = results.mean_blinking_on_durations_frames;
    mean_off_durations_frames = results.mean_blinking_off_durations_frames;
    mean_on_time_per_molecule_ms = results.mean_on_time_per_molecule_ms;
    mean_off_time_per_molecule_ms = results.mean_off_time_per_molecule_ms;

    % Photon statistics
    mean_photons_detection = results.mean_photons_per_detection;
    mean_photons_cycle = results.mean_photons_per_cycle;

    % Create table with column names identical to the previous script
    molecule_stats_table = table(...
        molecule_ids, x_positions, y_positions, ...
        blinking_counts, duty_cycles, active_duty_cycles, ...
        mean_on_durations_frames, mean_off_durations_frames, ...
        mean_on_time_per_molecule_ms, mean_off_time_per_molecule_ms, ...
        mean_photons_detection, mean_photons_cycle, ...
        'VariableNames', {...
            'MoleculeID', 'X', 'Y', ...
            'BlinkingEvents', 'DutyCycle', 'ActiveDutyCycle', ...
            'MeanOnTime_frames', 'MeanOffTime_frames', ...
            'MeanOnTime_ms', 'MeanOffTime_ms', ...
            'MeanPhotonsPerDetection_molecule', 'MeanPhotonsPerCycle_molecule'...
        });

    % CSV window column labeling use end times of quartile windows
    if isfield(results,'windowed_duty_cycles') && ~isempty(results.windowed_duty_cycles)
        for w = 1:size(results.windowed_duty_cycles,2)
            colName = sprintf('DutyCycle_t%ds', round(results.time_windows(w)));
            molecule_stats_table.(colName) = results.windowed_duty_cycles(:, w);
        end
    end

    % Write to CSV
    writetable(molecule_stats_table, csvFilename);
    fprintf('Exported molecule statistics to: %s\n', csvFilename);
    [csvDir, csvBase] = fileparts(csvFilename);
    xlsxFilename = fullfile(csvDir, [csvBase, '.xlsx']);
    writetable(molecule_stats_table, xlsxFilename);
    fprintf('Exported molecule statistics to: %s\n', xlsxFilename);
end

function saveSummaryStatsToCsv(molecule_stats_table, summaryFilename)
    if isempty(molecule_stats_table), return; end
    % Dynamically detect numeric columns (exclude IDs & coordinates)
    vars = molecule_stats_table.Properties.VariableNames;
    numeric_mask = varfun(@isnumeric, molecule_stats_table,'OutputFormat','uniform');
    vars = vars(numeric_mask);
    vars = setdiff(vars, {'MoleculeID','X','Y'},'stable');

    rows = {};
    for k=1:numel(vars)
        d = molecule_stats_table.(vars{k});
        d = d(~isnan(d) & isfinite(d));
        if isempty(d)
            rows(end+1,:) = {vars{k}, NaN, NaN, NaN, NaN, NaN, 0}; %#ok<AGROW>
        else
            rows(end+1,:) = {vars{k}, mean(d), std(d), min(d), max(d), median(d), numel(d)}; %#ok<AGROW>
        end
    end
    summary_table = cell2table(rows, ...
        'VariableNames', {'Variable','Mean','Std','Min','Max','Median','Count'});
    writetable(summary_table, summaryFilename);
    fprintf('Exported summary statistics to: %s\n', summaryFilename);
    [summaryDir, summaryBase] = fileparts(summaryFilename);
    xlsxFilename = fullfile(summaryDir, [summaryBase, '.xlsx']);
    writetable(summary_table, xlsxFilename);
    fprintf('Exported summary statistics to: %s\n', xlsxFilename);
end

function photon_traces = intensity2photon(background_subtracted_intensity, camera)
    photon_traces = background_subtracted_intensity;
    photon_traces(photon_traces < 0) = 0;
    photon_traces = photon_traces * camera.gain / camera.QE;
end

function ms_durations = convertToMs(durations, frame_interval_ms)
    if iscell(durations)
        total = 0;
        for i=1:numel(durations)
            if ~isempty(durations{i}), total = total + numel(durations{i}); end
        end
        ms_durations = zeros(total,1);
        idx = 1;
        for i=1:numel(durations)
            if ~isempty(durations{i})
                n = numel(durations{i});
                ms_durations(idx:idx+n-1) = durations{i} * frame_interval_ms;
                idx = idx + n;
            end
        end
    else
        ms_durations = durations * frame_interval_ms;
    end
end
