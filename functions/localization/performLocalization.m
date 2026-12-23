function results = performLocalization(dataSource, params, frameRange, speedMode)

    if nargin < 4, speedMode = false; end

    % Determine if dataSource is path or array, get image info
    if ischar(dataSource) || isstring(dataSource)
        isDataPath = true;
        imgInfo = getImageInfo(char(dataSource));
        fprintf('Processing from path: %s\n', char(dataSource));
    else
        isDataPath = false;
        imgInfo = struct('height', size(dataSource,1), 'width', size(dataSource,2), 'numFrames', size(dataSource,3));
        fprintf('Processing from pre-loaded image stack\n');
    end

    % Validate and clean frame range
    if nargin < 3 || isempty(frameRange)
        frameRange = 1:imgInfo.numFrames;
    end
    frameRange = frameRange(frameRange >= 1 & frameRange <= imgInfo.numFrames);

    if isempty(frameRange)
        error('No valid frames to process for localization');
    end

    fprintf('Analyzing %d frames in range %d-%d (total frames: %d)\n', ...
        length(frameRange), min(frameRange), max(frameRange), imgInfo.numFrames);

    % **PARALLEL PROCESSING: Only enable in speed mode**
    useParallel = false;
    if speedMode && license('test', 'Distrib_Computing_Toolbox')
        currentPool = gcp('nocreate');
        if isempty(currentPool)
            fprintf('Speed mode: Starting parallel pool...\n');
            try
                parpool('local');
                useParallel = true;
            catch ME
                fprintf('Warning: Could not start parallel pool: %s\n', ME.message);
            end
        else
            fprintf('Speed mode: Using existing parallel pool with %d workers\n', currentPool.NumWorkers);
            useParallel = true;
        end
    end

    % Build frame source (cache TIFF list, reuse ND2 reader(s))
    frameSrc = initFrameSource(isDataPath, dataSource, useParallel);

    % Extract parameters
    threshold_distance = params.threshold_distance;
    closePointsHandling = params.closePointsHandling;
    % Set defaults for optional parameters
    processingOrder = getParam(params, 'processingOrder', 'filter_first');
    proximitySortMethod = getParam(params, 'proximitySortMethod', 'error');
    FIL = getParam(params, 'localizationFilters', getDefaultFilters());

    fprintf('Processing: %s | Sort: %s | Parallel: %s\n', processingOrder, proximitySortMethod, mat2str(useParallel));

    % Ensure ROI mask exists
    if ~isfield(params, 'roiMask') || isempty(params.roiMask)
        params.roiMask = true(imgInfo.height, imgInfo.width);
        fprintf('No ROI mask provided. Using entire image.\n');
    else
        fprintf('Using provided ROI mask (%.2f%% coverage)\n', ...
            sum(params.roiMask(:))/numel(params.roiMask)*100);
    end

    % Frame-by-frame processing with optional parallel
    [XYZ, PC] = processFrameByFrame(frameSrc, frameRange, params, imgInfo, useParallel);

    % Cleanup frame source (close ND2 readers)
    cleanupFrameSource(frameSrc);

    results = struct();
    if isempty(XYZ)
        fprintf('Warning: No spots detected in any frame.\n');
        results.allLocalizedPoints = zeros(0, 22);
        results.combinedPoints = zeros(0, 22);
        return;
    end

    fprintf('Found %d total spots across all frames\n', size(XYZ, 1));

    % Apply quality filters and proximity handling
    switch processingOrder
        case 'filter_first'
            qualityFilteredPoints = applyQualityFilters(XYZ, FIL);
            finalPoints = handleProximity(qualityFilteredPoints, threshold_distance, closePointsHandling, proximitySortMethod, params.IM_info(1));
            results.qualityFilteredPoints = qualityFilteredPoints;
            results.proximityFilteredPoints = finalPoints;
        case 'proximity_first'
            proximityHandledPoints = handleProximity(XYZ, threshold_distance, closePointsHandling, proximitySortMethod, params.IM_info(1));
            finalPoints = applyQualityFilters(proximityHandledPoints, FIL);
            results.proximityHandledPoints = proximityHandledPoints;
            results.qualityFilteredPoints = finalPoints;
    end

    % Store final results
    results.allLocalizedPoints = XYZ;
    results.combinedPoints = finalPoints;
    results.XYZ = XYZ;
    results.PC = PC;
    results.frameRange = frameRange;

    % Record filter criteria
    results.filterCriteria = struct();
    results.filterCriteria.processingOrder = processingOrder;
    results.filterCriteria.proximityThreshold = threshold_distance;
    results.filterCriteria.closePointsHandling = closePointsHandling;

    fprintf('Final results: %d spots after filtering\n', size(finalPoints, 1));

    createVisualizations(frameSrc, frameRange, results, params, imgInfo);

    fprintf('Localization completed successfully.\n');
end

%% Build a reusable frame source
function frameSrc = initFrameSource(isDataPath, dataSource, useParallel)
    frameSrc = struct('type','memory','tiffList',[],'stackPath','','nd2Path','','nd2Reader',[], 'nd2Const',[]);
    if ~isDataPath
        frameSrc.type = 'memory';
        frameSrc.mem = dataSource;
        return;
    end
    dataPath = char(dataSource);
    if isfolder(dataPath)
        % TIFF folder: cache list once
        tifs = dir(fullfile(dataPath, '*.tif*'));
        if isempty(tifs), error('No TIFF files in folder: %s', dataPath); end
        [~, idx] = sort({tifs.name});
        tifs = tifs(idx);
        frameSrc.type = 'tiff_folder';
        frameSrc.tiffList = arrayfun(@(f) fullfile(f.folder, f.name), tifs, 'UniformOutput', false);
    else
        [~,~,ext] = fileparts(dataPath);
        if strcmpi(ext,'.nd2')
            frameSrc.type = 'nd2';
            frameSrc.nd2Path = dataPath;
            if useParallel
                % One reader per worker
                frameSrc.nd2Const = parallel.pool.Constant(@() bfGetReader(dataPath), @(r) r.close());
            else
                % Single reader reused serially
                frameSrc.nd2Reader = bfGetReader(dataPath);
            end
        else
            frameSrc.type = 'tiff_stack';
            frameSrc.stackPath = dataPath;
            % imfinfo once (optional)
            frameSrc.stackInfo = []; %#ok<NASGU>
        end
    end
end

function cleanupFrameSource(frameSrc)
    switch frameSrc.type
        case 'nd2'
            if ~isempty(frameSrc.nd2Reader)
                try frameSrc.nd2Reader.close(); end %#ok<TRYNC>
            end
            if ~isempty(frameSrc.nd2Const)
                try delete(frameSrc.nd2Const); end %#ok<TRYNC>
            end
    end
end

%% Core function: Memory-efficient frame processing with optional parallel
function [XYZ, PC] = processFrameByFrame(frameSrc, frameRange, params, imgInfo, useParallel)
    N = numel(frameRange);
    allResults = cell(N,1);

    if useParallel
        fprintf('Processing %d frames in parallel...\n', N);
        parfor i = 1:N
            f = frameRange(i);
            allResults{i} = processSingleFrameFS(frameSrc, f, params);
        end
        fprintf('Completed parallel processing\n');
    else
        fprintf('Processing %d frames serially...\n', N);
        for i = 1:N
            f = frameRange(i);
            allResults{i} = processSingleFrameFS(frameSrc, f, params);
            if mod(i,1000)==0 || i==N, fprintf('  %d/%d frames\n', i, N); end
        end
    end

    valid = allResults(~cellfun(@isempty, allResults));
    if isempty(valid)
        XYZ = zeros(0,22);
        PC = {zeros(0,22)};
        return;
    end
    XYZ = vertcat(valid{:});

    if isfield(params, 'MRB') && ~isempty(params.MRB)
        PC = groupResultsByROI(XYZ, params.MRB, params.dil_sz, imgInfo.height, imgInfo.width);
    else
        PC = {XYZ};
    end
    fprintf('Combined %d spots from %d frames\n', size(XYZ,1), numel(valid));
end

%% Single-frame processing using frame source
function frameResult = processSingleFrameFS(frameSrc, frameNum, params)
    try
        % Load frame from source
        frame = loadFrameFromSource(frameSrc, frameNum);

        % Ensure ROI mask exists (use whole-image mask if missing)
        if ~isfield(params, 'roiMask') || isempty(params.roiMask)
            params.roiMask = true(size(frame));
        end

        % Background/peakfinding method (defaults to 'meanfilter')
        bgMethod = getParam(params, 'pkfndBgMethod', 'meanfilter');

        % Peak finding and optional pre-fit troubleshooting output.
        pkOptions = getParam(params, 'peakFilter', struct());
        [im_bk, peak_fnd, ~, bkinfo, diagnostics] = iQ_pkfnd_V6_roi_0710( ...
            frame, params.threshold, params.mask_sz, params.roiMask, bgMethod, pkOptions);
        savePeakFindingDiagnostics(diagnostics, frameNum, params);

        if isempty(peak_fnd), frameResult = []; return; end

        % Gaussian fitting
        [spots, failedFits] = iQ_Gaussian2DFit( ...
            peak_fnd, im_bk, params.mask_sz, frameNum, params.IM_info, [], true);
        if ~isempty(failedFits)
            fprintf(2, 'Frame %d: skipped %d/%d candidates after individual fit errors.\n', ...
                frameNum, numel(failedFits), size(peak_fnd,1));
            if getParam(params, 'debugMode', false)
                for failedIndex = 1:numel(failedFits)
                    failure = failedFits(failedIndex);
                    fprintf(2, '  Candidate %d at (%.1f, %.1f): %s\n', ...
                        failure.candidateIndex, failure.x, failure.y, failure.message);
                end
            end
        end
        if iscell(spots), spots = cell2mat(spots); end
        if isempty(spots), frameResult = []; return; end

        % Set absolute frame index
        spots(:,12) = frameNum;

        % Photons and errors
        frameResult = calculatePhotonsAndErrors(spots, bkinfo, [params.camera.gain, params.camera.QE], params.IM_info);
    catch ME
        if getParam(params, 'debugMode', false)
            fprintf(2, 'Localization failed on frame %d: %s\n', frameNum, ME.message);
            rethrow(ME);
        end
        frameResult = [];
    end
end

%% Fast frame loader (no repeated dir/sort, reuse ND2 reader)
function img = loadFrameFromSource(frameSrc, frameIdx)
    switch frameSrc.type
        case 'memory'
            img = double(frameSrc.mem(:,:,frameIdx));
        case 'tiff_folder'
            img = double(imread(frameSrc.tiffList{frameIdx}));
        case 'tiff_stack'
            img = double(imread(frameSrc.stackPath, frameIdx));
        case 'nd2'
            if ~isempty(frameSrc.nd2Const)
                r = frameSrc.nd2Const.Value;
                img = double(bfGetPlane(r, frameIdx));
            else
                r = frameSrc.nd2Reader;
                img = double(bfGetPlane(r, frameIdx));
            end
        otherwise
            error('Unknown frame source type');
    end
end

%% Helper function: Get image info without loading full stack
function imgInfo = getImageInfo(dataPath)
    if isfolder(dataPath)
        tifs = dir(fullfile(dataPath, '*.tif*'));
        if isempty(tifs), error('No TIFF files in folder: %s', dataPath); end
        imgInfo.numFrames = length(tifs);
        sample = imfinfo(fullfile(tifs(1).folder, tifs(1).name));
        imgInfo.height = sample.Height;
        imgInfo.width = sample.Width;
    elseif isfile(dataPath)
        [~,~,ext] = fileparts(dataPath);
        if strcmpi(ext, '.nd2')
            if exist('bfGetReader', 'file')
                r = bfGetReader(dataPath);
                imgInfo.numFrames = r.getImageCount();
                imgInfo.height = r.getSizeY();
                imgInfo.width = r.getSizeX();
                r.close();
            else
                error('ND2 support requires Bio-Formats');
            end
        else
            info = imfinfo(dataPath);
            imgInfo.numFrames = length(info);
            imgInfo.height = info(1).Height;
            imgInfo.width = info(1).Width;
        end
    else
        error('Invalid data path: %s', dataPath);
    end
end

%% Helper functions
function value = getParam(params, fieldName, defaultValue)
    if isfield(params, fieldName) && ~isempty(params.(fieldName))
        value = params.(fieldName);
    else
        value = defaultValue;
    end
end

function savePeakFindingDiagnostics(diagnostics, frameNum, params)
% Save selected frames to disk so troubleshooting remains usable in serial or
% parallel runs; no interactive graphics are created in worker processes.
if ~getParam(params, 'debugMode', false), return; end
debugFrames = getParam(params, 'debugFrames', 1);
if ~ischar(debugFrames) && ~isstring(debugFrames) && ~ismember(frameNum, debugFrames), return; end
if (ischar(debugFrames) || isstring(debugFrames)) && ~strcmpi(debugFrames, 'all'), return; end
if ~isfield(params, 'outputConfig') || ~isfield(params.outputConfig, 'localizationDir'), return; end

outDir = fullfile(params.outputConfig.localizationDir, 'PeakFindingTroubleshooting');
if ~exist(outDir, 'dir'), mkdir(outDir); end
base = fullfile(outDir, sprintf('peakfinding_frame_%06d', frameNum));

raw = diagnostics.rawImage;
background = diagnostics.backgroundImage;
subtracted = diagnostics.backgroundSubtractedImage;
local = diagnostics.localMaximaRC;
kept = diagnostics.thresholdCandidatesRC;
guessed = diagnostics.guessedCandidatesRC;

h = figure('Visible', 'off', 'Color', 'w');
subplot(2,2,1); imagesc(raw); axis image off; colormap(gca, gray); title('Raw frame'); colorbar;
subplot(2,2,2); imagesc(background); axis image off; colormap(gca, gray); title(sprintf('%s background', diagnostics.backgroundMethod)); colorbar;
subplot(2,2,3); imagesc(subtracted); axis image off; colormap(gca, gray); title('Raw - background'); colorbar;
subplot(2,2,4); imagesc(subtracted); axis image off; colormap(gca, gray); hold on;
if ~isempty(local), plot(local(:,2), local(:,1), 'b.', 'MarkerSize', 7); end
if ~isempty(kept), plot(kept(:,2), kept(:,1), 'go', 'MarkerSize', 5); end
if ~isempty(guessed), plot(guessed(:,2), guessed(:,1), 'mx', 'MarkerSize', 6); end
title(sprintf('Candidates: local %d, filtered %d, guessed %d', size(local,1), size(kept,1), size(guessed,1)));
legend({'local maxima','pass pre-fit filters','Guessing_v2'}, 'Location', 'best');
saveas(h, [base '.png']); close(h);
save([base '.mat'], 'diagnostics', 'frameNum');
end

function FIL = getDefaultFilters()
    FIL = [1, 1, 1, 0, 0, 0, 0, 0; ...
           80, 80, 0, 0, 0, 1000, 0, 600; ...
           350, 350, 0.3, 60, 60, 1000000, 90000, 10000];
end

function results = calculatePhotonsAndErrors(IntSptCoor, bkinfo, CAM_set, IM_info)
    camera_params.gain = CAM_set(1);
    camera_params.QE = CAM_set(2);

    cts_n = IntSptCoor(:, 15);
    N_p = intensity2photon(cts_n, camera_params);

    cts_b = IntSptCoor(:, 14);
    b_p = intensity2photon(cts_b, camera_params);

    Pixel_x = IM_info(1);
    Pixel_y = IM_info(2);

    sgm_x = IntSptCoor(:, 8);
    Err_x = ((sgm_x.^2)./N_p + Pixel_x^2./(12*N_p) + (8*pi*(sgm_x.^4).*b_p.^2)./(Pixel_x*N_p).^2).^0.5;

    sgm_y = IntSptCoor(:, 9);
    Err_y = ((sgm_y.^2)./N_p + Pixel_y^2./(12*N_p) + (8*pi*(sgm_y.^4).*b_p.^2)./(Pixel_y*N_p).^2).^0.5;

    bkgmean = repmat(bkinfo(1), size(IntSptCoor, 1), 1);
    bkgstd = repmat(bkinfo(2), size(IntSptCoor, 1), 1);
    bkgth = repmat(bkinfo(3), size(IntSptCoor, 1), 1);

    results = [IntSptCoor(:, 1:16), Err_x, Err_y, N_p, bkgmean, bkgstd, bkgth];
end

function PC = groupResultsByROI(XYZ, MRB, dil_sz, imageHeight, imageWidth)
    if isempty(XYZ)
        PC = {zeros(0, size(XYZ, 2))};
        return;
    end

    ROI_grid = cell(size(MRB, 1), 1);
    for j = 1:size(MRB, 1)
        if ~isempty(MRB{j, 1})
            gridd = false(imageHeight, imageWidth);
            gridd(sub2ind(size(gridd), MRB{j, 1}(:, 2), MRB{j, 1}(:, 1))) = 1;
            grid1 = imfill(gridd, 'holes');
            se1 = strel('disk', dil_sz);
            grid2 = imdilate(grid1, se1);
            [row_cc, col_cc] = find(grid2 > 0);
            ROI_grid{j, 1} = [col_cc, row_cc];
        else
            ROI_grid{j, 1} = [];
        end
    end

    XYZ_round = round(XYZ(:, 1:2));
    PC = cell(length(ROI_grid), 1);
    for m = 1:length(ROI_grid)
        if ~isempty(ROI_grid{m, 1})
            spt_member = ismember(XYZ_round, ROI_grid{m, 1}, 'rows');
            PC{m, 1} = XYZ(spt_member, :);
        else
            PC{m, 1} = zeros(0, size(XYZ, 2));
        end
    end
end

%% Memory-efficient visualization functions
function createVisualizations(frameSource, frameRange, results, params, imgInfo)
    % Memory-efficient visualizations with progress tracking
    fprintf('\nGenerating visualizations...\n');
    vizStart = tic;

    sampleFramesDir = fullfile(params.outputConfig.localizationDir, 'SampleFrames');
    if ~exist(sampleFramesDir, 'dir'), mkdir(sampleFramesDir); end

    % Sample frames (minimal memory footprint)
    numSample = min(3, numel(frameRange));
    sampleIndices = round(linspace(1, numel(frameRange), numSample));

    fprintf('  Creating %d sample frame visualizations...\n', numSample);
    sampleStart = tic;

    for i = 1:numSample
        frameIdx = frameRange(sampleIndices(i));
        frame = loadFrameFromSource(frameSource, frameIdx);
        h = figure('Visible','off');
        imagesc(frame); colormap('gray'); axis image off;
        title(sprintf('Frame %d (%d pts)', frameIdx, sum(results.allLocalizedPoints(:,12) == frameIdx)));
        saveas(h, fullfile(sampleFramesDir, sprintf('sample_frame_%d.png', frameIdx)));
        close(h);
        clear frame; % Explicit memory cleanup
    end

    sampleTime = toc(sampleStart);
    fprintf('  Sample frames completed in %.3fs\n', sampleTime);

    % Max projections (optimized for memory and speed)
    outDir = fullfile(params.outputConfig.localizationDir, 'Projections');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    % Decide which point sets to visualize
    rawPts = results.allLocalizedPoints;
    if isfield(results, 'qualityFilteredPoints') && ~isempty(results.qualityFilteredPoints)
        qualityPts = results.qualityFilteredPoints;
    else
        qualityPts = rawPts;
    end
    finalPts = results.combinedPoints;

    % Projection options. Use every frame selected for localization; only the
    % spatial downsampling remains configurable for memory control.
    ds = getParam(params, 'projectionDownsample', 2); % Default 2x downsample
    maxProjFrames = numel(frameRange);

    fprintf('  Creating max intensity projections (downsample=%dx, max_frames=%d)...\n', ds, maxProjFrames);
    projStart = tic;

    % Single-pass multi-projection for efficiency
    visualizeMaxProjectionMulti(frameSource, frameRange, {rawPts(:,1:2), qualityPts(:,1:2), finalPts(:,1:2)}, ...
        {'Raw localized points', 'After quality filtering', 'Final points'}, ...
        {fullfile(outDir,'projection_before_filter.png'), fullfile(outDir,'projection_before_distance.png'), fullfile(outDir,'projection_final.png')}, ...
        imgInfo, ds, maxProjFrames);

    projTime = toc(projStart);
    fprintf('  Projections completed in %.3fs\n', projTime);

    vizTime = toc(vizStart);
    fprintf('All visualizations completed in %.3fs\n', vizTime);
    fprintf('Saved visualizations to: %s\n', outDir);
end

%% Single-pass multi-projection (memory efficient)
function visualizeMaxProjectionMulti(frameSource, frameRange, ptsSets, titleStrs, outFilePaths, imgInfo, downsampleFactor, maxProjFrames)
    % Create multiple projections in a single pass to minimize I/O
    if nargin < 8, maxProjFrames = 5000; end
    if nargin < 7, downsampleFactor = 1; end
    downsampleFactor = max(1, round(downsampleFactor));

    % Select temporal subset if needed
    F = numel(frameRange);
    if F > maxProjFrames
        selIdx = round(linspace(1, F, maxProjFrames));
        usedFrames = frameRange(selIdx);
        fprintf('    Using %d of %d frames for projection\n', maxProjFrames, F);
    else
        usedFrames = frameRange;
    end

    % Initialize projections with first frame
    f0 = usedFrames(1);
    fr0 = loadFrameFromSource(frameSource, f0);
    if downsampleFactor > 1
        fr0_ds = imresize(fr0, 1/downsampleFactor, 'bilinear');
    else
        fr0_ds = fr0;
    end

    numProj = length(ptsSets);
    projections = repmat({fr0_ds}, numProj, 1);
    clear fr0 fr0_ds; % Memory cleanup

    % Single pass through remaining frames
    fprintf('    Processing %d frames for projection...\n', length(usedFrames));
    for k = 2:numel(usedFrames)
        if mod(k, max(1, round(length(usedFrames)/10))) == 0
            fprintf('      Frame %d/%d\n', k, length(usedFrames));
        end

        fr = loadFrameFromSource(frameSource, usedFrames(k));
        if downsampleFactor > 1
            fr = imresize(fr, 1/downsampleFactor, 'bilinear');
        end

        % Update all projections with same frame
        for p = 1:numProj
            projections{p} = max(projections{p}, fr);
        end
        clear fr; % Explicit cleanup
    end

    % Generate and save each projection figure
    for p = 1:numProj
        createProjectionFigure(projections{p}, ptsSets{p}, titleStrs{p}, outFilePaths{p}, ...
            usedFrames, downsampleFactor);
    end

    clear projections; % Final cleanup
end

function createProjectionFigure(projection, pts_xy, titleStr, outFilePath, usedFrames, downsampleFactor)
    % Create and save a single projection figure

    % Prepare overlay coordinates
    if ~isempty(pts_xy)
        if downsampleFactor > 1
            pts_xy_ds = round(pts_xy ./ downsampleFactor);
        else
            pts_xy_ds = pts_xy;
        end
        % Clip to bounds
        xs = pts_xy_ds(:,1); ys = pts_xy_ds(:,2);
        valid = xs >= 1 & xs <= size(projection,2) & ys >= 1 & ys <= size(projection,1);
        xs = xs(valid); ys = ys(valid);
    else
        xs = []; ys = [];
    end

    % Create figure efficiently
    h = figure('Visible','off','Renderer','painters','Position',[100 100 800 600]);
    imagesc(double(projection)); colormap('gray'); axis image off; hold on;
    title(sprintf('%s (frames %d-%d, ds=%dx, %d pts)', titleStr, usedFrames(1), usedFrames(end), downsampleFactor, length(xs)), 'Interpreter','none');

    % Overlay points efficiently
    if ~isempty(xs)
        scatter(xs, ys, 3, 'r', 'filled', 'MarkerFaceAlpha', 0.7);
    end
    colorbar;

    % Save efficiently
    try
        saveas(h, outFilePath);
        [pathStr, name, ~] = fileparts(outFilePath);
        saveas(h, fullfile(pathStr, [name '.fig']));
    catch
        warning('Failed to save projection figure: %s', outFilePath);
    end
    close(h);
end

%% Function to apply quality filters to points
function filteredPoints = applyQualityFilters(points, FIL)
    % Extract filter parameters
    FIL_sgmx=FIL(1,1);      FIL_sgmy=FIL(1,2);    FIL_ellip=FIL(1,3);
    FIL_errx=FIL(1,4);      FIL_erry=FIL(1,5);    FIL_int=FIL(1,6);
    FIL_sgmxy=FIL(1,7);     FIL_amp=FIL(1,8);

    fprintf('\nApplying quality filters...\n');
    filterStart = tic;

    % Initialize with all points
    flt_new = points;
    numInitial = size(flt_new, 1);

    % Vectorized filtering (memory efficient, single pass)
    validMask = true(numInitial, 1);

    % sigmax filter in nm
    if FIL_sgmx == 1
        MIN_sgmx=FIL(2,1); MAX_sgmx=FIL(3,1);
        validMask = validMask & (flt_new(:,8) > MIN_sgmx & flt_new(:,8) < MAX_sgmx);
        fprintf('  Sigma X filter: %d points remain\n', sum(validMask));
    end

    % sigmay filter in nm
    if FIL_sgmy == 1
        MIN_sgmy=FIL(2,2); MAX_sgmy=FIL(3,2);
        validMask = validMask & (flt_new(:,9) > MIN_sgmy & flt_new(:,9) < MAX_sgmy);
        fprintf('  Sigma Y filter: %d points remain\n', sum(validMask));
    end

    % Ellipticity filter
    if FIL_ellip == 1
        MIN_ellip=FIL(2,3); MAX_ellip=FIL(3,3);
        validMask = validMask & (flt_new(:,10) > MIN_ellip & flt_new(:,10) < MAX_ellip);
        fprintf('  Ellipticity filter: %d points remain\n', sum(validMask));
    end

    % Errx filter
    if FIL_errx == 1
        MIN_errx=FIL(2,4); MAX_errx=FIL(3,4);
        validMask = validMask & (flt_new(:,17) > MIN_errx & flt_new(:,17) < MAX_errx);
        fprintf('  Error X filter: %d points remain\n', sum(validMask));
    end

    % Erry filter
    if FIL_erry == 1
        MIN_erry=FIL(2,5); MAX_erry=FIL(3,5);
        validMask = validMask & (flt_new(:,18) > MIN_erry & flt_new(:,18) < MAX_erry);
        fprintf('  Error Y filter: %d points remain\n', sum(validMask));
    end

    % Int filter
    if FIL_int == 1
        MIN_int=FIL(2,6); MAX_int=FIL(3,6);
        validMask = validMask & (flt_new(:,15) > MIN_int & flt_new(:,15) < MAX_int);
        fprintf('  Intensity filter: %d points remain\n', sum(validMask));
    end

    % sgmxy filter
    if FIL_sgmxy == 1
        MIN_sgmxy=FIL(2,7); MAX_sgmxy=FIL(3,7);
        sgmxy_vals = flt_new(:,8) .* flt_new(:,9);
        validMask = validMask & (sgmxy_vals > MIN_sgmxy & sgmxy_vals < MAX_sgmxy);
        fprintf('  Sigma X*Y filter: %d points remain\n', sum(validMask));
    end

    % amp filter
    if FIL_amp == 1
        MIN_amp=FIL(2,8); MAX_amp=FIL(3,8);
        validMask = validMask & (flt_new(:,13) > MIN_amp & flt_new(:,13) < MAX_amp);
        fprintf('  Amplitude filter: %d points remain\n', sum(validMask));
    end

    filteredPoints = flt_new(validMask, :);
    filterTime = toc(filterStart);
    fprintf('After quality filtering: %d points remain (%.1f%% kept, %.3fs)\n', ...
        size(filteredPoints, 1), 100*size(filteredPoints,1)/numInitial, filterTime);
end

%% Function to handle proximity between points
% Optimized proximity handling - choose algorithm based on dataset size
function processedPoints = handleProximity(points, threshold_distance, closePointsHandling, sortMethod, pixelSize)
    fprintf('\nHandling closely spaced points...\n');
    proximityStart = tic;

    % Check if we have any points to process
    if isempty(points)
        fprintf('Warning: No points to process for proximity handling.\n');
        processedPoints = [];
        return;
    end

    numInitial = size(points, 1);
    fprintf('  Processing %d points with threshold %.2f px\n', numInitial, threshold_distance);

    % --- SORTING STEP ---
    % Sort points based on the selected method before any processing.
    switch sortMethod
        case 'intensity'
            % Sort by intensity in descending order (highest first)
            [~, sortIdx] = sort(points(:, 15), 'descend');
            sortedPoints = points(sortIdx, :);
            fprintf('  Points sorted by intensity (descending).\n');
        case 'error'
            % Calculate total localization error and sort in ascending order (lowest first)
            totalError = sqrt(points(:, 17).^2 + points(:, 18).^2);
            [~, sortIdx] = sort(totalError, 'ascend');
            sortedPoints = points(sortIdx, :);
            fprintf('  Points sorted by localization error (ascending).\n');
        otherwise
            error('Invalid sort method specified for proximity handling.');
    end

    % Process points based on the selected handling method
    switch closePointsHandling
        case 'remove'
            % Simply remove all points that are too close to any other point
            processedPoints = removeClosePoints(sortedPoints, threshold_distance);
            fprintf('Proximity filtering: %d points remain\n', size(processedPoints, 1));

        case 'merge'
            % Two-step approach:
            % 1. First merge points that are likely the same molecule (subpixel distance)
            % 2. Then remove points that are still too close but likely different molecules

            % Define merge distance in nm (keep physical distance constant)
            % This represents ~1 PSF diameter to avoid merging genuinely different molecules
            subpixelMergeDistance_nm = 110; % Physical distance in nm (independent of camera resolution)
            fprintf('  Subpixel merge threshold: %.2f nm\n', subpixelMergeDistance_nm);
            subpixelMergeDistance_px = subpixelMergeDistance_nm / pixelSize;
            fprintf('  Step 1: Merging points within %.2f px (%.1f nm).\n', subpixelMergeDistance_px, subpixelMergeDistance_nm);

            % Group points that are within the subpixel merge distance
            mergedPoints = mergeClosePoints(sortedPoints, subpixelMergeDistance_px);
            fprintf('  After subpixel merging: %d points remain (from %d original points)\n', ...
                size(mergedPoints, 1), size(sortedPoints, 1));

            % Step 2: Apply distance thresholding to remove points that are still too close
            if isempty(mergedPoints)
                processedPoints = [];
                fprintf('  No points remain after subpixel merging.\n');
                return;
            end

            % Apply the same removal logic as in 'remove' case
            processedPoints = removeClosePoints(mergedPoints, threshold_distance);
            fprintf('  After distance thresholding: %d points remain\n', size(processedPoints, 1));
    end

    fprintf('After proximity handling: %d points remain\n', size(processedPoints, 1));
    proximityTime = toc(proximityStart);
    fprintf('After proximity handling: %d points remain (%.1f%% kept, %.3fs)\n', ...
        size(processedPoints, 1), 100*size(processedPoints,1)/numInitial, proximityTime);
end

%% Helper function to merge points that are likely the same molecule
function mergedPoints = mergeClosePoints(sortedPoints, mergeDistance_px)
    % This function keeps the "best" point (first in the sorted list) in a local
    % neighborhood and discards other points within 'mergeDistance_px'.

    numPoints = size(sortedPoints, 1);
    if numPoints == 0
        mergedPoints = [];
        return;
    end

    isKept = true(numPoints, 1);

    for i = 1:numPoints
        % If this point has already been discarded by a "better" point, skip it.
        if ~isKept(i)
            continue;
        end

        % This point is currently the best in its neighborhood. Find and discard any
        % "worse" (later in the list) points that are too close.
        currentPointCoords = sortedPoints(i, 1:2);

        for j = i + 1:numPoints
            % Skip points that have already been discarded.
            if ~isKept(j)
                continue;
            end

            neighborPointCoords = sortedPoints(j, 1:2);
            distance = sqrt(sum((currentPointCoords - neighborPointCoords).^2));

            % If the neighbor is too close, discard it in favor of the current "better" point.
            if distance < mergeDistance_px
                isKept(j) = false;
            end
        end
    end

    mergedPoints = sortedPoints(isKept, :);
end

%% Helper function to remove points that are too close to each other(keep the first one)
% Assumes input 'points' are already sorted by increasing localization error
function keptPoints = removeClosePoints(points, distanceThreshold_px)
    % This function identifies all points that are too close to any other point
    % and removes ALL of them, leaving only isolated, unambiguous points.

    numPoints = size(points, 1);
    isAmbiguous = false(numPoints, 1); % Logical array to track ambiguous points

    if numPoints < 2
        keptPoints = points;
        return;
    end

    % Use pdist2 for efficient pairwise distance calculation
    coords = points(:, 1:2);
    distMatrix = pdist2(coords, coords);

    % Set diagonal to infinity to ignore self-comparison
    distMatrix(1:numPoints+1:end) = inf;

    % Find points that have at least one neighbor closer than the threshold
    isAmbiguous = any(distMatrix < distanceThreshold_px, 2);

    % Keep only the points that were NOT marked as ambiguous
    keptPoints = points(~isAmbiguous, :);
end

