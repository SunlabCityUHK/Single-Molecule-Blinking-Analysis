function utils = DyeAnalysisUtils()
    % Return a structure with function handles to all utility functions
    utils.updateProgress = @updateProgress;
    utils.loadData = @loadData;
    utils.saveData = @saveData;
    utils.selectFrameRange = @selectFrameRange;
    utils.handleLocalization = @handleLocalization;
    utils.handleBlinkingAnalysis = @handleBlinkingAnalysis;
    utils.importBrightFieldROI = @importBrightFieldROI;
    utils.findDatasets = @findDatasets;
    utils.handleErrorWithFallback = @handleErrorWithFallback;
    utils.buildLookupConfig = @buildLookupConfig;
    utils.buildOutputConfig = @buildOutputConfig;
    utils.getImageSequenceInfo = @getImageSequenceInfo;
    utils.getUserAnalysisMode = @getUserAnalysisMode;
    utils.chooseBlinkingFrameRange = @chooseBlinkingFrameRange;
end

function config = buildLookupConfig(baseDir, datasetName)

    config = struct();

    % The main analysis folder is directly inside the dataset's parent directory.
    config.analysisDir = fullfile(baseDir, 'Analysis_Results');

    % Common data folders
    config.commonDataDir = fullfile(config.analysisDir, [datasetName, '_CommonData']);
    config.imageDataDir = fullfile(config.commonDataDir, 'ImageData');
    config.roiDataDir = fullfile(config.commonDataDir, 'ROI_Data');

    % Find all LOC and BCA folders for this dataset
    if exist(config.analysisDir, 'dir')
        config.locDirs = dir(fullfile(config.analysisDir, [datasetName, '_LOC_*']));
        config.bcaDirs = dir(fullfile(config.analysisDir, [datasetName, '_BCA_*']));
        config.fullAnalysisDirs = dir(fullfile(config.analysisDir, [datasetName, '_FULL_*']));
    else
        config.locDirs = [];
        config.bcaDirs = [];
        config.fullAnalysisDirs = [];
    end
end

function config = buildOutputConfig(baseDir, datasetName, analysisTag, runID, masterOutputDir)
    config = struct();

    % Define standard folder names
    runFolder = [datasetName, analysisTag, '_Run_', runID];
    commonFolder = [datasetName, '_CommonData'];

    % Check if a master output directory is specified (for multi-dataset BCA)
    if nargin > 4 && ~isempty(masterOutputDir)
        % SPECIAL CASE: All output goes to the master directory
        config.baseDir = masterOutputDir;
    else
        % STANDARD CASE: Output is at the same level as the input dataset.
        % 'baseDir' is the parent directory of the dataset, so this places
        % 'Analysis_Results' alongside the dataset folder/file.
        config.baseDir = fullfile(baseDir, 'Analysis_Results');
    end

    % --- Define all output paths based on the determined config.baseDir ---
    config.runDir = fullfile(config.baseDir, runFolder);
    config.commonDataDir = fullfile(config.baseDir, commonFolder);

    % Stage-specific directories
    config.localizationDir   = fullfile(config.runDir, '2_Localization');
    config.blinkingDir       = fullfile(config.runDir, '3_BlinkingAnalysis');
    config.visualizationDir  = fullfile(config.runDir, '4_Visualizations');
    config.statisticsDir     = fullfile(config.runDir, '5_Statistics');
    config.validatedPointsDir = fullfile(config.runDir, '6_ValidatedPoints');

    % Common data directories (shared across runs for a given dataset)
    config.imageDataDir  = fullfile(config.commonDataDir, 'ImageData');
    config.roiDataDir    = fullfile(config.commonDataDir, 'ROI_Data');
end

%% Logging
% updateProgress - Log progress and errors to file and console.
function updateProgress(logFile, step, details)
    fid = fopen(logFile, 'a');
    fprintf(fid, '[%s] %s: %s\n', char(datetime('now', 'Format', 'HH:mm:ss')), step, details);
    fclose(fid);
    fprintf('[%s] %s: %s\n', char(datetime('now', 'Format', 'HH:mm:ss')), step, details);
end

%% Data Loading
% Data Loading: keep loadData for results/ROIs but avoid using it to demand image_data for localization
function [data, loadedFromFile, loadedFilePath] = loadData(lookupConfig, dataName, params)
    loadedFromFile = false;
    data = [];
    possibleLocations = {};
    loadedFilePath = '';

    % Build search paths based on data type
    % Add the master output directory to the search path if it exists.
    % This is critical for finding results from previous multi-dataset runs.
    if isfield(params, 'masterOutputDir') && ~isempty(params.masterOutputDir) && exist(params.masterOutputDir, 'dir')
        possibleLocations{end+1} = params.masterOutputDir;
    end

    % Build standard search paths based on data type
    switch dataName
        case 'localization_results'
            for i = 1:length(lookupConfig.locDirs)
                if lookupConfig.locDirs(i).isdir
                    locDir = fullfile(lookupConfig.locDirs(i).folder, lookupConfig.locDirs(i).name, '2_Localization');
                    if ~any(strcmp(possibleLocations, locDir))
                        possibleLocations{end+1} = locDir;
                    end
                end
            end

            % Also search in full analysis folders (they contain localization results)
            for i = 1:length(lookupConfig.fullAnalysisDirs)
                if lookupConfig.fullAnalysisDirs(i).isdir
                    fullLocDir = fullfile(lookupConfig.fullAnalysisDirs(i).folder, lookupConfig.fullAnalysisDirs(i).name, '2_Localization');
                    if ~any(strcmp(possibleLocations, fullLocDir))
                        possibleLocations{end+1} = fullLocDir;
                    end
                    % Also check the run directory itself for consolidated results
                    fullRunDir = fullfile(lookupConfig.fullAnalysisDirs(i).folder, lookupConfig.fullAnalysisDirs(i).name);
                    if ~any(strcmp(possibleLocations, fullRunDir))
                        possibleLocations{end+1} = fullRunDir;
                    end
                end
            end

        case 'blinking_results'
            for i = 1:length(lookupConfig.bcaDirs)
                if lookupConfig.bcaDirs(i).isdir
                    blinkDir = fullfile(lookupConfig.bcaDirs(i).folder, lookupConfig.bcaDirs(i).name, '3_BlinkingAnalysis');
                    if ~any(strcmp(possibleLocations, blinkDir))
                        possibleLocations{end+1} = blinkDir;
                    end
                end
            end
            % Also search in full analysis folders (they contain blinking results)
            for i = 1:length(lookupConfig.fullAnalysisDirs)
                if lookupConfig.fullAnalysisDirs(i).isdir
                    fullBlinkDir = fullfile(lookupConfig.fullAnalysisDirs(i).folder, lookupConfig.fullAnalysisDirs(i).name, '3_BlinkingAnalysis');
                    if ~any(strcmp(possibleLocations, fullBlinkDir))
                        possibleLocations{end+1} = fullBlinkDir;
                    end
                    % Also check the run directory itself for consolidated results
                    fullRunDir = fullfile(lookupConfig.fullAnalysisDirs(i).folder, lookupConfig.fullAnalysisDirs(i).name);
                    if ~any(strcmp(possibleLocations, fullRunDir))
                        possibleLocations{end+1} = fullRunDir;
                    end
                end
            end

        case 'MRB'
            possibleLocations{end+1} = lookupConfig.roiDataDir;
    end

    % --- DEBUG PRINT ---
    fprintf('[DEBUG] Searching for %s in the following locations:\n', dataName);
    for i = 1:length(possibleLocations)
        fprintf('[DEBUG]   %s\n', possibleLocations{i});
    end

    % --- Search for files ---
    foundFiles = [];
    for i = 1:length(possibleLocations)
        location = possibleLocations{i};
        if ~exist(location, 'dir')
            fprintf('[DEBUG]   Directory does not exist: %s\n', location);
            continue;
        end

        % Try to find files matching the data type
        switch dataName
            case 'localization_results'
                files = dir(fullfile(location, 'localization_results*.mat'));
            case 'blinking_results'
                files = dir(fullfile(location, 'blinking_results*.mat'));
            case 'MRB'
                files = dir(fullfile(location, 'localization_ROIs*.mat'));
                if isempty(files)
                    files = dir(fullfile(location, 'MRB*.mat'));
                end
            otherwise
                files = dir(fullfile(location, [dataName, '*.mat']));
        end

        % Fallback: any .mat file
        if isempty(files)
            files = dir(fullfile(location, '*.mat'));
        end

        if isempty(files)
            fprintf('[DEBUG]   No files found in: %s\n', location);
        else
            fprintf('[DEBUG]   Found files in %s:\n', location);
            for f = 1:numel(files)
                fprintf('[DEBUG]     %s\n', fullfile(files(f).folder, files(f).name));
                files(f).fullpath = fullfile(files(f).folder, files(f).name);
                files(f).location = location;
            end
            foundFiles = [foundFiles; files];
        end
    end

    % --- File selection logic ---
    if isempty(foundFiles)
        if isfield(params, 'progressLogFile')
            updateProgress(params.progressLogFile, 'Data Loading', sprintf('No %s found in any location', dataName));
        end
        fprintf('[DEBUG] No %s found in any location.\n', dataName);
        return;
    elseif numel(foundFiles) == 1
        chosenFile = foundFiles(1).fullpath;
    else
        fileList = cellfun(@(f,l) sprintf('%s (in %s)', f, l), {foundFiles.name}, {foundFiles.location}, 'UniformOutput', false);
        [idx, tf] = listdlg('PromptString', sprintf('Select %s file to load:', dataName), ...
                            'SelectionMode', 'single', ...
                            'ListString', fileList, ...
                            'ListSize', [600 300]);
        if ~tf
            if isfield(params, 'progressLogFile')
                updateProgress(params.progressLogFile, 'Data Loading', sprintf('User canceled file selection for %s.', dataName));
            end
            fprintf('[DEBUG] User canceled file selection for %s.\n', dataName);
            return;
        end
        chosenFile = foundFiles(idx).fullpath;
    end

    % --- Load the file ---
    try
        loadedData = load(chosenFile);
        fprintf('[DEBUG] Loaded file: %s\n', chosenFile);
        fprintf('[DEBUG] Variables in file: %s\n', strjoin(fieldnames(loadedData), ', '));

        % Try the requested variable name
        if isfield(loadedData, dataName)
            data = loadedData.(dataName);
            fprintf('[DEBUG] Using variable: %s\n', dataName);
        % Try common alternatives
        elseif strcmp(dataName, 'localization_results') && isfield(loadedData, 'locResults')
            data = loadedData.locResults;
            fprintf('[DEBUG] Using variable: locResults\n');
        elseif strcmp(dataName, 'blinking_results') && isfield(loadedData, 'results')
            data = loadedData.results;
            fprintf('[DEBUG] Using variable: results (blinking_results)\n');
        elseif strcmp(dataName, 'MRB') && isfield(loadedData, 'MRB')
            data = loadedData.MRB;
            fprintf('[DEBUG] Using variable: MRB\n');
        else
            data = loadedData;
            fprintf('[DEBUG] No matching variable found, returning loaded struct.\n');
        end

        if isempty(data)
            fprintf('[DEBUG] Loaded data is EMPTY.\n');
        else
            fprintf('[DEBUG] Loaded data type: %s\n', class(data));
            if isnumeric(data) || islogical(data)
                fprintf('[DEBUG] Loaded data size: %s\n', mat2str(size(data)));
            elseif isstruct(data)
                fprintf('[DEBUG] Loaded struct fields: %s\n', strjoin(fieldnames(data), ', '));
            end
        end

        loadedFilePath = chosenFile;
        loadedFromFile = true;
        if isfield(params, 'progressLogFile')
            updateProgress(params.progressLogFile, 'Data Loading', sprintf('Loaded %s from %s', dataName, chosenFile));
        end
    catch ME
        if isfield(params, 'progressLogFile')
            updateProgress(params.progressLogFile, 'Warning', sprintf('Error loading %s: %s', chosenFile, ME.message));
        end
        fprintf('[DEBUG] Exception thrown while loading: %s\n', ME.message);
    end
end

%% User prompts / utilities
function mode = getUserAnalysisMode()
    % GETUSERANALYSISMODE Centralized prompt for analysis mode (can be stubbed for headless)
    options = {'Localization Only', 'Bleach Curve Analysis Only', 'Full analysis'};
    [s, tf] = listdlg('PromptString', 'Select analysis mode:', 'SelectionMode', 'single', ...
        'ListString', options, 'Name', 'Analysis Mode', 'ListSize', [360 120]);
    if ~tf || isempty(s)
        error('No analysis mode selected. Analysis canceled.');
    end
    mode = options{s};
end

%% Helper: centralized blinking frame-range chooser
function params = chooseBlinkingFrameRange(params, analysisMode)

    if nargin < 2, analysisMode = 'Bleach Curve Analysis Only'; end
    if ~ismember(analysisMode, {'Bleach Curve Analysis Only', 'Full analysis'})
        return;
    end

    % If noninteractive, ensure sensible defaults and return
    if isfield(params, 'noninteractive') && params.noninteractive
        if ~isfield(params, 'blinkingFrameRangeOption') || isempty(params.blinkingFrameRangeOption)
            params.blinkingFrameRangeOption = 'Last N';
        end
        if strcmp(params.blinkingFrameRangeOption, 'Last N') && (~isfield(params,'blinkingLastNFrames') || isempty(params.blinkingLastNFrames))
            params.blinkingLastNFrames = 5000;
        end
        return;
    end

    % Interactive chooser
    options = {'Use localization frame range', 'Use full image frame range', 'Use last N frames', 'Select start/end frame'};
    [sel, ok] = listdlg('PromptString', 'Select frame range for blinking analysis:', ...
                        'SelectionMode', 'single', 'ListString', options, ...
                        'Name', 'Blinking Frame Range', 'ListSize', [420 120]);
    if ~ok || isempty(sel)
        error('No frame range option selected. Analysis canceled.');
    end

    choice = options{sel};
    switch choice
        case 'Use localization frame range'
            params.blinkingFrameRangeOption = 'From Localization';
        case 'Use full image frame range'
            params.blinkingFrameRangeOption = 'Full';
        case 'Use last N frames'
            params.blinkingFrameRangeOption = 'Last N';
            defaultN = getFieldOrDefault(params, 'blinkingLastNFrames', 5000);
            answ = inputdlg({'Enter number of last frames to analyze:'}, 'Last N Frames', [1 40], {num2str(defaultN)});
            if isempty(answ), error('Number of frames not provided.'); end
            params.blinkingLastNFrames = max(1, round(str2double(answ{1})));
        case 'Select start/end frame'
            params.blinkingFrameRangeOption = 'Manual';
            defStart = getFieldOrDefault(params, 'blinkingManualStartFrame', 1);
            imageInfo = getFieldOrDefault(params, 'imageInfo', struct('numFrames', 1000));
            defEnd = getFieldOrDefault(params, 'blinkingManualEndFrame', min(1000, imageInfo.numFrames));
            answ = inputdlg({'Start frame:', 'End frame:'}, 'Manual Frame Range', [1 40], {num2str(defStart), num2str(defEnd)});
            if isempty(answ), error('Frame range not provided.'); end
            params.blinkingManualStartFrame = max(1, round(str2double(answ{1})));
            params.blinkingManualEndFrame   = max(params.blinkingManualStartFrame, round(str2double(answ{2})));
    end
end
function value = getFieldOrDefault(data, fieldName, defaultValue)
    if isfield(data, fieldName) && ~isempty(data.(fieldName))
        value = data.(fieldName);
    else
        value = defaultValue;
    end
end

%% Frame Range Selection
% selectFrameRange - Prompt user to select frame range for analysis.
function [startFrame, endFrame] = selectFrameRange(maxFrames, defaultStart, defaultEnd, prompt, title)
    frameSelectionChoice = questdlg('How would you like to select frames?', ...
        'Frame Selection', 'All frames', 'Specific range', 'All frames');

    startFrame = defaultStart;
    endFrame = defaultEnd;

    if strcmp(frameSelectionChoice, 'Specific range')
        prompt = {sprintf('Start frame (min: 1):'), ...
                  sprintf('End frame (max: %d):', maxFrames)};
        dims = [1 50];
        defaultInput = {num2str(defaultStart), num2str(defaultEnd)};
        answer = inputdlg(prompt, title, dims, defaultInput);

        if ~isempty(answer)
            userStartFrame = str2double(answer{1});
            if ~isnan(userStartFrame) && userStartFrame >= 1 && userStartFrame <= maxFrames
                startFrame = userStartFrame;
            end

            userEndFrame = str2double(answer{2});
            if ~isnan(userEndFrame) && userEndFrame >= startFrame && userEndFrame <= maxFrames
                endFrame = userEndFrame;
            end
        end
    end
end

function info = getImageSequenceInfo(dataPath)
    % Inspect image source (folder of tiffs, single tiff stack, or ND2) without loading full stack.
    % Returns struct with fields: height, width, numFrames, fileType
    if isfolder(dataPath)
        % folder of TIFFs
        tifs = dir(fullfile(dataPath, '*.tif'));
        tifs = [tifs; dir(fullfile(dataPath, '*.tiff'))];
        if isempty(tifs)
            error('No TIFF files found in folder: %s', dataPath);
        end
        % sort by name
        [~, idx] = sort({tifs.name});
        tifs = tifs(idx);
        info.fileType = 'tiff_folder';
        info.numFrames = numel(tifs);
        sample = imfinfo(fullfile(tifs(1).folder, tifs(1).name));
        info.height = sample.Height;
        info.width = sample.Width;
    elseif isfile(dataPath)
        [~,~,ext] = fileparts(dataPath);
        ext = lower(ext);
        if strcmp(ext, '.nd2')
            if exist('bfGetReader', 'file')
                r = bfGetReader(dataPath);
                info.numFrames = r.getImageCount();
                omeMeta = r.getMetadataStore();
                info.height = r.getSizeY();
                info.width = r.getSizeX();
                info.fileType = 'nd2';
                r.close();
            else
                error('ND2 file support requires Bio-Formats (bfGetReader) on the path');
            end
        elseif strcmp(ext, '.tif') || strcmp(ext, '.tiff')
            fi = imfinfo(dataPath);
            info.numFrames = numel(fi);
            info.height = fi(1).Height;
            info.width = fi(1).Width;
            info.fileType = 'tiff_stack';
        else
            error('Unsupported file type: %s', ext);
        end
    else
        error('Data path is neither a file nor a folder: %s', dataPath);
    end
end

%% ROI Handling

% importBrightFieldROI - User interface for drawing ROIs on a bright field image.
function [MRB, brightFieldImage, allMasks] = importBrightFieldROI(params)

    % Ask user to select a bright field image
    [fileName, filePath] = uigetfile({'*.tif;*.tiff', 'TIFF Images (*.tif, *.tiff)'}, ...
        'Select Bright Field Image', params.baseDir);

    if fileName == 0
        % User canceled, return empty MRB
        MRB = {};
        return;
    end

    % Load the bright field image
    brightFieldImage = imread(fullfile(filePath, fileName));

    % Display the image for ROI selection
    hFig = figure('Name', 'Draw ROIs for Localization', 'Position', [100, 100, 800, 600]);
    hAx = axes('Parent', hFig);
    imshow(brightFieldImage, [], 'Parent', hAx);
    title('Draw ROIs for localization. Double-click to finish each ROI.');

    % Initialize ROI storage
    roiCount = 0;
    MRB = cell(1,1);
    allMasks = false(size(brightFieldImage));
    roiHandles = struct('line', {}, 'label', {}, 'mask', {}, 'active', {});

    % Flag to control when to close the figure
    isFinished = false;

    % Add buttons for control
    uicontrol('Style', 'pushbutton', 'String', 'Add ROI', ...
        'Position', [10 10 100 30], ...
        'Callback', @addROI);
    uicontrol('Style', 'pushbutton', 'String', 'Finish', ...
        'Position', [120 10 100 30], ...
        'Callback', @finishROIs);
    uicontrol('Style', 'pushbutton', 'String', 'Clear All', ...
        'Position', [230 10 100 30], ...
        'Callback', @clearAllROIs);

    % Callback for adding new ROI
    function addROI(~,~)
        try
            h = imfreehand(hAx);
            if isempty(h)
                return;
            end

            % Create a position callback that will be triggered when the ROI is modified
            addNewPositionCallback(h, @(p) updatePosition(h));

            % Create a custom double-click listener
            set(hFig, 'WindowButtonDownFcn', @(src,evt)checkDoubleClick(h));

            % Wait without using the problematic wait() function
            while isvalid(h) && ~isempty(h)
                drawnow limitrate;
                pause(0.05);
            end

        catch ME
            fprintf('Error in ROI creation: %s\n', ME.message);
            if exist('h', 'var') && isvalid(h)
                delete(h);
            end
        end
    end

    % Helper function to handle double-click events
    function checkDoubleClick(h)
        persistent lastClick
        persistent clickCount

        if isempty(lastClick)
            lastClick = tic;
            clickCount = 1;
        else
            timeDiff = toc(lastClick);
            if timeDiff < 0.3  % 300ms threshold for double-click
                clickCount = clickCount + 1;
                if clickCount == 2
                    % Double-click detected, process the ROI
                    processROI(h);
                    % Reset click tracking
                    lastClick = [];
                    clickCount = 0;
                    % Reset the window button function
                    set(hFig, 'WindowButtonDownFcn', []);
                end
            else
                % Too much time has passed, reset counter
                clickCount = 1;
            end
            lastClick = tic;
        end
    end

    % Helper function to process ROI after completion
    function processROI(h)
        try
            if ~isvalid(h)
                return;
            end

            % Get the position
            pos = getPosition(h);

            % Check if ROI is valid (at least 3 points)
            if size(pos, 1) < 3
                delete(h);
                return;
            end

            % Create mask using poly2mask for robustness
            mask = poly2mask(pos(:,1), pos(:,2), size(brightFieldImage,1), size(brightFieldImage,2));
            [y, x] = find(mask);

            % Check if mask is valid
            if isempty(x) || isempty(y)
                delete(h);
                return;
            end

            roiCount = roiCount + 1;

            % Store coordinates in MRB
            MRB{roiCount,1} = [x, y];
            allMasks = allMasks | mask;

            % Draw boundary
            hold(hAx, 'on');
            roiLine = plot(hAx, pos(:,1), pos(:,2), 'g', 'LineWidth', 2);

            % Add label
            centroid = mean(pos);
            roiLabel = text(hAx, centroid(1), centroid(2), sprintf('ROI %d', roiCount), ...
                'Color', 'green', 'FontWeight', 'bold', 'FontSize', 12);

            % Create context menu for deletion
            cmenu = uicontextmenu(hFig);
            uimenu(cmenu, 'Label', 'Delete ROI', 'Callback', {@deleteROI, roiCount});
            roiLine.UIContextMenu = cmenu;

            % Store handles for later management
            roiHandles(roiCount).line = roiLine;
            roiHandles(roiCount).label = roiLabel;
            roiHandles(roiCount).mask = mask;
            roiHandles(roiCount).active = true;

            % Clean up
            delete(h);

        catch ME
            fprintf('Error processing ROI: %s\n', ME.message);
            if exist('h', 'var') && isvalid(h)
                delete(h);
            end
        end
    end

    % Helper function to update ROI position
    function updatePosition(h)
        % This function will be called when the ROI is being modified
        if isvalid(h)
            % You can add additional handling here if needed
            drawnow limitrate;
        end
    end

    % Callback for deleting ROI
    function deleteROI(~, ~, roiIdx)
        try
            if roiIdx <= length(roiHandles) && isfield(roiHandles, 'active') && roiHandles(roiIdx).active
                % Delete graphics objects if they're valid
                if isfield(roiHandles(roiIdx), 'line') && isvalid(roiHandles(roiIdx).line)
                    delete(roiHandles(roiIdx).line);
                end

                if isfield(roiHandles(roiIdx), 'label') && isvalid(roiHandles(roiIdx).label)
                    delete(roiHandles(roiIdx).label);
                end

                % Mark as inactive
                roiHandles(roiIdx).active = false;

                % Update combined mask
                allMasks = false(size(brightFieldImage));
                for i = 1:length(roiHandles)
                    if isfield(roiHandles(i), 'active') && roiHandles(i).active
                        allMasks = allMasks | roiHandles(i).mask;
                    end
                end

                % Update MRB cell array
                MRB{roiIdx} = [];
            end
        catch ME
            fprintf('Error deleting ROI: %s\n', ME.message);
        end
    end

    % Callback for clearing all ROIs
    function clearAllROIs(~,~)
        try
            % Delete all ROI graphics
            for i = 1:length(roiHandles)
                if isfield(roiHandles(i), 'active') && roiHandles(i).active
                    if isfield(roiHandles(i), 'line') && isvalid(roiHandles(i).line)
                        delete(roiHandles(i).line);
                    end
                    if isfield(roiHandles(i), 'label') && isvalid(roiHandles(i).label)
                        delete(roiHandles(i).label);
                    end
                    roiHandles(i).active = false;
                end
            end

            % Reset variables
            roiCount = 0;
            MRB = cell(1,1);
            allMasks = false(size(brightFieldImage));
            roiHandles = struct('line', {}, 'label', {}, 'mask', {}, 'active', {});

            % Refresh display
            cla(hAx);
            imshow(brightFieldImage, [], 'Parent', hAx);
            title('Draw ROIs for localization. Double-click to finish each ROI.');
        catch ME
            fprintf('Error clearing ROIs: %s\n', ME.message);
        end
    end

    % Callback for finishing ROI drawing
    function finishROIs(~,~)
        try
            % Count active ROIs
            activeCount = 0;
            for i = 1:length(roiHandles)
                if isfield(roiHandles(i), 'active') && roiHandles(i).active
                    activeCount = activeCount + 1;
                end
            end

            % Create new cell array for valid ROIs
            cleanMRB = cell(activeCount, 1);
            validIdx = 1;

            % Copy only active ROIs
            for i = 1:length(roiHandles)
                if isfield(roiHandles(i), 'active') && roiHandles(i).active && ~isempty(MRB{i})
                    cleanMRB{validIdx} = MRB{i};
                    validIdx = validIdx + 1;
                end
            end

            MRB = cleanMRB;

            % Close figure
            delete(hFig);
        catch ME
            fprintf('Error finishing ROIs: %s\n', ME.message);
            % Ensure figure is closed even if there's an error
            if isvalid(hFig)
                delete(hFig);
            end
        end
    end

    % Set figure close request function to use the Finish button
    set(hFig, 'CloseRequestFcn', @finishROIs);

    % Wait for user to finish by clicking the Finish button
    waitfor(hFig);

    % If no ROIs were drawn or all were deleted, create default ROI
    if isempty(MRB) || all(cellfun(@isempty, MRB))
        [height, width] = size(brightFieldImage);
        [X, Y] = meshgrid(1:width, 1:height);
        MRB = {[X(:), Y(:)]};
        allMasks = true(size(brightFieldImage)); % Full image mask
        fprintf('No valid ROIs remain. Created default ROI covering the entire image.\n');
    else
        fprintf('Created %d ROIs for localization.\n', length(MRB));
    end
end

function roiMask = createRoiMaskFromMRB(MRB, imageSize, dil_sz)
    % Initialize mask with zeros (no ROIs)
    roiMask = false(imageSize(1:2));

    % Add each ROI to the mask
    for r = 1:size(MRB, 1)
        if ~isempty(MRB{r,1})
            % Create individual ROI mask
            gridd = false(size(roiMask));
            gridd(sub2ind(size(gridd), MRB{r,1}(:,2), MRB{r,1}(:,1))) = 1;

            % Fill holes and dilate
            grid1 = imfill(gridd, 'holes');
            se1 = strel('disk', dil_sz);
            grid2 = imdilate(grid1, se1);

            % Add to combined mask
            roiMask = roiMask | grid2;
        end
    end

    % Print coverage information
    roiCoverage = sum(roiMask(:)) / numel(roiMask) * 100;
    fprintf('Created ROI mask covering %.2f%% of the image area\n', roiCoverage);
end

%% Localization

% Modify handleLocalization signature and logic to accept dataSource (path) instead of in-memory imageData
function [locResults, localizationFrames] = handleLocalization(dataSource, params)
    progressLogFile = params.progressLogFile;

    % Get image info without loading
    try
        if ischar(dataSource) || isstring(dataSource)
            imgInfo = getImageSequenceInfo(char(dataSource));
        else
            imgInfo.height = size(dataSource,1);
            imgInfo.width = size(dataSource,2);
            imgInfo.numFrames = size(dataSource,3);
        end
    catch ME
        error('Cannot read image source info: %s', ME.message);
    end

    % ROI handling
    if ~isfield(params, 'roiMask') || isempty(params.roiMask)
        [mrbData, mrbLoaded] = loadData(params.lookupConfig, 'MRB', params);
        if mrbLoaded
            params.MRB = mrbData;
            params.roiMask = createRoiMaskFromMRB(params.MRB, [imgInfo.height, imgInfo.width], params.dil_sz);
            updateProgress(progressLogFile, 'ROI', 'Loaded existing ROIs.');
        else
            useROI = questdlg('Define regions of interest (ROIs)?', 'ROI Selection', 'Yes', 'No, analyze entire image', 'No, analyze entire image');
            if strcmp(useROI, 'Yes')
                singleFrame = loadSingleFrameFromSource(dataSource, 1);
                params.brightFieldImage = singleFrame;
                [params.MRB, ~, params.roiMask] = importBrightFieldROI(params);
                if ~isempty(params.MRB)
                    saveData(params.MRB, params.outputConfig, 'MRB', params);
                end
            else
                params.roiMask = true(imgInfo.height, imgInfo.width);
                updateProgress(progressLogFile, 'ROI', 'User chose to analyze entire image.');
            end
        end
    end

    % Frame range selection
    [startFrame, endFrame] = selectFrameRange(imgInfo.numFrames, 1, imgInfo.numFrames, 'Frame Range Selection', 'Localization Frame Range');
    localizationFrames = startFrame:endFrame;
    updateProgress(progressLogFile, 'Frame Selection', sprintf('Using frame range %d to %d', startFrame, endFrame));

    % Speed mode
    speedMode = false;
    if isfield(params, 'speedMode') && params.speedMode
        speedMode = true;
        updateProgress(progressLogFile, 'Speed Mode', 'Speed optimizations enabled');
    end

    % Call performLocalization
    locResults = performLocalization(dataSource, params, localizationFrames, speedMode);

    % Save results
    saveData(locResults, params.outputConfig, 'localization_results', params);
    updateProgress(progressLogFile, 'Step 2', 'Saved localization results');

    % Log results
    if isfield(locResults, 'combinedPoints')
        spotCount = size(locResults.combinedPoints, 1);
    else
        spotCount = 0;
    end
    updateProgress(progressLogFile, 'Step 2', sprintf('Localized %d spots in frames %d-%d', spotCount, min(localizationFrames), max(localizationFrames)));
end

% helper to load single frame from a dataSource (file/folder)
function frame = loadSingleFrameFromSource(dataSource, frameIdx)
    if ischar(dataSource) || isstring(dataSource)
        fp = char(dataSource);
        if isfolder(fp)
            tifs = dir(fullfile(fp, '*.tif')); tifs = [tifs; dir(fullfile(fp, '*.tiff'))];
            [~, idx] = sort({tifs.name});
            tifs = tifs(idx);
            frame = imread(fullfile(tifs(frameIdx).folder, tifs(frameIdx).name));
        else
            [~,~,ext] = fileparts(fp);
            ext = lower(ext);
            if strcmp(ext, '.nd2') && exist('bfGetReader', 'file')
                r = bfGetReader(fp);
                frame = bfGetPlane(r, frameIdx);
                r.close();
            else
                % TIFF stack
                frame = imread(fp, frameIdx);
            end
        end
    else
        % in-memory stack
        frame = dataSource(:,:,frameIdx);
    end
end

%% Blinking Analysis
% handleBlinkingAnalysis - Complete blinking analysis workflow, including data loading.
% Function to handle blinking analysis with different methods
function [blinkResults, performNewAnalysis] = handleBlinkingAnalysis(dataSource, locResults, params)
    progressLogFile = params.progressLogFile;
    performNewAnalysis = true;

    % Determine analysis frame range
    switch params.blinkingFrameRangeOption
        case 'From Localization'
            if isfield(locResults, 'frameRange') && ~isempty(locResults.frameRange)
                params.analysisFrameRange = locResults.frameRange;
                updateProgress(progressLogFile, 'Frame Selection', ...
                    sprintf('Using localization frames: %d to %d', min(params.analysisFrameRange), max(params.analysisFrameRange)));
            else
                error('No frame range found in localization results');
            end

        case 'Last N'
            if ischar(dataSource) || isstring(dataSource)
                imgInfo = getImageSequenceInfo(char(dataSource));
                totalFrames = imgInfo.numFrames;
            else
                totalFrames = size(dataSource, 3);
            end

            lastNFrames = params.blinkingLastNFrames;
            startFrame = max(1, totalFrames - lastNFrames + 1);
            params.analysisFrameRange = startFrame:totalFrames;
            updateProgress(progressLogFile, 'Frame Selection', ...
                sprintf('Using last %d frames: %d to %d', lastNFrames, startFrame, totalFrames));

        case 'Manual'
            startFrame = max(1, params.blinkingManualStartFrame);
            endFrame = params.blinkingManualEndFrame;
            params.analysisFrameRange = startFrame:endFrame;
            updateProgress(progressLogFile, 'Frame Selection', ...
                sprintf('Using manual range: %d to %d', startFrame, endFrame));

        case 'Full'
            if ischar(dataSource) || isstring(dataSource)
                imgInfo = getImageSequenceInfo(char(dataSource));
                params.analysisFrameRange = 1:imgInfo.numFrames;
            else
                params.analysisFrameRange = 1:size(dataSource, 3);
            end
            updateProgress(progressLogFile, 'Frame Selection', sprintf('Using full range: 1 to %d', length(params.analysisFrameRange)));
    end

    % Load only required frames for blinking analysis (with memory-aware fallback)
    if ischar(dataSource) || isstring(dataSource)
        sourcePath = char(dataSource);
        imgInfo = getImageSequenceInfo(sourcePath);

        maxBlinkingLoadGB = 2.0;
        if isfield(params, 'maxBlinkingLoadGB') && ~isempty(params.maxBlinkingLoadGB)
            maxBlinkingLoadGB = params.maxBlinkingLoadGB;
        end

        % Conservative estimate assumes uint16 stack in memory.
        estimatedBytes = double(imgInfo.height) * double(imgInfo.width) * double(length(params.analysisFrameRange)) * 2;
        estimatedGB = estimatedBytes / (1024^3);

        if estimatedGB > maxBlinkingLoadGB
            updateProgress(progressLogFile, 'Image Loading', sprintf('Estimated stack size %.2f GB exceeds limit %.2f GB. Switching to streaming mode.', estimatedGB, maxBlinkingLoadGB));
            if strcmpi(strtrim(params.validationMode), 'manual')
                params.validationMode = 'auto';
                updateProgress(progressLogFile, 'Validation', 'Switched validationMode from manual to auto for low-memory streaming mode.');
            end
            imageData = sourcePath; % analyzeBlinkingFromImage will stream from path
        else
            updateProgress(progressLogFile, 'Image Loading', 'Loading frames for blinking analysis...');
            try
                imageData = loadFramesForBlinking(sourcePath, params.analysisFrameRange);
                updateProgress(progressLogFile, 'Image Loading', sprintf('Loaded %d frames', size(imageData, 3)));
            catch ME
                if contains(lower(ME.message), 'out of memory') || contains(ME.message, '内存不足')
                    updateProgress(progressLogFile, 'Image Loading', 'Out-of-memory while loading frames. Retrying in streaming mode.');
                    if strcmpi(strtrim(params.validationMode), 'manual')
                        params.validationMode = 'auto';
                        updateProgress(progressLogFile, 'Validation', 'Switched validationMode from manual to auto for low-memory streaming mode.');
                    end
                    imageData = sourcePath;
                else
                    rethrow(ME);
                end
            end
        end
    else
        imageData = dataSource(:, :, params.analysisFrameRange);
    end

    % Perform blinking analysis
    updateProgress(progressLogFile, 'Blinking Analysis', 'Starting analysis...');
    blinkResults = analyzeBlinkingFromImage(locResults, params, imageData);

    % Save results
    saveData(blinkResults, params.outputConfig, 'blinking_results', params);
    params.loadedBlinkResultsFile = fullfile(params.outputConfig.blinkingDir, 'blinking_results.mat');

    updateProgress(progressLogFile, 'Blinking Analysis', 'Completed analysis');
end

% Helper function to load only required frames
function imageData = loadFramesForBlinking(dataPath, frameRange)
    if isfolder(dataPath)
        tifs = dir(fullfile(dataPath, '*.tif*'));
        [~, idx] = sort({tifs.name});
        tifs = tifs(idx);

        % Load only required frames
        firstFrame = imread(fullfile(tifs(1).folder, tifs(1).name));
        imageData = zeros(size(firstFrame, 1), size(firstFrame, 2), length(frameRange), 'like', firstFrame);

        for i = 1:length(frameRange)
            frameIdx = frameRange(i);
            if frameIdx <= length(tifs)
                imageData(:, :, i) = imread(fullfile(tifs(frameIdx).folder, tifs(frameIdx).name));
            end
        end
    else
        [~,~,ext] = fileparts(dataPath);
        if strcmpi(ext, '.nd2') && exist('bfGetReader', 'file')
            r = bfGetReader(dataPath);
            firstFrame = bfGetPlane(r, frameRange(1));
            imageData = zeros(size(firstFrame, 1), size(firstFrame, 2), length(frameRange), 'like', firstFrame);

            for i = 1:length(frameRange)
                imageData(:, :, i) = bfGetPlane(r, frameRange(i));
            end
            r.close();
        else
            % TIFF stack
            info = imfinfo(dataPath);
            firstFrame = imread(dataPath, frameRange(1));
            imageData = zeros(size(firstFrame, 1), size(firstFrame, 2), length(frameRange), 'like', firstFrame);

            for i = 1:length(frameRange)
                imageData(:, :, i) = imread(dataPath, frameRange(i));
            end
        end
    end
end

%% Dataset Search
% findDatasets - Recursively find datasets (TIFF/ND2) in a directory.
function datasetPaths = findDatasets(baseDir)
    % Initialize cell array for dataset paths
    datasetPaths = {};

    % Get all items in the directory
    items = dir(baseDir);

    % Process each item
    for i = 1:length(items)
        if strcmp(items(i).name, '.') || strcmp(items(i).name, '..')
            continue;
        end

        fullPath = fullfile(items(i).folder, items(i).name);

        if items(i).isdir
            % Check if this directory contains analysis results
            if contains(items(i).name, '_Run_') || ...
               contains(items(i).name, '_CommonData')
                continue; % Skip analysis results directories
            end

            % Check if this directory contains TIFF files
            tiffFiles = dir(fullfile(fullPath, '*.tif'));
            tiffFiles = [tiffFiles; dir(fullfile(fullPath, '*.tiff'))];

            % Add as dataset if it contains TIFFs
            if ~isempty(tiffFiles)
                % This is a valid TIFF sequence folder
                datasetPaths = [datasetPaths(:); {fullPath}];
            end

            % Recursively search subdirectories
            subPaths = findDatasets(fullPath);
            if ~isempty(subPaths)
                if ~iscell(subPaths)
                    subPaths = {subPaths};
                end
                datasetPaths = [datasetPaths(:); subPaths(:)];
            end
        else
            % Only check for ND2 files, completely ignore individual TIFF files
            [~, ~, ext] = fileparts(items(i).name);
            if strcmpi(ext, '.nd2')
                if ~any(strcmp(datasetPaths, fullPath))
                    datasetPaths = [datasetPaths(:); {fullPath}];
                end
            end
        end
    end

    % Ensure output is a column cell array
    datasetPaths = datasetPaths(:);
end

%% Results Saving
function saveData(data, outputConfig, dataType, params)

    % Determine output directory and filename based on data type
    switch dataType
        case 'image_data'
            % Image data goes to CommonData folder
            directory = outputConfig.imageDataDir;
            filename = ['image_data_', params.timestamp, '.mat'];
            varName = 'imageData';

            % Include metadata if available
            if isfield(params, 'metadata')
                metadata = params.metadata;
                save_with_metadata = true;
            else
                save_with_metadata = false;
            end

        case 'localization_results'
            directory = outputConfig.localizationDir;

            % ENHANCEMENT: Add frame range to localization results filename
            if isfield(data, 'frameRange') && ~isempty(data.frameRange)
                frameRangeStr = sprintf('FR%d-%d', min(data.frameRange), max(data.frameRange));
                filename = sprintf('localization_results_%s.mat', frameRangeStr);
            elseif isfield(params, 'localizationFrames') && ~isempty(params.localizationFrames)
                frameRangeStr = sprintf('FR%d-%d', min(params.localizationFrames), max(params.localizationFrames));
                filename = sprintf('localization_results_%s.mat', frameRangeStr);
            else
                % Fallback to default name if no frame range info available
                filename = 'localization_results.mat';
            end

            varName = 'locResults';
            save_with_metadata = false;

        case 'blinking_results'
            directory = outputConfig.blinkingDir;
            filename = 'blinking_results.mat';
            varName = 'blinking_results';
            save_with_metadata = false;

        case 'MRB'
            directory = outputConfig.roiDataDir;
            filename = 'localization_ROIs.mat';
            varName = 'MRB';
            save_with_metadata = false;

            % Include brightFieldImage if available
            if isfield(params, 'brightFieldImage')
                brightFieldImage = params.brightFieldImage;
                save_with_metadata = true;
            end

            % Include roiMask if available
            if isfield(params, 'roiMask')
                roiMask = params.roiMask;
                save_with_metadata = true;
            end
    end

    % Create the directory just-in-time before saving
    if ~exist(directory, 'dir')
        mkdir(directory);
        if isfield(params, 'progressLogFile')
            updateProgress(params.progressLogFile, 'Directory', ['Created: ' directory]);
        end
    end

    % Save the data
    fullPath = fullfile(directory, filename);

    if save_with_metadata
        % Save with metadata and timestamp
        saveMetadata = struct();
        saveMetadata.timestamp = datestr(now, 'yyyymmdd_HHMMSS');
        saveMetadata.dataType = dataType;
        saveMetadata.matlabVersion = version;
        saveMetadata.saveDate = datestr(now);

        % Include frame range info in metadata for localization results
        if strcmp(dataType, 'localization_results')
            if isfield(data, 'frameRange')
                saveMetadata.frameRange = data.frameRange;
                saveMetadata.totalFramesAnalyzed = length(data.frameRange);
            end
        end

        % Save all variables together
        eval(sprintf('%s = data;', varName));
        save(fullPath, varName, 'saveMetadata', '-v7.3');
    else
        % Simple save
        eval(sprintf('%s = data;', varName));
        save(fullPath, varName, '-v7.3');
    end

    if isfield(params, 'progressLogFile')
        updateProgress(params.progressLogFile, 'Save', sprintf('Saved %s to: %s', dataType, fullPath));
    end

    fprintf('Saved %s to: %s\n', dataType, fullPath);
end

%% Error Handling

% handleErrorWithFallback - Standardized error handling and fallback logic.
function handleErrorWithFallback(progressLogFile, funcHandle, step, errorMessage, fallbackMessage)
    try
        % Execute the function
        funcHandle();
    catch ME
        % Log the error
        updateProgress(progressLogFile, step, [errorMessage ': ' ME.message]);

        % Display error in console
        fprintf('ERROR: %s: %s\n', errorMessage, ME.message);

        % Log fallback action if provided
        if nargin > 4 && ~isempty(fallbackMessage)
            updateProgress(progressLogFile, step, fallbackMessage);
            fprintf('RECOVERY: %s\n', fallbackMessage);
        end

        % Re-throw the error if needed
        % rethrow(ME);
    end
end
