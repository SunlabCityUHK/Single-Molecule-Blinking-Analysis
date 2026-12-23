clear;
%% Check for Bio-Formats (needed for ND2 files)
if ~exist('bfGetReader', 'file')
    % Check if Bio-Formats is in the MATLAB path
    bfPath = fullfile(fileparts(mfilename('fullpath')), 'bfmatlab');

    % If Bio-Formats folder exists, add it to path
    if exist(bfPath, 'dir')
        addpath(bfPath);
    else
        warning(['Bio-Formats package not found. ND2 files will not be supported. ', ...
                'Download from https://www.openmicroscopy.org/bio-formats/downloads/ ', ...
                'and place in a folder named "bfmatlab" in the current directory.']);
    end
end

%% Global Parameters
% Analysis parameters
params = struct();

% SPEED OPTIMIZATION
params.speedMode = true;  % Set to true for parallel processing

% parameters for localization
params.debugMode = true;        % Save specified peak-finding diagnostic frames; errors are shown instead of hidden.
params.debugFrames = 1;         % Frame number(s), or 'all'.  Start with 1-3 frames before a long run.
if params.debugMode
    params.speedMode = false;   % Deterministic diagnostic output; re-enable after tuning.
end
params.threshold = 6;           % Spot detection threshold
params.mask_sz = 13;           % Mask size for localization, iQ_pkfnd_V6 create a square matrix of ones with size sz×sz to find peak
params.dil_sz = 1;              % Dilation size
params.closePointsHandling = 'merge'; % 'remove' or 'merge'
                                      % 'remove': Removes ALL points that are too close to any other point
                                      % 'merge':  Keeps the "best" point in each neighborhood

params.threshold_distance = 5; % Minimum distance to consider two spots as separate
params.pkfndBgMethod = 'rollingball' ;
% Pre-Gaussian candidate filtering. TMR at 590 nm on 46 nm pixels usually has
% a PSF spanning several pixels; tune these on the saved diagnostic overlays.
params.peakFilter = struct( ...
    'rollingBallRadius', 45, ... % pixels; must be much larger than a single-molecule PSF
    'enableGuessing', false, ... % false prevents Guessing_v2 from re-adding weak candidates
    'guessingPercentile', 97, ...
    'minPeakSNR', 15, ...        % residual-background sigma units; aligns with params.threshold
    'minPeakIntensity', 0, ...   % background-subtracted top-3-pixel mean (ADU), 0 disables
    'minIntegratedIntensity', 0, ... % sum in the 11x11 fit window (ADU), 0 disables
    'minProminence', 0, ...      % peak above local annulus median (ADU), 0 disables
    'annulusInnerRadius', 3, ...
    'annulusOuterRadius', 5);
% Proximity handling options (used in performLocalization)
params.processingOrder = 'filter_first';        % 'filter_first' or 'proximity_first'
params.proximitySortMethod = 'error';           % 'intensity' or 'error'

% Rows: enable, minimum, maximum. Columns are listed in README.md.
params.localizationFilters = [ ...
    1,    1,    0,   0,  0,       0,      0,    0;  % enable flags
   80,   80,    0,   0,  0,    1000,      0,  600;  % min values
  250,  250,  0.3,  60, 60, 1000000,  90000, 10000]; % max values

% parameters for blinking analysis
params.halfsquare = 5;          % Half size of ROI around each point (pixels)
params.signalChange = 8;       % Threshold for intensity change detection
params.maxBridgeFrames = 1;     % Fill an internal OFF gap of at most this many frames; 0 disables bridging
params.backgroundMethod = 'Temporal per-Molecule'; % Options: 'Temporal per-Molecule', 'Temporal Sliding Window'
params.validationMode = 'auto';   % options:'auto' = keep all (no figures), 'manual' = interactive
params.enablePhotonTraceVis = true; % Toggle for photon trace visualization
params.blinkingFrameRangeOption = 'Full'; % Options: 'Full', 'From Localization', 'Last N', 'Manual'
params.blinkingLastNFrames = 4500; % Default for 'Last N' option
params.blinkingManualStartFrame = 1;
params.blinkingManualEndFrame = 1000;
params.maxBlinkingLoadGB = 2.0; % Memory cap for in-memory blinking stack; larger stacks switch to streaming mode

% Camera parameters of 95b sCMOS
params.camera.gain = 0.11;      % electrons/ADU
params.camera.QE = 0.72;        % Quantum efficiency

%Camera settings of this experiment
params.camera.exposure_time = 0.005;  % Exposure time in seconds
params.camera.frame_interval = 0.005; % Time between frames in seconds
params.EM_wave_FP = 590;

% Pixel size information
params.IM_info =[46, 46];    % Pixel size in nm [x, y]

% Input Paths (Output paths will be based on dataset Type and file Type)
params.defaultStartDir = 'D:\CityU\3.self-blinking dye\test';

% Generate timestamp for this analysis run
params.timestamp = datestr(now, 'yyyymmdd_HHMMSS');

% Add the active functions to the MATLAB path.
projectRoot = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(projectRoot, 'functions')));

% Load utility functions
utils = DyeAnalysisUtils();

%% Select analysis mode
analysisMode = utils.getUserAnalysisMode();

if strcmp(analysisMode, 'Bleach Curve Analysis Only')
    datasetType = questdlg('Select dataset type:', 'Dataset Type', ...
        'Search in folder', 'Single dataset', 'Search in folder');
    if isempty(datasetType)
        error('No dataset type selected. Analysis canceled.');
    end
else
    % For Localization Only and Full analysis we require a single dataset
    datasetType = 'Single dataset';
    fprintf('%s mode selected - processing a single dataset only\n', analysisMode);
end

% Initialize master output directory parameter
params.masterOutputDir = '';

switch datasetType
    case 'Search in folder'
        % Select parent folder to search
        searchDir = uigetdir(params.defaultStartDir, 'Select folder to search for datasets');
        if searchDir == 0
            error('No folder selected. Analysis canceled.');
        end

        % Find all datasets recursively
        foundDatasets = utils.findDatasets(searchDir);

        if isempty(foundDatasets)
            error('No datasets found in the selected directory and its subdirectories.');
        end

        % Use the full path for the display list to avoid ambiguity.
        displayNames = foundDatasets;

        % Let user select which datasets to process
        [selection, ok] = listdlg('ListString', displayNames, ...
            'SelectionMode', 'multiple', ...
            'Name', 'Select Datasets', ...
            'PromptString', 'Select datasets to analyze:', ...
            'ListSize', [400 300]);

        if ~ok || isempty(selection)
            error('No datasets selected. Analysis canceled.');
        end

        % Store selected datasets
        datasetFolders = foundDatasets(selection);

        % SPECIAL CASE: For multi-dataset BCA, ask for a master output directory
        if strcmp(analysisMode, 'Bleach Curve Analysis Only')
            masterDir = uigetdir(params.defaultStartDir, 'Select a MASTER output directory for all results');
            if masterDir == 0
                error('No master output directory selected. Analysis canceled.');
            end
            params.masterOutputDir = masterDir;
            fprintf('All analysis outputs will be saved to: %s\n', params.masterOutputDir);
        end

    case 'Single dataset'
        % Original single dataset selection code
        fileType = questdlg('Select dataset type:', 'Dataset Type', ...
            'Folder with TIFF sequence', 'Single TIFF file', 'ND2 file', 'ND2 file');

        switch fileType
            case 'Folder with TIFF sequence'
                folderPath = uigetdir(params.defaultStartDir, 'Select folder containing TIFF sequence');
                if folderPath == 0
                    error('No folder selected. Analysis canceled.');
                end
                datasetFolders = {folderPath};

            case 'Single TIFF file'
                [fileName, filePath] = uigetfile({'*.tif;*.tiff', 'TIFF Images (*.tif, *.tiff)'}, ...
                    'Select TIFF file', params.defaultStartDir);
                if fileName == 0
                    error('No file selected. Analysis canceled.');
                end
                tiffFullPath = fullfile(filePath, fileName);
                datasetFolders = {tiffFullPath};

            case 'ND2 file'
                [fileName, filePath] = uigetfile({'*.nd2', 'Nikon ND2 Files (*.nd2)'}, ...
                    'Select ND2 file', params.defaultStartDir);
                if fileName == 0
                    error('No file selected. Analysis canceled.');
                end
                nd2FullPath = fullfile(filePath, fileName);
                datasetFolders = {nd2FullPath};

            otherwise
                error('Invalid dataset type selection. Analysis canceled.');
        end
end

if ismember(analysisMode, {'Bleach Curve Analysis Only', 'Full analysis'})
    params = utils.chooseBlinkingFrameRange(params, analysisMode);
end

%% Process each dataset
allResults = struct();

for i = 1:length(datasetFolders)
    % Current dataset path - points to the raw data location
    currentDataPath = datasetFolders{i};

    % --- Define Core Directory Variables ---
    % These variables are used to build all input and output paths.
    % params.baseDir is the parent folder of the dataset.
    [params.baseDir, ~, ~] = fileparts(currentDataPath);
    % Determine the dataset name by dataset type
    if isfolder(currentDataPath)
        % If the path is a folder, its PARENT folder's name is the dataset name.
        [parentPath, ~, ~] = fileparts(currentDataPath);
        [~, datasetName, ~] = fileparts(parentPath);
    else
        % If the path is a file, its NAME is the dataset name.
        [~, datasetName, ~] = fileparts(currentDataPath);
    end

    % Sanitize datasetName to be a valid folder name
    datasetName = regexprep(datasetName, '[\\/:*?"<>|]', '_');

    % Create analysis tag based on selected mode
    analysisTag = '';
    switch analysisMode
        case 'Localization Only'
            analysisTag = sprintf('_LOC_MSK%d_THR%d_DIS%d', params.mask_sz, params.threshold, params.threshold_distance);
        case 'Bleach Curve Analysis Only'
            analysisTag = '_BCA';
            % Add blinking analysis mode tag
            analysisTag = [analysisTag, '_HFSQR', num2str(params.halfsquare),'_THR',num2str(params.signalChange)];
        case 'Full analysis'
            analysisTag = sprintf('_FULL_MSK%d_THR%d_DIS%d_HF%d_S%d', ...
                params.mask_sz, params.threshold, params.threshold_distance, params.halfsquare, params.signalChange);
    end

    % BUILD LOOKUP AND OUTPUT CONFIGURATIONS
    % These control where data is loaded from and saved to
    params.lookupConfig = utils.buildLookupConfig(params.baseDir, datasetName);
    params.outputConfig = utils.buildOutputConfig(params.baseDir, datasetName, analysisTag, params.timestamp, params.masterOutputDir);
    params.currentDataPath = currentDataPath;

    % --- Setup Logging ---
    % Create the run directory if it doesn't exist, for the progress log
    if ~exist(params.outputConfig.runDir, 'dir')
        mkdir(params.outputConfig.runDir);
    end
    progressLogFile = fullfile(params.outputConfig.runDir, 'analysis_progress.log');
    params.progressLogFile = progressLogFile;

    utils.updateProgress(progressLogFile, 'Dataset', sprintf('Processing dataset %d/%d: %s', i, length(datasetFolders), datasetName));
    utils.updateProgress(progressLogFile, 'Start', sprintf('Analysis started at: %s', datestr(now)));
    utils.updateProgress(progressLogFile, 'Dataset', sprintf('Dataset: %s', datasetName));
    utils.updateProgress(progressLogFile, 'Mode', sprintf('Analysis Mode: %s', analysisMode));
    utils.updateProgress(progressLogFile, 'Mode', sprintf('Dataset Mode: %s', datasetType));
    utils.updateProgress(progressLogFile, 'Path', sprintf('Dataset Path: %s', currentDataPath));
    utils.updateProgress(progressLogFile, 'Params', sprintf('Localization: thr=%d, mask=%d, dil=%d, dist=%.1f', ...
        params.threshold, params.mask_sz, params.dil_sz, params.threshold_distance));
    utils.updateProgress(progressLogFile, 'Params', sprintf('Blinking: ROI=%d, sigChange=%d', ...
        params.halfsquare*2+1, params.signalChange));
    utils.updateProgress(progressLogFile, 'Params', sprintf('Camera: gain=%.2f, QE=%.2f, int=%.3fs, λ=%dnm', ...
        params.camera.gain, params.camera.QE, params.camera.frame_interval, params.EM_wave_FP));
    utils.updateProgress(progressLogFile, 'Params', sprintf('Pixel: x=%d nm, y=%d nm', params.IM_info(1), params.IM_info(2)));
    utils.updateProgress(progressLogFile, 'Params', sprintf('Timestamp: %s', params.timestamp));
    utils.updateProgress(progressLogFile, 'Params', '======================');

    %% Analysis Flow
    currentResults = struct();
    imageData = [];
    metadata = [];

    %% Step 1: Get Image Data

    % For memory-efficient processing, do NOT load the entire image stack.
    % Instead, gather lightweight info (frames, size) and pass the data path to localization.
    utils.updateProgress(progressLogFile, 'Image Data', 'Preparing image source (no full load)...');
    imgInfo = utils.getImageSequenceInfo(params.currentDataPath);
    params.imageInfo = imgInfo; % {height,width,numFrames}
    imageLoaded = false; % we do not keep an in-memory image stack
    utils.updateProgress(progressLogFile, 'Image Data', sprintf('Image source inspected: %dx%d x %d frames', imgInfo.height, imgInfo.width, imgInfo.numFrames));

    if strcmp(analysisMode, 'Localization Only')
        utils.updateProgress(progressLogFile, 'Localization', 'Performing new localization...');
        [locResults, localizationFrames] = utils.handleLocalization(params.currentDataPath, params);
        currentResults.localization = locResults;
        params.localizationFrames = localizationFrames;
        utils.updateProgress(progressLogFile, 'Localization', sprintf('Localization completed on frames %d-%d', min(localizationFrames), max(localizationFrames)));

    elseif strcmp(analysisMode, 'Bleach Curve Analysis Only')
        utils.updateProgress(progressLogFile, 'Localization', 'Searching for existing localization results...');
        [locResults, locLoaded] = utils.loadData(params.lookupConfig, 'localization_results', params);
        if ~locLoaded
            utils.updateProgress(progressLogFile, 'Error', 'Localization results not found. Run Localization first.');
            continue;
        end
        utils.updateProgress(progressLogFile, 'Localization', sprintf('Loaded localization results with %d points from frames %d-%d', ...
            size(locResults.combinedPoints, 1), min(locResults.frameRange), max(locResults.frameRange)));

        % Run blinking analysis using loaded localization results.
        utils.updateProgress(progressLogFile, 'Blinking Analysis', sprintf('Starting blinking analysis with frame range option: %s', params.blinkingFrameRangeOption));
        [blinkResults, ~] = utils.handleBlinkingAnalysis(params.currentDataPath, locResults, params);
        currentResults.blinking = blinkResults;

    elseif strcmp(analysisMode, 'Full analysis')
        % Run full complete analysis: localization then blinking, save unified results
        utils.updateProgress(progressLogFile, 'FullAnalysis', 'Starting full localization + blinking analysis...');
        [locResults, localizationFrames] = utils.handleLocalization(params.currentDataPath, params);
        currentResults.localization = locResults;
        params.localizationFrames = localizationFrames;
        utils.updateProgress(progressLogFile, 'Localization', sprintf('Localization completed on frames %d-%d', min(localizationFrames), max(localizationFrames)));

        % Now run blinking analysis using the localization results and data path
        utils.updateProgress(progressLogFile, 'Blinking Analysis', sprintf('Starting blinking analysis with frame range option: %s', params.blinkingFrameRangeOption));
        [blinkResults, ~] = utils.handleBlinkingAnalysis(params.currentDataPath, locResults, params);
        currentResults.blinking = blinkResults;

        % proceed to next dataset
        utils.updateProgress(progressLogFile, 'Done', sprintf('Full analysis completed for dataset: %s', datasetName));
        results.(genvarname(datasetName)) = currentResults;
        continue;
    end

    utils.updateProgress(progressLogFile, 'Success', sprintf('Completed analysis of dataset: %s', datasetName));
end

utils.updateProgress(progressLogFile, 'Analysis', 'Analysis complete for all datasets.');
