function utils = VisualizationUtils()
    % Return a structure with function handles to all visualization utility functions
    utils.visualizeFrame = @visualizeFrame;
    utils.visualizeMaxProjection = @visualizeMaxProjection;
    utils.createMaxIntensityProjection = @createMaxIntensityProjection;
    utils.visualizeSampledMolecules = @visualizeSampledMolecules;
    utils.drawROIBox = @drawROIBox;
    utils.plotIntensityTrace = @plotIntensityTrace;
end

% Function to visualize a single frame with localization results
function visualizeFrame(frameImage, framePoints, mask_sz, frameIdx, outputDir)
    % Create figure for this frame
    h = figure('Name', sprintf('Frame %d Localization', frameIdx), 'Position', [100, 100, 800, 600], 'Visible', 'off');

    % Display the image
    imagesc(frameImage);
    colormap('gray');
    axis image;
    hold on;

    % Plot detected points
    if ~isempty(framePoints)
        % Draw boxes around detected points to show mask size
        half_box = floor(mask_sz/2);
        for j = 1:size(framePoints, 1)
            x = framePoints(j, 1);
            y = framePoints(j, 2);
            rectangle('Position', [x-half_box, y-half_box, mask_sz, mask_sz], ...
                      'EdgeColor', 'g', 'LineWidth', 0.1, 'LineStyle', ':');
        end
    end

    % Add title and labels
    title(sprintf('Frame %d - Detected Points: %d', frameIdx, size(framePoints, 1)));
    xlabel('X (pixels)');
    ylabel('Y (pixels)');

    % Add colorbar
    colorbar;

    % Save the figure as PNG
    framePngFile = fullfile(outputDir, sprintf('frame_%d_localization.png', frameIdx));
    saveas(h, framePngFile);

    % Also save as fig for later editing
    frameFigFile = fullfile(outputDir, sprintf('frame_%d_localization.fig', frameIdx));
    saveas(h, frameFigFile);

    % Close the figure
    close(h);
end

% Function to visualize max intensity projection with all points
function visualizeMaxProjection(imageData, frameRange, params, combinedPoints, mask_sz, ...
    filteredPoints, dil_sz, outputDir, rangeType)

    % Create a summary visualization of all detected points
    h = figure('Name', sprintf('Max Projection (%s frames) - All Detected Points', rangeType), ...
        'Position', [100, 100, 800, 800], 'Visible', 'off');

    % Display the maximum intensity projection
    maxIntensityProj = max(imageData(:,:,frameRange), [], 3);
    imagesc(maxIntensityProj);
    colormap('gray');
    axis image;
    hold on;

    % Overlay ROI boundaries if available
    if isfield(params, 'MRB') && ~isempty(params.MRB)
        for r = 1:length(params.MRB)
            % Get ROI coordinates
            x = params.MRB{r}(:,1);
            y = params.MRB{r}(:,2);

            % Plot ROI boundary
            plot(x, y, 'r-', 'LineWidth', 2);

            % Add ROI label at centroid
            centroid_x = mean(x);
            centroid_y = mean(y);
            text(centroid_x, centroid_y, sprintf('ROI %d', r), ...
                'Color', 'red', 'FontWeight', 'bold', 'FontSize', 12);
        end
    end

    % Draw boxes for all filtered and unique points to show mask size
    half_box = floor(mask_sz/2);
    numBoxesToShow = size(combinedPoints, 1);  % Show all points
    if numBoxesToShow > 0
        boxIndices = 1:numBoxesToShow;  % Use all indices

        for j = 1:length(boxIndices)
            idx = boxIndices(j);
            x = combinedPoints(idx, 1);
            y = combinedPoints(idx, 2);

            % Draw box with size based on mask_sz
            rectangle('Position', [x-half_box, y-half_box, mask_sz, mask_sz], ...
                      'EdgeColor', 'g', 'LineWidth', 0.1, 'LineStyle', ':');
        end
    end

    % Add title and labels
    title(sprintf('All Detected Points (%d) - Mask Size: %d px', size(combinedPoints, 1), mask_sz));

    % Add colorbar
    colorbar;

    % Save the figure as PNG
    summaryPngFile = fullfile(outputDir, sprintf('max_projection_%s_frames.png', rangeType));
    saveas(h, summaryPngFile);

    % Also save as fig for later editing
    summaryFigFile = fullfile(outputDir, sprintf('max_projection_%s_frames.fig', rangeType));
    saveas(h, summaryFigFile);

    % Close the figure
    close(h);
end

% Function to create a maximum intensity projection from specific frames
function maxProjection = createMaxIntensityProjection(imageData, frameIndices)
    % Initialize with the first valid frame
    validFrames = frameIndices(frameIndices <= size(imageData, 3));

    if isempty(validFrames)
        maxProjection = [];
        return;
    end

    % Initialize with the first frame
    maxProjection = double(imageData(:, :, validFrames(1)));

    % Compute max projection across all valid frames
    for i = 2:length(validFrames)
        frameIdx = validFrames(i);
        currentFrame = double(imageData(:, :, frameIdx));
        maxProjection = max(maxProjection, currentFrame);
    end
end

% Function to plot intensity trace with ON/OFF regions highlighted
function plotIntensityTrace(intensity, background, threshold, on_frames, frameRange, molIdx, outputDir)
    h = figure('Name', sprintf('Molecule %d - Intensity Trace', molIdx), ...
              'Position', [100, 100, 800, 400], 'Visible', 'off');

    % Plot intensity trace
    plot(frameRange, intensity, 'b-', 'LineWidth', 1);
    hold on;

    % Plot background level and threshold
    plot([frameRange(1) frameRange(end)], [background background], 'r--', 'LineWidth', 1);
    plot([frameRange(1) frameRange(end)], [threshold threshold], 'g--', 'LineWidth', 1);

    % Highlight ON frames
    if ~isempty(on_frames)
        % Find continuous regions of ON frames
        on_regions = bwconncomp(ismember(frameRange, on_frames));
        for j = 1:on_regions.NumObjects
            frames = frameRange(on_regions.PixelIdxList{j});
            y_min = min(intensity(ismember(frameRange, frames)));
            y_max = max(intensity(ismember(frameRange, frames)));

            % Add some padding to make the highlight visible
            y_range = y_max - y_min;
            y_min = max(0, y_min - 0.1*y_range);
            y_max = y_max + 0.1*y_range;

            % Create patch for ON region
            patch([frames(1) frames(end) frames(end) frames(1)], ...
                [y_min y_min y_max y_max], ...
                [0.8 0.8 1], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
        end
    end

    % Add title and labels
    title(sprintf('Molecule %d - Intensity Trace', molIdx), 'FontSize', 14);
    xlabel('Frame', 'FontSize', 12);
    ylabel('Intensity', 'FontSize', 12);
    legend('Intensity', 'Background', 'Threshold', 'Location', 'best');
    grid on;

    % Save the figure
    saveas(h, fullfile(outputDir, sprintf('molecule_%d_intensity_trace.fig', molIdx)));
    saveas(h, fullfile(outputDir, sprintf('molecule_%d_intensity_trace.png', molIdx)));

    % Close the figure
    close(h);
end
