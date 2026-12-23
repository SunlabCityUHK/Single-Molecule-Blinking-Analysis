function onMask = segmentBlinkingTrace(trace, detectionThreshold, maxBridgeFrames)

if ~isvector(trace) || ~isscalar(detectionThreshold) || ...
        ~isfinite(detectionThreshold) || ~isscalar(maxBridgeFrames) || ...
        ~isfinite(maxBridgeFrames) || maxBridgeFrames < 0 || ...
        maxBridgeFrames ~= floor(maxBridgeFrames)
    error('segmentBlinkingTrace:InvalidInput', ...
        'Trace and threshold must be valid; maxBridgeFrames must be a nonnegative integer.');
end

trace = trace(:)';
detectedMask = isfinite(trace) & trace > detectionThreshold;
onMask = detectedMask;
if maxBridgeFrames == 0 || nnz(detectedMask) < 2
    return;
end

detectedIndices = find(detectedMask);
for index = 1:numel(detectedIndices)-1
    gapStart = detectedIndices(index) + 1;
    gapEnd = detectedIndices(index+1) - 1;
    gapLength = gapEnd - gapStart + 1;
    if gapLength >= 1 && gapLength <= maxBridgeFrames && ...
            all(isfinite(trace(gapStart:gapEnd)))
        onMask(gapStart:gapEnd) = true;
    end
end
end
