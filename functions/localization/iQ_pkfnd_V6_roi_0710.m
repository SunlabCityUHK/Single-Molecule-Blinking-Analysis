function [im_bk, peak, intensity, bk, diagnostics] = iQ_pkfnd_V6_roi_0710(im, threshold, sz, roiMask, bgMethod, options)

if nargin < 2 || isempty(threshold), threshold = 4; end
if nargin < 3 || isempty(sz), sz = 11; end
if nargin < 4 || isempty(roiMask), roiMask = true(size(im)); end
if nargin < 5 || isempty(bgMethod), bgMethod = 'meanfilter'; end
if nargin < 6 || isempty(options), options = struct(); end
if mod(sz,2) == 0, error('mask_sz must be an odd integer.'); end

im = double(im);
[nr,nc] = size(im);
if ~isequal(size(roiMask), size(im)), error('ROI mask dimensions must match image dimensions.'); end
roiMask = logical(roiMask);

radius = getOption(options, 'rollingBallRadius', 45);
switch lower(bgMethod)
    case 'meanfilter'
        bk_fit = imfilter(im, ones(49,49)/2401, 'replicate');
    case 'medianfilter'
        bk_fit = medfilt2(im, [51 51], 'symmetric');
    case 'gaussian'
        sigma = getOption(options, 'gaussianSigma', 30);
        hsize = 2*round(3*sigma)+1;
        [xg,yg] = meshgrid(-(hsize-1)/2:(hsize-1)/2);
        gk = exp(-(xg.^2+yg.^2)/(2*sigma^2));
        bk_fit = imfilter(im, gk/sum(gk(:)), 'replicate');
    case 'rollingball'
        bk_fit = imopen(im, strel('disk', radius));
    otherwise
        warning('Unknown bgMethod "%s". Using meanfilter.', bgMethod);
        bgMethod = 'meanfilter';
        bk_fit = imfilter(im, ones(49,49)/2401, 'replicate');
end
im_bk = im - bk_fit;

% Estimate noise only inside the ROI.  Bright spots are excluded so that the
% threshold reflects the residual background, rather than the molecules.
roiValues = im_bk(roiMask);
vs = sort(roiValues, 'ascend');
n95 = max(1, floor(numel(vs)*0.95));
backgroundValues = vs(1:n95);
bkMean = mean(backgroundValues);
bkStd = std(backgroundValues);
th = bkMean + threshold*bkStd;
bk = [bkMean, bkStd, th];

half = (sz-1)/2;
neighborhood = ones(sz); neighborhood(half+1,half+1) = 0;
isLocalMaximum = im_bk > imdilate(im_bk, neighborhood);
isLocalMaximum = isLocalMaximum & roiMask;
[r,c] = find(isLocalMaximum);
localMaxima = [r,c];                         % [row col]
insideFitWindow = r > half & r <= nr-half & c > half & c <= nc-half;
localMaxima = localMaxima(insideFitWindow,:);

if isempty(localMaxima)
    peak = zeros(0,2); intensity = zeros(0,1);
    diagnostics = makeDiagnostics(im, bk_fit, im_bk, bgMethod, bk, localMaxima, localMaxima, localMaxima, zeros(0,5));
    return;
end

% Candidate statistics are evaluated before fitting.  A molecule should be a
% high-SNR, locally prominent object with sufficient integrated signal.
nCandidates = size(localMaxima,1);
peakValue = zeros(nCandidates,1);
integratedIntensity = zeros(nCandidates,1);
prominence = zeros(nCandidates,1);
for k = 1:nCandidates
    row = localMaxima(k,1); col = localMaxima(k,2);
    patch3 = im_bk(row-1:row+1, col-1:col+1);
    top3 = sort(patch3(:), 'descend');
    peakValue(k) = mean(top3(1:3));
    fitPatch = im_bk(row-half:row+half, col-half:col+half);
    integratedIntensity(k) = sum(fitPatch(:));
    prominence(k) = peakValue(k) - localAnnulusMedian(im_bk, row, col, options);
end
snr = (peakValue - bkMean) ./ max(bkStd, eps);
candidateStats = [peakValue, snr, integratedIntensity, prominence, peakValue > th];

keep = peakValue > th;
keep = keep & snr >= getOption(options, 'minPeakSNR', threshold);
keep = keep & peakValue >= getOption(options, 'minPeakIntensity', -inf);
keep = keep & integratedIntensity >= getOption(options, 'minIntegratedIntensity', -inf);
keep = keep & prominence >= getOption(options, 'minProminence', -inf);
thresholdCandidates = localMaxima(keep,:);

% Guessing_v2 is deliberately opt-in: its percentile rule can introduce
% candidates below the intensity/SNR criteria above.
guessedCandidates = zeros(0,2);
if getOption(options, 'enableGuessing', false)
    guessPercentile = getOption(options, 'guessingPercentile', 97);
    guesses = Guessing_v2(im, size(im), 7, guessPercentile, 7, false, false, false);
    if ~isempty(guesses)
        guessedCandidates = guesses(:,2:3);              % [row col]
        valid = guessedCandidates(:,1) > half & guessedCandidates(:,1) <= nr-half & ...
                guessedCandidates(:,2) > half & guessedCandidates(:,2) <= nc-half;
        guessedCandidates = guessedCandidates(valid,:);
        idx = sub2ind(size(roiMask), guessedCandidates(:,1), guessedCandidates(:,2));
        guessedCandidates = guessedCandidates(roiMask(idx),:);
        guessedCandidates = guessedCandidates(im_bk(sub2ind(size(im_bk), guessedCandidates(:,1), guessedCandidates(:,2))) > th,:);
    end
end

allCandidates = [thresholdCandidates; guessedCandidates];
if isempty(allCandidates)
    finalCandidates = zeros(0,2);
else
    finalCandidates = unique(allCandidates, 'rows', 'stable');
end
peak = [finalCandidates(:,2), finalCandidates(:,1)];     % [x y]
if isempty(peak)
    intensity = zeros(0,1);
else
    idx = sub2ind(size(im_bk), peak(:,2), peak(:,1));
    sums = imfilter(im_bk, ones(sz), 'replicate');
    intensity = sums(idx);
end
diagnostics = makeDiagnostics(im, bk_fit, im_bk, bgMethod, bk, localMaxima, thresholdCandidates, guessedCandidates, candidateStats);
end

function value = getOption(options, fieldName, defaultValue)
if isfield(options, fieldName) && ~isempty(options.(fieldName))
    value = options.(fieldName);
else
    value = defaultValue;
end
end

function value = localAnnulusMedian(image, row, col, options)
inner = getOption(options, 'annulusInnerRadius', 3);
outer = getOption(options, 'annulusOuterRadius', 5);
[yy,xx] = ndgrid(-outer:outer, -outer:outer);
annulus = hypot(xx,yy) >= inner & hypot(xx,yy) <= outer;
rr = row-outer:row+outer; cc = col-outer:col+outer;
if min(rr) < 1 || max(rr) > size(image,1) || min(cc) < 1 || max(cc) > size(image,2)
    value = median(image(max(1,row-1):min(end,row+1), max(1,col-1):min(end,col+1)), 'all');
else
    values = image(rr,cc);
    value = median(values(annulus));
end
end

function diagnostics = makeDiagnostics(raw, background, subtracted, method, bk, localMaxima, thresholdCandidates, guessedCandidates, stats)
diagnostics = struct('rawImage', raw, 'backgroundImage', background, 'backgroundSubtractedImage', subtracted, ...
    'backgroundMethod', method, 'bkinfo', bk, 'localMaximaRC', localMaxima, ...
    'thresholdCandidatesRC', thresholdCandidates, 'guessedCandidatesRC', guessedCandidates, ...
    'candidateStats', stats);
end
