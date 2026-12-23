function [GaussianFitResult, failedSpotInfo] = iQ_Gaussian2DFit( ...
    pick,im_bk,mask_sz,n,IM_info,Z_cal_curve,skipFailedSpots)
% Fit each candidate. Optional skipFailedSpots preserves other candidates
% when one fit fails; the default keeps legacy fail-fast behavior.
if nargin < 7 || isempty(skipFailedSpots), skipFailedSpots = false; end
failedSpotInfo = struct('candidateIndex',{},'x',{},'y',{},'identifier',{},'message',{});
Pixel_x = IM_info(1);
corr_cylin = IM_info(1)/IM_info(2);
sz = (mask_sz-1)/2;
num_spt = size(pick,1);
GaussianFitResult = cell(num_spt,1);

for j = 1:num_spt
    try
        [xi,yi] = meshgrid(pick(j,1)-sz:pick(j,1)+sz,pick(j,2)-sz:pick(j,2)+sz);
        zi = im_bk(pick(j,2)-sz:pick(j,2)+sz,pick(j,1)-sz:pick(j,1)+sz);

        results = iQ_autoGaussianSurfML(xi,yi,zi);

        % fitting results
        amp = results.a;
        background = results.b;
        sigma_x = results.sigmax;
        sigma_y = results.sigmay/corr_cylin;
        mu_x = results.x0;
        mu_y = results.y0/corr_cylin;
        Int = sum(sum(results.G-results.b));
        residue = zi-results.G;
        std_b = mean(std(residue(:)));
        ellip = 2*abs((sigma_x-sigma_y))/(sigma_x+sigma_y);
        PSFW_H = sigma_x-sigma_y;     % calculate the width-height vaue from PSF fitting

        mu_z = 0;

        if nargin >= 6 && ~isempty(Z_cal_curve)
             x = Z_cal_curve(:,1);
             y = Z_cal_curve(:,2);
             mu_z = interp1(y,x,PSFW_H); % calulate z from the width-height of psf
        end

        GaussianFitResult{j,1} = [...
            mu_x,     mu_y,     mu_x*Pixel_x,     mu_y*Pixel_x,     mu_z...
            sigma_x,  sigma_y,  sigma_x*Pixel_x,  sigma_y*Pixel_x,  ellip...
            PSFW_H,   n,        amp,              background,       Int,     std_b ];
    catch ME
        if ~skipFailedSpots, rethrow(ME); end
        failedSpotInfo(end+1) = struct( ...
            'candidateIndex',j,'x',pick(j,1),'y',pick(j,2), ...
            'identifier',ME.identifier,'message',ME.message); %#ok<AGROW>
        GaussianFitResult{j,1} = [];
    end
end
end
