close all; clear; clc;

set(groot, 'defaultTextInterpreter', 'none');

files = {'noisy_sky.JPG', 'sky.png', 'big_dipper.jpg'};

processIdx = [1,3]; % Change to process different images

%% PER-IMAGE PARAMETERS
% CFG(i) corresponds to files{i}.
% 1 - noisy_sky.JPG  - low-res, noise-dominated JPEG
% 2 - sky.png        - high-res PNG with many stars
% 3 - big_dipper.jpg - used for geometric verification

% Downsampling factor — higher for large images to keep runtime reasonable
CFG(1).ds       = 1;
CFG(2).ds       = 4;
CFG(3).ds       = 1;

% Local variance window for sky masking — tuned per image by inspection
CFG(1).wVar     = 19;
CFG(2).wVar     = 31;
CFG(3).wVar     = 32;

% Percentile threshold for low-variance (smooth) sky regions
CFG(1).TvPercent = 94;
CFG(2).TvPercent = 74;
CFG(3).TvPercent = 84;

% Background averaging window (same baseline, adjusted after downsampling)
CFG(1).wbg_full = 31; CFG(2).wbg_full = 31; CFG(3).wbg_full = 31;

% Detection strictness k in T = median + k*sigma_MAD
% Higher k = fewer detections; noisy images need higher k to suppress artifacts
CFG(1).k        = 11;
CFG(2).k        = 9;
CFG(3).k        = 30; % Strict — keep only the 7 Big Dipper stars

% Maximum number of blobs to keep (largest area first)
CFG(1).Nkeep    = 50;
CFG(2).Nkeep    = 300;
CFG(3).Nkeep    = 7;

%% MAIN LOOP
for f = 1:numel(files)

    if ~ismember(f, processIdx)
        continue;
    end

    params = CFG(f);
    fname  = files{f};

    fprintf('\nProcessing: %s\n', fname);

    I  = imread(fname);
    Ig = im2double(rgb2gray(I));

    %% SKY MASK
    [skyROI, dbgSky] = makeSkyMask(Ig, params);

    figure;
    imagesc(dbgSky.v);
    axis image; colormap gray; colorbar;
    title(sprintf('Local variance map (Tv = %.4g)', dbgSky.Tv));
    xlabel('pixels'); ylabel('pixels'); ylabel(colorbar, 'variance');

    figure;
    subplot(1,3,1); imshow(dbgSky.smooth);  title('Smooth mask (v < Tv)');
    subplot(1,3,2); imshow(dbgSky.skyOnly); title('Largest smooth component');
    subplot(1,3,3); imshow(skyROI);         title('Final sky mask (holes filled)');

    figure;
    imshow(Ig, []); hold on;
    contour(skyROI, [0.5 0.5], 'r', 'LineWidth', 1);
    title([fname ' | Sky ROI boundary']); hold off;

    %% STAR DETECTION
    [C, dbgStars] = detectStarsBySize(Ig, skyROI, params);

    figure;
    imagesc(dbgStars.R);
    axis image; colormap gray; colorbar;
    title(sprintf('%s | Residual R = Ig - bg (ds=%d)', fname, params.ds));
    ylabel(colorbar, 'residual value');

    figure;
    vals = dbgStars.R(dbgStars.sky2);
    vals = vals(isfinite(vals));
    histogram(vals, 300); set(gca, 'YScale', 'log');
    hold on; xline(dbgStars.T, 'r', 'LineWidth', 2);
    title(sprintf('%s | Residual histogram (k=%g, T=%.4g)', fname, params.k, dbgStars.T));
    xlabel('Residual value'); ylabel('Count (log scale)');
    legend('Residual values', 'Threshold T'); hold off;

    figure;
    imshow(dbgStars.peaks);
    title(sprintf('%s | Peak candidates', fname));

    figure;
    imshow(Ig, []); hold on;
    plot(C(:,1), C(:,2), 'r+', 'MarkerSize', 6, 'LineWidth', 1);
    title(sprintf('%s | Detected stars (N=%d)', fname, size(C,1))); hold off;

    %% GEOMETRY
    computeConstellationGeometry(C, Ig, fname);

    %% BIG DIPPER VERIFICATION
    if f == 3

        names   = {'Dubhe','Merak','Phecda','Megrez','Alioth','Mizar','Alkaid'};
        indices = [6 5 1 7 4 3 2]; % Manual assignment based on spatial layout
        Cnamed  = C(indices, :);

        Ref    = bigDipperReference();
        Dpix   = pairwiseDistances(Cnamed);
        Rpix   = Dpix / Dpix(1,2); % Normalize to Dubhe-Merak baseline
        Rref   = Ref.ratios;

        mask   = triu(true(7), 1);
        vPhoto = Rpix(mask);
        vRef   = Rref(mask);

        fprintf('\nBig Dipper verification\n');
        fprintf('Mean abs error: %.4f\n', mean(abs(vPhoto - vRef)));
        fprintf('RMSE          : %.4f\n', sqrt(mean((vPhoto - vRef).^2)));

        figure;
        imshow(Ig, []); hold on;
        plot(Cnamed(:,1), Cnamed(:,2), 'r+', 'MarkerSize', 5, 'LineWidth', 1);

        for i = 1:size(Cnamed,1)
            text(Cnamed(i,1)+13, Cnamed(i,2), names{i}, ...
                'Color','y', 'FontSize', 10, 'FontWeight', 'bold');
        end

        edges = [1 2; 2 3; 3 4; 4 1; 4 5; 5 6; 6 7];
        for e = 1:size(edges,1)
            a = edges(e,1); b = edges(e,2);
            line([Cnamed(a,1) Cnamed(b,1)], [Cnamed(a,2) Cnamed(b,2)], ...
                'Color','c', 'LineWidth', 1.2);
            midx = (Cnamed(a,1)+Cnamed(b,1))/2;
            midy = (Cnamed(a,2)+Cnamed(b,2))/2;
            text(midx+7, midy, sprintf('%.2f', Rpix(a,b)), 'Color','w', 'FontSize', 8);
        end

        title('Big Dipper: star names and relative edge distances');
        hold off;

    end
end

%% FUNCTIONS

function [skyROI, dbg] = makeSkyMask(Ig, params)
% Identifies the sky region using local variance.
% Low-variance pixels are assumed to be smooth sky background.
% The largest connected smooth component is taken as the sky ROI.

    w  = params.wVar;
    K  = ones(w) / (w*w);
    m1 = conv2(Ig, K, 'same');
    m2 = conv2(Ig.^2, K, 'same');
    v  = m2 - m1.^2; % Local variance: E[x^2] - (E[x])^2

    Tv     = prctile(v(:), params.TvPercent);
    smooth = v < Tv;

    cc       = bwconncomp(smooth);
    np       = cellfun(@numel, cc.PixelIdxList);
    [~, idx] = max(np);

    skyOnly              = false(size(Ig));
    skyOnly(cc.PixelIdxList{idx}) = true;
    skyROI = imfill(skyOnly, 'holes');

    dbg.v       = v;
    dbg.Tv      = Tv;
    dbg.smooth  = smooth;
    dbg.skyOnly = skyOnly;
end

function [C, dbg] = detectStarsBySize(Ig, skyROI, params)
% Detects stars as local intensity peaks above a MAD-based threshold.
% Background is estimated with a large averaging filter and subtracted.
% Nearby peaks are consolidated into blobs; each blob gives one star center.

    ds   = params.ds;
    Ig2  = Ig(1:ds:end, 1:ds:end);
    sky2 = skyROI(1:ds:end, 1:ds:end);

    wbg = max(9, round(params.wbg_full/ds));
    if mod(wbg,2) == 0; wbg = wbg + 1; end

    Kbg = ones(wbg) / (wbg*wbg);
    bg  = conv2(Ig2, Kbg, 'same');
    R   = Ig2 - bg;
    R(~sky2) = -Inf;

    vals   = R(sky2);
    vals   = vals(isfinite(vals));
    medR   = median(vals);
    madR   = median(abs(vals - medR));
    sigmaR = 1.4826 * madR; % Consistency factor for normal-equivalent sigma

    T     = medR + params.k * sigmaR;
    mx    = imdilate(R, strel('disk', 1));
    peaks = (R == mx) & (R > T);

    support = (R > 0.5*T) & sky2;
    bw      = support & imdilate(peaks, strel('disk', 2));
    cc      = bwconncomp(bw, 8);

    if cc.NumObjects == 0
        C   = zeros(0,2);
        dbg = struct('R',R,'T',T,'peaks',peaks,'sky2',sky2,'bw',bw,'areas',[]);
        return;
    end

    stats = regionprops(cc, R, 'Area', 'PixelIdxList');
    areas = [stats.Area]';

    Cds = zeros(cc.NumObjects, 2);
    for b = 1:cc.NumObjects
        idxList       = stats(b).PixelIdxList;
        [~, imax]     = max(R(idxList));
        [y, x]        = ind2sub(size(R), idxList(imax));
        Cds(b,:)      = [x, y];
    end

    [~, ord] = sort(areas, 'descend');
    ord      = ord(1:min(params.Nkeep, numel(ord)));
    C        = Cds(ord,:) * ds;

    dbg.R     = R;
    dbg.T     = T;
    dbg.peaks = peaks;
    dbg.sky2  = sky2;
    dbg.bw    = bw;
    dbg.areas = areas(ord);
end

function computeConstellationGeometry(C, Ig, fname)
% Plots kNN constellation graph and normalized pairwise distance histogram.

    N = size(C,1);
    if N < 2; return; end

    D   = pairwiseDistances(C);
    kNN = min(5, N-1);
    nn  = zeros(N, kNN);

    for i = 1:N
        di    = D(i,:);
        di(i) = Inf;
        [~, ix] = sort(di, 'ascend');
        nn(i,:) = ix(1:kNN);
    end

    figure;
    imshow(Ig, []); hold on;
    plot(C(:,1), C(:,2), 'g+', 'MarkerSize', 7, 'LineWidth', 1.2);
    for i = 1:N
        for j = 1:kNN
            q = nn(i,j);
            line([C(i,1) C(q,1)], [C(i,2) C(q,2)], 'Color','y', 'LineWidth', 0.6);
        end
    end
    title(sprintf('%s | kNN graph (k=%d)', fname, kNN)); hold off;

    figure;
    dvals  = D(triu(true(N),1));
    d_norm = dvals / max(dvals);
    histogram(d_norm, 80);
    title(sprintf('%s | Normalized pairwise distance histogram (N=%d)', fname, N));
    xlabel('Distance (normalized)'); ylabel('Count');
end

function D = pairwiseDistances(C)
    N = size(C,1);
    D = zeros(N);
    for i = 1:N
        for j = i+1:N
            d      = sqrt((C(i,1)-C(j,1))^2 + (C(i,2)-C(j,2))^2);
            D(i,j) = d;
            D(j,i) = d;
        end
    end
end
