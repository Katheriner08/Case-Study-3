addpath('Case-Study-3-main')
load('clinical_sharp.mat')            % A, P, Q, D, sQ, sD, x0
p = 64; nu = 0.01;
rng(1);

K2 = make_K('M2', sQ, sD, 0);
K3 = make_K('M3', sQ, sD, 0);
idx = @(r,c) r + (c-1)*p;             % pixel number from row and column

%% PSFs at lambda = 1 (near the missing side, and on the opposite side)
lam = 1;
sets  = {K2, K2, K3, K3};
pix   = [idx(6,32), idx(59,32), idx(10,54), idx(55,10)];
names = {'M2: near top (blocked)', 'M2: bottom (opposite)', ...
    'M3: upper right (missing)', 'M3: lower left (opposite)'};
figure
for k = 1:4
    AK = A(sets{k}, :);
    psf = reg_recon(AK, full(AK(:, pix(k))), lam);
    fprintf('%s: peak = %.4f\n', names{k}, psf(pix(k)));
    subplot(2,2,k)
    imagesc(reshape(psf, p, p)); axis image; colorbar; title(names{k})
end

%% Anomaly in M2 at lambda = 10: near blocked side, middle, opposite side
lam = 10; r = 3; a = 0.1;
AK = A(K2, :);
centers = [0.5 0.8; 0.5 0.5; 0.5 0.2];
pos = {'near blocked side (top)', 'middle', 'opposite side (bottom)'};
figure
for k = 1:3
    c = centers(k, :);
    delta = reshape(add_anomaly(zeros(p), c, r, a), [], 1);

    dpx = sqrt(sum((P - c).^2, 2)) * p;           % distance from c, in pixels
    bgmask = dpx > 4 & dpx <= 8;                  % ring around the lesion

    [CR, sig, CNR] = detectability(AK, lam, delta, nu, bgmask, x0);
    fprintf('%s: CR = %.4f, sigma_bg = %.4f, CNR = %.2f\n', pos{k}, CR, sig, CNR);

    subplot(1,3,k)
    imagesc(reshape(reg_recon(AK, AK*delta, lam), p, p)); axis image; colorbar
    title(['R_K \delta, ' pos{k}])
end