addpath('Case-Study-3-main')
load('clinical_sharp.mat')            % A, P, Q, D, sQ, sD, x0
p = 64; nu = 0.01; r = 3; a = 0.1;
rng(1);
c = [0.7 0.45];                       % lesion center (x, y); check it sits in uniform brain tissue

delta = reshape(add_anomaly(zeros(p), c, r, a), [], 1);
x1 = x0 + delta;
dpx = sqrt(sum((P - c).^2, 2)) * p;   % distance from c, in pixels
bgmask = dpx > 4 & dpx <= 8;          % ring around the lesion
inDisk = delta > 0;
fprintf('x0 in lesion disk: mean %.3f, std %.3f | in ring: mean %.3f, std %.3f\n', ...
    mean(x0(inDisk)), std(x0(inDisk)), mean(x0(bgmask)), std(x0(bgmask)));

[y1, ~] = measure(A, x1, nu);         % one noisy scan of the patient
lams = [0.1 1 10 100 1000];
errs = zeros(size(lams)); XH = zeros(p^2, numel(lams)); RD = XH;
fprintf('lambda   image error     CR       sigma_bg    CNR\n');
for k = 1:numel(lams)
    XH(:,k) = reg_recon(A, y1, lams(k));
    RD(:,k) = reg_recon(A, A*delta, lams(k));
    errs(k) = norm(XH(:,k) - x1) / norm(x1);
    [CR, sig, CNR] = detectability(A, lams(k), delta, nu, bgmask, x0);
    fprintf('%6g   %.4f      %.4f   %.5f   %.2f\n', lams(k), errs(k), CR, sig, CNR);
end
[~, kb] = min(errs);
fprintf('lambda with smallest image error: %g\n', lams(kb));

figure
subplot(1,3,1); imagesc(reshape(x1,p,p)); axis image; colorbar; title('x_1 (patient)')
rectangle('Position', [c(1)*p+0.5-r, (1-c(2))*p+0.5-r, 2*r, 2*r], 'Curvature', [1 1], 'EdgeColor', 'w')
subplot(1,3,2); imagesc(reshape(XH(:,kb),p,p)); axis image; colorbar; title(sprintf('reconstruction, \\lambda = %g', lams(kb)))
subplot(1,3,3); imagesc(reshape(RD(:,kb),p,p)); axis image; colorbar; title('R\delta (lesion alone)')