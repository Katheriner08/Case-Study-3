addpath('Case-Study-3-main')
load('clinical_sharp.mat')            
p = 64; lambda = 1; nu = 0.01;
rng(1);
[y, ~] = measure(A, x0, nu);          % one noisy scan of the phantom

names = {'Full', 'M2 (top blocked)', 'M3 (one-sided)'};
K = {1:size(A,1), make_K('M2',sQ,sD,0), make_K('M3',sQ,sD,0)};
r = cell(1,3);

for c = 1:3
    AK = A(K{c}, :);
    xh = reg_recon(AK, y(K{c}), lambda);
    err = norm(xh - x0) / norm(x0);
    r{c} = recoverability(A, K{c}, lambda);
    fprintf('%s: |K| = %d, relative error = %.4f\n', names{c}, numel(K{c}), err);
end

cmax = max(cellfun(@max, r));
figure
for c = 1:3
    subplot(1,3,c)
    imagesc(reshape(r{c}, p, p)); axis image; colorbar
    clim([0 cmax]); title(names{c})
end