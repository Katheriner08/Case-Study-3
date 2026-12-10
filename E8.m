addpath('Case-Study-3-main')
load('clinical_sharp.mat')
p = 64; n = p^2; lam = 1; nu = 0.01; nd = 3;
rng(1);

fvals = [0 0.25 0.5 0.75 0.9];
sizeK = zeros(numel(fvals), nd);
errs  = zeros(numel(fvals), nd);
for i = 1:numel(fvals)
    for d = 1:nd
        K = make_K('M1', sQ, sD, fvals(i));
        [y, ~] = measure(A, x0, nu);
        xh = reg_recon(A(K,:), y(K), lam);
        sizeK(i,d) = numel(K);
        errs(i,d)  = norm(xh - x0) / norm(x0);
    end
    fprintf('f = %.2f: |K| = %d, mean error = %.4f\n', fvals(i), sizeK(i,1), mean(errs(i,:)));
end

K2 = make_K('M2', sQ, sD, 0);
e2 = zeros(1, nd);
for d = 1:nd
    [y, ~] = measure(A, x0, nu);
    e2(d) = norm(reg_recon(A(K2,:), y(K2), lam) - x0) / norm(x0);
end
fprintf('M2: |K| = %d, mean error = %.4f\n', numel(K2), mean(e2));

figure
plot(sizeK(:), errs(:), 'o'); hold on
plot(mean(sizeK,2), mean(errs,2), '-')
plot(numel(K2)*ones(1,nd), e2, 's', 'MarkerSize', 8)
xline(n, '--');
xlabel('|K|'); ylabel('relative error')
legend('M1 draws', 'M1 mean', 'M2', '|K| = n')