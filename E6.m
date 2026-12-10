addpath('Case-Study-3-main')
p = 64; nu = 0.01; lam = 10; c = [0.7 0.45];
rs = [1 2 3 5]; as = [0.05 0.1 0.2];
rng(1);

ws = [0.75 3];  wn = {'sharp', 'blurry'};
for s = 1:2
    [P, Q, D] = values(p, 32);
    A = make_forward(P, Q, D, ws(s));
    A(A < 1e-6) = 0; A = sparse(A);
    x0 = make_phantom(p, 'shepp'); x0 = x0(:);
    dpx = sqrt(sum((P - c).^2, 2)) * p;

    fprintf('\n%s (w = %g px), lambda = %g\n  r    a      CR       sigma_bg   CNR\n', wn{s}, ws(s), lam);
    for r = rs
        bgmask = dpx > r+1 & dpx <= r+5;
        for a = as
            delta = reshape(add_anomaly(zeros(p), c, r, a), [], 1);
            [CR, sig, CNR] = detectability(A, lam, delta, nu, bgmask, x0);
            fprintf('  %d  %.2f   %.4f   %.5f   %.2f\n', r, a, CR, sig, CNR);
        end
    end
end