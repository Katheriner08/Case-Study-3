addpath('Case-Study-3-main')
p = 16; nu = 0.01; w = 0.8;
rng(1);
[P, Q, D] = values(p, 12);
x0 = make_phantom(p, 'shepp'); x0 = x0(:);

A_model = make_forward(P, Q, D, w);          % the scanner you invert
A_true  = make_forward(P, Q, D, 1.3*w);      % the scanner that actually made the data

lams = [0.001 0.01 0.1 1 10 100];
nd = 10;
fprintf('lambda   matched error   mismatched error\n');
for k = 1:numel(lams)
    e1 = zeros(1,nd); e2 = zeros(1,nd);
    for d = 1:nd
        [y_match, ~] = measure(A_model, x0, nu);     % data from the same A we invert
        [y_mism , ~] = measure(A_true , x0, nu);     % data from a 30% blurrier scanner
        e1(d) = norm(reg_recon(A_model, y_match, lams(k)) - x0) / norm(x0);
        e2(d) = norm(reg_recon(A_model, y_mism , lams(k)) - x0) / norm(x0);
    end
    fprintf('%6g   %.4f          %.4f\n', lams(k), mean(e1), mean(e2));
end