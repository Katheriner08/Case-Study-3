function [CR, sig, CNR] = detectability(A, lambda, delta, nu, bgmask, x0)
m = size(A, 1);
a = max(delta);

rd = reg_recon(A, A*delta, lambda);     % the anomaly's own reconstruction
CR = max(rd) /a;                               

if nargin < 6, x0 = delta; end          % image that sets the noise scale
y0 = A * x0;
V = nu * norm(y0) / sqrt(m) * randn(m, 10);    % 10 noise vectors, one per column

N = reg_recon(A, V, lambda);                   % reconstruct all 10 noise vectors at once
vals = N(bgmask(:), :);            % keep only the background entries
sig = std(vals(:));               % standard deviation of all those entries

CNR = a * CR / sig;
end