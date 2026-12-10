function S = pick_random(A, m)
M = size(A, 1);
S = randperm(M, m);     % m distinct random row indices out of 1..M
end