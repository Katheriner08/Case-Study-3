function S = choose_measurements(A, m)
Anorm = A ./ vecnorm(A, 2, 2);
C = Anorm * Anorm';

S = zeros(1, m);
S(1) = 1;
maxcos = C(S(1), :);
maxcos(S(1)) = inf;

for k = 2:m
    [~, S(k)] = min(maxcos);
    maxcos = max(maxcos, C(S(k), :));
    maxcos(S(1:k)) = inf;
end
end