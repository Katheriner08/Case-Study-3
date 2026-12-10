function S = pick_strongest(A, m)
n = size(A, 2);
rowsums = A * ones(n, 1);                    % sum of each row of A
[~, order] = sort(rowsums, 'descend');
S = order(1:m);                   % keep the m largest
end