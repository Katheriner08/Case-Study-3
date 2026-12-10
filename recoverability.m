function r = recoverability(A, K, lambda)
AK = A(K, :);                      
n = size(AK, 2);
G = full(AK' * AK);                
Z = (G + lambda*eye(n)) \ G;        
r = diag(Z);
end