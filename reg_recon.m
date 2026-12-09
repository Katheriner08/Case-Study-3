function x_reconstructed = reg_recon(A, y, lambda)

[m,n] = size(A);

if n <= m
    M = A' * A;
    M(1:n+1:end) = M(1:n+1:end) + lambda;
    x_reconstructed = M \ (A' * y);
else
    M = A * A';
    M(1:m+1:end) = M(1:m+1:end) + lambda;
    x_reconstructed = A' * (M \ y);
end

end
