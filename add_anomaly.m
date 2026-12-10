function X1 = add_anomaly(X0, c, r, a)
p = size(X0, 1);

[I, J] = ndgrid(1:p, 1:p);     % I(i,j) = i,  J(i,j) = j

xc = (J - 0.5) / p;     % x-coordinate of every pixel center (p-by-p array)
yc = 1-(I-0.5)/p;      % y-coordinate of every pixel center (p-by-p array)

dist = sqrt( (xc - c(1)).^2 + (yc - c(2)).^2 );    % distance from each pixel center to 
mask = dist <= r/p;   % true where the pixel is inside the disk

X1 = X0 + a * mask;
end