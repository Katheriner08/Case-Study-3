function [P,Q,D] = values(p,q)

% ---- pixel centers P (n x 2), same order as X(:) ----
[I,J] = ndgrid(1:p, 1:p);
P = [(J(:)-0.5)/p, 1-(I(:)-0.5)/p];

% ---- boundary points B (4q x 2), clockwise from the top-left ----
k = ((1:q)' - 0.5)/q;
z = zeros(q,1);
o = ones(q,1);
B = [ k,   o;              % top,    left to right
    o,   1-k;            % right,  top to bottom
    1-k, z;              % bottom, right to left
    z,   k ];            % left,   bottom to top

% side label of each boundary point (1=top, 2=right, 3=bottom, 4=left)
side = [1*o; 2*o; 3*o; 4*o];

% ---- every pair of points on different sides ----
Q = zeros(6*q^2, 2);
D = zeros(6*q^2, 2);
r = 0;
for a = 1:4*q
    for b = a+1:4*q
        if side(a) ~= side(b)
            r = r + 1;
            Q(r,:) = B(a,:);
            D(r,:) = B(b,:);
        end
    end
end
end