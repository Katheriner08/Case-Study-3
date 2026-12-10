function [P,Q,D] = values(p,q)

[I,J] = ndgrid(1:p, 1:p);
P = [(J(:)-0.5)/p, 1-(I(:)-0.5)/p];


k = ((1:q)' - 0.5)/q;
z = zeros(q,1);
o = ones(q,1);
B = [ k,   o;             
    o,   1-k;           
    1-k, z;            
    z,   k ];            


side = [1*o; 2*o; 3*o; 4*o];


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