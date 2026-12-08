function A = make_forward(P,Q,D,w)
n=size(P,1);
p=sqrt(n);
w_converted_unitsquare= w/p;
U = D - Q;                     
c=sum(Q.*U,2);
tau_numerator= U*P'-c;
tau_denominator = sum(U.^2,2);
tau = tau_numerator./tau_denominator;
tau = max(0, min(1, tau));

X = Q(:,1) + tau .* U(:,1);     
Y = Q(:,2) + tau .* U(:,2);    
dist2 = (P(:,1)' - X).^2 + (P(:,2)' - Y).^2;   
A = exp(-dist2 / (2*w_converted_unitsquare^2))
end 