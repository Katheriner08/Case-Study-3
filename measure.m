function [y,v]=measure(A,x,nu)
m = size(A,1);
y_0 = A*x;
v = nu*norm(y_0)/sqrt(m)*randn(m,1);
y = y_0+v;
end 