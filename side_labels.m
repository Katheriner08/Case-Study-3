function [sQ, sD] = side_labels(Q, D)
sideOf = @(B) 1*(B(:,2)==1) + 2*(B(:,1)==1) + 3*(B(:,2)==0) + 4*(B(:,1)==0);
sQ = sideOf(Q);    % side of each source
sD = sideOf(D);    % side of each detector
end