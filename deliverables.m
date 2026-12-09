clear;
close all;
clc;
load('Aref.mat')

%% 0. Hand-checkable tests (expected values computed on paper)

% Test 1: pixel centers for p = 2
[P2,Q1,D1] = values(2,1);
P_hand = [0.25 0.75; 0.25 0.25; 0.75 0.75; 0.75 0.25];
disp(norm(P2 - P_hand))                      % want 0

% Test 2: q = 1 gives 6 beams; the first is top -> right
disp(size(Q1))                               % want 6 2
disp([Q1(1,:) D1(1,:)])                      % want 0.5 1 1 0.5

% Test 3: ray along the bottom edge, w = 1 px (so w/p = 0.5)
A3 = make_forward(P2, [0 0], [1 0], 1);
A3_hand = [exp(-1.125) exp(-0.125) exp(-1.125) exp(-0.125)];
disp(A3)                                     % about 0.3247 0.8825 0.3247 0.8825
disp(norm(A3 - A3_hand))                     % want 0

% Test 4: clamp. The ray ends at (0.5, 0), so pixels 3 and 4 are past its end
A4 = make_forward(P2, [0 0], [0.5 0], 1);
A4_hand = [exp(-1.125) exp(-0.125) exp(-1.25) exp(-0.25)];
disp(A4)                                     % about 0.3247 0.8825 0.2865 0.7788
disp(norm(A4 - A4_hand))                     % want 0

% Test 5: measure with nu = 0 returns y = Ax and v = 0
[y5,v5] = measure([1 2; 3 4], [1; 1], 0);
disp(y5')                                    % want 3 7
disp(norm(v5))                               % want 0okjay

%% 1. Check make_forward against the reference (bench, w = 0.8)
[P,Q,D] = values(16,12);
A = make_forward(P,Q,D,0.8);
disp(norm(A - Aref.A,'fro'))                 % want below 1e-8
disp(size(A))                                % want 864 256

%% 2. Test measure
x = make_phantom(16,'shepp');  x = x(:);
[y,v] = measure(A,x,0);   disp(norm(v))      % nu = 0: should print 0
[y,v] = measure(A,x,0.01);
disp(norm(v)/norm(A*x))                      % should be near 0.01

%% 3. Bench: point-source responses and mean cos(theta)
p = 16;  q = 12;
[P,Q,D] = values(p,q);
center = 8 + (8-1)*p;                        % pixel at row 8, column 8
corner = 1;                                  % top-left pixel
for w = [0.8 2]                              % sharp, blurry
    A = make_forward(P,Q,D,w);
    m = size(A,1);
    figure;
    plot(A(:,center)); hold on; plot(A(:,corner));
    legend('center pixel','corner pixel');
    xlabel('measurement i'); ylabel('A e_j');
    title(sprintf('Point-source response, w = %.1f px', w));

    An = A ./ sqrt(sum(A.^2,2));             % each row scaled to length 1
    C  = An*An';                             % entry (i,k) = cos(theta_ik)
    meanCos = (sum(C(:)) - m)/(m^2 - m);     % diagonal is all 1s, so subtract m
    fprintf('w = %.1f px: mean cos(theta) = %.4f\n', w, meanCos);
end

%% 4. Clinical: sensitivity maps and coverage map
p = 64;  q = 32;
[P,Q,D] = values(p,q);
U           = D - Q;
beam_length = sqrt(sum(U.^2,2));             % length of each beam

[~,i1] = min(beam_length);                   % shortest beam (near a corner)
[~,i2] = max(beam_length);                   % longest beam (passes near the center)
[~,i3] = min(abs(beam_length - 0.5));        % a medium beam, length about 0.5
[~,i4] = min(abs(beam_length - 0.8));        % a longer beam, length about 0.8
rays  = [i1 i2 i3 i4];
names = {'shortest','longest','length about 0.5','length about 0.8'};

for w = [0.75 3]
    A = make_forward(P,Q,D,w);
    A(A < 1e-6) = 0;
    A = sparse(A);
    m = size(A,1);
    figure('Name', sprintf('Clinical, w = %.2f px', w));
    for r = 1:4
        subplot(2,3,r)
        img = zeros(p,p);                    % ordinary (full) p x p image
        img(:) = A(rays(r),:);               % fill column by column (same order as X(:))
        imagesc(img)
        axis image; colorbar
        title(names{r})
    end
    subplot(2,3,5)
    img = zeros(p,p);
    img(:) = A'*ones(m,1);                   % coverage map: total sensitivity per pixel
    imagesc(img)
    axis image; colorbar
    title('Coverage map  A^T 1')
end

%% 5. Phantom at p = 16 and p = 64
X16 = make_phantom(16,'shepp');
figure; imagesc(X16); axis image; colormap gray; colorbar
title('Shepp-Logan, p = 16')
X64 = make_phantom(64,'shepp');
figure; imagesc(X64); axis image; colormap gray; colorbar
title('Shepp-Logan, p = 64')
