rng(1);                          % makes the random picks repeatable
nS = 20;                         % start with 2 to test, then change to 20
m = 150;
J = zeros(nS, 4);               % columns: random, strongest, even, mine
fullM = zeros(nS, 1);           % number of candidate rows for each scanner

for seed = 1:nS
    D = make_scanner(seed);
    A = D.A;
    fullM(seed) = size(A, 1);

    J(seed,1) = score_design(D,pick_random(A, m));     % random
    J(seed,2) = score_design(D,pick_strongest(A, m));     % strongest
    J(seed,3) = score_design(D,pick_even(A,m));     % even
    J(seed,4) = score_design(D, choose_measurements(A, m));  % mines
end

mean(J)
min(J)

figure
boxplot(J, 'Labels', {'random','strongest','even', 'mine'})
ylabel('J (% improvement over random)')
title('Step 1: Strategies on 20 scanners')