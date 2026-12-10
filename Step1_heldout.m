rng(1);
nS = 20;                         % 20 new scanners
m = 150;
J = zeros(nS, 4);                % columns: random, strongest, even, mine

for i = 1:nS
    seed = 20 + i;               % seeds 21 to 40, which you haven't used
    D = make_scanner(seed);
    A = D.A;

    J(i,1) = score_design(D, pick_random(A, m));
    J(i,2) = score_design(D, pick_strongest(A, m));
    J(i,3) = score_design(D, pick_even(A, m));
    J(i,4) = score_design(D, choose_measurements(A, m));
end

mean(J)
min(J)

figure
boxplot(J, 'Labels', {'random','strongest','even','mine'})
ylabel('J (% improvement over random)')
title('Held-out scanners (seeds 21 to 40)')