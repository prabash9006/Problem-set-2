%% PS2_Q3_C  -  Problem 3(c): condition number of A as a function of epsilon

clear; clc;

ks = 0:9;
epsvals = 10.^(-ks);

K2   = zeros(size(epsvals));   % 2-norm condition number
K1   = zeros(size(epsvals));   % 1-norm condition number (optional)
Kinf = zeros(size(epsvals));   % inf-norm condition number (optional)

for i = 1:length(epsvals)
    epsilon = epsvals(i);

    A = [ 2      -2     0;
          epsilon-2  2  0;
          0      -1     3 ];

    K2(i)   = cond(A);        % default is 2-norm
    K1(i)   = cond(A,1);
    Kinf(i) = cond(A,inf);

    fprintf('epsilon = 1e-%d:  cond2(A)=%.4e,  cond1(A)=%.4e,  condinf(A)=%.4e\n', ...
            ks(i), K2(i), K1(i), Kinf(i));
end

% Plot cond2(A) vs epsilon
figure;
loglog(epsvals, K2, 'o-');
grid on;
xlabel('\epsilon');
ylabel('cond_2(A)');
title('Problem 3(c): Condition number cond_2(A) vs \epsilon');

% Optional: check scaling ~ 1/epsilon by plotting epsilon*cond2(A)
figure;
loglog(epsvals, epsvals.*K2, 's-');
grid on;
xlabel('\epsilon');
ylabel('\epsilon \cdot \mathrm{cond}_2(A)');
title('Check scaling: \epsilon \cdot cond_2(A) (should be ~ constant)');
