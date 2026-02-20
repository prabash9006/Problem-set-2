ns = 100:100:10000;

t = zeros(size(ns));
d = zeros(size(ns));  % store det if you want (often over/underflows)

for i = 1:length(ns)
    n = ns(i);
    A = magic(n);

    t0 = cputime;
    d(i) = det(A);
    t(i) = cputime - t0;

    fprintf("n=%d, time=%g sec\n", n, t(i));
end

% Fit tn ≈ C n^3  ->  C ≈ mean(tn / n^3)
C = mean(t ./ (ns.^3));

% Plot measured times and the model C n^3 on a semilog-y plot
figure;
semilogy(ns, t, 'o'); hold on;
semilogy(ns, C*(ns.^3), '-');
grid on;
xlabel('n');
ylabel('CPU time t_n (seconds)');
legend('Measured t_n', sprintf('C n^3,  C=%g', C), 'Location','northwest');
title('Scaling of det(magic(n)) computation time');


%C=4.73965×10^(-11)

%LU Factorization
%why- LU factorization costs about O(n3), which matches the observed 
% t_n ∝ n^3

%% Since the computation time scales like n^3 and still works up to n = 10^4,
% MATLAB cannot be using cofactor expansion (which grows ~ n! and is infeasible).

