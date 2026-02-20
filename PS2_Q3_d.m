ks = 0:9;
epsvals = 10.^(-ks);

xtrue = [1;1;1];
relerr_crout = zeros(size(epsvals));
relerr_lu    = zeros(size(epsvals));

for i = 1:length(epsvals)
    eps = epsvals(i);
    A = [2 -2 0;
         eps-2 2 0;
         0 -1 3];
    b = A*xtrue;

    % --- Crout (no pivoting) ---
    [L,U] = crout_nopivot(A);
    y = forward_sub(L,b);
    xhat = back_sub(U,y);

    relerr_crout(i) = norm(xhat - xtrue)/norm(xtrue);

    % --- Built-in LU with pivoting ---
    [L2,U2,P] = lu(A);
    y2 = L2\(P*b);
    xhat2 = U2\y2;

    relerr_lu(i) = norm(xhat2 - xtrue)/norm(xtrue);
end

figure;
loglog(epsvals, relerr_crout, 'o-', epsvals, relerr_lu, 's-');
grid on;
xlabel('\epsilon'); ylabel('relative error');
legend('Crout (no pivot)', 'MATLAB lu (pivoting)', 'Location','best');
title('Relative error vs \epsilon');
