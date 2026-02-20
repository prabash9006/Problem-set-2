%% PS2_Q4: Crout LU (no pivoting), stage-by-stage + residual comparison
clear; clc; format long e;

A = [1, 1 + 0.5e-15, 3;
     2, 2,          20;
     3, 6,           4];

n = size(A,1);

% Crout: A = L*U, with U having 1s on diagonal
L = zeros(n);
U = eye(n);

disp('A ='); disp(A);

for j = 1:n
    % Compute column j of L
    for i = j:n
        L(i,j) = A(i,j) - L(i,1:j-1)*U(1:j-1,j);
    end

    % Compute row j of U (to the right of diagonal)
    for k = j+1:n
        U(j,k) = (A(j,k) - L(j,1:j-1)*U(1:j-1,k)) / L(j,j);
    end

    fprintf('\n--- Stage j = %d ---\n', j);
    disp('L ='); disp(L);
    disp('U ='); disp(U);
end

% Residual for no-pivot Crout
R = A - L*U;

disp(' ');
disp('Residual R = A - L*U (no pivoting) =');
disp(R);

fprintf('||R||_inf = %.6e\n', norm(R,inf));

%% Pivoted LU using MATLAB built-in
[Lp,Up,P] = lu(A);

Rp = P*A - Lp*Up;

disp(' ');
disp('Pivoted LU: [L,U,P] = lu(A)');
disp('P =');  disp(P);
disp('L =');  disp(Lp);
disp('U =');  disp(Up);

disp('Residual Rp = P*A - L*U (pivoting) =');
disp(Rp);

fprintf('||Rp||_inf = %.6e\n', norm(Rp,inf));
