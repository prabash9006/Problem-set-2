%% PS2_Q7.m
clear; clc; format short g;

A = [16 -28  0;
    -28  53 10;
      0  10 29];

B = [ 1 -2  3 -2;
     -2 20 -2  8;
      3 -2 11 -5;
     -2  8 -5  9];

LA = mychol(A);
LB = mychol(B);

disp('L for A ='); disp(LA);
disp('Check ||A - L*L''||_inf ='); disp(norm(A - LA*LA', inf));

disp('L for B ='); disp(LB);
disp('Check ||B - L*L''||_inf ='); disp(norm(B - LB*LB', inf));

%% -------- Cholesky function (no pivoting) ----------
function L = mychol(M)
    n = size(M,1);
    L = zeros(n);

    for j = 1:n
        % diagonal
        s = 0;
        for k = 1:j-1
            s = s + L(j,k)^2;
        end
        val = M(j,j) - s;
        if val <= 0
            error('Matrix is not SPD (nonpositive pivot at j=%d).', j);
        end
        L(j,j) = sqrt(val);

        % below diagonal
        for i = j+1:n
            s = 0;
            for k = 1:j-1
                s = s + L(i,k)*L(j,k);
            end
            L(i,j) = (M(i,j) - s) / L(j,j);
        end
    end
end
