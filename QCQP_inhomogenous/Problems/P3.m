function PROBLEM = P3(n, m)
%  inhomogeneous QCQP:
%  min x'Ax + 2b'x + c
%  s.t. x'Bx + 2b'x + c >= 0


% rng(0);  % 固定随机种子
% n = 100;  % 自变量维数
% m = 10;  % 约束个数
r = n;
A_rand = randn(n, n);
A0 = A_rand * A_rand';  % 目标函数中的矩阵，要求半正定
b0 = randn(n, 1);
c0 =  b0' / A0 * b0 + rand;  % b0' * inv(A0) * b0;
A = [A0, b0; 
    b0', c0];
d = n^3 * norm(A);  % d越大，违反的约束越多
B = [];
for i = 1:m
    B_rand = randn(n, r);
    B_ = B_rand * B_rand';
    b_ = randn(n, 1);
%     c_ = b_' / B_ * b_;  % b_' * inv(B_) * b_;  % 保证了二次约束>0
    c_ = - rand * d;
    temp_mat = [B_, b_; b_', c_];  % ./ d;  %  
    B(:, :, i) = temp_mat;
end

B(:, :, m+1) = [zeros(n, n), zeros(n,1);  
                zeros(1, n), 1];         % 最后一个约束为等式约束

PROBLEM.A = A;
PROBLEM.B = B;
PROBLEM.n = n;
PROBLEM.m = m;
PROBLEM.fun = @(x) x'*A0*x + 2 * b0'*x + c0;
end



