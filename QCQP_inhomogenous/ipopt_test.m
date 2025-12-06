function [x_opt, f_min, time] = ipopt_test(A, B, n, m)
addpath('D:\Program Files\MATLAB\R2016b\bin\casadi-3.6.7-windows64-matlab2018b')
import casadi.*

AA = A(1:end-1, 1:end-1);
Ab = A(1:end-1, end);
Ac = A(end, end);

% 定义变量
x = SX.sym('x', n);

% 定义目标函数
f = x' * AA * x + 2*Ab'*x + Ac;

% 定义约束
g = SX.zeros(m, 1); 
for i = 1:m
    BB = B(1:end-1, 1:end-1, i);
    Bb = B(1:end-1, end, i);
    Bc = B(end, end, i);
    g(i) = x' * BB * x + 2*Bb'*x + Bc - 1;
end

% 创建 NLP 问题
nlp = struct('x', x, 'f', f, 'g', g);

% 配置 IPOPT 求解器
opts = struct;
opts.ipopt.max_cpu_time = 60;      % 设置最大计算时间为10秒
% opts.ipopt.tol = 1e-8;               % 目标函数收敛容忍度
% opts.ipopt.constr_viol_tol = 1e-6;   % 约束收敛容忍度
% opts.ipopt.acceptable_tol = 1e-6;    % 可接受解的容忍度
opts.ipopt.print_level = 0;          % 输出等级
tic
solver = nlpsol('solver', 'ipopt', nlp, opts);
% 初始值和约束上下界
x0 = ones(n, 1);           % 初始值
lbg = zeros(m, 1);          % 约束下界 (g >= 0)
ubg = inf(m, 1);            % 约束上界 (无穷大)

% 求解
sol = solver('x0', x0, 'lbg', lbg, 'ubg', ubg); 
time = toc;
x_opt = full(sol.x);
f_min = full(sol.f);
end