function [x, f_min, time] = gurobi_test(A, B, n, m)
%
%
%

AA = A(1:end-1, 1:end-1);
Ab = A(1:end-1, end);
Ac = A(end, end);

gurobi_setup; % 加载Gurobi环境
model.Q = sparse(AA); % 目标函数的二次项：x'Qx
model.obj = 2*Ab; % 无线性项
model.modelsense = 'min'; % 求最小值

% 添加一个空的线性约束部分
model.A = sparse(0, n);       % 空的线性约束矩阵
model.rhs = [];               % 空的右侧向量
model.sense = '';             % 空的约束方向

% 添加二次约束 x'A_ix >= 1
model.quadcon = struct;                        % 初始化二次约束结构体
for i = 1:m
    BB = B(1:end-1, 1:end-1, i);
    Bb = B(1:end-1, end, i);
    Bc = B(end, end, i);

    model.quadcon(i).Qc = sparse(BB);  % x'B_ix 中的B_i矩阵
    model.quadcon(i).q = 2*Bb;           % 无线性项
    model.quadcon(i).rhs = 1 - Bc;                  % 右侧的值 1
    model.quadcon(i).sense = '>';              % 大于等于约束
end

params.outputflag = 0; % 不显示求解过程
params.NonConvex = 2; % 允许非凸二次规划
params.TimeLimit = 60;  % 最大求解时间为60秒
% 求解模型
starTime = tic;
result = gurobi(model, params);
time = toc(starTime);
if isfield(result, 'x')
    x = result.x;
    f_min = result.objval + Ac;
else
    x = zeros(n, 1);
    f_min = inf;
end

end
