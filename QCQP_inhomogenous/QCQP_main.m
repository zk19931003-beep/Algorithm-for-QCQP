% 比较算法在多个QCQP问题上的性能

% import problem
clear, clc, close all
addpath('Problems')
rng(1)
n_set = [2, 5, 10, 50, 100, 200];  % 设置问题的维数
m_set = [2, 5, 10, 20, 50, 100, 200, 500];  % 设置问题的约束个数
method_set = { 'ours', 'fmincon_test', 'gurobi_test', 'ipopt_test'};  % 'ours', 'fmincon_test', 'gurobi_test', 'ipopt_test', 'RGD'
legend_methods = {'SDR-DR', 'fmincon', 'gurobi', 'ipopt'};
% ------ initialize -------------------------------------------------------
resultsPath = 'RESULTS/Fvalues.mat';
if exist(resultsPath, 'file') == 2
    load RESULTS/Solutions.mat
    load RESULTS/Fvalues.mat
    load RESULTS/Times.mat
else
    for i=1:length(method_set)
        Solutions.(method_set{i}) = cell(length(n_set), length(m_set));
        Fvalues.(method_set{i}) = zeros(length(n_set), length(m_set));
        Times.(method_set{i}) = zeros(length(n_set), length(m_set));
    end
end
% ---------算法求解--------------------------------------------------------
for i=1:length(n_set)
    for j = 1:length(m_set)
        n = n_set(i);
        m = m_set(j);
        PROBLEM = P3(n, m);  % 按照维数和约束个数随机产生QCQP问题
        A = PROBLEM.A;
        B = PROBLEM.B;
        
        for k=1:length(method_set)
            method = str2func(method_set{k});  % 第k个算法
            [x, f_min, time] = feval(method,A, B, n, m);
            Solutions.(method_set{k}){i, j} = x;
            Fvalues.(method_set{k})(i, j) = f_min;
            Times.(method_set{k})(i, j) = time;
        end
    end
end
%% ------ save results------------------------------------------------------
save 'RESULTS/Fvalues.mat' Fvalues
save 'RESULTS/Times.mat' Times
save 'RESULTS/Solutions.mat' Solutions

fileName = 'RESULTS/Result.xlsx';
sheet_TimeResult = 1;  % 工作表编号
sheet_FvalueResult = 2;
row_idx = 2;  % 初始写入的起始行数
method_set = fieldnames(Fvalues);
for i = 1:length(method_set)
    method = method_set{i};
    dataTime = Times.(method)';
    dataTime = dataTime(:)';
    writematrix(dataTime, fileName, 'Sheet', sheet_TimeResult, 'Range', ['B' num2str(row_idx)]);
    
    dataFvalue = Fvalues.(method)';
    dataFvalue = dataFvalue(:)';
    writematrix(dataFvalue, fileName, 'Sheet', sheet_FvalueResult, 'Range', ['B' num2str(row_idx)]);
    
    row_idx = row_idx + 1; 
end

% -------------------------------------------------------------------------
%% 算法CPU时间比较（所有子图放在一个图窗中）
figure('Name', 'CPU Time');
method_set = fieldnames(Fvalues);
for i = 1:length(n_set)
    subplot(3, ceil(length(n_set)/3), i);
    for j = 1:length(method_set)
        method = method_set{j};
        y = Times.(method)(i, :);
        plot(m_set, y, 'o-', 'DisplayName', method); hold on;
    end
    title(['n = ', num2str(n_set(i))]);
    xlabel('m');
    ylabel('CPU time (second)');
    legend(legend_methods, 'Location', 'best');
    grid on;
end

%% 算法精度图（所有子图放在一个图窗中）
figure('Name', '算法精度比较图');
for i = 1:length(n_set)
    subplot(3, ceil(length(n_set)/3), i);
    for j = 1:length(method_set)
        method = method_set{j};
        y = Fvalues.(method)(i, :);
        plot(m_set, y, 'o-', 'DisplayName', method); hold on;
    end
    title(['n = ', num2str(n_set(i))]);
    xlabel('m');
    ylabel('function value');
    legend(legend_methods, 'Location', 'best');
    grid on;
end

