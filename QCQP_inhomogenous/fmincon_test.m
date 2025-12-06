function [x, fvel, time] = fmincon_test(A, B, n, m)
AA = A(1:end-1, 1:end-1);
Ab = A(1:end-1, end);
Ac = A(end, end);
x0 = zeros(n, 1);
fun = @(x) x'*AA*x + 2*Ab'*x + Ac;
% lb = zeros(n, 1);
nonlcon = @(x)non_lincon(x, m, B);

% 设置最大运行时间（秒）
maxTime = 60;     % 最大时间限制为60秒
startTime = tic;  % 记录开始时间

% 定义回调函数
outputFcn = @(x, optimValues, state) stopIfTimeout(startTime, maxTime);

% 设置优化选项
options = optimoptions('fmincon', 'OutputFcn', outputFcn, 'Display', 'off');  % 该选项设置算法在每次迭代时调用该函数

[x, fvel] = fmincon(fun, x0, [], [], [], [], [], [], nonlcon, options);
time = toc(startTime);

% 回调函数：检查时间是否超过最大时间
function stop = stopIfTimeout(startTime, maxTime)
    stop = false;
    elapsedTime = toc(startTime);  % 计算已用时间
    if elapsedTime > maxTime
        disp('Maximum time reached, stopping optimization.');
        stop = true;  % 超过最大时间时停止优化
    end
end

function [c, ceq] = non_lincon(x, m, B)
    c = [];
    for i = 1:m
        BB = B(1:end-1, 1:end-1, i);
        Bb = B(1:end-1, end, i);
        Bc = B(end, end, i);
        c(i) = 1 - (x'*BB*x + 2*Bb'*x + Bc);
    end
    ceq = [];
end

end