clc, clear, close all
addpath('Problems')
% rng(3)
n = 2;  % 自变量维数
m = 30;  % 约束个数
PROBLEM = P3(n, m);
% fun = PROBLEM.fun;
A = PROBLEM.A;
B = PROBLEM.B;
% 对问题作图
lb = -30;
ub = 30;
if n == 2
    x_range = linspace(lb, ub, 100);
    y_range = linspace(lb, ub, 100);
    [X, Y] = meshgrid(x_range, y_range);
    % 计算目标函数值 Z = x^T A x
    Z = A(1,1) * X.^2 + 2*A(1,2)*X.*Y + A(2,2)*Y.^2 + A(1, 3)*X + A(2, 3)*Y + A(3, 3);
    
    % 绘制目标函数等高线
    figure;
    contour(X, Y, Z, 50, 'LineWidth', 0.5);
    colormap(parula);
    xlabel('x_1'); ylabel('x_2');
    title('目标函数及可行域');
    hold on;
    % 生成约束的椭圆
    theta = linspace(0, 2*pi, 100);
    for i=1:m
        B_ = B(:, :, i);
        BB = B_(1:2, 1:2);
        Bb = B_(1:2, 3);
        Bc = B_(3, 3);
        f = BB(1,1)*X.^2 + 2*BB(1,2)*X.*Y + BB(2,2)*Y.^2 + 2*Bb(1)*X + 2*Bb(2)*Y + Bc;
        C = contourc(X(1, :), Y(:, 1), f, [1, 1]);  % 拿到约束椭圆区域
        if isempty(C)
            continue
        end
        num = C(2,1);
        x1 = C(1,2:1+num);
        y1 = C(2,2:1+num);
        fill(x1, y1, [0.5 0.5 0.5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');  % 对椭圆区域填充灰色
        hold on
    end
    
    % legend('目标函数等高线','约束不可行域');
    axis equal;
    xlim([lb, ub]);
    ylim([lb, ub]);
    grid on;
end
%% 算法
startTime = tic;  % 记录开始时间
x_ = - A(1:n, 1:n) \ A(1:n, end);  % 不考虑约束条件时的最优解
plot(x_(1), x_(2), 'b*')
feasible = check_feasibility(B, x_);
if feasible == 1
    time = toc(startTime);
    f_min = PROBLEM.fun(x_);
else
    gamma = 20;  % 正则项参数（越大问题逼近越好）
    obj_dual = get_dual(A, B, m+1, gamma);  % 对偶问题目标函数
    grad_dual = get_grad(A, B, m+1, gamma);  % 对偶问题梯度函数
    
    u0 = ones(m+1, 1);  % 初始点
    u0(end) = 1;
    fun = @(u)deal(obj_dual(u), grad_dual(u));
    options = optimoptions('fmincon', 'SpecifyObjectiveGradient', true, 'Display','off');  % , 'Algorithm', 'interior-point'
    lb = [zeros(m,1); -Inf];
    [u, f_fmincon] = fmincon(fun, u0, [], [], [], [], lb, [], [], options);
%     [f_GDSO, u] = GDSO(obj_dual, grad_dual, u0, 2000);
%     options = optimoptions('fminunc', 'SpecifyObjectiveGradient', true, 'Display','off');
%     [u, f_BFGS] = fminunc(fun, u0, options);
%     u(1:end-1) = max(u(1:end-1), 0);
    % ub = Inf*ones(size(lb));
    % [u, ~] = LBFGSB(fun, u0, lb, ub, []);
    % L = 2e3;
    % u = ODE_APG_var_GR(obj_dual, grad_dual, u0, L);
    
    %     H = -A;
    %     for i = 1:m+1
    %         H = H + u(i) * B(:, :, i);
    %     end
    H = -A + sum(B .* reshape(u, 1, 1, []), 3);
    H_p = projectToPSD(H);  % 将H投影到正半定矩阵空间
    X_opt = gamma * H_p;  % SDP的解
    
    %% 使用CVX求解半定规划(用于验证算法的有效性)
    %     addpath('D:\Program Files\Polyspace\R2020b\bin\cvx')
    %     startTimeCVX = tic;
    %     cvx_begin sdp
    %         variable X(n+1, n+1) symmetric
    %         minimize( trace(A * X) )
    %         subject to
    %             for i = 1:m
    %                 trace(B(:,:,i) * X) >= 1;
    %             end
    %             trace(B(:,:,m+1) * X) == 1;
    %             X >= 0;
    %     cvx_end
    %     X_opt1 = X;
    %     toc(startTimeCVX)
    %     r1 = rank(X_opt1, 1e-4)
    %% 随机化产生解的方法
    r = rank(X_opt, 1e-4)  % 检查半定松弛是否是紧的
    %     if r == 1
    %         x = X_opt(:, end);
    %         if x(end) > 0
    %             x(end) = 1;
    %         else
    %             x(end) = -1;
    %         end
    %         x = x / x(end);  % 齐次解转化为非齐次解
    % %         plot(x(1), x(2), 'ro')
    %         f_min = x' * A * x;
    %         x = x(1:end-1);
    %     else
    % 非齐次QCQP问题的随机化方法
    num_samples = 20;
    %     [x, f_min] = get_solution(X_opt, A, B, n, m, num_samples);
    z = X_opt(1:n, n+1);
    Z = X_opt(1:n, 1:n) - z*z';
    random_vectors = mvnrnd(z, projectToPSD(Z), num_samples);
    f_min = inf;
    x = random_vectors(1, :)';
    hold on
    plot(random_vectors(:,1), random_vectors(:,2), '.k')  % 对产生的随机向量作图
    
    for i =1:num_samples
        ksi = random_vectors(i, :)';  % 列向量
        t_maxL = [];
        t_minL = [];
        eta = [ksi; 1]; eta_ = [x_; 1];
        for j =1:m
            %                 BB = B(1:end-1, 1:end-1, j);
            %                 Bb = B(1:end-1, end, j);
            %                 Bc = B(end, end, j);
            %                 term1 = (ksi' * BB + Bb') * (ksi - x_);
            %                 term2 = (ksi - x_)' * BB * (ksi - x_);
            %                 term3 = ksi' * BB * ksi + 2*Bb'*ksi + Bc - 1 ;
            term1 = 2 * eta' * B(:, :, j) * (eta - eta_);  % b
            term2 = (eta - eta_)' * B(:, :, j) * (eta - eta_);  % a
            term3 = eta' * B(:, :, j) * eta - 1;  % c
            if term1^2 - 4*term2 * term3 < 0  % 某些约束自然满足，此时二次方程无根，跳过该约束即可
                continue
            end
            t_maxL(end+1) = (-term1 + sqrt(term1^2 - 4*term2 * term3)) / (2*term2);  % 计算步长
            t_minL(end+1) = (-term1 - sqrt(term1^2 - 4*term2 * term3)) / (2*term2);
        end
        t_max = max(t_maxL);
        t_min = min(t_minL);
        ksi1 = ksi + t_max * (ksi - x_);
        ksi2 = ksi + t_min * (ksi - x_);
        %             plot(ksi1(1), ksi1(2), 'ro')  % 对投影到可行域的点作图
        %             hold on
        %             plot(ksi2(1), ksi2(2), 'go')  % 对投影到可行域的点作图
        f1 = ksi1' * A(1:end-1, 1:end-1) * ksi1 + 2*A(1:end-1, end)'*ksi1 + A(end, end);
        f2 = ksi2' * A(1:end-1, 1:end-1) * ksi2 + 2*A(1:end-1, end)'*ksi2 + A(end, end);
        if f1 < f2
            ksi = ksi1;
            f = f1;
        else
            ksi = ksi2;
            f = f2;
        end
        plot(ksi(1), ksi(2), 'ro')  % 对投影到可行域的点作图
        
        if f < f_min
            x = ksi;
            f_min = f;
        end
    end
    %         hold on
    %         plot(x(1), x(2), 'r*')
end
time = toc(startTime);
% end
% time
% f_min