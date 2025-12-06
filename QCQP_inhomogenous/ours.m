function [x, f_min, time] = ours(A, B, n, m)
time_star = tic;
x_ = - A(1:n, 1:n) \ A(1:n, end);  % 不考虑约束条件时的最优解
feasible = check_feasibility(B, x_);
if feasible == 1
    eta = [x_; 1];
    f_min = eta' * A * eta;
    x = x_;
else
    gamma = 20;  % 正则项参数（越大问题逼近越好）
    obj_dual = get_dual(A, B, m+1, gamma);  % 对偶问题目标函数
    grad_dual = get_grad(A, B, m+1, gamma);  % 对偶问题梯度函数
    
    u0 = ones(m+1, 1);  % 初始点
    u0(end) = 1;
    fun = @(u)deal(obj_dual(u), grad_dual(u));
%     options = optimoptions('fmincon', 'SpecifyObjectiveGradient', true, 'Display','off');  % , 'Algorithm', 'interior-point'
%     lb = [zeros(m,1); -Inf];
%     [u, ~] = fmincon(fun, u0, [], [], [], [], lb, [], [], options);
    options = optimoptions('fminunc', 'SpecifyObjectiveGradient', true, 'Display','off');
    u = fminunc(fun, u0, options);
    u = max(u, 0);
%     H = -A;
%     for i = 1:m+1
%         H = H + u(i) * B(:, :, i);
%     end
    H = -A + sum(B .* reshape(u, 1, 1, []), 3);
    H_p = projectToPSD(H);  % 将H投影到正半定矩阵空间
    X_opt = gamma * H_p;  % SDP的解
    
    % 使用CVX求解半定规划(用于验证算法的有效性)
    % addpath('D:\Program Files\Polyspace\R2020b\bin\cvx')
    % startTime = tic;
    % cvx_begin sdp
    %     variable X(n+1, n+1) symmetric
    %     minimize( trace(A * X) )
    %     subject to
    %         for i = 1:m
    %             trace(B(:,:,i) * X) >= 1;
    %         end
    %         trace(B(:,:,m+1) * X) == 1;
    %         X >= 0;
    % cvx_end
    % X_opt1 = X;
    
    % 随机化产生解的方法
%     r = rank(X_opt, 1e-4);  % 检查半定松弛是否是紧的
%     if r == 1
%         x = X_opt(:, end);
%         if x(end) > 0
%             x(end) = 1;
%         else
%             x(end) = -1;
%         end
%         x = x / x(end); 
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
        for i =1:num_samples
            ksi = random_vectors(i, :)';  % 列向量
            t_maxL = [];
            t_minL = [];
            eta = [ksi; 1]; eta_ = [x_; 1];
            for j =1:m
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
            f1 = ksi1' * A(1:end-1, 1:end-1) * ksi1 + 2*A(1:end-1, end)'*ksi1 + A(end, end);
            f2 = ksi2' * A(1:end-1, 1:end-1) * ksi2 + 2*A(1:end-1, end)'*ksi2 + A(end, end);
            if f1 < f2
                ksi = ksi1;
                f = f1;
            else
                ksi = ksi2;
                f = f2;
            end
            if f < f_min
                x = ksi;
                f_min = f;
            end
        end
%     end
end
time = toc(time_star);