% 实验查看近似比
clc, clear, close all
addpath('D:\Program Files\Polyspace\R2020b\bin\cvx')  % 使用CVX求解半定规划(用于验证算法的有效性)
% rng(1)
n = 10;  % 设置问题的维数
m_set = [2, 5:5:100];  % 设置问题的约束个数
tic
N_trails = 1000;
v_sdp = zeros(N_trails, length(m_set));
v_qp = zeros(N_trails, length(m_set));
for i=1:length(m_set)

    for t = 1:N_trails
        m = m_set(i);
        PROBLEM = P3(n, m);  % 按照维数和约束个数随机产生QCQP问题
        A = PROBLEM.A;
        B = PROBLEM.B;
        
        cvx_begin sdp
        variable X(n+1, n+1) symmetric
        minimize( trace(A * X) )
        subject to
        for k = 1:m
            trace(B(:,:,k) * X) >= 1;
        end
        trace(B(:,:,m+1) * X) == 1;
        X >= 0;
        cvx_end
        X_opt = X;
        rank(X)
        v_sdp(t, i) = sum(sum(A .* X_opt));
        
        x_ = - A(1:n, 1:n) \ A(1:n, end);
        feasible = check_feasibility(B, x_)
        if feasible == 1
            eta = [x_; 1];
            f_min = eta' * A * eta;
            x = x_;
            v_qp(t, i) = f_min;
        else
            z = X_opt(1:n, n+1);
            Z = X_opt(1:n, 1:n) - z*z';
            num_samples = 100;
            random_vectors = mvnrnd(z, projectToPSD(Z), num_samples);
            f_min = inf;
            x = random_vectors(1, :)';
            for k =1:num_samples
                ksi = random_vectors(k, :)';  % 列向量
                t_maxL = [];
                eta = [ksi; 1]; eta_ = [x_; 1];
                for j =1:m
                    term1 = 2 * eta' * B(:, :, j) * (eta - eta_);  % b
                    term2 = (eta - eta_)' * B(:, :, j) * (eta - eta_);  % a
                    term3 = eta' * B(:, :, j) * eta - 1;  % c
                    if term1^2 - 4*term2 * term3 < 0  % 某些约束自然满足，此时二次方程无根，跳过该约束即可
                        continue
                    end
                    t_maxL(end+1) = (-term1 + sqrt(term1^2 - 4*term2 * term3)) / (2*term2);  % 计算步长
                end
                t_max = max(t_maxL);
                ksi1 = ksi + t_max * (ksi - x_);
                f1 = ksi1' * A(1:end-1, 1:end-1) * ksi1 + 2*A(1:end-1, end)'*ksi1 + A(end, end);
                
                if f1 < f_min
                    x = ksi;
                    f_min = f1;
                end
            end
            v_qp(t, i) = f_min;     
        end
        
    end
end
toc
%%
bound = v_qp ./ v_sdp;
bound(bound<1) = 1;  % 修正由于半定规划求解器的误差导致的v_qp < v_sdp
bound_maximum = max(bound);
bound_mean = mean(bound);
bound_minimum = min(bound);
figure()
plot(m_set, bound_maximum, 'sr'); hold on % He
plot(m_set, bound_mean, '*r'); hold on
plot(m_set, bound_minimum, 'ob')
legend('maximum', 'mean', 'minimum')
xlabel('m')
ylabel('$\hat{v}_{qp} / v_{sdp}$', 'Interpreter', 'latex');