function grad_dual = get_grad(A, B, m, gamma)
% 构造对偶问题目标函数的梯度
%
%

    function grad = grad_d(u)
%         H = -A;
%         for i = 1:m
%             H = H + u(i) .* B(:, :, i);
%         end
        H = -A + sum(B .* reshape(u, 1, 1, []), 3);
        H_p = projectToPSD(H);  % 将H投影到正半定矩阵空间
        
%         grad = zeros(m, 1);
%         for i = 1:m
%             grad(i) = trace(B(:, :, i)' * H_p);
%         end
        grad = squeeze(sum(sum(B .* H_p, 1), 2));
        grad = gamma .*  grad - ones(m,1);
        
    end
    
grad_dual = @(x)grad_d(x);

end


