function obj_dual = get_dual(A, B, m, gamma)
% 构造对偶问题的目标函数
%
%

    function f = dual(u)
%         H = -A;
%         for i = 1:m
%             H = H + u(i) .* B(:, :, i);
%         end
        H = -A + sum(B .* reshape(u, 1, 1, []), 3);
        H_p = projectToPSD(H);  % 将H投影到正半定矩阵空间
        f = gamma / 2 * trace(H_p'* H_p) - sum(u);
    end
    
obj_dual = @(x)dual(x);

end


