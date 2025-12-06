function PSD_matrix = projectToPSD(A)
    % 确保输入矩阵是对称的
    A = (A + A') / 2;
    
    % 对矩阵进行特征值分解
    [V, D] = eig(A);
    
    % 将特征值中的负值替换为零
    D(D < 0) = 0;
    
    % 重构正半定矩阵
    PSD_matrix = V * D * V';
end