function flag = check_feasibility(B, x)
x_ = [x; 1];
y = pagemtimes(B, x_);  
vals = squeeze(pagemtimes(x_', y));
flag = all(vals >= 1);

% flag = 1;
% for i = 1:size(B, 3)
%     eta = [x; 1];
%     if eta' * B(:, :, i) * eta < 1
%         flag = 0;
%         return
%     end
% end

end