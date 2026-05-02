function Err = L1_LSG(y, lambda, max_iter, Image, B)
 
% from Algorithm 1:Iterative Shrinkage-Thresholding Algorithms (ISTA) in paper:"A Survey of Numerical Algorithms that can Solve the Lasso Problems"
% 求解问题: min_{beta} 1/(2n) * ||y - X*beta||_2^2 + lambda * ||beta||_1
% 
% 输入参数: 

    % 设置默认参数
    if nargin < 4, max_iter = 1000; end
    if nargin < 5, tol = 1e-6; end
    
    % 数据维度  
    [n,p] = size(B);
 
    
    % 初始化
    w = zeros(p,1);  % 默认从零开始
    BtB = B'*B;
    Bty = B'*y;
    L = svds(BtB/n,1);
    % ISTA主循环
    for ell = 1:max_iter  
        
        % 步骤1: 梯度下降 (计算 beta - (1/(nL)) * (X'X*beta - X'y))

        w_tilde = w - (BtB*w - Bty)/(n*L);  
        
        % 步骤2: 软阈值操作 (阈值 = lambda / L)
        w = soft_threshold(w_tilde, lambda / L); 
         
        Err(ell) = norm(w - Image,"fro")/norm(Image(:));
    end
 
end
%% functions
% 软阈值函数 (内部嵌套函数)
function y = soft_threshold(x, alpha)
    % 软阈值算子: S(x, alpha) = sign(x) * max(abs(x) - alpha, 0)
    % 对应于论文公式(5)
    y = sign(x) .* max(abs(x) - alpha, 0);
end