function Err = MC_LSG(y, lambda, max_iter, Image, B, L) 
% from paper:"Sparse Regularization via Convex Analysis" 见文中generalized MC: Proposition 15

    % 输入参数:  
    % lambda: 正则化参数
    gamma = 0.9; % 步长/松弛相关的参数 

    % 1. 初始化
    [~, n] = size(B);
    x = zeros(n,1);
    v = zeros(n,1);
    
    % 计算算子范数 (谱范数)
    AtA = B' * B;
    Aty = B'*y;
      
    % 2. 设置参数 rho 和 mu  
    rho = max(1, gamma / (1 - gamma)) * L;
    mu = 1.9 / rho; % 取略小于 2/rho 以保证稳定性
    
    % 定义软阈值算子 (Soft Thresholding)
    soft = @(z, th) sign(z) .* max(abs(z) - th, 0);
    
    % 3. 迭代循环
    for ell = 1:max_iter 
        temp_w = AtA*(x + gamma * (v - x))-Aty; 
        w = x - mu * temp_w;  
        u = v - mu * gamma * AtA*(v - x);  
        x = soft(w, mu * lambda);
        v = soft(u, mu * lambda); 
        Err(ell) = norm(x - Image,"fro")/norm(Image(:));
    end 
end

