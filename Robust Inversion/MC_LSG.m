function [Image_hat, Err] = MC_LSG(degradedImage, ...  
                                                lambda, max_iter, Image, ...
                                                Image_size, B, L, ...
                                                indx, filterCoef) 
% from paper:"Sparse Regularization via Convex Analysis"

    % 输入参数: 
    y = degradedImage;% 观测向量 (m x 1)
    % lambda: 正则化参数
    gamma = 0.9; % 步长/松弛相关的参数
    % max_iter: 最大迭代次数

    % 1. 初始化
    [m, n] = size(B);
    x = zeros(Image_size);
    v = zeros(Image_size);
    
    % 计算算子范数 (谱范数)
    AtA = B' * B;
     
    
    % 2. 设置参数 rho 和 mu (对应图片中的公式)
    rho = max(1, gamma / (1 - gamma)) * L;
    mu = 1.9 / rho; % 取略小于 2/rho 以保证稳定性
    
    % 定义软阈值算子 (Soft Thresholding)
    soft = @(z, th) sign(z) .* max(abs(z) - th, 0);
    
    % 3. 迭代循环
    for ell = 1:max_iter
        
        % 更新 w^(i) 
        temp_w = x + gamma * (v - x);
        Btemp_w = random_downsample_Filter(temp_w, indx, filterCoef); 
        BTBtemp_w_y = Filter_random_upsample(Btemp_w - y, indx, filterCoef, Image_size);
        w = x - mu * BTBtemp_w_y;
%         w = x - mu * B' * (B * temp_w - y);
        
        % 更新 u^(i) 
        Bv_x = random_downsample_Filter(v - x, indx, filterCoef); 
        BtBv_x = Filter_random_upsample(Bv_x, indx, filterCoef, Image_size);
        u = v - mu * gamma * BtBv_x;
%         u = v - mu * gamma * BtB * (v - x);
        
        % 更新 x^(i+1) 和 v^(i+1)
        x = soft(w, mu * lambda);
        v = soft(u, mu * lambda);

        w = min(1, max(0, w));
        
        Err(ell) = norm(x - Image,"fro")/norm(Image(:));
    end
    % Output the restored signal
    Image_hat = w; 
end

%% functions
function X = Filter_random_upsample(x, indx, filterCoef, Size_X)
    L = Size_X(1)*Size_X(2);
    y = zeros(L,1);
    y(indx) = x;
    Y = reshape(y,Size_X); 
    X = imfilter(Y, filterCoef, 'circular');
end

function x = random_downsample_Filter(X, indx, filterCoef)
    Y = imfilter(X, filterCoef, 'circular');
    x = Y(indx(:)); 
end