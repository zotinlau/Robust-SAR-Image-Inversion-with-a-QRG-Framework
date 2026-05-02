function [Image_hat, Err] = L1_LSG(degradedImage, ...  
                                                lambda, max_iter, Image, ...
                                                Image_size, B, L, ...
                                                indx,  filterCoef)
 
% from Algorithm 1 in paper:"A Survey of Numerical Algorithms that can Solve the Lasso Problems"
% 求解问题: min_{beta} 1/(2n) * ||y - X*beta||_2^2 + lambda * ||beta||_1
% 
% 输入参数:
  y  = degradedImage;%      - 响应变量向量 (n x 1) 
  X  = B;

    % 设置默认参数
    if nargin < 4, max_iter = 1000; end
    if nargin < 5, tol = 1e-6; end
    
    % 数据维度
    n = size(degradedImage(:),1);
    p = size(Image(:)); 
    
 
    
    % 初始化
    w = zeros(Image_size);  % 默认从零开始 
    
    % ISTA主循环
    for ell = 1:max_iter  
        
        % 步骤1: 梯度下降 (计算 beta - (1/(nL)) * (X'X*beta - X'y))

        XTy = Filter_random_upsample(y, indx, filterCoef, Image_size);
        Xw = random_downsample_Filter(w, indx, filterCoef);
        XTXw = Filter_random_upsample(Xw, indx, filterCoef, Image_size);
        grad_step = w - 0.005 * (XTXw - XTy);
        
        % 步骤2: 软阈值操作 (阈值 = lambda / L)
        w = soft_threshold(grad_step, 0.0005);
        w = min(1, max(0, w));
         
        Err(ell) = norm(w - Image,"fro")/norm(Image(:));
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
% 软阈值函数 (内部嵌套函数)
function y = soft_threshold(x, alpha)
    % 软阈值算子: S(x, alpha) = sign(x) * max(abs(x) - alpha, 0)
    % 对应于论文公式(5)
    y = sign(x) .* max(abs(x) - alpha, 0);
end