function [Image_hat, Err] = Graph_LSG(Weight, ...
                                    degradedImage, ...  
                                    lambda, MaxIter, Image, ...
                                    Image_size, mu, eta, ...
                                    indx, filterCoef)
 % from "On a generalization of the iterative soft-thresholding algorithm
 % for the case of non-separable penalty"

    % Dimensions
    S = degradedImage;  s = S(:);   

    w = zeros(Image_size);  
    z = zeros(size(Weight,1),1);

    % Iterative updates
    Err = zeros(MaxIter,1); 
    for ell = 1:MaxIter    
        BTs = Filter_random_upsample(s, indx, filterCoef, Image_size);
        Bw = random_downsample_Filter(w, indx, filterCoef);
        BTBw = Filter_random_upsample(Bw, indx, filterCoef, Image_size);
        w_bar   = w + mu*(BTs - BTBw) - mu*reshape(Weight'*z, Image_size);
%         w_bar   = w + mu*B'*(s - B*w) - mu*Weight'*z;  

        z = project_l2_ball_scalar(z + eta/mu*Weight*w_bar(:), lambda);
        w = w + mu*(BTs - BTBw) - mu*reshape(Weight'*z, Image_size); 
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
function p = project_l2_ball_scalar(u, lambda)
% 将标量u投影到半径为lambda的L2球（区间）上
% 输入:
%   u      - 输入标量
%   lambda - 球半径 (非负)
% 输出:
%   p      - 投影结果
    p = u;
    ind = abs(u) > lambda;
    p(ind) = lambda*u(ind)./abs(u(ind)); 
end

