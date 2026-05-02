function Err = Graph_LSG(Weight, s,lambda, MaxIter, Image,  mu, eta, B)
 % 实际上from "On a generalization of the iterative soft-thresholding algorithm
 % for the case of non-separable penalty"公式(39)

    % Dimensions    
    [~, k] = size(B);
    w = zeros(k,1);  
    z = zeros(size(Weight,1),1);
    
    Bts = B'*s;
    BtB = B'*B;
    % Iterative updates
    Err = zeros(MaxIter,1); 
    for ell = 1:MaxIter     
        w_bar   = w + mu*(Bts - BtB*w) - mu*Weight'*z;  

        z = project_l2_ball_scalar(z + eta/mu*Weight*w_bar, lambda);

        w = w + mu*(Bts - BtB*w) - mu*Weight'*z;  
        Err(ell) = norm(w - Image,"fro")/norm(Image(:));
    end
 
end

%% functions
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

