function [Image_hat, Err] = Graph_QRG(Weight, ...
                                    degradedImage, ...
                                    Initialization, ...
                                    Preconditioners, ...
                                    Image_size, tau, lambda, ...
                                    MaxIter, Image, ...
                                    indx, filterCoef)
    
    % RGSL_QR - Implements the RGSL-QR algorithm for Graph Signal Restoration 
 
    MU_X1toK = Preconditioners.mu_X1toK;
    MU_Xend = Preconditioners.mu_Xend;
    ETA_y = Preconditioners.eta_y;
    ETA_z = Preconditioners.eta_z;

    % Dimensions
    S = degradedImage;  s = S(:);
    N = size(S,1)*size(S,2);  
    

    X_1toK = Initialization.X0_1toK;
    X_end  = Initialization.X0_end;
    y  = Initialization.y0;
    z  = Initialization.z0;

    % Iterative updates
    Err = zeros(MaxIter,1); 
    for ell = 1:MaxIter 
        BTy = Filter_random_upsample(y, indx, filterCoef, Image_size);
        X_1toK_tilde = X_1toK + MU_X1toK.*(BTy - reshape(Weight'*z, Image_size));
        X_end_tilde  = X_end + MU_Xend*sum(y);
     

        X_1toK_next  = X_1toK_tilde;    
        X_end_next   = X_end_tilde;
    
        X_1toK_bar   = 2*X_1toK_next - X_1toK;
        X_end_bar    = 2*X_end_next - X_end;

        Bx = random_downsample_Filter(X_1toK_bar, indx, filterCoef); 
        y_tilde = y - ETA_y.*(Bx + X_end_bar - s);
        y_next  = min(max(y_tilde, tau - 1), tau);
    
        z_tilde = z + ETA_z .* (Weight * X_1toK_bar(:));
        z_next = min(lambda, max(-lambda, z_tilde));
    
        % Update values for next iteration
        X_1toK = min(1, max(0, X_1toK_next));
        X_end  = X_end_next; 
        y = y_next; 
        z = z_next;
    
        Err(ell) = norm(X_1toK - Image,"fro")/norm(Image(:));
    end

    % Output the restored signal
    Image_hat = X_1toK; 
end

%% functions
function X = Filter_random_upsample(x, indx, filterCoef, Size_X)
    L = Size_X(1)*Size_X(2);
    y = zeros(L,1);
    y(indx) = x;
    Y = reshape(y,Size_X); 
    X = imfilter(Y, filterCoef, 'circular'); % 二维循环卷积：X=Y⊛filterCoef
end

function x = random_downsample_Filter(X, indx, filterCoef)
    Y = imfilter(X, filterCoef, 'circular');% 二维循环卷积：Y=X⊛filterCoef
    x = Y(indx(:)); 
end


