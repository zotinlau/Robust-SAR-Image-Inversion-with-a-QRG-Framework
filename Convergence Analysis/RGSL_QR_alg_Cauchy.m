function [Image_hat, Err] = RGSL_QR_alg_Cauchy(degradedImage, ...
                                    Initialization, ...
                                    Preconditioners, ...
                                    tau, gamm, lambda, ...
                                    MaxIter, Image, B)
    N = length(degradedImage);
    MU_X1toK = Preconditioners.mu_X1toK;
    MU_Xend = Preconditioners.mu_Xend;
    ETA_y = Preconditioners.eta_y; 

    % Dimensions
    s = degradedImage(:); 
    
    X_1toK = Initialization.X0_1toK;
    X_end  = Initialization.X0_end;
    y      = Initialization.y0; 

    % Iterative updates
    Err = zeros(MaxIter,1); 
    for ell = 1:MaxIter
        % Step 1: Update x 
        X_1toK_tilde = X_1toK + MU_X1toK*B'*y;
        X_1toK_next = CauchyProx(X_1toK_tilde, gamm, lambda*N*diag(MU_X1toK));   

        X_end_next   = X_end  + MU_Xend*sum(y);
 
        X_1toK_bar   = 2*X_1toK_next - X_1toK;
        X_end_bar    = 2*X_end_next - X_end; 

        % Step 2: Update y
        Bx = B*X_1toK_bar; 
        y_tilde = y - ETA_y*(Bx + X_end_bar - s);
        y_next  = min(max(y_tilde, tau - 1), tau); 

        % Update values for next iteration
        X_1toK = X_1toK_next; 
        X_end  = X_end_next; 
        y      = y_next; 

        Err(ell) = norm(X_1toK - Image,"fro")/norm(Image(:));
    end

    % Output the restored signal
    Image_hat = X_1toK; 
end

