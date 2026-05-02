function [Image_hat, Err] = RGSL_QR_alg_MCP(degradedImage, ...
                                    Initialization, ...
                                    Preconditioners, ...
                                    tau, gamm, lambda, ...
                                    MaxIter, Image, ...
                                    B)
    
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
        X_1toK_tilde = X_1toK + MU_X1toK*(B'*y - z);
        X_end_tilde  = X_end + MU_Xend*sum(y);
     

        X_1toK_next  = clip(-gamm, gamm, gamm*X_1toK_tilde./(gamm - lambda*N*diag(MU_X1toK)));     
        X_end_next   = X_end_tilde;
    
        X_1toK_bar   = 2*X_1toK_next - X_1toK;
        X_end_bar    = 2*X_end_next - X_end;
 
        y_tilde = y - ETA_y*(B*X_1toK_bar + X_end_bar - s);
        y_next  = min(max(y_tilde, tau - 1), tau);
    
        z_tilde = z + ETA_z * X_1toK_bar(:);
        z_next = clip(-lambda*N, lambda*N, z_tilde); % min(lambda*N, max(-lambda*N, z_tilde));
    
        % Update values for next iteration
        X_1toK = X_1toK_next; 
        X_end  = X_end_next; 
        y = y_next; 
        z = z_next;
    
        Err(ell) = norm(X_1toK - Image,"fro")/norm(Image(:));
    end

    % Output the restored signal
    Image_hat = X_1toK; 
end

function y = clip(gam1, gam2,u)
y = min(gam2, max(gam1, u));
end


