function [Image_hat, Res, Err] = Graph_QRG(Weight, ...
                                    degradedImage, ...
                                    Initialization, ...
                                    Preconditioners, ...
                                    tau, lambda, ...
                                    MaxIter, Image, ...
                                    B)
    
    % RGSL_QR - Implements the RGSL-QR algorithm for Graph Signal Restoration 
 
    MU_X1toK = Preconditioners.mu_X1toK;
    MU_Xend = Preconditioners.mu_Xend;
    MU_XK2  = Preconditioners.mu_XK2;
    ETA_y = Preconditioners.eta_y;
    ETA_z = Preconditioners.eta_z;

    mu_X1toK = diag(MU_X1toK);
    mu_Xend  =  MU_Xend;
    eta_y = diag(ETA_y);
    eta_z = diag(ETA_z);

    % Dimensions
    S = degradedImage;  s = S(:);
    N = length(s);  Ne = size(Weight,1);
    

    X_1toK = Initialization.X0_1toK;
    X_end  = Initialization.X0_end;
    y  = Initialization.y0;
    z  = Initialization.z0;

    % Iterative updates
    Err = zeros(MaxIter,1); 
    for ell = 1:MaxIter  
        X_1toK_tilde = X_1toK + mu_X1toK.*(B'*y - Weight'*z);
        X_end_tilde  = X_end + mu_Xend*sum(y);
     

        X_1toK_next  = X_1toK_tilde;     
        X_end_next   = X_end_tilde;
    
        X_1toK_bar   = 2*X_1toK_next - X_1toK;
        X_end_bar    = 2*X_end_next - X_end;
 
        y_tilde = y - eta_y.*(B*X_1toK_bar + X_end_bar - s);
        y_next  = min(max(y_tilde, tau - 1), tau);
    
        z_tilde = z + eta_z.*Weight * X_1toK_bar(:);
        z_next = proj_infinity_ball(z_tilde, lambda);
    
        v = [y;z]; u = [X_1toK;X_end;1];
        % Update values for next iteration
        X_1toK = X_1toK_next; 
        X_end  = X_end_next; 
        y = y_next; 
        z = z_next;

        v_next = [y;z]; u_next = [X_1toK;X_end;1];
        G = [-B, -ones(N,1), s
             Weight, zeros(Ne,2)];
        p_res = [mu_X1toK;mu_Xend;MU_XK2].*(u - u_next) - G'*(v - v_next);
        d_res = [eta_y;eta_z].*(v - v_next) - G*(u - u_next);
        Res(ell) = p_res'*p_res +  d_res'*d_res;

        Err(ell) = norm(X_1toK - Image,"fro")/norm(Image(:));
    end

    % Output the restored signal
    Image_hat = X_1toK; 
end

%%
function z_proj = proj_infinity_ball(z, gamma) 
    Min = min(1,gamma./abs(z));
    z_proj = Min.*z;
end

