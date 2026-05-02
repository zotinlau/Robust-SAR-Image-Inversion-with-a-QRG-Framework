function [w_hat, Err] = RGSL_QR_alg_GSP(M, s, B, x0, y0, z0, tau, lambda, MaxIter, alpha, w0)
    % RGSL_QR - Implements the RGSL-QR algorithm for Graph Signal Restoration
    %
    % Inputs:
    %   M       - Weighted graph incidence matrix
    %   s       - Degraded graph signal
    %   B       - Degradation matrix
    %   x0, y0, z0 - Initial variables
    %   tau     - Quantile level
    %   lambda1, lambda2 - Regularization parameters
    %   MaxIter - Maximum number of iterations
    %   alpha   - Exponent for preconditioner computation
    %
    % Output:
    %   w_hat   - Restored graph signal
 


    % Dimensions
    [N, K] = size(B);   % Assume B is (N x K) 
    E = size(M, 1);     % Number of edges in graph


    % Construct matrix A
    A = [B, ones(N,1)];

    % Construct matrix G
    G1 = [-A, s];         % Size: (N x (K+2))
%     G2 = [M, sparse(E,2)]; % Size: (E x (K+2))
%     G = [G1
%          G2];         % Size: ((N+E) x (K+2))

    % Compute preconditioner matrices
%     mu = 1 ./ sum(abs(G).^(2-alpha), 1);    % Compute diagonal values for Σ1
%     eta = 1 ./ sum(abs(G).^alpha, 2);      % Compute diagonal values for Γ1 and Γ2

    mu(1:K) = 1 ./ (sum(abs(A(:,1:K)).^(2-alpha), 1) + sum(abs(M).^(2-alpha), 1)); 
    mu(1+K) = 1 ./ sum(abs(A(:,1+K)).^(2-alpha), 1); 
    mu(2+K) = 1 ./ sum(abs(s).^(2-alpha), 1); 


    eta(1:N) = 1 ./ sum(abs(G1(1:N,:)).^alpha, 2);      
    eta(1+N:N+E) = 1 ./ sum(abs(M).^alpha, 2);      

    MU = spdiags(mu(1:K+1)',0,K+1,K+1);          % Σ2 matrix (only first K elements)
    ETA_Y = spdiags(eta(1:N)',0,N,N);               % Γ1 matrix
    ETA_Z = spdiags(eta(N+1:end)',0,E,E);           % Γ2 matrix


%     [MU,ETA_Y,ETA_Z] = preconditioners(A, lambda, K, N, alpha);

%     Initialize variables
    x = x0;
    y = y0;
    z = z0; 

    % Iterative updates
    for ell = 1:MaxIter
        % Step 1: Update x
        tilde_x = x + MU * (A' * y - [M' * z;0]);
        x_next = tilde_x; % blkdiag(Omega_prime, 1) * tilde_x;
       
        x_next = max(x_next,0); % !!!!
        bar_x = 2 * x_next - x;

        % Step 2: Update y
        tilde_y = y - ETA_Y * (A * bar_x - s);
        y_next = min(max(tilde_y, tau - 1), tau);

        % Step 3: Update z
        tilde_z = z + ETA_Z * M * bar_x(1:K, :);
        z_next = min(N*lambda, max(-N*lambda, tilde_z));
 

        % Update values for next iteration
        x = x_next; y = y_next; z = z_next;

        Err(ell) = norm(x(1:K, :) - w0)/sqrt(K);
    end

    % Output the restored signal
    w_hat = x(1:K, :); 
end
