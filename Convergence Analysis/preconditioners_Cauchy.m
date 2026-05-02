function Preconditioners = preconditioners_Cauchy(s, alpha, B)

    [N, K] = size(B);   % Assume B is (N x K)  
    
    
    % Construct matrix A
    A = [B, ones(N,1)];
    
    % Construct matrix G
    G = [-A, s];       
    
    mu = 1 ./ sum(abs(A).^(2-alpha), 1) ;   
    
    eta = 1 ./ sum(abs(G).^alpha, 2);         

    Preconditioners.mu_X1toK = spdiags(mu(1:K)',0,K,K);  
    Preconditioners.mu_Xend  = mu(1+K); 
    Preconditioners.eta_y    = spdiags(eta,0,N,N); 
end

