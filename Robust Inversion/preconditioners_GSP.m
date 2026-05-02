function Preconditioners = preconditioners_GSP(s, alpha, B, M, Size0) 
    [N, K] = size(B);   % Assume B is (N x K) 
    Ne = size(M, 1);     % Number of edges in graph
      
      
    mu(1:K) = 1 ./ (sum(abs(B).^(2-alpha), 1) + sum(abs(M).^(2-alpha), 1)); 
    mu(1+K) = 1 ./ Ne;   
    
    eta(1:N) = 1 ./ (1 + abs(s(:)).^alpha + sum(abs(B).^alpha, 2));      
    eta(1+N:N+Ne) = 1 ./ sum(abs(M).^alpha, 2);     

    Preconditioners.mu_X1toK = reshape(mu(1:K),Size0);
    Preconditioners.mu_Xend = mu(1+K);
    Preconditioners.eta_y = eta(1:N)';
    Preconditioners.eta_z = eta(N+1:end)';   
end
