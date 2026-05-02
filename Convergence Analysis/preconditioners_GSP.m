function Preconditioners = preconditioners_GSP(s, alpha, B, M)
    [N, K] = size(B);   % Assume B is (N x K) 
    Ne = size(M, 1);     % Number of edges in graph
      
      
    mu(1:K) = 1 ./ (sum(abs(B).^(2-alpha), 1) + sum(abs(M).^(2-alpha), 1)); 
    mu(1+K) = 1 ./ N;   
    mu(2+K) = 1 ./ sum(abs(s).^(2-alpha));  

    eta(1:N) = 1 ./ (1 + abs(s(:)).^alpha + sum(abs(B).^alpha, 2));      
    eta(1+N:N+Ne) = 1 ./ sum(abs(M).^alpha, 2);   

    Preconditioners.mu_X1toK = spdiags(mu(1:K)',0,N,N);
    Preconditioners.mu_Xend = mu(1+K);
    Preconditioners.mu_XK2 = mu(2+K);
    Preconditioners.eta_y = spdiags(eta(1:N)',0,N,N);%reshape(eta(1:N),Size1);
    Preconditioners.eta_z = spdiags(eta(N+1:end)',0,Ne,Ne);   
end

