function Preconditioners = preconditioners_L1(s, alpha, B, Size0)

Mu = 0.001;  % Gaussian 1.5; t-distribution 0.001;cauchy 0.001
Eta = 0.001;
    [N, K] = size(B);   % Assume B is (N x K)  
        
    mu(1:K) = 1 ./ (sum(abs(B).^(2-alpha), 1) + 1 + (K-1)*0.000001^(2-alpha));     
    
    eta(1:N) = 1 ./ (1 + abs(s(:)).^alpha + sum(abs(B).^alpha, 2));      
    eta(1+N:N+K) = ones(1,K);     

    Preconditioners.mu_X1toK = Mu;reshape(mu(1:K),Size0);
    Preconditioners.mu_Xend = Mu;1 ./ K;
    Preconditioners.eta_y = Eta;eta(1:N)';
    Preconditioners.eta_z = Eta;ones(K,1);   
end


