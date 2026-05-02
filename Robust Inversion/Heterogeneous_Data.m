function epsilon = Heterogeneous_Data(noise_Types, N,K)
M = N; 
x = (1:M) / M; % x_i values 
epsilon = zeros(M,K);
for k = 1:K 
    for i =1:M  
%% noise
        if noise_Types == 1 % 'Gaussian'
         
                % Noise follows N(0, ((1 + x^2)/4)^2) 
                noise_std = (1 + x(i)^2) / 4;
                epsilon(i,k) = normrnd(0, noise_std); % Gaussian noise 
        
        elseif noise_Types == 2 % 'Beta'
         
                % Noise follows Beta(1, 11 - 10*x)
                alpha = 1;
                beta = 11 - 10 * x(i);
                epsilon(i,k) = betarnd(alpha, beta); % Beta-distributed noise 
        
        elseif noise_Types == 3 % 't-distribution' % heavy-tailed

            dof = 2; % Degrees of freedom, smaller values give heavier tails
            epsilon(i,k) = trnd(dof, 1, 1)/5; % Student's t-distribution with dof=2
        
        elseif noise_Types == 4 % 'Cauchy'% heavy-tailed
            epsilon(i,k) = tan(pi * (rand(1, 1) - 0.5))/5; % Cauchy distribution
        end  
    end
end 


% figure(100);
% plot(1:M, g(:,1), 'k', 'LineWidth', 2); % Plot f(x)
% hold on;
% plot(1:M, y(:,1), 'r.', 'MarkerSize', 10); % Plot noisy signal y
% legend('True Function f(x)', 'Noisy Signal y');
% xlabel('x');
% ylabel('Signal');
% title('Noisy Signal Generation');
% grid on;
%% functions
% function f = piecewise_function(n, x)
% f = zeros(1, n); % Preallocate f
% for i = 1:n
%     if x(i) >= 0.01 && x(i) <= 0.2
%         f(i) = 2.5;
%     elseif x(i) > 0.2 && x(i) <= 0.4
%         f(i) = 1.0;
%     elseif x(i) > 0.4 && x(i) <= 0.6
%         f(i) = 3.5;
%     elseif x(i) > 0.6 && x(i) <= 1.0
%         f(i) = 1.5;
%     end
% end
