clearvars
% close all
clc



% Define signal length
K = 256*1;
signal = zeros(K,1);

% Define the steps and levels
signal(21:40) = 5;
signal(41:60) = .3;
signal(61:80) = 0;
signal(81:100) = -5;
signal(101:120) = .0;
signal(121:160) = 0;
signal(161:180) = 8;
signal(181:195) = .0;
signal(196:210) = 0;
% 确定非零元素个数
sparsity_ratio = 0.1;
L = round(K * sparsity_ratio); 
pos = randperm(K, L); % 随机位置 
% 生成具有随机幅度和相位的强散射点
sparse_component = zeros(K, 1);
% 幅度通常远大于背景，反映典型 SAR 目标的强回波
amplitudes = 1.5 + 1.5 * rand(L, 1);  
sparse_component(pos) = amplitudes;
signal = signal + sparse_component;



% sparsity_ratio = 0.02;
% signal = generate_sar_signal(K, sparsity_ratio);
% signal = abs(signal(:));
% signal = signal / norm(signal, 2);
% Plot the signal
% figure;
% plot(signal, 'b', 'LineWidth', 1.0);
% xlabel('');
% ylabel('');
% xlim([0 K]);
% grid on;
% title('Step-like Signal');
N = K;
  
% id_outlier = randperm(N, 2);
% degradedImage(id_outlier) = degradedImage(id_outlier) + [50;50];
% hold on
% plot(degradedImage, '.g', 'LineWidth', 1.0);
% xlabel('');
% ylabel('');
% xlim([0 K]); 
% title('Step-like Signal');


Initialization.X0_1toK = 0.0*zeros(N,1);  
Initialization.X0_end  = 0.0*rand(1);
Initialization.y0      = 0.0*zeros(N,1);

Weight_incid0 = -eye(N) + diag(ones(1,N-1),1);
Weight_incid  = Weight_incid0(1:end-1,:);  
Initialization.z0 = 0.0*rand(size(Weight_incid,1),1); 
Initialization_grasp = Initialization;
Initialization.z0 = 0.0*rand(K,1);
Initialization_L1 = Initialization;
Initialization_MC = Initialization;
Tau = 0.1:0.1:0.9;
MaxIter = 3000; 
Num_Exper = 100;

alpha = 0.6;

SNR_target = 20; % 基准 SNR




 
for ii = 1:length(Tau)
    tau = Tau(ii);
    for ex = 1:Num_Exper
        B = randn(N,K);
        P_signal = mean(abs(B * signal).^2); % 计算信号功率
        sigma_gauss = sqrt(P_signal / (10^(SNR_target/10))); % 高斯标准差
        sigma_gauss_sqrt = sqrt(sigma_gauss);
        Noisetype = 'Greater_than_0';
        switch Noisetype
            case {'Greater_than_0'}  
                gamma = 0.6745 * sigma_gauss_sqrt; % 匹配 MAD
                noise = gamma * skewed_t_rvs(N, 2, 1); 
                noise = abs(noise);   
            case {'less_than_0'}  
                gamma = 0.6745 * sigma_gauss_sqrt; % 匹配 MAD
                noise = gamma * skewed_t_rvs(N, 2, 1); 
                noise = -abs(noise);  
        end 
        degradedImage = B*signal + noise; 
     
        %% Preconditioned Graph-QRG
        Precond_GSP = preconditioners_GSP(degradedImage, alpha, B, Weight_incid);
        
        lambda = 2.5;  % Gauss-implus 3.5；t-distribution 3.5；cauchy 3.5
        [imag_GSP(:,ex), Res_GSP(:,ex), Err_GSP(:,ex)] = Graph_QRG(Weight_incid, ...
                                                degradedImage, ...
                                                Initialization_grasp, ...
                                                Precond_GSP, ...
                                                tau, lambda, ...
                                                MaxIter, signal, B); 
        %% Preconditioned L1-QRG
        Precond_L1 = preconditioners_L1(degradedImage, alpha, B); 
        lambda = 2.5;   % Gauss-implus 2.5；t-distribution 2.5；cauchy 2.5
        [imag_L1(:,ex), Res_L1(:,ex), Err_L1(:,ex)] = L1_QRG(degradedImage, ...
                                                    Initialization_L1, ...
                                                    Precond_L1, ...
                                                    tau, lambda, ...
                                                    MaxIter, signal, B);
         
        %% Preconditioned MC-QRG
        lambda = 2.5;% Gauss-implus 2.5；t-distribution 2.5；cauchy 2.5
        gamm_min = 1;  % Gauss-implus 2.5；t-distribution 2.5；cauchy 7
        [imag_MC(:,ex), Res_MC(:,ex), Err_MC(:,ex)] = MC_QRG(degradedImage, ...
                                        Initialization_MC, ...
                                        Precond_L1, ...
                                        tau, gamm_min, lambda, ...
                                        MaxIter, signal, B);
        
       
    end
    Res_GSP_tau(ii) = mean(Res_GSP(end,:),2);
    Res_MC_tau(ii) = mean(Res_MC(end,:),2);
    Res_L1_tau(ii) = mean(Res_L1(end,:),2);
    
    Err_GSP_tau(ii) = mean(Err_GSP(end,:),2);
    Err_MC_tau(ii) = mean(Err_MC(end,:),2);
    Err_L1_tau(ii) = mean(Err_L1(end,:),2); 
 
end
%% save 
switch Noisetype
    case {'Greater_than_0'}
        Res_tau_Greater_than_0 = {Res_GSP_tau, Res_MC_tau, Res_L1_tau}; 
        Err_tau_Greater_than_0 = {Err_GSP_tau, Err_MC_tau, Err_L1_tau};  
        save('save_data_tau_Asymmetric_noise/Res_tau_Greater_than_0')
        save('save_data_tau_Asymmetric_noise/Err_tau_Greater_than_0') 
    case {'less_than_0'}  
        Res_tau_less_than_0 = {Res_GSP_tau, Res_MC_tau, Res_L1_tau}; 
        Err_tau_less_than_0 = {Err_GSP_tau, Err_MC_tau, Err_L1_tau}; 
        save('save_data_tau_Asymmetric_noise/Res_tau_less_than_0')
        save('save_data_tau_Asymmetric_noise/Err_tau_less_than_0') 
end  
%% plot


Plot_part1_tau_Asymmetric_noise

% 
% 
