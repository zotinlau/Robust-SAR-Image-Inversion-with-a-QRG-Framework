clearvars
% close all
clc



% Define signal length

K = 256;                % 信号长度
% num_blocks = 20;     % Number of piecewise-smooth segments
% block_width = 10;   % Width of each segment
% signal = generate_sparse_piecewise_smooth_signal(K, num_blocks, block_width);
 



signal = zeros(K,1);
% Define the steps and levels
signal(21:40) = 5*randn(1) * hanning(20);
signal(41:50) = .3*randn(1) * hanning(10);
signal(61:80) = 0;
signal(81:100) = -5*randn(1) * hanning(20);
signal(101:110) = .5*randn(1) * hanning(10);
signal(121:160) = 0;
signal(161:168) = 6*randn(1) * hanning(8);
signal(181:195) = .2*randn(1) * hanning(15);
signal(196:210) = 0;
signal(211:220) = 6*randn(1) * hanning(10);



% Plot the signal
figure;
plot(signal, 'b', 'LineWidth', 1.0);
xlabel('');
ylabel('');
xlim([0 K]);
grid on;
title('Step-like Signal');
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
tau = 0.4;
MaxIter = 20000; 
Num_Exper = 100;

alpha = 0.6;


parfor ex = 1:Num_Exper
    ex
    B = randn(N,K);
    epsilon = randn(N,1);
    degradedImage = B*signal + epsilon;
    id_outlier = randperm(N, 10);
    degradedImage(id_outlier) = degradedImage(id_outlier) + ones(10,1)*50;


%     epsilon = HeavyTailedNoise_Generation('t-distribution',[N,1]);% cauchy ; t-distribution
%     degradedImage = B*signal + 01*epsilon;
    %% Preconditioned Graph-QRG
    Precond_GSP = preconditioners_GSP(degradedImage, alpha, B, Weight_incid);
    
    lambda = 7.0;  % Gaussian 1; t-distribution 7;cauchy 7
    [imag_GSP(:,ex), Err_GSP(:,ex), Residual_GSP(:,ex)] = Graph_QRG(Weight_incid, ...
                                                    degradedImage, ...
                                                    Initialization_grasp, ...
                                                    Precond_GSP, ...
                                                    tau, lambda, ...
                                                    MaxIter, signal, B); 

    %% Preconditioned L1-QRG
    Precond_L1 = preconditioners_L1(degradedImage, alpha, B); 
    lambda = 5; % Gaussian 1.5; t-distribution 5;cauchy 5  
    [imag_L1(:,ex), Err_L1(:,ex), Residual_L1(:,ex)] = L1_QRG(degradedImage, ...
                                                Initialization_L1, Precond_L1, ...
                                                tau, lambda, ...
                                                MaxIter, signal, B);
     
    
    %% Preconditioned MC-QRG
    lambda = 5;  % Gaussian 1.5; t-distribution 5;cauchy 5
    gamm = 600;  % Gaussian 8; t-distribution 8;cauchy 8
    [imag_MC(:,ex), Err_MC(:,ex), Residual_MC(:,ex)] = MC_QRG(degradedImage, ...
                                    Initialization_MC, Precond_L1, ...
                                    tau, gamm, lambda, ...
                                    MaxIter, signal, B);
   
end

%% plot

figure(13)
set(gcf, 'Position', [100 100 1600 620]);
subplot(121)
hold on; plot(1:MaxIter, 20*log10(mean(Err_GSP,2)),'-*',...,
    'Color',[1 0 0],'LineWidth',1,"MarkerIndices",1:MaxIter/20:MaxIter)
hold on; plot(1:MaxIter, 20*log10(mean(Err_L1,2)),'-+',...,
    'Color',[0 1 0],'LineWidth',1,"MarkerIndices",1:MaxIter/20:MaxIter)
hold on; plot(1:MaxIter, 20*log10(mean(Err_MC,2)),'-x',...,
    'Color',[0 0 1],'LineWidth',1,"MarkerIndices",1:MaxIter/20:MaxIter)
legend_handle = legend('Graph-QRG','$\ell_1$-QRG','MC-QRG'); 

set(legend_handle, 'Location', 'best', 'FontSize', 10);

set(legend_handle,'Interpreter','latex')
xlabel('Iterations');
ylabel('RMSE(dB)');



figure(11)
set(gcf, 'Position', [100 100 1600 620]/2);
subplot(131)
hold on; plot(1:MaxIter, 20*log10(mean(Residual_GSP,2)),'-*',...,
    'Color',[1 0 0],'LineWidth',1,"MarkerIndices",1:MaxIter/8:MaxIter)
hold on; plot(1:MaxIter, 20*log10(mean(Residual_L1,2)),'-+',...,
    'Color',[0 1 0],'LineWidth',1,"MarkerIndices",1:MaxIter/8:MaxIter)
hold on; plot(1:MaxIter, 20*log10(mean(Residual_MC,2)),'-x',...,
    'Color',[0 0 1],'LineWidth',1,"MarkerIndices",1:MaxIter/8:MaxIter) 
legend_handle = legend('Graph-QRG','$\ell_1$-QRG','MC-QRG'); 

set(legend_handle, 'Location', 'best', 'FontSize', 10);

set(legend_handle,'Interpreter','latex')
xlabel('Iterations');
ylabel('Combined primal-dual residuals(dB)');
% 
