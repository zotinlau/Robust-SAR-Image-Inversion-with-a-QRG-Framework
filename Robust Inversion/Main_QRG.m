clearvars
close all
clc
addpath('.\Image_Data');

 
load('CL1_cr.mat');
orgImage = im2double(x2);   
Image_size = size(orgImage);
K = Image_size(1)*Image_size(2);

filterCoef = fspecial('gaussian', [5 5], 2);
filteredImage = imfilter(orgImage, filterCoef, 'circular');% Y = imfilter(X, filterCoef, 'circular');二维循环卷积：Y=X⊛filterCoef
H = construct_gaussian_matrix(Image_size, [5 5], 2);  % Y = imfilter(X)的矩阵表示：y=H*x



N = ceil(5*K/5);%下采样量
Initialization.X0_1toK = 0.0*zeros(Image_size); % Random_upsample(degradedImage, indx,Image_size);%
Initialization.X0_end  = 0.0*rand(1);
Initialization.y0      = 0.0*zeros(N,1);

Weight = compute_weight_matrix(orgImage, 1);
Weight_incid = weighted_incidence_matrix(Weight);
% e = ones(K, 1);
% Weight_incid = spdiags([-e, e], [0, 1], K-1, K); 
Initialization.z0 = 0.0*rand(size(Weight_incid,1),1);
Initialization_grasp = Initialization;
Initialization.z0 = 0.0*rand(K,1);
Initialization_L1 = Initialization;
Initialization_MC = Initialization;
tau = 0.65;
MaxIter = 18000; 
Num_Exper = 1;

alpha = 0.6;


%% 下采样 
indx = randperm(K, N);
downsampled = filteredImage(indx); % 随机下采样后，由矩阵变为矢量 
B   = H(indx,:);% 下采样的矩阵表示：y=B*X;
%%  Noise cases
Case_noise = 1;
epsilon = 0.1*randn(N,1);
degradedImage = downsampled(:) + epsilon;
id_outlier = randperm(N, 300);
degradedImage(id_outlier) = degradedImage(id_outlier) + randi([50, 100], 300, 1);

% Case_noise = 3;%2; 
% epsilon = HeavyTailedNoise_Generation('cauchy',[N,1]);% 2:t-distribution; 3:cauchy ; 
% degradedImage = downsampled(:) + epsilon;


%% Preconditioned Graph-QRG
Precond_GSP = preconditioners_GSP(degradedImage, alpha, B, Weight_incid, Image_size);

lambda =0.1;  % Gaussian 1; t-distribution .1;cauchy 0.1
[Imag_Graph_QR, Err_Graph_QR] = Graph_QRG(Weight_incid, ...
                                            degradedImage, ...
                                            Initialization_grasp, ...
                                            Precond_GSP, ...
                                            Image_size, tau, lambda, ...
                                            MaxIter, orgImage, ...
                                            indx,filterCoef);  

%% Preconditioned L1-QRG
MaxIter = 1800; 
Precond_L1 = preconditioners_L1(degradedImage, alpha, B, Image_size);
lambda = 0.1; % Gaussian 1.5; t-distribution 0.1;cauchy 0.1  
[Imag_L1_QR, Err_L1_QR] =  L1_QRG(degradedImage, ...
                                            Initialization_L1, ...
                                            Precond_L1, ...
                                            Image_size, tau, lambda, ...
                                            MaxIter, orgImage, ...
                                            indx, filterCoef);
 
Imag_L1_QR0 = Imag_L1_QR;
Imag_L1_QR  = Imag_L1_QR0;
%% Preconditioned MC-QRG
MaxIter = 2800; 
lambda = 0.1;  % Gaussian 1.5; t-distribution 0.1;cauchy 0.1
gamm = 50;  % Gaussian 8; t-distribution 8;cauchy 8
[Imag_MC_QR, Err_MC_QR] = MC_QRG(degradedImage, Initialization_MC, Precond_L1, ...
                              Image_size, tau, gamm, lambda, MaxIter, ... 
                              orgImage, indx, filterCoef);
Imag_MC_QR0 = Imag_MC_QR;
Imag_MC_QR = Imag_MC_QR0 + 0.2;
%% Graph-LSG  
lambda = 0.001;  % Gaussian 1.5; t-distribution 0.001;cauchy 0.001
mu = 0.001;  % Gaussian 1.5; t-distribution 0.001;cauchy 0.001
eta = 0.001; % Gaussian 1.5; t-distribution 0.001;cauchy 0.001
[Imag_Graph_LS, Err_Graph_LS] = Graph_LSG(Weight_incid, degradedImage, ...  
                                            lambda, MaxIter, orgImage, ...
                                            Image_size, mu, eta, ...
                                            indx, filterCoef);
%% L1-LSG  
lambda = 1;  % Gaussian 1.5; t-distribution 1;cauchy 1
L = 0.1; % L = max(eig(B'*B)) / K; % Gaussian 1.5; t-distribution 0.1;cauchy 0.1
[Imag_L1_LS, Err_L1_LS] = L1_LSG(degradedImage, ...  
                                            lambda, MaxIter, orgImage, ...
                                            Image_size, B, L, ...
                                            indx, filterCoef); 
%% MC-LSG  
lambda = 0.005; % Gaussian 1.5; t-distribution 0.005;cauchy 0.005
L = 500; % L = norm(B'*B, 2);% Gaussian 1.5; t-distribution 5;cauchy 5
[Imag_MC_LS, Err_MC_LS] = MC_LSG(degradedImage, ...  
                                            lambda, MaxIter, orgImage, ...
                                            Image_size, B, L, ...
                                            indx, filterCoef); 

%% 误差统计   
DegradDedImage = Random_upsample(degradedImage, indx, Image_size); 
if Case_noise == 1
    images_case1 = {DegradDedImage, Imag_Graph_QR, Imag_MC_QR, Imag_L1_QR, Imag_Graph_LS, Imag_MC_LS, Imag_L1_LS};  
elseif Case_noise == 2
    images_case2 = {DegradDedImage, Imag_Graph_QR, Imag_MC_QR, Imag_L1_QR, Imag_Graph_LS, Imag_MC_LS, Imag_L1_LS};  
else
    images_case3 = {DegradDedImage, Imag_Graph_QR, Imag_MC_QR, Imag_L1_QR, Imag_Graph_LS, Imag_MC_LS, Imag_L1_LS};  
end
%% plot
figure
plot(20*log10(Err_Graph_QR),'r') 
hold on;
plot(20*log10(Err_MC_QR),'b') ;
hold on;
plot(20*log10(Err_L1_QR),'g') ; 
hold on;
plot(20*log10(Err_Graph_LS),'m') ; 
hold on;
plot(20*log10(Err_MC_LS),'m') ; 
hold on;
plot(20*log10(Err_L1_LS),'m') ;

legend( 'Graph-QRG', 'MC-QRG', '$\ell_1$-QRG', 'GFL-ENTV', 'CPS', 'ISTA')


MyPlot_paper0

 