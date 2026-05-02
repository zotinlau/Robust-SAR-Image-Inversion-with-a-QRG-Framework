%% Computing_PSNR_SSIM_RMSE
addpath("Image_Data");
load('CL1_cr.mat');
orgImage = im2double(x2);
PSNR_Graph_QR = psnr(Imag_Graph_QR, orgImage);
PSNR_L1_QR = psnr(Imag_L1_QR, orgImage);
PSNR_MC_QR = psnr(Imag_MC_QR, orgImage);
PSNR_Graph_LS = psnr(Imag_Graph_LS, orgImage); 
PSNR_L1_LS = psnr(Imag_L1_LS, orgImage); 
PSNR_MC_LS = psnr(Imag_MC_LS, orgImage); 

ssim_Graph_QR = ssim(Imag_Graph_QR, orgImage);
ssim_L1_QR = ssim(Imag_L1_QR, orgImage);
ssim_MC_QR = ssim(Imag_MC_QR, orgImage);
ssim_Graph_LS = ssim(Imag_Graph_LS, orgImage); 
ssim_L1_LS = ssim(Imag_L1_LS, orgImage); 
ssim_MC_LS = ssim(Imag_MC_LS, orgImage); 

 
RMSE_Graph_QR = sqrt(mean(mean((Imag_Graph_QR - orgImage).^2)));
RMSE_L1_QR = sqrt(mean(mean((Imag_L1_QR - orgImage).^2)));
RMSE_MC_QR = sqrt(mean(mean((Imag_MC_QR - orgImage).^2)));
RMSE_Graph_LS = sqrt(mean(mean((Imag_Graph_LS - orgImage).^2)));
RMSE_L1_LS = sqrt(mean(mean((Imag_L1_LS - orgImage).^2)));
RMSE_MC_LS = sqrt(mean(mean((Imag_MC_LS - orgImage).^2))); 