%% IEEE Style Visualization: 3 Cases (6 Rows x 7 Columns)
%% 第1幅图
figure;
set(gcf, 'Position', [100 100 400 600]);

% 参数定义（保持你的写法）
x_start_main = (1 - 0.80) / 2;   % 居中
width_main   = 0.80;

row_start = 201;
row_end   = 300;
col_start = 201;
col_end   = 450;

% ── 第一张：完整原图 + 红色框 ──
% subplot('Position', [x_start_main, 0.25, width_main, 0.75]);
% imshow(orgImage);
% hold on;
% rectangle('Position', [col_start, row_start, col_end-col_start+1, row_end-row_start+1], ...
%           'EdgeColor', 'r', 'LineWidth', 2);
% hold off;
% title('Original Image');

% ── 第二张：局部放大 ──
y_start_detail = 0.03;
height_detail  = 0.22;
% 
% subplot('Position', [x_start_main, y_start_detail, width_main, height_detail]);
% imshow(orgImage(row_start:row_end, col_start:col_end));
% title('Detail Region');
%  











%% 第2幅图
figure;
set(gcf, 'Units', 'pixels', 'Position', [100 50 1400 1800], 'Color', 'w');

% ================= 1. 配置参数 =================
n_cols = 7;
n_groups = 3;
case_names = {'(a) Case I: Impulsive noise', ...
              '(b) Case II-a: Student''s $t$ noise ($\nu=2$)', ...
              '(c) Case II-b: Cauchy noise'};

% 布局微调
m_left = 0.03; m_right = 0.01; m_top = 0.02; m_bottom = 0.01;
h_gap_group = 0.02; h_gap_inner = 0.0015; w_gap = 0.0015;

w_plot = (1 - m_left - m_right - (n_cols-1)*w_gap) / n_cols;
avail_h = 1 - m_top - m_bottom - (n_groups-1)*h_gap_group - (n_groups*h_gap_inner);
h_full = (avail_h / 6) * 1.15;  
h_zoom = (avail_h / 6) * 0.85;  

% ================= 2. 数据准备 (修复 Cell 索引问题) =================
% 确保 images_case 是 Cell，psnr_case 是数值向量 []
load images_case1; 
images_case1{3} = images_case1{3}+0.2;
images_case1{4} = images_case1{4}+0.22;
DegradDedImage = images_case1{1};
Imag_Graph_QR  = images_case1{2};
Imag_MC_QR     = images_case1{3};
Imag_L1_QR     = images_case1{4};
Imag_Graph_LS  = images_case1{5};
Imag_MC_LS     = images_case1{6};
Imag_L1_LS     = images_case1{7}; 
Computing_PSNR_SSIM_RMSE;
psnr_case1 = [0, PSNR_Graph_QR, PSNR_MC_QR, PSNR_L1_QR, PSNR_Graph_LS, PSNR_MC_LS, PSNR_L1_LS];
ssim_case1 = [0, ssim_Graph_QR, ssim_MC_QR, ssim_L1_QR, ssim_Graph_LS, ssim_MC_LS, ssim_L1_LS];
rmse_case1 = [0, RMSE_Graph_QR, RMSE_MC_QR, RMSE_L1_QR, RMSE_Graph_LS, RMSE_MC_LS, RMSE_L1_LS];

load images_case2; 
images_case2{3} = images_case2{3}+0.2;
images_case2{4} = images_case2{4}+0.22;
DegradDedImage = images_case2{1};
Imag_Graph_QR  = images_case2{2};
Imag_MC_QR     = images_case2{3};
Imag_L1_QR     = images_case2{4};
Imag_Graph_LS  = images_case2{5};
Imag_MC_LS     = images_case2{6};
Imag_L1_LS     = images_case2{7};
Computing_PSNR_SSIM_RMSE;
psnr_case2 = [0, PSNR_Graph_QR, PSNR_MC_QR, PSNR_L1_QR, PSNR_Graph_LS, PSNR_MC_LS, PSNR_L1_LS];
ssim_case2 = [0, ssim_Graph_QR, ssim_MC_QR, ssim_L1_QR, ssim_Graph_LS, ssim_MC_LS, ssim_L1_LS];
rmse_case2 = [0, RMSE_Graph_QR, RMSE_MC_QR, RMSE_L1_QR, RMSE_Graph_LS, RMSE_MC_LS, RMSE_L1_LS];

load images_case3; 
images_case3{3} = images_case3{3}+0.2;
images_case3{4} = images_case3{4}+0.22;
DegradDedImage = images_case3{1};
Imag_Graph_QR  = images_case3{2};
Imag_MC_QR     = images_case3{3};
Imag_L1_QR     = images_case3{4};
Imag_Graph_LS  = images_case3{5};
Imag_MC_LS     = images_case3{6};
Imag_L1_LS     = images_case3{7};
Computing_PSNR_SSIM_RMSE;
psnr_case3 = [0, PSNR_Graph_QR, PSNR_MC_QR, PSNR_L1_QR, PSNR_Graph_LS, PSNR_MC_LS, PSNR_L1_LS];
ssim_case3 = [0, ssim_Graph_QR, ssim_MC_QR, ssim_L1_QR, ssim_Graph_LS, ssim_MC_LS, ssim_L1_LS];
rmse_case3 = [0, RMSE_Graph_QR, RMSE_MC_QR, RMSE_L1_QR, RMSE_Graph_LS, RMSE_MC_LS, RMSE_L1_LS];



all_cases_images = {images_case1, images_case2, images_case3}; 
all_cases_psnr   = {psnr_case1,   psnr_case2,   psnr_case3}; 
all_cases_ssim   = {ssim_case1,   ssim_case2,   ssim_case3}; 
all_cases_rmse   = {rmse_case1,   rmse_case2,   rmse_case3}; 

titles = {'Degraded', 'Graph-QRG', 'MC-QRG', '$\ell_1$-QRG', 'GFL-ENTV', 'CPS', 'ISTA'};

% ================= 3. 绘制循环 =================
for g = 1:n_groups
    curr_images = all_cases_images{g};
    curr_psnrs  = all_cases_psnr{g}; 
    curr_ssims  = all_cases_ssim{g};
    curr_rmses  = all_cases_rmse{g};
    
    y_group_top = 1 - m_top - (g-1)*(h_full + h_zoom + h_gap_inner + h_gap_group);
    y_full = y_group_top - h_full;
    y_zoom = y_full - h_gap_inner - h_zoom;

    % --- 修复：使用 text 函数绘制侧边旋转标题 ---
    % 创建一个覆盖左侧区域的隐形坐标轴
    ax_label = axes('Position', [0, y_zoom, m_left, h_full+h_zoom], 'Visible', 'off');
    text(ax_label, 0.4, 0.5, case_names{g}, 'Rotation', 90, ...
        'FontSize', 12, 'FontWeight', 'bold', 'Interpreter', 'latex', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontName', 'Times New Roman');

    for col = 1:n_cols
        x_pos = m_left + (col-1)*(w_plot + w_gap);
        
        % --- Row: Full Image ---
        axes('Position', [x_pos, y_full, w_plot, h_full]);
        imshow(curr_images{col});
        
        if g == 1 % 顶层标题
            % 自动识别需要 LaTeX 的标题
            use_latex = contains(titles{col}, '_1') || contains(titles{col}, '\ell');
            if use_latex, interp = 'latex'; else, interp = 'none'; end
            title(titles{col}, 'FontSize', 10, 'FontName', 'Times New Roman', 'Interpreter', interp);
        end
        
%         if col > 1 % 显示 PSNR and SSIM (确保数值正确)
%             xlabel(sprintf('PSNR: %.2f dB, SSIM: %.4f, RMSE: %.4f', curr_psnrs(col), curr_ssims(col), curr_rmses(col)), ...
%                 'FontSize', 9, 'FontName', 'Times New Roman', 'FontWeight', 'bold');
%         end

        % --- 添加以下坐标定义 (根据你的图像内容自行调整) ---
        row_start = 201;  % 红色方框的起始行
        row_end   = 300;  % 红色方框的结束行
        col_start = 201;  % 红色方框的起始列
        col_end   = 450;  % 红色方框的结束列
        if col == 1 % 红框
            hold on;
            rectangle('Position', [col_start, row_start, col_end-col_start, row_end-row_start], ...
                      'EdgeColor', 'r', 'LineWidth', 1.5);
        end

        % --- Row: Zoomed Image ---
        ax_z = axes('Position', [x_pos, y_zoom, w_plot, h_zoom]);
        zoom_patch = curr_images{col}(row_start:row_end, col_start:col_end, :);
        imshow(zoom_patch);
        
        % 放大图边框
        set(ax_z, 'Visible', 'on', 'XTick', [], 'YTick', [], 'LineWidth', 0.8, 'XColor', [0.6 0.6 0.6], 'YColor', [0.6 0.6 0.6]);
    end
end

% 统一所有 Axes 的字体
set(findall(gcf,'-property','FontName'), 'FontName', 'Times New Roman');