clear
close all
load('save_data_tau/Res_tau_Gaussimplus.mat') 
load('save_data_tau/Err_tau_Gaussimplus.mat') 
load('save_data_tau/Res_tau_t.mat') 
load('save_data_tau/Err_tau_t.mat') 
load('save_data_tau/Res_tau_cauchy.mat') 
load('save_data_tau/Err_tau_cauchy.mat')   

data{1} = {Res_tau_Gaussimplus,Err_tau_Gaussimplus};
data{2} = {Res_tau_t,Err_tau_t};
data{3} = {Res_tau_cauchy,Err_tau_cauchy};
figure('Units', 'pixels', 'Position', [100, 100, 1200, 400], 'Color', 'w');

% --- 创建 1x3 紧凑布局 ---
tlo = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

% --- 模拟数据 ---
tau = 0.1:0.1:0.9;
titles = {'(a) Case I: Impulsive', '(b) Case II-a: Student''s t', '(c) Case II-b: Cauchy'};

for i = 1:3
    nexttile;
    Res_tau = data{i}{1};
    Err_tau = data{i}{2}; 
    % 绘制曲线 (此处替换为你真实的 RMSE 数据)
    plot(tau, 20*log10(Err_tau{1}), 'r-s', 'LineWidth', 1.5, 'MarkerFaceColor', 'r'); hold on;
    plot(tau, 20*log10(Err_tau{2}), 'g-+', 'LineWidth', 1.5);
    plot(tau, 20*log10(Err_tau{3}), 'b-x', 'LineWidth', 1.5);
    
    % --- 图框优化 ---
    grid on; box on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    xlabel('\tau', 'FontSize', 13);
    if i == 1
        ylabel('RMSE (dB)', 'FontSize', 13);
    else
        % 只有第一张图显示 Y 轴标签，节省中间空间
        yticklabels([]); 
    end
    title(titles{i}, 'FontSize', 12);
    xlim([0.1, 0.9]);
%     ylim([-18, -5]); 

end

% --- 全局图例 ---
lgd = legend('Graph-QRG', 'MC-QRG', '$\ell_1$-QRG', 'Orientation', 'horizontal');
set(lgd,'Interpreter','latex')
lgd.Layout.Tile = 'south'; % 将图例放在底部