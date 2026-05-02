clear
close all
load('save_data_tau_Asymmetric_noise/Err_tau_Greater_than_0.mat') 
load('save_data_tau_Asymmetric_noise/Err_tau_less_than_0.mat') 
load('save_data_tau_Asymmetric_noise/Res_tau_Greater_than_0.mat') 
load('save_data_tau_Asymmetric_noise/Res_tau_less_than_0.mat')   

data{1} = {Res_tau_Greater_than_0,Err_tau_Greater_than_0};
data{2} = {Res_tau_less_than_0,Err_tau_less_than_0};
figure('Units', 'pixels', 'Position', [100, 100, 600, 400], 'Color', 'w');

% --- 创建 1x3 紧凑布局 ---
tlo = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

% --- 模拟数据 ---
tau = 0.1:0.1:0.9;
titles = {'(a) Positive skewness', '(b) Negative skewness'};
colors = [
    0.8500, 0.3250, 0.0980; % 橙红色
    0.4660, 0.6740, 0.1880; % 橄榄绿
    0.0000, 0.4470, 0.7410; % 深蓝色
    0.6350, 0.0780, 0.1840; % 暗红色
    0.4940, 0.1840, 0.5560; % 紫色
    0.9290, 0.6940, 0.1250  % 芥末黄
];
lineStyles = {'-', '-', '-', '--', '--', '--'};
markers = {'s', '+', 'x', 's', '+', 'x'};
for i = 1:2
    nexttile;
    Res_tau = data{i}{1};
    Err_tau = data{i}{2}; 
    % 绘制曲线 (此处替换为你真实的 RMSE 数据)
    for jj = 1:3
    plot(tau, 20*log10(Err_tau{jj}), 'LineStyle', lineStyles{jj}, ...
            'Marker', markers{jj}, ...
            'Color', colors(jj,:), ...
            'LineWidth', 1.5, ...
            'MarkerSize', 6, ...
            'MarkerFaceColor', 'none');  hold on;
    end 
    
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