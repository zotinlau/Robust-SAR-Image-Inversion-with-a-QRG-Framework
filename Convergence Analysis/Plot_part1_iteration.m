clear
close all
load('save_data_iteration/Err_tau_Gaussimplus.mat') 
load('save_data_iteration/Err_tau_t.mat') 
load('save_data_iteration/Err_tau_cauchy.mat')   

load('save_data_iteration/Res_tau_Gaussimplus.mat') 
load('save_data_iteration/Res_tau_t.mat') 
load('save_data_iteration/Res_tau_cauchy.mat') 

data{1} = {Res_tau_Gaussimplus,Err_tau_Gaussimplus};
data{2} = {Res_tau_t,Err_tau_t};
data{3} = {Res_tau_cauchy,Err_tau_cauchy};

% --- 创建 1x3 紧凑布局 ---
figure('Units', 'pixels', 'Position', [100, 100, 1200, 400], 'Color', 'w');
tlo = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
% --- 模拟数据 ---
titles = {'(a) Case I: Impulsive', '(b) Case II-a: Student''s t', '(c) Case II-b: Cauchy'};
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
N = length(data{1}{1}{1});
n = 1:N;
for i = 1:3
    nexttile; 
    Res = data{i}{1}; 
    for jj = 1:3
        plot(n,20*log10(Res{jj}), ...
            'LineStyle', lineStyles{jj}, ...
            'Marker', markers{jj}, ...
            'Color', colors(jj,:), ...
            'LineWidth', 1.5, ...
            'MarkerSize', 6, ...
            'MarkerFaceColor', 'none', ...
        'MarkerIndices', 1:200:N);
        hold on;
    end
    % --- 图框优化 ---
    grid on; box on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    xlabel('Iterations', 'FontSize', 13);
    if i == 1
        ylabel('ombined primal-dual residuals (dB)', 'FontSize', 13);
    else
        % 只有第一张图显示 Y 轴标签，节省中间空间
        yticklabels([]); 
    end
    title(titles{i}, 'FontSize', 12);
    xlim([1,N]);
%     ylim([-18, -5]);  
end

% --- 全局图例 ---
lgd = legend('Graph-QRG', 'MC-QRG', '$\ell_1$-QRG', 'Orientation', 'horizontal');
set(lgd,'Interpreter','latex')
lgd.Layout.Tile = 'south'; % 将图例放在底部


%%%========================================================================
% --- 创建 1x3 紧凑布局 ---
figure('Units', 'pixels', 'Position', [100, 100, 1200, 400], 'Color', 'w');
tlo = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
% --- 模拟数据 ---
titles = {'(a) Case I: Impulsive', '(b) Case II-a: Student''s t', '(c) Case II-b: Cauchy'};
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
% N = length(data{1}{1}{1});
n = 1:N;
for i = 1:3
    nexttile; 
    Res = data{i}{1};
    Err = data{i}{2}; 
    for jj = 1:6
        plot(n,20*log10(Err{jj}), ...
            'LineStyle', lineStyles{jj}, ...
            'Marker', markers{jj}, ...
            'Color', colors(jj,:), ...
            'LineWidth', 1.5, ...
            'MarkerSize', 6, ...
            'MarkerFaceColor', 'none', ...
        'MarkerIndices', 1:200:N);
        hold on;
    end
    % --- 图框优化 ---
    grid on; box on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    xlabel('Iterations', 'FontSize', 13);
    if i == 1
        ylabel('RMSE (dB)', 'FontSize', 13);
    else
        % 只有第一张图显示 Y 轴标签，节省中间空间
        yticklabels([]); 
    end
    title(titles{i}, 'FontSize', 12);
    xlim([1,N]);
%     ylim([-18, -5]);  
end

% --- 全局图例 ---
lgd = legend('Graph-QRG', 'MC-QRG', '$\ell_1$-QRG', 'GFL-ENTV', 'GMC', 'ISTA', 'Orientation', 'horizontal');
set(lgd,'Interpreter','latex')
lgd.Layout.Tile = 'south'; % 将图例放在底部























