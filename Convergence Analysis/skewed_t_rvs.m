function noise = skewed_t_rvs(n, df, gamma, loc, scale)
    % Fernández & Steel skewed Student's t
    % df: 自由度 (3~8 较常用，越小尾越厚)
    % gamma: 偏度参数 (>1 右偏, <1 左偏, =1 对称)
    % loc, scale: 位置和尺度
    
    if nargin < 5, scale = 1; end
    if nargin < 4, loc = 0; end
    if nargin < 3, gamma = 1.5; end
    if nargin < 2, df = 5; end

    u = trnd(df, n, 1);           % 对称 t 样本
    v = randn(n, 1);              % 辅助正态用于符号
    sign_v = sign(v);
    
    % 标准化常数
    c = gamma / sqrt( (gamma^2 + 1)/2 );
    
    noise = zeros(n, 1);
    idx_pos = sign_v > 0;
    noise(idx_pos)  = c * gamma * u(idx_pos);
    noise(~idx_pos) = c * u(~idx_pos) / gamma;
    
    noise = loc + scale * noise;
end

% % 使用示例
% rng(42);
% noise = skewed_t_rvs(10000, 5, 2.0);  % df=5, gamma=2.0 (明显右偏)
% fprintf('Mean: %.4f, Std: %.4f, Skewness: %.4f\n', ...
%         mean(noise), std(noise), skewness(noise));
