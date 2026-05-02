function w_o = generate_sar_signal(K, sparsity_ratio)
    % K: 信号长度
    % sparsity_ratio: 稀疏度比例 (例如 0.05)
    
    %% 1. 生成分段平滑背景 (Piecewise-smooth)
    % 使用低频正弦组合或随机行走后平滑
    t = (1:K)';
    background = 0.1 * exp(1i * 2 * pi * 0.01 * t); % 基础平滑背景
    
    % 增加分段特性：将信号分成若干段，每段赋予不同的基准值
    num_segments = 5;
    seg_length = floor(K / num_segments);
    for n = 1:num_segments
        idx = (n-1)*seg_length + 1 : n*seg_length;
        background(idx) = background(idx) * rand(); 
    end
    
    %% 2. 生成强散射稀疏目标 (Sparse Targets)
    % 确定非零元素个数
    L = round(K * sparsity_ratio); 
    pos = randperm(K, L); % 随机位置
    pos = [pos,pos+1];
    % 生成具有随机幅度和相位的强散射点
    sparse_component = zeros(K, 1);
    % 幅度通常远大于背景，反映典型 SAR 目标的强回波
    amplitudes = 0.1 + 0.25 * rand(L, 1); 
%     phases = 2 * pi * rand(L, 1); 
%     sparse_component(pos) = amplitudes .* exp(1i * phases);
    sparse_component(pos) = kron(amplitudes,ones(1,2));


    
    %% 3. 合成并归一化
    w_raw = background + sparse_component;
    
    % 按照你在论文中的要求进行归一化：||w^o||_2 = 1
    w_o = w_raw / norm(w_raw, 2); 
    
    %% 4. 绘图验证 (可选)
%     figure;
%     stem(abs(w_o), 'Marker', 'none');
%     title('Magnitude of Ground-truth Signal \mathbf{w}^o');
%     xlabel('Index'); ylabel('Magnitude');
end