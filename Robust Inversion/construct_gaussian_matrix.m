function A = construct_gaussian_matrix(Image_size, filter_size, sigma)
    % 输入参数:
    %   M, N: 原始图像的尺寸 (行数M, 列数N)
    %   filter_size: 高斯滤波器尺寸 (例如 [5 5])
    %   sigma: 高斯核标准差
    %
    % 输出:
    %   A: 稀疏矩阵 MN x MN，满足 filtered(:) = A * X(:)
    M = Image_size(1);
    N = Image_size(2);
    % 生成高斯核并标准化
    G = fspecial('gaussian', filter_size, sigma);
    [kernel_rows, kernel_cols] = size(G);
    
    % 计算中心位置和偏移量
    center_r = (kernel_rows + 1) / 2;  % 5x5核的中心是3
    center_c = (kernel_cols + 1) / 2;
    dr = (1:kernel_rows) - center_r;   % 行偏移范围 [-2, -1, 0, 1, 2]
    dc = (1:kernel_cols) - center_c;   % 列偏移范围 [-2, -1, 0, 1, 2]
    
    % 生成所有输出像素的坐标 (按列优先展开)
    [cols, rows] = meshgrid(1:N, 1:M);  % 注意meshgrid默认是(col, row)
    rows = rows(:);  % 转换为列向量
    cols = cols(:);
    output_indices = (cols - 1)*M + rows;  % 输出位置i的索引
    
    % 预分配内存
    total_pixels = M*N;
    num_elements = kernel_rows*kernel_cols*total_pixels;
    A_rows = zeros(num_elements, 1);
    A_cols = zeros(num_elements, 1);
    A_vals = zeros(num_elements, 1);
    
    idx = 1;  % 当前填充位置指针
    
    % 遍历高斯核的每个元素
    for k = 1:kernel_rows
        for l = 1:kernel_cols
            % 当前偏移量
            delta_r = dr(k);
            delta_c = dc(l);
            
            % 计算周期边界后的输入坐标
            rows_in = mod(rows + delta_r - 1, M) + 1;
            cols_in = mod(cols + delta_c - 1, N) + 1;
            
            % 转换为列优先的向量化索引
            input_indices = (cols_in - 1)*M + rows_in;
            
            % 填充三元组
            start = idx;
            finish = idx + total_pixels - 1;
            A_rows(start:finish) = output_indices;
            A_cols(start:finish) = input_indices;
            A_vals(start:finish) = G(k, l);  % 直接使用高斯核的值
            
            idx = finish + 1;
        end
    end
    
    % 构建稀疏矩阵
    A = sparse(A_rows, A_cols, A_vals, M*N, M*N);
end


%% 测试用例: 比较imfilter与矩阵乘法的结果
% M = 32;      % 图像行数
% N = 16;      % 图像列数
% X = rand(M, N);  % 生成随机测试图像
% 
% % 高斯滤波参数
% filter_size = [5 5];
% sigma = 2;
% 
% % 传统imfilter计算
% G = fspecial('gaussian', filter_size, sigma);
% filtered_imfilter = imfilter(X, G, 'circular');
% 
% % 通过矩阵乘法计算
% A = construct_gaussian_matrix([M, N], filter_size, sigma);
% filtered_matrix = reshape(A * X(:), M, N);
% 
% % 计算差异
% diff = abs(filtered_imfilter - filtered_matrix);
% max_error = max(diff(:));
% fprintf('最大数值误差: %.4e\n', max_error);
% 
% % 可视化结果
% figure;
% subplot(1,3,1), imshow(X), title('原始图像');
% subplot(1,3,2), imshow(filtered_imfilter), title('imfilter结果');
% subplot(1,3,3), imshow(filtered_matrix), title('矩阵乘法结果');



