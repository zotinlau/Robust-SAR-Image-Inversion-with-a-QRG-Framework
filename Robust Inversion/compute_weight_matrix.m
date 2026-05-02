function W = compute_weight_matrix(image, sigma)
    % COMPUTE_WEIGHT_MATRIX - Compute the weighted adjacency matrix 
    % for an image using 8-nearest neighbor connectivity.
    %
    % Inputs:
    %   image - Grayscale image matrix (H x W)
    %   sigma - Scaling parameter for similarity function
    %
    % Output:
    %   W - Sparse weight matrix of size (num_pixels x num_pixels)
    
    [height, width] = size(image);
    num_nodes = height * width;

    % Define 8-neighborhood relative positions
    offsets = [-1, -1; -1, 0; -1, 1;  % Top-left, Top, Top-right
                0, -1;        0, 1;   % Left,       Right
                1, -1;  1, 0;  1, 1]; % Bottom-left, Bottom, Bottom-right 

    offsets = [0, 1;   % Left,       Right
            1, 0]; % Bottom-left, Bottom, Bottom-right
    row_idx = [];
    col_idx = [];
    values = [];

    % Traverse the image
    for i = 1:height
        for j = 1:width
            current_index = (i - 1) * width + j; % Linear index
            
            for k = 1:size(offsets, 1)
                ni = i + offsets(k, 1);
                nj = j + offsets(k, 2);

                % Check if neighbor is inside the image boundaries
                if ni >= 1 && ni <= height && nj >= 1 && nj <= width
                    neighbor_index = (ni - 1) * width + nj;

                    % Compute weight based on intensity difference
                    weight = exp(-abs(double(image(i, j)) - double(image(ni, nj))) / sigma);
                    weight = 1;

                    % Store indices and weight
                    row_idx = [row_idx; current_index];
                    col_idx = [col_idx; neighbor_index];
                    values = [values; weight];
                end
            end
        end
    end

    % Construct sparse weight matrix
    W = sparse(row_idx, col_idx, values, num_nodes, num_nodes);
end