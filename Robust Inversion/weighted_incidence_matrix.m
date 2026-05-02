function M = weighted_incidence_matrix(Theta)
    % This function computes the weighted incidence matrix M
    % for an undirected graph with weighted adjacency matrix Theta.
    % 
    % Input:
    %   Theta - K x K weighted adjacency matrix
    % 
    % Output:
    %   M - |E| x K weighted incidence matrix

    % Get the number of nodes (vertices)
    K = size(Theta, 1);
    
    % Find nonzero elements in the upper triangular part of Theta
    [i, j, w] = find(triu(Theta));  % Extract edges (i, j) with weight w, node i is the source node, node j is the destination node  
    
    % Number of edges
    num_edges = length(w);

    % Construct sparse weight matrix 
    s = 1:num_edges;
    M1 = sparse(s, i, sqrt(w), num_edges, K);
    M2 = sparse(s, j, -sqrt(w), num_edges, K);
    M = sparse(num_edges, K);
    M = M1+M2;
end


