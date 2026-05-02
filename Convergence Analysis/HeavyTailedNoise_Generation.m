function epsilon = HeavyTailedNoise_Generation(Noisetype,Size)
% Heavy-Tailed Noise Generation in MATLAB
% To simulate heavy-tailed noise, you can use distributions like the Cauchy
% or Student's t-distribution (with low degrees of freedom). 

switch Noisetype
    case {'cauchy'} 
        % noise Option 1: Cauchy noise (heavy-tailed)
        epsilon = tan(pi * (rand(Size(1),Size(2)) - 0.5)); % Cauchy distribution
    case {'t-distribution'}
        % noise Option 2: Student's t-distribution with low degrees of freedom (heavy-tailed)
        dof = 2; % Degrees of freedom, smaller values give heavier tails
        epsilon = trnd(dof, Size(1),Size(2)); % Student's t-distribution with dof=2
    case {'Gauss'}
        epsilon = randn(Size(1),Size(2)); 
    case {'Gauss-impluse'}
        epsilon = randn(Size(1),Size(2)); 
        id_outlier = randperm(Size(1)*Size(2), 300);
        epsilon(id_outlier) = epsilon(id_outlier) + randi([50, 100], 1, 300);
end 