function [Image_hat, Err] = LS_alg_Cauchy(degradedImage, Image_size, ...
                                          MaxIter, Image, B)

    mu = 0.6;
    gamma = 10*(sqrt(mu)/2); 
    % A = @(x) downsample(downsample(imfilter(x, filterCoef, 'circular'), dsSize)', dsSize)';
    % AH = @(x) imfilter(upsample(upsample(x, dsSize)', dsSize)', filterCoef, 'circular');
    
    A = @(x) B*x;
    AH =  @(x) B'*x;
    
    SRImage = 0.0*zeros(Image_size,1);
    
    Err = zeros(MaxIter,1); 
    u  = zeros(size(SRImage)); 
    for  ell = 1:MaxIter 
        u = SRImage- mu * AH(A(SRImage) - degradedImage);
        SRImage = CauchyProx(u, gamma, mu);  
        Err(ell) = norm(u - Image,"fro")/norm(Image(:));
        Image_hat = SRImage;
    end
end
