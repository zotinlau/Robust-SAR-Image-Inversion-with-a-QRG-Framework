function X = Random_upsample(x, indx,Size_X)
    L = Size_X(1)*Size_X(2);
    y = zeros(L,1);
    y(indx) = x;
    X = reshape(y,Size_X); 
end