function u = CauchyProx(x, gamma, mu)  %,a,b,c,d
% Cauchy proximal operator


p = gamma.^2 + 2*mu - x.^2/3;

q = 2*x.^3/27 + gamma.^2.*x - (x/3).*(gamma^2 + 2*mu); 

DD = p.^3/27 + q.^2/4;  

s = (abs(q/2 + sqrt(DD)).^(1./3)).*sign(q/2 + sqrt(DD));

t = (abs(q/2 - sqrt(DD)).^(1./3)).*sign(q/2 - sqrt(DD));

u = x/3 + s + t;


% p = gamma.^2 + 2*mu - x.^2/3;
% 
% q = -2*x.^3/27 - gamma.^2.*x + (x/3).*(gamma^2 + 2*mu); 
% 
% DD = p.^3/27 + q.^2/4;  
% 
% s = (-q/2 + sqrt(DD)).^(1/3) ;
% 
% t = (-q/2 - sqrt(DD)).^(1/3) ;
% 
% u = x/3 + s + t;