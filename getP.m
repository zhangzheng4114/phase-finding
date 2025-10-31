function [lp] = getP(phi)
% Fast compute Chebyshev coefficients of P(x)
n = length(phi);
phi = reshape(phi,[1,n]);
phi(1) = phi(1)+phi(end);
phi = phi(1:end-1);
n = n - 1;
phi_init = 0;
flag = 0;
if mod(n,2) ~= 0
    flag = 1;
    phi_init = phi(1);
    phi = phi(2:end);
    n = n - 1;
elseif n == 0
    error("invalid phi!");
end

phiodd = phi(1:2:end);
phieven = phi(2:2:end);
N = 2^(ceil(log2(n))-1);
lp = [0;1]*ones(1,N);
lp(:,1:n/2) = exp(1i*phiodd).*[cos(phieven); 1i*sin(phieven)];
while N > 1
    [m,N] = size(lp);
    flp1 = fft([lp(1:m,1:2:end); zeros(m,N/2)]);
    k= 0 : 2*m-1;
    reflp1 = exp(1i * pi * k / m)'.*fft([flipud(lp(1:m,1:2:end)); zeros(m,N/2)]);      
    rflp2 = fft([real(lp(1:m,2:2:end)); zeros(m,N/2)]);
    iflp2 = fft([imag(lp(1:m,2:2:end)); zeros(m,N/2)]);
    lp = ifft(flp1.*rflp2 + 1i*reflp1.*iflp2);             
    N = N/2;
end
lp = lp.';
l = length(lp);
lp = lp((l-n)/2 + 1:end-(l-n)/2); 
if flag ~= 0
    lp = [real(lp),0]*exp(1i*phi_init) + 1i*[0,imag(lp)]*exp(1i*phi_init);
end
lp_tmp = flip(lp(end - (ceil(length(lp)/2)-2):end));
lp(2:ceil(length(lp)/2)) = lp(2:ceil(length(lp)/2)) + lp_tmp;
lp = flip(lp(1:floor(length(lp)/2) + 1));

end



