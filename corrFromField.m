function [R,xo,Lc] = corrFromField(k, x, dim)
% corrFromField  Estimate correlation length from random field
%
%   Lc = corrLengthFromField(k, x, dim)
%
% Inputs:
%   k   : Random field [Nx Ny Nz Nmc]
%   x   : Coordinate vector along direction of correlation
%   dim : Dimension along which correlation is computed (1=x, 2=y, 3=z)
%
% Output:
%   Lc  : Estimated correlation length

alpha = .1;
dx = mean(diff(x));
sz = size(k);
Nmc = sz(end);

k = permute(k, [dim, setdiff(1:ndims(k), dim)]);

Nx = size(k,1);
Racc = zeros(Nx,1);

w = tukeywin(Nx, alpha);
w = w / sqrt(mean(w.^2));   

for imc = 1:Nmc
    u = k;
    switch ndims(u)
        case 2
            u = k(:,imc);
        case 3
            u = squeeze(mean(k(:,:,imc), 2));
        case 4
            u = mean(k(:,:,:,imc), 2);
            u = squeeze(mean(u, 3));
    end
    u = u(:);
    
    u = u - mean(u);
    u = u / std(u);
    u = u .* w;
    U = fft(u, 2*Nx);
    Ru = ifft(abs(U).^2);
    Ru = Ru(1:Nx);
    Ru = Ru ./ (Nx:-1:1)';
    Ru = Ru / Ru(1);
    Racc = Racc + Ru;
end

R = Racc / Nmc;
xo=(0:Nx-1)'*dx;
Lc = 2 * trapz(xo, R);
end
