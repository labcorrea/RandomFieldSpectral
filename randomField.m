function k = randomField(law, correl, L, mu, s2, Nmc, x, y, z, dL, sd)
% RANDOMFIELD Generate realizations of a random field.
%
%   E = randomField(law, correl, L, mu, s2, Nmc, x, y, z, dL, sd)
%
% Inputs:
%   law    : 'gauss', 'lognormal', 'gamma', 'uniform','weibull'
%   correl : 'sinc2' (triangle), 'gauss' (gaussian)
%   L      : Correlation length [scalar or 1x3 vector]
%   mu     : Mean
%   s2     : Variance
%   Nmc    : Number of realizations
%   x,y,z  : Coordinate vectors defining the grid
%   dL     : (Optional) Smoothing length
%   sd     : (Optional) Random seed (default: 'shuffle')
%
% Output:
%   k      : Random field [Nx Ny Nz Nmc]
%

% Input Parsing and Defaults 
if nargin < 8 || isempty(y), y = 0; end
if nargin < 9 || isempty(z), z = 0; end
if nargin < 10, dL = []; end
if nargin < 11, sd = 'shuffle'; end

% Determine dimensions based on input vectors
use_y = length(y) > 1;
use_z = length(z) > 1;
d = 1 + use_y + use_z;
x = x(:);
y = y(:); 
z = z(:);

% Handle L 
if length(L) == 1, L = repmat(L, [1 3]); end
if length(dL) == 1, dL = repmat(dL, [1 3]); end

% Check 
if s2 == 0
    nx = length(x); 
    ny = length(y); 
    nz = length(z);
    if ~use_y, ny=1; end
    if ~use_z, nz=1; end
    k = mu * ones(nx, ny, nz, Nmc);
    return;
end

%Generate Standard Gaussian Field N(0,1)
switch d
    case 1
        k = makeGauss1D(correl, x, L, dL, Nmc, sd);
    case 2
        k = makeGauss2D(correl, x, y, L, dL, Nmc, sd);
    case 3
        k = makeGauss3D(correl, x, y, z, L, dL, Nmc, sd);
end

k = (k - mean(reshape(k,1,numel(k))));
k = k./std(reshape(k,1,numel(k)),0);

% Isoprobabilistic Transformation (Rosenblatt transform)
switch lower(law)
    case {'gauss', 'normal'}
        k = mu + sqrt(s2) * k;

    case 'lognormal'
        % For lognormal, mu and s2 are the target mean/variance.
        var_log = log(1 + s2/mu^2);
        mu_log = log(mu) - 0.5 * var_log;
        k = exp(mu_log + sqrt(var_log) * k);

    case 'uniform'
        k = normcdf(k, 0, 1); 
        width = sqrt(12 * s2);
        lower_bound = mu - width/2;
        k = lower_bound + k * width;

    case 'gamma'
        k = normcdf(k, 0, 1);
        % Gamma parameters: A (shape), B (scale)
        % Mean = A*B, Var = A*B^2
        B = s2 / mu;
        A = mu^2 / s2;
        k = gaminv(k, A, B);
    case 'weibull'
        k = normcdf(k, 0, 1);

        % Solve for Weibull Shape (k_shape) given Coeff of Variation
        % Equation: (s/mu)^2 = [Gamma(1+2/k)/Gamma(1+1/k)^2] - 1
        CV2 = s2 / mu^2;
        cv_fun = @(p) (gamma(1+2/p) ./ gamma(1+1/p).^2 - 1) - CV2;
        % Solve for shape parameter (p)
        % Initial search range [0.02, 1000] covers most physical processes
        opts = optimset('Display','off');
        try
            shape_param = fzero(cv_fun, [0.02, 1000], opts);
        catch
            % Fallback if roots are hard to find (e.g., extreme variance)
            shape_param = fzero(cv_fun, 1, opts);
        end

        % Calculate Scale parameter (lambda)
        % Equation: mu = lambda * Gamma(1 + 1/k)
        scale_param = mu / gamma(1 + 1/shape_param);

        % Apply Inverse Weibull CDF
        k = wblinv(k, scale_param, shape_param);

    otherwise
        error('Law "%s" not supported.', law);
end
end

function gx = makeGauss1D(type, x, Lc, dL, Nmc, sd)
xmax = max(x) - min(x);
Nfft = 8; 

% Discretization in frequency domain
dk = min([pi/2/Lc(1); pi/xmax]) * 0.95;
kmax = 4*pi/Lc(1) + dk;
k = 0:dk:kmax;
Nk = length(k);
xk_grid = linspace(0, 2*pi/dk, Nfft*Nk);

% Power Spectral Density
switch lower(type)
    case 'sinc2' 
        Sk = tripuls(k, 4*pi/Lc(1))';
        if ~isempty(dL) && dL(1) > Lc(1)
            Sk(k > 2*pi/dL(1)) = 0;
        end
    case 'gauss'
        Sk = sqrt(pi) * Lc(1) * exp(-(k * Lc(1) / 2).^2).';
    otherwise
        error('Unknown correlation type');
end

rng(sd);
noise = randn(Nk, Nmc);

gk = fft(noise, [], 1);
gk = gk .* repmat(sqrt(Sk), [1 Nmc]);

% Transform back to spatial domain
amp = Nfft * Nk * dk * Lc(1) / (2*pi*sqrt(2));
raw_field = ifft(gk, Nfft*Nk, 1, 'symmetric');

% Interpolate to user coordinates
limit_idx = find(xk_grid > xmax, 1);
if isempty(limit_idx)
    limit_idx = length(xk_grid); 
end

gx = amp * interp1(xk_grid(1:limit_idx), raw_field(1:limit_idx, :), x - min(x));
end

function gx = makeGauss2D(type, x, y, Lc, dL, Nmc, sd)
dom_size = [max(x)-min(x), max(y)-min(y)];
Nfft = 4; 

dk = min([pi/2./Lc(1:2); pi./dom_size], [], 1) * 0.95;
k1 = (0 : floor(4*pi/Lc(1)/dk(1))) * dk(1);
k2 = (0 : floor(4*pi/Lc(2)/dk(2))) * dk(2);
Nk = [length(k1), length(k2)];

% PSD Construction
switch lower(type)
    case 'sinc2'
        S1 = tripuls(k1(:), 4*pi/Lc(1));
        S2 = tripuls(k2(:), 4*pi/Lc(2));
        Sk = S1 * S2'; 

        if ~isempty(dL)
            if dL(1)>Lc(1), Sk(k1>2*pi/dL(1), :) = 0; end
            if dL(2)>Lc(2), Sk(:, k2>2*pi/dL(2)) = 0; end
        end

    case {'gauss', 'gaussian'}
        % Separable Gaussian PSD: S(k) = Sx(kx) * Sy(ky)
        S1 = sqrt(pi) * Lc(1) * exp(-(k1(:) * Lc(1) / 2).^2);
        S2 = sqrt(pi) * Lc(2) * exp(-(k2(:) * Lc(2) / 2).^2);
        Sk = S1 * S2'; 
end

rng(sd);
noise = randn(Nk(1), Nk(2), Nmc);
gk = fft2(noise);

% Apply PSD
% Reshape Sk to match [Nk(1) Nk(2) 1] for broadcasting against Nmc
gk = gk .* repmat(sqrt(Sk), [1, 1, Nmc]);

% Inverse FFT
% Scale factor derivation: (Nfft / sqrt(2) / 2pi)^d * sqrt(prod(Nk*dk*Lc))
amp = (Nfft/2/pi/sqrt(2))^2 * prod(Nk.*dk.*Lc(1:2));
raw_field = ifft2(gk, Nfft*Nk(1), Nfft*Nk(2), 'symmetric');

xk1 = linspace(0, 2*pi/dk(1), Nfft*Nk(1));
xk2 = linspace(0, 2*pi/dk(2), Nfft*Nk(2));
idx1 = find(xk1 > dom_size(1), 1);
idx2 = find(xk2 > dom_size(2), 1);
if isempty(idx1), idx1 = length(xk1); end
if isempty(idx2), idx2 = length(xk2); end

raw_crop = raw_field(1:idx1, 1:idx2, :);
[X_grid, Y_grid] = ndgrid(xk1(1:idx1), xk2(1:idx2));

gx = zeros(length(x), length(y), Nmc);
[X_target, Y_target] = ndgrid(x - min(x), y - min(y));

for i = 1:Nmc
    F = griddedInterpolant(X_grid, Y_grid, raw_crop(:,:,i), 'linear', 'none');
    gx(:,:,i) = amp * F(X_target, Y_target);
end
end

function gx = makeGauss3D(type, x, y, z, Lc, dL, Nmc, sd)
dom_size = [max(x)-min(x), max(y)-min(y), max(z)-min(z)];
Nfft = 4;

dk = min([pi/2./Lc; pi./dom_size], [], 1) * 0.95;

k1 = (0 : floor(4*pi/Lc(1)/dk(1))) * dk(1);
k2 = (0 : floor(4*pi/Lc(2)/dk(2))) * dk(2);
k3 = (0 : floor(4*pi/Lc(3)/dk(3))) * dk(3);
Nk = [length(k1), length(k2), length(k3)];

switch lower(type)
    case 'sinc2'
        S1 = tripuls(k1(:), 4*pi/Lc(1));
        S2 = tripuls(k2(:), 4*pi/Lc(2));
        S3 = tripuls(k3(:), 4*pi/Lc(3));
        Sk = S1 .* reshape(S2, [1 Nk(2)]) .* reshape(S3, [1 1 Nk(3)]);

    case {'gauss', 'gaussian'}
        S1 = sqrt(pi)*Lc(1) * exp(-(k1(:)*Lc(1)/2).^2);
        S2 = sqrt(pi)*Lc(2) * exp(-(k2(:)*Lc(2)/2).^2);
        S3 = sqrt(pi)*Lc(3) * exp(-(k3(:)*Lc(3)/2).^2);
        Sk = S1 .* reshape(S2, [1 Nk(2)]) .* reshape(S3, [1 1 Nk(3)]);
end

rng(sd);
noise = randn(Nk(1), Nk(2), Nk(3), Nmc);

gk = fftn(noise);
gk = gk .* repmat(sqrt(Sk), [1, 1, 1, Nmc]);

amp = (Nfft/2/pi/sqrt(2))^3 * prod(Nk.*dk.*Lc);

raw_field = ifftn(gk, [Nfft*Nk(1), Nfft*Nk(2), Nfft*Nk(3)], 'symmetric');

xk1 = linspace(0, 2*pi/dk(1), Nfft*Nk(1));
xk2 = linspace(0, 2*pi/dk(2), Nfft*Nk(2));
xk3 = linspace(0, 2*pi/dk(3), Nfft*Nk(3));

idx1 = find(xk1 > dom_size(1), 1);
idx2 = find(xk2 > dom_size(2), 1);
idx3 = find(xk3 > dom_size(3), 1);

raw_crop = raw_field(1:idx1, 1:idx2, 1:idx3, :);
[X_grid, Y_grid, Z_grid] = ndgrid(xk1(1:idx1), xk2(1:idx2), xk3(1:idx3));
[X_t, Y_t, Z_t] = ndgrid(x-min(x), y-min(y), z-min(z));

gx = zeros(length(x), length(y), length(z), Nmc);
for i = 1:Nmc
    F = griddedInterpolant(X_grid, Y_grid, Z_grid, raw_crop(:,:,:,i), 'linear', 'none');
    gx(:,:,:,i) = amp * F(X_t, Y_t, Z_t);
end
end