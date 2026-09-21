function [W, A_bar, B_bar, rho, R] = BCD_CoV_SR(r, K, sigma, P_T, alpha, Lx, Ly, M, uk, uy, z, lambda, epsilon)
%%---------------------------------------------------------------------------------------------------------------------------%%
% This function solves the weighted sum-rate problem using Calculus of Variation (CoV)
% for a CAPA-based multi-users communication system
% Based on the work by Zhaolin Wang et. al.: 
% " Z. Wang, C. Ouyang and Y. Liu, "Beamforming Optimization for Continuous Aperture Array (CAPA)-Based Communications," 
% in IEEE Transactions on Wireless Communications, vol. 24, no. 6, pp. 5099-5113, June 2025, doi: 10.1109/TWC.2025.3545770."
%%----------------------------------------------------------------------------------------------------------------------------%%
%% Input Parameters
% r is the users locations
% K is the number of users
% sigma is the noise variance vector
% P_T is the total power
% Alpha is the weight vector
% epsilon is the convergence threshold
% Lx and Ly are the CAPA aperture dimentions in x-axis and y-axis, respectively
% M is the number of samples used for the Gauss-Legendre quadrature
% uk and uy are the direction polarizations of the receiver antenna and CAPA elements, respectively
% z is the internsic impedance of the free-space
% lambda is the wavelength
%% Correlation Matrix construction using Gauss-Legendre quadrature 
H = Correlation_Matrix(Lx, Ly, M, K, uk, uy, r, z, lambda); % The corrleation matrix

%% BCD-CoV 
W = H;
rho = sum(diag(W));
u_k = get_u(K, W, rho, sigma, P_T);
lambda_k = get_lambda(u_k, K, W, rho, sigma, P_T);
obj_new = obj_R_bar(rho, W, K, u_k, lambda_k, sigma, P_T, alpha);
obj_old = -inf;
while (obj_new - obj_old) >= epsilon
    obj_old = obj_new;
    [A, B] = get_A_B(alpha, u_k, lambda_k, sigma, P_T);
    W = inv(eye(K) + H * B) * H * A;
    rho = trace(A' * H * A - 2 * real(A * W' * B' * H) + W' * (B' * H * B) * W);
    rho = real(rho);
    u_k = get_u(K, W, rho, sigma, P_T);
    lambda_k = get_lambda(u_k, K, W, rho, sigma, P_T);
    obj_new = obj_R_bar(rho, W, K, u_k, lambda_k, sigma, P_T, alpha);
end
%% Output
A_bar = diag(A); % Vector contains A_k_bar
B_bar = diag(B); % Vector contains B_k_bar
% W
% rho
R = log2(1 + Gamma_k_W(K, sigma, W, rho, P_T)); % Users rates
end

%% Functions
function H = Correlation_Matrix(Lx, Ly, M, K, uk, uy, rk, z, lambda)

H = zeros(K,K); % The Channels Correlation Matrix

% Gauss-Legendre points and weights for x and y
[x_points, x_weights] = lgwt(M, -1, 1);

for k = 1 : K
    for kk = 1 : K
        Hk = 0;
        for ix = 1:M
            for iy = 1:M
                sx = x_points(ix);
                sy = x_points(iy);
                wx = x_weights(ix);
                wy = x_weights(iy);
                s = [sx*(Lx/2), sy*(Ly/2), 0]';
                val_k = transpose(uk) * Greens_function(z, lambda, rk(:,k), s) * uy;
                val_kk = transpose(uk) * Greens_function(z, lambda, rk(:,kk), s) * uy;
                Hk = Hk + wx * wy *  (val_kk * conj(val_k));
            end
        end
        Hk = Hk * Lx * Ly / 4;
        H(kk,k) = Hk;     
    end
end

end

function G = Greens_function(z, lambda, r, s)

G = -(1j * z * exp(-1j * 2 * pi * norm(r - s) / lambda))/(2 * lambda * norm(r - s)) * (eye(3) - (r - s)*(r - s)' / norm(r - s)^2);

end

function [x,w]=lgwt(N,a,b)

% lgwt.m
%
% This script is for computing definite integrals using Legendre-Gauss 
% Quadrature. Computes the Legendre-Gauss nodes and weights  on an interval
% [a,b] with truncation order N
%
% Suppose you have a continuous function f(x) which is defined on [a,b]
% which you can evaluate at any x in [a,b]. Simply evaluate it at all of
% the values contained in the x vector to obtain a vector f. Then compute
% the definite integral using sum(f.*w);
%
% Written by Greg von Winckel - 02/25/2004
N=N-1;
N1=N+1; N2=N+2;

xu=linspace(-1,1,N1)';

% Initial guess
y=cos((2*(0:N)'+1)*pi/(2*N+2))+(0.27/N1)*sin(pi*xu*N/N2);

% Legendre-Gauss Vandermonde Matrix
L=zeros(N1,N2);

% Derivative of LGVM
Lp=zeros(N1,N2);

% Compute the zeros of the N+1 Legendre Polynomial
% using the recursion relation and the Newton-Raphson method

y0=2;

% Iterate until new points are uniformly within epsilon of old points
while max(abs(y-y0))>eps
    
    
    L(:,1)=1;
    Lp(:,1)=0;
    
    L(:,2)=y;
    Lp(:,2)=1;
    
    for k=2:N1
        L(:,k+1)=( (2*k-1)*y.*L(:,k)-(k-1)*L(:,k-1) )/k;
    end
 
    Lp=(N2)*( L(:,N1)-y.*L(:,N2) )./(1-y.^2);   
    
    y0=y;
    y=y0-L(:,N2)./Lp;
    
end

% Linear map from[-1,1] to [a,b]
x=(a*(1-y)+b*(1+y))/2;      

% Compute the weights
w=(b-a)./((1-y.^2).*Lp.^2)*(N2/N1)^2;
end

function R = obj_R_bar(rho, W, K, u_k, lambda_k, sigma, P_T, alpha)

R = 0;

for k = 1 : K
    term_1 = 2 * u_k(k) * real(conj(lambda_k(k)) * W(k,k));
    term_2 = sum(abs(W(:,k)).^2);
    term_3 = (sigma(k)/P_T) * rho;
    R_temp = term_1 - abs(lambda_k(k))^2 * (term_2 + term_3);
    R = R + alpha(k) * R_temp;
end

R = real(R);
end

function [A, B] = get_A_B(alpha, u_k, lambda_k, sigma, P_T)
A_k = alpha .* u_k .* conj(lambda_k);
B_k = alpha .* abs(lambda_k).^2;
C_k = B_k .* sigma ./ P_T;

A_bar = A_k ./ sum(C_k);
B_bar = B_k ./ sum(C_k);

A = diag(A_bar);
B = diag(B_bar);
end

function u_k = get_u(K, W, rho, sigma, P)
u_k = zeros(K,1);

for k = 1 : K
    num = abs(W(k,k))^2;
    sum_term = sum(abs(W(k,:)).^2) - num;
    den = sum_term + (sigma(k)/P) * rho;
    u_k(k) = sqrt(1 + num/den);
end
end

function lambda_k = get_lambda(u_k, K, W, rho, sigma, P)
lambda_k = zeros(K,1);

for k = 1 : K
    num = u_k(k) * W(k,k);
    sum_term = sum(abs(W(k,:)).^2);
    den = sum_term + (sigma(k)/P) * rho;
    lambda_k(k) = num/den;
end
end

function Gamma_k = Gamma_k_W(K, sigma, W, rho, P_T)

    Gamma_k = zeros(K,1);
    term3 = (sigma/P_T) * rho;
    for k = 1 : K
        num = abs(W(k,k))^2;

        den = sum(abs(W(k,:)).^2) - num;

        Gamma_k(k) = num / (den + term3(k));
    end
end
