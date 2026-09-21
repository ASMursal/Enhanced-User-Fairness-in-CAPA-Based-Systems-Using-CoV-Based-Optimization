clc; clear; close all;

% Parameters
r_c = [0,0,0]'; % the center of the CAPA (centered at the origin)
f = 2.4e9; % Frequency (Hz)
lambda = 3e8 / f; % Wavelength (m)
At = 0.25; % the CAPA Area (m^2)
Lx = sqrt(At); % Length of CAPA along x-axis (m)
Ly = sqrt(At); % Length of CAPA along y-axis (m)
L = [Lx, Ly, 0];
K = 10;
eta = 120*pi; % Intrinsic impedance of free space
uk = [0 1 0]'; % User Polarization Direction
uy = [0 1 0]'; % CAPA Polarization Direction
Ux = 5; % Range of the location of users along x-axis (-5m to 5m)
Uy = 5; % Range of the location of users along y-axis (-5m to 5m)
Uz_min = 15; % Minimum location along z-axis
Uz_max = 30; % Maximum location along z-axis
P_T = 0.1; % The transmit power 100mA^2
sigma = 5.6e-3; % The noise power 5.6 * 10^-3 V^2/m^2
alpha_k = 1/K * ones(K,1);
M = 20; % The number of samples of the Gauss-Legendre quadrature
Realizations_num = 200;
epsilon = 1e-5;

%% Generate locations for 4 different users
r = [-Ux + (Ux - (-Ux)) * rand(2, K); Uz_min + (Uz_max - Uz_min) * rand(1, K)]; % Users locations

sigma_k = sigma * ones(K,1); % Noise variance vector

%% Solutions
tic
[SR_W, SR_A_bar, SR_B_bar, SR_rho, SR_R] = BCD_CoV_SR(r, K, sigma_k, P_T, alpha_k, Lx, Ly, M, uk, uy, eta, lambda, epsilon);
SR_sum = sum(SR_R)
SR_min = min(SR_R)
SR_Convergence_time = toc

tic
[SMR_W, SMR_A_bar, SMR_B_bar, SMR_rho, SMR_R] = BCD_CoV_SMR(r, K, sigma_k, P_T, Lx, Ly, M, uk, uy, eta, lambda, epsilon);
SMR_sum = sum(SMR_R)
SMR_min = min(SMR_R)
SMR_Convergence_time = toc

tic
[SMR_W, SMR_A_bar, SMR_B_bar, SMR_rho, SMR_R] = BCD_CoV_GMR(r, K, sigma_k, P_T, Lx, Ly, M, uk, uy, eta, lambda, epsilon);
GMR_sum = sum(SMR_R)
GMR_min = min(SMR_R)
GMR_Convergence_time = toc



