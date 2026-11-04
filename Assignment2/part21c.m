clear; close all; clc;

a1 = 0.1; a2 = 0.8;
sigma2_eta = 0.25;
N = 1000;
M_order = 2;
mu_vals = [0.05, 0.01];
num_trials = 100;
steady_start = 800;   % samples to use for steady-state estimate

% theoretical R and Tr{R}
rho1 = a1 / (1 - a2);
rho2 = a1 * rho1 + a2;
r0 = sigma2_eta / (1 - a1*rho1 - a2*rho2);
r1 = rho1 * r0;
R  = [r0, r1; r1, r0];
trR = trace(R);

fprintf('Tr{R} = %.4f\n', trR);
fprintf('sigma^2_eta = %.4f\n\n', sigma2_eta);

for k = 1:length(mu_vals)
    mu = mu_vals(k);
    e2_all = zeros(num_trials, N);
    
    for trial = 1:num_trials
        x = generate_AR2(a1, a2, sigma2_eta, N);
        [~, e] = lms_predictor(x, mu, M_order);
        e2_all(trial, :) = e.^2;
    end
    
    % Ensemble-averaged MSE
    mean_e2 = mean(e2_all, 1);
    
    % Steady-state MSE (time average over last 20% of samples)
    MSE_ss = mean(mean_e2(steady_start:end));
    EMSE_est = MSE_ss - sigma2_eta; 
    % Misadjustment 
    M_est = EMSE_est / sigma2_eta;
    % Theor misadjustment
    M_theory = (mu / 2) * trR;
    
    fprintf('=== mu = %.2f ===\n', mu);
    fprintf('  Misadjustment M_est  = %.4f\n', M_est);
    fprintf('  M_theory (mu/2*Tr R) = %.4f\n', M_theory);
   
end

% Helper Functions 
function [w, e] = lms_predictor(x, mu, M)
    N = length(x);
    w = zeros(M, 1);
    e = zeros(N, 1);
    for n = M+1:N
        x_vec = x(n-1:-1:n-M);
        x_hat = w' * x_vec;
        e(n)  = x(n) - x_hat;
        w     = w + mu * e(n) * x_vec;
    end
end

function x = generate_AR2(a1, a2, sigma2_eta, N)
    sigma_eta = sqrt(sigma2_eta);
    eta = sigma_eta * randn(N+50, 1);
    x   = zeros(N+50, 1);
    for n = 3:N+50
        x(n) = a1*x(n-1) + a2*x(n-2) + eta(n);
    end
    x = x(51:end);
end