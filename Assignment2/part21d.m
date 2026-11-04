clear; close all; clc;

a1_true = 0.1; a2_true = 0.8;
sigma2_eta = 0.25;
N = 1000;
M_order = 2;
mu_vals = [0.05, 0.01];
num_trials = 100;
steady_start = 800;
figure('Name','2.1d - Weight Trajectories','Position',[100 100 1000 600]);
colors = {'b','r'};

for k = 1:length(mu_vals)
    mu = mu_vals(k);
    w1_all = zeros(num_trials, N);
    w2_all = zeros(num_trials, N);
    
    for trial = 1:num_trials
        x = generate_AR2(a1_true, a2_true, sigma2_eta, N);
        [w_hist, ~] = lms_predictor_track(x, mu, M_order);
        w1_all(trial, :) = w_hist(1, :);
        w2_all(trial, :) = w_hist(2, :);
    end
    
    % Mean weight trajectories
    w1_mean = mean(w1_all, 1);
    w2_mean = mean(w2_all, 1);
    % Steady-state estimates
    w1_ss = mean(w1_mean(steady_start:end));
    w2_ss = mean(w2_mean(steady_start:end));
    
    fprintf('=== mu = %.2f ===\n', mu);
    fprintf('  Estimated a1 = %.4f  (true = %.4f, error = %.4f)\n', ...
        w1_ss, a1_true, abs(w1_ss - a1_true));
    fprintf('  Estimated a2 = %.4f  (true = %.4f, error = %.4f)\n', ...
        w2_ss, a2_true, abs(w2_ss - a2_true));
    
    subplot(2,2,(k-1)*2+1);
    plot(w1_mean, colors{k}, 'LineWidth', 1.5); hold on;
    yline(a1_true, 'k--', 'a_1 = 0.1', 'LineWidth', 1.5);
    yline(w1_ss, 'm:', sprintf('\\hat{a}_1=%.4f', w1_ss), 'LineWidth', 1.2);
    title(sprintf('Weight w_1(n), \\mu=%.2f', mu));
    xlabel('Sample n'); ylabel('w_1(n)');
    legend('Mean estimate','True value','SS estimate'); grid on;
    
    subplot(2,2,(k-1)*2+2);
    plot(w2_mean, colors{k}, 'LineWidth', 1.5); hold on;
    yline(a2_true, 'k--', 'a_2 = 0.8', 'LineWidth', 1.5);
    yline(w2_ss, 'm:', sprintf('\\hat{a}_2=%.4f', w2_ss), 'LineWidth', 1.2);
    title(sprintf('Weight w_2(n), \\mu=%.2f', mu));
    xlabel('Sample n'); ylabel('w_2(n)');
    legend('Mean estimate','True value','SS estimate'); grid on;
end

sgtitle('LMS Weight Trajectories (100-trial ensemble average)');
set(gcf,'Toolbar','none')
exportgraphics(gcf,'LMS_weight_trajectories.eps','ContentType','vector');
% Helper Functions
function [w_hist, e] = lms_predictor_track(x, mu, M)
    N = length(x);
    w = zeros(M, 1);
    w_hist = zeros(M, N);
    e = zeros(N, 1);
    for n = M+1:N
        x_vec = x(n-1:-1:n-M);
        x_hat = w' * x_vec;
        e(n)  = x(n) - x_hat;
        w     = w + mu * e(n) * x_vec;
        w_hist(:, n) = w;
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