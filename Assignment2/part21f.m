clear; close all; clc;

a1_true    = 0.1;
a2_true    = 0.8;
sigma2_eta = 0.25;
N          = 1000;
M_order    = 2;
num_trials = 100;
steady_start = 800;

configs = [
    % gamma    mu
    0.01,   0.005;   
    0.01,   0.01;    
    0.01,   0.05;    
    0.001,  0.05;    
    0.01,   0.05;    
    0.1,    0.05;    
    0.001,  0.001;   
    0.01,   0.02;    
    0.1,    0.01;    
];

labels = {
    '\gamma=0.01,  \mu=0.005',
    '\gamma=0.01,  \mu=0.01',
    '\gamma=0.01,  \mu=0.05',
    '\gamma=0.001, \mu=0.05',
    '\gamma=0.01,  \mu=0.05',
    '\gamma=0.1,   \mu=0.05',
    '\gamma=0.001, \mu=0.001',
    '\gamma=0.01,  \mu=0.02',
    '\gamma=0.1,   \mu=0.01',
};

% Pre-compute R and true Wiener solution via Yule-Walker
rho1   = a1_true / (1 - a2_true);
rho2   = a1_true * rho1 + a2_true;
r0     = sigma2_eta / (1 - a1_true*rho1 - a2_true*rho2);
r1     = rho1 * r0;
R      = [r0 r1; r1 r0];
w_star = [a1_true; a2_true];   % true AR coefficients = Wiener solution

fprintf('=== Leaky LMS Steady-State Estimates ===\n');
fprintf('%-28s  %7s  %7s  %7s  %7s  %8s\n', ...
    'Config', 'w1_est', 'w2_est', 'w1_th', 'w2_th', '||bias||');
fprintf('%s\n', repmat('-', 1, 75));
figure('Name','2.1f - Leaky LMS Extended','Position',[50 50 1400 960]);

for k = 1:size(configs, 1)
    gamma = configs(k, 1);
    mu    = configs(k, 2);
    w_leaky_th = (R + gamma*eye(2)) \ (R * w_star);
    bias_norm  = norm(w_leaky_th - w_star);
    % Ensemble simulation
    w1_all = zeros(num_trials, N);
    w2_all = zeros(num_trials, N);
    for trial = 1:num_trials
        x = generate_AR2(a1_true, a2_true, sigma2_eta, N);
        w_hist = leaky_lms(x, mu, gamma, M_order);
        w1_all(trial, :) = w_hist(1, :);
        w2_all(trial, :) = w_hist(2, :);
    end

    w1_mean = mean(w1_all, 1);
    w2_mean = mean(w2_all, 1);
    w1_ss   = mean(w1_mean(steady_start:end));
    w2_ss   = mean(w2_mean(steady_start:end));

    fprintf('%-28s  %7.4f  %7.4f  %7.4f  %7.4f  %8.5f\n', ...
        labels{k}, w1_ss, w2_ss, w_leaky_th(1), w_leaky_th(2), bias_norm);

    ax = subplot(3, 3, k);
    plot(1:N, w1_mean, 'b',  'LineWidth', 1.6); hold on;
    plot(1:N, w2_mean, 'r',  'LineWidth', 1.6);
    yline(a1_true,         'b--', 'LineWidth', 1.2);
    yline(a2_true,         'r--', 'LineWidth', 1.2);
    yline(w_leaky_th(1),   'b:',  'LineWidth', 1.2);
    yline(w_leaky_th(2),   'r:',  'LineWidth', 1.2);

    text(820, w_leaky_th(2)+0.04, sprintf('|\\delta|=%.3f', bias_norm), ...
        'FontSize', 7, 'Color', [0.5 0 0.5]);

    title(labels{k}, 'FontSize', 9, 'Interpreter', 'tex');
    xlabel('Sample n', 'FontSize', 8);
    ylabel('Weight',   'FontSize', 8);
    ylim([-0.15 1.15]);
    xlim([0 N]);
    grid on;
    if k == 1
        legend({'w_1 (est.)', 'w_2 (est.)', ...
                'a_1=0.1 (true)', 'a_2=0.8 (true)', ...
                'w_1 theory', 'w_2 theory'}, ...
               'FontSize', 6.5, 'Location', 'southeast');
    end
end

sgtitle({'Leaky LMS Weight Trajectories (100-trial ensemble average)', ...
    'Solid = estimated,  dashed = true AR coefficients,  dotted = leaky Wiener theory'}, ...
    'FontSize', 11);

set(gcf,'Toolbar','none');
set(gcf,'MenuBar','none');
exportgraphics(gcf,'fig_2_1f_leaky_lms_extended.eps','ContentType','vector');

% Helper Functions 
function w_hist = leaky_lms(x, mu, gamma, M)
    N      = length(x);
    w      = zeros(M, 1);
    w_hist = zeros(M, N);
    for n = M+1:N
        x_vec       = x(n-1:-1:n-M);
        x_hat       = w' * x_vec;
        e           = x(n) - x_hat;
        w           = (1 - mu*gamma)*w + mu*e*x_vec;
        w_hist(:,n) = w;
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