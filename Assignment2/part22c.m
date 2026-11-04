clear; close all; clc;

wo         = 0.9;      
var_eta    = 0.5;
N_total    = 1500;
N_drop     = 500;      
N          = N_total - N_drop;
T          = 1000;     

% Benveniste parameters
mu0_ben    = 0.01;
rho_ben    = 0.003;

% GNGD parameters
mu_gngd    = 0.1;
eps0       = 0.1;
rho_gngd   = 0.004;

% Generate MA(1) data
rng(1);
eta_full = sqrt(var_eta) * randn(N_total, T);
x_full   = zeros(N_total, T);

for t = 1:T
    x_full(2:end,t) = eta_full(2:end,t) + wo * eta_full(1:end-1,t);
    x_full(1,t)     = eta_full(1,t);
end

eta = eta_full(N_drop+1:end, :);
x   = x_full(N_drop+1:end, :);

W_ben  = zeros(N, T);
W_gngd = zeros(N, T);
Eps_gngd = zeros(N, T);

for t = 1:T
    W_ben(:,t) = benveniste(x(:,t), eta(:,t), mu0_ben, rho_ben);
    [W_gngd(:,t), Eps_gngd(:,t)] = gngd(x(:,t), eta(:,t), mu_gngd, eps0, rho_gngd);
end

w_ben_mean    = mean(W_ben, 2);
w_gngd_mean   = mean(W_gngd, 2);
eps_gngd_mean = mean(Eps_gngd, 2);

figure('Position',[100 100 900 420]);

n = 1:length(w_ben_mean);

plot(n, w_ben_mean, 'b','LineWidth',1.8); hold on
plot(n, w_gngd_mean, 'r','LineWidth',1.8)
yline(wo,'k--','LineWidth',1.5)

xlim([0 100])
ylim([0 1])

xlabel('Sample n')
ylabel('Weight estimate')
title('Weight Estimates Comparison (1000-trial ensemble average)')
legend('Benveniste','GNGD','True weight w_0 = 0.9','Location','southeast')

grid on

set(gcf,'Toolbar','none');
set(gcf,'MenuBar','none');
exportgraphics(gcf,'fig_2_2c_weights_combined.eps','ContentType','vector');

figure('Position',[100 100 900 420]);

plot(wo - w_ben_mean,'b','LineWidth',1.6); hold on
plot(wo - w_gngd_mean,'r','LineWidth',1.6)

xlim([0 100])
grid on

xlabel('Sample n')
ylabel('Weight error w_o - \hat{w}(n)')
title('Weight Error Comparison')
legend('Benveniste','GNGD','Location','best')

set(gcf,'Toolbar','none');
set(gcf,'MenuBar','none');
exportgraphics(gcf,'fig_2_2c_weight_error_compare.eps','ContentType','vector');

% Epsilon evolution (GNGD)
figure('Position',[100 100 700 420]);

plot(eps_gngd_mean,'LineWidth',1.6)

xlim([0 100])
grid on

xlabel('Sample n')
ylabel('\epsilon(n)')
title('GNGD Regularization Parameter Evolution')

set(gcf,'Toolbar','none');
set(gcf,'MenuBar','none');
exportgraphics(gcf,'fig_2_2c_epsilon.eps','ContentType','vector');

% Steady-state comparison
ss_start = 800;
w_ben_ss  = mean(w_ben_mean(ss_start:end));
w_gngd_ss = mean(w_gngd_mean(ss_start:end));

fprintf('=== Steady-State Estimates ===\n');
fprintf('Benveniste: w_ss = %.4f, |error| = %.4f\n', w_ben_ss, abs(wo - w_ben_ss));
fprintf('GNGD      : w_ss = %.4f, |error| = %.4f\n', w_gngd_ss, abs(wo - w_gngd_ss));

% Benveniste GASS
function w_hist = benveniste(x, u, mu0, rho)

    N      = length(x);
    w      = 0;
    mu     = mu0;
    psi    = 0;
    w_hist = zeros(N,1);

    e_prev = 0;
    u_prev = 0;

    for n = 2:N

        reg = u(n-1);
        e   = x(n) - w*reg;

        psi = (1 - mu*u_prev^2)*psi + e_prev*u_prev;
        mu  = mu + rho*e*reg*psi;
        mu  = min(max(mu,0),1);

        w = w + mu*e*reg;
        w_hist(n) = w;

        e_prev = e;
        u_prev = reg;

    end
end

% GNGD
function [w_hist, eps_hist] = gngd(x, u, mu, eps0, rho)

    N        = length(x);
    w        = 0;
    epsv     = eps0;

    w_hist   = zeros(N,1);
    eps_hist = zeros(N,1);

    e_prev = 0;
    u_prev = 0;

    for n = 2:N

        reg = u(n-1);
        e = x(n) - w*reg;
        mu_eff = mu/(epsv + reg^2);
        w = w + mu_eff*e*reg;
        denom = (epsv + u_prev^2)^2;
        if denom > 1e-12
            epsv = epsv - rho*mu*e*reg*e_prev*u_prev/denom;
        end
        epsv = max(epsv,1e-6);
        w_hist(n)   = w;
        eps_hist(n) = epsv;
        e_prev = e;
        u_prev = reg;

    end
end