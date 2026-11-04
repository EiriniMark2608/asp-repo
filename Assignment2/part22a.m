clear; close all; clc;

wo         = 0.9;
var_eta    = 0.5;
N_total    = 1500;
N_drop     = 500;          
N          = N_total - N_drop;
T          = 1000;         
rho        = 0.001;        
alpha_af   = 0.8;          
mu0_list = [0.01, 0.3];
clrs = [0.00 0.45 0.70;   
        0.85 0.33 0.10;   
        0.47 0.67 0.19;   
        0.49 0.18 0.56;   
        0.93 0.69 0.13];  
rng(1);
eta_full = sqrt(var_eta) * randn(N_total, T);
y_full   = zeros(N_total, T);
for t = 1:T
    y_full(2:end, t) = eta_full(2:end, t) + wo * eta_full(1:end-1, t);
    y_full(1, t)     = eta_full(1, t);
end
eta = eta_full(N_drop+1:end, :);
y   = y_full(  N_drop+1:end, :);

figure('Position', [100 150 1100 480]);

for s = 1:2
    mu0 = mu0_list(s);

    W_fixed1 = zeros(N, T);
    W_fixed2 = zeros(N, T);
    W_ben    = zeros(N, T);
    W_af     = zeros(N, T);
    W_mx     = zeros(N, T);

    for t = 1:T
        W_fixed1(:,t) = fixed_lms(y(:,t),   eta(:,t), 0.01);
        W_fixed2(:,t) = fixed_lms(y(:,t),   eta(:,t), 0.1);
        W_ben(:,t)    = benveniste(y(:,t),   eta(:,t), mu0, rho);
        W_af(:,t)     = ang_farhang(y(:,t),  eta(:,t), mu0, rho, alpha_af);
        W_mx(:,t)     = matthews_xie(y(:,t), eta(:,t), mu0, rho);
    end

    err = @(W) wo - mean(W, 2);

    subplot(1,2,s); hold on;
    plot(err(W_fixed1), 'Color', clrs(1,:), 'LineWidth', 1.6, 'LineStyle', '--');
    plot(err(W_fixed2), 'Color', clrs(2,:), 'LineWidth', 1.6, 'LineStyle', '--');
    plot(err(W_ben),    'Color', clrs(3,:), 'LineWidth', 1.6);
    plot(err(W_af),     'Color', clrs(4,:), 'LineWidth', 1.6);
    plot(err(W_mx),     'Color', clrs(5,:), 'LineWidth', 1.6);
    hold off;

    ylim([-0.2 0.9]); grid on;
    title(sprintf('$\\mu_0 = %.2f$', mu0), 'Interpreter','latex','FontSize',13);
    xlabel('Sample $n$',                   'Interpreter','latex','FontSize',11);
    ylabel('Weight Error $w_o-\hat{w}(n)$','Interpreter','latex','FontSize',11);
    legend({'\mu=0.01 (fixed)','\mu=0.1 (fixed)', ...
            'Benveniste','Ang \& Farhang','Matthews \& Xie'}, ...
           'Location','northeast','FontSize',9);
end

sgtitle('GASS Weight Error Curves (1000-trial ensemble average)', 'FontSize', 12);
set(gcf,'Toolbar','none');
set(gcf,'MenuBar','none');
exportgraphics(gcf,'fig_2_2a_gass.eps','ContentType','vector');

%  Fixed step-size LMS
function w_hist = fixed_lms(y, u, mu)
    N      = length(y);
    w      = 0;
    w_hist = zeros(N, 1);
    for n = 2:N
        e         = y(n) - w * u(n-1);
        w         = w + mu * e * u(n-1);
        w_hist(n) = w;
    end
end


%  Benveniste GASS
function w_hist = benveniste(y, u, mu0, rho)
    N      = length(y);
    w      = 0;
    mu     = mu0;
    psi    = 0;
    w_hist = zeros(N, 1);
    e_prev = 0;
    u_prev = 0;
    for n = 2:N
        reg    = u(n-1);
        e      = y(n) - w * reg;
        psi    = (1 - mu * u_prev^2) * psi + e_prev * u_prev;
        mu     = mu + rho * e * reg * psi;
        mu     = min(max(mu, 0), 1);
        w      = w + mu * e * reg;
        w_hist(n) = w;
        e_prev = e;   u_prev = reg;
    end
end


%  Ang & Farhang GASS
function w_hist = ang_farhang(y, u, mu0, rho, alpha)
    N      = length(y);
    w      = 0;
    mu     = mu0;
    psi    = 0;
    w_hist = zeros(N, 1);
    e_prev = 0;
    u_prev = 0;
    for n = 2:N
        reg    = u(n-1);
        e      = y(n) - w * reg;
        psi    = alpha * psi + e_prev * u_prev;
        mu     = mu + rho * e * reg * psi;
        mu     = min(max(mu, 0), 1);
        w      = w + mu * e * reg;
        w_hist(n) = w;
        e_prev = e;   u_prev = reg;
    end
end

%  Matthews & Xie GASS
function w_hist = matthews_xie(y, u, mu0, rho)
    N      = length(y);
    w      = 0;
    mu     = mu0;
    w_hist = zeros(N, 1);
    e_prev = 0;
    u_prev = 0;
    for n = 2:N
        reg    = u(n-1);
        e      = y(n) - w * reg;
        psi    = e_prev * u_prev;
        mu     = mu + rho * e * reg * psi;
        mu     = min(max(mu, 0), 1);
        w      = w + mu * e * reg;
        w_hist(n) = w;
        e_prev = e;   u_prev = reg;
    end
end