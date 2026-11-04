clear; clc; close all;

low    = load('low-wind.mat');
med    = load('medium-wind.mat');
high   = load('high-wind.mat');

% complex signal: v[n] = v_east + j*v_north
v_low  = low.v_east  + 1j * low.v_north;
v_med  = med.v_east  + 1j * med.v_north;
v_high = high.v_east + 1j * high.v_north;

regimes      = {v_low, v_med, v_high};
regime_names = {'Low Wind', 'Medium Wind', 'High Wind'};
colors_circ  = {[0.00 0.45 0.70], [0.85 0.33 0.10], [0.47 0.67 0.19]};

fig1 = figure('Position', [50 50 1100 360]);
for r = 1:3
    v = regimes{r};
    % Pseudocircularity coefficient: |rho| = |E{v^2}| / E{|v|^2}
    rho = abs(mean(v.^2)) / mean(abs(v).^2);
    subplot(1,3,r);
    scatter(real(v), imag(v), 2, colors_circ{r}, 'filled', 'MarkerFaceAlpha', 0.3);
    xlabel('v_{east} (m/s)'); ylabel('v_{north} (m/s)');
    title(sprintf('%s  |\\rho| = %.4f', regime_names{r}, rho), 'FontSize', 12);
    axis equal; grid on;
    th    = linspace(0, 2*pi, 200);
    r_ref = std(abs(v));
    hold on; plot(r_ref*cos(th), r_ref*sin(th), 'k--', 'LineWidth', 1); hold off;
end
sgtitle('Circularity Plots — Complex Wind Signal v[n] = v_{east} + jv_{north}', ...
        'FontSize', 13, 'FontWeight', 'bold');

set(fig1, 'Color', 'w');
set(fig1, 'Renderer', 'painters');
print(fig1, 'fig_3_1_circularity', '-depsc2');

M_vals = 1:40;   % continuous sweep matching reference plot

mspe_clms_all  = zeros(length(M_vals), 3);
mspe_aclms_all = zeros(length(M_vals), 3);
ec1_all = cell(3,1);
ea1_all = cell(3,1);

mu_regime = [0.22, 0.01, 0.001];

for r = 1:3
    v = regimes{r};
    N = length(v);
    mu_m = mu_regime(r);

    for mi = 1:length(M_vals)
        M = M_vals(mi);
        [~, e_c] = clms(v, mu_m, M);
        [~, e_a] = aclms(v, mu_m, M);
        skip = min(10*M + 1, N);
        mspe_clms_all(mi,r)  = mean(abs(e_c(skip:end)).^2);
        mspe_aclms_all(mi,r) = mean(abs(e_a(skip:end)).^2);
    end

    [~, ec1_all{r}] = clms(v, mu_m, 1);
    [~, ea1_all{r}] = aclms(v, mu_m, 1);
end

fig2 = figure('Position', [50 50 1400 400]);
for r = 1:3
    subplot(1,3,r);
    plot(10*log10(abs(ec1_all{r}).^2 + eps), 'Color',[0.00 0.45 0.70], 'LineWidth',1.0, 'DisplayName','CLMS');
    hold on;
    plot(10*log10(abs(ea1_all{r}).^2 + eps), 'Color',[0.85 0.33 0.10], 'LineWidth',1.0, 'DisplayName','ACLMS');
    hold off;
    ylabel('|e(n)|^2 (dB)'); xlabel('Sample n');
    title(sprintf('%s — Learning Curve (M=1)', regime_names{r}), 'FontSize',11);
    legend('Location','northeast'); grid on;
    ylim([-160 10]);
end
sgtitle('CLMS vs ACLMS — Learning Curves (\mu per regime)', 'FontSize',13,'FontWeight','bold');

set(fig2, 'Color', 'w');
set(fig2, 'Renderer', 'painters');
print(fig2, 'fig_3_1_learning', '-depsc2');

fig3 = figure('Position', [50 50 1400 400]);
for r = 1:3
    subplot(1,3,r);
    plot(M_vals, 10*log10(mspe_clms_all(:,r)),  '-', 'Color',[0.00 0.45 0.70], 'LineWidth',1.8, 'DisplayName','CLMS');
    hold on;
    plot(M_vals, 10*log10(mspe_aclms_all(:,r)), '-', 'Color',[0.85 0.33 0.10], 'LineWidth',1.8, 'DisplayName','ACLMS');
    hold off;
    xlabel('Filter Order M'); ylabel('MSPE (dB)');
    title(sprintf('%s', regime_names{r}), 'FontSize',12,'FontWeight','bold');
    legend('Location','northeast'); grid on;
end
sgtitle('CLMS vs ACLMS — MSPE vs Filter Order', 'FontSize',13,'FontWeight','bold');

set(fig3, 'Color', 'w');
set(fig3, 'Renderer', 'painters');
print(fig3, 'fig_3_1_clms_aclms', '-depsc2');

%  CLMS — Complex LMS predictor
%  v  : complex signal [N x 1]
%  mu : step size
%  M  : filter order (tapped delay line)
%  Returns: w_hist [M x N], e [N x 1]

function [w_hist, e] = clms(v, mu, M)
    N      = length(v);
    h      = zeros(M, 1);         % filter weights (complex)
    e      = zeros(N, 1);
    w_hist = zeros(M, N);
    for n = M+1 : N
        x    = v(n-1 : -1 : n-M);   % [M x 1] past samples
        yhat = h' * x;               % h^H * x
        e(n) = v(n) - yhat;
        h    = h + mu * conj(e(n)) * x;   % CLMS update
        w_hist(:,n) = h;
    end
end

%  ACLMS — Augmented Complex LMS predictor
%  Augmented input: x^a = [x; x*]  (signal + conjugate)
%  y(n) = h^H*x + g^H*x*
%  h(n+1) = h(n) + mu*e*(n)*x(n)
%  g(n+1) = g(n) + mu*e*(n)*x*(n)

function [w_hist, e] = aclms(v, mu, M)
    N      = length(v);
    h      = zeros(M, 1);
    g      = zeros(M, 1);
    e      = zeros(N, 1);
    w_hist = zeros(2*M, N);        % stack h and g
    for n = M+1 : N
        x    = v(n-1 : -1 : n-M);
        yhat = h' * x + g' * conj(x);    % widely linear estimate
        e(n) = v(n) - yhat;
        h    = h + mu * conj(e(n)) * x;
        g    = g + mu * conj(e(n)) * conj(x);
        w_hist(:,n) = [h; g];
    end
end