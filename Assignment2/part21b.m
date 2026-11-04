clear; clc; close all;

a1 = 0.1;
a2 = 0.8;
sig2_eta = 0.25;
N = 1000;
nRuns = 100;
mu_list = [0.05 0.01];
M = 2;

J_dB = zeros(length(mu_list), nRuns, N);

%Monte Carlo simulation
for im = 1:length(mu_list)
    mu = mu_list(im);

    for r = 1:nRuns

        eta = sqrt(sig2_eta) * randn(N,1);
        x = zeros(N,1);
        for n = 3:N
            x(n) = a1*x(n-1) + a2*x(n-2) + eta(n);
        end
        w = zeros(M,1);
        e = zeros(N,1);

        for n = 3:N
            u = [x(n-1); x(n-2)];
            xhat = w.' * u;
            e(n) = x(n) - xhat;
            w = w + mu * e(n) * u;
        end

        J_dB(im, r, :) = 10*log10(e.^2 + 1e-12);
    end
end

fprintf('Average learning-curve values:\n');

for im = 1:length(mu_list)
    J_avg = squeeze(mean(J_dB(im,:,:),2));
    final_err = J_avg(end);
    ss_err = mean(J_avg(end-99:end));
    fprintf('\\mu = %.2f --> final error = %.4f dB, steady-state error = %.4f dB\n', ...
        mu_list(im), final_err, ss_err);
end
figure;
hold on; grid on;

for im = 1:length(mu_list)
    plot(squeeze(J_dB(im,1,:)), 'LineWidth', 1.6);
end

xlabel('n');
ylabel('10log_{10}(e^2(n)) (dB)');
title('Squared Prediction Error (Single Realization)');
legend('\mu = 0.05','\mu = 0.01','Location','best');

set(gca,'FontSize',14);
set(gcf,'Color','w');

% Save as COLOR EPS (vector)
exportgraphics(gcf,'single_run.eps','ContentType','vector');

%% ===== Learning Curve (Average) =====
figure;
hold on; grid on;

for im = 1:length(mu_list)
    J_avg = squeeze(mean(J_dB(im,:,:),2));
    plot(J_avg,'LineWidth',1.8);
end

xlabel('n');
ylabel('Average 10log_{10}(e^2(n)) (dB)');
title('Learning Curve (Average over 100 Realizations)');
legend('\mu = 0.05','\mu = 0.01','Location','best');

set(gca,'FontSize',14);
set(gcf,'Color','w');

% Save as COLOR EPS 
exportgraphics(gcf,'learning_curve.eps','ContentType','vector');