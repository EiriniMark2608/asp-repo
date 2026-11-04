clc; clear all; close all;

load('PCAPCR.mat');

% SVD
[U, S, V] = svd(X);
sv_X = diag(S);

[Unoise, Snoise, Vnoise] = svd(Xnoise);
sv_Xnoise = diag(Snoise);

% Squared error between singular values
sq_err = (sv_Xnoise - sv_X).^2;

%% Figure 1: combined singular values + square error
figure;
set(gcf,'Color','w');

subplot(2,1,1);
stem(1:length(sv_X), sv_X, '-ob', 'LineWidth', 1.2); hold on;
stem(1:length(sv_Xnoise), sv_Xnoise, '-or', 'LineWidth', 1.2); hold off;
grid on;
title('Singular Values of X and Xnoise');
ylabel('Singular Value');
legend('X', 'Xnoise', 'Location', 'best');

subplot(2,1,2);
stem(1:length(sq_err), sq_err, '-ob', 'LineWidth', 1.2);
grid on;
title('Square Error');
xlabel('Index');
ylabel('s_i^{(noise)} - s_i^2');

set(gcf,'PaperPositionMode','auto');
print(gcf, 'singular_values_and_error', '-depsc', '-r300');

%% Part B: Low-rank approximation
rank_k = 3;

Xdenoise = Unoise(:,1:rank_k) * Snoise(1:rank_k,1:rank_k) * Vnoise(:,1:rank_k)';

% Column-wise MSE
error_noise = mean((X - Xnoise).^2, 1);
error_denoise = mean((X - Xdenoise).^2, 1);

%% Figure 2: column-wise MSE
figure;
set(gcf,'Color','w');

stem(1:length(error_noise), error_noise, '-ob', 'LineWidth', 1.2); hold on;
stem(1:length(error_denoise), error_denoise, '-or', 'LineWidth', 1.2); hold off;
grid on;
title('Mean Square Error of Each Column in X');
xlabel('Column');
ylabel('MSE');
legend('X vs X_{noise}', 'X vs X_{denoise}', 'Location', 'best');

set(gcf,'PaperPositionMode','auto');
print(gcf, 'mse_columns', '-depsc', '-r300');