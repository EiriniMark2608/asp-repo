%% PSD 
%  ACF autocorrelation function
clear; clc; close all;

N = 1000;
fs = 1000;
f_ax = (-N/2:N/2-1)*(fs/N);

% CASE 1: IMPULSE 
x_imp = zeros(N, 1);
x_imp(1) = 1;

% Def 9 (Periodogram)
X_imp = fft(x_imp, N);
P9_imp = (1/N) * abs(X_imp).^2;
P9_imp = fftshift(P9_imp);

% Def 7 (DTFT of ACF)
r_imp = xcorr(x_imp, 'biased');  % xcorr returns [r(-N+1), ..., r(-1), r(0), r(1), ..., r(N-1)]
center_idx = N; 
r_imp_acf = r_imp(center_idx:end);  % Get r(0), r(1), ..., r(N-1)
P7_imp = abs(fft(r_imp, length(r_imp)));
P7_imp = fftshift(P7_imp);
lags = -(N-1):(N-1);

condition_full = (1/N) * sum(abs(lags(:)) .* abs(r_imp(:)));

% CASE 2: SINUSOID 
fprintf('CASE 2: PURE SINUSOID\n');
fprintf('---------------------\n');

f0 = 100;
n = (0:N-1)';
x_sin = cos(2*pi*f0/fs*n);

% Definition 9 (Periodogram)
X_sin = fft(x_sin, N);
P9_sin = (1/N) * abs(X_sin).^2;
P9_sin = fftshift(P9_sin);

% Definition 7 (DTFT of ACF)
r_sin = xcorr(x_sin, 'biased');
center_idx = N;
r_sin_acf = r_sin(center_idx:end);

P7_sin = abs(fft(r_sin, length(r_sin)));
P7_sin = fftshift(P7_sin);

P7_imp_N = abs(fft(r_imp, N));  % N-point FFT of ACF
P7_imp_N = fftshift(P7_imp_N);

P7_sin_N = abs(fft(r_sin, N));  % N-point FFT of ACF
P7_sin_N = fftshift(P7_sin_N);

%% Plotting
figure;
% Impulse case
subplot(3,2,1);
plot(f_ax, P9_imp, 'b-', 'LineWidth', 2); hold on;
plot(f_ax, P7_imp_N, 'r--', 'LineWidth', 2);
title('Impulse: Def 3 (Periodogram)');
xlabel('Frequency (Hz)'); ylabel('PSD');
legend('Def 3', 'Def 2'); grid on;
xlim([-fs/2 fs/2]);

subplot(3,2,2);
stem(0:50, r_imp_acf(1:51), 'filled');
title('Impulse: ACF r(k)');
xlabel('Lag k'); ylabel('r(k)');
grid on;

% Sinusoid case
subplot(3,2,3);
plot(f_ax, P9_sin, 'b-', 'LineWidth', 2); hold on;
plot(f_ax, P7_sin_N, 'r--', 'LineWidth', 2);
title('Sinusoid: Def 3 (Periodogram)');
xlabel('Frequency (Hz)'); ylabel('PSD');
legend('Def 3', 'Def 2'); grid on;
xlim([-fs/2 fs/2]);

subplot(3,2,4);
stem(0:50, r_sin_acf(1:51), 'filled');
title('Sinusoid: ACF r(k)');
xlabel('Lag k'); ylabel('r(k)');
grid on;

% Error comparison
subplot(3,2,5);
error_imp = abs(P9_imp - P7_imp_N);
plot(f_ax, error_imp, 'k-', 'LineWidth', 2);
title('Impulse: Error |Def3 - Def2|');
xlabel('Frequency (Hz)'); ylabel('Error');
grid on; xlim([-fs/2 fs/2]);

subplot(3,2,6);
error_sin = abs(P9_sin - P7_sin_N);
plot(f_ax, error_sin, 'k-', 'LineWidth', 2);
title('Sinusoid: Error |Def3 - Def2|');
xlabel('Frequency (Hz)'); ylabel('Error');
grid on; xlim([-fs/2 fs/2]);

sgtitle('PSD Equivalence Analysis', 'FontSize', 14, 'FontWeight', 'bold');
set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'psd_equivalence_analysis', '-depsc');

df = fs/N;
fprintf('Bin spacing df = %.6f Hz\n', df);
fprintf('f0/df = %.6f (off-bin if non-integer)\n\n', f0/df);

% PSD in dB (leakage is visible only in log scale)
figure;
plot(f_ax, 10*log10(P9_sin + 1e-12), 'LineWidth', 1.5);
grid on;
xlabel('Frequency (Hz)');
ylabel('PSD (dB)');
title('Sinusoid Periodogram (dB scale)');
xlim([-200 200]);

set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'sinusoid_periodogram_db', '-depsc');