clear all;
close all;
clc;

% Signal parameters
f = 1.0;            
A = 1.0;            
phase_deg = 60;     
phase_rad = deg2rad(phase_deg);

N = 1000;           % Signal length: 1000 samples
fs = 200;           % Sampling frequency: 200 Hz

t = (0:N-1) / fs;

original_signal = A * sin(2 * pi * f * t + phase_rad);
n = length(original_signal);
max_iterations = 100;
tolerance = 1e-6;

[surrogate, mse_history, i, MSE] = iaaft(original_signal, max_iterations, tolerance);

fprintf('------------------------------------------------------------\n\n');

% Create 2x2 Visualization

% Compute FFT for both signals
X_orig = fft(original_signal);
X_surr = fft(surrogate);

freqs = (0:N-1) * fs / N;

% Only positive frequencies
pos_idx = 1:floor(N/2);
freqs_pos = freqs(pos_idx);

figure;

% (a)
subplot(2, 2, 1);
plot(t, original_signal, 'b-', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Amplitude');
title('(a) Original Signal - Time Domain', 'FontWeight', 'bold');
grid on;
xlim([0, 1.0]);

% (b)
subplot(2, 2, 2);
plot(t, surrogate, 'r-', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Amplitude');
title('(b) Surrogate Signal - Time Domain', 'FontWeight', 'bold');
grid on;
xlim([0, 1.0]);

% (c)
subplot(2, 2, 3);
hold on;
plot(freqs_pos, abs(X_orig(pos_idx)), 'b-', 'LineWidth', 2, 'DisplayName', 'Original');
plot(freqs_pos, abs(X_surr(pos_idx)), 'r--', 'LineWidth', 2, 'DisplayName', 'Surrogate');
hold off;
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title({'(c) Magnitude Spectrum Comparison', '(overlay original and surrogate)'}, ...
      'FontWeight', 'bold');
legend('Location', 'best');
grid on;
xlim([0, 10]);

% (d)
subplot(2, 2, 4);
hold on;
histogram(original_signal, 30, 'Normalization', 'pdf', 'FaceAlpha', 0.6, ...
          'EdgeColor', 'black', 'DisplayName', 'Original', 'FaceColor', 'blue');
histogram(surrogate, 30, 'Normalization', 'pdf', 'FaceAlpha', 0.6, ...
          'EdgeColor', 'black', 'DisplayName', 'Surrogate', 'FaceColor', 'red');
hold off;
xlabel('Amplitude');
ylabel('Probability Density');
title({'(d) Amplitude Distribution Comparison', ...
       '(overlay histograms of original and surrogate data)'}, ...
      'FontWeight', 'bold');
legend('Location', 'best');
grid on;

set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'iaaft_implementation', '-depsc');

fprintf('\nFigure 1 (2x2 visualization) saved as iaaft_implementation.eps\n');