N = 200;
fs = 200;
t = (0:N-1) / fs;
max_iterations = 100;
tolerance = 1e-6;

x = cos(2*pi*8*t) + 0.5*cos(2*pi*20*t);
[surrogate, ~, ~, ~] = iaaft(x, max_iterations, tolerance);

X = fft(x);
S = fft(surrogate);
f = (0:N-1) * fs / N;

[~, k8]  = min(abs(f - 8));
[~, k20] = min(abs(f - 20));
phi_x_8  = angle(X(k8));
phi_x_20 = angle(X(k20));

phi_s_8  = angle(S(k8));
phi_s_20 = angle(S(k20));

% ---- Polar plot: ORIGINAL SIGNAL ----
figure;
polarplot([phi_x_8 phi_x_8], [0 1], 'b-', 'LineWidth', 2); hold on;
polarplot([phi_x_20 phi_x_20], [0 1], 'r-', 'LineWidth', 2);
title('Original signal: phase at 8 Hz and 20 Hz');
legend('8 Hz', '20 Hz', 'Location', 'bestoutside');
hold off;

set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'original_signal_phase_polar', '-depsc');

% ---- Polar plot: SURROGATE ----
figure;
polarplot([phi_s_8 phi_s_8], [0 1], 'b-', 'LineWidth', 2); hold on;
polarplot([phi_s_20 phi_s_20], [0 1], 'r-', 'LineWidth', 2);
title('iAAFT surrogate: phase at 8 Hz and 20 Hz');
legend('8 Hz', '20 Hz', 'Location', 'bestoutside');
hold off;

set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'iaaft_surrogate_phase_polar', '-depsc');