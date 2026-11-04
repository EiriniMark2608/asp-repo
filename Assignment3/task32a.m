% Frequency law f(n):
%   1   <= n <= 500:   f = 100 Hz
%   501 <= n <= 1000:  f = 100 + (n-500)/2
%   1001<= n <= 1500:  f = 100 + ((n-1000)/25)^2

clear; clc; close all;

% Signal generation 
N  = 1500;
fs = 1500;
n  = (1:N)';
f = zeros(N,1);
f(1:500)      = 100;
f(501:1000)   = 100 + (n(501:1000)  - 500)  / 2;
f(1001:1500)  = 100 + ((n(1001:1500) - 1000) / 25).^2;
% Phase via cumulative sum
phi = cumsum(f);

% FM signal + circular complex white noise
sigma2 = 0.05;
eta = sqrt(sigma2/2) * (randn(N,1) + 1j*randn(N,1));
y   = exp(1j * (2*pi/fs) * phi) + eta;

[a_ar, noise_var] = aryule(y, 1);
a1_hat = -a_ar(2);

fprintf('AR(1) coefficient a1 = %.4f + %.4fj\n', real(a1_hat), imag(a1_hat));
fprintf('Estimated noise variance = %.6f\n', noise_var);

% Power spectrum 
[h_ar, w_ar] = freqz(1, a_ar, 1024, fs);
psd_ar = (abs(h_ar).^2) * noise_var;

fig1 = figure('Position', [100 100 750 420]);
plot(w_ar, 10*log10(psd_ar), 'b-', 'LineWidth', 2);
xlabel('Frequency (Hz)', 'FontSize', 12);
ylabel('Power Spectrum (dB)', 'FontSize', 12);
title('Stationary AR(1) Power Spectrum (aryule, full signal)', ...
      'FontSize', 13, 'FontWeight', 'bold');
grid on;

% Mark the true frequency range for reference
xline(100, 'r--', 'f_{min}=100 Hz', 'LineWidth', 1.2, 'FontSize', 10);
xline(max(f), 'g--', sprintf('f_{max}=%.0f Hz', max(f)), ...
      'LineWidth', 1.2, 'FontSize', 10);

% Save as EPS
set(fig1, 'Color', 'w');
set(fig1, 'Renderer', 'painters');
print(fig1, 'fig_3_2a_stationary_ar', '-depsc2');