clear; clc; close all;

% Signal generation (identical to Part a) 
N  = 1500;
fs = 1500;
n  = (1:N)';

f = zeros(N,1);
f(1:500)      = 100;
f(501:1000)   = 100 + (n(501:1000)  - 500)  / 2;
f(1001:1500)  = 100 + ((n(1001:1500) - 1000) / 25).^2;

phi = cumsum(f);

sigma2 = 0.05;
eta = sqrt(sigma2/2) * (randn(N,1) + 1j*randn(N,1));
y   = exp(1j * (2*pi/fs) * phi) + eta;

% CLMS adaptive AR(1) 
mu   = 0.01;
nfft = 1024;
H  = zeros(nfft, N);   
h1 = 0 + 0j;           

for n = 2:N
    % CLMS 
    x_n  = y(n-1);
    yhat = conj(h1) * x_n;
    e    = y(n) - yhat;
    h1   = h1 + mu * conj(e) * x_n;
    % Instantaneous power spectrum using current AR estimate
    [h_freq, ~] = freqz(1, [1, -conj(h1)], nfft, fs);
    H(:, n)     = abs(h_freq).^2;
end

%Remove outliers
medianH        = 50 * median(median(H));
H(H > medianH) = medianH;

% Time-freq plot 
w_hz = linspace(0, fs/2, nfft);

fig1 = figure('Position', [100 100 1000 500]);
surf(1:N, w_hz, H, 'EdgeColor', 'none');
view(2);
colormap('jet');
colorbar;
xlabel('Time (samples)', 'FontSize', 12);
ylabel('Frequency (Hz)',  'FontSize', 12);
title('CLMS Adaptive AR(1) — Time-Frequency Spectrum', ...
      'FontSize', 13, 'FontWeight', 'bold');
ylim([0 500]);
hold on;
plot3(1:N, f, repmat(max(H(:))*1.01, N, 1), 'w--', 'LineWidth', 2);
legend('True f(n)', 'Location', 'northwest', 'FontSize', 11);
hold off;

% Save as EPS 
set(fig1, 'Color', 'w');
set(fig1, 'Renderer', 'painters');
%print(fig1, 'fig_3_2b_clms_tfspectrum', '-depsc2');

fprintf('mu = %.3f\n', mu);
