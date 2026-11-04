clear; clc; close all;

N  = 1500;
fs = 1500;
n  = (1:N)';
f = zeros(N,1);
f(1:500)      = 100;
f(501:1000)   = 100 + (n(501:1000) - 500)/2;
f(1001:1500)  = 100 + ((n(1001:1500) - 1000)/25).^2;

% Phase
phi = cumsum(f);
% Noisy FM signal
sigma2 = 0.05;
eta = sqrt(sigma2/2) * (randn(N,1) + 1j*randn(N,1));
y   = exp(1j*(2*pi/fs)*phi) + eta;

% DFT-CLMS 
mu = 1;                
K  = N;                % number of Fourier bins
w  = zeros(K,1);       
W  = zeros(K,N);       
e  = zeros(N,1);

for nn = 1:N
    % Input phasor vector x(n)
    k = (0:K-1).';
    x = (1/N) * exp(1j*2*pi*(nn-1)*k/N);
    % CLMS output
    yhat = w' * x;
    e(nn) = y(nn) - yhat;
    w = w + mu * conj(e(nn)) * x;
    W(:,nn) = w;
end

H = abs(W);          

% Keep only positive frequencies for plotting
Khalf = floor(K/2);
Hplot = H(1:Khalf, :);
freq_axis = (0:Khalf-1) * fs / N;

clipLevel = 10 * median(Hplot(:));
Hplot(Hplot > clipLevel) = clipLevel;

% Plot time-frequency diagram 
fig1 = figure('Position', [100 100 1000 500]);
imagesc(1:N, freq_axis, Hplot);
axis xy;
colormap(jet);
colorbar;
xlabel('Time (samples)', 'FontSize', 12);
ylabel('Frequency (Hz)', 'FontSize', 12);
title('DFT-CLMS Time-Frequency Diagram', ...
      'FontSize', 13, 'FontWeight', 'bold');
ylim([0 500]);
hold on;
plot(1:N, f, 'w--', 'LineWidth', 2);
legend('True f(n)', 'Location', 'northwest');
hold off;

% Save as EPS 
set(fig1, 'Color', 'w');
set(fig1, 'Renderer', 'painters');
print(fig1, 'fig_3_2c_dft_clms_tfd', '-depsc2');
