clc; clear; close all;

load('EEG_Data_Assignment1.mat');   % contains POz and fs
POz = POz(:);

L = 1200;
a = 1;
x = POz(a:a+L-1);
N = length(x);

% DFT-CLMS 
mu = 1;
K  = N;
w  = zeros(K,1);
W  = zeros(K,N);
e  = zeros(N,1);

k = (0:K-1).';

for n = 1:N
    u = (1/N) * exp(1j*2*pi*(n-1)*k/N);
    yhat = w' * u;
    e(n) = x(n) - yhat;
    w = w + mu * conj(e(n)) * u;
    W(:,n) = w;
end

H = abs(W).^2;

Khalf = floor(K/2);
Hplot = H(1:Khalf, :);
freq_axis = (0:Khalf-1) * fs / N;

Hplot_dB = 10*log10(Hplot + eps);

lowClip  = prctile(Hplot_dB(:), 5);
highClip = prctile(Hplot_dB(:), 99);
Hplot_dB(Hplot_dB < lowClip)  = lowClip;
Hplot_dB(Hplot_dB > highClip) = highClip;

fig1 = figure('Position', [100 100 1000 500]);
imagesc(1:N, freq_axis, Hplot_dB);
axis xy;
colormap(jet);
colorbar;
xlabel('Time (samples)', 'FontSize', 12);
ylabel('Frequency (Hz)', 'FontSize', 12);
title('DFT-CLMS Time-Frequency Diagram of EEG Signal POz', ...
      'FontSize', 13, 'FontWeight', 'bold');
ylim([0 100]);

% Save as EPS 
set(fig1, 'Color', 'w');
set(fig1, 'Renderer', 'painters');
print(fig1, 'fig_3_2d_eeg_dft_clms_0_100Hz', '-depsc2');