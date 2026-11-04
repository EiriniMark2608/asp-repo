clear; clc; close all;

S = load('EEG_Data_Assignment1.mat');          % must contain POz and fs
x  = S.POz(:);
fs = S.fs;

N  = length(x);
T  = N/fs;
fprintf('Loaded %d samples (%.2f s) at fs = %.1f Hz\n', N, T, fs);

df_target = 0.2;              % Hz resolution
NFFT = fs/df_target;
[Px_std, f_std] = periodogram(x, rectwin(length(x)), NFFT, fs, 'psd');
window_lengths = [10, 5, 1]; % seconds
[Pxx_manual, f_avg] = avg_periodogram(x, window_lengths, fs, NFFT);
fig1 = figure('Position',[100 100 1800 420]);

% --- Standard periodogram (full frequency range) ---
subplot(1,4,1);
plot(f_std, 10*log10(Px_std), 'LineWidth', 1.0);
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
title('Periodogram of POz Signal');
grid on;

% --- Averaged periodograms ---
for i = 1:length(window_lengths)
    subplot(1,4,i+1);
    plot(f_avg, 10*log10(Pxx_manual{i}), 'LineWidth', 1.0);
    xlim([10 20]);
    xlabel('Frequency (Hz)');
    ylabel('Power/Frequency (dB/Hz)');
    title(sprintf('Averaged Periodogram (%ds window)', window_lengths(i)));
    grid on;
end

%% Save as EPS
set(fig1, 'Color', 'w');
set(fig1, 'Renderer', 'painters');
print(fig1, 'poz_periodogram_and_averaged', '-depsc2');