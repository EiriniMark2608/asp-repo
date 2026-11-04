close all;
clc;

% Frequencies (normalized)
f1s = 0.30;
f2s = 0.32;

% Different data lengths
N_list = [30, 100, 2000];
nfft = 1024;
figure;

for k = 1:length(N_list)
    
    N = N_list(k);
    n = 0:N-1;
    noise = 0.2/sqrt(2) * (randn(size(n)) + 1j*randn(size(n)));
    x = exp(1j*2*pi*f1s*n) + exp(1j*2*pi*f2s*n) + noise;
    
    % Periodogram
    [Px, f_mhz] = periodogram(x, [], nfft, 1);
    Px_dB = 10*log10(Px);
    
    % Plot
    subplot(length(N_list), 1, k)
    plot(f_mhz, Px_dB, 'b-', 'LineWidth', 2);
    xlabel('Frequency (Hz)');
    ylabel('Power/Frequency (dB/Hz)');
    title(['Periodogram Power Spectral Density Estimate (N = ' num2str(N) ')']);
    grid on;
end

sgtitle('Effect of Data Length on Periodogram Resolution', 'FontWeight', 'bold');
set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'periodogram_resolution_effect', '-depsc');

figure;
[X,R] = corrmtx(x, 14, 'mod');
[S,F] = pmusic(R, 2, [], 1, 'corr');
plot(F, S, 'LineWidth', 2);
set(gca, 'xlim', [0.25 0.40]);
grid on;
xlabel('Hz');
ylabel('Pseudospectrum');
hold on;

[pks, locs] = findpeaks(S, F, 'SortStr', 'descend', 'NPeaks', 2);

plot(locs, pks, 'ko', 'MarkerFaceColor', 'k');

for i = 1:length(pks)
    text(locs(i), pks(i), sprintf('X %.6f\nY %.2f', locs(i), pks(i)), ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left', 'FontSize', 8);
end

set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'music_pseudospectrum', '-depsc');