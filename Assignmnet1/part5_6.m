clear; close all; clc;

base = 'C:\Users\user\Desktop\AST\data';

load(fullfile(base, 'eeg_waves.mat'));   % alpha, delta, theta, ...

fs = 100;                 
max_iterations = 200;
tolerance = 1e-6;

bands = {'alpha','delta','theta'};

% Cross-corr settings
maxLagSec = 2;
maxLag = round(maxLagSec * fs);

for b = 1:numel(bands)
    bandName = bands{b};
    D = eval(bandName);                 

    % sanity check
    if size(D,1) ~= 2
        error('%s is not 2xN. size(%s) = %s', bandName, bandName, mat2str(size(D)));
    end

    x1 = D(1,:).';   % FPz-Cz
    x2 = D(2,:).';   % Pz-Oz
    N  = length(x1);
    t  = (0:N-1)/fs;

    % iAAFT surrogates (per channel)
    [s1, ~, ~, ~] = iaaft(x1, max_iterations, tolerance);
    [s2, ~, ~, ~] = iaaft(x2, max_iterations, tolerance);

    % -------- Figure 1: Time domain --------
    figure('Name', [upper(bandName) ' - Time domain']);

    subplot(2,1,1)
    plot(t, x1, 'b', 'LineWidth', 1); hold on;
    plot(t, s1, 'r', 'LineWidth', 1); hold off;
    grid on;
    xlabel('Time (s)'); ylabel('Amplitude');
    title([upper(bandName) ' | FPz-Cz: Original (blue) vs iAAFT (red)']);
    xlim([0 min(t(end), 10)]);

    subplot(2,1,2)
    plot(t, x2, 'b', 'LineWidth', 1); hold on;
    plot(t, s2, 'r', 'LineWidth', 1); hold off;
    grid on;
    xlabel('Time (s)'); ylabel('Amplitude');
    title([upper(bandName) ' | Pz-Oz: Original (blue) vs iAAFT (red)']);
    xlim([0 min(t(end), 10)]);

    set(gcf, 'Color', 'w');
    set(gcf, 'PaperPositionMode', 'auto');
    print(gcf, [bandName '_time_domain'], '-depsc', '-r300');

    % -------- Figure 2: Cross-correlation --------
    x1z = x1 - mean(x1);  x2z = x2 - mean(x2);
    s1z = s1 - mean(s1);  s2z = s2 - mean(s2);

    [r_orig, lags] = xcorr(x1z, x2z, maxLag, 'biased');
    [r_surr, ~]    = xcorr(s1z, s2z, maxLag, 'biased');
    lags_sec = lags / fs;

    figure('Name', [upper(bandName) ' - Cross-correlation']);
    plot(lags_sec, r_orig, 'b', 'LineWidth', 1.5); hold on;
    plot(lags_sec, r_surr, 'r--', 'LineWidth', 1.5); hold off;
    grid on;
    xlabel('Lag (s)');
    ylabel('Cross-correlation (biased)');
    title([upper(bandName) ': Cross-corr(FPz-Cz, Pz-Oz) Original vs iAAFT']);
    legend('Original', 'Surrogate', 'Location', 'best');

    set(gcf, 'Color', 'w');
    set(gcf, 'PaperPositionMode', 'auto');
    print(gcf, [bandName '_crosscorr'], '-depsc', '-r300');
end