R = load('RRI-DATA.mat');  
field_names = fieldnames(R);  
x1 = R.(field_names{1});  % Trial 1
x2 = R.(field_names{2});  % Trial 2
x3 = R.(field_names{3});  % Trial 3

fs = 4;  % Typical RRI sampling rate is 4 Hz (interpolated from beat-to-beat)
window_lengths = [50, 150];  % seconds
NFFT = 2048;  % For good frequency resolution
trials = {x1, x2, x3};
trial_names = {'Trial 1', 'Trial 2', 'Trial 3'};

for trial_idx = 1:3
    x = trials{trial_idx};
    x = x(:);

    figure;
    [Pxx_std, f_std] = periodogram(x, rectwin(length(x)), NFFT, fs, 'psd');
    
    subplot(1, 3, 1);
    plot(f_std, 10*log10(Pxx_std), 'b-', 'LineWidth', 1.5);
    xlim([0.04 0.4]);
    xlabel('Frequency (Hz)');
    ylabel('Power/Frequency (dB/Hz)');
    title('Standard Periodogram (dB)');
    grid on;
    hold on;

    [Pxx_manual, f_avg] = avg_periodogram(x, window_lengths, fs, NFFT);
    for w = 1:length(window_lengths)
        win_len_sec = window_lengths(w);
        Pxx_avg = Pxx_manual{w};
        Pxx_avg = Pxx_avg(:);
        f_avg = f_avg(:);

        subplot(1, 3, 1 + w);
        plot(f_avg, 10*log10(Pxx_avg), 'LineWidth', 1.5);
        xlim([0.04 0.4]);
        xlabel('Frequency (Hz)');
        ylabel('Power/Frequency (dB/Hz)');
        title(sprintf('Averaged %ds (dB)', win_len_sec));
        grid on;
        hold on;
    end

    sgtitle(sprintf('%s: RRI Spectral Analysis', trial_names{trial_idx}), ...
        'FontSize', 14, 'FontWeight', 'bold');

    set(gcf, 'PaperPositionMode', 'auto');
    print(gcf, sprintf('RRI_Spectral_Analysis_Trial_%d', trial_idx), '-depsc');
end