clear all;
close all;
clc;

% Signal parameters
T = 8;
fs = 256;
t = 0:1/fs:T-1/fs;
n = length(t);

% sigmoid envelopes
A_delta = 5 - 4 ./ (1 + exp(-5*(t-2)));
A_alpha = 1 + 4 ./ (1 + exp(-5*(t-6)));
delta_wave = A_delta .* cos(2*pi*2*t);
alpha_wave = A_alpha .* cos(2*pi*10*t);
noise = sqrt(0.8^2) * randn(1, n);

% non-stationary signal
x = delta_wave + alpha_wave + noise;
max_iterations = 100;
tolerance = 1e-6;

[s, ~, ~, ~] = iaaft(x, max_iterations, tolerance);
changepoints_time = [0, 2, 6, 8];  % in seconds
changepoints_idx = round(changepoints_time * fs) + 1;
changepoints_idx(end) = n;

num_segments = 3;

% Apply iAAFT to each segment
segmented_surrogate = zeros(size(x));

fprintf('Applying iAAFT to each segment:\n');
for seg = 1:num_segments
    idx_start = changepoints_idx(seg);
    idx_end = changepoints_idx(seg+1);
    x_segment = x(idx_start:idx_end);
    
    fprintf('  Segment %d... ', seg);
    [s_segment, ~, ~, iter] = iaaft(x_segment, max_iterations, tolerance);
    fprintf('done (converged in %d iterations)\n', iter);
    
    segmented_surrogate(idx_start:idx_end) = s_segment;
end

f = (0:n-1) * fs / n;
pos_idx = 1:floor(n/2);   % positive frequencies

winLen   = 128;
win      = hamming(winLen);
noverlap = winLen/2;
nfft     = winLen;

segmented_surrogate_tapered = segmented_surrogate;

figure;

% (1) Time domain
subplot(1,3,1)
plot(t, segmented_surrogate_tapered, 'm', 'LineWidth', 1.2);
hold on; xline(2,'k--','LineWidth',2); xline(6,'k--','LineWidth',2); hold off;
xlabel('Time (s)'); ylabel('Amplitude');
title('Time Domain');
grid on;

% (2) Magnitude spectrum
subplot(1,3,2)
S_seg = fft(segmented_surrogate_tapered);
plot(f(pos_idx), abs(S_seg(pos_idx)), 'm', 'LineWidth', 1.2);
xlabel('Frequency (Hz)'); ylabel('Magnitude');
title('Magnitude Spectrum');
grid on; xlim([0 30]);

% (3) Spectrogram
subplot(1,3,3)
spectrogram(segmented_surrogate_tapered, win, noverlap, nfft, fs, 'yaxis');
title('Spectrogram');
ylim([0 120]);

sgtitle('Segmented iAAFT');
set(gcf, 'Color', 'w');
print(gcf, 'segmented_iaaft', '-depsc', '-r300');