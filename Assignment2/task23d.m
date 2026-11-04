clc;
clear;
close all;

load('EEG_Data_Assignment2.mat');

% EEG signal
eeg = detrend(Cz);    
eeg = eeg(:);
N = length(eeg);
t = (0:N-1)';

% Spectrogram of corrupted EEG
fig1 = figure;
spectrogram(eeg, rectwin(4096), round(0.5*4096), 16382, fs, 'yaxis');
title('Spectrogram of corrupted EEG');
ylim([0 55]);
xlim([1 4.8]);
print(fig1,'corrupted_eeg_spectrogram','-depsc');

%Trial values
mu_vals = [0.0005, 0.005, 0.05];
M_vals  = [4, 8, 16];

% Synthetic 50 Hz reference input
ref = sin(2*pi*50*t/fs) + 1e-2*randn(N,1);

fig2 = figure;
counter = 1;

for i = 1:length(M_vals)
    M = M_vals(i);

    for j = 1:length(mu_vals)
        mu = mu_vals(j);

        w = zeros(M,1);
        noise_hat = zeros(N,1);
        eeg_denoised = zeros(N,1);

        for k = M:N
            u = ref(k:-1:k-M+1);
            noise_hat(k) = w.' * u;
            eeg_denoised(k) = eeg(k) - noise_hat(k);
            e = eeg(k) - noise_hat(k);
            w = w + mu * e * u;
        end

        subplot(length(M_vals), length(mu_vals), counter)
        spectrogram(eeg_denoised, rectwin(3540), round(0.3*3540), 16382, fs, 'yaxis');
        ylim([0 55]);
        xlim([1 4.8]);
        title(sprintf('M = %d, \\mu = %.4f', M, mu));
        counter = counter + 1;
    end
end

print(fig2,'anc_parameter_trials_spectrogram','-depsc');

% Final chosen case
mu = 0.005;
M = 8;

w = zeros(M,1);
noise_hat = zeros(N,1);
eeg_denoised = zeros(N,1);

for k = M:N
    u = ref(k:-1:k-M+1);
    noise_hat(k) = w.' * u;
    eeg_denoised(k) = eeg(k) - noise_hat(k);
    e = eeg(k) - noise_hat(k);
    w = w + mu * e * u;
end

fig3 = figure;
spectrogram(eeg_denoised, rectwin(3540), round(0.3*3540), 16382, fs, 'yaxis');
title(sprintf('Spectrogram of denoised EEG (M = %d, \\mu = %.4f)', M, mu));
ylim([0 55]);
xlim([1 4.8]);
print(fig3,'denoised_eeg_spectrogram','-depsc');