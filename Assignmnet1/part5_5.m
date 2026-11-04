clear all;
close all;
clc;

% Signal parameters
T = 8;              
fs = 256;           
t = 0:1/fs:T-1/fs;  
n = length(t);


A_delta = 5 - 4 ./ (1 + exp(-5*(t-2)));     
A_alpha = 1 + 4 ./ (1 + exp(-5*(t-6)));    
delta_wave = A_delta .* cos(2*pi*2*t);      
alpha_wave = A_alpha .* cos(2*pi*10*t);    
noise = sqrt(0.8^2) * randn(1, n);          
x = delta_wave + alpha_wave + noise;

% iAAFT Algorithm
max_iterations = 100;
tolerance = 1e-6;

[s, ~, ~, ~] = iaaft(x, max_iterations, tolerance);
% FFTs (magnitude spectra)
X = fft(x);
S = fft(s);
f = (0:n-1) * fs / n;          % frequency axis (Hz)
pos_idx = 1:floor(n/2);        
% spectrogram parameters
winLen   = 128;
win      = hamming(winLen);
noverlap = winLen/2;           % 50% overlap
nfft     = 128;                % keep same as window length

figure;

% Original 
subplot(2,3,1)
plot(t, x, 'b', 'LineWidth', 1.2);
xlabel('Time (s)'); ylabel('Amplitude');
title('Original: Time Domain');
grid on;

% Magnitude spectrum
subplot(2,3,2)
plot(f(pos_idx), abs(X(pos_idx)), 'b', 'LineWidth', 1.2);
xlabel('Frequency (Hz)'); ylabel('|X(f)|');
title('Original: Magnitude Spectrum');
grid on;
xlim([0 40]);   % adjust if you want

% Spectrogram (STFT)
subplot(2,3,3)
spectrogram(x, win, noverlap, nfft, fs, 'yaxis');
title('Original: Spectrogram (win=128, 50% ovlp)');

% Surrogate
subplot(2,3,4)
plot(t, s, 'r', 'LineWidth', 1.2);
xlabel('Time (s)'); ylabel('Amplitude');
title('iAAFT: Time Domain');
grid on;

% (2,2) Magnitude spectrum
subplot(2,3,5)
plot(f(pos_idx), abs(S(pos_idx)), 'r', 'LineWidth', 1.2);
xlabel('Frequency (Hz)'); ylabel('|S(f)|');
title('iAAFT: Magnitude Spectrum');
grid on;
xlim([0 40]);   % adjust if you want

% (2,3) Spectrogram (STFT)
subplot(2,3,6)
spectrogram(s, win, noverlap, nfft, fs, 'yaxis');
title('iAAFT: Spectrogram (win=128, 50% ovlp)');
