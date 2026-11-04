clear; close all; clc;

%Signal Parameters
fs = 100;          
T  = 10;           
N  = fs*T;         
t  = (0:N-1)/fs;

max_iterations = 200;
tolerance = 1e-6;

x1 = sin(2*pi*1.2*t);    
x2 = sin(2*pi*1.25*t);   % Bad case: 1.25 Hz 
[s1, ~, ~, ~] = iaaft(x1, max_iterations, tolerance);
[s2, ~, ~, ~] = iaaft(x2, max_iterations, tolerance);

% Time-domain plots
figure;

subplot(2,2,1)
plot(t, x1, 'b', 'LineWidth', 1.2); hold on;
plot(t, s1, 'r', 'LineWidth', 1.2);
title('1.2 Hz: Original vs iAAFT');
xlabel('Time (s)'); ylabel('Amplitude');
legend('Original','Surrogate');
grid on; xlim([0 5]);

subplot(2,2,2)
plot(t, x2, 'b', 'LineWidth', 1.2); hold on;
plot(t, s2, 'r', 'LineWidth', 1.2);
title('1.25 Hz: Original vs iAAFT');
xlabel('Time (s)'); ylabel('Amplitude');
legend('Original','Surrogate');
grid on; xlim([0 5]);

% Frequency-domain 
f = (0:N-1)*fs/N;
pos = (f >= 0.5 & f <= 2.0);

X1 = abs(fft(x1));
X2 = abs(fft(x2));
S1 = abs(fft(s1));
S2 = abs(fft(s2));

subplot(2,2,3)
stem(f(pos), X1(pos), 'b', 'filled'); hold on;
stem(f(pos), S1(pos), 'r');
title('Magnitude Spectrum (1.2 Hz)');
xlabel('Frequency (Hz)'); ylabel('|X(f)|');
legend('Original','Surrogate');
grid on; xlim([0.5 2]);

subplot(2,2,4)
stem(f(pos), X2(pos), 'b', 'filled'); hold on;
stem(f(pos), S2(pos), 'r');
title('Magnitude Spectrum (1.25 Hz)');
xlabel('Frequency (Hz)'); ylabel('|X(f)|');
legend('Original','Surrogate');
grid on; xlim([0.5 2]);

set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'iaaft_frequency_comparison', '-depsc');