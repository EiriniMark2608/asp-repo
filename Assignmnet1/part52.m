N = 200;
fs = 200;
max_iterations = 100;
tolerance = 1e-6;
t = (0:N-1) / fs;

x = cos(2*pi*8*t) + 0.5*cos(2*pi*20*t);
[surrogate, ~, ~, ~] = iaaft(x, max_iterations, tolerance);

% Autocovariance (biased)
x0 = x - mean(x);
s0 = surrogate - mean(surrogate);

r_x = xcorr(x0, 'biased');
r_s = xcorr(s0, 'biased');

lags = -(N-1):(N-1);

%% Plot
figure;

% (a) Original signal
subplot(2,2,1)
plot(t, x, 'b', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Amplitude');
title('Original Signal');
grid on;

% (b) Surrogate signal
subplot(2,2,2)
plot(t, surrogate, 'r', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Amplitude');
title('iAAFT Surrogate');
grid on;

% (c) Autocovariance of original
subplot(2,2,3)
stem(lags, r_x, 'b', 'filled');
xlabel('Lag k');
ylabel('r_x[k]');
title('Autocovariance (Original)');
grid on;
xlim([-100 100]);

% (d) Autocovariance of surrogate
subplot(2,2,4)
stem(lags, r_s, 'r', 'filled');
xlabel('Lag k');
ylabel('r_s[k]');
title('Autocovariance (iAAFT Surrogate)');
grid on;
xlim([-100 100]);
