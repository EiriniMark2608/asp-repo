clc;
clear;
close all;

N = 2000;
w0 = 0.01*pi;
M = 8;
mu = 0.01;
Delta_vals = 1:12;
n = 0:N-1;
x = sin(w0*n);
v = randn(1,N);
eta = filter([1 0 0.5], 1, v);

% Noisy signal
s = x + eta;

% Compute MSPE for each Delta
MSPE_all = zeros(size(Delta_vals));

for d = 1:length(Delta_vals)
    Delta = Delta_vals(d);

    w = zeros(M,1);
    xhat = zeros(1,N);

    for k = Delta + M : N
        u = s(k-Delta:-1:k-Delta-M+1).';
        xhat(k) = w.' * u;
        e = s(k) - xhat(k);
        w = w + mu * e * u;
    end

    MSPE_all(d) = mean((x - xhat).^2);
end

figure;
plot(Delta_vals, MSPE_all, '-o', 'LineWidth', 1.2);
grid on;
title('MSPE versus delay \Delta');
xlabel('\Delta');
ylabel('MSPE');
xlim([1 max(Delta_vals)])
print('mspe_vs_delta','-depsc');