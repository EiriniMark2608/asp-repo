clc;
clear;
close all;

N = 1000;
w0 = 0.01*pi;
mu = 0.01;
M = 5;          % use best practical M from part (b)
Delta = 5;      % minimum valid ALE delay from part (a)
R = 100;        % number of realizations

n = 0:N-1;
x = sin(w0*n);

MSPE_ALE = zeros(R,1);
MSPE_ANC = zeros(R,1);

for r = 1:R
   
    v = randn(1,N);
    eta = filter([1 0 0.5], 1, v);
    s = x + eta;
    w_ale = zeros(M,1);
    xhat_ale = zeros(1,N);

    for k = Delta + M : N
        u_ale = s(k-Delta:-1:k-Delta-M+1).';
        xhat_ale(k) = w_ale.' * u_ale;
        e_ale = s(k) - xhat_ale(k);
        w_ale = w_ale + mu * e_ale * u_ale;
    end

    MSPE_ALE(r) = mean((x - xhat_ale).^2);
    w_anc = zeros(M,1);
    eta_hat = zeros(1,N);
    xhat_anc = zeros(1,N);

    for k = M : N
        u_anc = v(k:-1:k-M+1).';          % reference noise input
        eta_hat(k) = w_anc.' * u_anc;     % estimated noise
        xhat_anc(k) = s(k) - eta_hat(k);  % clean signal estimate
        e_anc = s(k) - eta_hat(k);        
        w_anc = w_anc + mu * e_anc * u_anc;
    end

    MSPE_ANC(r) = mean((x - xhat_anc).^2);
end

mean_MSPE_ALE = mean(MSPE_ALE);
mean_MSPE_ANC = mean(MSPE_ANC);

fprintf('Average ALE MSPE = %.6f\n', mean_MSPE_ALE);
fprintf('Average ANC MSPE = %.6f\n', mean_MSPE_ANC);

if mean_MSPE_ANC < mean_MSPE_ALE
    fprintf('ANC performs better (lower MSPE).\n');
else
    fprintf('ALE performs better (lower MSPE).\n');
end

figure;
bar([mean_MSPE_ALE mean_MSPE_ANC]);
set(gca, 'XTickLabel', {'ALE','ANC'});
ylabel('Average MSPE');
title('Comparison of ALE and ANC de-noising performance');
grid on;

print('anc_vs_ale_mspe','-depsc');

v = randn(1,N);
eta = filter([1 0 0.5], 1, v);
s = x + eta;

% ALE
w_ale = zeros(M,1);
xhat_ale = zeros(1,N);
for k = Delta + M : N
    u_ale = s(k-Delta:-1:k-Delta-M+1).';
    xhat_ale(k) = w_ale.' * u_ale;
    e_ale = s(k) - xhat_ale(k);
    w_ale = w_ale + mu * e_ale * u_ale;
end

% ANC
w_anc = zeros(M,1);
eta_hat = zeros(1,N);
xhat_anc = zeros(1,N);
for k = M : N
    u_anc = v(k:-1:k-M+1).';
    eta_hat(k) = w_anc.' * u_anc;
    xhat_anc(k) = s(k) - eta_hat(k);
    e_anc = s(k) - eta_hat(k);
    w_anc = w_anc + mu * e_anc * u_anc;
end

figure;
plot(n, x, 'b', 'LineWidth', 1.5); hold on;
plot(n, xhat_ale, 'r', 'LineWidth', 1.2);
plot(n, xhat_anc, 'k', 'LineWidth', 1.2);
grid on;
legend('x(n)', '\hat{x}_{ALE}(n)', '\hat{x}_{ANC}(n)', 'Location', 'best');
xlabel('n');
ylabel('Amplitude');
title('Example signal estimates: ALE vs ANC');

print('anc_vs_ale_signals','-depsc');