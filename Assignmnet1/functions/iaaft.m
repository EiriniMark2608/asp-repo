function [surrogate, mse_history, i, MSE] = iaaft(x, max_iterations, tolerance)
% Exact iAAFT implementation (same as your script), packaged as a function.

n = length(x);

% Start of algorithm
x_sorted = sort(x);
X = fft(x);
magnitude_spectrum = abs(X);
s = x(randperm(n)); % s[n] ← random_shuffle(x[n])
MSE_prev = inf;
i = 0;
mse_history = [];

while i < max_iterations

    S = fft(s);  % S[k] ← FFT(s[n])
    phi = angle(S);
    S_prime = magnitude_spectrum .* exp(1j * phi);
    s_prime = real(ifft(S_prime));

    % ------ AMPLITUDE MATCHING ------
    [~, indices] = sort(s_prime);
    s = zeros(size(x));
    s(indices) = x_sorted;

    % ------ CONVERGENCE CHECK ------
    S_new = fft(s);
    MSE = mean(abs(magnitude_spectrum - abs(S_new)));
    mse_history = [mse_history, MSE];

    if abs(MSE - MSE_prev) < tolerance
        fprintf('Converged at iteration %d\n', i+1);
        fprintf('Final MSE: %.6e\n', MSE);
        break;
    end

    MSE_prev = MSE;
    i = i + 1;
end

if i == max_iterations
    fprintf('Final MSE: %.6e\n', MSE);
end

surrogate = s;

end