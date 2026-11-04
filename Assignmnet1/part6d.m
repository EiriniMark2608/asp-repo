%% Comment: please run part 6_c first
% OLS evaluation
[Yhat_ols_new, Ynew_ols] = regval(B_ols);
mse_ols_new = norm(Ynew_ols - Yhat_ols_new,'fro')^2 / numel(Ynew_ols);

% PCR evaluation (use best rank from part c)
r_best = 3;   % from previous results
Vr = V(:,1:r_best);
Sr = S(1:r_best,1:r_best);
Ur = U(:,1:r_best);
B_pcr_best = Vr * (Sr \ (Ur' * Y));

[Yhat_pcr_new, Ynew_pcr] = regval(B_pcr_best);
mse_pcr_new = norm(Ynew_pcr - Yhat_pcr_new,'fro')^2 / numel(Ynew_pcr);

fprintf('\n=== regval evaluation ===\n');
fprintf('OLS MSE (new realisation): %.6f\n', mse_ols_new);
fprintf('PCR MSE (new realisation): %.6f\n', mse_pcr_new);