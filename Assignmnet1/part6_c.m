% Robust Regression: OLS vs PCR vs PLS (Train/Test MSE) 
clc; clear; close all;
load('PCAPCR.mat');   % expects: Xnoise, Xtest, Y, Ytest

Rmax = min(size(Xnoise,2), 10);   % ranks to test (1..10 like your plot)

%OLS (train on Xnoise -> Y)
B_ols = (Xnoise' * Xnoise) \ (Xnoise' * Y);
Yhat_ols_tr = Xnoise * B_ols;
Yhat_ols_te = Xtest  * B_ols;
mse_ols_tr = norm(Y - Yhat_ols_tr,'fro')^2 / numel(Y);
mse_ols_te = norm(Ytest - Yhat_ols_te,'fro')^2 / numel(Ytest);

% PCR sweep over rank r
[U,S,V] = svd(Xnoise,'econ');

mse_pcr_tr = zeros(1,Rmax);
mse_pcr_te = zeros(1,Rmax);

for r = 1:Rmax
    Vr = V(:,1:r);
    Sr = S(1:r,1:r);
    Ur = U(:,1:r);
    B_pcr = Vr * (Sr \ (Ur' * Y));
    Xtilde_tr = Xnoise * (Vr*Vr');
    Xtilde_te = Xtest  * (Vr*Vr');
    % Predictions
    Yhat_pcr_tr = Xtilde_tr * B_pcr;
    Yhat_pcr_te = Xtilde_te * B_pcr;
    % MSE
    mse_pcr_tr(r) = norm(Y - Yhat_pcr_tr,'fro')^2 / numel(Y);
    mse_pcr_te(r) = norm(Ytest - Yhat_pcr_te,'fro')^2 / numel(Ytest);
end

mx = mean(Xnoise,1);   my = mean(Y,1);
Xtr = Xnoise - mx;     Ytr = Y - my;
Xte = Xtest  - mx;     Yte = Ytest - my;

[n,p] = size(Xtr);
q = size(Ytr,2);

mse_pls_tr = zeros(1,Rmax);
mse_pls_te = zeros(1,Rmax);

for r = 1:Rmax
    Xd = Xtr;  Yd = Ytr;

    W = zeros(p,r);
    P = zeros(p,r);
    Q = zeros(q,r);

    for k = 1:r
        % initialise with first column of Y
        u = Yd(:,1);

        % inner iterations
        for it = 1:50
            w = Xd' * u;  w = w / norm(w);
            t = Xd * w;

            qk = (Yd' * t) / (t' * t);
            u_new = Yd * qk / (qk' * qk);

            if norm(u_new - u) < 1e-10
                u = u_new; 
                break;
            end
            u = u_new;
        end

        pk = (Xd' * t) / (t' * t);

        % deflate
        Xd = Xd - t * pk';
        Yd = Yd - t * qk';

        W(:,k) = w;
        P(:,k) = pk;
        Q(:,k) = qk;
    end

    % Regression for centered data
    B_pls = W * ((P' * W) \ Q');
    Yhat_pls_tr = Xtr * B_pls + my;
    Yhat_pls_te = Xte * B_pls + my;
    mse_pls_tr(r) = norm(Y - Yhat_pls_tr,'fro')^2 / numel(Y);
    mse_pls_te(r) = norm(Ytest - Yhat_pls_te,'fro')^2 / numel(Ytest);
end


% Print results (TRAIN + TEST)
fprintf('\n=== OLS ===\n');
fprintf('Train MSE: %.6f\n', mse_ols_tr);
fprintf('Test  MSE: %.6f\n', mse_ols_te);

[best_pcr_te, best_pcr_r] = min(mse_pcr_te);
[best_pls_te, best_pls_r] = min(mse_pls_te);

fprintf('\n=== PCR (sweep r=1..%d) ===\n', Rmax);
fprintf('Best Test MSE: %.6f at r=%d\n', best_pcr_te, best_pcr_r);
fprintf('Corresponding Train MSE: %.6f\n', mse_pcr_tr(best_pcr_r));

fprintf('\n=== PLS (sweep r=1..%d) ===\n', Rmax);
fprintf('Best Test MSE: %.6f at r=%d\n', best_pls_te, best_pls_r);
fprintf('Corresponding Train MSE: %.6f\n', mse_pls_tr(best_pls_r));
figure('Color','w','Position',[100 100 700 450]);

plot(1:Rmax, mse_pcr_te, '-o', 'LineWidth',1.8, ...
    'MarkerSize',6, 'DisplayName','PCR'); 
hold on;

plot(1:Rmax, mse_pls_te, '-o', 'LineWidth',1.8, ...
    'MarkerSize',6, 'DisplayName','PLS');

yline(mse_ols_te, '--k', 'LineWidth',1.8, 'DisplayName','OLS');

title('PCR vs PLS vs OLS on Test MSE', 'FontSize', 13);
xlabel('Rank', 'FontSize', 12);
ylabel('MSE', 'FontSize', 12);
xlim([1 Rmax]); xticks(1:Rmax);
grid on;
set(gca,'Box','on','FontSize',11,'GridAlpha',0.35);
legend('Location','northeast');

text(Rmax-0.25, mse_ols_te+0.03, 'OLS', 'FontSize', 11);

set(gcf,'Renderer','painters');
set(gcf,'InvertHardcopy','off');
print(gcf,'-depsc2','PCR_PLS_OLS_testMSE.eps');