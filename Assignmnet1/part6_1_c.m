T = readtable('AirQualityUCI.csv', 'Delimiter', ',', 'DecimalSeparator', '.');

% Select relevant columns
X_cols = {'PT08_S1_CO_', 'PT08_S2_NMHC_', 'PT08_S3_NOx_', ...
          'PT08_S4_NO2_', 'PT08_S5_O3_', 'T', 'RH', 'AH'};
Y_col  = 'C6H6_GT_';

% Extract numeric data
data = T(:, [X_cols, {Y_col}]);
data_arr = table2array(data);

% Replace -200 with NaN and drop rows
data_arr(data_arr == -200) = NaN;
data_arr = data_arr(~any(isnan(data_arr), 2), :);

X = data_arr(:, 1:end-1);
Y = data_arr(:, end);

% Normalize
X = zscore(X);
Y = zscore(Y);

%% Train/test split (80/20)
n = size(X, 1);
rng(42);
idx = randperm(n);
n_train = round(0.8 * n);
tr = idx(1:n_train);
te = idx(n_train+1:end);

X_tr = X(tr,:); Y_tr = Y(tr,:);
X_te = X(te,:); Y_te = Y(te,:);

[~, p] = size(X_tr);
[~, q] = size(Y_tr);
R_max = 8;
rmse_pcr = zeros(1, R_max);
rmse_pls = zeros(1, R_max);

%% SVD for PCR
[U, S, V] = svd(X_tr, 'econ');

%% PCR
for r = 1:R_max
    B_pcr = V(:,1:r) * (S(1:r,1:r) \ (U(:,1:r)' * Y_tr));
    rmse_pcr(r) = sqrt(norm(Y_te - X_te * B_pcr, 'fro')^2 / numel(Y_te));
end

%% PLS (NIPALS)
for r = 1:R_max
    Xd = X_tr; Yd = Y_tr;
    W = zeros(p,r); P = zeros(p,r); Q = zeros(q,r);
    for k = 1:r
        w = Xd' * Yd(:,1); w = w/norm(w);
        t = Xd * w;
        p_k = Xd'*t / (t'*t);
        q_k = Yd'*t / (t'*t);
        Xd = Xd - t*p_k'; Yd = Yd - t*q_k';
        W(:,k)=w; P(:,k)=p_k; Q(:,k)=q_k;
    end
    B_pls = W * ((P'*W) \ Q');
    rmse_pls(r) = sqrt(norm(Y_te - X_te * B_pls, 'fro')^2 / numel(Y_te));
end

%% Plot
figure('Color','w','Position',[100 100 700 450]);
plot(1:R_max, rmse_pcr, '-o', 'Color',[0.2 0.5 0.85], 'LineWidth',1.8, ...
    'MarkerFaceColor',[0.2 0.5 0.85], 'MarkerSize',6); hold on;
plot(1:R_max, rmse_pls, '-o', 'Color',[0.85 0.4 0.1], 'LineWidth',1.8, ...
    'MarkerFaceColor',[0.85 0.4 0.1], 'MarkerSize',6);
xlabel('Number of components r', 'FontSize',12);
ylabel('RMSE', 'FontSize',12);
title('PCR vs PLS on Test RMSE: Air Quality', 'FontSize',13);
legend({'PCR','PLS'}, 'FontSize',12, 'Location','northeast');
xlim([1 R_max]); grid on;
set(gca,'Box','on','FontSize',11,'XTick',1:R_max,'GridAlpha',0.4);
set(gcf,'Renderer','painters');
set(gcf,'InvertHardcopy','off');
print(gcf,'-depsc2','figure_airquality.eps');