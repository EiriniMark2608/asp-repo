clc;
clear;
close all;

N = 1000;
w0 = 0.01*pi;
mu = 0.01;
M_vals = [5 10 15 20];
Delta_vals = 3:25;
R = 100;                           % number of realizations
n = 0:N-1;
x = sin(w0*n);

MSPE_all = zeros(length(Delta_vals), length(M_vals));

for m = 1:length(M_vals)
    M = M_vals(m);

    for d = 1:length(Delta_vals)
        Delta = Delta_vals(d);
        mse_runs = zeros(R,1);

        for r = 1:R
            % Generate new noise each realization
            v = randn(1,N);
            eta = filter([1 0 0.5], 1, v);
            s = x + eta;
            % LMS ALE
            w = zeros(M,1);
            xhat = zeros(1,N);

            for k = Delta + M : N
                u = s(k-Delta:-1:k-Delta-M+1).';
                xhat(k) = w.' * u;
                e = s(k) - xhat(k);
                w = w + mu * e * u;
            end

            mse_runs(r) = mean((x - xhat).^2);
        end

        MSPE_all(d,m) = mean(mse_runs);
    end
end

[min_MSPE_eachM, idx_eachM] = min(MSPE_all, [], 1);
best_Delta_eachM = Delta_vals(idx_eachM);

disp('Best Delta for each filter order M:')
for m = 1:length(M_vals)
    fprintf('M = %2d : best Delta = %2d, min MSPE = %.6f\n', ...
        M_vals(m), best_Delta_eachM(m), min_MSPE_eachM(m));
end

[overall_min_MSPE, linear_idx] = min(MSPE_all(:));
[row_idx, col_idx] = ind2sub(size(MSPE_all), linear_idx);

best_Delta_overall = Delta_vals(row_idx);
best_M_overall = M_vals(col_idx);

fprintf('\nOverall minimum:\n');
fprintf('Best M = %d, best Delta = %d, min MSPE = %.6f\n', ...
    best_M_overall, best_Delta_overall, overall_min_MSPE);

results_table = table(M_vals.', best_Delta_eachM.', min_MSPE_eachM.', ...
    'VariableNames', {'M', 'Best_Delta', 'Min_MSPE'});
disp(results_table)

curve_colors = [
    0 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.9290 0.6940 0.1250
    0.4940 0.1840 0.5560
];

% Figure 1: MSPE versus Delta
fig1 = figure;
plot(Delta_vals, MSPE_all(:,1), '-o', 'LineWidth', 1.5, ...
    'Color', curve_colors(1,:), 'MarkerSize', 5); hold on;
plot(Delta_vals, MSPE_all(:,2), '-s', 'LineWidth', 1.5, ...
    'Color', curve_colors(2,:), 'MarkerSize', 5);
plot(Delta_vals, MSPE_all(:,3), '-d', 'LineWidth', 1.5, ...
    'Color', curve_colors(3,:), 'MarkerSize', 5);
plot(Delta_vals, MSPE_all(:,4), '-^', 'LineWidth', 1.5, ...
    'Color', curve_colors(4,:), 'MarkerSize', 5);

% Plot minima correctly on each curve
for m = 1:length(M_vals)
    plot(best_Delta_eachM(m), min_MSPE_eachM(m), 'p', ...
        'MarkerSize', 11, ...
        'MarkerEdgeColor', 'k', ...
        'MarkerFaceColor', curve_colors(m,:), ...
        'LineStyle', 'none');
end

grid on;
xlabel('\Delta');
ylabel('MSPE');
title('ALE: Averaged MSPE versus delay \Delta');
legend('M = 5', 'M = 10', 'M = 15', 'M = 20', 'Minima', 'Location', 'best');
xlim([3 25]);

print(fig1, 'task23b_avg_mspe_vs_delta', '-depsc');

% Figure 2: Minimum MSPE versus filter order M
fig2 = figure;
plot(M_vals, min_MSPE_eachM, '-o', 'LineWidth', 1.5, ...
    'Color', [0.6350 0.0780 0.1840], ...
    'MarkerFaceColor', [0.6350 0.0780 0.1840], ...
    'MarkerSize', 7);
grid on;
xlabel('Filter order M');
ylabel('Minimum MSPE');
title('Minimum MSPE versus filter order M');

print(fig2, 'task23b_min_mspe_vs_M', '-depsc');