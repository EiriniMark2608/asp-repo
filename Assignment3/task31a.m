clc;
clear;
close all;

N = 1000;              % number of samples
MC = 100;              % Monte Carlo runs
mu_clms  = 0.01;       % CLMS step size
mu_aclms = 0.01;       % ACLMS step size

b1 = 1.5 + 1j;
b2 = 2.5 - 0.5j;

M = 1;                 % first-order model

J_clms  = zeros(N,MC);
J_aclms = zeros(N,MC);

for mc = 1:MC
    
    x = (randn(N,1) + 1j*randn(N,1))/sqrt(2);
    y = zeros(N,1);
    for n = 2:N
        y(n) = x(n) + b1*x(n-1) + b2*conj(x(n-1));
    end
    u = [0; x(1:end-1)];
    
    % CLMS
    [~,~,e_clms] = clms(u,y,mu_clms,M);
    
    % ACLMS
    [~,~,~,e_aclms] = aclms(u,y,mu_aclms,M);
    
    % Learning 
    J_clms(:,mc)  = 10*log10(abs(e_clms).^2 + eps);
    J_aclms(:,mc) = 10*log10(abs(e_aclms).^2 + eps);
end

% average learning curves
Jclms_avg  = mean(J_clms,2);
Jaclms_avg = mean(J_aclms,2);
% ss error calculation
ss_start = 801;  

SS_CLMS_dB  = mean(Jclms_avg(ss_start:end));
SS_ACLMS_dB = mean(Jaclms_avg(ss_start:end));

fprintf('Steady-state error of CLMS  = %.4f dB\n', SS_CLMS_dB);
fprintf('Steady-state error of ACLMS = %.4f dB\n', SS_ACLMS_dB);

%% Plot
figure;
plot(Jclms_avg,'LineWidth',1.8); hold on;
plot(Jaclms_avg,'LineWidth',1.8);
xline(ss_start,'k--','LineWidth',1.2);
grid on;
xlabel('Iteration n');
ylabel('10log_{10}|e(n)|^2 (dB)');
legend('CLMS','ACLMS','Steady-state starts','Location','best');
title('Ensemble-averaged learning curves for WLMA(1) identification');
ylim([-5 10])

% Save as EPS
set(gcf,'Color','w');
set(gcf,'Renderer','painters');
print(gcf,'wlma_learning_curve','-depsc2');

