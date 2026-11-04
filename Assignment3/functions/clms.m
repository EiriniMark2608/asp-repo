function [y_hat,w,e] = clms(x,d,mu,M)
N = length(d);

x = x(:);
d = d(:);

w = zeros(M,N);
y_hat = zeros(N,1);
e = zeros(N,1);

for n = M:N
    x_vec = x(n:-1:n-M+1);
    
    y_hat(n) = w(:,n)' * x_vec;
    e(n) = d(n) - y_hat(n);
    
    if n < N
        w(:,n+1) = w(:,n) + mu * conj(e(n)) * x_vec;
    end
end
end