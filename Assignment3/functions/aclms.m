function [y_hat,h,g,e] = aclms(x,d,mu,M)
N = length(d);

x = x(:);
d = d(:);

h = zeros(M,N);
g = zeros(M,N);

y_hat = zeros(N,1);
e = zeros(N,1);

for n = M:N
    x_vec = x(n:-1:n-M+1);
    
    y_hat(n) = h(:,n)' * x_vec + g(:,n)' * conj(x_vec);
    e(n) = d(n) - y_hat(n);
    
    if n < N
        h(:,n+1) = h(:,n) + mu * conj(e(n)) * x_vec;
        g(:,n+1) = g(:,n) + mu * conj(e(n)) * conj(x_vec);
    end
end
end