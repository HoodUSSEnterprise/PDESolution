%% 蛙跳格式 + 边界条件 (5.21) 的 MATLAB 程序（修正索引）
% (5.21): u_0^{n+1} = u_0^{n-1} + 2*lambda*(u_1^n - u_0^n)
clear; clc;
syms lambda real

% ============================================================
% 第一部分：符号计算
% ============================================================
nmax_sym = 20;
J_sym    = nmax_sym + 5;

% 列索引：物理层 n 存在第 n+1 列
u = sym(zeros(J_sym+2, nmax_sym+1));

% 第 0 层（列 1）
u(:, 1) = 0;
u(1+1, 1) = 1;                       % u_1^0 = 1
u(0+1, 1) = 2*u(1+1,1) - u(2+1,1);   % u_0^0 = 2

% 第 1 层（列 2）
u(:, 2) = 0;
u(0+1, 2) = 2*u(1+1,2) - u(2+1,2);   % u_0^1 = 0

% 逐层：n 是物理层号，从 1 到 nmax_sym-1
for n = 1:nmax_sym-1
    for j = 1:J_sym-1
        % u_j^{n+1} = u_j^{n-1} - lambda*(u_{j+1}^n - u_{j-1}^n)
        u(j+1, n+2) = u(j+1, n) - lambda*(u(j+2, n+1) - u(j, n+1));
    end
    % (5.21): u_0^{n+1} = u_0^{n-1} + 2*lambda*(u_1^n - u_0^n)
    u(0+1, n+2) = u(0+1, n) + 2*lambda*(u(1+1, n+1) - u(0+1, n+1));
end

fprintf('===== (5.21) 的符号表达式 =====\n');
for n = 0:nmax_sym
    v0 = simplify(u(0+1, n+1));
    v1 = simplify(u(1+1, n+1));
    fprintf('n=%d: u_0^%d = %-35s  u_1^%d = %s\n', ...
        n, n, char(v0), n, char(v1));
end

% ============================================================
% 第二部分：数值计算
% ============================================================
nmax_num = 60;
J_num    = 40;
lam_val  = 0.5;
h_val    = 0.1;

% v0(j+1) = u_j^{n-1}, v1(j+1) = u_j^n
v0 = zeros(1, J_num+2);
v0(1+1) = 1;
v0(0+1) = 2*v0(1+1) - v0(2+1);

v1 = zeros(1, J_num+2);
v1(0+1) = 2*v1(1+1) - v1(2+1);

u_prev = v0;  % u^{n-1}
u_curr = v1;  % u^n

norms = zeros(1, nmax_num+1);
norms(0+1) = sqrt(sum(u_prev(2:end).^2) * h_val);

for n = 1:nmax_num
    u_next = zeros(1, J_num+2);
    for j = 1:J_num-1
        u_next(j+1) = u_prev(j+1) - lam_val*(u_curr(j+2) - u_curr(j));
    end
    % (5.21)
    u_next(0+1) = u_prev(0+1) + 2*lam_val*(u_curr(1+1) - u_prev(1+1));
    u_prev = u_curr;
    u_curr = u_next;
    norms(n+1) = sqrt(sum(u_curr(2:end).^2) * h_val);
end

fprintf('\n===== (5.21) 范数增长 (lambda=0.5, h=0.1) =====\n');
fprintf('  n\t||u^n||_h\t\t比值\n');
for n = 0:5:nmax_num
    if n > 0 && norms(n) > 0
        fprintf('%3d\t%.6e\t%.4f\n', n, norms(n+1), norms(n+1)/norms(n));
    else
        fprintf('%3d\t%.6e\t---\n', n, norms(n+1));
    end
end

figure;
semilogy(0:nmax_num, norms, 'ro-', 'LineWidth', 1.5);
xlabel('n = t/\tau'); ylabel('||u^n||_h (log scale)');
title('(5.21): 范数指数增长');
grid on;
savefig("result5-21");

mu_theory = (4/3)*lam_val + sqrt(1+(16/9)*lam_val^2);
fprintf('\n理论指数增长率 |mu_-| = %.4f\n', mu_theory);