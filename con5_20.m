%% 蛙跳格式 + 边界条件 (5.20) 的符号计算
% 验证：u_1^{2m+1} = 2m*lambda，u_1^{2m}-u_2^{2m}=1，范数线性增长
clear; clc;
syms lambda real

nmax = 20;        % 计算到第 nmax 层（符号计算，不宜太大）
J    = nmax + 5; % 空间网格 j = 0,1,...,J

% u(j+1, n+1) 表示 u_j^n，行索引 j=0..J+1
u = sym(zeros(J+2, nmax+1));

% ---------- 初始化 ----------
% 第 0 层：u_1^0 = 1，其余 u_j^0 = 0 (j>=2)
u(:, 1) = 0;
u(1+1, 1) = 1;                          % u_1^0 = 1
u(0+1, 1) = 2*u(1+1,1) - u(2+1,1);      % u_0^0 = 2u_1^0-u_2^0 = 2

% 第 1 层：u_j^1 = 0
u(:, 2) = 0;
u(0+1, 2) = 2*u(1+1,2) - u(2+1,2);      % u_0^1 = 0

% ---------- 逐层计算 ----------
for n = 2:nmax
    % 先确定第 n-1 层的边界值 u_0^{n-1}
    u(0+1, n) = 2*u(1+1,n) - u(2+1,n);
    % 蛙跳格式计算第 n 层
    for j = 1:J-1
        u(j+1, n+1) = u(j+1, n-1) - lambda*(u(j+2, n) - u(j, n));
    end
end

% ---------- 输出 u_1^n ----------
fprintf('===== u_1^n 的符号表达式 =====\n');
for n = 0:nmax
    val = simplify(u(1+1, n+1));
    fprintf('u_1^%d = %s\n', n, char(val));
end

% ---------- 验证 u_1^{2m+1} = 2m*lambda ----------
fprintf('\n===== 验证 u_1^{2m+1} = 2m*lambda =====\n');
for m = 0:floor(nmax/2)
    n = 2*m+1;
    if n <= nmax
        val = simplify(u(1+1, n+1));
        fprintf('m=%d: u_1^%d = %-20s  2*%d*lambda = %s\n', ...
            m, n, char(val), m, char(2*m*lambda));
    end
end

% ---------- 验证 u_1^{2m} - u_2^{2m} = 1 ----------
fprintf('\n===== 验证 u_1^{2m} - u_2^{2m} = 1 =====\n');
for m = 1:floor(nmax/2)
    n = 2*m;
    val = simplify(u(1+1, n+1) - u(2+1, n+1));
    fprintf('m=%d: u_1^%d - u_2^%d = %s\n', m, n, n, char(val));
end

% ---------- 数值范数 (lambda=0.5, h=0.1) ----------
fprintf('\n===== 离散范数 ||u^n||_h (lambda=0.5, h=0.1) =====\n');
lam_val = 0.5;
h_val   = 0.1;
fprintf('n\t||u^n||_h\t||u^n||_h / n\n');
norms = zeros(1, nmax+1);
for n = 0:nmax
    norm_sq = 0;
    for j = 1:J
        val = double(subs(u(j+1, n+1), lambda, lam_val));
        norm_sq = norm_sq + val^2 * h_val;
    end
    norms(n+1) = sqrt(norm_sq);
    if n > 0
        fprintf('%d\t%.6f\t%.6f\n', n, norms(n+1), norms(n+1)/n);
    else
        fprintf('%d\t%.6f\t---\n', n, norms(n+1));
    end
end

% ---------- 画图 ----------
figure;
ns = 0:nmax;
plot(ns, norms, 'o-', 'LineWidth', 1.5); hold on;
% 从 n=2 开始做线性拟合，看长期斜率
p = polyfit(ns(3:end), norms(3:end), 1);
plot(ns, polyval(p, ns), 'r--', 'LineWidth', 1);
xlabel('n = t/\tau'); ylabel('||u^n||_h');
title('(5.20) 边界条件下离散范数随 n 的变化 (\lambda=0.5, h=0.1)');
legend('计算值', sprintf('线性拟合: %.3f n + %.3f', p(1), p(2)));
grid on;
savefig("result5-20");