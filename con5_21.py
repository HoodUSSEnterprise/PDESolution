"""
@Author: HoodUSSEnterprise
@Date: 2026-11-30 15:59:41
@LastEditors: HoodUSSEnterprise
@LastEditTime: 2026-11-30 16:02:06
@FilePath: \matlab_code\con5_21.py
@Description: 蛙跳格式 + 边界条件 (5.21) 的符号计算
u_{j}^{n + 1} = u_{j}^{n - 1} - lambda * (u_{j + 1}^{n} - u_{j - 1}^{n})
u_0^{n+1} = u_0^{n-1} + 2*lambda*(u_1^n - u_0^n)
验证：范数指数增长，增长率 |mu_-| = (4/3)*lambda + sqrt(1+(16/9)*lambda^2)
"""

import sympy
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["SimHei"]
plt.rcParams["axes.unicode_minus"] = False

lam = sympy.symbols("lambda", real=True)

nmax_sym = 6
J_sym = nmax_sym + 5

# u[j][n] 表示 u_j^n，j=0..J+1，n=0..nmax_sym
u = [[sympy.Integer(0) for _ in range(nmax_sym + 1)] for _ in range(J_sym + 2)]

# 第 0 层
u[1][0] = sympy.Integer(1)
u[0][0] = 2 * u[1][0] - u[2][0]  # = 2

# 第 1 层
u[0][1] = 2 * u[1][1] - u[2][1]  # = 0

# 逐层：先算内部 j>=1，再用 (5.21) 算 u_0^{n+1}
for n in range(1, nmax_sym):
    for j in range(1, J_sym):
        u[j][n + 1] = u[j][n - 1] - lam * (u[j + 1][n] - u[j - 1][n])
    u[0][n + 1] = u[0][n - 1] + 2 * lam * (u[1][n] - u[0][n])

print("===== (5.21) 的符号表达式 =====")
for n in range(nmax_sym + 1):
    v0 = sympy.simplify(u[0][n])
    v1 = sympy.simplify(u[1][n])
    print(f"n={n}: u_0^{n} = {str(v0):<35}  u_1^{n} = {v1}")

nmax_num = 60
J_num = 40
lam_val = 0.5
h_val = 0.1

# v0[j] = u_j^{n-1}, v1[j] = u_j^n，j=0..J_num+1
v0 = np.zeros(J_num + 2)
v0[1] = 1.0
v0[0] = 2 * v0[1] - v0[2]  # = 2

v1 = np.zeros(J_num + 2)
v1[0] = 2 * v1[1] - v1[2]  # = 0

u_prev = v0.copy()  # u^{n-1}
u_curr = v1.copy()  # u^n

norms = np.zeros(nmax_num + 1)
norms[0] = np.sqrt(np.sum(u_prev[1:] ** 2) * h_val)

for n in range(1, nmax_num + 1):
    u_next = np.zeros(J_num + 2)
    for j in range(1, J_num):
        u_next[j] = u_prev[j] - lam_val * (u_curr[j + 1] - u_curr[j - 1])
    # (5.21)
    u_next[0] = u_prev[0] + 2 * lam_val * (u_curr[1] - u_prev[1])
    u_prev, u_curr = u_curr, u_next
    norms[n] = np.sqrt(np.sum(u_curr[1:] ** 2) * h_val)

print("\n===== (5.21) 范数增长 (lambda=0.5, h=0.1) =====")
print("  n\t||u^n||_h\t\t比值")
for n in range(0, nmax_num + 1, 5):
    if n > 0 and norms[n - 1] > 0:
        print(f"{n:3d}\t{norms[n]:.6e}\t{norms[n] / norms[n - 1]:.4f}")
    else:
        print(f"{n:3d}\t{norms[n]:.6e}\t---")

# 半对数图
plt.figure()
plt.semilogy(np.arange(nmax_num + 1), norms, "ro-", linewidth=1.5)
plt.xlabel("n = t/tau")
plt.ylabel("||u^n||_h (log scale)")
plt.title("(5.21): 范数指数增长")
plt.grid(True)
plt.show()

mu_theory = (4 / 3) * lam_val + np.sqrt(1 + (16 / 9) * lam_val**2)
print(f"\n理论指数增长率 |mu_-| = {mu_theory:.4f}")
