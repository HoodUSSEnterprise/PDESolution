"""
@Author: HoodUSSEnterprise
@Date: 2026-11-30 15:59:42
@LastEditors: HoodUSSEnterprise
@LastEditTime: 2026-11-30 16:06:11
@FilePath: \matlab_code\con_5_20.py
@Description: 蛙跳格式 + 边界条件 (5.20) 的符号计算
u_{j}^{n + 1} = u_{j}^{n - 1} - lambda * (u_{j + 1}^{n} - u_{j - 1}^{n})
u_{0}^{n} = 2 * u_{1}^{n} - u_{2}^{n}
验证：u_{1}^{2m+1} = 2m * lambda, u_1^{2m}-u_2^{2m}=1, 范数线性增长
"""

import numpy as np
import matplotlib.pyplot as plt
import sympy

plt.rcParams["font.sans-serif"] = ["SimHei"]
plt.rcParams["axes.unicode_minus"] = False

lam = sympy.symbols("lambda", real=True)

nmax_sym = 8
J_sym = nmax_sym + 5

# u[j][n] 表示 u_j^n，j=0..J+1，n=0..nmax_sym
u = [[sympy.Integer(0) for _ in range(nmax_sym + 1)] for _ in range(J_sym + 2)]

# 第 0 层：u_1^0 = 1，其余 0；u_0^0 = 2u_1^0 - u_2^0 = 2
u[1][0] = sympy.Integer(1)
u[0][0] = 2 * u[1][0] - u[2][0]

# 第 1 层：全 0；u_0^1 = 0
u[0][1] = 2 * u[1][1] - u[2][1]

# 逐层计算
for n in range(1, nmax_sym):
    u[0][n] = 2 * u[1][n] - u[2][n]
    for j in range(1, J_sym):
        u[j][n + 1] = u[j][n - 1] - lam * (u[j + 1][n] - u[j - 1][n])

print("===== u_1^n 的符号表达式 =====")
for n in range(nmax_sym + 1):
    val = sympy.simplify(u[1][n])
    print(f"u_1^{n} = {val}")

print("\n===== 验证 u_1^(2m+1) = 2m*lambda =====")
for m in range(nmax_sym // 2 + 1):
    n = 2 * m + 1
    if n <= nmax_sym:
        val = sympy.simplify(u[1][n])
        target = sympy.simplify(2 * m * lam)
        print(f"m={m}: u_1^{n} = {val:<20}  2*{m}*lambda = {target}")

print("\n===== 验证 u_1^(2m) - u_2^(2m) = 1 =====")
for m in range(1, nmax_sym // 2 + 1):
    n = 2 * m
    val = sympy.simplify(u[1][n] - u[2][n])
    print(f"m={m}: u_1^{n} - u_2^{n} = {val}")

print("\n===== 离散范数 ||u^n||_h (lambda=0.5, h=0.1) =====")
lam_val = 0.5
h_val = 0.1

norms = np.zeros(nmax_sym + 1)
for n in range(nmax_sym + 1):
    norm_sq = 0.0
    for j in range(1, J_sym + 1):
        val = float(sympy.N(u[j][n].subs(lam, lam_val)))
        norm_sq += val**2 * h_val
    norms[n] = np.sqrt(norm_sq)

print("n\t||u^n||_h\t||u^n||_h / n")
for n in range(nmax_sym + 1):
    if n > 0:
        print(f"{n}\t{norms[n]:.6f}\t{norms[n] / n:.6f}")
    else:
        print(f"{n}\t{norms[n]:.6f}\t---")

# 画图
ns = np.arange(nmax_sym + 1)
plt.figure()
plt.plot(ns, norms, "o-", linewidth=1.5, label="计算值")
if nmax_sym >= 3:
    p = np.polyfit(ns[2:], norms[2:], 1)
    plt.plot(
        ns,
        np.polyval(p, ns),
        "r--",
        linewidth=1,
        label=f"线性拟合: {p[0]:.3f} n + {p[1]:.3f}",
    )
plt.xlabel("n = t/tau")
plt.ylabel("||u^n||_h")
plt.title("(5.20) 边界条件下离散范数随 n 的变化")
plt.legend()
plt.grid(True)
plt.show()
