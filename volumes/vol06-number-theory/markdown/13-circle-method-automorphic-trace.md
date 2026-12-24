# 第 13 章 Hardy–Littlewood 圆法、自守形式谱论与 Selberg/Arthur 迹公式入门

> [!TIP] 以 Fourier 主次弧分解与双曲谱几何贯通加性与谱解析数论
> 本章收束解析数论编：前半部系统建立 Hardy–Littlewood 圆法（以 Farey 弧区分有理主弧与震荡次弧，结合 Weyl 微分估计证明 Vinogradov 三素数定理与 Waring 问题）；后半部将古典全纯模形式（第 3 章）扩展为双曲 Laplacian 非全纯 Maass 尖点波与 Eisenstein 连续谱，完整呈现 Roelcke–Selberg 谱分解、Kuznetsov 迹公式与连接素测地线/谱统计的 Selberg 迹公式，并鸟瞰 Arthur–Selberg 迹公式。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 13.1 Hardy–Littlewood 圆法：主弧、次弧与奇异级数

- TODO：圆周积分 $\int_0^1 S(\alpha)^s e(-N\alpha)\,\mathrm{d}\alpha$、Dirichlet 逼近主/次弧分解与 Weyl 微分/Hua 引理控制次弧指数和。
- TODO：主弧高斯/拉马努金和汇总奇异级数 $\mathfrak{S}(N)$（局域 $p$-进解密度乘积！）与奇异积分 $\mathfrak{I}(N)$（实数解体积密度——解析数论版局部–整体原理）。
- TODO：完整证明 Vinogradov 充分大奇数三素数定理（附 Helfgott 2013 完全三素数定理概览）与 Waring 问题渐近公式（$s \ge 2^k + 1$）；$\delta$-方法与圆法在代数簇有理点计数（Birch）中的延伸。

## 13.2 Maass 形式、Eisenstein 级数与 Roelcke–Selberg 谱分解

- TODO：双曲平面 $\mathbb{H}$ 上的 $\mathrm{SL}_2({\mathbb{Z}})$ 自守 Laplacian $\Delta = -y^2(\partial_x^2 + \partial_y^2)$、Maass 尖点波的 Whittaker–Fourier 展开与 Hecke 特征值。
- TODO：非全纯 Eisenstein 级数 $E(z, s)$ 的解析延拓、函数方程（散射矩阵 $\varphi(s)$ 出现 Riemann $\xi(2s-1)/\xi(2s)$！）与 Roelcke–Selberg 谱分解（离散尖点谱 + 常数模 + 连续谱）。
- TODO：Selberg 特征值猜想（$\lambda_1 \ge 1/4$ 对一切同余子群 $\Gamma_0(N)$）与 Kim–Sarnak 最佳已知界 $975/4096$；Ramanujan–Petersson 猜想。

## 13.3 Kuznetsov 与 Selberg 迹公式及素测地线定理

- TODO：Kloosterman 和 $S(m,n;c)$ 与 Weil 界 $|S(m,n;c)|\le \tau(c)(m,n,c)^{1/2}c^{1/2}$；Petersson/Kuznetsov 迹公式（把 Kloosterman 和平均转化为谱特征值）。
- TODO：Selberg 迹公式完整推导（紧商 $\Gamma\backslash\mathbb{H}$ 细证，含非紧 $\mathrm{SL}_2({\mathbb{Z}})$ 散射修正项）：谱侧 $\sum h(r_j)$ = 几何侧（单位面积项 + 本原双曲闭测地线长度 $\ell(\gamma_0)$ 项 + 椭圆/抛物项）。
- TODO：迹公式三大惊人应用：双曲曲面 Weyl 律、Huber 素测地线定理（$\pi_\Gamma(X) \sim \operatorname{Li}(X)$，与 PNT 完美对应！）与 Arthur–Selberg 迹公式在 Langlands 函子性中的鸟瞰。

## 13.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 绘制三素数圆法指数和 $|S(\alpha)|^3$ 在 $[0, 1]$ 上的尖峰结构（直观显现主弧 $0, 1/2, 1/3, 2/3$）；(b) 验证 Goldbach/三素数奇异级数与实际表法数比值收敛至 $1$；(c) 计算模素数 $c \le 500$ 的 Kloosterman 和检验 Weil 界及 Sato–Tate 半圆分布。
- TODO（习题，对应 `_sol_13.tex`）：(1) 易：计算三素数奇异级数 $\prod_p \bigl(1 + \frac{\mu(p)^3}{(p-1)^3}\bigr)\cdot\text{整除修正}$ 并验证偶数时奇异级数为 $0$；(2) 易：证明 Weyl 一次微分引理控制二次指数和 $\sum_{n\le N} e(\alpha n^2)$；(3) 中：验证 Kloosterman 和满足 $S(m,n;c) = S(mn,1;c)$（当 $(m,c)=1$）与中国剩余乘法性；(4) 中：用 Poisson 求和对照 Selberg 迹公式说明后者恰是非交换群 $\mathrm{SL}_2({\mathbb{R}})$ 版 Poisson 求和；(5) 难：证明 Hua 引理在 $k=2$ 的均值界 $\int_0^1 |S(\alpha)|^4\,\mathrm{d}\alpha \ll N^{2+\varepsilon}$；(6) 编：数值计算 $p \le 200$ 的 Kloosterman 角度 $\theta_p = \arccos(S(1,1;p)/(2\sqrt{p}))$ 直方图对照 Sato–Tate 密度 $\frac{2}{\pi}\sin^2\theta$。
