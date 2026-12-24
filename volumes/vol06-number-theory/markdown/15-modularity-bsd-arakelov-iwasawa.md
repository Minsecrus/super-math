# 第 15 章 模性定理、BSD 猜想、Arakelov 几何与 Iwasawa 理论

> [!TIP] 连接椭圆曲线算术不变量、模形式解析函数与阿基米德交截理论
> 本章将算术几何推向现代巅峰：以 Mazur 形变环与 Taylor–Wiles $R = \mathbb{T}$ 补丁法勾勒模性提升与费马大定理主干；完整陈述 BSD 猜想并梳理 Gross–Zagier 高度–导数公式与 Kolyvagin Euler 系统证得解析秩 $\le 1$ 情形；建立 Arakelov 算术交截理论（阿基米德位 Green 函数 + 有限位纤维交数，为第 19 章 ATG 筑基）；最后以 Greenberg 讲义展开椭圆曲线与分圆域 Iwasawa 理论与主猜想。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 15.1 Galois 形变、$R=\mathbb{T}$ 模性提升与费马大定理

- TODO：Mazur 泛形变环 $R$（极小/半稳定条件）、Hecke 代数 $\mathbb{T}$ 与泛模提升同态 $R \twoheadrightarrow \mathbb{T}$。
- TODO：Wiles 数值判准（$\eta$-不变量与 Kähler 微分）、Taylor–Wiles 辅助素数补丁法（Patching）证 $R \cong \mathbb{T}$；Langlands–Tunnell 可解 $A_4$ 模性基例与 Frey–Hellegouarch 曲线 + Ribet 降水平定理收束费马大定理（FLT）。
- TODO：Serre 模性猜想（Khare–Wintenberger）与 Sato–Tate 猜想（Taylor 等）概述。

## 15.2 BSD 猜想、Gross–Zagier 与 Kolyvagin Euler 系统

- TODO：Birch–Swinnerton-Dyer（BSD）完整精确定量公式（首项 $\frac{L^{(r)}(E,1)}{r!} = \frac{\Omega_E \cdot \mathrm{Reg}_E \cdot \prod_p c_p \cdot |\mathrm{III}|}{|E({\mathbb{Q}})_{\mathrm{tors}}|^2}$）与 Tate–Néron 局部 Tamagawa 因子计算。
- TODO：Heegner 点构造（模参数化 $X_0(N) \to E$ 与复乘点迹）、Gross–Zagier 公式 $L'(E/K, 1) = c \cdot \widehat{h}(P_K)$ 与 Kolyvagin 上同调 Euler 系统（一举证明解析秩 $r_{\mathrm{an}} \in \{0, 1\} \implies r_{\mathrm{alg}} = r_{\mathrm{an}}$ 且 $|\mathrm{III}| < \infty$）。
- TODO：Bhargava–Shankar 平均秩上界（$\le 0.885$）与正比例椭圆曲线满足 BSD 概览。

## 15.3 Arakelov 几何与算术交截

- TODO：算术曲线 $\operatorname{Spec}\mathcal{O}_K$ 的阿基米德完备化、Hermite 线丛、容许 Green 函数与 Arakelov 算术除子群 $\widehat{\mathrm{Pic}}(\mathcal{X})$。
- TODO：算术交截配对（对称双线性）、算术 Riemann–Roch 定理（Faltings/Gillet–Soulé）、Hodge 指标定理与算术 Bogomolov–Miyaoka–Yau 猜想（直连第 19 章 ATG Arakelov 度规！）。

## 15.4 Iwasawa 理论与主猜想

- TODO：分圆 ${\mathbb{Z}}_p$-扩张 $K_\infty/K$、Iwasawa 代数 $\Lambda = {\mathbb{Z}}_p[[T]]$ 结构定理与 $\mu, \lambda, \nu$ 增长公式 $|A_n|_p = p^{\mu p^n + \lambda n + \nu}$。
- TODO：Mazur–Wiles 分圆主猜想（特征理想 = Stickelberger/$p$-进 $L$-函数理想）与椭圆曲线良常约化 Selmer 群 Iwasawa 主猜想（Kato 整除性 + Skinner–Urban 逆整除）。

## 15.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 对经典秩 0（11a1）、秩 1（37a1）、秩 2（389a1）椭圆曲线计算截断 $L(E, 1), L'(E, 1), L''(E, 1)$（Dokchitser 指数衰减级数），对照调节子/实周期/Tamagawa 乘积反推出 $|\mathrm{III}|$；(b) 计算 $p$-正则性/非正则素数（如 $p=37$）及 Bernoulli 数分子 $\bmod p$ 验证 Herbrand–Ribet/Iwasawa $\lambda$-不变量。
- TODO（习题，对应 `_sol_15.tex`）：(1) 易：验证 $p=37$ 整除 $B_{32}$ 分子从而为最小非正则素数；(2) 易：计算 $E = 11a1$ 的 Tamagawa 因子与挠群阶（$5$）；(3) 中：验证 $37a1$ 的 $L(E, 1) = 0$ 并数值逼近 $L'(E,1)/\Omega_E \approx \widehat{h}((0,0))$；(4) 中：用 Weierstrass 预备定理证明 ${\mathbb{Z}}_p[[T]]$ 中任意非零元素可唯一分解为 $p^\mu \cdot \text{区分多项式} \cdot \text{单位}$；(5) 难：证明 Frey 曲线 $y^2 = x(x-a^p)(x+b^p)$ 在 $p\ge 5$ 时半稳定且模 $p$ 判别式为 $p$-次幂乘 $16$；(6) 编：验证 $p \le 100$ 下非正则素数 $(37, 59, 67)$ 与 ${\mathbb{Z}}[\zeta_p]$ 类群 $p$-部分指标。
