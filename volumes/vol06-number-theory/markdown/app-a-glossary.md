# 附录 A 数论核心术语中英对照速查词典

本附录收录第六卷第一至三编（第 1–9 章）核心术语（另含后续第 10、14–16 章规划词条）。后续各编词条随扩写持续补充。

## 代数数论与局部域（第 1、9、10 章）




**表 A.1：代数数论与局部域核心术语速查表**


| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| Dedekind 整环 | Dedekind Domain | Noether、整闭、维数 $1$；非零理想唯一分解为素理想之积 | `IsDedekindDomain`；$6 = 2 \cdot 3 = (1+\sqrt{-5})(1-\sqrt{-5})$ |
| 类群与单位定理 | Class Group / Unit Theorem | Minkowski 界给出 $h_K < \infty$；${\mathcal{O}}_K^\times \cong \mu_K \times {\mathbb{Z}}^{r+s-1}$ | `ClassGroup`；$\operatorname{Cl}({\mathbb{Q}}(\sqrt{-5})) \cong {\mathbb{Z}}/2$ |
| 连分数、Roth 与 Lindemann–Weierstrass | Continued Fractions / Roth / Lindemann–Weierstrass | 二次无理数连分数周期；Roth：代数无理数仅有有限个 $\|\alpha - p/q\| < q^{-2-\varepsilon}$；互异代数数 $\alpha_i$ 使 $e^{\alpha_i}$ 在 ${\overline{\mathbb{Q}}}$ 上线性无关 | 推出 $e, \pi$ 超越与化圆为方不可解；Thue 方程仅有有限整数解 |
| Dedekind–Kummer、Hilbert 分歧与循环型 | Dedekind–Kummer / Hilbert Ramification / Cycle-Type | $1 \to I_{\mathfrak{P}} \to D_{\mathfrak{P}} \to \operatorname{Gal}(\kappa_{\mathfrak{P}}/\kappa_{\mathfrak{p}}) \to 1$，$G_0 \trianglerighteq G_1 \trianglerighteq \cdots$ 刻画驯/野分歧；Dedekind：$f \bmod p$ 因子次数给出 $\operatorname{Frob}_{\mathfrak{P}}$ 轮换型 | SymPy `factor_list(f, modulus=p)`；$D_{\mathfrak{P}}$ 恒可解 |
| $p$ 进数与 Hensel 引理 | $p$-adic Numbers / Hensel's Lemma | $\|f(a)\|_p < \|f'(a)\|_p^2 \Rightarrow$ Newton 迭代收敛到唯一的根 | `PadicInt`；Selmer 三次型局部可解而整体不可解 |
| Adèle、Idèle、Tate 论文与 Brauer–Manin | Adèles / Idèles / Tate's Thesis / Brauer–Manin | ${\mathbb{A}}_K = \prod'_v (K_v, {\mathcal{O}}_v)$ 局部紧且 ${\mathbb{A}}_K/K, C_K^1$ 紧；Tate 论文以 Adèle Fourier 分析证 $\zeta_K, L(s,\chi)$ 函数方程；$X(K) \subseteq X({\mathbb{A}}_K)^{\operatorname{Br}}$ | Brauer–Manin 障碍解释 Selmer 曲线局部–整体失效；Skorobogatov 曲面表明障碍未必完全 |

## 椭圆曲线、模形式与算术几何（第 3、14–16 章）




**表 A.2：椭圆曲线、模形式与算术几何核心术语速查表**


| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| 椭圆曲线群律与 $j$-不变量 | Group Law / $j$-invariant | $E(k) \cong \operatorname{Pic}^0(E)$；$j = 1728 \cdot 4a^3/(4a^3 + 27b^2)$ | $j$ 相同仅说明在 $\bar k$ 上同构（扭曲） |
| Mordell–Weil 定理与 Hasse 界 | Mordell–Weil Theorem / Hasse Bound | $E(K)$ 有限生成；$\|\#E({\mathbb{F}}_q) - q - 1\| \le 2\sqrt q$ | Python 实现群律并求点的阶 |
| 阿贝尔簇、复乘与 Faltings 定理 | Abelian Variety / Complex Multiplication / Faltings | 真连通光滑群概形（群律自动交换），复情形为带 Riemann 形式的紧复环面；CM 即 $\operatorname{End}(E) \supsetneq {\mathbb{Z}}$；Faltings：数域上亏格 $g \ge 2$ 曲线仅有有限有理点 | CM 椭圆曲线的 $j$-不变量生成虚二次域的 Hilbert 类域；Faltings 原证依赖 Tate 猜想与 Shafarevich 猜想 |
| 模形式与 Hecke 算子 | Modular Form / Hecke Operator | 价公式给出 $\dim M_k(\mathrm{SL}_2({\mathbb{Z}}))$；$T_mT_n = \sum_{d \mid (m,n)} d^{k-1}T_{mn/d^2}$ | 权 $2$ 的 Eisenstein 级数不是模形式 |
| 模性定理与 Langlands 纲领 | Modularity Theorem / Langlands Program | $L(E, s) = L(f, s)$，$f$ 为水平 $N$ 的新形式；$\mathrm{GL}_1$ 情形即 Artin 互反律 | 导子 $11$：$a_p$ 与 $q\prod(1-q^n)^2(1-q^{11n})^2$ 的系数吻合 |
| Iwasawa、$p$-进 Hodge 与 Shimura 簇 | Iwasawa / $p$-adic Hodge / Shimura Variety | ${\mathbb{Z}}_p$-扩张类群由 $\Lambda \cong {\mathbb{Z}}_p[\![T]\!]$ 模控制，$e_n = \mu p^n + \lambda n + \nu$；Fontaine 周期环与类完美空间倾斜等价；Shimura 簇 $G({\mathbb{Q}})\backslash(X \times G({\mathbb{A}}_{{\mathbb{Q}},f})/K)$ 几何实现 Langlands 对应 | Iwasawa 主猜想将特征理想等同于 $p$-进 $L$-函数；$G = \mathrm{GSp}_{2g}$ 给出 Siegel 模簇 |

## 解析、算法与几何数论（第 2、4–6 章）




**表 A.3：解析、算法与几何数论核心术语速查表**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python / Rust 速查与反例提示 |
| --- | --- | --- | --- |
| Chebyshev 函数与素数定理 | Chebyshev Functions / PNT | $\vartheta(x)=\sum_{p\le x}\ln p$，$\psi(x)=\sum_{n\le x}\Lambda(n)$；Newman 陶伯定理推 $\pi(x)\sim\operatorname{Li}(x)\sim x/\ln x$ | Borwein 加速求零点；$\pi(x)<\operatorname{Li}(x)$ 在 Skewes 数之前反转 |
| 显式公式与 Dirichlet $L$-函数 | Explicit Formula / Dirichlet $L$-Function | $\psi_0(x)=x-\sum_\rho x^\rho/\rho-\ln(2\pi)-\frac{1}{2}\ln(1-x^{-2})$；$L(1+it,\chi)\neq 0$ 导出等差数列素数密度 | 实非主特征需用 Landau 论证而非三角恒等式 |
| Dedekind 判据与 HNF | Dedekind Criterion / Row HNF | ${\mathbb{Z}}[\alpha]$ 为 $p$-极大 $\iff \gcd(\bar F,\bar g,\bar h)=1$；行 HNF 由行格唯一确定 | SymPy `factor_list`；$p$ 整除指数时 $\bar f$ 分解失真 |
| Landau–Mignotte 与 LLL 分解 | Landau–Mignotte / LLL Factoring | $g\mid f\Rightarrow \\|g\\|_2\le 2^{\deg g}\\|f\\|_2$；LLL 在 $L_m$ 中多项式时间提取本原因子 | Hensel 提升须升至 $p^{kd}>2^{5n^2/2}\\|f\\|_2^{2n}$ |
| Miller–Rabin 与 AKS | Miller–Rabin / AKS | 奇合数强伪素数率 $\le 1/4$；AKS 在 ${\mathbb{Z}}_N[X]/(X^r-1)$ 中确定性多项式判素 | Rust 12 基覆盖全 $64$ 位；Carmichael 数 $561$ 欺骗 Fermat |
| GNFS、BSGS 与指标演算 | GNFS / BSGS / Index Calculus | GNFS 达 $L_N[1/3,(64/9)^{1/3}]$；BSGS $O(\sqrt{m})$；指标演算对 ${\mathbb{F}}_p^\times$ 达 $L_p[1/2,\sqrt{2}]$ | 椭圆曲线群缺乏低高度因子基，免受指标演算攻击 |
| Gauss 2D 与 LLL 约简 | Gauss 2D / LLL Reduction | 二维达精确 $\lambda_1,\lambda_2$ 与 $\gamma_2=2/\sqrt{3}$；LLL 输出 $2^{(n-1)/2}$ 近似短基且 $O(n^2\log M)$ 交换 | 浮点 GS 漂移会破坏循环不变量；$\delta\in(1/4,1)$ |

## 几何数论进阶、二次型与丢番图逼近（第 7–9 章）




**表 A.4：第三编核心术语速查表（第 7–9 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| Minkowski 第二定理与逐次极小 | Minkowski Second / Successive Minima | $\frac{2^n}{n!}\det\Lambda\le \lambda_1\cdots\lambda_n\operatorname{Vol}(K)\le 2^n\det\Lambda$；Banaszczyk $\lambda_1(\Lambda)\lambda_n(\Lambda^*)\le n$ | $5$ 维体心格达到 $\lambda_1=\cdots=\lambda_5=1$ 却只张成指数 $2$ 子格 |
| Siegel 引理与 Bombieri–Vaaler | Siegel / Bombieri–Vaaler Lemma | 欠定 $Ax=0$ 存在 $\\|x\\|_\infty\le (NH)^{M/(N-M)}$；几何强化版替换 $NH$ 为 $D(A)^{-1}\sqrt{\det(AA^\top)}$ | 指数比 $M/(N-M)$ 支撑 Roth/Baker 辅助多项式 |
| Cohn–Elkies 与 $E_8/\Lambda_{24}$ | Cohn–Elkies LP / $E_8$ / Leech | $f(0)=\widehat{f}(0)>0, f(\ge r)\le 0, \widehat{f}\ge 0\Rightarrow \delta_n\le(r/2)^n$；$\Delta_8=\pi^4/384,\ \Delta_{24}=\pi^{12}/12!$ | SciPy `linprog` 求解径向 Laguerre–Gaussian 规划 |
| Gauss 约化与偶幺模格 | Gauss Reduced Form / Even Unimodular | $\|b\|\le a\le c$ 对应 $\mathrm{SL}_2({\mathbb{Z}})$ 基本区域 $\mathcal{F}$；正定偶幺模格存在必有 $8\mid n$ | $E_8^2$ 与 $D_{16}^+$ 同 $\theta$-级数 $E_4^2$ 而非同构 |
| Hilbert 符号与 Hasse–Minkowski | Hilbert Symbol / Hasse–Minkowski | $\prod_v (a,b)_v = 1$；非退化二次型局部有解 $\iff$ 整体有解；推三/四平方和定理 | 勿漏 $p=2$ 分支；Selmer 三次曲线破坏局部–整体原理 |
| Siegel 质量公式 | Smith–Minkowski–Siegel Mass | $m_n=\sum_{[L]\in\mathcal{E}_n}\|\operatorname{Aut}(L)\|^{-1}=\frac{\|B_{n/2}\|}{n}\prod_{j=1}^{n/2-1}\frac{\|B_{2j}\|}{4j}$ | $m_8=1/\|W(E_8)\|$；$m_{16}=\frac{1}{2\|W(E_8)\|^2}+\frac{1}{2^{15}16!}$ |
| Hurwitz、Roth 与 Baker | Hurwitz / Roth / Baker | $\|\alpha-p/q\|<(\sqrt{5}q^2)^{-1}$；代数无理数 $\mu(\alpha)=2$；对数线性型 $\|\Lambda\|>B^{-C}$ | Roth 无效不能定界；$e^{\pi\sqrt{163}}\approx 640320^3+744$ |
