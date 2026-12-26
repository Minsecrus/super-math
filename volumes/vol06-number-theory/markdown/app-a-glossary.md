# 附录 A 数论核心术语中英对照速查词典

本附录按编章脉络收录第六卷全部六编（第 1–20 章）的核心术语中英对照、数学定义、关键结论与计算/反例提示。

## 代数数论、局部域与类域论（第 1、10 章）




**表 A.1：代数数论、局部域与类域论核心术语速查表（第 1、10 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Lean 4 / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| Dedekind 整环与类群 | Dedekind Domain / Class Group | Noether、整闭、维数 $1$；非零理想唯一分解；Minkowski 界给 $h_K < \infty$，单位群 ${\mathcal{O}}_K^\times \cong \mu_K \times {\mathbb{Z}}^{r+s-1}$ | `IsDedekindDomain`；$\operatorname{Cl}({\mathbb{Q}}(\sqrt{-5})) \cong {\mathbb{Z}}/2$，$6=2\cdot 3=(1+\sqrt{-5})(1-\sqrt{-5})$ |
| Dedekind–Kummer 与 Hilbert 分歧 | Dedekind–Kummer / Hilbert Ramification | $1 \to I_{\mathfrak{P}} \to D_{\mathfrak{P}} \to \operatorname{Gal}(\kappa_{\mathfrak{P}}/\kappa_{\mathfrak{p}}) \to 1$，$G_0 \trianglerighteq G_1 \trianglerighteq \cdots$ 刻画驯/野分歧；$f\bmod p$ 无重因子时，其因子次数给 $\operatorname{Frob}_{\mathfrak{P}}$ 轮换型 | SymPy `factor_list(f, modulus=p)`；$p\mid[{\mathcal{O}}_K:{\mathbb{Z}}[\alpha]]$ 时判据失效 |
| $p$ 进数与 Hensel 引理 | $p$-adic Numbers / Hensel's Lemma | $f\in{\mathbb{Z}}_p[X],\ a\in{\mathbb{Z}}_p$，$\|f(a)\|_p < \|f'(a)\|_p^2$ 时 Newton 迭代收敛到 $\|x-a\|_p<\|f'(a)\|_p$ 内的唯一根；Ostrowski 定理分类 ${\mathbb{Q}}$ 上全部绝对值 | `PadicInt`；Selmer 三次型局部可解而整体不可解 |
| Adèle、Idèle 与强逼近 | Adèles / Idèles / Strong Approximation | ${\mathbb{A}}_K = \prod'_v (K_v, {\mathcal{O}}_v)$ 局部紧，${\mathbb{A}}_K/K$ 与 $C_K^1$ 紧；乘积公式 $\prod_v \|x\|_v=1$ 与去除单素点强逼近 | 支撑 Adèle 调和分析、Tate 论文与 Arakelov/ATG 丛 |
| Tate 学位论文 | Tate's Thesis | ${\mathbb{A}}_K$ 上 Schwartz–Bruhat 函数 Poisson 求和证明 Hecke $L(s,\chi)$ 解析延拓与函数方程 | 局部 $\zeta$-积分自然分解出阿基米德 $\Gamma$-因子与局部根数 |
| Tate–Nakayama 与局部类域论 | Tate–Nakayama / Local CFT | 非阿基米德局部域上 $\operatorname{inv}_K\colon \operatorname{Br}(K)\xrightarrow{\sim}{\mathbb{Q}}/{\mathbb{Z}}$；互反映射 $K^\times \hookrightarrow \operatorname{Gal}(K^{\mathrm{ab}}/K)$ 将范数子群一一对应于有限阿贝尔扩张 | Lubin–Tate 形式群显式构造完全分歧部 $K_\pi$，与 $K^{\mathrm{ur}}$ 合成 $K^{\mathrm{ab}}$ |
| 整体 Artin 互反律与 ABHN 正合列 | Global Artin Reciprocity / ABHN | $\theta_K\colon C_K = {\mathbb{A}}_K^\times/K^\times \to \operatorname{Gal}(K^{\mathrm{ab}}/K)$；$0\to\operatorname{Br}(K)\to\bigoplus_v\operatorname{Br}(K_v)\to{\mathbb{Q}}/{\mathbb{Z}}\to 0$ | 推导出 Hilbert 类域、主理想定理与全局 Kronecker–Weber 定理 |
| Chebotarev 密度定理 | Chebotarev Density Theorem | 伽罗瓦扩张中 $\operatorname{Frob}_{\mathfrak{p}}$ 落入共轭类 $C$ 的素理想 Dirichlet 密度等于 $\|C\|/\|G\|$ | 借助 Brauer 诱导归约到阿贝尔 Hecke $L$-函数非零性；例 $S_3$ 密度 $1/6, 1/2, 1/3$ |

## 解析数论、筛法与自守谱论（第 2、11–13 章）




**表 A.2：解析数论、Dirichlet $L$-函数与零点密度核心术语（第 2、11 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Chebyshev 函数、PNT 与显式公式 | Chebyshev Functions / PNT / Explicit Formula | $\psi_0(x)=x-\sum_\rho x^\rho/\rho-\ln(2\pi)-\frac{1}{2}\ln(1-x^{-2})$；Newman 陶伯定理推 $\pi(x)\sim\operatorname{Li}(x)$ | Borwein 加速追踪零点；$\pi(x)-\operatorname{Li}(x)$ 无穷多次变号 |
| 原特征、Gauss 和与 Pólya–Vinogradov | Primitive Character / Gauss Sum / Pólya–Vinogradov | 原特征 $\chi\pmod q$（$q>1$）满足 $\|\tau(\chi)\|=\sqrt{q}$；特征和 $\left\|\sum_{M<n\le M+N}\chi(n)\right\|\ll \sqrt{q}\ln q$ | 非原特征须先诱导至导子 $q^*$，否则函数方程与 Gauss 和模长失真 |
| Landau–Siegel 零点与 Siegel/Linnik 定理 | Landau–Siegel Zero / Siegel / Linnik | 导子 $\le Q$ 的非平凡实原特征中至多一个有零点 $\beta_1>1-c/\ln Q$（$Q\ge3$）；Siegel：$L(1,\chi)\gg_\varepsilon q^{-\varepsilon}$；$(a,q)=1$ 时 Linnik 界 $p(a,q)\ll q^L$ | Siegel 常数非有效；Deuring–Heilbronn 排斥现象缓解异常零点影响 |
| 零点密度、Vaughan 与 Bombieri–Vinogradov | Zero Density / Vaughan / Bombieri–Vinogradov | $N(\sigma,T,\chi)$ 控制非平凡零点稀疏度；Vaughan 恒等式分解 $\Lambda(n)$ 为 I/II 型和，导出模 $q\le x^{1/2}/(\ln x)^B$ 平均 GRH | 分布水平 $\theta=1/2$ 是大筛法与有界素数间隔的经典基石 |
| 临界线矩与 Montgomery 对偶关联 | Critical-Line Moments / Pair Correlation | 猜想 $\int_0^T\|\zeta(\tfrac{1}{2}+it)\|^{2k}\,\mathrm{d} t\sim c_k T(\ln T)^{k^2}$；猜想归一化近邻间距服从 GUE 极限分布，Wigner 公式给出近似 | 仅 $k=1,2$ 已知渐近主项；高阶矩由 Keating–Snaith 随机矩阵公式预测 |




**表 A.3：筛法理论、圆法与自守形式谱论核心术语（第 12–13 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Brun 纯筛与 Selberg 奇偶性障碍 | Brun's Pure Sieve / Parity Barrier | 截断容斥证孪生素数倒数和收敛；仅凭同余分布信息无法区分素数因子个数奇偶（$\Lambda^\pm$ 权重退化） | 线性筛上界比真值多因子 $2$，单纯筛法无法直接证明孪生素数猜想 |
| Selberg $\Lambda^2$-筛与大筛法 | Selberg $\Lambda^2$-Sieve / Large Sieve | 二次型极小化 $\lambda_d$ 得筛上界主项 $X/G(z)$；解析大筛法 $\sum_{q\le Q}\sum_{\chi^*}\|\sum a_n\chi(n)\|^2\le(N+Q^2)\sum\|a_n\|^2$ | 算术大筛法即 Montgomery 筛；对偶原理将指数和转化为模素数筛去 |
| 容许 $k$-元组与 Maynard–Tao 筛 | Admissible $k$-Tuple / Maynard–Tao | 每素数至少漏掉一个剩余类；多维光滑权 $F(t_1,\dots,t_k)$ 突破 GPY 一维天花板，对充分大的 $k$ 得 $M_k>\ln k-2\ln\ln k-2$ | $k=50$ 容许元组直径 $246$ 配合扩大支集的筛权导出 $\liminf(p_{n+1}-p_n)\le 246$，增大 $k$ 可给出任意 $m$ 重有界间隔 |
| 圆法、Weyl 微分与奇异级数 | Circle Method / Weyl Differencing / Singular Series | 将计数表示为 $[0,1]$ 积分并拆为主弧 $\mathfrak{M}$ 与次弧 $\mathfrak{m}$；主弧产出局部密度之积 $\mathfrak{S}(N)$ 与奇异积分 $\mathfrak{J}(N)$ | Vinogradov 三素数定理对充分大奇整数成立；偶哥德巴赫因次弧误差尚不能闭合 |
| Maass 形式与 Roelcke–Selberg 谱分解 | Maass Form / Roelcke–Selberg | 双曲拉普拉斯 $\Delta=-y^2(\partial_x^2+\partial_y^2)$ 特征函数；$L^2(\mathrm{SL}_2({\mathbb{Z}})\backslash\mathbb{H})$ 分解为常数、Maass 尖点波与 Eisenstein 连续谱 | Selberg 特征值猜想预言同余子群 $\lambda_1\ge 1/4$（无例外特征值） |
| Kloosterman 和与 Kuznetsov/Selberg 迹公式 | Kloosterman Sum / Kuznetsov | $S(m,n;c)=\sum_{x\bar x\equiv 1}e((mx+n\bar x)/c)$ 满足 Weil 界 $\|S\|\le d(c)\sqrt{c\gcd(m,n,c)}$；迹公式连通谱侧特征值与几何侧闭测地线/Kloosterman 和 | 比较 $S(1,1;p)/(2\sqrt{p})$ 随素数变化的样本与水平 Sato–Tate 猜想的半圆律；迹公式推出素测地线定理 |

## 算法数论、几何数论与丢番图逼近（第 4–9 章）




**表 A.4：算法数论与欧氏格核心术语速查表（第 4–6 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python / Rust 速查与反例提示 |
| --- | --- | --- | --- |
| Dedekind 判据与 HNF | Dedekind Criterion / Row HNF | ${\mathbb{Z}}[\alpha]$ 为 $p$-极大 $\iff \gcd(\bar F,\bar g,\bar h)=1$；行 HNF 由行格唯一确定 | SymPy `factor_list`；$p$ 整除指数时 $\bar f$ 分解失真 |
| Landau–Mignotte 与 LLL 分解 | Landau–Mignotte / LLL Factoring | $g\mid f\Rightarrow \\|g\\|_2\le 2^{\deg g}\\|f\\|_2$；LLL 在 $L_m$ 中多项式时间提取本原因子 | Hensel 提升的充分条件为 $p^{kd}>2^{5n^2/2}\\|f\\|_2^{2n}$ |
| Miller–Rabin 与 AKS | Miller–Rabin / AKS | 奇合数强伪素数率 $\le 1/4$；AKS 在 ${\mathbb{Z}}_N[X]/(X^r-1)$ 中确定性多项式判素 | Rust 12 基覆盖全 $64$ 位；Carmichael 数 $561$ 欺骗 Fermat |
| GNFS、BSGS 与指标演算 | GNFS / BSGS / Index Calculus | GNFS 达 $L_N[1/3,(64/9)^{1/3}]$；BSGS $O(\sqrt{m})$；指标演算对 ${\mathbb{F}}_p^\times$ 达 $L_p[1/2,\sqrt{2}]$ | 椭圆曲线群缺乏低高度因子基，免受指标演算攻击 |
| Gauss 2D 与 LLL 约简 | Gauss 2D / LLL Reduction | 二维达精确 $\lambda_1,\lambda_2$ 与 $\gamma_2=2/\sqrt{3}$；$\delta=3/4$ 时 LLL 首向量长度至多为 $2^{(n-1)/2}\lambda_1$，交换次数为 $O(n^2\log M)$ | 浮点 GS 漂移会破坏循环不变量；$\delta\in(1/4,1)$ |

## 几何数论进阶、二次型与丢番图逼近（第 7–9 章）




**表 A.5：第三编核心术语速查表（第 7–9 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python / SymPy 速查与反例提示 |
| --- | --- | --- | --- |
| Minkowski 第二定理与逐次极小 | Minkowski Second / Successive Minima | $\frac{2^n}{n!}\det\Lambda\le \lambda_1\cdots\lambda_n\operatorname{Vol}(K)\le 2^n\det\Lambda$；Banaszczyk $\lambda_1(\Lambda)\lambda_n(\Lambda^*)\le n$ | $5$ 维体心格达到 $\lambda_1=\cdots=\lambda_5=1$ 却只张成指数 $2$ 子格 |
| Siegel 引理与 Bombieri–Vaaler | Siegel / Bombieri–Vaaler Lemma | 欠定 $Ax=0$ 有非零整解满足 $\\|x\\|_\infty^{N-M}\le (NH)^M$；满行秩时右端可换为 $D(A)^{-1}\sqrt{\det(AA^\top)}$ | 指数比 $M/(N-M)$ 支撑 Roth/Baker 辅助多项式 |
| Cohn–Elkies 与 $E_8/\Lambda_{24}$ | Cohn–Elkies LP / $E_8$ / Leech | $f(0)=\widehat{f}(0)>0, f(\ge r)\le 0, \widehat{f}\ge 0\Rightarrow \delta_n\le(r/2)^n$；$\Delta_8=\pi^4/384,\ \Delta_{24}=\pi^{12}/12!$ | SciPy `linprog` 求解径向 Laguerre–Gaussian 规划 |
| Gauss 约化与偶幺模格 | Gauss Reduced Form / Even Unimodular | $\|b\|\le a\le c$ 对应 $\mathrm{SL}_2({\mathbb{Z}})$ 基本区域 $\mathcal{F}$；正定偶幺模格存在必有 $8\mid n$ | $E_8^2$ 与 $D_{16}^+$ 同 $\theta$-级数 $E_4^2$ 而非同构 |
| Hilbert 符号与 Hasse–Minkowski | Hilbert Symbol / Hasse–Minkowski | $\prod_v (a,b)_v = 1$；非退化二次型局部有解 $\iff$ 整体有解；推三/四平方和定理 | 勿漏 $p=2$ 分支；Selmer 三次曲线破坏局部–整体原理 |
| Siegel 质量公式 | Smith–Minkowski–Siegel Mass | $8\mid n$ 时 $m_n=\sum_{[L]\in\mathcal{E}_n}\|\operatorname{Aut}(L)\|^{-1}=\frac{\|B_{n/2}\|}{n}\prod_{j=1}^{n/2-1}\frac{\|B_{2j}\|}{4j}$ | $m_8=1/\|W(E_8)\|$；$m_{16}=\frac{1}{2\|W(E_8)\|^2}+\frac{1}{2^{15}16!}$ |
| Hurwitz、Roth 与 Baker | Hurwitz / Roth / Baker | $\|\alpha-p/q\|<(\sqrt{5}q^2)^{-1}$；代数无理数 $\mu(\alpha)=2$；非零对数线性型 $\|\Lambda\|>B^{-C}$ | Roth 非有效不能定界；$e^{\pi\sqrt{163}}\approx 640320^3+744$ |

## 椭圆曲线、模形式与算术几何前沿（第 3、14–16 章）




**表 A.6：椭圆曲线、高度机器、模性与 BSD 核心术语（第 3、14–15 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python / Lean 速查与反例提示 |
| --- | --- | --- | --- |
| 椭圆曲线群律、模形式与 Hecke 算子 | Elliptic Curve / Modular Form / Hecke | $E(k)\cong\operatorname{Pic}^0(E)$，Hasse 界 $\|a_p\|\le 2\sqrt{p}$；价公式给出 $\dim M_k$；$T_m T_n=\sum_{d\mid(m,n)}d^{k-1}T_{mn/d^2}$ | 导子 $11$ 曲线 $a_p$ 匹配 $\eta$-乘积；全模群的 $E_2$ 不是模形式 |
| Weil 高度机器与 Néron–Tate 高度 | Weil Height Machine / Néron–Tate | Northcott 有限性给出有界次数与高度点集有限；$\hat{h}(P)=\frac12\lim 4^{-n}h_x([2^n]P)$ 为 $E({\mathbb{Q}})\otimes{\mathbb{R}}$ 上正定二次型 | $\hat{h}(P)=0 \iff P\in E(K)_{\mathrm{tors}}$；高度差分支撑下降归纳 |
| Selmer 群、$\mathrm{III}$ 与 Cassels–Tate | Selmer Group / $\mathrm{III}$ / Cassels–Tate | $0\to E(K)/mE(K)\to\mathrm{Sel}^{(m)}(E/K)\to\mathrm{III}(E/K)[m]\to 0$；Cassels–Tate 配对表明若 $\|\mathrm{III}\|<\infty$ 则必为平方数 | 从 $2$-Selmer 群阶求秩还需确定 $\mathrm{III}[2]$ 的阶，单知 $\mathrm{III}$ 有限不够 |
| Faltings 定理与 Chabauty–Coleman | Faltings's Theorem / Chabauty–Coleman | 亏格 $g\ge 2$ 曲线仅有有限有理点（Faltings 模空间/同源证法与 Vojta 逼近证法）；若 $r<g$ 则 $p$-进积分给有效点数界 | Faltings 定理本身非有效，Chabauty–Coleman 在低秩情形可显式定出全点集 |
| Galois 形变、$R=\mathbb{T}$ 与 Ribet 降水平 | Galois Deformation / $R=\mathbb{T}$ / Ribet | Mazur 泛形变环 $R$ 与 Hecke 代数 $\mathbb{T}$ 由 Wiles 数值判准与 Taylor–Wiles 修补证同构；结合 Ribet 降水平导出费马大定理 | 模性定理等价于 $L(E,s)=L(f,s)$，是 $\mathrm{GL}_2$ Langlands 互反的典范实现 |
| BSD 猜想、Gross–Zagier 与 Kolyvagin | BSD / Gross–Zagier / Kolyvagin | $\operatorname{ord}_{s=1}L(E,s)=r$ 且首项系数由 $\Omega_E, R_E, \|\mathrm{III}\|, \prod c_p, \|E_{\mathrm{tors}}\|^2$ 决定；Heegner 点与 Euler 系统已证 $r_{\mathrm{an}}\le 1$ 时的秩等式与 $\mathrm{III}$ 有限性 | $11a1(r=0), 37a1(r=1), 389a1(r=2)$ 的 BSD 数值比均约为 $1$ |
| Arakelov 交截与 Iwasawa 主猜想 | Arakelov Intersection / Iwasawa Theory | 有限素点交截配以阿基米德 Green 函数得算术度数与算术 Riemann–Roch；${\mathbb{Z}}_p$-扩张类群由 $\Lambda\cong{\mathbb{Z}}_p[\![T]\!]$ 模特征理想刻画 | Iwasawa 主猜想将类群/Selmer 特征理想等同于 $p$-进 $L$-函数；$p=37,59,67$ 为不规则素数 |




**表 A.7：$p$-进 $L$-函数、$p$-进 Hodge 理论、类完美空间与 Shimura 簇（第 16 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Mahler 基、Amice 变换与 Kubota–Leopoldt | Mahler Basis / Amice / Kubota–Leopoldt | $C({\mathbb{Z}}_p,{\mathbb{Q}}_p)$ 以二项式多项式为正交基；用测度的 Mellin 变换插值带 Euler 因子的 $L(1-k,\chi\omega^{-k})$ | 由有界测度导出 Kummer 同余；模符号分布构造椭圆曲线 Mazur–Swinnerton-Dyer $L_p$ |
| Tate–Sen 与 Fontaine 周期环塔 | Tate–Sen / Fontaine Period Rings | $B_{\mathrm{HT}}=\mathrm{gr}^{\bullet}B_{\mathrm{dR}}$ 与 $B_{\mathrm{cris}}\subset B_{\mathrm{st}}\subset B_{\mathrm{dR}}$ 分层判定 Hodge–Tate、de Rham、半稳定与晶体表示 | 比较同构与棱镜上同调统一 $p$-进 étale、de Rham 与晶体上同调 |
| 类完美空间与倾斜等价 | Perfectoid Space / Tilting Equivalence | 类完美 Tate 环的倾斜 $R^\flat=\varprojlim_{x\mapsto x^p} R$（乘法逆极限，另定义加法）在混合特征与特征 $p$ 之间建立 étale 拓扑等价（几乎纯度定理） | 倾斜把特征 $0$ 几何问题化为特征 $p$ 问题，注意仅等价 étale 位而非所有整环结构 |
| 钻石、Fargues–Fontaine 与 Shimura 簇 | Diamond / Fargues–Fontaine / Shimura Variety | 钻石是特征 $p$ 类完美空间按 pro-étale 等价关系所取的层商；Hodge–Tate 周期映射把无限水平 Shimura 簇映入旗簇 | 钻石理论与 Fargues–Fontaine 曲线几何化局部 Langlands 对应 |

## 张量渐近谱与欧氏张量几何（第 17–18 章）




**表 A.8：张量渐近谱与欧氏张量几何核心术语速查表（第 17–18 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Strassen 预序半环与渐近秩/次秩 | Strassen Semiring / Asymptotic Rank | 张量直和与张量积在限制预序 $\le$ 下构成半环；渐近秩 $\underset{\sim}{\mathrm{R}}(T)=\lim \mathrm{R}(T^{\otimes n})^{1/n}$ 与渐近次秩 $\underset{\sim}{\mathrm{Q}}(T)$ | 矩阵乘法指数 $\omega=\log_2\underset{\sim}{\mathrm{R}}(\langle 2,2,2\rangle)$；单次秩非乘性，须取渐近极限 |
| 渐近谱对偶定理 | Asymptotic Spectrum Duality | $\Delta(S)$ 为单调半环同态构成的紧 Hausdorff 空间；$a\lesssim b \iff \forall\phi\in\Delta(S),\, \phi(a)\le\phi(b)$ | 将渐近不等式转化为紧空间上的逐点比较；图论特例给出 Shannon 容量与 Lovász $\vartheta$ |
| 支撑泛函、量子泛函与通用谱点 | Support / Quantum Functionals / Universal Points | 支撑泛函 $\zeta^\theta$ 对斜交/紧张量达紧界；复张量上/下量子泛函 $F^\theta, F_\theta$ 位于 $\Delta(\mathcal{T})$ 中，给出通用谱点 | 量子 Sinkhorn 迭代实算 $W$-态与 $\mathrm{GHZ}$ 态的谱值分离（$1.8899$ vs $2.0$） |
| 复张量渐近谱连通性 | Connectedness of Asymptotic Spectrum | 复张量渐近谱 $\Delta(\mathcal{T}_{{\mathbb{C}}})$ 道路连通且可缩，排除了孤立不连通分支 | 将谱点在不可约张量上的几何平均延拓，构造到展平秩的收缩同伦 |
| GIT 矩映射、容量与 Kempf–Ness | Moment Map / Tensor Capacity / Kempf–Ness | 轨道范数下确界 $\operatorname{cap}(T)=\inf_{g\in\mathrm{SL}}\\|g\cdot T\\|$ 由边缘密度矩阵均衡条件刻画，对数范数在对称空间上测地凸 | $W$-态轨道闭包含零点故 $\operatorname{cap}(W)=0$，而 $\mathrm{GHZ}$ 态容量为 $\sqrt{2}$ |
| 谱平坦空间与 $\mathrm{CAT}(0)$ 曲率 | Spectrally Flat Space / $\mathrm{CAT}(0)$ | 完备测地谱空间满足 $\mathrm{CAT}(0)$，谱价格沿测地线联合凸，测地线唯一且满足扩张控制 | 为高维凸体定价与算术斜率推广提供无正曲率阻碍的度量舞台 |
| 高斯平均宽度与定价律 | Gaussian Mean Width / Pricing Law | $w_G(K)=\mathbb{E}[\sup_{x\in K}\langle g,x\rangle]$；谱平坦空间上共享 $q$ 个标签的对角张量价格为 $\sqrt{2\pi}\,w_G(\operatorname{conv} S)\log_2 q$ | 配合 Urysohn、Blaschke–Santaló 与 John 椭球导出矩阵乘法与交叉分解定量界 |

## 算术张量几何与前沿应用（第 19–20 章）




**表 A.9：算术张量几何（ATG）及 Schanuel/Vojta/Lean 4 审计核心术语（第 19–20 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python / Lean 4 速查与反例提示 |
| --- | --- | --- | --- |
| Adèle Hermite 向量丛与 HN 滤过 | Adelic Hermitian Bundle / HN Filtration | 数域向量空间赋全部素点范数；Harder–Narasimhan 典范滤过给出凹斜率多边形与最大/最小斜率 $\widehat{\mu}_{\max}, \widehat{\mu}_{\min}$ | 乘积公式平衡有限 Smith 因子与无穷远 Frobenius 范数 |
| 置位张量与 Adèle 比较定理 | Placed Tensor / Adelic Comparison | 对带有全部素点范数的置位张量，有限素点退化损失受控于阿基米德平均宽度与平面谱泛函双误差线容量下界 | 将欧氏张量定价直接翻译为全局算术高度控制 |
| Hodge 滤过与同时 Adèle 比较 | Hodge Filtration / Simultaneous Comparison | 结合滤过度量归一化对数体积与同时 Adèle 比较，导出 Newton 截断高度不等式 | 统一编码多素点与阿基米德 Hodge 滤过信息 |
| 张量斜率不等式与张量 Siegel 引理 | Tensor Slope Inequality / Tensor Siegel | Bost–Chen 界控制张量生成的线子丛。对约束映射的核应用 Minkowski 定理可得张量 Siegel 引理 | 秩为 $q$ 时，张量所生成的饱和线子丛的规范化度数上界比两因子最大斜率之和低 $\frac12\ln q$ |
| 复与 $p$-进 Schanuel 猜想 | Complex / $p$-adic Schanuel Conjecture | 猜想 ${\mathbb{Q}}$-线性无关复数 $z_1,\dots,z_n$ 满足 $\operatorname{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(z_1,\dots,z_n,e^{z_1},\dots,e^{z_n})\ge n$；另讨论 $p$-进指数收敛盘内的满秩点有限性 | 复 Schanuel 猜想蕴含 $e,\pi$ 代数无关与四指数猜想；Python 验证 $5$-进不动点高精度迭代 |
| 有效截断 Vojta 与强 Bombieri–Lang | Truncated Vojta / Strong Bombieri–Lang | 假设有效截断 Vojta 不等式，用截断计数与对数根判别式控制高度；另讨论强 Bombieri–Lang 猜想 | 串联 $abc$ 质量指标（极值 $q\approx 1.6299$）与有效 Mordell，讨论无 Siegel 零点和弱 BSD 所需的额外条件 |
| 零公理泄露四级审计协议 | Zero-Axiom Leakage / Spec-Drift Audit | Lean 4 形式化核验须依次通过编译通过、`#print axioms` 零非标准公理、声明等价防漂移与端到端依赖图闭合 | 严防 `sorry`、隐藏自定义公理或被弱化定义造成的“假定理通过” |
