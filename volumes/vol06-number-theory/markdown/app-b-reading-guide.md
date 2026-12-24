# 附录 B 原著蓝本与跨卷接口

本附录汇集第六卷第一至三编（第 1–9 章）依据的开放获取原典与跨卷接口矩阵；第 10–20 章参考原典随扩写持续补充。

## 代数数论与算术几何核心原典

1. **[Milne ANT]** J.S. Milne，*Algebraic Number Theory*——第 1 章整数环、Dedekind 整环、类数有限、单位定理与局部域（另支撑卷四·第 7、17 章分圆 Frobenius 与整基分解算法）。
2. **[Milne CFT]** J.S. Milne，*Class Field Theory*——第 1、10 章类域论陈述与互反律（Brauer 群与群上同调接口见卷四·第 4–6 章）。
3. **[Conrad Blurbs]** Keith Conrad，UConn 讲义——理想唯一分解、Hensel 引理、Ostrowski 定理、${\mathbb{Q}}_p$ 展开与局部–整体原理（第 1 章）。
4. **[Clark QF]** Pete L. Clark，*Quadratic Forms*（III–IV）——离散赋值域与整体域上的二次型、Hilbert 符号与 Hasse 原理（第 1、8 章）。
5. **[Milne EC]** J.S. Milne，*Elliptic Curves*（1st ed.）——第 3 章群律、挠点、复椭圆曲线、Selmer 群、高度、有限域上的椭圆曲线与 BSD 猜想（Bézout 与点数接口亦服务卷四·第 11–12 章）。
6. **[Milne MF]** J.S. Milne，*Modular Functions and Modular Forms*——第 3 章基本区域、模形式与 Hecke 算子。
7. **[Stein MF]** William A. Stein，*Modular Forms, a Computational Approach*（作者网站 OA）——第 3 章模形式、Eisenstein 级数、Hecke 算子与维数公式。
8. **[Frenkel]** Edward Frenkel，*Langlands Program, Trace Formulas, and their Geometrization*（`arXiv:1202.2110`）——第 3 章 Langlands 纲领与几何化的概述。
9. **[Shoup NTB]** Victor Shoup，*A Computational Introduction to Number Theory and Algebra*（2nd ed.）——第 4–5 章 HNF、结式、Miller–Rabin、Tonelli–Shanks 与离散对数。
10. **[AKS]** Agrawal, Kayal & Saxena，*PRIMES Is in P*（IIT Kanpur OA）——第 5 章确定性多项式素性检验与小阶数界。
11. **[Regev / Peikert]** Oded Regev，*Lattices in Computer Science*；Chris Peikert，*A Decade of Lattice Cryptography*——第 6 章欧氏格、Minkowski 与 LLL 约简（LWE/FHE 应用见卷九·第 19 章）。
12. **[Aliev–Henk / Clark GON]** Iskander Aliev & Martin Henk，*Minkowski's Successive Minima in Convex and Discrete Geometry*（`arXiv:2304.00120`）；Pete L. Clark，*Abstract Geometry of Numbers: Linear Forms*（`arXiv:1405.2119`）——第 7 章逐次极小与 Siegel 引理。
13. **[Cohn–Elkies / Cohn 2016]** Henry Cohn & Noam Elkies，*New Upper Bounds on Sphere Packings I*（`arXiv:math/0110009`）；Henry Cohn，*A Conceptual Breakthrough in Sphere Packing*（`arXiv:1611.01685`）——第 7 章 Fourier 规划界与 $E_8/\Lambda_{24}$ 魔法函数机制。

## 已迁入章节原著溯源与跨卷接口矩阵




**表 B.1：第一至三编（第 1–9 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 1 章 Dedekind 整环、局部域与代数数论 | Milne ANT Ch. 1–7；Conrad（理想分解、Hensel、Ostrowski、${\mathbb{Q}}_p$ 展开、局部–整体）；Clark QF III–IV；Gathmann CA Ch. 12–13；Milne CFT 导言与 Ch. V–VI | SymPy：约化型计数类数、Newton 提升；Lean：Hensel 塔前几层；Selmer 三次型局部处处可解而整体无解 | 调用卷三·第 8 章 $\zeta$ 与素数定理；输出至本卷第 3 章与卷九·第 16 章 |
| 第 2 章 素数定理、无零点区域与显式公式 | 承接卷三·第 8 章 $\Gamma/\zeta$ 解析延拓与 Hadamard 分解（Newman 陶伯定理、Perron 公式、Dirichlet $L$-函数） | Python：Borwein 加速追踪 $\zeta(\frac{1}{2}+it)$ 零点、$\pi(x)/\operatorname{Li}(x)$ 误差、$L(1,\chi_{-4})/L(1,\chi_{-3})$ 与 20 零点显式公式；Skewes 反转 | 调用卷三·第 4、8 章；输出至本卷第 1、3、11–12 章 |
| 第 3 章 椭圆曲线、模形式与 Langlands 纲领 | Milne EC Ch. II–V；Milne MF Part I §2, 4, 5；Stein MF Ch. 1–2, 6；Frenkel §1–4；Milne CFT 导言 | SymPy：导子 $11$ 曲线的 $a_p$ 与 $\eta$-乘积系数逐一吻合、Hasse 界；权 $2$ Eisenstein 级数不是模形式 | 调用卷三·第 8 章 $\wp$ 与 $\zeta$；输出至卷九·第 18 章椭圆曲线密码 |
| 第 4 章 数域算术与多项式时间分解 | Shoup NTB；Cohen 计算代数数论标准框架（Dedekind/Round 2、HNF、Landau–Mignotte、LLL 分解） | Python/SymPy：行 HNF 唯一性、Dedekind 判据、${\mathcal{O}}_K/2{\mathcal{O}}_K\cong{\mathbb{F}}_2^3$ 幂等元与 Hensel 提升；$p\mid [{\mathcal{O}}_K:{\mathbb{Z}}[\alpha]]$ 反例 | 调用卷四·第 9、17 章与本卷第 1、6 章；支撑第 5 章 GNFS |
| 第 5 章 素性判定、整数分解与离散对数 | Shoup NTB Ch. 4, 10–11, 15；AKS 2004 | Rust：12 基 64 位确定性 Miller–Rabin、Pollard-$\rho$、Tonelli–Shanks 与 Pohlig–Hellman；Carmichael 数 $561, 1729$ | 调用本卷第 1、3、4 章；与卷九·第 16、18 章双向对接 |
| 第 6 章 欧氏格、Minkowski 定理与 LLL 约简 | Regev Lattices Lect. 1–8；Peikert §2 | Python/NumPy：LLL 格基约简、8 维低密度背包破译与 Babai 最近平面恢复；浮点 GS 漂移与 $\delta$ 边界 | 承接本卷第 1 章 Minkowski；支撑第 4、7 章及卷九·第 19 章 LWE/FHE |
| 第 7 章 Minkowski 第二定理、Siegel 引理与球填充界 | Aliev–Henk；Clark GON；Cohn–Elkies；Cohn 2016 | Python/SciPy：5 维体心格指数 2 反例、Laguerre–Gaussian Cohn–Elkies LP 逼近 $E_8$ 密度与 $A_2/D_3/D_4$ 转移界核验 | 承接第 6 章；支撑第 8、9、14 章及卷九·第 19 章 |
| 第 8 章 二次型约化、Hasse–Minkowski 与 Siegel 质量公式 | Clark QF III–IV；经典二元型约化、Hilbert 符号与偶幺模格质量公式 | Python/SymPy：约化二元型枚举（$D=-23,-163$）、精确 Hilbert 符号（含 $p=2$）互反律与 $m_8,m_{16},m_{24}$ 验证 | 调用卷四·第 1 章与本卷第 1、2、3、7 章；通往第 10、13、14 章 |
| 第 9 章 连分数、Roth 定理、Baker 对数线性型与 Subspace 定理 | 丢番图逼近、Siegel 辅助多项式、Hermite–Lindemann 与 Baker 有效界 | Python/`decimal`：$d=61,109$ Pell 极小解、Markov 三元组、$e^{\pi\sqrt{163}}$ 近似整数与 $\sqrt[3]{2}/\pi$ 逼近品质扫描 | 调用第 7、8 章；通往第 14、19–20 章高度与 Vojta 路线 |
