# 附录 B 原著蓝本与跨卷接口

本附录汇集自第十卷《超级计算数学》解耦迁入的高维概率、随机矩阵、现代统计推断与极小极大统计学习开放获取原典与跨卷接口矩阵；测度概率、鞅论、随机分析及各扩充编文献随扩写持续补充。

## 高维概率、随机矩阵与统计学习核心原典

1. **[Vershynin HDP]** Roman Vershynin，*High-Dimensional Probability*（2nd ed.，UCI 主页）——Ch. 2–5 亚高斯/次指数、JL 引理与随机矩阵非渐近奇异值界（第 4 章；压缩感知部分见卷十·附录 B）。
2. **[Tropp Matrix]** Joel A. Tropp，*An Introduction to Matrix Concentration Inequalities*（`arXiv:1501.01571`）——Ch. 1、3、6 矩阵矩母函数、Lieb 凹性与矩阵 Bernstein 不等式（第 4 章）。
3. **[Tao RMT]** Terence Tao，*Topics in Random Matrix Theory*（AMS GSM 132 作者草稿）——Ch. 2 Wigner 半圆律、矩法与 Marchenko–Pastur 谱极限（第 4 章）。
4. **[Duchi InfoStat]** John Duchi，*Information Theory, Learning, and Statistics*（斯坦福作者主页）——Ch. 3、5 指数族、Fisher 信息与 M-估计（第 5 章）；Ch. 2、4、9 $f$-散度、Le Cam/Fano/Assouad 极小极大下界（第 6 章；凸对偶附录见卷十·附录 B）。
5. **[Bach LTFP]** Francis Bach，*Learning Theory from First Principles*（ENS / Inria 作者主页）——Ch. 8 稀疏高维回归（第 5 章）；Ch. 4、15 Rademacher 与泛化界（第 6 章；RKHS 与 NTK 见卷十·附录 B）。
6. **[SSBD UML]** Shai Shalev-Shwartz & Shai Ben-David，*Understanding Machine Learning*（HUJI 作者主页）——Ch. 6、26 VC 维、Sauer–Shelah 引理、Rademacher 复杂度与 PAC–Bayes（第 6 章）。

## 已迁入章节原著溯源与跨卷接口矩阵




**表 B.1：自第十卷迁入章节的原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 数值镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 4 章 集中不等式、高维几何与随机矩阵 | Vershynin HDP Ch. 2–5；Tropp Matrix Ch. 1、3、6；Tao RMT Ch. 2 | Python：Wigner 半圆律与 Marchenko–Pastur 理论密度拟合 + JL 保距与矩阵 Bernstein 尾界；重尾无亚指数尾 | 调用卷九·第 1 章 Catalan 配对与卷九·第 4 章概率方法；奠基卷十·第 4、6、17 章与本卷第 5–6 章 |
| 第 5 章 现代数理统计推断、高维估计与信息几何 | Duchi InfoStat Ch. 3、5；Bach LTFP Ch. 8；Vershynin HDP Ch. 10 | Python：高斯自然梯度 vs 欧氏梯度 + 高维 Lasso $\sqrt{s\log d/n}$ 标度 + $d=10$ James–Stein 风险 | 调用卷五·第 4 章黎曼度规与卷十·第 11 章凸共轭；衔接本卷第 6 章极小极大下界 |
| 第 6 章 信息论极小极大下界与统计学习理论 | Duchi InfoStat Ch. 2、4、9；SSBD UML Ch. 6、26；Bach LTFP Ch. 4、15 | Python：高维均值估计经验风险 vs Fano 下界斜率 + Rademacher 与 PAC–Bayes 界对比；良性过拟合打破一致界 | 调用卷九·第 17 章 Shannon 熵；奠基卷十·第 17 章泛化理论反思 |
