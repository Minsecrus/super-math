# 第六卷《超级计算数学：逼近、数值、优化与高维随机》

> **Super Computational Mathematics: Approximation, Numerics, Optimization, and High-Dimensional Probability**

五编 20 章，主书 49 页，独立全解 11 页。全卷 120 题，180 条英中索引，60 段程序。配套语言为 Python（NumPy / SciPy / JAX）。

[主书 PDF](./超级计算数学.pdf)　·　[全解 PDF](./超级计算数学_习题全解.pdf)　·　[分卷前言](./markdown/00-preface.md)　·　[阅读目录](./markdown/SUMMARY.md)　·　[习题全解](./markdown/solutions.md)

求解器报出的残差有多可信？从第 1 至 3 章的条件数和迭代法起步，再读第 9 章的伴随法、第 10 章的抽样误差与第 19 章的统计下界。

先明确近似对象和误差度量，再复算书中的例子。程序给出残差、守恒量或概率估计，便于读者改变网格、容差和随机种子后比较。

## 目录

### 误差、自动微分与数值线性代数

- [第 1 章 浮点算术、后向稳定性与自动微分](./markdown/01-roundoff.md)
- [第 2 章 稠密矩阵分解与非线性方程组求解](./markdown/02-dense.md)
- [第 3 章 稀疏系统、Krylov 方法、多重网格与积分方程](./markdown/03-krylov.md)
- [第 4 章 随机数值线性代数与张量分解](./markdown/04-sketch.md)

### 函数逼近与快速变换

- [第 5 章 多项式、有理逼近、样条与数值求积](./markdown/05-approximation.md)
- [第 6 章 小波多分辨、再生核与压缩感知](./markdown/06-sparse.md)

### 微分方程数值解与高维积分

- [第 7 章 刚性方程、随机微分方程与辛积分](./markdown/07-integrators.md)
- [第 8 章 有限差分、有限体积与双曲守恒律](./markdown/08-conservation.md)
- [第 9 章 有限元、自适应网格、谱方法与伴随优化](./markdown/09-adjoint.md)
- [第 10 章 高维积分、方差缩减与不确定性量化](./markdown/10-integration.md)

### 凸分析、优化与序列决策

- [第 11 章 凸分析、Fenchel 对偶与锥和整数规划](./markdown/11-duality.md)
- [第 12 章 一阶、二阶、分裂与在线优化](./markdown/12-descent.md)
- [第 13 章 非凸优化、鞍点博弈、流形与零阶方法](./markdown/13-nonconvex.md)
- [第 14 章 最优控制、多臂老虎机与强化学习](./markdown/14-control.md)

### 高维概率、推断与学习

- [第 15 章 集中、高维几何与随机矩阵谱](./markdown/15-concentration.md)
- [第 16 章 马尔可夫链采样、扩散动力学与变分推断](./markdown/16-sampling.md)
- [第 17 章 计算最优传输、Wasserstein 几何与扩散生成](./markdown/17-transport.md)
- [第 18 章 统计推断、高维估计与信息几何](./markdown/18-inference.md)
- [第 19 章 信息论下界与统计学习理论](./markdown/19-minimax.md)
- [第 20 章 深度学习与科学机器学习的数学理论](./markdown/20-networks.md)

### 附录与索引

- [附录 A 核心术语与结论速查](./markdown/app-a-glossary.md)
- [附录 B 分章读物与跨卷导读](./markdown/app-b-reading-guide.md)
- [名词索引（英中对照）](./markdown/app-d-index.md)

## 校核与延伸阅读

[原典清单](./sources/MANIFEST.md)记录各书的来源，附录 B 按章列出选读书目。更多选题和实验方案见[全书路线图](../../ROADMAP.md)。从仓库根目录执行下列命令即可重建本卷并运行书中的程序，所需环境见[根目录说明](../../README.md)。

```powershell
.\build.ps1 -Volume vol6
python shared/tools/check_examples.py --volume 6
```
