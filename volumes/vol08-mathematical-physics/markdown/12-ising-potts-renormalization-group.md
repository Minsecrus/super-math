# 第 12 章 Ising/Potts 格点模型、反射正性与重正化群（RG）

> [!TIP] 从格点精确解、关联不等式与反射正性通往临界不动点与标度普适性
> 本章将统计力学的定量工具推向纵深：给出二维 Ising 模型的 Kramers–Wannier 对偶与 Kac–Ward/Pfaffian 精确自由能解，建立 GKS/Griffiths/GHS 关联不等式与 Aizenman 随机电流表示（说明 $d\ge 4$ 高斯平凡性），完整证明反射正性与红外界（高维连续对称相变），最后衔接 Wilson 重正化群、$\varepsilon$-展开与严格层级模型。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 12.1 二维 Ising 精确解与关联不等式工具箱

- TODO：Kramers–Wannier 高低温对偶确定 $\sinh(2\beta_c) = 1$；Kac–Ward 组合行列式（Pfaffian / 二聚体等价）推导 Onsager 自由能与比热对数发散（$c_v \sim -\ln|T-T_c|$）。
- TODO：GKS（Griffiths–Kelly–Sherman）、FKG（回调卷七·第 12 章）与 GHS 不等式（磁化率凹性）。
- TODO：Aizenman 随机电流表示（Random Current Representation）、切换引理与 $d \ge 4$ 标度极限高斯平凡性（Aizenman 1982, Aizenman–Duminil-Copin 2021 主干）。

## 12.2 反射正性（Reflection Positivity）与红外界

- TODO：反射正性代数框架、棋盘估计（Chessboard Estimate，预告第 13 章 OS 正性）与 Gaussian 支配不等式。
- TODO：Fröhlich–Simon–Spencer（1976）红外不等式完整证明：$d \ge 3$ 连续对称（XY/Heisenberg）模型在低温下出现长程有序相变（与第 11 章二维 Mermin–Wagner 形成鲜明对照）。

## 12.3 Wilson 重正化群、标度关系与严格 RG 模型

- TODO：Kadanoff 块自旋变换、RG 流空间不动点线性化与相关/边缘/无关算符分类；导出 Rushbrooke/Josephson/Fisher 临界指数超标度关系。
- TODO：Wilson–Fisher $\varepsilon = 4 - d$ 展开与上临界维数机制；Dyson 层级模型（Hierarchical Model）中的严格 RG 不动点分析与 Gaw\k{e}dzki–Kupiainen 概览。
- TODO：Potts $q$-态模型与随机簇表示联动（回调卷七·第 12 章：$d=2$ 时 $q\le 4$ 连续相变、$q>4$ 一级相变）。

## 12.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) 实现 Onsager 精确二维自由能/比热/Yang 磁化强度 $(1-\sinh^{-4}2\beta)^{1/8}$ 曲线，数值验证 $d=2$ 小格点 Migdal–Kadanoff 近似 RG 流不动点与临界指数 $\nu$。
- TODO（习题，对应 `_sol_12.tex`）：(1) 易：用 Kramers–Wannier 对偶精确解出三角格/蜂窝格 Potts 模型临界点；(2) 易：验证 2D Ising 比热对数发散系数 $\alpha=0$；(3) 中：证明 GKS 第一、二不等式（高温展开系数非负）；(4) 中：用随机电流切换引理推导 Simon–Lieb 不等式；(5) 难：在 3D 环面上验证经典高斯自由场满足反射正性与红外支配界；(6) 编：复现 $4\times 4$ 平面图 Kac–Ward 矩阵行列式并对照精确暴力枚举配分函数。
