# 第 9 章 量子多体系统、Hartree–Fock 近似与密度泛函理论（DFT）

> [!TIP] 在指数维反对称 Fock 空间中确立物质稳定性与可控变分近似
> 本章将量子力学推进到 $N$ 个相互作用费米子/玻色子体系：以 Pauli 不相容原理与 Lieb–Thirring 动能不等式严格证明物质稳定性（为何宏观世界不坍缩），进而建立 Thomas–Fermi、Hartree–Fock、Bogoliubov/Gross–Pitaevskii 与 Hohenberg–Kohn–Levy–Lieb 密度泛函理论（DFT）的完整凸分析框架。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 9.1 全同粒子、Fock 空间与物质稳定性

- TODO：对称/反对称张量积 Fock 空间 $\mathcal{F}_\pm(\mathcal{H})$、CAR/CCR 产生湮灭算子、二次量子化动能与库仑相互作用。
- TODO：第一类稳定性（单原子下有界）与第二类稳定性（热力学广延下界 $E_0 \ge -C(N+K)$）；Lieb–Thirring 动能不等式与 Dyson–Lenard/Lieb–Seiringer 证明路线（对照为何玻色子仅满足 $-C N^{7/5}$ 而坍缩）。

## 9.2 Thomas–Fermi 与 Hartree–Fock 自洽理论

- TODO：Thomas–Fermi 凸泛函与 Lieb–Simon 证明其在重原子 $Z \to \infty$ 极限下渐近精确。
- TODO：Hartree–Fock（HF）Slater 行列式变分、Lieb 变分原理（无约束密度矩阵极小化）、Fock 算子自洽方程与 Lieb–Simon 原子 HF 基态存在性（电中性/正离子 $Z \ge N-1$）。

## 9.3 玻色–爱因斯坦凝聚（BEC）与 Bogoliubov 谱

- TODO：稀薄玻色气体 Gross–Pitaevskii（GP）标度极限（Lieb–Seiringer–Yngvason 散射长度 $a$ 出现机制）。
- TODO：Bogoliubov 对角化给出声子线性色散关系与超流 Landau 判准。

## 9.4 密度泛函理论（DFT）的严格凸对偶结构

- TODO：Hohenberg–Kohn 第一/第二定理与 $v$-可表示性障碍的反例（Lieb 1983）。
- TODO：Levy–Lieb 约束搜索泛函与 Lieb Legendre–Fenchel 凸包泛函 $F_{\mathrm{L}}(\rho) = \sup_v \{E(v) - \int v\rho\}$（回调卷十·第 11 章）。
- TODO：Kohn–Sham 轨道分解、交换关联泛函（LDA/GGA 近似）以及强关联严格极限（SCE-DFT）与多边缘最优传输（回调卷十·第 16 章）的精确等价。

## 9.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) 从零实现 (a) He 原子 / $\mathrm{H}_2$ 分子 STO-3G 最小基组受限 Hartree–Fock（RHF）自洽场迭代并绘制势能曲线与解离失败陷阱；(b) 1D 软库仑两电子体系 Kohn–Sham LDA 与精确对角化密度对照。
- TODO（习题，对应 `_sol_09.tex`）：(1) 易：验证 Slater–Condon 规则算单/双电子算符矩阵元；(2) 易：证明 Pauli 原理推导 $N$ 个无相互作用费米子在立方箱中动能 $\propto N^{5/3}$；(3) 中：验证 Thomas–Fermi 能量随核电荷按 $-c Z^{7/3}$ 标度；(4) 中：用 Bogoliubov 变换对角化双模挤压哈密顿量；(5) 难：证明 Lieb 泛函 $F_{\mathrm{L}}(\rho)$ 的凸性与弱下半连续性；(6) 编：复现 $\mathrm{H}_2$ RHF 在大键长下的离解能量错误并用非受限 UHF 修正。
