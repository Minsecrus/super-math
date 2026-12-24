# 第 16 章 规范场论几何：Yang–Mills 量子化、BRST 上同调与手征反常

> [!TIP] 无限维规范冗余的代数消解与量子化破坏经典对称性的拓扑障碍
> 本章将卷五·第 15–16 章的经典主丛曲率与示性类推进至量子规范理论：Faddeev–Popov 路径积分、BRST/BV 同调量子化、瞬子 $\theta$-真空、Higgs/禁闭相与 Atiyah–Singer 族指标手征反常。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 16.1 经典 Yang–Mills 约束与 Faddeev–Popov 固定规范

- TODO：Gauss 定律约束、轨道空间 $\mathcal{A}/\mathcal{G}$ 拓扑与 Gribov 模糊性（为何全局规范固定不存在）。
- TODO：Faddeev–Popov 行列式、鬼场（Ghost）Grassmann 积分与 Slavnov–Taylor 恒等式。

## 16.2 BRST 算子、Chevalley–Eilenberg 上同调与 BV 形式

- TODO：幂零 BRST 荷 $Q_B^2 = 0$、物理态空间 $H^0(Q_B)$ 与 Kugo–Ojima 四重态消去机制。
- TODO：作为无限维规范群 $\mathcal{G}$ 的 Lie 代数上同调诠释（衔接卷四·第 6、13 章）及 Batalin–Vilkovisky（BV）反括号导引。

## 16.3 瞬子、$\theta$-真空与单极子/涡旋拓扑孤子

- TODO：Pontryagin 指标 $\pi_3(G) \cong {\mathbb{Z}}$、BPST 瞬子解（回调卷五·第 15 章自对偶 $F = \pm *F$）、ADHM 构造与 $\theta$-真空隧穿。
- TODO：Bogomolny 界、Abrikosov–Nielsen–Olesen 涡旋、't Hooft–Polyakov 磁单极子与 Seiberg–Witten 电磁对偶掠影。

## 16.4 手征反常、Fujikawa 雅可比与反常抵消

- TODO：Adler–Bell–Jackiw（ABJ）三角图反常与 Fujikawa 费米子测度非不变性（热核调节接卷五·第 19 章 McKean–Singer 超迹）。
- TODO：下降方程（Descent Equations）、Wess–Zumino 相容性条件与标准模型规范反常精准抵消验算；'t Hooft 反常匹配。

## 16.5 格点规范场、Wilson 面积律与质量间隙问题

- TODO：Wilson 作用量、Elitzur 定理（局部规范对称不自发破缺）与强耦合展开面积律（夸克禁闭）。
- TODO：Osterwalder–Seiler 反射正性（回调第 12–13 章）与 4D Yang–Mills 存在性及质量间隙千禧年问题精确陈述。

## 16.6 代码镜像与习题规划（待补）

- TODO（陷阱）：区分整体反常（如 $\mathrm{U}(1)_A$，不破坏理论自洽而解释 $\pi^0 \to \gamma\gamma$）与规范反常（破坏酉性必须严格为零）。
- TODO（代码）：Python (NumPy) 计算 2D $\mathrm{U}(1)$ 与 $\mathrm{SU}(2)$ 格点规范场 Creutz 比率（验证强耦合面积律 vs 弱耦合周长律）并符号核验标准模型一代费米子 $\mathrm{SU}(3)^2\mathrm{U}(1)$、$\mathrm{SU}(2)^2\mathrm{U}(1)$、$\mathrm{U}(1)^3$ 与引力反常全部为零。
- TODO（习题，对应 `_sol_16.tex`）：(1) 易：验证标准模型一代超荷分配消除全部立方/混合反常；(2) 易：从 BPST 拟设直接核验 $F = *F$ 与拓扑荷 $k=1$；(3) 中：证明 $Q_B^2 = 0$（含鬼场反交换子）；(4) 中：用 Fujikawa 热核迹计算 2D Schwinger 模型手征反常；(5) 难：证明 Elitzur 定理；(6) 编：2D 格点 $\mathrm{U}(1)$ 拓扑荷（Berg–Lüscher）采样分布。
