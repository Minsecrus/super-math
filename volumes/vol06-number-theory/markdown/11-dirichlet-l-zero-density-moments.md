# 第 11 章 Dirichlet $L$-函数、零点密度估计与临界线矩问题

> [!TIP] 量化素数在算术级数中的均匀分布与零点群统计
> 本章将第 2 章单一 Riemann $\zeta(s)$ 的经典方法推广到整族 Dirichlet $L(s, \chi)$：推导原特征 Gauss 和与函数方程，直面解析数论最大幽灵 Landau–Siegel 零点（证明 Siegel 无效下界与 Siegel–Walfisz 均匀分布），结合大筛法建立零点密度估计与 Bombieri–Vinogradov “平均 GRH”定理，最后联通临界线高阶矩、随机矩阵 GUE 零点间隔猜想（衔接卷七·第 11 章）与次凸性界。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 11.1 Dirichlet 特征、Gauss 和与 $L(s,\chi)$ 函数方程

- TODO：原特征（Primitive Characters）与导子、Gauss 和 $\tau(\chi)$（$|\tau(\chi)|=\sqrt{q}$）、P\'olya–Vinogradov 不等式 $\left|\sum_{n\le N}\chi(n)\right| \ll \sqrt{q}\ln q$。
- TODO：Poisson 求和证明完备 $L$-函数 $\Lambda(s,\chi)$ 满足函数方程；$L(1,\chi)\neq 0$ 与等差数列素数定量定理。

## 11.2 Landau–Siegel 零点与 Siegel–Walfisz 定理

- TODO：广义无零点区域（允许至多一个实异常零点 $\beta_1$——Landau–Siegel 零点，Page 定理）。
- TODO：Siegel 定理完整证明（$L(1,\chi) \gg_\varepsilon q^{-\varepsilon}$，因而 $1-\beta_1 \gg_\varepsilon q^{-\varepsilon}$，并说明为何常数**无效**！）与 Siegel–Walfisz 定理（$q \le (\ln x)^A$）。
- TODO：零点排斥现象（Deuring–Heilbronn 现象）及其在 Linnik 最小素数定理（$p \equiv a \pmod q$ 满足 $p \ll q^L$）中的角色。

## 11.3 零点密度、Vaughan 恒等式与 Bombieri–Vinogradov 定理

- TODO：大值狄利克雷多项式、Ingham/Huxley 零点密度界 $N(\sigma, T) \ll T^{c(1-\sigma)+o(1)}$（密度假设）与素数短区间应用。
- TODO：Vaughan 恒等式（把 $\Lambda(n)$ 拆为 I 型与 II 型双线性指数和）与结合算术大筛法（回调第 12 章）完整证明 Bombieri–Vinogradov 定理（平均分布水平 $\theta = 1/2$）。

## 11.4 临界线矩、随机矩阵类比与次凸性界

- TODO：Hardy–Littlewood 二次矩、Ingham 四次矩与 Keating–Snaith 随机矩阵（CUE 特征多项式）预测高阶矩系数；Montgomery 对偶关联猜想与 Odlyzko 零点间隔 GUE 验证（衔接卷七·第 4、11 章）。
- TODO：凸性界（Phragmén–Lindelöf）、Weyl 差方法、Burgess 特征和界与次凸性（Subconvexity）及与 QUE 联系（衔接卷八·第 8 章）。

## 11.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 利用 Borwein/Hurwitz 加速计算原特征 $L(\frac{1}{2}+it, \chi_q)$（如 $q=5, 8, 12$）低零点；(b) 绘制前 100 个 $\zeta(\frac{1}{2}+it)$ 规范化零点间隔直方图并与 GUE Wigner 猜想曲线 $p(s) = \frac{32}{\pi^2}s^2 e^{-4s^2/\pi}$ 对比；(c) 统计 $x=10^6$ 时模 $q \le 200$ 的 $\psi(x; q, a) - x/\varphi(q)$ 最大误差平均，验证 Bombieri–Vinogradov 指数 $\sqrt{x}$。
- TODO（习题，对应 `_sol_11.tex`）：(1) 易：证原特征 Gauss 和 $|\tau(\chi)| = \sqrt{q}$；(2) 易：由 $\tau(\chi)$ 导出 P\'olya–Vinogradov 特征和界；(3) 中：验证二次特征 $L(1, \chi_{-D})$ 数值等于 $\frac{\pi h(-D)}{\sqrt{D}}$（小判别式）；(4) 中：完成 Vaughan 恒等式代数推导并写出 I/II 型和分解；(5) 难：证明 Page 定理（模 $q \le Q$ 最多有一个实零点落入 $1 - c/\ln Q$）；(6) 编：验证 $\sum_{q \le 100} \max_{(a,q)=1} |\psi(10^5; q, a) - 10^5/\varphi(q)|$ 与 $\sqrt{x}$ 比率。
