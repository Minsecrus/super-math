# 第 7 章 Minkowski 第二定理、逐次极小、Siegel 引理与球填充界

> [!TIP] 凸几何与格点体积之间的定量张力
> 本章衔接第 6 章 Minkowski 第一定理与 LLL 约简，系统建立几何数论的定量支柱：Blichfeldt 密度原理、逐次极小与 Minkowski 第二定理、对偶格转移界（Banaszczyk）、阿基米德/非阿基米德高度版 Siegel 引理，以及用 Poisson 求和与模形式魔法函数一举攻克 8 维/24 维最密球填充的 Cohn–Elkies–Viazovska 突破。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 7.1 Blichfeldt 原理、逐次极小与 Minkowski 第二定理

- TODO：Blichfeldt 原理（$\operatorname{Vol}(S) > \det\Lambda \implies \exists x\neq y\in S,\, x-y\in\Lambda$）与 Minkowski 凸体定理变体（含无边界松弛）。
- TODO：逐次极小 $\lambda_1(K,\Lambda) \le \cdots \le \lambda_n(K,\Lambda)$ 与 Minkowski 第二定理完整证明（挤压缩放构造）：$\frac{2^n}{n!}\det\Lambda \le \lambda_1\cdots\lambda_n \operatorname{Vol}(K) \le 2^n\det\Lambda$。
- TODO：注意陷阱——为何 $\lambda_1, \dots, \lambda_n$ 对应的 $n$ 个线性无关格向量未必张成整个格 $\Lambda$（经典 5 维反例 ${\mathbb{Z}}^5 + \frac{1}{2}(1,1,1,1,1){\mathbb{Z}}$！）。
- TODO：对偶格 $\Lambda^*$、Mahler 体积积（Santalo/Bourgain–Milman）与 Banaszczyk 高斯转移定理 $\lambda_1(\Lambda)\lambda_n(\Lambda^*) \le n$（衔接卷九·第 19 章格密码）。

## 7.2 Siegel 引理与 Bombieri–Vaaler 数域推广

- TODO：经典鸽巢原理版 Siegel 引理（欠定整系数线性方程组存在小高度非零整解）完整证明。
- TODO：Bombieri–Vaaler 几何数论强化版（引入行列式/阿基米德高度与 Adèle 体积，直通第 9 章 Roth/Baker 辅助多项式及第 14 章高度机器）。

## 7.3 球填充密度的 Fourier 规划界与 $E_8 / \Lambda_{24}$

- TODO：Cohn–Elkies 线性规划定理完整证明（$\widehat{f}\ge 0, f(0)=\widehat{f}(0)=1$ 且 $f(x)\le 0$ for $|x|\ge r$ 给出 $\Delta_n \le \operatorname{Vol}(B_n(r/2))$）。
- TODO：Viazovska 8 维（$E_8$ 格，模权重 4/2 拟模形式 Laplace 变换造径向魔法函数）与 Cohn–Kumar–Miller–Radchenko–Viazovska 24 维（Leech 格 $\Lambda_{24}$）关键结构；泛最优性（Universal Optimality）概览。

## 7.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 验证 5 维中心体心格 $\Lambda = {\mathbb{Z}}^5 + \frac{1}{2}\mathbf{1}{\mathbb{Z}}$ 的逐次极小 $\lambda_1=\cdots=\lambda_5=1$ 但指数为 $2$；(b) 实现低维 $n=1,2,4,8$ 的 Cohn–Elkies 径向多项式-高斯函数线性规划（SciPy `linprog`）并展示 8 维逼近 $E_8$ 密度 $\pi^4/384$ 的数值收敛。
- TODO（习题，对应 `_sol_07.tex`）：(1) 易：由 Blichfeldt 原理推出二维圆盘球填充上界 $\pi/4$ 与六角格 $A_2$ 密度 $\pi/(2\sqrt{3})$；(2) 易：验证 $D_4$ 与 $E_8$ 格的行列式、最小向量范数与中心密度；(3) 中：验证 5 维格 ${\mathbb{Z}}^5 + \frac{1}{2}\mathbf{1}{\mathbb{Z}}$ 所有最小向量仅生成指数 $2$ 子格；(4) 中：完成整数版 Siegel 引理的鸽巢证明并指出如何改进常系数；(5) 难：证明 Cohn–Elkies 定理在 1 维时取 $f(x) = (1-x^2)e^{-\pi x^2}$ 型径向函数即可逼近 $\Delta_1 = 1$；(6) 编：编写 2D/3D/4D 格逐次极小与覆盖半径 $\mu(\Lambda)$ 计算器检验 Banaszczyk 界。
