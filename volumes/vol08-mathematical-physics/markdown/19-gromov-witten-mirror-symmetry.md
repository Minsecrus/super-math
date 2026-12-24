# 第 19 章 Gromov–Witten 不变量、量子上同调与同调镜像对称

> [!TIP] 把辛几何中的伪全纯曲线枚举与复代数几何中的周期积分/导出范畴对偶互译
> 本章收束全卷几何与物理主线：从 A/B 型扭曲非线性 $\sigma$-模型出发，建立稳定映射模空间与 Gromov–Witten（GW）不变量、量子上同调与 WDVV 方程，继而呈现五次 Calabi–Yau 三维流形的经典镜像预测（Candelas–de la Ossa–Green–Parkes）、SYZ 环面纤维化与 Kontsevich 同调镜像对称（HMS）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 19.1 稳定映射模空间、虚基本类与 GW 不变量

- TODO：Kontsevich 稳定映射 $\overline{\mathcal{M}}_{g,n}(X, \beta)$ 紧化（泡泡与节点曲线）。
- TODO：虚维数公式 $(1-g)(\dim_{\mathbb{C}} X - 3) + \int_\beta c_1(TX) + n$、障碍理论与虚基本类（回调卷四·第 21 章导出概形）。
- TODO：GW 公理体系（除子、点、分裂公理）与零亏格 Gromov–Witten 势函数 $F_0$。

## 19.2 量子上同调与 WDVV 结合性方程

- TODO：Novikov 环、小/大量子积 $\star$ 与 Dubrovin Frobenius 流形结构。
- TODO：WDVV（Witten–Dijkgraaf–Verlinde–Verlinde）偏微分方程与 Kontsevich $\mathbb{CP}^2$ 平面有理曲线计数递推（$N_1=1, N_2=1, N_3=12, N_4=620, \dots$）完整推导。

## 19.3 经典镜像对称：Calabi–Yau 周期与五次超曲面

- TODO：Hodge 菱形镜像翻转 $h^{p,q}(X) = h^{n-p,q}(X^\vee)$、Batyrev 反对称反射多面体（Reflexive Polytopes）构造。
- TODO：Picard–Fuchs 微分方程、镜像映射（Mirror Map）与五次超曲面 $2875$ 条直线、$609250$ 条圆锥曲线的 $B$-模型周期提取（含 Givental / Lian–Liu–Yau 证明策略概览）。

## 19.4 SYZ 对偶、Landau–Ginzburg 与同调镜像对称（HMS）

- TODO：Strominger–Yau–Zaslow（SYZ）特殊拉格朗日环面纤维化与 T-对偶；超势（Superpotential）镜像（Hori–Vafa 对偶）。
- TODO：Kontsevich HMS 猜想陈述：$D^\pi\mathcal{F}uk(X) \simeq D^b\mathrm{Coh}(X^\vee)$（回调卷五·第 21 章 Fukaya 范畴与卷一·第 17 章导出范畴）；Polishchuk–Zaslow 椭圆曲线 $T^2$ 实例显式核验（$\theta$-函数对应三角形面积）。

## 19.5 代码镜像与习题规划（待补）

- TODO（陷阱）：区分 GW 不变量（因多覆叠贡献而为有理数，如 $2875 + 2875/2^3$）与 Gopakumar–Vafa（BPS）整数不变量，并用 Aspinwall–Morrison 公式 $1/d^3$ 提取整曲线数。
- TODO（代码）：Python (SymPy/NumPy) 实现两项经典验算：(a) Kontsevich 递推公式自动算出 $\mathbb{CP}^2$ 上 $d=1,\dots,6$ 次有理曲线数；(b) 五次三维超曲面 Picard–Fuchs 级数解与镜像映射展开，精确提取 $n_1=2875, n_2=609250, n_3=317206375$。
- TODO（习题，对应 `_sol_19.tex`）：(1) 易：验证 $\mathbb{CP}^n$ 量子上同调环 ${\mathbb{C}}[H]/(H^{n+1}-q)$；(2) 易：由 Kontsevich 递推手算 $N_3=12$ 与 $N_4=620$；(3) 中：验证 $d=2$ 时五次超曲面 $N_{0,2} = 609250 + 2875/8$；(4) 中：用 Batyrev 构造计算 $\mathbb{CP}^2$ 镜像 Landau–Ginzburg 超势 $W = x + y + q/(xy)$ 的临界环（Jacobian Ring）；(5) 难：在椭圆曲线 $E_\tau$ 上核验三条 Lagrangian 斜线与 $\mathcal{O}, \mathcal{L}, \mathcal{L}^{\otimes 2}$ 之间的 $\mathrm{Ext}$ 维数与 Jacobi $\theta$ 恒等式；(6) 编：编写一般加权射影 Calabi–Yau 超曲面基本周期提取器验证 $n_1, n_2$。
