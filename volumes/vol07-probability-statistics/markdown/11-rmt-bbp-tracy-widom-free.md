# 第 11 章 随机矩阵进阶：BBP 相变、Tracy–Widom 律与自由概率接口

> [!TIP] 从宏观经验谱极限深入局部边缘普适性与大维渐近自由性
> 本章将第 4 章宏观谱极限（Wigner 半圆律、Marchenko–Pastur 律）推进到微观特征值统计与尖峰探测：用正交多项式 Christoffel–Darboux 核与 Fredholm 行列式推导出体正弦核与边缘 Airy 核（Tracy–Widom 律与 Painlevé II），证明协方差/信号估计核心 BBP 相变阈值，呈现现代 RMT 普适性三步证明法（局部律 + Dyson 布朗运动 + 比较），并衔接卷三·第 22 章自由概率与卷六·第 11 章 $\zeta$ 零点 GUE。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 11.1 正交多项式系综、Fredholm 行列式与 Tracy–Widom 律

- TODO：GUE/GOE/GSE 联合特征值密度（Vandermonde 行列式 $|\Delta(\lambda)|^\beta$ 与 Dyson $\beta$-系综库仑气体直观）。
- TODO：Gaudin–Mehta 方法、Hermite 多项式 Christoffel–Darboux 核、Fredholm 行列式 ${\mathbb{P}}(\lambda_{\max} \le s) = \det(I - K_{\mathrm{Airy}}|_{[s,\infty)})$。
- TODO：体极限正弦核（回调卷六·第 11 章 Montgomery $\zeta$ 零点对偶关联）与边缘极限 Airy 核；Tracy–Widom $F_1, F_2, F_4$ 的 Hastings–McLeod Painlevé II 表示及左右非对称尾部（$-|s|^3/12$ vs $-2s^{3/2}/3$）。

## 11.2 尖峰随机矩阵与 BBP 相变

- TODO：尖峰 Wigner 与尖峰 Wishart（$\Sigma = I + \theta vv^T$, $p/n \to \gamma$）模型；Baik–Ben Arous–Péché（BBP）相变阈值 $\theta_c = \sqrt{\gamma}$（Wigner 为 $\theta_c = 1$）。
- TODO：超临界离群特征值位置（$\lambda_1 \to (1+\theta)(1+\gamma/\theta)$）、特征向量与真信号余弦重叠 $\langle \hat{v}_1, v\rangle^2$ 与高斯涨落；Gavish–Donoho 最优奇异值收缩（衔卷十·第 15 章）。

## 11.3 普适性三步策略与自由概率接口

- TODO：Erd\H{o}s–Yau–Schlein 三步策略（局部半圆律 + Dyson 布朗运动局部弛豫 + Green 函数/Lindeberg 交换比较）；Tao–Vu 四矩定理。
- TODO：非对易矩阵渐近自由性（回调卷三·第 22 章）：自由卷积 $R/S$-变换计算独立随机矩阵之和与乘积谱密度（如 MANOVA 律、自由压缩），以及矩阵重尾 Lévy 谱概览。

## 11.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) Bornemann Nyström 数值求积法计算 Airy 核 Fredholm 行列式，高精度复现 Tracy–Widom $F_2(s)$ 曲线并与 GUE 采样最大特征值（$n=200$）核对；(b) 扫描尖峰 Wishart 矩阵信噪比 $\theta \in [0, 3]$（$\gamma = 0.5$）绘出 BBP 相变分岔与特征向量余弦相似度理论曲线。
- TODO（习题，对应 `_sol_11.tex`）：(1) 易：用 $2\times 2$ GOE/GUE 精确算出 Wigner 间隔猜想密度 $p_1(s)$ 与 $p_2(s)$；(2) 易：验证 Hermite 多项式三项递推与 Christoffel–Darboux 求和公式；(3) 中：推导尖峰 Wigner 矩阵 $M = W/\sqrt{n} + \theta vv^T$ 的 Stieltjes 方程推出 $\lambda_1 = \theta + 1/\theta$ 与重叠 $1 - 1/\theta^2$（$\theta > 1$）；(4) 中：用自由 $R$-变换计算两个独立投影矩阵之和的反正弦自由卷积谱（free arcsine law）；(5) 难：完成 Bornemann 公式对 $K_{\mathrm{Airy}}$ 核迹类性证明的关键估计；(6) 编：验证非高斯（Rademacher $\pm 1$）Wigner 阵最大特征值分布收敛至同款 GOE Tracy–Widom $F_1$（边缘普适性）。
