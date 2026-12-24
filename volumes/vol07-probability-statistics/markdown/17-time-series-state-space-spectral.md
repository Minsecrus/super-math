# 第 17 章 时间序列分析：ARMA/GARCH、谱密度与状态空间滤波

> [!TIP] 融合平稳过程频域谱分解、鞅差波动率与贝叶斯滤波
> 本章将平稳遍历过程（第 1 章）与 Fourier 调和分析（卷三·第 9 章）结合为完整时间序列与状态空间推断理论：从 Herglotz 谱表示与 Wold 分解出发，建立 ARMA/ARIMA 因果可逆性与 Yule–Walker/Whittle 谱估计、GARCH 金融重尾波动平稳判准，并以离散 Kalman 滤波/平滑（对应第 3 章连续时间 Kalman–Bucy）及协整/长记忆过程收束。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 17.1 平稳过程、Herglotz 谱表示与 ARMA

- TODO：严平稳 vs 宽平稳（二阶）、自协方差正定性与 Bochner–Herglotz 谱表示定理；Wold 正交分解定理（确定性奇异部分 vs 无限移动平均正规部分）。
- TODO：$\mathrm{ARMA}(p, q)$ 因果性与可逆性多项式根条件（单位圆外！）、偏自相关（PACF）、Yule–Walker 方程与 Levinson–Durbin $O(p^2)$ 递推。
- TODO：样本自相关 Bartlett 渐近方差公式与 ARMA 极大似然/高斯准极大似然渐近正态性。

## 17.2 频域谱分析与非线性波动模型

- TODO：周期图 $I_n(\omega)$ 的渐近无偏但**不一致**陷阱（方差不趋零！）；窗函数（Bartlett/Welch/多窗谱）一致谱密度估计、Whittle 频域拟极大似然与 Szeg\H{o}–Kolmogorov 预测误差公式（$\exp\int \ln f(\omega)\frac{\mathrm{d}\omega}{2\pi}$）。
- TODO：ARCH/GARCH$(p, q)$ 鞅差波动率聚集、严平稳充要条件（Bougerol 随机矩阵乘积 Lyapunov 指数 $< 0$！）与重尾幂律（Kesten 递推）。

## 17.3 状态空间模型、Kalman 滤波与长记忆/协整

- TODO：线性高斯状态空间模型、Kalman 滤波/RTS 平滑递推（对照第 3 章 Kalman–Bucy 与卷十·第 14 章 LQR/Riccati 对偶）、创新序列预测分解与 EM 估计。
- TODO：非平稳单位根（Dickey–Fuller 分布为布朗运动泛函！）、Granger 协整（Cointegration）防伪回归；分数布朗运动、ARFIMA 长记忆过程与 Hurst 指数。

## 17.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 验证 AR(2) 过程周期图方差不随 $n$ 减小而消失而 Welch/Lag-window 谱估计收敛至真理论谱；(b) 实现线性高斯 Kalman 滤波 + RTS 反向平滑（含缺测数据插补与 Riccati 稳态收敛）；(c) 模拟 $\mathrm{GARCH}(1,1)$ 检验峰度 $>3$ 与平方残差自相关显著性。
- TODO（习题，对应 `_sol_17.tex`）：(1) 易：求 $\mathrm{ARMA}(1,1)$ 因果可逆域与显式谱密度函数；(2) 易：验证 $\mathrm{GARCH}(1,1)$ 宽平稳条件 $\alpha_1 + \beta_1 < 1$ 并求无条件方差（对照更弱的严平稳 Lyapunov 条件）；(3) 中：证明白噪声周期图 $I_n(\omega_k)$ 在不同傅里叶频率上渐近独立且服从 $\mathrm{Exp}(1)$，从而解释不一致性；(4) 中：用 Szeg\H{o}–Kolmogorov 公式求 $\mathrm{MA}(1)$ 一步预测均方误差极限；(5) 难：证明随机游走回归的 Dickey–Fuller 检验统计量极限分布含 $\int B\,\mathrm{d} B / \int B^2\,\mathrm{d} t$；(6) 编：复现两条独立随机游走间的“伪回归”$R^2$ 与 $t$-值发散分布。
