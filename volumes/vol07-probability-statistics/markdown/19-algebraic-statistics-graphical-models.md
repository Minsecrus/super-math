# 第 19 章 代数统计、图模型 Markov 性质与奇异学习理论

> [!TIP] 用交换代数、环面理想与奇点消解刻画潜变量统计模型
> 本章收束全卷统计理论并回扣全书代数/几何/计算三条主线：以环面理想（Toric Ideals）与 Gröbner 基（回调卷四·第 17 章）刻画列联表极大似然估计（Birch 定理）与条件采样连通性（Diaconis–Sturmfels Markov 基）；建立无向/DAG 概率图模型条件独立性代数与潜变量模型可识别性（系统发育不变量、Kruskal 张量唯一性）；最后展开 Watanabe 奇异学习理论（SLT），用 Hironaka 奇点消解导出非正则模型（混合/低秩/神经网络）的实对数正则阈值（RLCT $\lambda$）与泛化误差渐近律。待补齐完整证明、Python/SymPy 镜像与 6 道分层习题及解答。

## 19.1 离散指数族、环面簇与 Markov 基

- TODO：对数线性模型作为矩阵 $A$ 定义的环面簇（Toric Variety，衔接第 5 章指数族凸对偶与边缘多面体 $P_A = \mathrm{conv}(A)$）。
- TODO：Birch 定理（极大似然估计 $\hat{p}$ 唯一存在 $\iff$ 充分统计量落于边缘多面体内部）；MLE 存在性、最大似然度（ML Degree）与似然方程解数。
- TODO：Diaconis–Sturmfels 基本定理完整证明：整数移动集 $\mathcal{B}$ 连通所有相同边缘和的列联表纤维 $\iff$ 对应二项式集合生成环面理想 $I_A$！

## 19.2 图模型条件独立性与潜变量可识别性

- TODO：无向图 Hammersley–Clifford 定理（正分布下全局 Markov $\iff$ 团因子分解）；DAG 全局/局部 Markov 性质与条件独立理想 $I_{\mathrm{CI}}$ 准素分解（揭示非直觉隐藏约束！）。
- TODO：高斯协方差图模型（偏相关与零元素逆协方差阵 $\Theta = \Sigma^{-1}$）；潜变量混合/隐 Markov 模型与系统发育树不变量（Allman–Rhodes 压平秩与 Kruskal 张量唯一分解定理，回调卷十·第 4 章）。

## 19.3 奇异学习理论（SLT）与实对数正则阈值（RLCT）

- TODO：为何经典 AIC/BIC 与 Cramér–Rao（回调第 5 章）在混合模型、低秩矩阵分解与神经网络（权重对称/节点失活）彻底失效（Fisher 信息阵奇异、参数集合为非光滑代数簇）。
- TODO：Hironaka 奇点消解将 KL 散度 $K(w)$ 局部法正交叉化为单项式 $u_1^{2k_1}\cdots u_d^{2k_d}$；实对数正则阈值（RLCT $\lambda = \min_j \frac{h_j+1}{2k_j} \le d/2$）与多重数 $m$。
- TODO：Watanabe 主定理：贝叶斯泛化误差 $G_n = \frac{\lambda}{n} + o(1/n)$ 与自由能渐近展开 $F_n = nS_n + \lambda\ln n - (m-1)\ln\ln n + O(1)$，以及无须知道 $\lambda$ 的 WAIC / WBIC 信息准则（衔接卷十·第 17 章深度学习理论）。

## 19.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (SymPy/NumPy) (a) 构造 $2\times 2\times 2$ 无三阶交互列联表的环面理想，验证单纯“平面移动”不连通某些纤维而加上 4 阶循环 Markov 基后全图连通；(b) 对简单奇异模型 $K(x, y) = (x^2 - y^3)^2$（尖点奇点，RLCT $\lambda = 5/12$）与低秩双线性模型用局部 MCMC（WBIC 逆温度积分）数值估算自由能斜率验证 $\lambda$ 精确值。
- TODO（习题，对应 `_sol_19.tex`）：(1) 易：验证 $2\times 2$ 独立表模型环面理想恰由单个 $2\times 2$ 行列式 $p_{11}p_{22}-p_{12}p_{21}$ 生成并指出 Markov 基；(2) 易：在 $2\times 2$ 高斯图形模型中推导 $X \perp Y \mid Z$ 等价于逆协方差阵对应元素为零；(3) 中：验证 $2\times 2\times 2$ 三元列联表 $A$ 的边缘多面体顶点与 Birch 边界失效例；(4) 中：用显式吹胀（Blow-up）计算尖点奇点 $K(x, y) = (x^2 - y^3)^2$ 的 RLCT $\lambda = 5/12$（对照正则值 $d/2 = 1$）；(5) 难：证明 Diaconis–Sturmfels 定理两个方向；(6) 编：验证 1 隐层 ReLU/tanh 小网络在真实零参数点处的 WBIC 估算有效学习系数 $\lambda$ 严格小于参数维数一半 $d/2$。
