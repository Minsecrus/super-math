# 第 18 章 欧氏张量几何：凸包平均宽度定价与张量界估计

> [!TIP] 在渐近谱上引入欧氏凸几何与平均宽度度量
> 本章将高维欧氏凸几何（支撑函数、高斯平均宽度、Urysohn 与 John 椭球不等式，呼应卷七·第 4 章集中现象）系统注入 Strassen 张量渐近谱：在对数渐近谱空间建立凸包与对偶价格泛函，将抽象的张量渐近秩/次秩与矩阵乘法指数转化为凸体几何不等式与平均宽度极值问题，同时构成第 19 章算术张量几何的阿基米德局部分量。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 18.1 张量空间的欧氏范数、矩映射与对数凸包

- TODO：复/实张量 Hilbert–Schmidt（Frobenius）内积、$\mathrm{GL}(V_1)\times\cdots\times\mathrm{GL}(V_k)$ 与紧群 $\mathrm{U}(V_1)\times\cdots\times\mathrm{U}(V_k)$ 作用。
- TODO：Kempf–Ness 定理（轨道内最小范数向量 $\iff$ 约化矩映射零点 $\implies$ 极稳定性）与量子边缘多面体（Moment Polytope，衔接第 17 章 CVZ 泛函）。
- TODO：对数渐近谱坐标映射 $\Phi(T) : \Delta(\mathcal{S}) \to {\mathbb{R}}$, $\phi \mapsto \ln\phi(T)$，以及紧凸包与对偶支撑泛函。

## 18.2 平均宽度定价（Mean Width Pricing）与凸几何不等式

- TODO：凸体 $K \subset {\mathbb{R}}^d$ 的高斯平均宽度 $w_G(K) = \mathbb{E}\sup_{x\in K} \langle g, x\rangle$ 与局部对偶定价机制。
- TODO：欧氏张量几何中的宽度–体积–极值不等式（Blaschke–Santal\'o、Urysohn、Brascamp–Lieb 与 Alexandrov–Fenchel 混合体积界联动）。
- TODO：在张量渐近谱上的定量定价界：比较不同张量的欧氏宽度/支撑差导出渐近秩/次秩与矩阵乘法 $\omega$ 的新型几何对比约束。

## 18.3 复杂度接口与非阿基米德推广动机

- TODO：从欧氏平均宽度回到 Cap Set / 三元无角集 / 矩阵乘法指数 $\omega$（衔接卷九·第 20 章）的对比界整理。
- TODO：阿基米德范数与 $p$-进/非阿基米德超度量范数的平行结构，指出进入全局数域上乘积公式时需同时配齐全部地方位（直通第 19 章 ATG）。

## 18.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 实现 3 阶张量 Kempf–Ness 极小范数梯度流/算子缩放（Quantum Sinkhorn），监控各边缘密度矩阵收敛至极大混合态 $I/d$；(b) 蒙特卡洛估算典型张量凸包（$W$、GHZ、$\langle 2,2,2\rangle$ 对数支撑像）的高斯平均宽度 $w_G(K)$ 与极体宽度对比。
- TODO（习题，对应 `_sol_18.tex`）：(1) 易：验证 3-qubit GHZ 态与 W 态的边缘约化密度矩阵及最小范数轨道行为（GHZ 极稳定、W 仅半稳定）；(2) 易：计算单位球 $B_2^d$ 与 $\ell_1$ 球 $B_1^d$ 的高斯平均宽度阶；(3) 中：验证 Kempf–Ness 函数 $f(g) = \ln\|g\cdot T\|^2$ 沿单参数子群的测地凸性；(4) 中：用 Urysohn 不等式由高斯平均宽度给出凸体体积上界并应用于边缘多面体；(5) 难：证明 Brascamp–Lieb 对偶形式与张量混合体积/宽度定价的熵等价；(6) 编：数值比较 $2\times 2\times 2$ 随机张量在 Kempf–Ness 极小化前后的容量 $\operatorname{cap}(T) = \inf_g \|g\cdot T\| / \prod |\det g_i|^{1/d_i}$。
