# 第 11 章 随机矩阵进阶：BBP 相变、Tracy–Widom 律与自由概率接口

> [!TIP] 从宏观经验谱极限深入局部边缘普适性与大维渐近自由性
> 第 4 章建立了随机矩阵的一阶宏观谱理论：Wigner 半圆律与 Marchenko–Pastur（MP）律刻画经验谱测度的整体弱极限，而 $\varepsilon$-网与矩阵 Bernstein 界提供非渐近算子范数上界。然而在高维统计检验、量子混沌谱统计与非平衡界面生长中，真正决定可检测性与极值分布的是*微观特征值统计*——体部相邻特征值在 $O(n^{-1})$ 尺度上的刚性排斥、软边缘最大特征值在 $O(n^{-2/3})$ 尺度上的非高斯涨落，以及低秩信号叠加噪声时离群特征值的相变阈值。
>
> 本章沿四条主线推进随机矩阵的深层结构：(1) 在高斯正交/酉/辛系综与 Dyson $\beta$-系综框架下，借助正交多项式 Christoffel–Darboux 核与 Fredholm 行列式严格导出体部正弦核与边缘 Airy 核，刻画 Tracy–Widom 分布 $F_1, F_2, F_4$ 的 Painlevé II 表示与左右非对称尾部；(2) 建立有限秩尖峰 Wigner 与尖峰 Wishart 模型的 Baik–Ben Arous–Péché（BBP）相变三态涨落相图，并由此导出矩形矩阵去噪的 Gavish–Donoho 最优奇异值收缩器；(3) 阐明现代随机矩阵普适性证明的 Erdős–Yau–Schlein 三步策略（局部半圆律、Dyson 布朗运动短时弛豫与 Green 函数比较）及 Tao–Vu 四矩定理，同时衔接卷三第 22 章自由概率，以渐近自由性、$R/S$-变换与自由压缩处理矩阵和与乘积谱（如 MANOVA 律），并概览重尾 Lévy 矩阵谱；(4) 通过 Bornemann Nyström 数值求积与蒙特卡洛实验定量检验 Airy 核 Fredholm 行列式与 BBP 相变分岔。

## 11.1 正交多项式系综、Fredholm 行列式与 Tracy–Widom 律

### 11.1.1 高斯经典系综、Vandermonde 排斥与 Dyson $\beta$-系综

第 4 章讨论的实对称与复 Hermitian 高斯随机矩阵可连同四元数自对偶系综纳入统一的二次势能框架。

> [!NOTE] 定义 11.1（高斯经典系综与 Dyson $\beta$-系综）
> 设 $M_n$ 为 $n\times n$ 随机矩阵，其矩阵元联合密度正比于 $\exp\bigl(-\frac{\beta}{4}\operatorname{Tr}(M_n^2)\bigr)$，其中 **Dyson 指标**（Dyson index）$\beta \in \{1, 2, 4\}$ 分别对应三类经典系综：
>
> 1. **高斯正交系综**（$\mathrm{GOE}_n$，$\beta=1$）：$M_n$ 为实对称阵，上三角独立元满足 $M_{ii}\sim\mathcal{N}(0, 2)$、$M_{ij}\sim\mathcal{N}(0, 1)$（$i<j$），分布关于正交群 $O(n)$ 共轭不变。
> 2. **高斯酉系综**（$\mathrm{GUE}_n$，$\beta=2$）：$M_n$ 为复 Hermitian 阵，独立元满足 $M_{ii}\sim\mathcal{N}(0, 1)$、$\operatorname{Re} M_{ij}, \operatorname{Im} M_{ij}\sim\mathcal{N}(0, 1/2)$（$i<j$），分布关于酉群 $U(n)$ 共轭不变。
> 3. **高斯辛系综**（$\mathrm{GSE}_n$，$\beta=4$）：$M_n$ 为四元数自对偶阵（视为具 Kramers 二重简并的 $2n\times 2n$ 复 Hermitian 阵），其 $n$ 个相异实特征值服从下文 $\beta=4$ 联合律，分布关于紧辛群 $\mathrm{Sp}(n)$ 共轭不变。
>
> 按群作用做谱分解坐标变换（Weyl 积分公式），上述三类系综的未排序实特征值 $\lambda = (\lambda_1, \dots, \lambda_n)\in{\mathbb{R}}^n$ 共享统一的 **Dyson $\beta$-系综**联合概率密度（进而可解析延拓至任意逆温度 $\beta > 0$）：
>
> $$
> p_{n,\beta}(\lambda_1, \dots, \lambda_n) = \frac{1}{Z_{n,\beta}}\,|\Delta(\lambda)|^\beta \exp\!\left(-\frac{\beta}{4}\sum_{i=1}^n \lambda_i^2\right), \tag{11.1}
> $$
>
> 其中 $\Delta(\lambda) \coloneqq \prod_{1\le i < j \le n}(\lambda_j - \lambda_i)$ 为 Vandermonde 行列式，$Z_{n,\beta}$ 为 Selberg 归一化配分函数。

将 (11.1) 改写为统计力学 Gibbs 形式，即可看到特征值统计的库仑气体（log-gas）物理本质：

$$
p_{n,\beta}(\lambda) = \frac{1}{Z_{n,\beta}}\exp\!\bigl(-\beta\,\mathcal{H}_n(\lambda)\bigr), \quad
  \mathcal{H}_n(\lambda) \coloneqq \frac{1}{4}\sum_{i=1}^n \lambda_i^2 - \sum_{1\le i < j \le n}\ln|\lambda_j - \lambda_i|.
$$

这里 $n$ 个特征值如同受限于一维实轴、在二次外势 $\frac{1}{4}x^2$ 中受二维对数库仑排斥力 $-\ln|\lambda_j - \lambda_i|$ 相互作用的带电粒子，而 $\beta$ 扮演逆温度角色。当两特征值靠近（$|\lambda_j - \lambda_i|\to 0$）时，因子 $|\lambda_j - \lambda_i|^\beta$ 强迫密度按 $\beta$ 次幂趋于零，这就是**能级排斥**（level repulsion）。对归一化矩阵 $H_n \coloneqq M_n/\sqrt{n}$，令 $x_i = \lambda_i/\sqrt{n}$。去掉与构型无关的常数后，$\mathcal H_n/n^2$ 等于在下式中取经验测度 $\mu_n$ 并略去双重积分对角项所得的离散能量。连续极限对应的位势泛函为

$$
\mathcal{E}[\mu] \coloneqq \frac{1}{4}\int_{\mathbb{R}} x^2\,\mathrm{d}\mu(x) - \frac{1}{2}\iint_{{\mathbb{R}}^2}\ln|x - y|\,\mathrm{d}\mu(x)\,\mathrm{d}\mu(y)
$$

其平衡条件是 $\frac14 x^2-\int\ln|x-y|\,\mathrm{d}\mu(y)$ 在支集上为常数，在支集外不低于此常数。支集内部求导得 $\operatorname{p.v.}\int_{\mathbb{R}} \frac{\mathrm{d}\mu(y)}{x-y} = \frac{x}{2}$。满足上述平衡条件的唯一极小值点是 Wigner 半圆律 $\rho_{\mathrm{sc}}(x) = \frac{1}{2\pi}\sqrt{4-x^2}\,\mathbf{1}_{[-2,2]}(x)$（与 $\beta > 0$ 无关）。

### 11.1.2 Gaudin–Mehta 方法、Christoffel–Darboux 核与 Fredholm 行列式

当 $\beta = 2$ 时，联合密度 (11.1) 中不含绝对值的平方因子 $\Delta(\lambda)^2$ 允许用正交多项式将整个 $n$ 体联合密度精确写为单核行列式，从而与第 10 章的行列式点过程（DPP）完全对接。记概率论归一化 **Hermite 多项式**（probabilist's Hermite polynomials）为首一多项式

$$
\mathrm{He}_k(x) \coloneqq (-1)^k e^{x^2/2}\frac{\mathrm{d}^k}{\mathrm{d} x^k} e^{-x^2/2} \qquad (k = 0, 1, 2, \dots),
$$

其关于高斯权 $e^{-x^2/2}$ 正交且 $\int_{\mathbb{R}} \mathrm{He}_j(x)\mathrm{He}_k(x) e^{-x^2/2}\,\mathrm{d} x = \sqrt{2\pi}\,k!\,\delta_{jk}$。定义 $L^2({\mathbb{R}})$ 中的标准正交 **Hermite 函数**

$$
\psi_k(x) \coloneqq \frac{1}{(2\pi)^{1/4}\sqrt{k!}}\,\mathrm{He}_k(x)\,e^{-x^2/4}, \qquad \int_{\mathbb{R}} \psi_j(x)\psi_k(x)\,\mathrm{d} x = \delta_{jk}, \tag{11.2}
$$

并构造 $n$ 阶投影关联核 $K_n(x, y) \coloneqq \sum_{k=0}^{n-1}\psi_k(x)\psi_k(y)$。

> [!IMPORTANT] 命题 11.2（Gaudin–Mehta 行列式结构与 Christoffel–Darboux 核）
> 对于 $\mathrm{GUE}_n$ 的特征值 $\lambda_1,\dots,\lambda_n$，核 $K_n$ 定义 $L^2({\mathbb{R}})$ 上的秩 $n$ 正交投影算子（$K_n^2 = K_n$，$\operatorname{Tr}(K_n) = n$），且成立如下三组精确恒等式：
>
> 1. **行列式点过程表示**：联合密度与 $k$-点关联函数（$1\le k \le n$）分别为
>
> $$
> \begin{aligned}
> p_{n,2}(\lambda_1,\dots,\lambda_n) &= \frac{1}{n!}\det\bigl(K_n(\lambda_i, \lambda_j)\bigr)_{i,j=1}^n,  \\
>     \rho_k^{(n)}(x_1,\dots,x_k) &= \det\bigl(K_n(x_i, x_j)\bigr)_{i,j=1}^k.
> \end{aligned} \tag{11.3}
> $$
> 2. **Christoffel–Darboux 求和公式**：对任意 $x\neq y$ 有
>
> $$
> K_n(x, y) = \sqrt{n}\,\frac{\psi_n(x)\psi_{n-1}(y) - \psi_{n-1}(x)\psi_n(y)}{x - y}, \tag{11.4}
> $$
>
>   对角线上取极限得 $K_n(x, x) = \sqrt{n}\bigl(\psi_n'(x)\psi_{n-1}(x) - \psi_{n-1}'(x)\psi_n(x)\bigr)$。
> 3. **Fredholm 行列式空隙公式**：对任意有界可测函数 $g:{\mathbb{R}}\to{\mathbb{R}}$，生成泛函满足 $\mathbb{E}\bigl[\prod_{i=1}^n(1+g(\lambda_i))\bigr] = \det(I + g K_n)_{L^2({\mathbb{R}})}$。特别地，取 $g = -\mathbf{1}_{[t,\infty)}$ 得最大特征值的精确分布函数
>
> $$
> {\mathbb{P}}\bigl(\lambda_{\max}(M_n) \le t\bigr) = \det\bigl(I - K_n\big|_{[t,\infty)}\bigr), \tag{11.5}
> $$
>
>   其中区间 $I\subseteq{\mathbb{R}}$ 上具有连续核的迹类积分算子 $K$ 的 **Fredholm 行列式**（Fredholm determinant）定义为级数展开
>
> $$
> \det(I - K) \coloneqq 1 + \sum_{m=1}^\infty \frac{(-1)^m}{m!}\int_{I^m}\det\bigl(K(x_i, x_j)\bigr)_{i,j=1}^m\,\mathrm{d} x_1\cdots\mathrm{d} x_m. \tag{11.6}
> $$

**证明.** (1) 因 $\mathrm{He}_k$ 为 $k$ 次首一多项式，对 Vandermonde 矩阵 $(\lambda_i^{j-1})_{i,j=1}^n$ 施行不改变行列式的初等列变换，立得 $\Delta(\lambda) = \det(\mathrm{He}_{j-1}(\lambda_i))_{i,j=1}^n$。将每行乘以 $e^{-\lambda_i^2/4}$、第 $j$ 列除以 $(2\pi)^{1/4}\sqrt{(j-1)!}$，令矩阵 $A_{ij} \coloneqq \psi_{j-1}(\lambda_i)$，则

$$
\Delta(\lambda)^2\prod_{i=1}^n e^{-\lambda_i^2/2} = C_n\,\bigl(\det A\bigr)^2 = C_n\,\det(A A^T) = C_n\,\det\bigl(K_n(\lambda_i, \lambda_j)\bigr)_{i,j=1}^n,
$$

其中 $(AA^T)_{ij} = \sum_{k=0}^{n-1}\psi_k(\lambda_i)\psi_k(\lambda_j) = K_n(\lambda_i,\lambda_j)$，常数 $C_n = (2\pi)^{n/2}\prod_{k=0}^{n-1} k!$。为定出归一化常数并同时证明 (3)，对任意可测函数 $h$ 应用 **Andréief 恒等式**（展开两个行列式乘积并对各坐标独立积分后重组）：

$$
\begin{aligned}
\frac{1}{n!}\int_{{\mathbb{R}}^n} \bigl(\det A\bigr)^2 \prod_{i=1}^n h(\lambda_i)\,\mathrm{d}\lambda
  &= \frac{1}{n!}\sum_{\sigma,\tau\in S_n}\operatorname{sgn}(\sigma\tau)\prod_{i=1}^n\int_{\mathbb{R}} \psi_{\sigma(i)-1}(x)\psi_{\tau(i)-1}(x)h(x)\,\mathrm{d} x \\
  &= \det\!\left(\int_{\mathbb{R}} \psi_j(x)\psi_k(x) h(x)\,\mathrm{d} x\right)_{j,k=0}^{n-1}.
\end{aligned}
$$

取 $h\equiv 1$ 并利用正交性 $\int_{\mathbb{R}} \psi_j\psi_k\,\mathrm{d} x = \delta_{jk}$，上式右端恰为 $\det(I_n) = 1$，故 $Z_{n,2} = n!\,C_n$，证得 (11.3)。再取 $h(x) = 1 + g(x)$，得 $\mathbb{E}\bigl[\prod_{i=1}^n(1 + g(\lambda_i))\bigr] = \det(\delta_{jk} + \langle \psi_j, g\psi_k\rangle)_{j,k=0}^{n-1}$。
将有限秩算子 $g K_n$ 写为 $B C$（其中 $C:L^2({\mathbb{R}})\to{\mathbb{C}}^n$ 为 $f\mapsto (\langle\psi_j, f\rangle)_{j=0}^{n-1}$，$B:{\mathbb{C}}^n\to L^2({\mathbb{R}})$ 为 $c\mapsto g\sum_j c_j \psi_j$），由 Sylvester 算子行列式恒等式 $\det(I + BC) = \det(I + CB)$ 即得上式等于 $\det(I + g K_n)_{L^2({\mathbb{R}})}$。取 $g = -\mathbf{1}_{[t,\infty)}$，因 $\prod_{i=1}^n(1 - \mathbf{1}_{[t,\infty)}(\lambda_i)) = \mathbf{1}_{\{\lambda_{\max}\le t\}}$，立刻导出 (11.5)；将生成泛函按 $g$ 展开并比对系数即得 $k$-点关联函数 $\rho_k^{(n)} = \det(K_n(x_i,x_j))_{i,j=1}^k$ 与 Fredholm 展开 (11.6)。

(2) Christoffel–Darboux 公式 (11.4) 由三项递推 $x\psi_k = \sqrt{k+1}\psi_{k+1} + \sqrt{k}\psi_{k-1}$ 经伸缩求和立得（具体检验见习题 11.2）。 $\blacksquare$

### 11.1.3 体正弦核、边缘 Airy 核与 Tracy–Widom 分布

Christoffel–Darboux 公式 (11.4) 将含 $n$ 项求和的核 $K_n$ 压缩为仅涉及相邻两阶 Hermite 函数 $\psi_n, \psi_{n-1}$ 的闭式表达，使微观极限分析化归为单阶正交函数的渐近分析。

> [!IMPORTANT] 定理 11.3（体极限正弦核与边缘极限 Airy 核）
> 设 $K_n$ 为 $\mathrm{GUE}_n$ 的 Hermite 核 (11.4)。
>
> 1. **体部微观极限（正弦核）**：对半圆律内部任意点 $E\in(-2, 2)$，局部平均密度为 $\rho_{\mathrm{sc}}(E) = \frac{1}{2\pi}\sqrt{4-E^2} > 0$。作单位平均间距缩放 $x_n(u) \coloneqq \sqrt{n} E + \frac{u}{\sqrt{n}\rho_{\mathrm{sc}}(E)}$，则在任意紧集上一致成立
>
> $$
> \frac{1}{\sqrt{n}\rho_{\mathrm{sc}}(E)}\,K_n\bigl(x_n(u), x_n(v)\bigr) \xrightarrow{n\to\infty} K_{\mathrm{sine}}(u, v) \coloneqq \frac{\sin\bigl(\pi(u - v)\bigr)}{\pi(u - v)} \tag{11.7}
> $$
>
>   （当 $u=v$ 时取极限值 $1$）。
> 2. **软边缘微观极限（Airy 核）**：在谱右端点 $2\sqrt{n}$ 处作 $n^{-1/6}$ 边缘缩放 $x_n(u) \coloneqq 2\sqrt{n} + n^{-1/6} u$（对应归一化阵 $H_n = M_n/\sqrt{n}$ 的 $2 + n^{-2/3} u$）。对任意 $s\in{\mathbb{R}}$，重标度核算子在 $L^2([s,\infty))$ 上按迹范数收敛至 **Airy 核**（Airy kernel）：
>
> $$
> \begin{aligned}
>     n^{-1/6} K_n\bigl(x_n(u), x_n(v)\bigr)
>     &\xrightarrow{n\to\infty}
>      K_{\mathrm{Airy}}(u, v)
>      \coloneqq \frac{\mathrm{Ai}(u)\mathrm{Ai}'(v) - \mathrm{Ai}'(u)\mathrm{Ai}(v)}{u - v} \\
>     &= \int_0^\infty \mathrm{Ai}(u + t)\mathrm{Ai}(v + t)\,\mathrm{d} t,
>   \end{aligned} \tag{11.8}
> $$
>
>   其中 $\mathrm{Ai}$ 为 Airy 方程 $y''(z) = z y(z)$ 沿正实轴衰减的唯一标准解，对角线取值 $K_{\mathrm{Airy}}(u, u) = \mathrm{Ai}'(u)^2 - u\,\mathrm{Ai}(u)^2$。

**证明要点.** 由 Hermite 多项式微分方程 $\mathrm{He}_k'' - x\mathrm{He}_k' + k\mathrm{He}_k = 0$ 直接验证，Hermite 函数 $\psi_k$ 满足一维量子谐振子 Schrödinger 方程：

$$
\psi_k''(x) = \left(\frac{x^2}{4} - k - \frac{1}{2}\right)\psi_k(x).
$$

在体部 $x = \sqrt{n} E + \frac{u}{\sqrt{n}\rho_{\mathrm{sc}}(E)}$ 处，势能项为 $\frac{x^2}{4} - n = -n\bigl(1 - E^2/4\bigr) + O(1) = -n\pi^2\rho_{\mathrm{sc}}(E)^2 + O(1)$，而 $\frac{\mathrm{d}^2}{\mathrm{d} x^2} = n\rho_{\mathrm{sc}}(E)^2\frac{\mathrm{d}^2}{\mathrm{d} u^2}$，故关于局部坐标 $u$ 化为常系数简谐振动方程 $\tilde{\psi}_n''(u) \approx -\pi^2 \tilde{\psi}_n(u)$。由 Plancherel–Rotach 渐近（利用稳相法分析积分表示 $\psi_k(x) \propto e^{x^2/4}\int_{\mathbb{R}} e^{\mathrm{i}x\xi - \xi^2/2}(\mathrm{i}\xi)^k\,\mathrm{d}\xi$），$\psi_n$ 与 $\psi_{n-1}$ 近似为相位差与 $E$ 相关的正余弦振荡，代入 (11.4) 经积化和差即消去快速振荡相位，仅余平移不变的 $\frac{\sin(\pi(u-v))}{\pi(u-v)}$。

在经典转折点（软边缘）$x = 2\sqrt{n} + n^{-1/6} u$ 处，势能零点线性展开为 $\frac{x^2}{4} - n - \frac{1}{2} = n^{1/3} u + O(1)$，而 $\frac{\mathrm{d}^2}{\mathrm{d} x^2} = n^{1/3}\frac{\mathrm{d}^2}{\mathrm{d} u^2}$，两项主阶 $n^{1/3}$ 精确抵消，导出 Airy 方程 $\tilde{\psi}_n''(u) \approx u\,\tilde{\psi}_n(u)$。更精细的鞍点渐近给出 $n^{1/12}\psi_n(2\sqrt{n} + n^{-1/6}u) \to \mathrm{Ai}(u)$ 以及 $n^{5/12}\bigl(\psi_n - \psi_{n-1}\bigr)(2\sqrt{n} + n^{-1/6}u) \to -\mathrm{Ai}'(u)$，代入 (11.4) 化简即得 $K_{\mathrm{Airy}}(u, v)$ 的分式形式。至于 (11.8) 中的积分恒等式，利用 $\mathrm{Ai}''(z) = z\mathrm{Ai}(z)$ 计算导数：

$$
\begin{aligned}
&\frac{\mathrm{d}}{\mathrm{d} t}\bigl(\mathrm{Ai}'(u+t)\mathrm{Ai}(v+t) - \mathrm{Ai}(u+t)\mathrm{Ai}'(v+t)\bigr) \\
  &\qquad = \bigl((u+t) - (v+t)\bigr)\mathrm{Ai}(u+t)\mathrm{Ai}(v+t)
   = (u - v)\mathrm{Ai}(u+t)\mathrm{Ai}(v+t).
\end{aligned}
$$

结合 $\mathrm{Ai}(z)$ 与 $\mathrm{Ai}'(z)$ 在 $z\to+\infty$ 处的超指数衰减 $\exp(-\frac{2}{3}z^{3/2})$，沿 $t\in[0,\infty)$ 积分即证该积分分解，并由此可控制 $K_n|_{[x_n(s),\infty)} \to K_{\mathrm{Airy}}|_{[s,\infty)}$ 的迹范数收敛（迹类性关键估计见习题 11.5）。 $\blacksquare$

由于 Fredholm 行列式 $K \mapsto \det(I - K)$ 在迹类算子空间上连续，结合命题 11.2 与定理 11.3 即得 $\mathrm{GUE}_n$ 最大特征值的精确边缘极限分布；进一步利用四元数行列式（Pfaffian）方法，可对 $\beta = 1, 2, 4$ 统一给出可积微分方程刻画。

> [!IMPORTANT] 定理 11.4（Tracy–Widom 分布 $F_1, F_2, F_4$ 的 Painlevé II 表示与尾部渐近）
> 设 $q:{\mathbb{R}}\to{\mathbb{R}}$ 为 Painlevé II 非线性微分方程
>
> $$
> q''(x) = x\,q(x) + 2\,q(x)^3 \tag{11.9}
> $$
>
> 满足边值渐近 $q(x) \sim \mathrm{Ai}(x)$（$x\to+\infty$）的唯一 **Hastings–McLeod 解**。在 $L^2([0,\infty))$ 上定义自伴迹类积分算子 $(T_s f)(u) \coloneqq \int_0^\infty \mathrm{Ai}(u + v + s) f(v)\,\mathrm{d} v$。则：
>
> 1. **Fredholm 行列式与 Painlevé II 表示**：对归一化高斯系综 $H_n = M_n/\sqrt{n}$（$\beta\in\{1,2,4\}$），边缘重标度最大特征值 $\chi_{n,\beta} \coloneqq n^{2/3}\bigl(\lambda_{\max}(H_n) - 2\bigr)$ 依分布收敛至 **Tracy–Widom 分布**（Tracy–Widom distribution）$\mathrm{TW}_\beta$，其累积分布函数满足
>
> $$
> \begin{align*}
> F_2(s) &= \det\!\bigl(I - K_{\mathrm{Airy}}\big|_{[s,\infty)}\bigr) = \det(I - T_s^2) = \exp\!\left(-\int_s^\infty (x - s)\,q(x)^2\,\mathrm{d} x\right), \tag{11.10} \\
>     F_1(s) &= \det(I - T_s) = \sqrt{F_2(s)}\exp\!\left(-\frac{1}{2}\int_s^\infty q(x)\,\mathrm{d} x\right), \tag{11.11} \\
>     F_4^{\mathrm{TW}}(u) &\coloneqq \frac{1}{2}\bigl(\det(I - T_u) + \det(I + T_u)\bigr) = \sqrt{F_2(u)}\cosh\!\left(\frac{1}{2}\int_u^\infty q(x)\,\mathrm{d} x\right), \tag{11.12}
> \end{align*}
> $$
>
>   其中在统一标度 $\chi_{n,\beta}$ 下，$\chi_{n,1}\xrightarrow{d} F_1$，$\chi_{n,2}\xrightarrow{d} F_2$，而 $\chi_{n,4}\xrightarrow{d} F_4(s) \coloneqq F_4^{\mathrm{TW}}(2^{2/3} s)$（经典规范下若以 $2^{-2/3}n^{-2/3}$ 缩放，极限分布函数直接为 $F_4^{\mathrm{TW}}$）。
> 2. **左右非对称尾部**：在统一标度 $F_\beta$（$\beta\in\{1,2,4\}$）下，存在显著的非对称超指数衰减：
>
> $$
> \begin{aligned}
>     \ln F_\beta(s) &= -\frac{\beta}{24}|s|^3 + O(|s|^{3/2}) \qquad (s\to-\infty), \\
>     \ln\bigl(1 - F_\beta(s)\bigr) &= -\frac{2\beta}{3} s^{3/2} + O(\ln s) \qquad (s\to+\infty).
>   \end{aligned} \tag{11.13}
> $$
>
>   具体而言，$F_2$ 呈左尾 $-|s|^3/12$ 与右尾 $-\frac{4}{3}s^{3/2}$，而 $F_1$ 呈左尾 $-|s|^3/24$ 与右尾 $-\frac{2}{3}s^{3/2}$。

**证明要点.** 由 (11.8) 作平移 $x = u+s, y = v+s$ 立见 $K_{\mathrm{Airy}}(u+s, v+s) = \int_0^\infty \mathrm{Ai}(u+z+s)\mathrm{Ai}(z+v+s)\,\mathrm{d} z = (T_s^2)(u, v)$，从而 $\det(I - K_{\mathrm{Airy}}|_{[s,\infty)}) = \det(I - T_s^2) = \det(I - T_s)\det(I + T_s)$。令 $K_s \coloneqq K_{\mathrm{Airy}}|_{[s,\infty)}$，引入预解核 $R_s \coloneqq (I - K_s)^{-1} K_s$ 与边界值 $q(s) \coloneqq \bigl((I - K_s)^{-1}\mathrm{Ai}\bigr)(s)$。利用 Jacobi 公式 $\frac{\mathrm{d}}{\mathrm{d} s}\ln\det(I - K_s) = R_s(s, s)$，并对算子 $K_s$ 与乘法算子 $M_x$ 的交换子 $[M_x, K_s] = \mathrm{Ai}\otimes\mathrm{Ai}' - \mathrm{Ai}'\otimes\mathrm{Ai}$ 反复求导，可严格推得 $\frac{\mathrm{d}}{\mathrm{d} s} R_s(s,s) = -q(s)^2$ 以及 $q(s)$ 满足 Painlevé II 方程 (11.9)；将 $(\ln F_2)''(s) = -q(s)^2$ 在 $[s, \infty)$ 上两次积分即得 (11.10)。对 $\beta = 1, 4$，以 Pfaffian 矩阵核求导并将 $T_s$ 的特征值配对分解，同样可由同一函数 $q$ 导出 (11.11)–(11.12)。

最后由 (11.9) 直接验证非对称尾部 (11.13)：当 $x\to+\infty$ 时 $q(x)\sim\mathrm{Ai}(x)\sim \frac{1}{2\sqrt{\pi}x^{1/4}}e^{-\frac{2}{3}x^{3/2}}$，故 $\int_s^\infty q(x)\,\mathrm{d} x \sim \frac{1}{2\sqrt{\pi}s^{3/4}}e^{-\frac{2}{3}s^{3/2}}$ 且 $\int_s^\infty (x-s)q(x)^2\,\mathrm{d} x \sim \frac{1}{16\pi s^{3/2}}e^{-\frac{4}{3}s^{3/2}}$，代入 (11.10)–(11.12) 立即得出 $F_1, F_2$ 的右尾指数（对 $F_4^{\mathrm{TW}}(u)$，展开 $\sqrt{F_2}\cosh(\frac{1}{2}\int q)$ 时主阶 $u^{-3/2}e^{-\frac{4}{3}u^{3/2}}$ 精确相消，保留次主阶给出 $1 - F_4^{\mathrm{TW}}(u) \sim \frac{1}{128\pi u^3}e^{-\frac{4}{3}u^{3/2}}$，代入 $u = 2^{2/3}s$ 同样得 $-\frac{8}{3}s^{3/2}$）；当 $x\to-\infty$ 时方程 (11.9) 主导平衡为 $x q + 2 q^3 \approx 0$，即 $q(x) \sim \sqrt{-x/2}$，积分得

$$
\int_s^0 (x - s)\,q(x)^2\,\mathrm{d} x \sim \int_s^0 (x - s)\left(-\frac{x}{2}\right)\mathrm{d} x = \frac{|s|^3}{12},
  \qquad \int_s^0 q(x)\,\mathrm{d} x \sim \frac{\sqrt{2}}{3}|s|^{3/2},
$$

代入 (11.10)–(11.12) 并在 $F_4(s) = F_4^{\mathrm{TW}}(2^{2/3}s)$ 中计入 $(2^{2/3}|s|)^3/24 = |s|^3/6 = \frac{4}{24}|s|^3$，即统一证得左尾指数 $-\frac{\beta}{24}|s|^3$。 $\blacksquare$

#### 例 11.5（体正弦核能级排斥与 Riemann $\zeta$ 零点对偶关联）

由 (11.7) 与行列式点过程公式，GUE 体部归一化 $2$-点关联函数为

$$
R_2(u, v) = \det\begin{pmatrix} 1 & K_{\mathrm{sine}}(u, v) \\ K_{\mathrm{sine}}(v, u) & 1 \end{pmatrix} = 1 - \left(\frac{\sin(\pi r)}{\pi r}\right)^2, \qquad r \coloneqq |u - v|.
$$

当 $r\to 0$ 时，$R_2(r) = \frac{\pi^2}{3}r^2 + O(r^4)$ 按平方阶消失，体现 $\beta=2$ 强排斥；反观单位强度齐次 Poisson 点过程（无相互作用随机谱），其 $2$-点关联恒为 $1$，最近邻间距服从在原点取最大值的指数分布 $p_{\mathrm{Poi}}(s) = e^{-s}$。而在随机矩阵体部，相邻能级间距分布与 $2\times 2$ 高斯系综精确导出的 **Wigner 间隔猜想**（Wigner surmise）$p_1(s) = \frac{\pi}{2}s e^{-\pi s^2/4}$、$p_2(s) = \frac{32}{\pi^2}s^2 e^{-4s^2/\pi}$ 高度吻合（推导见习题 11.1）。跨学科地，卷六第 11 章讨论的 Montgomery 对偶关联猜想指出，Riemann $\zeta(\frac{1}{2} + \mathrm{i}t)$ 在临界线上的高处非平凡零点经平均密度 $\frac{1}{2\pi}\ln\frac{t}{2\pi}$ 展开后，其对关联函数同样精确满足 $1 - \bigl(\frac{\sin(\pi r)}{\pi r}\bigr)^2$，呈现与 GUE 体正弦核相同的量子混沌排斥统计。

## 11.2 尖峰随机矩阵与 BBP 相变

第 4 章已证明单尖峰样本协方差矩阵 $\Sigma = I_p + \theta v v^T$ 的特征值跃迁位置与主成分对齐度。本节将其系统推进至一般有限秩尖峰 Wigner 与尖峰 Wishart 模型，揭示离群特征值在亚临界、临界与超临界三态下的完整涨落相图，并由此导出高维矩阵低秩去噪的 Gavish–Donoho 最优奇异值收缩公式。

### 11.2.1 尖峰 Wigner 与尖峰 Wishart 模型的三态涨落相变

考虑两类高斯尖峰模型。固定秩 $r\ge 1$，取 $\theta_1 > \cdots > \theta_r > 0$，各模型中的尖峰方向均为确定性标准正交向量。

1. **尖峰 Wigner 模型**中，$M_n \coloneqq H_n + \sum_{i=1}^r \theta_i u_i u_i^*$，其中 $H_n$ 为归一化 $\mathrm{GOE}_n$（$\beta=1$）或 $\mathrm{GUE}_n$（$\beta=2$）。
2. **尖峰 Wishart 模型**中，$S_n \coloneqq \frac{1}{n}\Sigma^{1/2} Z Z^* \Sigma^{1/2}$，其中 $\Sigma \coloneqq I_p + \sum_{i=1}^r \theta_i v_i v_i^*$，$p=\lfloor\gamma n\rfloor$，$\gamma\in(0,\infty)$ 固定。矩阵 $Z\in{\mathbb{K}}^{p\times n}$ 的元素相互独立。实情形（$\beta=1$）下各元素服从 $\mathcal{N}(0,1)$，复情形（$\beta=2$）下各元素的实部与虚部独立且均服从 $\mathcal{N}(0,1/2)$。

> [!IMPORTANT] 定理 11.6（Baik–Ben Arous–Péché（BBP）相变与三态涨落定律）
> 在前述有限秩尖峰模型中，尖峰 Wigner 的临界阈值为 $\theta_c \coloneqq 1$（谱边缘 $\lambda_+ = 2$），尖峰 Wishart 的临界阈值为 $\theta_c \coloneqq \sqrt{\gamma}$（MP 谱边缘 $\lambda_+ = (1+\sqrt{\gamma})^2$）。记第 $i$ 大经验特征值与单位特征向量为 $(\lambda_i, \hat{w}_i)$，对应的尖峰方向为 $w_i$。除临界窗口内的 $\theta_1$ 外，各尖峰强度均固定。
>
> 1. 在**亚临界相**（$\theta_i<\theta_c$），$\lambda_i \xrightarrow{\text{a.s.}} \lambda_+$，特征向量与真信号渐近正交，即 $|\langle \hat{w}_i,w_i\rangle|^2 \xrightarrow{\text{a.s.}} 0$。当所有尖峰均亚临界时，最大特征值呈 $n^{-2/3}$ 尺度的 Tracy–Widom $\mathrm{TW}_\beta$ 涨落。
> 2. 在**临界窗口**内，取 $\theta_1=\theta_c+w\,n^{-1/3}$（$w\in{\mathbb{R}}$ 固定），其余尖峰均亚临界。最大特征值仍在 $\lambda_+$ 附近以 $n^{-2/3}$ 尺度涨落，按相应模型的谱边缘尺度归一化后，极限为依赖于 $w$ 的变形 Tracy–Widom 分布。
> 3. 在**超临界相**（$\theta_i>\theta_c$），$\lambda_i$ 脱离连续谱，主成分保持正对齐度，特征值呈 $n^{-1/2}$ 尺度的高斯涨落。
>
> - **尖峰 Wigner（$\theta_i > 1$）**：$\lambda_i \xrightarrow{\text{a.s.}} \lambda_{\mathrm{W}}(\theta_i) \coloneqq \theta_i + \theta_i^{-1}$，$|\langle \hat{u}_i, u_i\rangle|^2 \xrightarrow{\text{a.s.}} 1 - \theta_i^{-2}$，且
>
> $$
> \sqrt{n}\bigl(\lambda_i(M_n) - \lambda_{\mathrm{W}}(\theta_i)\bigr) \xrightarrow{d} \mathcal{N}\!\left(0,\; \frac{2}{\beta}\bigl(1 - \theta_i^{-2}\bigr)\right). \tag{11.14}
> $$
> - **尖峰 Wishart（$\theta_i > \sqrt{\gamma}$）**：$\lambda_i \xrightarrow{\text{a.s.}} \lambda_{\mathrm{BBP}}(\theta_i) \coloneqq (1+\theta_i)(1 + \gamma/\theta_i)$，$|\langle \hat{v}_i, v_i\rangle|^2 \xrightarrow{\text{a.s.}} \frac{1-\gamma/\theta_i^2}{1+\gamma/\theta_i}$，且
>
> $$
> \sqrt{n}\bigl(\lambda_i(S_n) - \lambda_{\mathrm{BBP}}(\theta_i)\bigr) \xrightarrow{d} \mathcal{N}\!\left(0,\; \frac{2}{\beta}(1+\theta_i)^2\!\left(1 - \frac{\gamma}{\theta_i^2}\right)\right). \tag{11.15}
> $$

**证明要点.** 以尖峰 Wigner 为例展示一般有限秩主方程与超临界高斯涨落的推导（秩一离群位置与重叠的完整 Stieltjes 推导留作习题 11.3；尖峰 Wishart 的秩一位置与重叠推导见第 4 章）。将扰动记作 $U \Theta U^*$（$U = [u_1,\dots,u_r]\in{\mathbb{C}}^{n\times r}$，$\Theta = \operatorname{diag}(\theta_1,\dots,\theta_r)$），记噪声预解阵 $G_0(z) \coloneqq (H_n - z I_n)^{-1}$。对落在体谱外的 $z > 2$，由 Weinstein–Aronszajn 行列式恒等式：

$$
\det(M_n - z I_n) = \det(H_n - z I_n)\,\det\!\bigl(I_r + \Theta\, U^* G_0(z) U\bigr).
$$

由谱外的各向同性半圆律，对任意固定 $z>2$ 成立 $U^* G_0(z) U = m_{\mathrm{sc}}(z) I_r + O_{{\mathbb{P}}}(n^{-1/2})$，其中 $m_{\mathrm{sc}}(z) = \frac{-z + \sqrt{z^2-4}}{2}$。于是 $r$ 个尖峰在一阶极限下彼此解耦，离群特征值精确对应 $1 + \theta_i m_{\mathrm{sc}}(z) = 0$ 的解 $\lambda_0 = \theta_i + \theta_i^{-1}$（存在当且仅当 $\theta_i > 1$，此时 $m_{\mathrm{sc}}(\lambda_0) = -\theta_i^{-1}$ 且由 $m_{\mathrm{sc}}^2 + z m_{\mathrm{sc}} + 1 = 0$ 求导得 $m_{\mathrm{sc}}'(\lambda_0) = (\theta_i^2 - 1)^{-1}$）。

为推导超临界高斯涨落 (11.14)，先取 $r=1$ 且 $\theta > 1$。由 $\mathrm{GOE}/\mathrm{GUE}$ 的正交/酉不变性，不妨设 $u = e_1$，主方程为 $1 + \theta\,G_{0,11}(\lambda_1) = 0$。在 $\lambda_0 = \theta + \theta^{-1}$ 处对 $G_{0,11}(\lambda_1)$ 一阶 Taylor 展开，利用 $\frac{\mathrm{d}}{\mathrm{d} z} G_0(z) = G_0(z)^2$ 且 $(G_0(\lambda_0)^2)_{11}\xrightarrow{{\mathbb{P}}} m_{\mathrm{sc}}'(\lambda_0)$，得 $\lambda_1 - \lambda_0 = -\frac{G_{0,11}(\lambda_0) - m_{\mathrm{sc}}(\lambda_0)}{m_{\mathrm{sc}}'(\lambda_0)} + o_{{\mathbb{P}}}(n^{-1/2})$。由 Schur 补公式，$G_{0,11}(z) = \bigl(H_{11} - z - h^* G^{(1)}(z) h\bigr)^{-1}$，其中 $h\in{\mathbb{K}}^{n-1}$ 为 $H_n$ 第一列除去对角元后的向量，$G^{(1)}(z)$ 为删去第一行第一列子阵的预解阵且独立于 $(H_{11}, h)$。利用恒等式 $m_{\mathrm{sc}}(z) = (-z - m_{\mathrm{sc}}(z))^{-1}$ 线性化得

$$
G_{0,11}(\lambda_0) - m_{\mathrm{sc}}(\lambda_0) = -m_{\mathrm{sc}}(\lambda_0)^2\,\bigl(H_{11} - \Delta_n\bigr) + o_{{\mathbb{P}}}(n^{-1/2}),
$$

其中 $\Delta_n \coloneqq h^* G^{(1)}(\lambda_0) h - m_{\mathrm{sc}}(\lambda_0)$。在高斯系综下，$H_{11}$ 与 $h$ 独立，$\operatorname{Var}(H_{11}) = \frac{2}{\beta n}$，而二次型 $h^* G^{(1)}(\lambda_0) h$ 在给定 $G^{(1)}(\lambda_0)$ 下的条件方差为 $\frac{2}{\beta n^2}\operatorname{Tr}\bigl(G^{(1)}(\lambda_0)^2\bigr) = \frac{2}{\beta n} m_{\mathrm{sc}}'(\lambda_0)+o_{{\mathbb{P}}}(n^{-1})$（由谱边缘收敛及谱分布弱收敛，且谱外局部律给出 $\frac{1}{n}\operatorname{Tr} G^{(1)} - m_{\mathrm{sc}} = o_{{\mathbb{P}}}(n^{-1/2})$）。因此 $\sqrt{n}(H_{11} - \Delta_n)$ 依中心极限定理趋于零均值高斯分布，方差为 $\frac{2}{\beta}(1 + m_{\mathrm{sc}}'(\lambda_0)) = \frac{2}{\beta}\frac{\theta^2}{\theta^2 - 1}$。乘以系数 $m_{\mathrm{sc}}(\lambda_0)^4 / m_{\mathrm{sc}}'(\lambda_0)^2 = \theta^{-4}(\theta^2 - 1)^2$，立刻算出

$$
\operatorname{Var}\bigl(\sqrt{n}(\lambda_1 - \lambda_0)\bigr) \longrightarrow \frac{2}{\beta}\frac{\theta^2 - 1}{\theta^2} = \frac{2}{\beta}\left(1 - \frac{1}{\theta^2}\right),
$$

即证 (11.14)。尖峰 Wishart 模型的 (11.15) 以完全类似的留一二次型展开导出，而当 $\theta\downarrow\theta_c$ 时两式渐近方差均归零，恰对应涨落尺度收缩至 $n^{-2/3}$ 临界相。 $\blacksquare$

### 11.2.2 矩形尖峰矩阵与 Gavish–Donoho 最优奇异值收缩

在实际矩阵去噪、信号处理与低秩逼近（参见卷十第 2 章 SVD 逼近与卷十第 4 章随机化 SVD）中，观测对象常为矩形信号加噪声矩阵。BBP 机制表明：不仅弱信号会被噪声淹没，即便超临界信号，其样本奇异值也会系统性偏大，且样本左右奇异向量相对真实方向存在不可逆转角。因此最优去噪绝非简单截断或保留原奇异值，而必须施以精确收缩。

> [!IMPORTANT] 命题 11.7（矩形 BBP 相变与 Gavish–Donoho 最优奇异值收缩）
> 设观测矩阵 $Y = X + n^{-1/2} Z \in {\mathbb{R}}^{m\times n}$（$m \le n$，纵横比 $m/n \to \gamma \in (0, 1]$），其中未知的确定性固定秩信号 $X = \sum_{i=1}^r \sigma_i u_i v_i^T$（$\sigma_1 > \cdots > \sigma_r > 0$，$u_i\in{\mathbb{R}}^m$ 与 $v_i\in{\mathbb{R}}^n$ 各自标准正交），噪声阵 $Z$ 的元素独立同分布、均值 $0$、方差 $1$ 且四阶矩有限。记 $Y$ 的经验奇异值分解为 $Y = \sum_{k=1}^m y_k \hat{u}_k \hat{v}_k^T$（噪声主体奇异值右端点为 $y_+ \coloneqq 1 + \sqrt{\gamma}$）。则：
>
> 1. **矩形奇异值 BBP 相变**：当且仅当 $\sigma_i > \gamma^{1/4}$ 时，第 $i$ 经验奇异值脱离体谱，且几乎必然满足
>
> $$
> \begin{align*}
> y_i &\xrightarrow{\text{a.s.}} y(\sigma_i) \coloneqq \frac{\sqrt{(\sigma_i^2 + 1)(\sigma_i^2 + \gamma)}}{\sigma_i} > 1 + \sqrt{\gamma}, \tag{11.16} \\
>     \langle \hat{u}_i, u_i\rangle^2 &\xrightarrow{\text{a.s.}} \frac{\sigma_i^4 - \gamma}{\sigma_i^2(\sigma_i^2 + \gamma)},
>     \qquad
>     \langle \hat{v}_i, v_i\rangle^2 \xrightarrow{\text{a.s.}} \frac{\sigma_i^4 - \gamma}{\sigma_i^2(\sigma_i^2 + 1)}. \tag{11.17}
> \end{align*}
> $$
> 2. **Gavish–Donoho 最优 Frobenius 收缩器**：考虑基于前 $r$ 个经验奇异向量对的估计 $\widehat{X}_\eta = \sum_{k=1}^r \eta(y_k)\hat{u}_k\hat{v}_k^T$。在连续收缩函数中，下式对任意给定的信号强度都能使平方 Frobenius 误差 $\|\widehat{X}_\eta-X\|_F^2$ 的极限达到最小：
>
> $$
> \eta_{\mathrm{GD}}^*(y) = \begin{cases}
>       y^{-1}\sqrt{(y^2-1-\gamma)^2-4\gamma}, & y>1+\sqrt\gamma,\\
>       0,& 0\le y\le 1+\sqrt\gamma .
>     \end{cases} \tag{11.18}
> $$

**证明.** (1) 将矩形阵 $Y$ 嵌入 $(m+n)\times(m+n)$ 对称分块阵 $\widetilde{Y} = \begin{pmatrix} 0 & Y \\ Y^T & 0 \end{pmatrix}$，其正特征值恰为 $Y$ 的奇异值；利用与定理 11.6 同构的行列式主方程 $\sigma^2 y^2 m_1(y^2) m_2(y^2) = 1$（其中 $m_1, m_2$ 分别为 $\frac{1}{n}ZZ^T$ 与 $\frac{1}{n}Z^T Z$ 的 MP 极限 Stieltjes 变换）及预解留数即导出 (11.16)–(11.17)。

(2) 对于固定的 $k\le r$，若 $\sigma_k\le\gamma^{1/4}$，则 $y_k\to y_+$ 且样本奇异向量与信号方向的重叠趋于零，相应的最优极限系数为零。不同离群信号对之间的交叉重叠也趋于零，故可对每个超临界项 $\sigma_i > \gamma^{1/4}$（记其左右余弦极限为 $c_u, c_v \ge 0$）独立优化二次函数 $\|\eta\,\hat{u}_i\hat{v}_i^T - \sigma_i u_i v_i^T\|_F^2 \xrightarrow{\text{a.s.}} \eta^2 + \sigma_i^2 - 2\eta\sigma_i c_u c_v$。关于 $\eta$ 求极小即得唯一最优点 $\eta^* = \sigma_i c_u c_v$。代入 (11.17) 与 (11.16) ，以下简记 $y_i=y(\sigma_i)$：

$$
\eta^* = \sigma_i\cdot\frac{\sigma_i^4 - \gamma}{\sigma_i^2\sqrt{(\sigma_i^2 + 1)(\sigma_i^2 + \gamma)}} = \frac{\sigma_i^4 - \gamma}{\sigma_i^2\, y_i} = \frac{\sigma_i^2 - \gamma/\sigma_i^2}{y_i}.
$$

由 (11.16) 平方得 $\sigma_i^2 + \gamma/\sigma_i^2 = y_i^2 - 1 - \gamma$，结合恒等式 $(\sigma_i^2 - \gamma/\sigma_i^2)^2 = (\sigma_i^2 + \gamma/\sigma_i^2)^2 - 4\gamma$ 并在超临界区 $\sigma_i^2 > \sqrt{\gamma}$ 取正平方根，即得 (11.18)。 $\blacksquare$

#### 例 11.8（最优收缩严格优于“神谕真奇异值”保留）

取方阵情形 $\gamma = 1$（噪声边缘 $y_+ = 2$），设真实秩一信号强度为 $\sigma = 2 > 1$。由 (11.16)–(11.17)，观测奇异值向上膨胀 $25\%$ 至 $y = 2 + \frac{1}{2} = 2.5$，左右奇异向量对齐度为 $c_u^2 = c_v^2 = 1 - \frac{1}{4} = 0.75$，而 (11.18) 化简为 $\eta_{\mathrm{GD}}^*(y) = \sqrt{y^2 - 4}$，给出 $\eta_{\mathrm{GD}}^*(2.5) = \sqrt{6.25 - 4} = 1.5$。比较三种估计的渐近平方 Frobenius 误差 $\eta^2 + 4 - 3\eta$：直接截断保留原奇异值（$\eta = 2.5$）误差为 $2.75$；即便“神谕”已知真奇异值并令 $\eta = \sigma = 2$，误差仍高达 $2.00$；而 Gavish–Donoho 收缩 $\eta^* = 1.5$ 将误差降至最低值 $1.75$。原因在于样本奇异向量 $\hat{u}, \hat{v}$ 已被高维噪声永久偏转，必须将幅值收缩至真实信号 $\sigma$ *之下*，方能在偏差与方向噪声之间达到最优折中。类似地，若仅允许硬阈值 $\eta_{\mathrm{HT}}(y) = y\mathbf{1}_{\{y > \tau\}}$，保留某项优于置零当且仅当 $y < 2\eta_{\mathrm{GD}}^*(y)$，在 $\gamma=1$ 时即导出经典的最优硬阈值 $\tau^* = 4/\sqrt{3}\approx 2.3094 > 2$。

## 11.3 普适性三步策略与自由概率接口

第 11.1 节的精确正交多项式方法高度依赖高斯系综的联合密度公式 (11.1)。然而数值与物理现象表明：在同一对称类内，只要独立矩阵元具零均值、同方差与适当尾部控制，无论矩阵元服从 Rademacher $\pm 1$、均匀分布还是连续非高斯律，体部正弦核与边缘 Tracy–Widom 律都完全相同。这种微观统计与矩阵元分布细节无关的现象称为**局部谱普适性**（local spectral universality）。

### 11.3.1 Erdős–Yau–Schlein 三步策略与 Tao–Vu 四矩定理

现代随机矩阵普适性的完整证明由三步协同闭环构成：先在最优微观尺度上建立确定性局部半圆律，再用 Dyson 布朗运动在极短时间内完成高斯局部弛豫，最后通过微扰比较消除短时高斯平滑。

> [!IMPORTANT] 定理 11.9（局部半圆律、特征值刚性与 Dyson 布朗运动）
> 设 $H_n$ 为归一化实对称（$\beta=1$）或复 Hermitian（$\beta=2$）Wigner 矩阵（独立上三角元零均值、非对角方差 $1/n$、对角方差 $2/(\beta n)$，$\sqrt n H_{ij}$ 满足一致亚指数尾界，复情形的非对角元实、虚部独立且方差各为 $1/(2n)$），记预解阵 $G(z) \coloneqq (H_n - z I_n)^{-1}$ 与经验 Stieltjes 变换 $m_n(z) \coloneqq \frac{1}{n}\operatorname{Tr} G(z)$。使用随机控制记号 $X_n \prec Y_n$ 表示对任意 $\varepsilon, D > 0$，存在 $n_0$ 使 $n\ge n_0$ 时 ${\mathbb{P}}(|X_n| > n^\varepsilon Y_n) \le n^{-D}$。
>
> 1. **局部半圆律**：对任意固定 $\varepsilon_0 > 0$，在谱域 $\{z = E + \mathrm{i}\eta : |E|\le 10,\; n^{-1+\varepsilon_0} \le \eta \le 10\}$ 上一致成立
>
> $$
> \max_{i,j}\bigl|G_{ij}(z) - m_{\mathrm{sc}}(z)\delta_{ij}\bigr| \prec \sqrt{\frac{\operatorname{Im} m_{\mathrm{sc}}(z)}{n\eta}} + \frac{1}{n\eta}, \qquad
>     \bigl|m_n(z) - m_{\mathrm{sc}}(z)\bigr| \prec \frac{1}{n\eta}. \tag{11.19}
> $$
>
>   由此立得**特征值刚性**（eigenvalue rigidity）$|\lambda_k - \gamma_k| \prec n^{-2/3}\min(k, n+1-k)^{-1/3}$（其中 $\gamma_k$ 为半圆律分位数 $\int_{-\infty}^{\gamma_k}\rho_{\mathrm{sc}}(x)\,\mathrm{d} x = \frac{k}{n}$）以及**特征向量完全离域化**（eigenvector delocalization）$\max_{1\le k\le n}\|u_k\|_\infty \prec n^{-1/2}$。
> 2. 为研究**Dyson 布朗运动与短时局部弛豫**，以给定的 Wigner 矩阵 $H_0$ 为初值，考虑矩阵 Ornstein–Uhlenbeck 流
>
> $$
> \mathrm{d} H_t = -\tfrac12 H_t\,\mathrm{d} t + \mathrm{d} W_t,
>     \qquad H_t = e^{-t/2}H_0 + \int_0^t e^{-(t-s)/2}\,\mathrm{d} W_s,
> $$
>
>   其中 $W_t$ 为独立于 $H_0$ 的矩阵布朗运动，$H_{\mathrm{G}}\coloneqq W_1$ 服从相应的归一化 $\mathrm{GOE}_n$ 或 $\mathrm{GUE}_n$。对每个固定的 $t$，有 $H_t\stackrel{d}{=}e^{-t/2}H_0+\sqrt{1-e^{-t}}\,H_{\mathrm{G}}$。几乎必然地，特征值在 $t>0$ 时互不碰撞，按 $\lambda_1(t)<\cdots<\lambda_n(t)$ 排序后满足 **Dyson 布朗运动**（Dyson Brownian motion，DBM）方程
>
> $$
> \mathrm{d}\lambda_i(t) = \sqrt{\frac{2}{\beta n}}\,\mathrm{d} B_i(t) + \left(-\frac{1}{2}\lambda_i(t) + \frac{1}{n}\sum_{j\neq i}\frac{1}{\lambda_i(t) - \lambda_j(t)}\right)\mathrm{d} t, \tag{11.20}
> $$
>
>   其中 $B_1,\dots,B_n$ 为独立标准布朗运动，其唯一不变测度恰为 $\mathrm{GOE}_n/\mathrm{GUE}_n$ 的特征值 Gibbs 密度。在局部半圆律与刚性条件下，体部微观关联在短时间 $t \gg n^{-1}$ 内弛豫至相应的正弦核统计（实情形为 Pfaffian 型，复情形为行列式型），而软边缘极值在 $t \gg n^{-1/3}$ 内弛豫至 Tracy–Widom $\mathrm{TW}_\beta$ 平衡。

**证明要点.** (1) 由 Schur 补公式，每个对角预解元满足

$$
G_{ii}(z) = \frac{1}{H_{ii} - z - \sum_{k,l\neq i} H_{ik} G^{(i)}_{kl}(z) H_{li}}
  = \frac{1}{-z - m_n(z) + \Upsilon_i(z)},
$$

其中涨落项 $\Upsilon_i(z)$ 吸收对角元 $H_{ii}$、留一迹差 $\frac{1}{n}(\operatorname{Tr} G - \operatorname{Tr} G^{(i)})$ 与独立二次型集中误差 $\sum_{k,l\neq i} H_{ik} G^{(i)}_{kl} H_{li} - \frac{1}{n}\operatorname{Tr} G^{(i)}$。借大偏差不等式控制 $\Upsilon_i$，并在 $\eta$ 上从宏观尺度 $\eta = O(1)$ 沿离散网格向下连续自举（continuity bootstrap）至最优尺度 $\eta = n^{-1+\varepsilon_0}$。再用涨落平均估计控制自洽方程的误差，结合二次方程在体部及边缘的不同稳定性界，即获 (11.19)。

特征向量完全离域化可从 (11.19) 在两行内导出：固定特征值 $\lambda_k$ 及 $\eta = n^{-1+\varepsilon}$，由谱分解

$$
\frac{|u_{k,i}|^2}{\eta} \le \sum_{j=1}^n \frac{\eta\,|u_{j,i}|^2}{(\lambda_j - \lambda_k)^2 + \eta^2} = \operatorname{Im} G_{ii}(\lambda_k + \mathrm{i}\eta) \prec \operatorname{Im} m_{\mathrm{sc}}(\lambda_k + \mathrm{i}\eta) + \frac{1}{n\eta} = O(1),
$$

立得 $|u_{k,i}|^2 \prec \eta = n^{-1+\varepsilon}$，因 $\varepsilon > 0$ 任意，即 $\|u_k\|_\infty \prec n^{-1/2}$。

(2) 随机积分项是中心高斯矩阵。由 Itô 等距，其协方差为 $W_1$ 的协方差乘以 $\int_0^t e^{-(t-s)}\,\mathrm{d} s=1-e^{-t}$，即得固定时刻的分布。在谱简单时，对特征值应用二阶微扰展开与第 3 章 Itô 公式得 $\mathrm{d}\lambda_i = u_i^*(\mathrm{d} H_t) u_i + \sum_{j\neq i}\frac{|u_i^*(\mathrm{d} W_t) u_j|^2}{\lambda_i - \lambda_j}$。
由高斯系综旋转不变性，一阶鞅项 $u_i^*(\mathrm{d} W_t) u_i$ 的二次变差为 $\frac{2}{\beta n}\mathrm{d} t$，而二阶 Itô 修正项的期望漂移为 $\frac{1}{n}\sum_{j\neq i}(\lambda_i - \lambda_j)^{-1}\mathrm{d} t$，合即 (11.20)。注意到势能 $V(\lambda) = \frac{1}{4}\sum_i\lambda_i^2 - \frac{1}{n}\sum_{i<j}\ln|\lambda_j-\lambda_i|$ 的负梯度恰为 (11.20) 的漂移项，由 Fokker–Planck 方程立知不变密度正比于 $\exp(-\beta n V(\lambda))$。局部弛豫的时间尺度可从相邻粒子的相互作用看出：典型间距 $\Delta$ 对应的排斥势曲率量级为 $(n\Delta^2)^{-1}$，故体部（$\Delta \asymp n^{-1}$）与边缘（$\Delta \asymp n^{-2/3}$）分别给出 $n^{-1}$ 和 $n^{-1/3}$ 的时间尺度。 $\blacksquare$

> [!IMPORTANT] 定理 11.10（Green 函数比较定理、Tao–Vu 四矩定理与完全普适性）
> 1. **Green 函数比较与 Tao–Vu 四矩定理**：设 $H_n, \widetilde{H}_n$ 为两个满足定理 11.9 条件的 Wigner 矩阵。若对所有 $(i, j)$ 及 $1\le k \le 4$ 均成立四阶矩匹配 $\mathbb{E}[H_{ij}^k] = \mathbb{E}[\widetilde{H}_{ij}^k]$（复情形含所有联合实虚部矩），则两者的体部重标度的固定阶关联测度（依光滑紧支测试函数）与重标度最大特征值分布具有完全相同的 $n\to\infty$ 极限。更一般地，若仅匹配前 $3$ 阶矩且四阶矩偏差满足 $\bigl|\mathbb{E}[H_{ij}^4] - \mathbb{E}[\widetilde{H}_{ij}^4]\bigr| \le C n^{-2} t$（$t \le n^{-c}$，$c>0$ 固定），则下述光滑预解阵统计的比较误差仍趋于零。
> 2. **完全体与边缘普适性（三步闭环）**：对任意满足定理 11.9 条件的 Wigner 矩阵 $H_n$（无须与高斯分布匹配三、四阶矩），其体部微观关联收敛至 $\mathrm{GOE}/\mathrm{GUE}$ 正弦核统计，且边缘最大特征值满足 $n^{2/3}\bigl(\lambda_{\max}(H_n) - 2\bigr) \xrightarrow{d} \mathrm{TW}_\beta$。

**证明要点.** (1) 将矩阵元位置按任意顺序排列为 $e_1,\dots,e_N$（$N = \frac{n(n+1)}{2}$），构造逐元替换的 Lindeberg 矩阵链 $H^{(0)} = H_n, H^{(1)}, \dots, H^{(N)} = \widetilde{H}_n$，相邻两阵仅在单个对称位置 $(a,b)$ 不同：记将该对称位置清零后的公共矩阵为 $Q$、基准预解 $G_0 \coloneqq (Q - zI)^{-1}$，则 $H^{(m-1)} = Q + \Delta_1$ 与 $H^{(m)} = Q + \Delta_2$ 均相差秩至多 $2$ 的微扰 $\Delta_j$（元量级 $O(n^{-1/2})$）。对预解 $G_j \coloneqq (Q + \Delta_j - zI)^{-1}$（$j=1,2$）分别作预解展开

$$
G_j - G_0 = \sum_{p=1}^{4} (-1)^p (G_0 \Delta_j)^p G_0 - (G_0 \Delta_j)^5 G_j,
$$

将目标光滑测试泛函 $F\bigl(\operatorname{Im} m_n(E + \mathrm{i}\eta)\bigr)$（其中 $\eta = n^{-1-\delta}$ 探查体部微观结构，或 $\eta = n^{-2/3-\delta}$ 探查软边缘）作至多 $4$ 阶 Taylor 展开。因为基准预解 $G_0$ 与 $(a,b)$ 位置元完全独立，且前 $4$ 阶矩匹配使 $G_1$ 与 $G_2$ 展开式中 $p=1,2,3,4$ 阶期望精确抵消；对体部略小于平均间距的 $\eta$，用刚性和离域化在谱分解中按离 $E$ 的距离分层求和，得 $\max_{ij}|G_{ij}|\prec n^{O(\delta)}$，清零一项后由预解恒等式仍有同样的界。取 $F$ 的前五阶导数有界，则，每步 $5$ 阶余项至多为 $O(n^{-5/2 + O(\delta)})$，对 $O(n^2)$ 个位置求和得总比较误差 $O(n^{-1/2 + O(\delta)}) \to 0$。若四阶矩只近似匹配，还需加上 $O(t n^{O(\delta)})$，取 $\delta$ 充分小即可。

(2) 给定任意一般 Wigner 阵 $H_n$，任取短时 $t = n^{-1+\varepsilon}$（体部）或 $t = n^{-1/3+\varepsilon}$（边缘）。容易构造初值 Wigner 阵 $H_0$，使经时间 $t$ 的 Ornstein–Uhlenbeck 高斯流 $H_t\stackrel{d}{=} e^{-t/2} H_0 + \sqrt{1-e^{-t}}H_{\mathrm{G}}$ 与目标阵 $H_n$ 的前 $3$ 阶矩完全一致、第 $4$ 阶矩仅差 $O(t\,n^{-2})$。具体地，对每个标准化实分量，若其三阶矩为 $a$，可将原分布以概率 $e^{3t/2}-1$ 替换为均值零、方差一、三阶矩 $2a$ 的两点分布（标准化 Bernoulli 分布的偏度可取任意实数）。这样初值三阶矩为 $e^{3t/2}a$，四阶矩只变动 $O(t)$。由步骤 1 与步骤 2，$H_t$ 已弛豫至 $\mathrm{GOE}/\mathrm{GUE}$ 局部平衡；再由步骤 3（Green 函数比较），$H_n$ 与 $H_t$ 的微观统计渐近不可区分，从而彻底摆脱四阶矩匹配限制。 $\blacksquare$

### 11.3.2 渐近自由性、$R/S$-变换、自由压缩与重尾矩阵概览

第 4 章与卷三第 22 章已建立非交换概率空间 $(\mathcal{A}, \varphi)$ 中的 Voiculescu 自由独立性、非交叉划分格 $\mathrm{NC}(n)$、自由累积量 $\kappa_n$ 与加性 $R$-变换 $R_{\mu\boxplus\nu} = R_\mu + R_\nu$。下面将其与随机矩阵显式对接，并引入处理矩阵乘积谱的 $S$-变换与自由压缩。

> [!IMPORTANT] 定理 11.11（独立高斯与 Haar 酉旋转矩阵的渐近自由性与从属方程）
> 在随机矩阵非交换概率空间 $\bigl(M_n(L^{\infty-}),\, \varphi_n \coloneqq \frac{1}{n}\mathbb{E}\operatorname{Tr}\bigr)$ 中：
>
> 1. **独立 GUE 与确定性阵的渐近自由性**：设 $A_n^{(1)},\dots,A_n^{(t)}$ 为相互独立的归一化 $\mathrm{GUE}_n$ 阵，$D_n$ 为确定性 Hermitian 阵序列且经验谱矩收敛至某变量 $d$ 的矩。则当 $n\to\infty$ 时，$\bigl(A_n^{(1)},\dots,A_n^{(t)}, D_n\bigr)$ 依联合矩收敛至自由独立族 $(s_1,\dots,s_t, d)$，其中 $s_1,\dots,s_t$ 为自由标准半圆元。
> 2. **Haar 酉共轭渐近自由性**：设 $A_n, B_n$ 为确定性 Hermitian 阵序列，算子范数一致有界，经验谱分别弱收敛至紧支测度 $\mu_a, \mu_b$，且 $U_n$ 为酉群 $U(n)$ 上的 Haar 均匀随机酉阵。则 $U_n A_n U_n^*$ 与 $B_n$ 渐近自由，从而 $U_n A_n U_n^* + B_n$ 的经验谱分布几乎必然弱收敛至自由加性卷积 $\mu_a \boxplus \mu_b$。
> 3. **Belinschi–Bercovici 从属不动点方程**：对 ${\mathbb{R}}$ 上任意（不必紧支的）概率测度 $\mu, \nu$，定义 $F_\mu(z) \coloneqq 1/G_\mu(z)$ 与 $H_\mu(z) \coloneqq F_\mu(z) - z$（$z\in{\mathbb{C}}^+$，满足 $\operatorname{Im} H_\mu(z) \ge 0$）。则对每个 $z\in{\mathbb{C}}^+$，映射 $w \mapsto g_z(w) \coloneqq z + H_\nu\bigl(z + H_\mu(w)\bigr)$ 在 ${\mathbb{C}}^+$ 内存在唯一不动点 $\omega_1(z) = \lim_{k\to\infty} g_z^{\circ k}(w_0)$，且自由加性卷积的 Cauchy 变换满足从属关系 $G_{\mu\boxplus\nu}(z) = G_\mu\bigl(\omega_1(z)\bigr)$。

**证明要点.** (1) 记循环置换 $\gamma \coloneqq (1\;2\;\cdots\;m)\in S_m$。对混合矩 $\varphi_n\bigl(A_n^{(p(1))} D_n^{q(1)}\cdots A_n^{(p(m))} D_n^{q(m)}\bigr)$ 按高斯 Wick 配对公式展开，每个配对 $\pi\in\mathcal{P}_2(m)$（兼容颜色 $\pi\le\ker p$）贡献因子 $n^{\#(\gamma\pi) - 1 - m/2}\operatorname{tr}_{\pi\gamma}(D_n^{q(1)},\dots,D_n^{q(m)})$，其中 $\#\sigma$ 表置换 $\sigma$ 的轮换个数。由拓扑亏格不等式，$\#(\gamma\pi) \le 1 + m/2$，等号成立当且仅当 $\pi\in\mathrm{NC}_2(m)$ 为非交叉配对，此时 $\pi\gamma$ 恰对应 $\pi$ 的 Kreweras 补 $K(\pi)$，极限和与自由独立矩-累积量展开精确重合。

(2) 对 Haar 酉阵混合矩 $\varphi_n\bigl(\prod_{k=1}^m U_n A_n^{q(k)} U_n^* B_n^{p(k)}\bigr)$ 应用 **Weingarten 积分公式**，各项标度为 $n^{m - 1 - |\alpha^{-1}\beta| - |\alpha| - |\beta^{-1}\gamma|}$，其中 $|\sigma| \coloneqq m - \#\sigma$ 为置换 $\sigma$ 写成对换乘积的最短长度。由凯莱距离三角不等式，$|\alpha^{-1}\beta| + |\alpha| + |\beta^{-1}\gamma| \ge |\gamma| = m - 1$，唯有落在恒等元到 $\gamma$ 测地线上的非交叉置换对在 $n\to\infty$ 时存活；对零均值多项式 $f_k(a), g_k(b)$，测地线条件迫使 $\alpha$ 或 $\beta^{-1}\gamma$ 至少含一个不动点，从而交替零均值乘积期望归零，证得渐近自由性。对归一化迹用 Haar 测度的集中性（固定次数多项式的迹方差为 $O(n^{-2})$），即得几乎必然收敛。

(3) 由自由加性卷积的解析从属定理，存在 $\omega_1,\omega_2:{\mathbb{C}}^+\to{\mathbb{C}}^+$，满足 $F_{\mu\boxplus\nu}(z)=F_\mu(\omega_1(z))=F_\nu(\omega_2(z))=\omega_1(z)+\omega_2(z)-z$。于是 $\omega_2=z+H_\mu(\omega_1)$，$\omega_1=z+H_\nu(\omega_2)$，合成即得不动点方程。由 Cauchy–Schwarz 不等式，$\operatorname{Im}H_\nu\ge0$，所以 $g_z$ 的像落在 $\operatorname{Im}w\ge\operatorname{Im}z$ 内。将已知不动点变换到单位圆盘中心，Schwarz 引理给出每个以原点为心的紧子圆盘上径向的严格一致收缩，故不动点唯一且迭代全局收敛。 $\blacksquare$

当考察独立随机正定矩阵的乘积 $A_n^{1/2} U_n B_n U_n^* A_n^{1/2}$ 或随机子矩阵投影压缩 $P_n X_n P_n$ 时，加性 $R$-变换被乘性 $S$-变换取代。

> [!IMPORTANT] 命题 11.12（Voiculescu $S$-变换、自由乘性卷积与自由压缩）
> 设 $\mu$ 为支集含于 $[0, \infty)$ 且满足 $\mu(\{0\}) < 1$（从而一阶矩 $m_1(\mu) > 0$）的紧支概率测度，对 $\nu$ 也作相同假设。定义矩生成函数 $\psi_\mu(z) \coloneqq \int_0^\infty \frac{z x}{1 - z x}\,\mathrm{d}\mu(x) = \sum_{n=1}^\infty m_n(\mu) z^n = \frac{1}{z} G_\mu(1/z) - 1$，记其在 $w=0$ 附近的复合逆为 $\chi_\mu(w) \coloneqq \psi_\mu^{\langle -1\rangle}(w)$，定义 **$S$-变换**（$S$-transform）为
>
> $$
> S_\mu(w) \coloneqq \frac{1 + w}{w}\,\chi_\mu(w). \tag{11.21}
> $$
>
>
> 1. **与 $R$-变换的对偶关系及乘性线性化**：在 $w=0$ 邻域内成立 $S_\mu(w) = \bigl(R_\mu(w S_\mu(w))\bigr)^{-1}$。若正自伴元 $a, b$ 自由独立且谱分布为 $\mu, \nu$，则乘积 $a^{1/2} b a^{1/2}$ 的谱分布称为**自由乘性卷积** $\mu \boxtimes \nu$，且满足乘性线性化：
>
> $$
> S_{\mu \boxtimes \nu}(w) = S_\mu(w)\,S_\nu(w). \tag{11.22}
> $$
> 2. **自由压缩半群**（free compression）：设自伴元 $x$ 具紧支分布 $\mu$，与迹为 $\tau(p) = 1/t$（$t \ge 1$）的正交投影 $p$（$p^2 = p = p^*$）在迹态空间 $(\mathcal{A}, \tau)$ 中自由独立。在压缩角代数 $(p\mathcal{A}p,\, \tau_p \coloneqq t\tau|_{p\mathcal{A}p})$ 中考察缩放压缩元 $x_t \coloneqq t\, p x p$，则其各阶自由累积量精确线性放缩：
>
> $$
> \kappa_n(x_t) = t\,\kappa_n(x), \qquad R_{\mu_{x_t}}(w) = t\, R_\mu(w), \tag{11.23}
> $$
>
>   从而 $\mu_{x_t} = \mu^{\boxplus t}$ 为一切实数 $t \ge 1$ 构造出连续自由加性卷积半群。

**证明.** (1) 设 $w = \psi_\mu(z)$，则 $z = \chi_\mu(w) = \frac{w}{1+w}S_\mu(w)$，且 $G_\mu(1/z) = z(1 + w) = w S_\mu(w)$。对 $u \coloneqq w S_\mu(w)$ 应用 $R$-变换定义 $G_\mu^{\langle -1\rangle}(u) = R_\mu(u) + \frac{1}{u}$，立得 $\frac{1 + w}{w S_\mu(w)} = \frac{1}{z} = R_\mu(w S_\mu(w)) + \frac{1}{w S_\mu(w)}$，移项消去 $\frac{1}{w S_\mu(w)}$ 即证 $S_\mu(w) = 1/R_\mu(w S_\mu(w))$。乘性线性化 (11.22) 可由非交叉划分格上的 Kreweras 补卷积恒等式 $\kappa_n(ab,\dots,ab) = \sum_{\pi\in\mathrm{NC}(n)}\kappa_\pi(a)\kappa_{K(\pi)}(b)$ 导出（对应生成函数复合乘积）。

(2) 利用迹性与 $p^2 = p$，计算 $x_t$ 在 $(p\mathcal{A}p, \tau_p)$ 中的 $n$ 阶矩：$\tau_p(x_t^n) = t\,\tau((t p x p)^n) = t^{n+1}\tau(x p x p \cdots x p)$。由 $x$ 与 $p$ 自由独立，混合自由累积量全为零，故非交叉矩-累积量公式只保留将奇数位（$x$）与偶数位（$p$）分开的非交叉划分 $\pi \cup \sigma \in \mathrm{NC}(2n)$，即等价于 $\sigma \le K(\pi)$（$K(\pi)$ 为 $\pi\in\mathrm{NC}(n)$ 的 Kreweras 补，满足组合恒等式 $\#\pi + \#K(\pi) = n + 1$）。于是

$$
\begin{aligned}
\tau_p(x_t^n)
  &= t^{n+1}\sum_{\pi\in\mathrm{NC}(n)} \kappa_\pi(x)\sum_{\sigma \le K(\pi)}\kappa_\sigma(p) = t^{n+1}\sum_{\pi\in\mathrm{NC}(n)} \kappa_\pi(x)\,\tau_{K(\pi)}(p) \\
  &= t^{n+1}\sum_{\pi\in\mathrm{NC}(n)} \kappa_\pi(x)\left(\frac{1}{t}\right)^{\#K(\pi)} = \sum_{\pi\in\mathrm{NC}(n)} t^{\#\pi}\,\kappa_\pi(x) = \sum_{\pi\in\mathrm{NC}(n)} \bigl(t\kappa(x)\bigr)_\pi,
\end{aligned}
$$

其中用到对投影 $p$ 任意块 $V$ 均有 $\tau(p^{|V|}) = \tau(p) = 1/t$。由矩-累积量双射唯一性立刻证得 (11.23)。 $\blacksquare$

#### 例 11.13（用 $S$-变换精确导出 MANOVA（自由 Jacobi）谱密度）

对秩比例为 $a\in(0, 1)$ 的正交投影 $P$，其谱分布为 $\mu_a = (1-a)\delta_0 + a\delta_1$，全部正阶矩 $m_n = a$，故 $\psi_{\mu_a}(z) = \frac{az}{1-z}$，反解 $\chi_{\mu_a}(w) = \frac{w}{a+w}$，立得 $S_{\mu_a}(w) = \frac{1+w}{a+w}$。考察两个渐近自由投影 $P_n$ 与 $U_n Q_n U_n^*$（秩比例为 $a, b\in(0, 1)$）的乘积 $P_n U_n Q_n U_n^* P_n$（多元方差分析与典型相关分析中的 MANOVA / Wachter 矩阵）。由 (11.22) 得 $S_{\mu_a\boxtimes\mu_b}(w) = \frac{(1+w)^2}{(a+w)(b+w)}$，即 $z = \chi(w) = \frac{w(1+w)}{(a+w)(b+w)}$。代入 $z = \lambda^{-1}$ 与 $u \coloneqq \lambda G(\lambda) = 1 + w$，化为二次方程

$$
(\lambda - 1) u^2 - (\lambda + a + b - 2) u - (1 - a)(1 - b) = 0,
$$

其判别式 $\Delta(\lambda) = \lambda^2 + 2(2ab - a - b)\lambda + (a - b)^2 = (\lambda - \lambda_+)(\lambda - \lambda_-)$ 的两个零点为 $\lambda_\pm \coloneqq \bigl(\sqrt{a(1-b)} \pm \sqrt{b(1-a)}\bigr)^2 \in [0, 1]$。取 $\lambda\to\infty$ 处满足 $u\sim 1$ 的全纯分支并施以 Stieltjes 反演 $-\frac{1}{\pi}\operatorname{Im} G(x+\mathrm{i}0^+)$，精确导出 **MANOVA（自由 Jacobi）分布**：

$$
(\mu_a \boxtimes \mu_b)(\mathrm{d} x) = \bigl(1 - \min(a, b)\bigr)\delta_0 + \max(0, a + b - 1)\delta_1 + \frac{\sqrt{(\lambda_+ - x)(x - \lambda_-)}}{2\pi x(1 - x)}\,\mathbf{1}_{(\lambda_-,\lambda_+)}(x)\,\mathrm{d} x.
$$

同理，由 $R_{\mathrm{MP},\gamma}(u) = (1 - \gamma u)^{-1}$ 与 $S(w) = 1/R(w S(w))$ 立得 MP 律的 $S$-变换为 $S_{\mathrm{MP},\gamma}(w) = (1 + \gamma w)^{-1}$，从而可一行算出多层独立随机矩阵乘积的渐近奇异值谱。

> **注 11.14（重尾 Lévy 随机矩阵谱与流动性边缘概览）**：
前述半圆律、局部律与 Tracy–Widom 边缘普适性均以矩阵元具有有限方差（乃至有限四阶矩）为前提。若 $n\times n$ 对称随机阵 $H_n = n^{-1/\alpha} X_n$ 的独立上三角元落入对称 $\alpha$-稳定重尾吸引域（$0 < \alpha < 2$，${\mathbb{P}}(|X_{ij}| > t) \sim c\,t^{-\alpha}$），则谱结构发生质变：(1) 归一化尺度变为 $n^{-1/\alpha}$，经验谱分布收敛至具无界支集的对称重尾**Lévy 矩阵谱律** $\mu_\alpha$，其密度尾部按幂律 $\rho_\alpha(x) \sim c_\alpha |x|^{-1-\alpha}$ 衰减；(2) 标量 Stieltjes 自洽方程失效，取而代之的是对角预解元 $G_{ii}(z)$ 所服从的*随机分布不动点方程*（腔方法 / 局部 Poisson 加权无穷树结构）；(3) 最大特征值不再受制于软边缘 Tracy–Widom 律，而由单个极端矩阵元主导，在 $n^{1/\alpha}$ 尺度上服从极值 Fréchet 分布；(4) 当 $\alpha\in(1, 2)$ 时体部特征向量仍保持离域化与 GOE 局部统计，而当 $\alpha\in(0, 1)$ 时谱中出现从离域态过渡至局域态的**流动性边缘**（mobility edge），展现高维随机阵上的 Anderson 局域化相变。

> [!WARNING] 有限样本四阶累积量偏移、超临界非普适性与重尾失效
> 在将本章渐近定理用于有限维数值分析或统计检验时，须谨防三类隐蔽陷阱：
>
> 1. **边缘普适性的缓慢 $O(n^{-1/3})$ 有限样本偏移**：尽管非高斯 Wigner 阵（如 Rademacher $\pm 1$ 阵，四阶累积量 $\kappa_4 = -2$）渐近收敛至 $\mathrm{TW}_1$，但这里的负 $\kappa_4$ 会在谱边缘引入确定性的 $O(n^{-1})$ 偏移；乘以边缘放大因子 $n^{2/3}$ 后，该偏差在 Tracy–Widom 坐标系下表现为缓慢衰减的 $O(n^{-1/3})$ 负偏移（$n=350$ 时仍约 $-0.3$），直接拿中等规模数据与未修正 $F_1$ 分位数对照易致显著性水平失准。
> 2. **超临界 BBP 涨落对局域尖峰不具普适性**：定理 11.6 中的高斯方差 (11.14) 依赖高斯系综旋转不变性；对非高斯 Wigner 阵配稀疏尖峰（如 $u = e_1$），$\sqrt{n}(\lambda_1 - \lambda_0)$ 的渐近方差包含与 $\kappa_4 \|u\|_4^4$ 成正比的附加项，当尖峰向量离域（$\|u\|_\infty \to 0$）时该附加项消失。
> 3. **重尾矩阵元破坏半圆律与软边缘标度**：一旦矩阵元四阶矩发散，最大特征值即可能脱离 $2 + O(n^{-2/3})$；若方差发散（$\alpha < 2$），则通常的半圆律及基于矩的推导失效，谱极限须用重尾 Lévy 谱理论。

## 11.4 数值实验：Fredholm 行列式求积与 BBP 相变扫描

本节以纯 Python（NumPy / SciPy，固定随机种子）完成两项核心数值验证：

1. **Bornemann Nyström 数值求积与 GUE 边缘对比**：在截断区间 $[s, \max(14, s+14)]$ 上以 $m=48$ 阶 Gauss–Legendre 节点 $(x_j, w_j)$ 离散 Airy 核，借对称化矩阵 $M_{jk} = \sqrt{w_j}\,K_{\mathrm{Airy}}(x_j, x_k)\,\sqrt{w_k}$ 的有限维行列式 $\det(I_m - M)$ 谱精度复现 Tracy–Widom 分布函数 $F_2(s)$（核对理论均值 $-1.7711$ 与标准差 $0.9018$），并与 $n=200$ 的 $\mathrm{GUE}_n$ 样本最大特征值经验分布比对。
2. **尖峰 Wishart 的 BBP 相变分岔扫描**：固定 $p=200, n=400$（纵横比 $\gamma=0.5$，临界阈值 $\theta_c = \sqrt{0.5} \approx 0.7071$，MP 右端点 $\lambda_+ \approx 2.9142$），在 $\theta\in[0, 3]$ 上扫描离群最大特征值 $\lambda_1$ 与主特征向量对齐度 $\langle\hat{v}_1, e_1\rangle^2$，定量验证定理 11.6 的理论分岔曲线。

### Bornemann Nyström 求积复现 $F_2(s)$ 与尖峰 Wishart BBP 分岔扫描

```python
import numpy as np
from scipy.special import airy
from scipy.sparse.linalg import eigsh

rng = np.random.default_rng(1101)

# 1. Bornemann Nystrom 求积计算 Airy 核 Fredholm 行列式
def tw2_cdf(s, m=48, upper=14.0):
    hi = max(upper, s + 14.0)
    t, w = np.polynomial.legendre.leggauss(m)
    x = 0.5 * (hi - s) * t + 0.5 * (hi + s)
    wt = 0.5 * (hi - s) * w
    ai, aip, _, _ = airy(x)
    diff = x[:, None] - x[None, :]
    np.fill_diagonal(diff, 1.0)
    num = ai[:, None] * aip[None, :]
    num = num - aip[:, None] * ai[None, :]
    K = num / diff
    np.fill_diagonal(K, aip * aip - x * ai * ai)
    sw = np.sqrt(wt)
    M = (sw[:, None] * K) * sw[None, :]
    return float(np.linalg.det(np.eye(m) - M))

# 校验求积所得 TW2 均值与标准差
sg = np.linspace(-9.0, 5.0, 281)
fg = np.array([tw2_cdf(v) for v in sg])
pdf = np.gradient(fg, sg[1] - sg[0])
mu2 = float(np.trapezoid(sg * pdf, sg))
sd2 = float(np.sqrt(np.trapezoid((sg - mu2) ** 2 * pdf, sg)))
assert abs(mu2 - (-1.771087)) < 1e-3
assert abs(sd2 - 0.901773) < 2e-3

# GUE(n=200) 蒙特卡洛抽样核对 F2(s)
n_gue, n_mc = 200, 350
xi = np.empty(n_mc)
v0 = np.ones(n_gue, dtype=np.complex128)
for k in range(n_mc):
    A = rng.normal(size=(n_gue, n_gue))
    A = A + 1j * rng.normal(size=(n_gue, n_gue))
    H = (A + A.conj().T) / (2.0 * np.sqrt(n_gue))
    ev = eigsh(H, k=1, which="LA", v0=v0, tol=1e-7,
               return_eigenvectors=False)
    xi[k] = (n_gue ** (2.0 / 3.0)) * (float(ev[0]) - 2.0)

s_pts = (-3.0, -2.0, -1.0, 0.0, 1.0)
f2_th = np.array([tw2_cdf(s) for s in s_pts])
f2_emp = np.array([float(np.mean(xi <= s)) for s in s_pts])
err = float(np.max(np.abs(f2_emp - f2_th)))
assert abs(xi.mean() - mu2) < 0.15 and err < 0.07
print(f"TW2 quad: mean={mu2:.4f} std={sd2:.4f}")
print(f"GUE n={n_gue}: mean={xi.mean():.3f} "
      f"std={xi.std():.3f} err={err:.4f}")
for s, fe, ft in zip(s_pts, f2_emp, f2_th):
    print(f"  s={s:4.1f}: emp={fe:.3f} F2={ft:.5f}")

# 2. 尖峰 Wishart 矩阵 BBP 相变扫描 (gamma = 0.5)
p, n_w, trials = 200, 400, 25
gam = p / n_w
th_c = np.sqrt(gam)
lp = (1.0 + th_c) ** 2
v0_w = np.ones(p)
for th in (0.0, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0):
    lams = np.empty(trials)
    cos2s = np.empty(trials)
    for r in range(trials):
        X = rng.normal(size=(p, n_w))
        X[0, :] *= np.sqrt(1.0 + th)
        S = (X @ X.T) / n_w
        ev, evec = eigsh(S, k=1, which="LA",
                         v0=v0_w, tol=1e-7)
        lams[r] = float(ev[0])
        cos2s[r] = float(evec[0, 0] ** 2)
    lb, cb = float(lams.mean()), float(cos2s.mean())
    if th <= th_c:
        lt, ct = lp, 0.0
        assert abs(lb - lp) < 0.15 and cb < 0.20
    else:
        lt = (1.0 + th) * (1.0 + gam / th)
        ct = (1.0 - gam / (th * th)) / (1.0 + gam / th)
        assert abs(lb - lt) < 0.18 and abs(cb - ct) < 0.08
    print(f"BBP th={th:.1f}: lam1={lb:.3f}({lt:.3f}) "
          f"cos2={cb:.3f}({ct:.3f})")
```

**实际运行输出与解读**：

```text
TW2 quad: mean=-1.7711 std=0.9022
GUE n=200: mean=-1.823 std=0.877 err=0.0385
  s=-3.0: emp=0.086 F2=0.08032
  s=-2.0: emp=0.417 F2=0.41322
  s=-1.0: emp=0.846 F2=0.80721
  s= 0.0: emp=0.980 F2=0.96937
  s= 1.0: emp=0.994 F2=0.99751
BBP th=0.0: lam1=2.855(2.914) cos2=0.004(0.000)
BBP th=0.4: lam1=2.875(2.914) cos2=0.024(0.000)
BBP th=0.7: lam1=2.926(2.914) cos2=0.103(0.000)
BBP th=1.0: lam1=2.998(3.000) cos2=0.321(0.333)
BBP th=1.5: lam1=3.327(3.333) cos2=0.577(0.583)
BBP th=2.0: lam1=3.731(3.750) cos2=0.702(0.700)
BBP th=3.0: lam1=4.654(4.667) cos2=0.800(0.810)
```

数值结果清晰呈现两项理论预言：(1) 仅用 $48$ 个 Gauss–Legendre 节点，Bornemann Nyström 求积即以高于 $10^{-3}$ 的整体精度给出 $\mathrm{TW}_2$ 的均值 $-1.7711$ 与标准差 $0.9022$，$n=200$ 的 $\mathrm{GUE}_n$ 样本最大特征值在 $5$ 个分位点上与 $F_2(s)$ 的最大偏差仅 $0.0385$；(2) 在 $\gamma=0.5$（$\theta_c \approx 0.707$）的尖峰 Wishart 扫描中，$\theta\in\{0, 0.4\}$ 时主特征值紧贴 MP 边缘 $2.914$ 且主成分对齐度低于 $0.024$，$\theta = 0.7$ 处显现临界平滑过渡，跨过阈值后（$\theta=1.0, 1.5, 2.0, 3.0$）离群位置与余弦平方均高度贴合理论 BBP 曲线。

> [!NOTE] 多维视角与跨卷贯通：随机矩阵、算子代数、数论与可积概率
> 本章建立的微观谱理论、相变与自由概率接口在全书知识网络中承担多重枢纽作用：
>
> 1. **点过程与可积概率接口**：命题 11.2 将 GUE 特征值直接纳入第 10 章的行列式点过程（DPP）框架；而 Airy 核与 Tracy–Widom 分布 $F_1, F_2$ 将在第 14 章再度作为 KPZ 非平衡界面生长、TASEP 与最后通过渗流（LPP）的 $1:2:3$ 标度普适极值律出现。
> 2. **算子代数与解析数论接口**：第 11.3 节的渐近自由性与自由压缩直接对接卷三第 22 章中自由群因子 $L(\mathbb{F}_n)$ 的压缩同构与自由概率分析侧；体部正弦核与对偶关联则直接衔接卷六第 11 章关于 Riemann $\zeta$ 零点间隔与 Dirichlet $L$-函数临界线矩的随机矩阵模型。
> 3. **高维统计与数值计算接口**：BBP 相变阈值、超临界高斯涨落与 Gavish–Donoho 最优奇异值收缩为高维主成分分析、卷十第 2 章与卷十第 4 章低秩 SVD 去噪以及卷十第 17 章随机特征回归与宽网络核谱分析提供精确的高维信噪比定量基准。

## 本章习题

1. **11.1** **[基础]**  考察 $2\times 2$ 矩阵的 $\mathrm{GOE}_2$（$\beta=1$）与 $\mathrm{GUE}_2$（$\beta=2$），按定义 11.1，设特征值间距 $\Delta \coloneqq \lambda_2 - \lambda_1 > 0$，并定义归一化间距 $s \coloneqq \Delta / \mathbb{E}[\Delta]$。利用特征值差与矩阵元平方和的精确表达式，分别严格导出 Wigner 间隔猜想密度

$$
p_1(s) = \frac{\pi}{2}\, s\, \exp\!\left(-\frac{\pi}{4} s^2\right),
    \qquad
    p_2(s) = \frac{32}{\pi^2}\, s^2\, \exp\!\left(-\frac{4}{\pi} s^2\right)
    \qquad (s \ge 0),
$$

  并验证两者均满足 $\int_0^\infty p_\beta(s)\,\mathrm{d} s = 1$ 与 $\int_0^\infty s\,p_\beta(s)\,\mathrm{d} s = 1$。
2. **11.2** **[基础]**  设 $\mathrm{He}_k(x) = (-1)^k e^{x^2/2}\frac{\mathrm{d}^k}{\mathrm{d} x^k} e^{-x^2/2}$ 为概率论首一 Hermite 多项式，$\psi_k(x) = (2\pi)^{-1/4}(k!)^{-1/2}\mathrm{He}_k(x)e^{-x^2/4}$ 为标准正交 Hermite 函数。(1) 证明导数关系 $\mathrm{He}_k'(x) = k\,\mathrm{He}_{k-1}(x)$ 与三项递推关系 $x\mathrm{He}_k(x) = \mathrm{He}_{k+1}(x) + k\,\mathrm{He}_{k-1}(x)$（$k\ge 1$）；(2) 由此推出 $x\psi_k(x) = \sqrt{k+1}\,\psi_{k+1}(x) + \sqrt{k}\,\psi_{k-1}(x)$，并通过伸缩求和完整证明 Christoffel–Darboux 公式 (11.4) 及其对角极限。
3. **11.3** **[进阶]**  考虑秩一尖峰实对称 Wigner 矩阵 $M_n = W_n/\sqrt{n} + \theta v v^T$（$\|v\|_2 = 1$，$\theta > 0$，$W_n/\sqrt{n}$ 的最大特征值几乎必然趋于 $2$，对确定性单位向量 $v$ 在 $\operatorname{Re}z>2$ 的每个紧集上一致满足 $v^T (W_n/\sqrt{n} - z I_n)^{-1} v \xrightarrow{\text{a.s.}} m_{\mathrm{sc}}(z)$）。(1) 利用矩阵行列式引理写出离群特征值主方程 $1 + \theta m_{\mathrm{sc}}(\lambda) = 0$，证明其在 $(2, \infty)$ 上有实解当且仅当 $\theta > 1$，并导出极限位置 $\lambda_1 \to \theta + 1/\theta$；(2) 用 Sherman–Morrison 公式计算 $v^T(M_n - z I_n)^{-1} v$ 在极点 $z = \lambda_1$ 处的留数，严格证明主特征向量重叠满足 $\langle \hat{v}_1, v\rangle^2 \xrightarrow{\text{a.s.}} 1 - 1/\theta^2$（$\theta > 1$）。
4. **11.4** **[进阶]**  设 $P_n, Q_n$ 为两个秩恰为 $n/2$（$n$ 为偶数）的 $n\times n$ 正交投影矩阵，经独立 Haar 随机酉阵旋转后渐近自由，各自极限谱分布均为 $\mu_{1/2} = \frac{1}{2}(\delta_0 + \delta_1)$。(1) 计算 Cauchy 变换 $G_{\mu_{1/2}}(z)$ 并反解求出其自由 $R$-变换 $R_{\mu_{1/2}}(w) = \frac{w - 1 + \sqrt{1+w^2}}{2w}$；(2) 利用自由加性卷积 $R_{\mu_{1/2}\boxplus\mu_{1/2}} = 2 R_{\mu_{1/2}}$ 反解出 $G_{\mu_{1/2}\boxplus\mu_{1/2}}(z) = \frac{1}{\sqrt{z(z-2)}}$，并由 Stieltjes 反演公式证明 $P_n + U_n Q_n U_n^*$ 的极限谱分布为 $(0, 2)$ 上的自由反正弦律 $\frac{1}{\pi\sqrt{x(2-x)}}\,\mathbf{1}_{(0,2)}(x)\,\mathrm{d} x$。
5. **11.5** **[挑战]**  证明 Airy 核限制算子 $K_s \coloneqq K_{\mathrm{Airy}}|_{[s,\infty)}$ 在 $L^2([s,\infty))$ 上为严格压缩的正自伴迹类算子（$0 \le K_s < I$，$\|K_s\|_1 < \infty$），这是 Fredholm 行列式 $F_2(s) = \det(I - K_s)$ 良定义与 Bornemann 求积收敛的理论基础：(1) 利用积分表示 (11.8) 写出分解 $K_s = A_s^* A_s$，证明 $\|K_s\|_1 = \operatorname{Tr}(K_s) = \|A_s\|_{\mathrm{HS}}^2 = \int_s^\infty (u - s)\mathrm{Ai}(u)^2\,\mathrm{d} u$；(2) 结合 Airy 函数正实轴衰减界 $|\mathrm{Ai}(u)| \le C(1+u_+)^{-1/4}\exp(-\frac{2}{3}u_+^{3/2})$ 证明 $\operatorname{Tr}(K_s) < \infty$，并进一步验证精确闭式公式

$$
\operatorname{Tr}(K_s) = \frac{1}{3}\Bigl(2 s^2 \mathrm{Ai}(s)^2 - 2 s \mathrm{Ai}'(s)^2 - \mathrm{Ai}(s)\mathrm{Ai}'(s)\Bigr);
$$

  (3) 借 Airy 变换在 $L^2({\mathbb{R}})$ 上的酉性说明 $0 \le K_s \le I$，并用解析延拓说明 $1$ 不是 $K_s$ 的特征值，从而 $F_2(s) > 0$ 对一切 $s\in{\mathbb{R}}$ 成立。
6. **11.6** **[编程]**  编写自包含 Python（NumPy / SciPy）程序验证 Wigner 矩阵边缘普适性：(1) 利用定理 11.4 的算子恒等式 $F_1(s) = \det(I - T_s)$（核 $T_s(u,v) = \mathrm{Ai}(u+v+s)$ 在 $L^2([0,\infty))$ 上）编写 Bornemann Nyström 求积函数计算高精度 $\mathrm{TW}_1$ 分布函数 $F_1(s)$；(2) 对 $n=350$ 的实对称非高斯 Rademacher $\pm 1$ Wigner 阵（上三角独立取 $\pm 1$，对角取 $\pm\sqrt{2}$ 以匹配二阶矩）与同尺寸 $\mathrm{GOE}_n$ 各抽样 $400$ 次，计算重标度最大特征值 $\xi = n^{2/3}(\lambda_{\max} - 2)$ 的均值、标准差与分位点经验分布，对比两者与理论 $F_1(s)$ 的吻合度，并估计 Rademacher 阵相对理论极限的有限样本均值偏移，与 $-2n^{-1/3}$ 比较。
