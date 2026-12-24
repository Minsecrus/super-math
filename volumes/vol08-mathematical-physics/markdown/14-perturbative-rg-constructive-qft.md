# 第 14 章 微扰量子场论、重正化与构造场论（$\phi^4_2 / \phi^4_3$）导引

> [!TIP] 从形式路径积分的紫外发散走向严格重正化与欧氏构造测度
> 在欧氏量子场论框架下（第 13 章），相互作用标量场的关联函数形式上写作泛函积分 $\langle \phi(x_1)\cdots\phi(x_n)\rangle = Z^{-1}\int \phi(x_1)\cdots\phi(x_n)e^{-S[\phi]}\,\mathcal{D}\phi$。然而一旦时空维数 $d \ge 2$，高斯自由场测度 $\mu_C$ 的典型样本并非逐点良定义的函数，而是落于负指数 Sobolev 空间 $H^{-s}$ 中的缓增分布。这种短距离奇性直接导致非线性相互作用 $\phi^4(x)$ 的逐点乘积发散，并在微扰展开中化作 Feynman 圈图的紫外发散。
>
> 本章沿两条互补主线厘清这一结构：在微扰与代数侧，系统建立 Wick 展开、生成泛函与有效作用量、幂次计数与可重正性分类、正规化对照、BPHZ 森林公式、Callan–Symanzik 重正化群流，以及将抵消项递归几何化为代数 Birkhoff 分解的 Connes–Kreimer Hopf 代数；在严格构造分析侧，借助 Nelson 超收缩性完整证明二维 $P(\phi)_2$ 有限体测度的指数可积性，阐明三维 $\phi^4_3$ 二阶紫外发散与 Glimm 相空间胞腔展开及近代随机量化路线，最终回到 Osterwalder–Schrader 反射正性重构与 $d \ge 4$ 的非微扰高斯平凡性，将微扰 Landau 极点与严格构造极限汇合为统一图景。

## 14.1 自由标量场、生成泛函与 Wick 展开

设欧氏时空维数 $d \ge 1$，质量 $m > 0$。自由欧氏标量场的二次作用量在 ${\mathbb{R}}^d$（或边长为 $L$ 的周期环面 ${\mathbb{T}}_L^d \coloneqq ({\mathbb{R}} / L{\mathbb{Z}})^d$）上具有正定逆协方差算子 $-\Delta + m^2$，其 Green 函数即欧氏传播子（协方差核）：

$$
C(x - y) \coloneqq (-\Delta + m^2)^{-1}(x, y)
  = \int_{{\mathbb{R}}^d} \frac{e^{i p\cdot(x - y)}}{p^2 + m^2}\,\frac{\mathrm{d}^d p}{(2\pi)^d}. \tag{14.1}
$$

在短距离 $r \coloneqq |x - y| \to 0^+$ 时，式 (14.1) 呈现与维数紧密相关的奇性：

$$
C(x - y) \sim
  \begin{cases}
    \frac{1}{2m} e^{-m r}, & d = 1, \\
    \frac{1}{2\pi}\ln(m r)^{-1}, & d = 2, \\
    \frac{\Gamma(d/2 - 1)}{4\pi^{d/2}}\, r^{-(d - 2)}, & d \ge 3.
  \end{cases} \tag{14.2}
$$

而在大距离 $r \to \infty$ 时，$C(x - y)$ 以指数速率 $O(r^{-(d-1)/2} e^{-mr})$ 衰减，体现质量间隙 $m > 0$ 带来的红外屏蔽。

> [!NOTE] 定义 14.1（欧氏高斯自由场测度）
> 令 ${\mathcal{S}}({\mathbb{R}}^d)$ 为实值 Schwartz 检验函数空间，${\mathcal{S}}'({\mathbb{R}}^d)$ 为缓增分布空间。因二次泛函 $f \mapsto \langle f, C f\rangle_{L^2}$ 在 ${\mathcal{S}}({\mathbb{R}}^d)$ 上连续且严格正定，由 Bochner–Minlos 定理，在 ${\mathcal{S}}'({\mathbb{R}}^d)$ 上存在唯一的中心**欧氏高斯自由场**（Euclidean Gaussian free field）概率测度 $\mu_C$，其特征泛函满足
>
> $$
> \int_{{\mathcal{S}}'({\mathbb{R}}^d)} e^{i \phi(f)}\,\mathrm{d}\mu_C(\phi)
>   = \exp\!\left(-\frac{1}{2}\langle f, C f\rangle_{L^2}\right),\quad \forall f \in {\mathcal{S}}({\mathbb{R}}^d). \tag{14.3}
> $$
>
> 类似地，在有限环面 ${\mathbb{T}}_L^d$ 上，将式 (14.1) 替换为离散动量格点 $\Lambda_L^* \coloneqq \frac{2\pi}{L}{\mathbb{Z}}^d$ 上的级数，可定义有限体高斯自由场测度 $\mu_{C,L}$。

> [!IMPORTANT] 命题 14.2（高斯自由场的负 Sobolev 支集）
> 在单位环面 ${\mathbb{T}}^d = ({\mathbb{R}} / 2\pi{\mathbb{Z}})^d$ 上，设 $\mu_C$ 为协方差 $C = (-\Delta + m^2)^{-1}$ 的高斯自由场测度。则对任意 $s \in {\mathbb{R}}$，
>
> $$
> \mu_C\bigl(H^{-s}({\mathbb{T}}^d)\bigr) = 1 \iff s > \frac{d - 2}{2}, \tag{14.4}
> $$
>
> 其中 $H^{-s}({\mathbb{T}}^d)$ 的范数定义为 $\|\phi\|_{H^{-s}}^2 \coloneqq \sum_{k\in{\mathbb{Z}}^d} (1 + |k|^2)^{-s}|\hat{\phi}_k|^2$。特别地，当 $d \ge 2$ 时，$\mu_C\bigl(L^2({\mathbb{T}}^d)\bigr) = 0$，样本几乎必然不是局部可积函数。

**证明.** 对 Fourier 系数 $\hat{\phi}_k \coloneqq (2\pi)^{-d/2}\phi(e^{-ik\cdot x})$，由式 (14.3) 可知 $\{\hat{\phi}_k\}_{k\in{\mathbb{Z}}^d}$ 为中心高斯族（受实值约束 $\hat{\phi}_{-k} = \overline{\hat{\phi}_k}$），且对不同共轭对相互独立，其方差为 $\mathbb{E}_{\mu_C}[|\hat{\phi}_k|^2] = (|k|^2 + m^2)^{-1}$。由此计算二阶矩期望：

$$
\mathbb{E}_{\mu_C}\bigl[\|\phi\|_{H^{-s}}^2\bigr] = \sum_{k\in{\mathbb{Z}}^d} \frac{(1 + |k|^2)^{-s}}{|k|^2 + m^2}.
$$

将高波数求和与球面坐标积分 $\int_1^\infty r^{d - 1 - 2s - 2}\,\mathrm{d} r$ 比较可知，该级数收敛当且仅当 $d - 2s - 3 < -1$，即 $s > \frac{d - 2}{2}$。此时 $\mathbb{E}_{\mu_C}[\|\phi\|_{H^{-s}}^2] < \infty$，立即蕴含 $\mu_C(H^{-s}) = 1$。反之，若 $s \le \frac{d - 2}{2}$，则非负独立随机变量级数 $\sum_{k\in{\mathbb{Z}}^d} (1 + |k|^2)^{-s}|\hat{\phi}_k|^2$ 的期望发散，而各项可写为 $a_k \chi_k$（其中 $\chi_k$ 同分布于 $\chi_2^2 / 2$ 或 $\chi_1^2$，满足 $\mathbb{E}[e^{-\chi_k}] \le e^{-c}$）。由 Kolmogorov 零一律（或直接计算 Laplace 变换 $\mathbb{E}[e^{-\|\phi\|_{H^{-s}}^2}] = \prod_k (1 + 2(1+|k|^2)^{-s}/(|k|^2+m^2))^{-1/2} = 0$），该级数几乎必然发散至 $+\infty$，故 $\mu_C(H^{-s}) = 0$。当 $d \ge 2$ 时取 $s = 0 \le \frac{d-2}{2}$，即得 $\mu_C(L^2({\mathbb{T}}^d)) = 0$。 $\blacksquare$

由于 $d \ge 2$ 时 $\phi$ 几乎必然为真分布，逐点乘积 $\phi(x)^n$ 毫无意义。取光滑紧支对称磨光核 $\rho \in C_c^\infty({\mathbb{R}}^d)$（$\int \rho = 1$），置 $\rho_\kappa(x) \coloneqq \kappa^d \rho(\kappa x)$ 与紫外截断场 $\phi_\kappa \coloneqq \rho_\kappa * \phi$。此时 $\phi_\kappa$ 为光滑中心高斯随机场，协方差为 $C_\kappa \coloneqq \rho_\kappa * C * \rho_\kappa$，其逐点方差 $c_\kappa \coloneqq C_\kappa(0) = \int \frac{|\hat{\rho}(p/\kappa)|^2}{p^2 + m^2}\frac{\mathrm{d}^d p}{(2\pi)^d}$ 在 $\kappa\to\infty$ 时按维数分别呈 $O(\ln\kappa)$（$d=2$）与 $O(\kappa^{d-2})$（$d\ge 3$）发散。为消除自由场层面的自收缩发散，引入 Wick 正规序。

> [!NOTE] 定义 14.3（Wick 正规序与广义 Wick 定理）
> 对固定方差 $c_\kappa > 0$ 的截断高斯场 $\phi_\kappa(x)$，其**Wick 正规序幂**（Wick normal-ordered power）$:\!\phi_\kappa^n(x)\!:$ 通过三项递归定义：
>
> $$
> :\!\phi_\kappa^0\!: \coloneqq 1,\quad :\!\phi_\kappa^1\!: \coloneqq \phi_\kappa,\quad
>   :\!\phi_\kappa^{n+1}\!: \coloneqq \phi_\kappa\,:\!\phi_\kappa^n\!: - n c_\kappa\,:\!\phi_\kappa^{n-1}\!:. \tag{14.5}
> $$
>
> 等价地，借概率论 Hermite 多项式 $\mathrm{He}_n(t) \coloneqq (-1)^n e^{t^2/2}\frac{\mathrm{d}^n}{\mathrm{d} t^n}e^{-t^2/2}$ 可写作 $:\!\phi_\kappa^n(x)\!: = c_\kappa^{n/2}\mathrm{He}_n\bigl(\phi_\kappa(x)/\sqrt{c_\kappa}\bigr)$，并具有指数生成恒等式
>
> $$
> :\!e^{\alpha \phi_\kappa(x)}\!: \coloneqq e^{-\frac{1}{2}\alpha^2 c_\kappa}\, e^{\alpha \phi_\kappa(x)}
>   = \sum_{n=0}^\infty \frac{\alpha^n}{n!}\,:\!\phi_\kappa^n(x)\!:,\qquad \alpha \in {\mathbb{C}}. \tag{14.6}
> $$
>
> 前四阶显式表达式为 $:\!\phi_\kappa^2\!: = \phi_\kappa^2 - c_\kappa$、$:\!\phi_\kappa^3\!: = \phi_\kappa^3 - 3 c_\kappa \phi_\kappa$ 以及 $:\!\phi_\kappa^4\!: = \phi_\kappa^4 - 6 c_\kappa \phi_\kappa^2 + 3 c_\kappa^2$。由特征泛函 (14.3) 直接比较幂次即得**Wick 定理**（Wick's theorem）：
>
> 1. 普通乘积期望 $\mathbb{E}_{\mu_C}[\phi(f_1)\cdots\phi(f_{2m})] = \sum_{\pi\in\mathcal{P}_2(2m)} \prod_{\{i,j\}\in\pi}\langle f_i, C f_j\rangle$（奇数个场期望为零），其中 $\mathcal{P}_2(2m)$ 为 $\{1,\dots,2m\}$ 的全部完美配对集。
> 2. 正规序乘积期望 $\mathbb{E}_{\mu_C}\bigl[\prod_{a=1}^r :\!\phi_\kappa^{n_a}(x_a)\!:\bigr]$ 等于将 $r$ 个顶点（第 $a$ 个顶点带 $n_a$ 条半边）的所有半边作完全配对且**禁止同顶点自配对**的全部连接方式之乘积和，每条连接 $(x_a, x_b)$ 的边赋予因子 $C_\kappa(x_a - x_b)$。

由定义 14.3 的正交性立刻推得

$$
\mathbb{E}_{\mu_C}\bigl[:\!\phi_\kappa^m(x)\!:\,:\!\phi_\kappa^n(y)\!:\bigr] = \delta_{mn}\, n!\, C_\kappa(x - y)^n. \tag{14.7}
$$

在二维情形（$d = 2$），因 $C(x - y)$ 仅具对数奇性（式 (14.2)），对任意 $n \ge 1$ 皆有 $C^n \in L^1_{\mathrm{loc}}({\mathbb{R}}^2)$；于是对任意检验函数 $f \in {\mathcal{S}}({\mathbb{R}}^2)$，$\{:\!\phi_\kappa^n\!:(f)\}_{\kappa > 0}$ 在 $L^2(\mu_C)$ 中构成 Cauchy 列，其极限 $:\!\phi^n\!:(f)$ 对一切 $n \ge 1$ 严格良定义。而在三维情形（$d = 3$），$C(x - y) \sim (4\pi r)^{-1}$ 仅使 $C^2 \in L^1_{\mathrm{loc}}({\mathbb{R}}^3)$（故 $:\!\phi^2\!:$ 良定义），而 $C^3 \sim r^{-3} \notin L^1_{\mathrm{loc}}({\mathbb{R}}^3)$，预示三维 $\phi^4_3$ 仅靠 Wick 正规序不足以消除紫外发散。

为将相互作用微扰系统组织为图论计数，引入形式路径积分与三类生成泛函。考虑含微扰记账参数 $\hbar > 0$ 的欧氏作用量 $S[\phi] \coloneqq \frac{1}{2}\langle\phi, C^{-1}\phi\rangle + S_{\mathrm{int}}[\phi]$（典型如 $S_{\mathrm{int}}[\phi] = \frac{\lambda}{4!}\int \phi(x)^4\,\mathrm{d}^d x$），定义**配分生成泛函** $Z[J]$ 与**连通生成泛函** $W[J]$：

$$
Z[J] \coloneqq \int e^{-\frac{1}{\hbar}(S[\phi] - \langle J, \phi\rangle)}\,\mathcal{D}\phi \eqqcolon Z[0]\, e^{\frac{1}{\hbar} W[J]}. \tag{14.8}
$$

> [!IMPORTANT] 定理 14.4（生成泛函、有效作用量与圈数 $\hbar$ 计数）
> 在形式微扰展开意义下，对欧氏标量场论 (14.8) 成立：
>
> 1. **连通图展开**：$W[J]$ 是全部连通 Feynman 图的指数生成泛函，各阶连通关联函数（累积量）为 $G_c^{(n)}(x_1,\dots,x_n) = \hbar^{n-1}\frac{\delta^n W[J]}{\delta J(x_1)\cdots\delta J(x_n)}\big|_{J=0}$。
> 2. **有效作用量与 1PI 图**：令经典背景场 $\bar{\phi}(x) \coloneqq \frac{\delta W[J]}{\delta J(x)}$，定义 $W[J]$ 的 Legendre 变换为**有效作用量**（effective action）
>
> $$
> \Gamma[\bar{\phi}] \coloneqq \langle J, \bar{\phi}\rangle - W[J]. \tag{14.9}
> $$
>
>   则 $\frac{\delta\Gamma[\bar{\phi}]}{\delta\bar{\phi}(x)} = J(x)$，两点函数满足互逆关系 $\Gamma^{(2)} \circ G_c^{(2)} = \hbar\,\delta$，且 $\Gamma[\bar{\phi}]$ 的泛函导数 $\Gamma^{(n)}(x_1,\dots,x_n) \coloneqq \frac{\delta^n \Gamma}{\delta\bar{\phi}(x_1)\cdots\delta\bar{\phi}(x_n)}\big|_{\bar{\phi}=0}$ 生成全部截断外腿的**单粒子不可约图**（1PI graph，即删去任意一条内边仍保持连通的图）。
> 3. **树级–圈图 $\hbar$ 计数**：每个具有 $V$ 个相互作用顶点、$I$ 条内边与独立圈数 $L = I - V + 1$ 的连通图在 $W[J]$ 与 $\Gamma[\bar{\phi}]$ 中的贡献均严格正比于 $\hbar^L$。特别地，树级（$L=0$）与单圈（$L=1$）展开给出
>
> $$
> \Gamma[\bar{\phi}] = S[\bar{\phi}] + \frac{\hbar}{2}\operatorname{Tr}\ln S''[\bar{\phi}] + O(\hbar^2). \tag{14.10}
> $$

**证明.** 对 (1)，在 $Z[J]$ 中按 $S_{\mathrm{int}}$ 与 $J$ 幂级数展开并用 Wick 定理收缩，每个一般 Feynman 图可唯一分解为连通分量 $\gamma_1^{m_1}\cdots\gamma_r^{m_r}$ 的无交并。因对相同连通分量置换产生因子 $m_j!$，全图的对称因子满足 $|\operatorname{Aut}(G)| = \prod_j m_j!\,|\operatorname{Aut}(\gamma_j)|^{m_j}$，故 $Z[J] / Z[0] = \exp\bigl(\sum_{\gamma\text{ 连通}} w(\gamma)\bigr)$，取对数即知 $W[J]$ 恰为全部连通图之和，真空泡在除以 $Z[0]$ 时完全抵消。

对 (2)，对 $\bar{\phi}(x) = \frac{\delta W}{\delta J(x)}$ 关于 $\bar{\phi}(y)$ 泛函求导得 $\delta(x - y) = \int \frac{\delta^2 W}{\delta J(x)\delta J(z)}\frac{\delta J(z)}{\delta\bar{\phi}(y)}\,\mathrm{d} z$；又由式 (14.9) 得 $\frac{\delta\Gamma}{\delta\bar{\phi}(z)} = J(z) + \int \bigl(\bar{\phi}(u) - \frac{\delta W}{\delta J(u)}\bigr)\frac{\delta J(u)}{\delta\bar{\phi}(z)}\,\mathrm{d} u = J(z)$，故 $\Gamma^{(2)} = (G_c^{(2)}/\hbar)^{-1}$。将恒等式 $\int \frac{\delta^2 \Gamma}{\delta\bar{\phi}(x)\delta\bar{\phi}(z)}\frac{\delta^2 W}{\delta J(z)\delta J(y)}\,\mathrm{d} z = \delta(x - y)$ 对外源 $J$ 逐阶求导，借链式法则 $\frac{\delta}{\delta J} = \frac{\delta^2 W}{\delta J\delta J}\frac{\delta}{\delta\bar{\phi}}$ 递归展开，得三点与四点连通函数为

$$
\begin{aligned}
W^{(3)} &= -(W^{(2)})^{\otimes 3}\Gamma^{(3)}, \\
  W^{(4)} &= -(W^{(2)})^{\otimes 4}\Gamma^{(4)}
    + \sum_{\text{3 配对}} (W^{(2)})^{\otimes 4}\Gamma^{(3)} W^{(2)}\Gamma^{(3)},
\end{aligned}
$$

归纳可见任意 $n$ 点连通图均唯一分解为以 $\Gamma^{(k)}$ 为顶点、以完备传播子 $W^{(2)}$ 为桥边的树结构，从而 $\Gamma^{(k)}$ 精确收集全部不可切桥的 1PI 截断振幅。

对 (3)，在路径积分 (14.8) 中，每条自由传播子携带因子 $\hbar$，每个相互作用顶点携带 $-\hbar^{-1}$，每个外源 $J$ 顶点携带 $\hbar^{-1}$ 并附带一条携带 $\hbar$ 的外边（两者相消）。故连通图在 $\ln(Z[J]/Z[0])$ 中携带幂次 $\hbar^{I - V}$；乘以 $W[J] = \hbar\ln(Z[J]/Z[0])$ 后总幂次为 $\hbar^{I - V + 1} = \hbar^L$（由连通图 Euler 示性公式 $L = I - V + 1$）。将 $\phi = \phi_c + \sqrt{\hbar}\,\eta$ 围绕鞍点 $S'[\phi_c] = J$ 作二阶展开并执行高斯积分得 $W[J] = \langle J, \phi_c\rangle - S[\phi_c] - \frac{\hbar}{2}\operatorname{Tr}\ln S''[\phi_c] + O(\hbar^2)$，由 $\bar{\phi} = \phi_c + O(\hbar)$ 与鞍点平稳性代入式 (14.9) 即得式 (14.10)。 $\blacksquare$

#### 例 14.5（$\phi^4_d$ 单圈有效作用量、蝌蚪图与四点泡泡图）

取 $S[\phi] = \int_{{\mathbb{R}}^d}\bigl(\frac{1}{2}|\nabla\phi|^2 + \frac{1}{2}m^2\phi^2 + \frac{\lambda}{4!}\phi^4\bigr)\mathrm{d}^d x$，此时二阶变分算子为 $S''[\bar{\phi}] = C^{-1} + \frac{\lambda}{2}\bar{\phi}^2$。将单圈泛函行列式按 $\lambda$ 展开（忽略与 $\bar{\phi}$ 无关的真空常数 $\frac{1}{2}\operatorname{Tr}\ln C^{-1}$）：

$$
\begin{aligned}
\frac{1}{2}\operatorname{Tr}\ln\Bigl(1 + \frac{\lambda}{2}C\bar{\phi}^2\Bigr)
  &= \frac{\lambda}{4}\int C(0)\bar{\phi}(x)^2\,\mathrm{d}^d x \\
  &\quad - \frac{\lambda^2}{16}\iint C(x-y)^2\bar{\phi}(x)^2\bar{\phi}(y)^2\,\mathrm{d}^d x\,\mathrm{d}^d y + \cdots.
\end{aligned}
$$

由此直接读出单圈 1PI 两点与四点修正的精确对称因子：(1) 二次项系数 $\frac{1}{2}\delta m^2 \bar{\phi}^2$ 对应单圈蝌蚪图，质量偏移为 $\delta m^2 = \frac{\lambda}{2}C(0) = \frac{\lambda}{2}\int \frac{\mathrm{d}^d q}{(2\pi)^d}\frac{1}{q^2 + m^2}$（对称因子 $S = 2$）；(2) 四次项在动量空间化为 $\frac{1}{4!}\bigl(-\frac{\lambda^2}{2}(B(p_1+p_2) + B(p_1+p_3) + B(p_1+p_4))\bigr)$，其中三个 Mandelstam 通道的泡泡积分均为

$$
B(p) \coloneqq \int_{{\mathbb{R}}^d} \frac{\mathrm{d}^d q}{(2\pi)^d}\,\frac{1}{(q^2 + m^2)\bigl((p + q)^2 + m^2\bigr)}, \tag{14.11}
$$

在零外动量处合得有效耦合修正 $\lambda_{\mathrm{eff}} = \lambda - \frac{3}{2}\lambda^2 B(0) + O(\lambda^3)$。当 $d \ge 2$ 时 $C(0)$ 紫外发散；当 $d \ge 4$ 时 $B(p)$ 亦紫外发散。

## 14.2 紫外发散、表面发散度与微扰重正化

例 14.5 揭示：动量积分的高能渐近行为决定圈图是否发散。为对任意高阶图建立系统判定与抵消法则，首先引入拓扑幂次计数。

> [!NOTE] 定义 14.6（表面发散度与可重正性分类）
> 设 $G$ 是 $d$ 维欧氏标量场论的连通 1PI Feynman 图，含 $L$ 个独立圈、$I$ 条内边、$E$ 条截断外腿，以及 $V = \sum_k V_k$ 个相互作用顶点（其中 $V_k$ 为价数为 $k$ 的顶点个数，对应相互作用项 $\frac{\lambda_k}{k!}\phi^k$）。定义 $G$ 的**表面发散度**（superficial degree of divergence）为
>
> $$
> \omega(G) \coloneqq d L - 2 I. \tag{14.12}
> $$
>
> 由图论恒等式 $L = I - V + 1$ 与半边计数 $2 I + E = \sum_k k V_k$ 消去 $L$ 和 $I$，并注意到耦合常数的经典质量量纲为 $[\lambda_k] = d - k\frac{d - 2}{2}$（因 $[\phi] = \frac{d-2}{2}$），可得基本拓扑恒等式：
>
> $$
> \omega(G) = d - \frac{d - 2}{2} E - \sum_k V_k [\lambda_k]. \tag{14.13}
> $$
>
> 据此将局域标量场论分为三类：
>
> 1. **超可重正化**（super-renormalizable）：所有耦合满足 $[\lambda_k] > 0$（如 $\phi^4_2$ 中 $[\lambda_4] = 2$、$\phi^4_3$ 中 $[\lambda_4] = 1$）。此时 $\omega(G)$ 随顶点阶数 $V$ 严格下降，仅有有限个 1PI 图满足 $\omega(G) \ge 0$。
> 2. **可重正化**（renormalizable）：最低量纲耦合满足 $[\lambda_k] = 0$（如 $\phi^4_4$、$\phi^3_6$ 以及四维 QED 与 Yang–Mills 理论）。此时 $\omega(G)$ 与阶数 $V$ 无关，仅由外腿数 $E$ 决定，任意高阶发散均归入有限种局域算符结构。
> 3. **不可重正化**（non-renormalizable）：存在 $[\lambda_k] < 0$ 的耦合（如 $\phi^4_{d\ge 5}$ 或四维四费米子作用）。此时 $\omega(G)$ 随阶数无界增长，吸收全阶发散需无穷多个高维局域抵消项，仅在截断能标以下作为有效场论使用。

需强调，$\omega(G) < 0$ 仅保证全部圈动量同步趋于无穷时的整体收敛，但 $G$ 仍可能因内部某个子图 $\gamma \subsetneq G$ 满足 $\omega(\gamma) \ge 0$ 而发散（即**子发散**，subdivergence）。

> [!IMPORTANT] 定理 14.7（Weinberg 幂次计数定理）
> 设 $G$ 为质量 $m > 0$ 的欧氏标量场 1PI Feynman 图。其动量空间积分 $I_G(p)$ 绝对收敛的充分条件为：$\omega(G) < 0$，且对 $G$ 的每一个真 1PI 子图 $\gamma \subsetneq G$ 均有 $\omega(\gamma) < 0$。

**证明概要.** 将 $L$ 个独立圈动量视作 ${\mathbb{R}}^{dL}$ 中的向量 $q = (q_1,\dots,q_L)$。沿任一线性子空间 $H \subset {\mathbb{R}}^{dL}$ 作径向伸缩 $q_H \mapsto \Lambda q_H$（固定补空间分量），对应于恰使流经某些内边的动量趋于无穷的子图 $\gamma_H \subseteq G$。该子空间方向上的渐近幂次恰为 $\omega(\gamma_H) = \dim(H) - 2 I(\gamma_H)$。利用 Hepp 扇区分解（将积分域按内边动量大小次序划分），每条扇区对应的嵌套子图链 $\gamma_1 \subsetneq \cdots \subsetneq \gamma_r \subseteq G$ 令积分化为嵌套径向变量 $\rho_1,\dots,\rho_r$ 的多重积分，各变量在大尺度端呈现 $\int_1^\infty \rho_j^{\omega(\gamma_j) - 1}\,\mathrm{d}\rho_j$。若一切子图（含 $G$ 自身）均满足 $\omega(\gamma_j) < 0$，则所有扇区积分一致绝对收敛。 $\blacksquare$

要定量提取并抵消 $\omega(\gamma) \ge 0$ 的紫外发散，必须先选定**正规化**（regularization）方案使中间积分有限。三种核心方案的性质对照如表 14.1 所示。



**表 14.1：三类紫外正规化方案的结构与对称性对照**



| 方案 | 截断方式 | 保留对称性 | 特征与局限 |
| --- | --- | --- | --- |
| 动量截断 | $\|q\| \le \Lambda$ 或格点 | 正定性、反射正性 | 破缺规范与连续对称 |
| Pauli–Villars | 传播子差减重鬼场 | Lorentz、阿贝尔规范 | 鬼场带负模、非阿贝尔繁琐 |
| 维数正规化 | $d = 4 - \varepsilon \in {\mathbb{C}}$ | Lorentz、BRST 规范 | 极点 $1/\varepsilon^k$；$\gamma_5$ 需特设 |

在维数正规化中，通过 Schwinger 参数化将欧氏高斯动量积分解析延拓至复维数 $d = 4 - \varepsilon$，无标度幂次发散积分 $\int \mathrm{d}^d q\, q^{2\alpha}$ 恒置为零，对数与二次发散统一化为 $\varepsilon = 0$ 处的极点，且为保持耦合无量纲需引入任意参考质量标度 $\mu$（记 $\lambda_0 = \mu^\varepsilon Z_\lambda \lambda$）。

面对嵌套甚至相互交叠的多圈子发散，单次整体减除会产生含 $\ln(p^2/m^2)/\varepsilon$ 的非局域发散项，破坏局域拉格朗日抵消项结构。Bogoliubov–Parasiuk–Hepp–Zimmermann（BPHZ）理论给出了全阶显式组合解。

> [!IMPORTANT] 定理 14.8（BPHZ 森林公式与抵消项局部性）
> 设 $G$ 为连通 1PI 图，称一族满足 $\omega(\gamma) \ge 0$ 的 1PI 子图 $\mathcal{F} = \{\gamma_1,\dots,\gamma_r\}$（允许空集 $\varnothing$）为 $G$ 的一个**重正化森林**（renormalization forest），若 $\mathcal{F}$ 中任意两元素 $\gamma_a, \gamma_b$ 要么无交（$\gamma_a \cap \gamma_b = \varnothing$），要么严格嵌套（$\gamma_a \subsetneq \gamma_b$ 或 $\gamma_b \subsetneq \gamma_a$），不允许部分交叠。记 $T_\gamma$ 为将子图被积函数关于 $\gamma$ 的外动量在零点作至多 $\omega(\gamma)$ 阶的 Taylor 截断算子（或在维数正规化极小减除 $\mathrm{MS}$ 方案中取极点投影 $K_\gamma$）。定义重正化振幅为**Zimmermann 森林公式**：
>
> $$
> R(G) \coloneqq \sum_{\mathcal{F} \in \mathfrak{F}(G)} \prod_{\gamma \in \mathcal{F}} (-T_\gamma)\, I_G, \tag{14.14}
> $$
>
> 其中嵌套子图的算子按由内向外的次序作用。则：
>
> 1. $R(G)$ 在全部子图与整体方向上均满足收敛幂次条件，为绝对收敛的有限积分；
> 2. 去掉含 $G$ 自身项的预重正化子发散抵消操作 $\bar{R}(G) \coloneqq \sum_{\mathcal{F}\not\ni G} \prod_{\gamma\in\mathcal{F}}(-T_\gamma) I_G$ 自动消除全部非局域交叠发散，使整体抵消项 $-T_G \bar{R}(G)$ 严格为外动量的至多 $\omega(G)$ 次多项式，从而与局域拉格朗日抵消项完全等价。

**证明概要（嵌套抵消与非局域项消去机制）.** 将森林集按是否包含 $G$ 本身拆分，立得递归关系 $R(G) = (1 - T_G)\bar{R}(G)$。在动量空间被积函数层面，任选一组互不相容的重叠子图 $\gamma_1, \gamma_2$（满足 $\gamma_1 \cap \gamma_2 \neq \varnothing$ 且互不包含），在任一 Hepp 扇区中动量大小排序唯一决定哪一个子图的圈动量远大于另一个，故该扇区只需保留与之相容的嵌套链。对扇区内的每个嵌套子图 $\gamma$，作用 $1 - T_\gamma$ 将其被积函数关于外动量的 Taylor 余项阶次提升 $\omega(\gamma) + 1$，使有效发散度降为 $\omega(\gamma) - (\omega(\gamma) + 1) = -1 < 0$；而与该扇区不相容的森林项按包含–排斥成对相消，故由 Weinberg 定理 14.7，被积函数在全部圈动量方向绝对可积。在维数正规化中，对任一 $\gamma$ 减除极点后 $\bar{R}(G)$ 的剩余发散仅来自全圈动量同步趋于无穷的紫外区域，按外动量求导超过 $\omega(G)$ 次后按 Weinberg 定理绝对收敛（无极点），故 $\bar{R}(G)$ 的全部极点系数必为外动量的至多 $\omega(G)$ 次多项式，即严格局域。 $\blacksquare$

重正化引入了人为标度 $\mu$，而裸场理论（固定裸参数 $\lambda_0, m_0$ 与截断）不依赖于 $\mu$。这一标度不变性导出控制耦合随能标演化的核心偏微分方程。

> [!IMPORTANT] 定理 14.9（Callan–Symanzik 方程与跑动耦合）
> 在维数正规化 $\mathrm{MS}$ / $\overline{\mathrm{MS}}$ 方案下，重正化与裸 1PI 顶点函数满足乘法关系 $\Gamma_R^{(n)}(p; \lambda, m, \mu) = Z_\phi^{n/2}(\lambda, \varepsilon)\,\Gamma_B^{(n)}(p; \lambda_0, m_0, \varepsilon)$。由 $\mu\frac{\mathrm{d}}{\mathrm{d}\mu}\Gamma_B^{(n)} = 0$，立即导出**Callan–Symanzik 方程**：
>
> $$
> \left(\mu\frac{\partial}{\partial\mu}
>   + \beta(\lambda)\frac{\partial}{\partial\lambda}
>   + \gamma_m(\lambda)\, m\frac{\partial}{\partial m}
>   - n\gamma_\phi(\lambda)\right)
>   \Gamma_R^{(n)}(p; \lambda, m, \mu) = 0, \tag{14.15}
> $$
>
> 其中**$\beta$-函数**、**场反常量纲**与**质量反常量纲**定义为 $\beta(\lambda) \coloneqq \mu\frac{\partial\lambda}{\partial\mu}\big|_{\mathrm{bare}}$、$\gamma_\phi \coloneqq \frac{1}{2}\mu\frac{\partial\ln Z_\phi}{\partial\mu}\big|_{\mathrm{bare}}$ 与 $\gamma_m \coloneqq \frac{\mu}{m}\frac{\partial m}{\partial\mu}\big|_{\mathrm{bare}}$。结合质量量纲齐次性（$[\Gamma_R^{(n)}] = d_n \coloneqq d - n\frac{d-2}{2}$），沿动量同步缩放 $p \mapsto e^t p$ 以特征线法求解式 (14.15)（取无质量高能极限 $m = 0$），得
>
> $$
> \Gamma_R^{(n)}(e^t p; \lambda, \mu)
>   = e^{d_n t}\exp\!\left(-n\int_0^t \gamma_\phi(\bar{\lambda}(s))\,\mathrm{d} s\right)
>   \Gamma_R^{(n)}\bigl(p; \bar{\lambda}(t), \mu\bigr), \tag{14.16}
> $$
>
> 其中**跑动耦合**（running coupling）$\bar{\lambda}(t)$ 满足常微分方程 $\frac{\mathrm{d}\bar{\lambda}}{\mathrm{d} t} = \beta(\bar{\lambda})$，$\bar{\lambda}(0) = \lambda$。

**证明.** 对 $\Gamma_R^{(n)} = Z_\phi^{n/2}\Gamma_B^{(n)}$ 在固定裸参数下施以 $\mu\frac{\mathrm{d}}{\mathrm{d}\mu}$，左侧按链式法则展开为 $\bigl(\mu\partial_\mu + \beta\partial_\lambda + \gamma_m m\partial_m\bigr)\Gamma_R^{(n)}$，右侧因 $\mu\frac{\mathrm{d}}{\mathrm{d}\mu}\Gamma_B^{(n)} = 0$ 恰等于 $\frac{n}{2}(\mu\partial_\mu \ln Z_\phi)\Gamma_R^{(n)} = n\gamma_\phi\Gamma_R^{(n)}$，移项即得式 (14.15)。又因 $\Gamma_R^{(n)}(e^t p; \lambda, e^t\mu) = e^{d_n t}\Gamma_R^{(n)}(p; \lambda, \mu)$，对 $t$ 求导得 $\bigl(\partial_t + \mu\partial_\mu - d_n\bigr)\Gamma_R^{(n)}(e^t p; \lambda, \mu) = 0$；与式 (14.15) 联立消去 $\mu\partial_\mu$，得 $\bigl(-\partial_t + \beta\partial_\lambda - n\gamma_\phi + d_n\bigr)\Gamma_R^{(n)}(e^t p; \lambda, \mu) = 0$。沿特征流 $\frac{\mathrm{d}\bar{\lambda}}{\mathrm{d} s} = \beta(\bar{\lambda})$ 令 $g(s) \coloneqq \Gamma_R^{(n)}(e^{(t-s)}p; \bar{\lambda}(s), \mu)$，则 $\frac{\mathrm{d} g}{\mathrm{d} s} = -(d_n - n\gamma_\phi(\bar{\lambda}(s)))g(s)$，从 $s = 0$ 积分至 $s = t$ 即证式 (14.16)（在不动点 $\lambda_*$ 处两点函数标度为 $\Gamma_R^{(2)}(e^t p) \propto e^{(2 - 2\gamma_\phi(\lambda_*))t}$，即临界指数 $\eta = 2\gamma_\phi(\lambda_*)$）。 $\blacksquare$

#### 例 14.10（$\phi^4_4$ 单圈 $\beta$-函数、Landau 极点与 Yang–Mills 渐近自由对照）

在 $d = 4 - \varepsilon$ 维数正规化下，由例 14.5，单圈四点泡泡积分 (14.11) 借 Feynman 参数化 $\frac{1}{AB} = \int_0^1 \frac{\mathrm{d} x}{[xA + (1-x)B]^2}$ 算得

$$
\begin{aligned}
\mu^\varepsilon B(p)
  &= \frac{\mu^\varepsilon}{(4\pi)^{2-\varepsilon/2}}\Gamma\!\left(\frac{\varepsilon}{2}\right)
     \int_0^1 \bigl(m^2 + x(1-x)p^2\bigr)^{-\varepsilon/2}\,\mathrm{d} x \\
  &= \frac{1}{(4\pi)^2}\!\left(\frac{2}{\varepsilon} - \gamma_E + \ln 4\pi
     - \int_0^1 \ln\frac{m^2 + x(1-x)p^2}{\mu^2}\,\mathrm{d} x\right) + O(\varepsilon).
\end{aligned}
$$

于是单圈四点顶点为 $\Gamma_B^{(4)} = \lambda_0 - \frac{3}{2}\lambda_0^2 \cdot \frac{2}{(4\pi)^2\varepsilon} + \text{有限项}$（单圈场重正化 $Z_\phi = 1 + O(\lambda^2)$）。为在 $\mathrm{MS}$ 方案中抵消极点，取裸耦合 $\lambda_0 = \mu^\varepsilon\bigl(\lambda + \frac{3\lambda^2}{16\pi^2\varepsilon} + O(\lambda^3)\bigr)$。令 $\mu\frac{\mathrm{d}\lambda_0}{\mathrm{d}\mu} = 0$ 得

$$
0 = \varepsilon\left(\lambda + \frac{3\lambda^2}{16\pi^2\varepsilon}\right)
      + \beta_\varepsilon(\lambda)\left(1 + \frac{6\lambda}{16\pi^2\varepsilon}\right) + O(\lambda^3),
$$

解得 $\beta_\varepsilon(\lambda) = -\varepsilon\lambda + \frac{3\lambda^2}{16\pi^2} + O(\lambda^3)$。当 $d = 4 - \varepsilon < 4$ 时，$\beta_\varepsilon(\lambda_*) = 0$ 给出非平凡红外稳定 Wilson–Fisher 不动点 $\lambda_* = \frac{16\pi^2}{3}\varepsilon$（对照第 12 章重正化群）；当 $\varepsilon \to 0$（$d = 4$）时，$\beta(\lambda) = \frac{3\lambda^2}{16\pi^2} > 0$，精确积分为

$$
\lambda(\mu) = \frac{\lambda(\mu_0)}{1 - \frac{3\lambda(\mu_0)}{16\pi^2}\ln(\mu / \mu_0)}. \tag{14.17}
$$

在红外端 $\mu \to 0$ 时 $\lambda(\mu) \to 0$（边缘无关）；而在紫外能标趋近 $\Lambda_L \coloneqq \mu_0\exp\!\bigl(\frac{16\pi^2}{3\lambda(\mu_0)}\bigr)$ 时 $\lambda(\mu) \to +\infty$，出现**Landau 极点**（Landau pole），意味着四维标量 $\phi^4_4$ 无法在微扰意义下自洽延拓至任意高能（呼应第 14.4 节非微扰平凡性定理）。与此截然相反，对含 $N_f$ 味基本表示 Dirac 费米子的非阿贝尔 $\mathrm{SU}(N)$ Yang–Mills 规范理论（预告第 16 章），非阿贝尔胶子自相互作用给出负号单圈系数 $\beta_{\mathrm{YM}}(g) = -\frac{\beta_0 g^3}{16\pi^2} + O(g^5)$，其中 $\beta_0 \coloneqq \frac{11}{3}N - \frac{2}{3}N_f$。当 $N_f < \frac{11}{2}N$ 时 $\beta_0 > 0$，耦合强度在高能端对数趋零 $g(\mu)^2 \sim \bigl(\frac{2\beta_0}{16\pi^2}\ln(\mu/\Lambda_{\mathrm{YM}})\bigr)^{-1} \to 0$，即**渐近自由**（asymptotic freedom），令高能微扰计算严格受控。

## 14.3 Hopf 代数重正化视角（Connes–Kreimer）

定理 14.8 的 BPHZ 森林公式看似高度组合繁复，实则背后隐藏着干净的代数结构：将发散子图的提取与收缩组织为分次连通 Hopf 代数（衔接卷四·第 15 章 Hopf 代数），重正化便等价于复平面圈群中的标准 Birkhoff 分解。

> [!NOTE] 定义 14.11（Feynman 图的 Connes–Kreimer Hopf 代数）
> 固定一个可重正化标量场论（如 $\phi^4_4$ 或 $\phi^3_6$）。令 $\mathcal{H}_{\mathrm{FG}}$ 为以全部表面发散（$\omega(\Gamma) \ge 0$）的连通 1PI Feynman 图 $\Gamma$ 为生成元的自由交换含幺 ${\mathbb{C}}$-代数，乘法记为无交并 $\Gamma_1\Gamma_2$，单位元 $\mathbf{1}$ 为空图，并按独立圈数 $L(\Gamma)$ 赋予自然分次 $\mathcal{H}_{\mathrm{FG}} = \bigoplus_{n\ge 0}\mathcal{H}_n$（$\mathcal{H}_0 = {\mathbb{C}}\mathbf{1}$）。在生成元上定义**余积**（coproduct）$\Delta : \mathcal{H}_{\mathrm{FG}} \to \mathcal{H}_{\mathrm{FG}}\otimes\mathcal{H}_{\mathrm{FG}}$ 与**余单位**（counit）$\epsilon : \mathcal{H}_{\mathrm{FG}} \to {\mathbb{C}}$ 为代数同态：
>
> $$
> \Delta(\Gamma) \coloneqq \Gamma\otimes\mathbf{1} + \mathbf{1}\otimes\Gamma
>   + \sum_{\varnothing \neq \gamma \subsetneq \Gamma} \gamma \otimes (\Gamma / \gamma), \tag{14.18}
> $$
>
> $\epsilon(\mathbf{1}) = 1$、$\epsilon(\Gamma) = 0$（$L(\Gamma) \ge 1$）。式 (14.18) 中的求和遍及 $\Gamma$ 的全部真非空**发散子图族** $\gamma = \prod_i \gamma_i$（各连通分量 $\gamma_i \subsetneq \Gamma$ 为互不相交且 $\omega(\gamma_i)\ge 0$ 的 1PI 子图），$\Gamma / \gamma$ 表示将每个 $\gamma_i$ 收缩为与其外腿数相匹配的局域顶点后所得的**商图**（cograph；当 $\omega(\gamma_i) = 2$ 如两点子图时需标明外动量导数类型以区分质量与波函数抵消项）。

> [!IMPORTANT] 引理 14.12（余结合性与对极的森林递归）
> 定义 14.11 中的 $(\mathcal{H}_{\mathrm{FG}}, m, u, \Delta, \epsilon)$ 构成一个分次连通交换双代数，进而唯一存在**对极**（antipode）$S : \mathcal{H}_{\mathrm{FG}} \to \mathcal{H}_{\mathrm{FG}}$ 使其成为 Hopf 代数，对极由递归公式唯一给出：
>
> $$
> S(\mathbf{1}) = \mathbf{1},\qquad
>   S(\Gamma) = -\Gamma - \sum_{\varnothing\neq\gamma\subsetneq\Gamma} S(\gamma)\,(\Gamma / \gamma). \tag{14.19}
> $$
>
> 迭代展开式 (14.19) 所得各项与 $\Gamma$ 的真重正化森林（排除含 $\Gamma$ 自身者）一一对应。

**证明.** 因 $\Delta$ 为代数同态，验证余结合性 $(\Delta\otimes\mathrm{id})\circ\Delta = (\mathrm{id}\otimes\Delta)\circ\Delta$ 只需在生成元 $\Gamma$ 上检验。利用简化记号（将空图与全图并入求和范围 $\gamma \subseteq \Gamma$），右侧 $(\mathrm{id}\otimes\Delta)\Delta(\Gamma)$ 展开为 $\sum_{\gamma_1 \subseteq \Gamma}\sum_{\tilde{\gamma} \subseteq \Gamma/\gamma_1} \gamma_1 \otimes \tilde{\gamma} \otimes ((\Gamma/\gamma_1)/\tilde{\gamma})$。对任意收缩后商图 $\Gamma/\gamma_1$ 中的发散子图族 $\tilde{\gamma}$，其在原图 $\Gamma$ 中的原像 $\gamma_2 \supseteq \gamma_1$ 恰为包含 $\gamma_1$ 的发散子图族，且满足商图同构 $(\Gamma/\gamma_1)/(\gamma_2/\gamma_1) \cong \Gamma/\gamma_2$ 与 $\tilde{\gamma} = \gamma_2/\gamma_1$。故左右两侧均精确等于同一三重和：

$$
\sum_{\varnothing \subseteq \gamma_1 \subseteq \gamma_2 \subseteq \Gamma}
  \gamma_1 \otimes (\gamma_2 / \gamma_1) \otimes (\Gamma / \gamma_2),
$$

证得余结合性。因每个真非空子图族均满足 $L(\gamma) + L(\Gamma/\gamma) = L(\Gamma)$ 且 $1 \le L(\gamma) < L(\Gamma)$，故 $\mathcal{H}_{\mathrm{FG}}$ 为分次连通双代数。由卷四·第 15 章对分次连通双代数自动具唯一对极的定理，将卷积逆条件 $m\circ(S\otimes\mathrm{id})\circ\Delta(\Gamma) = u(\epsilon(\Gamma)) = 0$（$L(\Gamma) \ge 1$）代入式 (14.18)，立得式 (14.19)。每展开一步 $S(\gamma)$ 均是在每个分量内部选取更深一层的无交真发散子图，因此迭代展开恰遍历全部嵌套/无交而不重叠的真森林。 $\blacksquare$

现在将维数正规化的 Feynman 规则视为 Hopf 代数的特征标。设目标代数为 Laurent 级数交换代数 $\mathcal{A} \coloneqq {\mathbb{C}}[\varepsilon^{-1}, \varepsilon]\!]$，其直和分解为 $\mathcal{A} = \mathcal{A}_- \oplus \mathcal{A}_+$，其中 $\mathcal{A}_- \coloneqq \varepsilon^{-1}{\mathbb{C}}[\varepsilon^{-1}]$ 为纯极点子代数，$\mathcal{A}_+ \coloneqq {\mathbb{C}}[\![\varepsilon]\!]$ 为全纯子代数。令 $R : \mathcal{A} \to \mathcal{A}_-$ 为沿此分解的极点投影（即 $\mathrm{MS}$ 减除算子），则因 $\mathcal{A}_-$ 与 $\mathcal{A}_+$ 均为子代数，$R$ 满足**Rota–Baxter 恒等式**：

$$
R(a) R(b) = R\bigl(R(a)b + a R(b) - ab\bigr),\qquad \forall a, b \in \mathcal{A}. \tag{14.20}
$$

维数正规化振幅给出一个代数特征标 $\phi \in G(\mathcal{A}) \coloneqq \operatorname{Hom}_{\mathrm{Alg}}(\mathcal{H}_{\mathrm{FG}}, \mathcal{A})$（无交并图对应振幅乘积）。利用余积与对极，$G(\mathcal{A})$ 在卷积乘法 $(\psi_1\star\psi_2)(\Gamma) \coloneqq m_{\mathcal{A}}\circ(\psi_1\otimes\psi_2)\circ\Delta(\Gamma)$ 下构成逆无穷幂幺群，单位元为 $e \coloneqq u_{\mathcal{A}}\circ\epsilon$，逆元为 $\psi^{\star(-1)} = \psi\circ S$。

> [!IMPORTANT] 定理 14.13（Connes–Kreimer 代数 Birkhoff 分解定理）
> 对任意特征标 $\phi \in G(\mathcal{A})$，存在唯一的分解
>
> $$
> \phi = \phi_-^{\star(-1)} \star \phi_+ \qquad (\text{等价地 } \phi_+ = \phi_- \star \phi), \tag{14.21}
> $$
>
> 其中 $\phi_-, \phi_+ \in G(\mathcal{A})$ 皆为代数特征标，且满足 $\phi_-(\ker\epsilon) \subseteq \mathcal{A}_-$、$\phi_+(\mathcal{H}_{\mathrm{FG}}) \subseteq \mathcal{A}_+$。在生成元 $\Gamma \in \ker\epsilon$ 上，它们由 Bogoliubov 预重正化算子 $\bar{\phi}(\Gamma) \coloneqq \phi(\Gamma) + \sum_{\varnothing\neq\gamma\subsetneq\Gamma}\phi_-(\gamma)\phi(\Gamma/\gamma)$ 递归唯一确定：
>
> $$
> \phi_-(\Gamma) = -R\bigl(\bar{\phi}(\Gamma)\bigr),\qquad
>   \phi_+(\Gamma) = (\mathrm{id} - R)\bigl(\bar{\phi}(\Gamma)\bigr). \tag{14.22}
> $$
>
> 在此分解下，$\phi_-(\Gamma)$ 精确给出 $\Gamma$ 的 BPHZ（$\mathrm{MS}$ 方案）抵消项，而 $\phi_+(\Gamma)\big|_{\varepsilon=0}$ 精确给出有限的重正化振幅。

**证明.** **唯一性**：若 $\phi = \phi_-^{\star(-1)}\star\phi_+ = \psi_-^{\star(-1)}\star\psi_+$，则群元素 $\chi \coloneqq \psi_- \star \phi_-^{\star(-1)} = \psi_+ \star \phi_+^{\star(-1)}$ 在 $\ker\epsilon$ 上同时落于 $\mathcal{A}_-$ 与 $\mathcal{A}_+$（因两子代数对卷积闭合且 $\mathcal{A}_- \cap \mathcal{A}_+ = \{0\}$），故 $\chi(\ker\epsilon) = 0$，即 $\chi = e$，从而 $\psi_- = \phi_-$、$\psi_+ = \phi_+$。

**存在性与特征标乘法性**：按圈数 $L$ 递归定义线性映射 $\phi_-, \phi_+ : \mathcal{H}_{\mathrm{FG}} \to \mathcal{A}$：置 $\phi_-(\mathbf{1}) = \phi_+(\mathbf{1}) = 1$，并对 $L(\Gamma) \ge 1$ 用式 (14.22) 定义，显然满足 $\phi_+ = \phi_- \star \phi$ 且值域分别落于 $\mathcal{A}_-, \mathcal{A}_+$。关键在于证明 $\phi_-$ 保持乘法，即对任意齐次元素 $x, y \in \ker\epsilon$ 成立 $\phi_-(xy) = \phi_-(x)\phi_-(y)$。对总圈数 $L(x) + L(y)$ 施以数学归纳法：设对一切更低圈数乘积 $\phi_-$ 已具乘法性。考察 $(\phi_-\star\phi)(xy) = \phi_-(xy) + \bar{\phi}(xy)$，将其与 $\Delta(xy) = \Delta(x)\Delta(y)$ 展开对比：除唯一对应最高左次数的项 $\phi_-(xy)\phi(\mathbf{1})$ 外，其余各项左因子圈数均严格低于 $L(x)+L(y)$，故由归纳假设与 $\phi$ 的乘法性得 $\bar{\phi}(xy) = (\phi_-\star\phi)(x)(\phi_-\star\phi)(y) - \phi_-(x)\phi_-(y)$。简记 $A_1 \coloneqq \phi_-(x),\, B_1 \coloneqq \bar{\phi}(x),\, A_2 \coloneqq \phi_-(y),\, B_2 \coloneqq \bar{\phi}(y)$，因 $(\phi_-\star\phi)(x) = A_1 + B_1$ 且 $A_i = -R(B_i)$，上式化为 $\bar{\phi}(xy) = B_1 B_2 - R(B_1) B_2 - B_1 R(B_2)$。对两边作用 $-R$ 并立即援引 Rota–Baxter 恒等式 (14.20)：

$$
\phi_-(xy) = R\bigl(R(B_1)B_2 + B_1 R(B_2) - B_1 B_2\bigr) = R(B_1) R(B_2) = \phi_-(x)\phi_-(y).
$$

于是 $\phi_-$ 为代数特征标，进而 $\phi_+ = \phi_-\star\phi$ 作为两特征标的卷积亦为代数特征标。最后，式 (14.22) 恰为 $\mathrm{MS}$ 方案下 Bogoliubov 递归的逐字复述，迭代展开即还原定理 14.8 的森林抵消项与有限振幅。 $\blacksquare$

#### 例 14.14（两圈四点图的 Connes–Kreimer 余积与非局域极点消去）

在无质量 $\phi^4_4$（$d = 4 - \varepsilon$）中，记单圈四点泡泡图为 $\gamma_1$，其截断振幅在动量尺度 $p$ 下为 $\phi(\gamma_1)(p) = \frac{a}{\varepsilon}(p^2/\mu^2)^{-\varepsilon/2}(1 + c_1\varepsilon + \cdots) = \frac{a}{\varepsilon} - \frac{a}{2}\ln\frac{p^2}{\mu^2} + a c_1 + O(\varepsilon)$（其中 $a = \frac{2}{(4\pi)^2}$），于是 $\phi_-(\gamma_1) = -\frac{a}{\varepsilon}$。考察两类典型两圈四点图：

1. **双泡泡链图** $\Gamma_{\mathrm{ch}}$（两个单圈泡泡首尾相接）：含两个无交单圈发散子图（各自商图均为 $\gamma_1$），余积为 $\Delta(\Gamma_{\mathrm{ch}}) = \Gamma_{\mathrm{ch}}\otimes\mathbf{1} + \mathbf{1}\otimes\Gamma_{\mathrm{ch}} + 2\gamma_1\otimes\gamma_1$。因两圈因子化，记 $b(p) \coloneqq -\frac{a}{2}\ln\frac{p^2}{\mu^2} + a c_1$，有 $\phi(\Gamma_{\mathrm{ch}}) = (\frac{a}{\varepsilon} + b(p))^2$，代入式 (14.22) 得

$$
\bar{\phi}(\Gamma_{\mathrm{ch}})
    = \left(\frac{a}{\varepsilon} + b(p)\right)^2 - \frac{2a}{\varepsilon}\left(\frac{a}{\varepsilon} + b(p)\right)
    = -\frac{a^2}{\varepsilon^2} + b(p)^2 + O(\varepsilon),
$$

  含动量的非局域极点 $\frac{2ab(p)}{\varepsilon}$ 精确抵消，留下纯局域抵消项 $\phi_-(\Gamma_{\mathrm{ch}}) = \frac{a^2}{\varepsilon^2}$ 与有限振幅 $\phi_+(\Gamma_{\mathrm{ch}}) = b(p)^2$。
2. **嵌套冰激凌锥图** $\Gamma_{\mathrm{nest}}$（单圈泡泡 $\gamma_1$ 嵌入另一圈的单个顶点）：仅有唯一真发散子图 $\gamma_1$ 且 $\Gamma_{\mathrm{nest}}/\gamma_1 = \gamma_1$，故 $\Delta(\Gamma_{\mathrm{nest}}) = \Gamma_{\mathrm{nest}}\otimes\mathbf{1} + \mathbf{1}\otimes\Gamma_{\mathrm{nest}} + \gamma_1\otimes\gamma_1$。内圈的 $(q^2/\mu^2)^{-\varepsilon/2}$ 使外圈积分幂次增加 $\varepsilon/2$，整体产生因子 $\frac{1}{2}$ 并按 $(p^2/\mu^2)^{-\varepsilon}$ 标度，即 $\phi(\Gamma_{\mathrm{nest}})(p) = \frac{a^2}{2\varepsilon^2} - \frac{a^2}{2\varepsilon}\ln\frac{p^2}{\mu^2} + \frac{a^2 c_2}{2\varepsilon} + O(1)$。加上子图抵消项 $\phi_-(\gamma_1)\phi(\gamma_1)(p) = -\frac{a^2}{\varepsilon^2} + \frac{a^2}{2\varepsilon}\ln\frac{p^2}{\mu^2} - \frac{a^2 c_1}{\varepsilon}$，两处非局域对数极点 $\mp\frac{a^2}{2\varepsilon}\ln\frac{p^2}{\mu^2}$ 恰好精确抵消，导出纯常数抵消项 $\phi_-(\Gamma_{\mathrm{nest}}) = \frac{a^2}{2\varepsilon^2} + \frac{a^2(c_1 - c_2/2)}{\varepsilon}$。

## 14.4 严格构造场论：$P(\phi)_2$ 与 $\phi^4_3$ 测度

微扰重正化逐阶给出了有限振幅，却未能证明相互作用量子场测度非微扰存在。本节转向 Glimm–Jaffe 构造场论与近代随机量化分析，在超可重正化维数 $d = 2, 3$ 严格构造欧氏测度，并阐明 $d = 4$ 的平凡性障碍。

在二维有界区域 $\Lambda \subset {\mathbb{R}}^2$ 上，考虑下有界偶数次实多项式 $P(u) = a_{2n} u^{2n} + \sum_{j=0}^{2n-1} a_j u^j$（$a_{2n} > 0,\, n \ge 2$），置 Wick 截断相互作用泛函 $V_{\Lambda,\kappa}(\phi) \coloneqq \int_\Lambda :\!P(\phi_\kappa(x))\!:\,\mathrm{d} x$。尽管裸多项式 $P(u)$ 下有界，但 Wick 减除引入的负二次项（如 $:\!\phi_\kappa^4\!: = \phi_\kappa^4 - 6c_\kappa\phi_\kappa^2 + 3c_\kappa^2 \ge -6 c_\kappa^2$）使 $V_{\Lambda,\kappa}$ 的下界随截断按 $-O((\ln\kappa)^n)$ 趋向 $-\infty$，故极限 $V_\Lambda$ 根本没有一致下界。然而，使 $V_\Lambda$ 取极大负值的事件概率呈超指数衰减，这一关键估计源于高斯空间上的对数 Sobolev 不等式（卷七·第 4 章）。

> [!IMPORTANT] 引理 14.15（Nelson 超收缩性与 Wiener 混沌 $L^q$ 矩等价）
> 在欧氏高斯自由场概率空间 $({\mathcal{S}}'({\mathbb{R}}^d), \mu_C)$ 上，记 $\mathcal{P}_{\le M} \subset L^2(\mu_C)$ 为关于 $\phi$ 次数不超过 $M$ 的多项式（即前 $M$ 阶 Wiener 混沌直和 $\bigoplus_{j=0}^M \mathcal{H}_j$）的 $L^2$-闭包，记 $P_t \coloneqq e^{-t\mathcal{N}}$ 为 Ornstein–Uhlenbeck 半群（数算子 $\mathcal{N}$ 在第 $j$ 阶混沌 $\mathcal{H}_j$ 上乘以 $j$）。由对数 Sobolev 不等式，对任意 $1 < p \le q < \infty$ 与满足 $e^{2t} \ge \frac{q - 1}{p - 1}$ 的 $t \ge 0$，成立**Nelson 超收缩性估计**（Nelson hypercontractivity）：
>
> $$
> \|P_t F\|_{L^q(\mu_C)} \le \|F\|_{L^p(\mu_C)}. \tag{14.23}
> $$
>
> 特别地，对任意 $F \in \mathcal{P}_{\le M}$ 与任意 $q \ge 2$，成立一致矩等价界：
>
> $$
> \|F\|_{L^q(\mu_C)} \le (q - 1)^{M/2}\|F\|_{L^2(\mu_C)}. \tag{14.24}
> $$

**证明.** 对 $F = \sum_{j=0}^M F_j \in \mathcal{P}_{\le M}$（其中各阶 Wiener 混沌分量 $F_j \in \mathcal{H}_j$ 两两 $L^2$-正交），选取 $p = 2$ 与 $e^{2t} = q - 1$，对 $G \coloneqq P_t^{-1} F = \sum_{j=0}^M e^{jt} F_j = \sum_{j=0}^M (q - 1)^{j/2} F_j$ 应用式 (14.23)：

$$
\begin{aligned}
\|F\|_{L^q(\mu_C)}^2
  = \|P_t G\|_{L^q(\mu_C)}^2
  &\le \|G\|_{L^2(\mu_C)}^2
   = \sum_{j=0}^M (q - 1)^j \|F_j\|_{L^2(\mu_C)}^2 \\
  &\le (q - 1)^M \sum_{j=0}^M \|F_j\|_{L^2(\mu_C)}^2
   = (q - 1)^M \|F\|_{L^2(\mu_C)}^2,
\end{aligned}
$$

两边开平方即证式 (14.24)。 $\blacksquare$

借助引理 14.15，可以给出二维有限体 $P(\phi)_2$ 相互作用测度存在性的完整严格证明。

> [!IMPORTANT] 定理 14.16（有限体 $P(\phi)_2$ 测度的指数可积性与存在性）
> 设 $d = 2$，$m > 0$，$\Lambda \subset {\mathbb{R}}^2$ 为有界可测区域，$P(u) = a_{2n} u^{2n} + \sum_{j=0}^{2n-1} a_j u^j$（$a_{2n} > 0,\, n \ge 2$）。则：
>
> 1. $V_{\Lambda,\kappa}$ 在 $L^q(\mu_C)$（对一切 $q < \infty$）中收敛至极限 $V_\Lambda \in \mathcal{P}_{\le 2n}$，且存在常数 $C_1, \alpha > 0$（可取 $\alpha = \frac{1}{2}$）使 $\|V_\Lambda - V_{\Lambda,\kappa}\|_{L^2(\mu_C)} \le C_1 \kappa^{-\alpha}$；
> 2. 对任意 $p \in [1, \infty)$，恒有 $e^{-V_\Lambda} \in L^p(\mu_C)$ 及 $\|e^{-V_{\Lambda,\kappa}} - e^{-V_\Lambda}\|_{L^p(\mu_C)} \to 0$。从而有限体相互作用测度
>
> $$
> \mathrm{d}\nu_\Lambda(\phi) \coloneqq \frac{1}{Z_\Lambda} e^{-V_\Lambda(\phi)}\,\mathrm{d}\mu_C(\phi),\qquad
>     Z_\Lambda \coloneqq \int e^{-V_\Lambda}\,\mathrm{d}\mu_C \in (0, \infty) \tag{14.25}
> $$
>
>   在 ${\mathcal{S}}'({\mathbb{R}}^2)$ 上严格良定义，且绝对连续于自由场测度（$\nu_\Lambda \ll \mu_C$）。

**证明.** **第一步（截断势的确定性对数下界）**：对每个 $x \in \Lambda$，令 $s \coloneqq \phi_\kappa(x)/\sqrt{c_\kappa}$，则 $:\!P(\phi_\kappa(x))\!: = c_\kappa^n \bigl(a_{2n}\mathrm{He}_{2n}(s) + \sum_{j=0}^{2n-1} a_j c_\kappa^{(j - 2n)/2}\mathrm{He}_j(s)\bigr)$。因 $c_\kappa = \frac{1}{2\pi}\ln\kappa + O(1)$，对充分大 $\kappa \ge \kappa_0$ 有 $c_\kappa \ge 1$，低次项系数一致有界；又因首项 $a_{2n} s^{2n}$ 具正系数且为偶数次，括弧内多项式关于 $s \in {\mathbb{R}}$ 有一致下界 $-B_0$（与 $\kappa$ 无关）。对 $x \in \Lambda$ 积分即得确定性下界：

$$
V_{\Lambda,\kappa}(\phi) \ge -B_0|\Lambda|\, c_\kappa^n \ge -B(\ln\kappa)^n,\qquad \forall \kappa \ge \kappa_0. \tag{14.26}
$$

**第二步（$L^2$ 收敛速率估计）**：由式 (14.7)，对任意 $1 \le j \le 2n$，记 $C_{1,\kappa} \coloneqq \rho_\kappa * C$，有

$$
\Bigl\|\!\int_\Lambda \bigl(:\!\phi^j\!: - :\!\phi_\kappa^j\!:\bigr)\,\mathrm{d} x\Bigr\|_{L^2}^2
  = j!\iint_{\Lambda^2}\bigl(C^j - 2 C_{1,\kappa}^j + C_\kappa^j\bigr)(x - y)\,\mathrm{d} x\,\mathrm{d} y.
$$

在二维 Fourier 空间，$|1 - \hat{\rho}(k/\kappa)| \le C_0\min(1, |k|/\kappa)$，由 Plancherel 定理直接得 $\|C - C_\kappa\|_{L^2({\mathbb{R}}^2)}^2 = \int_{{\mathbb{R}}^2}\frac{(1 - |\hat{\rho}(k/\kappa)|^2)^2}{(k^2 + m^2)^2}\frac{\mathrm{d}^2 k}{(2\pi)^2} = O(\kappa^{-2})$（对 $C - C_{1,\kappa}$ 同理）。利用 $|a^j - b^j| \le j|a - b|(|a|^{j-1} + |b|^{j-1})$、Cauchy–Schwarz 不等式以及对数奇性保证 $\|C\|_{L^{2(j-1)}(\Lambda-\Lambda)} < \infty$ 且 $\|C_\kappa\|_{L^{2(j-1)}}$ 一致有界，知上述二重积分以 $O(\kappa^{-1})$ 衰减，开方即得 $\|V_\Lambda - V_{\Lambda,\kappa}\|_{L^2(\mu_C)} \le C_1\kappa^{-1/2}$。结合式 (14.24) 即知 $V_{\Lambda,\kappa} \to V_\Lambda$ 在一切 $L^q(\mu_C)$ 中成立。
**第三步（双指数下尾估计与指数可积性）**：因 $V_\Lambda - V_{\Lambda,\kappa} \in \mathcal{P}_{\le 2n}$，由引理 14.15 与第二步得 $\|V_\Lambda - V_{\Lambda,\kappa}\|_{L^q} \le C_1 q^n \kappa^{-1/2}$（$\forall q \ge 2$）。给定充分大阈值 $t > 2B(\ln\kappa_0)^n$，选取 $\kappa(t) \coloneqq \exp\bigl((t/(2B))^{1/n}\bigr)$ 使式 (14.26) 恰为 $V_{\Lambda,\kappa(t)} \ge -t/2$。于是 $\{V_\Lambda \le -t\} \subseteq \{|V_\Lambda - V_{\Lambda,\kappa(t)}| \ge t/2\}$，由 Markov 不等式得 $\mu_C(V_\Lambda \le -t) \le \bigl(\frac{2}{t}\|V_\Lambda - V_{\Lambda,\kappa(t)}\|_{L^q}\bigr)^q \le \bigl(\frac{2 C_1 q^n}{t}\kappa(t)^{-1/2}\bigr)^q$。选取 $q = q(t) \coloneqq \bigl(\frac{t}{2e C_1}\bigr)^{1/n}\kappa(t)^{1/(2n)}$，当 $t \ge t_0$ 充分大时 $q(t) \ge 2$ 且底数为 $e^{-1}$，导出**双指数尾界**：

$$
\mu_C(V_\Lambda \le -t) \le e^{-q(t)} = \exp\!\left(-c_0 t^{1/n}\exp\!\bigl(c_1 t^{1/n}\bigr)\right), \tag{14.27}
$$

其中 $c_0, c_1 > 0$ 仅依赖 $P, |\Lambda|, m$。由于双指数衰减压倒任意线性指数 $e^{pt}$，分层积分 $\int e^{-p V_\Lambda}\,\mathrm{d}\mu_C \le e^{p t_0} + p\int_{t_0}^\infty e^{pt}\,\mu_C(V_\Lambda \le -t)\,\mathrm{d} t < \infty$ 对一切 $p \in [1, \infty)$ 成立。
**第四步（$L^p$ 收敛与测度正定性）**：对截断势 $V_{\Lambda,\kappa_1}$ 重复第三步（在 $\kappa(t) \ge \kappa_1$ 时直接由 $V_{\Lambda,\kappa_1} \ge -t/2$ 知事件为空），得一致界 $\sup_\kappa \|e^{-V_{\Lambda,\kappa}}\|_{L^{2p}} < \infty$。由 $|e^{-a} - e^{-b}| \le |a - b|(e^{-a} + e^{-b})$ 与 Hölder 不等式知 $\|e^{-V_{\Lambda,\kappa}} - e^{-V_\Lambda}\|_{L^p} \le \|V_{\Lambda,\kappa} - V_\Lambda\|_{L^{2p}}(\|e^{-V_{\Lambda,\kappa}}\|_{L^{2p}} + \|e^{-V_\Lambda}\|_{L^{2p}}) \to 0$。又因 $V_\Lambda \in L^1(\mu_C)$ 几乎处处有限，故 $Z_\Lambda > 0$。 $\blacksquare$

当维数升至 $d = 3$，情形发生本质跃迁。由定义 14.6，$\phi^4_3$ 虽仍超可重正化（$[\lambda] = 1$），但发散 1PI 图除单圈蝌蚪图（$\omega = 1$，由 Wick 正规序抵消）外，还包含两圈日落质量图（$\omega = 0$，对数发散）及至多三圈真空图。具体而言，有限体 $\phi^4_3$ 紫外截断作用量必须写成

$$
S_{\Lambda,\kappa}[\phi]
  = \frac{\lambda}{4!}\int_\Lambda :\!\phi_\kappa^4\!:\,\mathrm{d} x
  + \frac{1}{2}\delta m_\kappa^2 \int_\Lambda :\!\phi_\kappa^2\!:\,\mathrm{d} x
  + E_{\Lambda,\kappa}, \tag{14.28}
$$

其中二阶质量抵消项精确匹配日落图积分 $\delta m_\kappa^2 = \frac{\lambda^2}{6}\int_{{\mathbb{R}}^3} C_\kappa(x)^3\,\mathrm{d} x \sim \frac{\lambda^2}{96\pi^2}\ln\kappa$，而真空能抵消项 $E_{\Lambda,\kappa}$ 含线性发散（两圈 $\lambda^2\int C_\kappa^4 \sim \kappa$）与对数发散（三圈 $\lambda^3\ln\kappa$）。由于 $:\!\phi_\kappa^4\!:$ 本身在 $d = 3$ 中甚至不在 $L^2(\mu_C)$ 收敛，Nelson 的直接密度证明彻底失效，且极限相互作用测度 $\nu_\Lambda^{\phi^4_3}$ 与自由场测度 $\mu_C$ **相互奇异**（$\nu_\Lambda^{\phi^4_3} \perp \mu_C$）。

> [!IMPORTANT] 定理 14.17（$\phi^4_3$ 构造存在性、OS 重构与 $d \ge 4$ 平凡性）
> 设耦合 $\lambda > 0$，欧氏标量 $\phi^4_d$ 模型在维数 $d = 2, 3, 4$ 呈现以下完整构造图景：
>
> 1. **$d = 3$ 构造存在性**：在适当选取式 (14.28) 的抵消项 $(\delta m_\kappa^2, E_{\Lambda,\kappa})$ 后，有限体测度 $\mathrm{d}\nu_{\Lambda,\kappa} \coloneqq Z_{\Lambda,\kappa}^{-1} e^{-S_{\Lambda,\kappa}}\,\mathrm{d}\mu_C$ 在 $\kappa \to \infty$ 时弱收敛至非高斯测度 $\nu_\Lambda^{\phi^4_3}$；经由热力学极限 $\Lambda \uparrow {\mathbb{R}}^3$ 可得平移与旋转不变的无限体欧氏测度 $\nu^{\phi^4_3}$。
> 2. **反射正性与 OS 公理重构**：在间距为 $a$ 的欧氏格点 $(a{\mathbb{Z}})^d$ 上，近邻差分动能加单点相互作用势 $\phi^4_d$ 严格满足 Osterwalder–Schrader 反射正性（回调第 13 章）；该性质在连续极限 $a \to 0$ 与无限体极限下保持。在 $d = 2, 3$（充分大质量 $m$ 或小 $\lambda/m^{4-d}$）下，结合簇展开可验证全部 OS 公理（OS0–OS4），经 OS 重构定理导出满足全部 Wightman 公理的非平凡相对论量子场论。
> 3. **$d \ge 4$ 非微扰高斯平凡性（Aizenman–Duminil-Copin）**：当 $d \ge 4$（含临界维数 $d = 4$）时，任意近邻铁磁格点 $\phi^4_d$ 模型在标度极限下的任意非退化极限测度均必为广义高斯测度，即全部高阶连通 Schwinger 函数恒为零（$S_c^{(2n)} \equiv 0,\,\forall n \ge 2$）。

**主要构造路线与机制概述.** 对 (1)，历史上与近代形成了三条深刻互补的严格构造路线：
(a) **Glimm 相空间胞腔展开**（Glimm–Jaffe）：将三维动量空间按几何壳层 $M_j \sim 2^j$ 切分，同时将位置空间划分为边长 $M_j^{-1}$ 的胞腔，在各尺度上局部抵消日落质量与真空发散，通过多尺度簇展开对有限体自由能建立一致上下界 $\exp(-C|\Lambda|) \le Z_{\Lambda,\kappa} \le \exp(C|\Lambda|)$；
(b) **随机量化与正则性结构**（Hairer–Shen，衔接卷七·第 9 章）：将 $\nu_\Lambda^{\phi^4_3}$ 视为三维动态 $\phi^4_3$ 抛物奇异 SPDE

$$
\partial_t \Phi
  = \Delta\Phi - m^2\Phi - \frac{\lambda}{3!}\Phi^3 + \bigl(\tfrac{\lambda}{2}c_\kappa - \delta m_\kappa^2\bigr)\Phi + \sqrt{2}\,\xi
$$

（$\xi$ 为时空白噪声）的唯一不变测度，用正则性结构或仿控微积分证明重正化流在全局时间适定且具强 Feller 紧性，直接构造出满足反射正性与旋转不变性的极限测度；
(c) **Barashkov–Gubinelli 变分构造**：将尺度演化高斯场视作柱 Brownian 运动积分 $W_\infty$，借 Boué–Dupuis 变分公式将自由能改写为随机控制极值

$$
-\ln Z_{\Lambda,\kappa}
  = \inf_{u} \mathbb{E}\left[S_{\Lambda,\kappa}\bigl(W_\infty + I(u)\bigr)
    + \frac{1}{2}\int_0^\infty \|u_t\|_{L^2}^2\,\mathrm{d} t\right],
$$

通过构造显式反奇性漂移 $u$ 精准抵消日落与三次随机项的紫外奇性，以纯概率论变分估计直接导出一致紧性与非高斯性。

对 (3) 的平凡性机制（呼应第 12 章）：经 Griffiths–Simon 表示将格点 $\phi^4_d$ 化归为铁磁 Ising 自旋极限后，连通四点函数 $U_4(x_1,x_2,x_3,x_4)$ 满足 Lebowitz 负定不等式 $U_4 \le 0$，且由 Aizenman 随机电流切换引理受控于两份独立随机电流簇相交的概率 ${\mathbb{P}}(\mathcal{C}_1 \cap \mathcal{C}_2 \neq \varnothing)$。因随机电流簇具有二维随机游走型的有效分形维数 $2$，在 $d > 4$ 时两簇相交概率按格距幂律 $a^{d-4} \to 0$ 消逝；而在临界维数 $d = 4$，Aizenman–Duminil-Copin 借多尺度树图下界证明相交概率以对数速率 $O\bigl((\ln(1/a))^{-c}\bigr) \to 0$ 消逝，非微扰证实了例 14.10 中单圈 Landau 极点所预示的四维标量场连续极限平凡性。 $\blacksquare$

### 格点单圈自能发散、Wick 正交矩阵元与零维 $\phi^4$ Padé–Borel 求和

下面自包含 Python 程序依次验证本章三处核心数值特征：(a) 在固定物理盒 $L=4,\,m=1$ 下随紫外动量截断 $\Lambda = \pi N / L$ 加密一维与二维格点，检验 $d=1$ 单圈蝌蚪自能收敛至精确值 $\frac{1}{2m}\coth(mL/2)$，而 $d=2$ 呈对数发散且斜率精确匹配 $\frac{1}{2\pi}$；(b) 借 Gauss–Hermite 求积验证 Wick 正规序正交矩阵元 $\mathbb{E}[:\!\phi^m\!:\,:\!\phi^n\!:] = \delta_{mn}n!c^n$ 及蝌蚪项消去 $\mathbb{E}[:\!\phi^4\!:\phi^2]=0$；(c) 对零维 $\phi^4$ 配分函数 $Z(\lambda) = \frac{1}{\sqrt{2\pi}}\int_{\mathbb{R}} e^{-x^2/2 - \lambda x^4/24}\,\mathrm{d} x$（$\lambda=1$），展示 12 阶微扰部分和剧烈发散至 $6\times 10^4$，而纯 NumPy $[6/6]$ Padé–Borel 重求和将其精确恢复至误差小于 $10^{-7}$。

```python
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.integrate import quad

# 1. 1D 与 2D 格点单圈蝌蚪自能随截断的对数发散斜率
L, m = 4.0, 1.0
Ns = np.array([64, 128, 256, 512])
Lam = np.pi * Ns / L
I1, I2 = [], []
for N in Ns:
    a = L / N
    n = np.arange(N)
    kh2 = (4.0 / a**2) * np.sin(np.pi * n / N) ** 2
    I1.append(np.sum(1.0 / (kh2 + m**2)) / L)
    I2.append(np.sum(1.0 / (kh2[:, None] + kh2[None, :] + m**2)) / L**2)
I1, I2 = np.array(I1), np.array(I2)
I1_ex = 0.5 / m / np.tanh(0.5 * m * L)
slope_2d, _ = np.polyfit(np.log(Lam), I2, 1)
assert abs(I1[-1] - I1_ex) < 1e-4
assert abs(slope_2d - 1.0 / (2.0 * np.pi)) < 5e-4

# 2. Wick 正规序矩阵元正交性与蝌蚪发散消去
c_var = 0.75
pts, wts = hermgauss(20)
phi = np.sqrt(2.0 * c_var) * pts
w = wts / np.sqrt(np.pi)

def wick_pow(x, n, c):
    if n == 0:
        return np.ones_like(x)
    if n == 1:
        return x.copy()
    p0, p1 = np.ones_like(x), x.copy()
    for k in range(1, n):
        p0, p1 = p1, x * p1 - k * c * p0
    return p1

W = [wick_pow(phi, n, c_var) for n in range(5)]
G = np.array([[np.sum(w * W[i] * W[j]) for j in range(5)] for i in range(5)])
fact = np.array([1.0, 1.0, 2.0, 6.0, 24.0])
assert np.allclose(G, np.diag(fact * c_var ** np.arange(5)), atol=1e-11)
assert abs(float(np.sum(w * W[4] * phi**2))) < 1e-11
assert abs(float(np.sum(w * phi**4 * phi**2)) - 15.0 * c_var**3) < 1e-11

# 3. 零维 $\phi^4$ 渐近发散与 $[6/6]$ Pade-Borel 求和对比
lam, M = 1.0, 6
Z_ex, _ = quad(
    lambda x: np.exp(-0.5 * x**2 - lam * x**4 / 24.0) / np.sqrt(2.0 * np.pi),
    -np.inf, np.inf,
)
cn, bn = np.ones(2 * M + 1), np.ones(2 * M + 1)
for n in range(1, 2 * M + 1):
    cn[n] = -cn[n - 1] * (4 * n - 1) * (4 * n - 3) / (24.0 * n)
    bn[n] = cn[n] / np.prod(np.arange(1, n + 1, dtype=float))
S_div = float(np.sum(cn * lam ** np.arange(2 * M + 1)))

A = np.array([[bn[M + 1 + i - j] for j in range(1, M + 1)] for i in range(M)])
q = np.concatenate(([1.0], np.linalg.solve(A, -bn[M + 1 : 2 * M + 1])))
p = np.array([sum(bn[k - j] * q[j] for j in range(k + 1)) for k in range(M + 1)])

def pade_val(u):
    up = u ** np.arange(M + 1)
    return float(np.dot(p, up) / np.dot(q, up))

Z_pb, _ = quad(lambda t: np.exp(-t) * pade_val(lam * t), 0.0, np.inf)
assert abs(S_div - Z_ex) > 1e4
assert abs(Z_pb - Z_ex) < 1e-7
```

> [!WARNING] 微扰重正化与构造场论中的三类典型误区
> 1. **Dyson 论点与 Borel 发散级数**：即使在严格构造的 $\phi^4_2$ 或 QED 中，微扰展开级数 $\sum c_n \lambda^n$ 的收敛半径亦恒为零。Dyson 论点一针见血地指出：若级数在 $\lambda = 0$ 某邻域收敛，则可解析延拓至 $\lambda < 0$，但负耦合下势能 $\frac{\lambda}{4!}\phi^4$ 下无界，真空瞬间隧穿崩塌，物理关联函数在 $\lambda = 0$ 必有本质奇点，从而微扰系数必以 $n!$ 速率增长。尽管如此，微扰展开并非失效：对 $\phi^4_2$ 与 $\phi^4_3$（小耦合），Eckmann–Magnen–Sénéor 与 Magnen–Sénéor 严格证明了全部 Schwinger 函数关于 $\lambda$ 具有**Borel 可和性**（Borel summability），即 Borel 变换沿正实轴解析延拓后的 Laplace 积分唯一恢复非微扰构造解。
> 2. **误以为 $:\!\phi^4\!:$ 的下无界性会破坏 Gibbs 测度可积性**：因为 $:\!\phi_\kappa^4\!: \ge -6 c_\kappa^2 \to -\infty$，常误判 $\int e^{-V_\Lambda}\,\mathrm{d}\mu_C$ 发散。定理 14.16 表明，仅当高频振幅异常巨大时 $V_\Lambda$ 才落入深负区域，而由 Nelson 超收缩性得到的双指数尾界 (14.27) 以绝对优势压倒线性指数发散。
> 3. **混淆微扰可重正性与非微扰连续极限存在性**：$\phi^4_4$ 在微扰论中完美可重正化，每一圈阶均可由有限个抵消项吸收发散；但正 $\beta$-函数导致的紫外 Landau 极点与 Aizenman–Duminil-Copin 定理共同表明，其非微扰连续极限实际上是平凡自由场。真正的紫外完备性依赖渐近自由或非平凡紫外不动点。

> [!NOTE] 微扰重正化、代数结构与非微扰构造的跨卷纵贯
> 本章的四条路径构成现代量子场论数学基础的闭环网络：
>
> ```mermaid
flowchart LR
    n0_0["Wick / 1PI 展开"]
    n0_1["Hopf Birkhoff 分解"]
    n0_2["Callan--Symanzik 流"]
    n1_0["$P(φ)_2 / φ^4_3$ 测度"]
    n1_1["Wightman 场论"]
    n1_2["$d ≥ 4$ 高斯平凡性"]
    n0_0 -->|"BPHZ 森林"| n0_1
    n0_0 -->|"超可重正化"| n1_0
    n0_1 -->|"标度不变"| n0_2
    n0_2 -->|"d = 4 极点"| n1_2
    n1_0 -->|"OS 反射正性"| n1_1
```
>
> 在全套体系的坐标中：(1) 第 14.3 节的 Connes–Kreimer Hopf 代数直接调用卷四·第 15 章分次连通 Hopf 代数与对极结构，将分析减除转译为代数群分解；(2) 第 14.4 节的 Nelson 超收缩性根植于卷七·第 4 章高斯对数 Sobolev 不等式，而三维 $\phi^4_3$ 随机量化路线直接对接卷七·第 9 章奇异 SPDE 与正则性结构；(3) 反射正性重构回调第 13 章 OS 公理，$d = 4$ 平凡性与 Wilson–Fisher 不动点呼应第 12 章随机电流与重正化群，而负号 $\beta$-函数的非阿贝尔渐近自由则开启第 16 章 Yang–Mills 规范场论的量子化篇章。

## 本章习题

1. **14.1** **[基础]**  分别计算六维三次标量理论 $\phi^3_6$ 与四维四次标量理论 $\phi^4_4$ 中任意连通 1PI 图的表面发散度 $\omega(G)$，验证两者的裸耦合常数均无量纲（即可重正化），并列出两种理论中全部表面发散（$\omega(G) \ge 0$）的外腿数 $E$ 及对应的局域抵消项算符结构。
2. **14.2** **[基础]**  在欧氏维数正规化 $d = 4 - \varepsilon$ 下，利用 Feynman 参数化与高斯积分完整计算单圈泡泡积分 $\mu^\varepsilon B(p) = \mu^\varepsilon \int \frac{\mathrm{d}^d q}{(2\pi)^d}\frac{1}{(q^2 + m^2)((p+q)^2 + m^2)}$，将其展开至 $O(\varepsilon^0)$ 阶，明确提取 $1/\varepsilon$ 极点项与依赖外动量的有限积分项，并求在 $p^2 \gg m^2$ 极限下的高能对数渐近。
3. **14.3** **[进阶]**  设 $\phi$ 为欧氏高斯自由场（协方差 $C$），$f, g \in {\mathcal{S}}({\mathbb{R}}^d)$。利用特征泛函 (14.3) 严格证明 Wick 指数生成恒等式 $:\!e^{\alpha\phi(f)}\!: \coloneqq e^{-\frac{1}{2}\alpha^2\langle f,Cf\rangle}e^{\alpha\phi(f)}$ 满足 $\mathbb{E}[:\!e^{\alpha\phi(f)}\!:\,:\!e^{\beta\phi(g)}\!:] = e^{\alpha\beta\langle f,Cg\rangle}$；由此推出正交关系 $\mathbb{E}[:\!\phi(f)^m\!:\,:\!\phi(g)^n\!:] = \delta_{mn}\, n!\,\langle f,Cg\rangle^n$，并验证三项递归式 $:\!\phi(f)^{n+1}\!: = \phi(f):\!\phi(f)^n\!: - n\langle f,Cf\rangle :\!\phi(f)^{n-1}\!:$。
4. **14.4** **[进阶]**  对二维有界区域 $\Lambda \subset {\mathbb{R}}^2$ 上的纯四次相互作用 $V_{\Lambda,\kappa} \coloneqq \frac{\lambda}{4!}\int_\Lambda :\!\phi_\kappa^4(x)\!:\,\mathrm{d} x$（$\lambda > 0$）：(1) 直接配方求 $:\!\phi_\kappa^4(x)\!:$ 的精确确定性下界（以 $c_\kappa$ 表示）；(2) 结合引理 14.15 给出 $\|V_\Lambda - V_{\Lambda,\kappa}\|_{L^{2k}} \le (2k - 1)^2 \|V_\Lambda - V_{\Lambda,\kappa}\|_{L^2}$ 及 $\|V_\Lambda - V_{\Lambda,\kappa}\|_{L^2} \le C_1\kappa^{-\alpha}$（$\alpha > 0$），通过优化整数阶矩 $2k$ 与截断尺度 $\kappa(t)$，显式推导出双指数下尾估计 $\mu_C(V_\Lambda \le -t) \le \exp\bigl(-c_0\sqrt{t}\exp(c_1\sqrt{t})\bigr)$，并证得对一切 $p \ge 1$ 皆有 $\int e^{-p V_\Lambda}\,\mathrm{d}\mu_C < \infty$。
5. **14.5** **[挑战]**  考察零维 $\phi^4$ 配分函数 $Z(\lambda) \coloneqq \frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty} e^{-\frac{1}{2}x^2 - \frac{\lambda}{4!}x^4}\,\mathrm{d} x$（$\operatorname{Re}\lambda > 0$）：(1) 导出其形式微扰展开 $Z(\lambda) \sim \sum_{n=0}^\infty c_n \lambda^n$ 的精确系数 $c_n$，并用 Stirling 公式证明阶乘增长渐近 $|c_n| \sim \frac{1}{\pi\sqrt{2}\,n}(2/3)^n n!$；(2) 求标准 Borel 变换 $\mathcal{B}(t) \coloneqq \sum_{n=0}^\infty \frac{c_n}{n!} t^n$ 的收敛半径，并将其显式表为 Gauss 超几何函数 ${}_2F_1$ 及 Euler 积分表示，证明 $\mathcal{B}(t)$ 可解析延拓至割平面 ${\mathbb{C}} \setminus (-\infty, -3/2]$ 且在 ${\mathbb{R}}_+$ 上一致有界；(3) 严格证明对一切 $\operatorname{Re}\lambda > 0$，Laplace–Borel 积分 $\int_0^\infty e^{-t}\mathcal{B}(\lambda t)\,\mathrm{d} t$ 精确还原 $Z(\lambda)$。
6. **14.6** **[编程]**  编写自包含 Python（NumPy）程序，在 $L \times L$（取 $L = 10$）二维周期格点上实现混合 Monte Carlo（HMC，带蛙跳辛积分与 Metropolis 接收判准）采样器，模拟欧氏格点 $\phi^4$ 理论（$m_0^2 = 1.0,\,\lambda = 1.2$）。通过零动量磁化率 $\chi = \frac{1}{L^2}\langle(\sum_x \phi_x)^2\rangle$ 定义有效重正化质量平方 $m_{\mathrm{eff}}^2 \coloneqq \chi^{-1}$，分别对自由场（$\lambda = 0$）、裸作用量与加入单圈 Wick 抵消项 $-\frac{\lambda}{4}G_0(0)\sum_x \phi_x^2$ 的重正化作用量进行并行多链采样，以断言验证：(1) 蛙跳 HMC 接收率位于 $(0.80, 0.99)$；(2) 裸作用量质量偏移 $m_{\mathrm{eff,bare}}^2 - m_0^2$ 与单圈蝌蚪预言 $\delta m^2 = \frac{\lambda}{2}G_0(0)$ 吻合；(3) 引入 Wick 抵消项后有效质量平方回稳至 $m_0^2$ 附近（仅余微小的两圈日落项修正）。
