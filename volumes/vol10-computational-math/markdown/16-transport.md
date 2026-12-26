# 第 16 章 计算最优传输、Wasserstein 几何与扩散生成模型

> [!TIP] 从搬运泥土的变分问题到概率分布空间上的几何与生成
> 假设在数轴原点 $0$ 处堆放着单位质量的泥土，需要将其搬运至 $\{-1,+1\}$ 两处并各分配 $1/2$ 的质量。任何单值映射 $T:{\mathbb{R}}\to{\mathbb{R}}$ 只能将原点整体搬向一处，根本无法拆分原子；但若允许按联合分布将质量对半拆流，问题便立刻可行且最优平均平方代价为 $1$。更进一步，将 $\delta_0$ 变为 $\delta_2$ 时，欧氏线性插值 $(1-t)\delta_0 + t\delta_2$ 只在两点原地消长，始终在两个不相交的尖峰之间跳跃；而沿空间搬运的位移插值 $\delta_{2t}$ 则以匀速将质量从 $0$ 推向 $2$，忠实捕捉了底层几何结构。
>
> 这一几何视角在现代计算数学与生成式人工智能中完成了三次关键跃迁：
>
> 1. **静力学与对偶性**：将非凸的 Monge 映射问题松弛为无穷维线性规划（Kantorovich 耦合），以 $c$-循环单调性与 Brenier 定理刻画最优映射，并在 $1$ 维给出分位数单调重排的闭式解；
> 2. **动力学与流形几何**：在 Wasserstein 空间 $\mathcal{P}_2({\mathbb{R}}^d)$ 上引入位移插值、Benamou–Brenier 流体力学表述与 Otto 黎曼演算，使 Fokker–Planck 扩散方程显露为相对熵的 Wasserstein 梯度流；
> 3. **可计算性与生成动力学**：借助熵正则化与对数域 Sinkhorn 迭代实现高维大规模传输的线性收敛（并以去偏 Sinkhorn 散度扣除自传输偏差），最终将概率测度搬运推进至时间反演 SDE、概率流 ODE、条件流匹配（CFM）、统一扩散与流的随机插值框架以及 Schrödinger 桥与迭代比例拟合（IPF）。

## 16.1 Monge–Kantorovich 最优传输、对偶与 Brenier 定理

在两个可分完备度量空间（Polish 空间）$\mathcal{X},\mathcal{Y}$ 上，记 $\mathcal{P}(\mathcal{X})$ 为 Borel 概率测度空间。给定下半连续且下方有界的代价函数 $c:\mathcal{X}\times\mathcal{Y}\to [0,+\infty)$，最优传输追问如何以最小平均代价将源分布 $\mu\in\mathcal{P}(\mathcal{X})$ 搬运为目标分布 $\nu\in\mathcal{P}(\mathcal{Y})$。

> [!NOTE] 定义 16.1（Monge 映射、Kantorovich 耦合与传输代价）
> 设 $\mu\in\mathcal{P}(\mathcal{X}),\,\nu\in\mathcal{P}(\mathcal{Y})$。
>
> 1. **Monge 问题**：在所有满足推前条件 $T_\#\mu=\nu$（即对一切 Borel 集 $B\subseteq\mathcal{Y}$ 有 $\mu(T^{-1}(B))=\nu(B)$）的 Borel 映射 $T:\mathcal{X}\to\mathcal{Y}$ 中，求**最优传输映射**以极小化 $\inf_{T_\#\mu=\nu}\int_{\mathcal{X}} c(x,T(x))\,\mathrm{d}\mu(x)$。
> 2. **Kantorovich 松弛**：定义具有给定**边缘分布** $\mu,\nu$ 的**联合分布**（又称**耦合**或**传输计划**）集合 $\Pi(\mu,\nu) \coloneqq \{\pi\in\mathcal{P}(\mathcal{X}\times\mathcal{Y}) : (\mathrm{pr}_1)_\#\pi = \mu,\ (\mathrm{pr}_2)_\#\pi = \nu\}$。Kantorovich 问题在凸紧集 $\Pi(\mu,\nu)$ 上极小化线性**传输成本**泛函：
>
> $$
> \mathrm{OT}_c(\mu,\nu) \coloneqq \inf_{\pi\in\Pi(\mu,\nu)} \int_{\mathcal{X}\times\mathcal{Y}} c(x,y)\,\mathrm{d}\pi(x,y), \tag{16.1}
> $$
>
>   达到下确界的 $\pi^*\in\Pi(\mu,\nu)$ 称为**最优耦合**。当 $\mu=\sum_{i=1}^n a_i\delta_{x_i},\,\nu=\sum_{j=1}^m b_j\delta_{y_j}$ 为离散测度时，可行域化为运输多面体 $U(a,b)\coloneqq\{P\in{\mathbb{R}}_{\ge 0}^{n\times m} : P\mathbf{1}_m = a,\, P^T\mathbf{1}_n = b\}$，目标为线性规划 $\min_{P\in U(a,b)}\langle C, P\rangle$，其中 $C_{ij}=c(x_i,y_j)$。

每个满足 $T_\#\mu=\nu$ 的 Monge 映射均诱导出集中在图像上的耦合 $\pi_T \coloneqq (\mathrm{id}, T)_\#\mu\in\Pi(\mu,\nu)$，故总有 $\mathrm{OT}_c(\mu,\nu) \le \inf_{T_\#\mu=\nu}\int c(x,T(x))\,\mathrm{d}\mu$。与可能无可行解的 Monge 问题不同，$\Pi(\mu,\nu)$ 至少包含独立乘积测度 $\mu\otimes\nu$，且在 Prokhorov 弱紧性（卷三第 5 章）下，下半连续非负代价保证最优耦合 $\pi^*$ 必然存在。

为了刻画最优耦合的支集几何与对偶势函数，我们引入非线性共轭变换与循环单调性。

> [!NOTE] 定义 16.2（$c$-变换与 $c$-循环单调性）
> 给定代价函数 $c:\mathcal{X}\times\mathcal{Y}\to{\mathbb{R}}$：
>
> 1. 函数 $\varphi:\mathcal{X}\to{\mathbb{R}}\cup\{-\infty\}$ 的**$c$-变换**定义为 $\varphi^c(y) \coloneqq \inf_{x\in\mathcal{X}} \{c(x,y) - \varphi(x)\}$；若存在 $\psi:\mathcal{Y}\to{\mathbb{R}}\cup\{-\infty\}$ 使 $\varphi = \psi^c$（等价于 $\varphi^{cc}=\varphi$），称 $\varphi$ 为**$c$-凹函数**。
> 2. 集合 $\Gamma\subseteq\mathcal{X}\times\mathcal{Y}$ 称为**$c$-循环单调**的，若对任意 $m\ge 1$、任意点列 $\{(x_k,y_k)\}_{k=1}^m\subseteq\Gamma$（记 $y_{m+1}\coloneqq y_1$），皆满足
>
> $$
> \sum_{k=1}^{m} c(x_k, y_k) \le \sum_{k=1}^{m} c(x_k, y_{k+1}). \tag{16.2}
> $$

直观上，$c$-循环单调性断言：在连续代价且最优值有限时，在最优耦合支集 $\operatorname{supp}(\pi^*)$ 上任意抽取 $m$ 条传输弧并循环重连终点，总代价绝不会严格降低；否则沿该负权圈微调质量就能构造更优的可行计划。对偶地，线性规划 (16.1) 的 Lagrange 乘子对应源、汇两端的定价势函数 $\varphi,\psi$，当 $c(x,y)=d(x,y)$ 为度量时则退化为单一 Lipschitz 势函数。

> [!IMPORTANT] 定理 16.3（Kantorovich 对偶与 Kantorovich–Rubinstein $W_1$ 对偶定理）
> 设 $c:\mathcal{X}\times\mathcal{Y}\to [0,+\infty)$ 连续且满足 $c(x,y)\le a(x)+b(y)$（$a\in L^1(\mu),\,b\in L^1(\nu)$）。
>
> 1. **Kantorovich 强对偶**：令容许势对集合为 $\Phi_c \coloneqq \{(\varphi,\psi)\in L^1(\mu)\times L^1(\nu) : \varphi(x)+\psi(y)\le c(x,y),\ \forall x,y\}$（取可测代表，允许在各自的零测集上为 $-\infty$，下式只取可积势对），则
>
> $$
> \begin{aligned}
>     \mathrm{OT}_c(\mu,\nu)
>     &= \sup_{(\varphi,\psi)\in\Phi_c} \left(\int_{\mathcal{X}}\varphi\,\mathrm{d}\mu + \int_{\mathcal{Y}}\psi\,\mathrm{d}\nu\right) \\
>     &= \sup_{\varphi\ \text{为 }c\text{-凹}} \left(\int_{\mathcal{X}}\varphi\,\mathrm{d}\mu + \int_{\mathcal{Y}}\varphi^c\,\mathrm{d}\nu\right).
>   \end{aligned} \tag{16.3}
> $$
>
>   且最优耦合 $\pi^*$ 的支集 $\operatorname{supp}(\pi^*)$ 必 $c$-循环单调，同时在 $\operatorname{supp}(\pi^*)$ 上几乎处处取等：$\varphi^*(x) + (\varphi^*)^c(y) = c(x,y)$。
> 2. **Kantorovich–Rubinstein 定理**：当 $\mathcal{X}=\mathcal{Y}$ 且 $c(x,y)=d(x,y)$ 为底层度量（且 $\mu,\nu$ 具一阶矩）时，
>
> $$
> W_1(\mu,\nu)
>     \coloneqq \mathrm{OT}_d(\mu,\nu)
>     = \sup_{\|f\|_{\mathrm{Lip}}\le 1} \left(\int_{\mathcal{X}} f\,\mathrm{d}\mu - \int_{\mathcal{X}} f\,\mathrm{d}\nu\right), \tag{16.4}
> $$
>
>   其中 $\|f\|_{\mathrm{Lip}} \coloneqq \sup_{x\neq y} \frac{|f(x)-f(y)|}{d(x,y)}$。

**证明.** 将 $\varphi(x)+\psi(y)\le c(x,y)$ 对任一耦合积分即得弱对偶。为证等号，取最优耦合 $\pi^*$，记 $\Gamma=\operatorname{supp}(\pi^*)$，由可积上界知其代价有限。若 (16.2) 在某 $m$ 个支集点处失效，连续性保证各点有正质量邻域，使从各邻域任选一点后循环重连均能严格降价。令 $\pi_i$ 为 $\pi^*$ 限制到第 $i$ 个邻域并归一化所得的概率。独立抽取 $(X_i,Y_i)\sim\pi_i$，从 $\pi^*$ 减去 $\delta\sum_i\pi_i$，再加上 $\delta\sum_i\operatorname{Law}(X_i,Y_{i+1})$（下标循环）。取 $\delta$ 不超过最小邻域质量除以 $m$，即便邻域相交仍得到非负耦合，两边缘不变而代价下降，矛盾。

固定 $(x_0,y_0)\in\Gamma$。对任意 $z$，在 $n\ge0$、$(x_i,y_i)\in\Gamma$（$1\le i\le n$）、$x_{n+1}=z$ 的所有有限链上取

$$
\varphi(z)=\inf\sum_{i=0}^n\bigl[c(x_{i+1},y_i)-c(x_i,y_i)\bigr].
$$

循环单调性给出 $\varphi(x_0)=0$。对 $(x,y)\in\Gamma$，将到达 $x$ 的链经 $(x,y)$ 接回 $x_0$，得 $\varphi(x)\ge c(x,y)-c(x_0,y)>-\infty$。接至任意 $z$ 则得 $\varphi(z)\le\varphi(x)+c(z,y)-c(x,y)$，从而 $\varphi^c(y)=c(x,y)-\varphi(x)$。又因 $\varphi$ 是一族 $c(\cdot,y_i)$ 加常数的下确界，故为 $c$-凹函数。两势均上半连续，正部分分别受 $a,b$ 加常数控制（固定对端支集点即可），而其和在 $\Gamma$ 上等于非负的 $c$，故负部分也可积。积分即得强对偶及取等势对。

下证 (2) 中当 $c=d$ 时 $c$-凹函数与 $1$-Lipschitz 函数的等价性。一方面，设 $f$ 满足 $\|f\|_{\mathrm{Lip}}\le 1$，则对一切 $x,y$ 有 $f(x)-f(y)\le d(x,y)$，即 $f(x)+(-f(y))\le d(x,y)$，故 $(f,-f)\in\Phi_d$，因而 $W_1(\mu,\nu)\ge \sup_{\|f\|_{\mathrm{Lip}}\le 1}\bigl(\int f\,\mathrm{d}\mu - \int f\,\mathrm{d}\nu\bigr)$。另一方面，任取 $d$-凹函数 $\varphi = \psi^d$（不恒为 $\pm\infty$）。对任意 $x,x'\in\mathcal{X}$ 及 $y\in\mathcal{X}$，由三角不等式 $d(x,y) \le d(x,x') + d(x',y)$ 得

$$
\begin{aligned}
\varphi(x) &= \inf_y \{d(x,y) - \psi(y)\} \\
  &\le d(x,x') + \inf_y \{d(x',y) - \psi(y)\} = d(x,x') + \varphi(x'),
\end{aligned}
$$

交换 $x,x'$ 即知 $|\varphi(x)-\varphi(x')|\le d(x,x')$，故 $\varphi$ 为 $1$-Lipschitz 函数。进而计算其 $d$-变换：对任意 $y$，取 $x=y$ 得 $\varphi^d(y)\le d(y,y)-\varphi(y)=-\varphi(y)$；又因 $\varphi(x)-\varphi(y)\le d(x,y)$ 对一切 $x$ 成立，有 $d(x,y)-\varphi(x)\ge -\varphi(y)$，取下确界即得 $\varphi^d(y)\ge -\varphi(y)$。于是对一切 $d$-凹函数必恒有 $\varphi^d = -\varphi$。将其代入强对偶式 (16.3)，立刻得到 (16.4)。 $\blacksquare$

当底层空间为一维实轴 ${\mathbb{R}}$ 时，实数的全序结构将 $c$-循环单调性直接转化为非减顺序配对，使任意阶最优传输均具显式闭式解。

> [!IMPORTANT] 定理 16.4（一维单调重排最优性与 $W_p$ 闭式公式）
> 设 $\mu,\nu\in\mathcal{P}({\mathbb{R}})$，记其累积分布函数为 $F_\mu(x)\coloneqq\mu((-\infty,x])$、$F_\nu(y)\coloneqq\nu((-\infty,y])$，左连续广义逆（分位数函数）为 $F_\mu^{-1}(u)\coloneqq\inf\{x\in{\mathbb{R}} : F_\mu(x)\ge u\}$（$u\in(0,1)$）。设代价函数为 $c(x,y)=h(x-y)$，其中 $h:{\mathbb{R}}\to[0,+\infty)$ 为严格凸偶函数（特别地 $h(z)=|z|^p,\,p>1$）。则：
>
> 1. 由均匀随机变量 $U\sim\mathrm{Unif}(0,1)$ 构造的**同单调耦合** $\pi_{\mathrm{mon}} \coloneqq \bigl(F_\mu^{-1}, F_\nu^{-1}\bigr)_\#\mathrm{Unif}(0,1)$ 是 (16.1) 的最优耦合；只要存在有限代价耦合使得 $\mathrm{OT}_c(\mu,\nu)<\infty$，该最优耦合还是唯一的；
> 2. 对一切 $p\ge 1$ 与具有有限 $p$ 阶矩的测度 $\mu,\nu\in\mathcal{P}_p({\mathbb{R}})$，一维 $p$-Wasserstein 距离有闭式表达
>
> $$
> W_p(\mu,\nu)
>     = \left(\int_0^1 \bigl|F_\mu^{-1}(u) - F_\nu^{-1}(u)\bigr|^p\,\mathrm{d} u\right)^{1/p}, \tag{16.5}
> $$
>
>   且当 $p=1$ 时亦等价于 $W_1(\mu,\nu) = \int_{-\infty}^{+\infty} |F_\mu(x)-F_\nu(x)|\,\mathrm{d} x$；
> 3. 当 $\mu$ 无原子且存在有限代价耦合时，$T(x) \coloneqq F_\nu^{-1}(F_\mu(x))$ 为几乎处处唯一的 Monge 最优映射，且在 $0<F_\mu(x)<1$ 的满测度集合上非减（其余点可任意补定义）。

**证明.** 先证严格凸函数的次模性（去交叉引理）：设 $x_1<x_2$ 且 $y_1<y_2$，记 $a=x_1-y_2,\,b=x_2-y_1$，及 $a'=x_1-y_1,\,b'=x_2-y_2$。显然 $a < a', b' < b$ 且 $a'+b'=a+b$，故存在 $\theta\in(0,1)$ 使 $a'=(1-\theta)a+\theta b$ 与 $b'=\theta a+(1-\theta)b$。由 $h$ 的严格凸性，

$$
\begin{aligned}
h(x_1-y_1) + h(x_2-y_2) &= h(a') + h(b') \\
  &< (1-\theta)h(a) + \theta h(b) + \theta h(a) + (1-\theta)h(b) \\
  &= h(x_1-y_2) + h(x_2-y_1).
\end{aligned}
$$

因此任何 $c$-循环单调集 $\Gamma\subseteq{\mathbb{R}}^2$ 均不能包含满足 $x_1<x_2$ 且 $y_1>y_2$ 的严格交叉点对 $(x_1,y_1),(x_2,y_2)$（否则取 $m=2$ 即违背 (16.2)）。

若不存在有限代价耦合，即 $\mathrm{OT}_c(\mu,\nu)=+\infty$，则一切耦合代价皆为 $+\infty$，$\pi_{\mathrm{mon}}$ 平凡最优。下设 $\mathrm{OT}_c(\mu,\nu)<\infty$ 并任取最优耦合 $\pi^*\in\Pi(\mu,\nu)$。反设其支集 $\Gamma=\operatorname{supp}(\pi^*)$ 含有满足 $x_1<x_2$ 且 $y_1>y_2$ 的交叉点对 $(x_1,y_1),(x_2,y_2)$。由严格凸函数 $h$ 在 ${\mathbb{R}}$ 上的连续性与上述次模不等式，存在有界开邻域 $U_1\times V_1\ni(x_1,y_1)$ 与 $U_2\times V_2\ni(x_2,y_2)$（满足 $U_1<U_2$ 且 $V_1>V_2$）以及常数 $\delta>0$，使得其上恒有 $h(u_1-v_1)+h(u_2-v_2)-h(u_1-v_2)-h(u_2-v_1)\ge\delta$。因两块皆与支集相交，限制测度 $\pi_k\coloneqq\pi^*|_{U_k\times V_k}$ 具有正质量 $m_k>0$（$k=1,2$）；记其边缘为 $\mu_k,\nu_k$，取 $0<\varepsilon\le\min(m_1,m_2)$ 并构造扰动 $\Delta\pi\coloneqq -\frac{\varepsilon}{m_1}\pi_1 - \frac{\varepsilon}{m_2}\pi_2 + \frac{\varepsilon}{m_1 m_2}(\mu_1\otimes\nu_2 + \mu_2\otimes\nu_1)$。直接核验可知 $\pi^*+\Delta\pi\in\Pi(\mu,\nu)$，且有限总代价严格下降至少 $\varepsilon\delta>0$，与 $\pi^*$ 最优矛盾。由此 $\Gamma=\operatorname{supp}(\pi^*)$ 必单调无交叉。对任意 $(x,y)\in{\mathbb{R}}^2$，考虑两区域 $A_1\coloneqq(-\infty,x]\times(y,+\infty)$ 与 $A_2\coloneqq(x,+\infty)\times(-\infty,y]$。若 $\Gamma$ 同时与 $A_1,A_2$ 相交，则可分别取点 $(x_1,y_1)\in\Gamma\cap A_1$ 与 $(x_2,y_2)\in\Gamma\cap A_2$，满足 $x_1\le x < x_2$ 与 $y_1 > y \ge y_2$，与无交叉性矛盾。故 $\pi^*(A_1)=0$ 或 $\pi^*(A_2)=0$。而由边缘条件 $\pi^*((-\infty,x]\times(-\infty,y]) = F_\mu(x)-\pi^*(A_1) = F_\nu(y)-\pi^*(A_2)$，两式中至少一个减项为 $0$ 且 $\pi^*(A_1),\pi^*(A_2)\ge 0$，故必精确成立 Fréchet–Hoeffding 上界 $F_{\pi^*}(x,y) = \min\{F_\mu(x),\, F_\nu(y)\}$。
另一方面，对同单调耦合 $\pi_{\mathrm{mon}}$，由广义逆性质 $F_\mu^{-1}(u)\le x \iff u\le F_\mu(x)$，直接算得 $\mathbb{P}(F_\mu^{-1}(U)\le x,\ F_\nu^{-1}(U)\le y) = \mathbb{P}(U\le \min\{F_\mu(x),F_\nu(y)\}) = \min\{F_\mu(x),F_\nu(y)\}$。二维联合分布函数唯一确定 Borel 测度，故任意有限代价最优耦合均满足 $\pi^* = \pi_{\mathrm{mon}}$，同时确立了最优性与唯一性。这就证明了 (1) 与 $p>1$ 时的 (16.5)。对 $p=1$ 情形（$\mu,\nu\in\mathcal{P}_1({\mathbb{R}})$），利用 $|x-y|=\int_{\mathbb{R}}|\mathbf{1}_{\{x\le t\}}-\mathbf{1}_{\{y\le t\}}|\,\mathrm{d} t$ 与 Tonelli 定理，任意耦合 $(X,Y)\sim\pi\in\Pi(\mu,\nu)$ 满足 $\mathbb{E}_\pi|X-Y|=\int_{\mathbb{R}}\mathbb{E}_\pi|\mathbf{1}_{\{X\le t\}}-\mathbf{1}_{\{Y\le t\}}|\,\mathrm{d} t \ge \int_{\mathbb{R}} |F_\mu(t)-F_\nu(t)|\,\mathrm{d} t$；而对 $\pi_{\mathrm{mon}}$，事件 $\{F_\mu^{-1}(U)\le t\}=\{U\le F_\mu(t)\}$ 与 $\{F_\nu^{-1}(U)\le t\}=\{U\le F_\nu(t)\}$ 相互嵌套使不等号处处取等，立得 $W_1(\mu,\nu)=\int_{\mathbb{R}}|F_\mu(t)-F_\nu(t)|\,\mathrm{d} t=\mathbb{E}_{\pi_{\mathrm{mon}}}|X-Y|=\int_0^1|F_\mu^{-1}(u)-F_\nu^{-1}(u)|\,\mathrm{d} u$。当 $\mu$ 无原子时，$F_\mu(X)\sim\mathrm{Unif}(0,1)$，于是 $(X, F_\nu^{-1}(F_\mu(X)))$ 的分布恰为 $\pi_{\mathrm{mon}}$；在存在有限代价耦合时由 $\pi_{\mathrm{mon}}$ 的唯一性立得 (3)。 $\blacksquare$

一维中的非减函数几乎处处等于某个凸函数的导数。推广至高维欧氏空间 ${\mathbb{R}}^d$，Brenier 定理指出：只要源测度对 Lebesgue 测度绝对连续，二次成本下的最优耦合即退化为一个几乎处处唯一的 Monge 映射，而且它恰是某个凸函数的梯度。

> [!IMPORTANT] 定理 16.5（Brenier 定理）
> 设 $\mu,\nu\in\mathcal{P}_2({\mathbb{R}}^d)$（即 $\int \|x\|_2^2\,\mathrm{d}\mu < \infty,\,\int \|y\|_2^2\,\mathrm{d}\nu < \infty$），取二次代价 $c(x,y)=\frac{1}{2}\|x-y\|_2^2$。若 $\mu$ 对 $d$ 维 Lebesgue 测度绝对连续，则：
>
> 1. Kantorovich 问题存在唯一的最优耦合 $\pi^*$，且其由唯一（$\mu$-a.e.）的最优 Monge 映射 $T:{\mathbb{R}}^d\to{\mathbb{R}}^d$ 诱导：$\pi^*=(\mathrm{id},T)_\#\mu$；
> 2. 存在下半连续真凸函数 $\phi:{\mathbb{R}}^d\to{\mathbb{R}}\cup\{+\infty\}$ 使 $T = \nabla\phi$（$\mu$-a.e.），且反之若某凸函数 $\phi$ 满足 $(\nabla\phi)_\#\mu=\nu$，则 $\nabla\phi$ 必为唯一最优传输映射；
> 3. 若 $\nu$ 亦绝对连续，则反向最优映射恰为 Legendre 共轭函数 $\phi^*$ 的梯度，即 $T^{-1} = \nabla\phi^*$（$\nu$-a.e.）。

**证明.** 展开 $\frac{1}{2}\|x-y\|_2^2 = \frac{1}{2}\|x\|_2^2 + \frac{1}{2}\|y\|_2^2 - \langle x,y\rangle$。前两项积分仅依赖边缘测度，故极小化 $\int \frac{1}{2}\|x-y\|_2^2\,\mathrm{d}\pi$ 等价于极大化 $\int \langle x,y\rangle\,\mathrm{d}\pi$。对 Kantorovich 对偶势对 $(\varphi,\psi)$ 作换元 $\phi(x)\coloneqq\frac{1}{2}\|x\|_2^2-\varphi(x)$ 与 $\tilde\psi(y)\coloneqq\frac{1}{2}\|y\|_2^2-\psi(y)$，容许条件 $\varphi(x)+\psi(y)\le \frac{1}{2}\|x-y\|_2^2$ 恰好化为 Fenchel–Young 不等式 $\phi(x) + \tilde\psi(y) \ge \langle x, y\rangle$（$\forall x,y\in{\mathbb{R}}^d$）。于是取 $c$-凹化对应 Legendre 共轭 $\tilde\psi = \phi^*$（其中 $\phi^*(y)\coloneqq\sup_x\{\langle x,y\rangle - \phi(x)\}$ 为下半连续凸函数），而 $\phi = \phi^{**}$ 为闭真凸函数。由定理 16.3 的互补松弛，对任意最优耦合 $\pi^*$ 及 $\pi^*$-a.e. $(x,y)\in\operatorname{supp}(\pi^*)$ 必有 $\phi(x) + \phi^*(y) = \langle x, y\rangle \iff y \in \partial\phi(x)$。
由 Rademacher 定理，凸函数 $\phi$ 在其有效域内几乎处处（关于 Lebesgue 测度）可微，即次微分 $\partial\phi(x)=\{\nabla\phi(x)\}$ 为单点集。因为 $\mu$ 关于 Lebesgue 测度绝对连续，$\mu$ 赋予不可微点集零测度，故对 $\pi^*$-a.e. $(x,y)$ 恒有 $y=\nabla\phi(x)$。这表明任何最优耦合必满足 $\pi^*=(\mathrm{id},\nabla\phi)_\#\mu$，同时证明了最优映射的存在性与唯一性（若有两个最优耦合 $\pi_1,\pi_2$，则其凸组合 $\frac{1}{2}(\pi_1+\pi_2)$ 亦最优从而仍集中在单值图像上，迫使 $\pi_1=\pi_2$）。

反之，若 $\phi$ 为凸函数且 $(\nabla\phi)_\#\mu=\nu$，则对任意耦合 $\pi\in\Pi(\mu,\nu)$，利用 Fenchel–Young 不等式积分得

$$
\begin{aligned}
\int \langle x,y\rangle\,\mathrm{d}\pi
  &\le \int \phi(x)\,\mathrm{d}\mu + \int \phi^*(y)\,\mathrm{d}\nu \\
  &= \int \bigl(\phi(x)+\phi^*(\nabla\phi(x))\bigr)\,\mathrm{d}\mu
   = \int \langle x,\nabla\phi(x)\rangle\,\mathrm{d}\mu,
\end{aligned}
$$

完备性可由粘合再得。对 Cauchy 列取相邻距离至多 $2^{-k}$ 的子列，依次按相邻最优耦合的条件分布构造 $X_k$，则 $\sum_k\|X_{k+1}-X_k\|_{L^p}<\infty$。其 $L^p$ 极限的分布就是整列的 $W_p$ 极限。截断并在有理网格上量化、再用有理权重逼近，即得可数稠密集。$W_p$ 收敛通过最优耦合给出弱收敛，并由到 $\delta_0$ 的距离给出矩收敛。反之，弱收敛可用 Skorokhod 表示实现为几乎处处收敛，矩收敛再由 Scheffé 引理给出 $p$ 次幂范数的一致可积性，故在此耦合下有 $L^p$ 收敛。
故 $(\mathrm{id},\nabla\phi)_\#\mu$ 必为最优耦合。最后，若 $\nu$ 亦绝对连续，由对偶对称性 $x\in\partial\phi^*(y)=\{\nabla\phi^*(y)\}$（$\nu$-a.e.），立得 $T^{-1}=\nabla\phi^*$。 $\blacksquare$

#### 例 16.6（多元高斯分布间的 Brenier 映射与 Bures–Wasserstein 距离）

设 $\mu=\mathcal{N}(m_0,\Sigma_0)$ 与 $\nu=\mathcal{N}(m_1,\Sigma_1)$ 为 ${\mathbb{R}}^d$ 上非退化高斯分布（$\Sigma_0,\Sigma_1\succ 0$）。定义对称正定矩阵

$$
A \coloneqq \Sigma_0^{-1/2}\bigl(\Sigma_0^{1/2}\Sigma_1\Sigma_0^{1/2}\bigr)^{1/2}\Sigma_0^{-1/2} \succ 0,
$$

并构造仿射映射 $T(x) \coloneqq m_1 + A(x-m_0)$。一方面，$T(x) = \nabla\bigl(\frac{1}{2}(x-m_0)^T A(x-m_0) + m_1^T x\bigr)$ 是严格凸二次函数的梯度；另一方面，直接验证推前协方差：

$$
A\Sigma_0 A
  = \Sigma_0^{-1/2}\bigl(\Sigma_0^{1/2}\Sigma_1\Sigma_0^{1/2}\bigr)\Sigma_0^{-1/2}
  = \Sigma_1,
$$

故 $T_\#\mu = \nu$。由定理 16.5(2) 的充分性立知 $T$ 为唯一最优传输映射。计算 $\mathbb{E}_{X\sim\mu}\|X-T(X)\|_2^2$ 得著名的 **Bures–Wasserstein 闭式距离**：

$$
W_2^2(\mu,\nu)
  = \|m_0 - m_1\|_2^2 + \operatorname{Tr}\Bigl(\Sigma_0 + \Sigma_1 - 2\bigl(\Sigma_0^{1/2}\Sigma_1\Sigma_0^{1/2}\bigr)^{1/2}\Bigr). \tag{16.6}
$$

当 $d=1$ 时，$W_2^2(\mathcal{N}(m_0,\sigma_0^2),\mathcal{N}(m_1,\sigma_1^2))=(m_0-m_1)^2+(\sigma_0-\sigma_1)^2$，恰好是均值-标准差平面上的欧氏距离平方。

## 16.2 Wasserstein 几何、位移插值与 Otto 演算

当把底层几何度量 $d$ 提升到概率测度空间时，最优传输赋予 $\mathcal{P}_p({\mathbb{R}}^d)$ 自然的度量与形式黎曼流形结构。

> [!NOTE] 定义 16.7（Wasserstein 度量空间与 McCann 位移插值）
> 对 $p\in[1,\infty)$，定义具有有限 $p$ 阶矩的概率测度空间 $\mathcal{P}_p({\mathbb{R}}^d)\coloneqq\{\mu\in\mathcal{P}({\mathbb{R}}^d) : \int \|x\|_2^p\,\mathrm{d}\mu(x) < \infty\}$，其上的 **$p$-Wasserstein 距离**定义为
>
> $$
> W_p(\mu,\nu) \coloneqq \left(\inf_{\pi\in\Pi(\mu,\nu)} \int_{{\mathbb{R}}^d\times{\mathbb{R}}^d} \|x-y\|_2^p\,\mathrm{d}\pi(x,y)\right)^{1/p}.
> $$
>
> 对 $\mu_0,\mu_1\in\mathcal{P}_2({\mathbb{R}}^d)$ 及最优耦合 $\pi^*\in\Pi(\mu_0,\mu_1)$，定义投影映射 $e_t(x,y)\coloneqq(1-t)x + ty$（$t\in[0,1]$），则曲线
>
> $$
> \mu_t \coloneqq (e_t)_\#\pi^* \qquad (t\in[0,1]) \tag{16.7}
> $$
>
> 称为 $\mu_0$ 与 $\mu_1$ 之间的 **McCann 位移插值**。当 $\pi^*=(\mathrm{id},T)_\#\mu_0$ 由 Brenier 映射给出时，简写为 $\mu_t = \bigl((1-t)\mathrm{id} + t T\bigr)_\#\mu_0$（与卷五第 7 章黎曼流形上的 Brenier–McCann 位移插值 $F_t(x)=\exp_x(-t\nabla\varphi(x))$ 在欧氏空间精确重合：本节定理 16.5 中的凸势 $\phi$ 与卷五的 $(d^2/2)$-凹势 $\varphi$ 满足 $\phi(x)=\frac{1}{2}\|x\|_2^2-\varphi(x)$，从而 $\nabla\phi(x)=x-\nabla\varphi(x)$ 且 $(1-t)x+t\nabla\phi(x)=x-t\nabla\varphi(x)$）。

> [!IMPORTANT] 命题 16.8（$W_p$ 的度量性与位移插值的常速测地线性质）
> 1. $W_p$ 在 $\mathcal{P}_p({\mathbb{R}}^d)$ 上定义了一个完备可分度量，且 $W_p(\mu_k,\mu)\to 0$ 等价于弱收敛 $\mu_k\rightharpoonup\mu$ 加 $p$ 阶矩收敛 $\int\|x\|_2^p\,\mathrm{d}\mu_k\to\int\|x\|_2^p\,\mathrm{d}\mu$。
> 2. 对任意 $\mu_0,\mu_1\in\mathcal{P}_2({\mathbb{R}}^d)$，McCann 位移插值 (16.7) 是 $(\mathcal{P}_2({\mathbb{R}}^d),W_2)$ 中的**常速极小测地线**（即卷五第 7 章度量测度空间上 $W_2$-测地线与 $\mathrm{CD}(K,\infty)$ 位移凸性框架的欧氏原型）：对一切 $0\le s \le t \le 1$，
>
> $$
> W_2(\mu_s, \mu_t) = (t - s)\,W_2(\mu_0, \mu_1). \tag{16.8}
> $$

**证明.** (1) 非负性与对称性显然；若 $W_p(\mu,\nu)=0$，最优耦合 $\pi^*$ 满足 $\int\|x-y\|_2^p\,\mathrm{d}\pi^*=0$，故 $\pi^*$ 集中在对角线 $\{x=y\}$ 上，从而对任一有界连续函数 $f$ 有 $\int f\,\mathrm{d}\mu=\int f(x)\,\mathrm{d}\pi^*=\int f(y)\,\mathrm{d}\pi^*=\int f\,\mathrm{d}\nu$，得 $\mu=\nu$。对三角不等式，设 $\pi_{12}\in\Pi(\mu_1,\mu_2)$ 与 $\pi_{23}\in\Pi(\mu_2,\mu_3)$ 分别为最优耦合；由测度分解（粘合引理），存在三元联合分布 $(X_1,X_2,X_3)$ 使 $(X_1,X_2)\sim\pi_{12}$ 且 $(X_2,X_3)\sim\pi_{23}$。于是 $(X_1,X_3)$ 的联合分布 $\pi_{13}\in\Pi(\mu_1,\mu_3)$，利用 Minkowski 不等式即得

$$
\begin{aligned}
W_p(\mu_1,\mu_3)
  &\le \bigl(\mathbb{E}\|X_1-X_3\|_2^p\bigr)^{1/p} \\
  &\le \bigl(\mathbb{E}\|X_1-X_2\|_2^p\bigr)^{1/p} + \bigl(\mathbb{E}\|X_2-X_3\|_2^p\bigr)^{1/p}
   = W_p(\mu_1,\mu_2) + W_p(\mu_2,\mu_3).
\end{aligned}
$$

(2) 令 $(X_0,X_1)\sim\pi^*$ 为 $\mu_0,\mu_1$ 的最优耦合，定义 $X_t \coloneqq (1-t)X_0 + t X_1$，则 $\operatorname{Law}(X_t)=\mu_t$。对任意 $0\le s\le t\le 1$，随机对 $(X_s,X_t)$ 给出 $\Pi(\mu_s,\mu_t)$ 的可行耦合，故 $W_2(\mu_s,\mu_t) \le (\mathbb{E}\|X_t-X_s\|_2^2)^{1/2} = (t-s)(\mathbb{E}\|X_1-X_0\|_2^2)^{1/2} = (t-s)W_2(\mu_0,\mu_1)$。反之，若对某对 $0\le s\le t\le 1$ 严格小于成立，则应用三角不等式得

$$
\begin{aligned}
W_2(\mu_0,\mu_1)
  &\le W_2(\mu_0,\mu_s) + W_2(\mu_s,\mu_t) + W_2(\mu_t,\mu_1) \\
  &< \bigl(s + (t-s) + (1-t)\bigr)W_2(\mu_0,\mu_1)
   = W_2(\mu_0,\mu_1),
\end{aligned}
$$

产生矛盾。故 (16.8) 处处取等。 $\blacksquare$

在流体力学视角下，把概率密度 $\rho_t$ 视作随速度场 $v_t(x)$ 漂移的流体质量分布，质量守恒恰好由**连续性方程**刻画。下面的 Benamou–Brenier 定理把静态的 Kantorovich 距离与流体总动能的极小化严格等同起来。

> [!IMPORTANT] 定理 16.9（Benamou–Brenier 动态最优传输公式）
> 对任意 $\mu_0,\mu_1\in\mathcal{P}_2({\mathbb{R}}^d)$，二次 Wasserstein 距离的平方等于连接端点分布的最小流体作用量（时间积分动能）：
>
> $$
> W_2^2(\mu_0,\mu_1)
>   = \inf_{\substack{\partial_t\rho_t+\operatorname{div}(\rho_t v_t)=0 \\ \rho_0=\mu_0,\ \rho_1=\mu_1}}
>     \int_0^1\!\int_{{\mathbb{R}}^d} \|v_t(x)\|_2^2\,\mathrm{d}\rho_t(x)\,\mathrm{d} t, \tag{16.9}
> $$
>
> 其中 $\rho_t$ 取弱连续的概率测度曲线，$v$ 为 Borel 速度场，连续性方程在弱（分布）意义下理解，即对一切光滑紧支检验函数 $\zeta\in C_c^\infty({\mathbb{R}}^d)$ 有 $\frac{\mathrm{d}}{\mathrm{d} t}\int\zeta\,\mathrm{d}\rho_t = \int \langle\nabla\zeta, v_t\rangle\,\mathrm{d}\rho_t$。进一步，引入动量变量 $m_t \coloneqq \rho_t v_t$，则约束变为线性方程 $\partial_t\rho_t + \operatorname{div} m_t = 0$，有密度时目标函数 $\int_0^1\int \frac{\|m_t\|_2^2}{\rho_t}\,\mathrm{d} x\,\mathrm{d} t$ 关于 $(\rho_t,m_t)$ 联合凸。一般情形将被积式写成关于共同支配测度的密度，约定 $(\rho,m)=(0,0)$ 处值为零，$\rho=0,m\ne0$ 处值为 $+\infty$。

**证明.** 我们分两步证明核心下界与上界取等（在光滑速度场与 $\mu_0$ 绝对连续的情形）。

**第一步（下界）**：设光滑且空间全局 Lipschitz 的速度场 $v_t(x)$ 与密度路径 $\rho_t$ 满足 $\partial_t\rho_t + \operatorname{div}(\rho_t v_t)=0$ 及端点条件 $\rho_0=\mu_0,\,\rho_1=\mu_1$。考虑特征常微分方程 $\frac{\mathrm{d}}{\mathrm{d} t}\psi_t(x) = v_t(\psi_t(x))$（$\psi_0(x)=x$）。由质量守恒（Liouville 推前公式），任意检验函数 $\zeta\in C_c^\infty({\mathbb{R}}^d)$ 沿 $(\psi_t)_\#\mu_0$ 满足 $\frac{\mathrm{d}}{\mathrm{d} t}\int \zeta(\psi_t(x))\,\mathrm{d}\mu_0 = \int \langle\nabla\zeta(\psi_t(x)), v_t(\psi_t(x))\rangle\,\mathrm{d}\mu_0$，故 $(\psi_t)_\#\mu_0 = \rho_t$，特别地 $(\psi_1)_\#\mu_0 = \mu_1$，从而耦合 $(\mathrm{id}, \psi_1)_\#\mu_0\in\Pi(\mu_0,\mu_1)$ 可行。对每条粒子轨道应用 Cauchy–Schwarz 不等式得 $\|\psi_1(x)-x\|_2^2 = \|\int_0^1 v_t(\psi_t(x))\,\mathrm{d} t\|_2^2 \le \int_0^1 \|v_t(\psi_t(x))\|_2^2\,\mathrm{d} t$；两端关于 $\mu_0$ 积分并利用 Fubini 定理与换元 $(\psi_t)_\#\mu_0=\rho_t$，即得

$$
W_2^2(\mu_0,\mu_1)
  \le \int_{{\mathbb{R}}^d} \|\psi_1(x) - x\|_2^2\,\mathrm{d}\mu_0(x)
  \le \int_0^1 \int_{{\mathbb{R}}^d} \|v_t(y)\|_2^2\,\mathrm{d}\rho_t(y)\,\mathrm{d} t.
$$

**第二步（沿位移插值取等）**：设 $T=\nabla\phi$ 为定理 16.5 给出的 Brenier 映射。令直线流映射 $T_t(x)\coloneqq(1-t)x + t T(x)$（因 $\phi$ 凸，$T_t$ 是严格凸函数 $\frac{1-t}{2}\|x\|_2^2 + t\phi(x)$ 的梯度，对 $t\in(0,1)$ 几乎处处单射），令 $\rho_t \coloneqq (T_t)_\#\mu_0$ 为 McCann 位移插值，并在 $y=T_t(x)$ 处定义 Euler 速度场 $v_t(y) \coloneqq T(x) - x = T(T_t^{-1}(y)) - T_t^{-1}(y)$。每个粒子匀速沿直线运动 $\frac{\mathrm{d}}{\mathrm{d} t}T_t(x) = v_t(T_t(x))$，满足弱连续性方程，且作用量精确等于 $\int_0^1\int \|v_t(y)\|_2^2\,\mathrm{d}\rho_t(y)\,\mathrm{d} t = \int \|T(x)-x\|_2^2\,\mathrm{d}\mu_0(x) = W_2^2(\mu_0,\mu_1)$。最后，透视函数 $(\rho,m)\mapsto \frac{\|m\|_2^2}{\rho} = \sup_{a+\frac{1}{4}\|b\|_2^2\le 0}(a\rho + \langle b,m\rangle)$（$\rho>0$）是一族仿射函数的逐点上确界，故关于 $(\rho,m)$ 联合凸。
一般情形的下界可用连续性方程的叠加原理。对有限作用量的可行对，存在随机绝对连续轨道 $Z_t$，其边缘为 $\rho_t$ 且几乎处处满足 $\dot Z_t=v_t(Z_t)$，故第一步仍适用。反过来，取任一最优耦合 $(X,Y)$，令 $Z_t=(1-t)X+tY$，$v_t(z)=\mathbb{E}[Y-X\mid Z_t=z]$。对 $\mathbb{E}[\zeta(Z_t)]$ 求导即得弱连续性方程，条件 Jensen 不等式给出作用量至多为 $\mathbb{E}\|Y-X\|_2^2$，故必取等。 $\blacksquare$

Benamou–Brenier 公式揭示了一个深刻的形式黎曼几何结构（称为**Otto 演算**）：在密度流形 $\mathcal{P}_2({\mathbb{R}}^d)$ 的一点 $\rho$ 处，可由有限动能速度场产生的无穷小密度变分 $\dot\rho$都对应椭圆方程 $\dot\rho = -\operatorname{div}(\rho\nabla\psi)$ 唯一确定的梯度速度场 $\nabla\psi$（因任何无散速度场 $w$ 满足 $\operatorname{div}(\rho w)=0$ 都不改变 $\dot\rho$ 却徒增动能 $\int\|\nabla\psi+w\|_2^2\mathrm{d}\rho$）。从而切空间自然等同于梯度场闭包，内积即动能双线性型。

> [!NOTE] 定义 16.10（Otto 黎曼度规与 Wasserstein 梯度流）
> 在光滑正密度子流形 $\mathcal{P}_2^\infty({\mathbb{R}}^d)$ 的每一点 $\rho$ 处，对两个切向量 $\dot\rho_k = -\operatorname{div}(\rho\nabla\psi_k)$（$k=1,2$），定义 **Otto 黎曼度规** $g_\rho(\dot\rho_1, \dot\rho_2) \coloneqq \int_{{\mathbb{R}}^d} \langle\nabla\psi_1(x), \nabla\psi_2(x)\rangle\,\rho(x)\,\mathrm{d} x$。给定光滑能量泛函 $\mathcal{F}:\mathcal{P}_2^\infty({\mathbb{R}}^d)\to{\mathbb{R}}$，记其欧氏第一变分为 $\frac{\delta\mathcal{F}}{\delta\rho}$。由分部积分 $\int \frac{\delta\mathcal{F}}{\delta\rho}\dot\rho\,\mathrm{d} x = -\int \frac{\delta\mathcal{F}}{\delta\rho}\operatorname{div}(\rho\nabla\psi)\,\mathrm{d} x = \int \langle\nabla\frac{\delta\mathcal{F}}{\delta\rho}, \nabla\psi\rangle\rho\,\mathrm{d} x$，故 $\mathcal{F}$ 的 **Wasserstein 梯度**为 $\nabla_{W_2}\mathcal{F}(\rho) = -\operatorname{div}\bigl(\rho\nabla\frac{\delta\mathcal{F}}{\delta\rho}\bigr)$，其**Wasserstein 梯度流**方程为
>
> $$
> \partial_t \rho_t = -\nabla_{W_2}\mathcal{F}(\rho_t) = \operatorname{div}\left(\rho_t\nabla\frac{\delta\mathcal{F}}{\delta\rho}(\rho_t)\right). \tag{16.10}
> $$

> [!IMPORTANT] 命题 16.11（Fokker–Planck 方程与相对熵耗散）
> 设目标分布 $\pi(x) \propto e^{-V(x)}$（$V\in C^2({\mathbb{R}}^d)$），取自由能泛函为相对熵 $\mathcal{F}(\rho) \coloneqq \mathrm{KL}(\rho\|\pi) = \int \rho(x)\ln\frac{\rho(x)}{\pi(x)}\,\mathrm{d} x$。则：
>
> 1. $\mathcal{F}$ 的 Wasserstein 梯度流 (16.10) 恰为过阻尼 Langevin 扩散 $\mathrm{d} X_t = -\nabla V(X_t)\,\mathrm{d} t + \sqrt{2}\,\mathrm{d} W_t$ 的 Fokker–Planck 方程 $\partial_t \rho_t = \operatorname{div}(\rho_t\nabla V) + \Delta\rho_t$（参见卷七第 3 章定理 21.13 的 Kolmogorov 前向方程）；
> 2. 沿该梯度流，相对熵的瞬时耗散率精确等于相对 Fisher 信息：
>
> $$
> \frac{\mathrm{d}}{\mathrm{d} t}\mathrm{KL}(\rho_t\|\pi)
>     = -\int_{{\mathbb{R}}^d} \left\|\nabla\ln\frac{\rho_t(x)}{\pi(x)}\right\|_2^2 \rho_t(x)\,\mathrm{d} x \le 0. \tag{16.11}
> $$

**证明.** (1) 计算 $\mathrm{KL}(\rho\|\pi)$ 的第一变分 $\frac{\delta\mathcal{F}}{\delta\rho}(\rho) = \ln\frac{\rho}{\pi} + 1 = \ln\rho + V + \text{const}$，求空间梯度得 $\nabla\frac{\delta\mathcal{F}}{\delta\rho} = \frac{\nabla\rho}{\rho} + \nabla V$，代入 (16.10) 即得 $\partial_t \rho_t = \operatorname{div}\bigl(\rho_t(\frac{\nabla\rho_t}{\rho_t} + \nabla V)\bigr) = \Delta\rho_t + \operatorname{div}(\rho_t\nabla V)$，与卷七第 3 章（定理 21.13）给出的过阻尼 Langevin 扩散 Fokker–Planck 方程完全一致。

(2) 由 (1) 知 $\partial_t\rho_t = \operatorname{div}\bigl(\rho_t\nabla\ln(\rho_t/\pi)\bigr)$，与第 15 章式 (15.7) 一致（仅势函数记号由 $U$ 换为 $V$）。直接调用第 15 章定理 15.10 证明中的 de Bruijn 耗散恒等式即得 (16.11)；从 Otto 度规视角看，该式恰表为梯度流能量耗散律 $\frac{\mathrm{d}}{\mathrm{d} t}\mathcal{F}(\rho_t) = -g_{\rho_t}\bigl(\nabla_{W_2}\mathcal{F}(\rho_t),\,\nabla_{W_2}\mathcal{F}(\rho_t)\bigr)$。 $\blacksquare$

若进一步假设势函数 $V$ 为 $\alpha$-强凸（$\nabla^2 V\succeq \alpha I$），则 $\mathrm{KL}(\cdot\|\pi)$ 沿 Wasserstein 测地线也是 $\alpha$-位移凸的，结合对数 Sobolev 不等式 $\int\|\nabla\ln(\rho/\pi)\|_2^2\mathrm{d}\rho \ge 2\alpha\mathrm{KL}(\rho\|\pi)$ 立得指数收敛 $\mathrm{KL}(\rho_t\|\pi)\le e^{-2\alpha t}\mathrm{KL}(\rho_0\|\pi)$——这正是第 15 章 Langevin 采样几何分析与第 17 章平均场神经网络训练的共同引擎。

#### 例 16.12（位移插值与线性混合的几何反差）

考察 ${\mathbb{R}}^2$ 上两个各向同性高斯分布 $\mu_0=\mathcal{N}((-2,0)^T, \sigma^2 I_2)$ 与 $\mu_1=\mathcal{N}((2,0)^T, \sigma^2 I_2)$（取 $\sigma=0.3$）。欧氏线性插值 $\nu_t = (1-t)\mu_0 + t\mu_1$ 在中点 $t=1/2$ 处仍是双峰分布，均值为 $0$ 而第一坐标方差高达 $4+\sigma^2=4.09$；相反，由例 16.6 知最优映射为纯平移 $T(x)=x+(4,0)^T$，故 McCann 位移插值 $\mu_t = \mathcal{N}((4t-2,0)^T,\sigma^2 I_2)$ 在 $t=1/2$ 处保持单峰紧凑结构 $\mathcal{N}(0,\sigma^2 I_2)$，方差恒为 $\sigma^2=0.09$。在 ${\mathbb{R}}^d$ 上取 $V\equiv 0$ 时没有可归一化的平稳密度，但直接对负微分熵作变分，同样得到热方程 $\partial_t\rho_t=\Delta\rho_t$，它正是负微分熵 $\mathcal{H}(\rho)=\int\rho\log\rho\,\mathrm{d} x$ 的 Wasserstein 梯度流。

## 16.3 熵正则传输、Sinkhorn 缩放与生成动力学

### 16.3.1 熵正则传输与对数域 Sinkhorn 缩放

经典离散线性规划 (16.1) 在支持规模为 $n$ 时的完整求解复杂度高达 $O(n^3\log n)$，且目标对输入分布不可微。引入熵正则项不仅赋予目标光滑可微性，还将每轮 Sinkhorn 矩阵–向量缩放的迭代开销降至 $O(n^2)$ 并天然适配并行计算，从而使完整求解总复杂度化为每轮 $O(n^2)$ 与迭代轮数之积；对 $\|C\|_\infty=O(1)$ 的非负代价，选取适当正则参数并将近似计划修正到可行边缘，以熵正则逼近原始离散传输至加性精度 $\eta$ 时，计入依赖于 $\varepsilon$、$\|C\|_\infty$ 与 $\eta$ 的迭代轮数后总复杂度为 $\widetilde{O}(n^2/\eta^2)$，同时该正则框架还与路径空间上的随机扩散桥存在直接对应。

> [!NOTE] 定义 16.13（熵正则最优传输与去偏 Sinkhorn 散度）
> 设有限离散边缘 $a\in\Delta_n^+$、$b\in\Delta_m^+$（逐项严格为正且和为 $1$），代价矩阵 $C\in{\mathbb{R}}^{n\times m}$，正则强度 $\varepsilon>0$。定义**熵正则最优传输代价**为
>
> $$
> \mathrm{OT}_\varepsilon(a,b)
>   \coloneqq \min_{P\in U(a,b)} \left\{\langle C, P\rangle + \varepsilon\,\mathrm{KL}(P \| a\otimes b)\right\}, \tag{16.12}
> $$
>
> 其中 $\mathrm{KL}(P\|a\otimes b) = \sum_{i,j} P_{ij}\log\frac{P_{ij}}{a_i b_j}$（等价于极小化 $\langle C, P\rangle + \varepsilon\sum_{i,j} P_{ij}(\log P_{ij}-1)$，两者仅相差仅依赖于边缘的常数）。当三个代价矩阵均由同一对称代价函数在相应支集上取值得到时，定义**去偏 Sinkhorn 散度**为
>
> $$
> S_\varepsilon(a,b) \coloneqq \mathrm{OT}_\varepsilon(a,b) - \frac{1}{2}\mathrm{OT}_\varepsilon(a,a) - \frac{1}{2}\mathrm{OT}_\varepsilon(b,b). \tag{16.13}
> $$

> [!IMPORTANT] 定理 16.14（熵正则最优计划的唯一对角缩放形式）
> 在定义 16.13 设定下，记 Gibbs 核矩阵 $K_{ij} \coloneqq \exp(-C_{ij}/\varepsilon) > 0$。则问题 (16.12) 存在唯一最优解 $P^*\in U(a,b)$，且存在在正标量变换 $(u,v)\mapsto (cu, v/c)$ 意义下唯一的一对正缩放向量 $u\in{\mathbb{R}}_{>0}^n,\, v\in{\mathbb{R}}_{>0}^m$，使
>
> $$
> P^* = \operatorname{diag}(u)\, K\, \operatorname{diag}(v), \qquad\text{即}\quad P_{ij}^* = u_i K_{ij} v_j. \tag{16.14}
> $$

**证明.** 可行运输多面体 $U(a,b)$ 非空（含 $ab^T$）且紧致。在 $0\log 0\coloneqq0$ 约定下，函数 $p\mapsto p\log p$ 在 $[0,1]$ 上连续且严格凸，故目标函数在紧凸集 $U(a,b)$ 上存在唯一极小点 $P^*$。

先证 $P^*$ 逐项严格为正：反设存在 $(i_0,j_0)$ 使 $P_{i_0 j_0}^*=0$。考虑可行线段 $P(t) \coloneqq (1-t)P^* + t\, ab^T \in U(a,b)$（$t\in(0,1)$）。因为 $a_i b_j > 0$ 对一切 $(i,j)$ 成立，当 $t\downarrow 0$ 时，记 $Z\coloneqq\{(i,j): P_{ij}^*=0\}$（非空），有

$$
\frac{\mathrm{d}}{\mathrm{d} t}\Bigl[\langle C, P(t)\rangle + \varepsilon\sum_{i,j} P_{ij}(t)\log P_{ij}(t)\Bigr]
  = \varepsilon\sum_{(i,j)\in Z} a_i b_j \log(t a_i b_j) + O(1) \xrightarrow{t\downarrow 0} -\infty,
$$

故充分小的 $t>0$ 会使目标严格下降，与 $P^*$ 最优矛盾。因此 $P_{ij}^* > 0$ 处处成立。

既然 $P^*$ 位于非负象限内部，一阶最优性条件要求目标梯度 $G \coloneqq C + \varepsilon(\log P^* - \log(ab^T) + \mathbf{1}_{n\times m})$ 与可行子空间 $\mathcal{T} \coloneqq \{H\in{\mathbb{R}}^{n\times m} : H\mathbf{1}_m = 0,\, H^T\mathbf{1}_n = 0\}$ 正交。任取两行 $i,i'$ 与两列 $j,j'$，构造仅在四个交叉位置取值的扰动矩阵 $H \coloneqq E_{ij} - E_{ij'} - E_{i'j} + E_{i'j'} \in \mathcal{T}$。由 $\langle G, H\rangle = 0$ 得 $G_{ij} - G_{ij'} - G_{i'j} + G_{i'j'} = 0$。固定 $i'=1, j'=1$，即知 $G_{ij} = \alpha_i + \beta_j$（其中 $\alpha_i \coloneqq G_{i1},\, \beta_j \coloneqq G_{1j}-G_{11}$）。代回 $G$ 的定义解出 $\log P_{ij}^* = \log a_i + \log b_j - 1 + (\alpha_i+\beta_j)/\varepsilon - C_{ij}/\varepsilon$，取指数即得 $P_{ij}^* = u_i K_{ij} v_j$，其中 $u_i,v_j>0$。若另有正向量 $(\tilde u,\tilde v)$ 满足 $\tilde u_i K_{ij}\tilde v_j = u_i K_{ij} v_j$，则 $\frac{\tilde u_i}{u_i} = \frac{v_j}{\tilde v_j}$ 对一切 $i,j$ 恒为同一正常数 $c$，即 $\tilde u = cu,\,\tilde v = v/c$。 $\blacksquare$

依据式 (16.14)，边缘约束 $P\mathbf{1}_m=a$ 与 $P^T\mathbf{1}_n=b$ 化为交替不动点迭代（**Sinkhorn 迭代**）：

$$
u^{(\ell+1)} = \frac{a}{K v^{(\ell)}}, \qquad
  v^{(\ell+1)} = \frac{b}{K^T u^{(\ell+1)}} \tag{16.15}
$$

（除法按分量进行）。当 $\varepsilon$ 很小时，直接构造 $K_{ij}=e^{-C_{ij}/\varepsilon}$ 极易触发第 1 章所述的浮点下溢；为此令对偶势 $f\coloneqq\varepsilon\log u,\, g\coloneqq\varepsilon\log v$，改在**对数域**执行平稳 Log-Sum-Exp 更新：

$$
\begin{aligned}
f_i &\leftarrow \varepsilon\log a_i - \varepsilon\log\sum_{j=1}^m \exp\!\left(\frac{g_j - C_{ij}}{\varepsilon}\right), \\
  g_j &\leftarrow \varepsilon\log b_j - \varepsilon\log\sum_{i=1}^n \exp\!\left(\frac{f_i - C_{ij}}{\varepsilon}\right).
\end{aligned}
$$

Sinkhorn 迭代对任意正核 $K$ 均全局几何收敛，其原因可借助正锥射线上的 Hilbert 射影度量加以刻画。

> [!IMPORTANT] 命题 16.15（Hilbert 射影度量与 Sinkhorn 全局线性收敛）
> 在正象限 ${\mathbb{R}}_{>0}^n$ 上定义 **Hilbert 射影度量**
>
> $$
> d_H(u, u') \coloneqq \log\left(\max_{i,j}\frac{u_i u'_j}{u_j u'_i}\right)
>   = \max_i \log\frac{u_i}{u'_i} - \min_i \log\frac{u_i}{u'_i},
> $$
>
> 它仅依赖于射线 $[u]=\{cu : c>0\}$，且满足 $d_H(u,u')=d_H(1/u,1/u')$ 与 $d_H(a\odot u, a\odot u') = d_H(u,u')$（对任一 $a\in{\mathbb{R}}_{>0}^n$）。由 Birkhoff 收缩定理，任意正矩阵 $K\in{\mathbb{R}}_{>0}^{n\times m}$ 皆为严格压缩算子：
>
> $$
> d_H(K v, K v') \le \lambda(K)\, d_H(v, v'), \qquad
>   \lambda(K) \coloneqq \frac{\sqrt{\eta(K)}-1}{\sqrt{\eta(K)}+1} < 1, \tag{16.16}
> $$
>
> 其中 $\eta(K) \coloneqq \max_{i,j,k,\ell}\frac{K_{ik} K_{j\ell}}{K_{jk} K_{i\ell}} \in [1,\infty)$。由此，自 $v^{(0)}\in{\mathbb{R}}_{>0}^m$ 启动的 Sinkhorn 迭代 (16.15) 以收缩率 $\lambda(K)^2$ 全局线性收敛：
>
> $$
> \begin{aligned}
> d_H(v^{(\ell)}, v^*) &\le \lambda(K)^{2\ell} d_H(v^{(0)}, v^*) && (\ell\ge 0), \\
>   d_H(u^{(\ell)}, u^*) &\le \lambda(K)^{2\ell-1} d_H(v^{(0)}, v^*) && (\ell\ge 1).
> \end{aligned}
> $$

**证明.** 由于不动点 $(u^*,v^*)$ 满足 $u^* = a/(Kv^*)$ 与 $v^* = b/(K^T u^*)$，利用 $d_H$ 的逐项缩放不变性与取倒数不变性，并结合 (16.16) 及 $\eta(K^T)=\eta(K)$，对一切 $k\ge 0$ 一步迭代给出 $d_H(u^{(k+1)}, u^*) = d_H(K v^{(k)}, K v^*) \le \lambda(K)d_H(v^{(k)}, v^*)$，且 $d_H(v^{(k+1)}, v^*) = d_H(K^T u^{(k+1)}, K^T u^*) \le \lambda(K)d_H(u^{(k+1)}, u^*)$。联立递推即得 $d_H(v^{(\ell)}, v^*) \le \lambda(K)^{2\ell} d_H(v^{(0)}, v^*)$（$\ell\ge 0$）与 $d_H(u^{(\ell)}, u^*) \le \lambda(K)d_H(v^{(\ell-1)}, v^*) \le \lambda(K)^{2\ell-1} d_H(v^{(0)}, v^*)$（$\ell\ge 1$）。注意当 $\varepsilon\to 0^+$ 时，$\eta(K) = \exp\bigl(\frac{1}{\varepsilon}\max(C_{jk}+C_{i\ell}-C_{ik}-C_{j\ell})\bigr)$ 在括号内最大值严格为正时指数增长，导致 $1-\lambda(K)\approx 2/\sqrt{\eta(K)}$ 急剧变小，这说明收缩率上界可能退化，并不要求每个实例都变慢。 $\blacksquare$

> [!WARNING] 熵正则偏差反例：$\mathrm{OT}_\varepsilon(\mu,\mu) > 0$ 与方差坍缩
> 不可将 $\mathrm{OT}_\varepsilon(\mu,\nu)$ 直接当作度量使用。考察两点均匀分布 $\mu=\frac{1}{2}\delta_0 + \frac{1}{2}\delta_1$ 与二次代价 $c(x,y)=(x-y)^2$（故 $C=\bigl(\begin{smallmatrix}0 & 1 \\ 1 & 0\end{smallmatrix}\bigr)$）。对自传输 $\mathrm{OT}_\varepsilon(\mu,\mu)$，由对称性及定理 16.14 知 $P_{11}^*=P_{22}^*=p$、$P_{12}^*=P_{21}^*=q$，满足 $p+q=\frac{1}{2}$ 且 $\frac{q}{p}=e^{-1/\varepsilon}$，解得 $q=\frac{1}{2(1+e^{1/\varepsilon})} > 0$。代入 (16.12) 化简得精确解析式：
>
> $$
> \langle C, P_\varepsilon^*\rangle = \frac{1}{1+e^{1/\varepsilon}} > 0, \qquad
>   \mathrm{OT}_\varepsilon(\mu,\mu) = \varepsilon\log\frac{2}{1+e^{-1/\varepsilon}} > 0.
> $$
>
> 进一步，若取集中于中点的 Dirac 分布 $\nu=\delta_{1/2}$，则唯一耦合为 $\mu\otimes\delta_{1/2}$，相对熵为 $0$，而平均二次代价为 $\frac{1}{4}$，故 $\mathrm{OT}_\varepsilon(\mu,\delta_{1/2}) \equiv \frac{1}{4}$。当取 $\varepsilon=1$ 时，$\mathrm{OT}_1(\mu,\mu) = \log\frac{2}{1+e^{-1}} \approx 0.380 > 0.25 = \mathrm{OT}_1(\mu,\delta_{1/2})$。事实上在 $\varepsilon=1$ 时，唯一最优目标为 $\delta_{1/2}$。对任一耦合令 $q=\mathbb{P}(X=1\mid Y)$。条件平方代价为 $(Y-q)^2+1/4-(q-1/2)^2$，而条件 Bernoulli 分布对均匀分布的 KL 由 Pinsker 不等式至少为 $2(q-1/2)^2$。两项相加取期望即得下界 $1/4$，且取等要求 $Y=q=1/2$ 几乎处处成立。采用去偏 Sinkhorn 散度 (16.13) 可消除该偏差：显然 $S_\varepsilon(\mu,\mu)=0$，而对任意 $\varepsilon>0$，由 $2\cosh(\frac{1}{2\varepsilon})>2$ 恒有 $\mathrm{OT}_\varepsilon(\mu,\mu) < \frac{1}{2}$，故 $S_\varepsilon(\mu,\delta_{1/2}) = \frac{1}{4} - \frac{1}{2}\mathrm{OT}_\varepsilon(\mu,\mu) > 0$。

### 16.3.2 扩散反演、条件流匹配与随机插值统一框架

现在我们将目光转向连续时间生成动力学：给定复杂数据分布 $p_0$ 与简单先验 $p_T$（如标准高斯），如何在不显式求解高维最优耦合的情况下，通过学习向量场或得分函数将先验样本输运回数据分布？扩散模型与流匹配给出了两条相互等价的微分方程路径。

> [!IMPORTANT] 定理 16.16（扩散过程的时间反演 SDE 与概率流 ODE）
> 设正向 Itô 随机微分方程在 $t\in[0,T]$ 上定义为
>
> $$
> \mathrm{d} X_t = f(X_t, t)\,\mathrm{d} t + g(t)\,\mathrm{d} W_t, \qquad X_0 \sim p_0, \tag{16.17}
> $$
>
> 其中 $g(t)>0$ 仅依赖时间，且边缘密度 $p_t(x)$ 处处为正、充分光滑并在无穷远处快衰减。设下述动力学及相应的密度演化方程适定（例如 $g$ 连续，$f$ 和得分对空间变量一致 Lipschitz 且至多线性增长）。则以下两个过程（以终端 $p_T$ 为初态反向演进至 $t=0$）在每一时刻 $t\in[0,T]$ 都生成与正向 SDE (16.17) 完全相同的边缘密度 $p_t$：
>
> 1. **时间反演 SDE**（$\bar{W}_t$ 为时间倒流的标准布朗运动，即 $\mathrm{d} t < 0$）：
>
> $$
> \mathrm{d} X_t = \Bigl[f(X_t, t) - g(t)^2 \nabla_x \log p_t(X_t)\Bigr]\mathrm{d} t + g(t)\,\mathrm{d} \bar{W}_t; \tag{16.18}
> $$
> 2. **确定性概率流 ODE**：
>
> $$
> \frac{\mathrm{d} x}{\mathrm{d} t} = \tilde{f}(x,t) \coloneqq f(x,t) - \frac{1}{2} g(t)^2 \nabla_x \log p_t(x). \tag{16.19}
> $$

**证明.** 正向 SDE (16.17) 的边缘密度 $p_t(x)$ 满足 Fokker–Planck（Kolmogorov 前向）方程：

$$
\partial_t p_t = -\operatorname{div}\bigl(f(\cdot,t) p_t\bigr) + \frac{1}{2} g(t)^2 \Delta p_t. \tag{16.20}
$$

利用恒等式 $\Delta p_t = \operatorname{div}(\nabla p_t) = \operatorname{div}\bigl(p_t\nabla\log p_t\bigr)$，直接改写 (16.20) 为一阶连续性方程：

$$
\partial_t p_t
  = -\operatorname{div}\left(\Bigl[f(\cdot,t) - \frac{1}{2}g(t)^2\nabla\log p_t\Bigr] p_t\right)
  = -\operatorname{div}(\tilde{f}\, p_t).
$$

这正是概率流 ODE (16.19) 的质量守恒连续性方程。因此以 $p_T$ 为终值反向求解 ODE (16.19) 必精确保持边缘密度族 $\{p_t\}_{t\in[0,T]}$，从而证得 (2)。

对 (1)，引入正向递增的倒计时时钟 $s \coloneqq T - t \in [0,T]$，令 $\tilde{p}_s(x) \coloneqq p_{T-s}(x)$。在时钟 $s$ 下，正向 SDE

$$
\mathrm{d} Y_s = \bigl[-f(Y_s, T-s) + g(T-s)^2 \nabla\log \tilde{p}_s(Y_s)\bigr]\mathrm{d} s + g(T-s)\,\mathrm{d} \widetilde{W}_s
$$

（对应在原时间 $t$ 上写为 (16.18)）的密度 $\hat{p}_s$ 满足 Fokker–Planck 方程

$$
\begin{aligned}
\partial_s \hat{p}_s
  &= -\operatorname{div}\Bigl(\bigl[-f(\cdot,T-s) + g(T-s)^2\nabla\log\tilde{p}_s\bigr]\hat{p}_s\Bigr) \\
  &\quad + \frac{1}{2}g(T-s)^2\Delta\hat{p}_s.
\end{aligned}
$$

将 $\hat{p}_s = \tilde{p}_s = p_{T-s}$ 代入右端，再次使用 $\tilde{p}_s\nabla\log\tilde{p}_s = \nabla\tilde{p}_s$ 及 $\operatorname{div}(\nabla\tilde{p}_s)=\Delta\tilde{p}_s$：

$$
\begin{aligned}
\mathrm{RHS}
  &= \operatorname{div}\bigl(f(\cdot,T-s)\tilde{p}_s\bigr) - g(T-s)^2\Delta\tilde{p}_s + \frac{1}{2}g(T-s)^2\Delta\tilde{p}_s \\
  &= \operatorname{div}\bigl(f(\cdot,T-s)p_{T-s}\bigr) - \frac{1}{2}g(T-s)^2\Delta p_{T-s}
   = -\partial_t p_t\big|_{t=T-s}
   = \partial_s \tilde{p}_s.
\end{aligned}
$$

可见 $\tilde{p}_s = p_{T-s}$ 精确满足反向 SDE 的 Fokker–Planck 方程与相同初值 $\tilde{p}_0 = p_T$，由抛物型方程解的唯一性知 $\operatorname{Law}(Y_s) = p_{T-s}$，即证 (1)。 $\blacksquare$

若不经由扩散加噪，而是直接构造连接任意源分布 $p_0$ 与目标分布 $p_1$ 的确定性常微分方程 $\dot{x}=u_t(x)$，直接最小化流匹配损失 $\mathcal{L}_{\mathrm{FM}}(\theta) \coloneqq \mathbb{E}_{t\sim\mathrm{Unif}[0,1],\, X_t\sim p_t}\|u_\theta(X_t,t) - u_t(X_t)\|_2^2$ 面临直接困难：真实边缘速度 $u_t(x)$ 本身未知。条件流匹配（CFM）通过条件化分解直接回避了这一困难。

> [!IMPORTANT] 定理 16.17（条件流匹配（CFM）边际化与梯度等价定理）
> 设隐变量 $Z\sim q(z)$（例如 $Z=(X_0,X_1)\sim \pi\in\Pi(p_0,p_1)$），对每个 $z$ 给定已知的条件概率路径 $p_t(x\mid z)$ 及生成它的条件速度场 $u_t(x\mid z)$，满足条件连续性方程 $\partial_t p_t(x\mid z) + \operatorname{div}\bigl(p_t(x\mid z) u_t(x\mid z)\bigr)=0$。定义边缘概率路径 $p_t(x) \coloneqq \int p_t(x\mid z)\,q(z)\,\mathrm{d} z$，并在 $p_t(x)>0$ 处定义**边际化速度场**
>
> $$
> u_t(x) \coloneqq \int u_t(x\mid z)\,\frac{p_t(x\mid z)q(z)}{p_t(x)}\,\mathrm{d} z = \mathbb{E}\bigl[u_t(X_t\mid Z)\mid X_t = x\bigr]. \tag{16.21}
> $$
>
> 在速度平方可积、路径与参数 $\theta$ 无关且允许积分与微分交换的正则条件下：
>
> 1. $u_t$ 生成边缘路径 $p_t$，即满足连续性方程 $\partial_t p_t + \operatorname{div}(p_t u_t) = 0$；
> 2. 定义可计算的**条件流匹配损失** $\mathcal{L}_{\mathrm{CFM}}(\theta) \coloneqq \mathbb{E}_{t, Z\sim q, X_t\sim p_t(\cdot\mid Z)}\bigl\|u_\theta(X_t, t) - u_t(X_t\mid Z)\bigr\|_2^2$，则其关于参数 $\theta$ 的梯度与不可计算的流匹配损失精确相等：
>
> $$
> \nabla_\theta \mathcal{L}_{\mathrm{CFM}}(\theta) = \nabla_\theta \mathcal{L}_{\mathrm{FM}}(\theta), \tag{16.22}
> $$
>
>   且 $\mathcal{L}_{\mathrm{CFM}}$ 的函数空间极小值点恰为 $u_t(x)$。

**证明.** (1) 将条件连续性方程两端乘以 $q(z)$ 并关于 $z$ 积分，利用式 (16.21) 的分子 $p_t(x)u_t(x) = \int u_t(x\mid z)p_t(x\mid z)q(z)\,\mathrm{d} z$ 即得 $\partial_t p_t(x) = \int \partial_t p_t(x\mid z)q(z)\,\mathrm{d} z = -\int \operatorname{div}(p_t(x\mid z) u_t(x\mid z)) q(z)\,\mathrm{d} z = -\operatorname{div}(p_t(x) u_t(x))$。
(2) 固定 $t\in[0,1]$，对条件流匹配平方损失展开并拆出条件均值 $u_t(X_t) = \mathbb{E}[u_t(X_t\mid Z)\mid X_t]$：

$$
\begin{aligned}
\mathbb{E}\bigl\|u_\theta(X_t,t) - u_t(X_t\mid Z)\bigr\|_2^2
  &= \mathbb{E}\bigl\|u_\theta(X_t,t) - u_t(X_t)\bigr\|_2^2
   + \mathbb{E}\bigl\|u_t(X_t) - u_t(X_t\mid Z)\bigr\|_2^2 \\
  &\quad + 2\,\mathbb{E}\Bigl\langle u_\theta(X_t,t) - u_t(X_t),\, u_t(X_t) - u_t(X_t\mid Z)\Bigr\rangle.
\end{aligned}
$$

对最后交叉项应用全期望公式先关于 $Z\mid X_t$ 取条件期望：因前一项仅依赖 $X_t$ 而 $\mathbb{E}[u_t(X_t) - u_t(X_t\mid Z)\mid X_t] = 0$，交叉项恒为 $0$。而第二项是与 $\theta$ 无关的常数 $C_0$，于是恒有 $\mathcal{L}_{\mathrm{CFM}}(\theta) = \mathcal{L}_{\mathrm{FM}}(\theta) + C_0$。两端关于 $\theta$ 求梯度立得 (16.22)，且两损失的全局极小值点相同。在全体平方可积函数中，最优速度几乎处处为 $u_t$，具体模型未必能精确表示它。 $\blacksquare$

特别地，若取 $Z=(X_0,X_1)\sim \mu_0\otimes\mu_1$ 并选直线条件路径 $X_t=(1-t)X_0+tX_1$，则给定端点的条件分布为 Dirac 测度，此时连续性方程按弱形式理解，边际速度取条件期望。条件速度恒为 $u_t(X_t\mid X_0,X_1)=X_1-X_0$，无需任何高斯近似即可直接训练连续神经流。

进一步地，基于得分的扩散模型（定理 16.16）与确定性流匹配（定理 16.17）可由**随机插值**（stochastic interpolants）理论纳入同一解析框架：不再要求正向过程在无穷时间渐近退化为高斯分布，而是在有限时间 $t\in[0,1]$ 上直接构造连接任意两端分布 $(\mu_0,\mu_1)$ 的带潜噪声随机插值过程。

> [!NOTE] 定义 16.18（随机插值过程）
> 设 $(X_0,X_1)\sim\pi\in\Pi(\mu_0,\mu_1)$ 为连接任意源分布 $\mu_0$ 与目标分布 $\mu_1$ 的耦合（如独立乘积 $\mu_0\otimes\mu_1$ 或小批量最优传输耦合），$Z\sim\mathcal{N}(0,I_d)$ 独立于 $(X_0,X_1)$。称连续随机过程
>
> $$
> X_t \coloneqq I(t, X_0, X_1) + \gamma(t)\, Z, \qquad t\in[0,1], \tag{16.23}
> $$
>
> 为 $(\mu_0,\mu_1)$ 间的**随机插值**（stochastic interpolant），其中光滑插值函数 $I:[0,1]\times{\mathbb{R}}^d\times{\mathbb{R}}^d\to{\mathbb{R}}^d$ 满足端点条件 $I(0,x_0,x_1)=x_0$ 与 $I(1,x_0,x_1)=x_1$，非负噪声包络 $\gamma:[0,1]\to[0,\infty)$ 满足 $\gamma(0)=\gamma(1)=0$、$\gamma^2\in C^1([0,1])$ 且在 $(0,1)$ 上 $\gamma(t)>0$（典型选择如直线–桥型插值 $I(t,x_0,x_1)=(1-t)x_0 + t x_1$ 配 $\gamma(t)=\sqrt{2t(1-t)}$）。

> [!IMPORTANT] 定理 16.19（随机插值的速度场、得分表征与一参等价 SDE 族）
> 设 $X_t$ 由 (16.23) 定义，其边缘密度记作 $p_t = \operatorname{Law}(X_t)$（假设 $p_t$ 在 $(0,1)$ 上光滑正且具适当衰减，插值的时间导数在任意内部闭区间上有一致有界的二阶矩）。定义边缘速度场与得分函数
>
> $$
> b_t(x) \coloneqq \mathbb{E}\!\left[\partial_t I(t,X_0,X_1) + \dot{\gamma}(t) Z \,\middle|\, X_t = x\right],
>   \qquad
>   s_t(x) \coloneqq \nabla_x \log p_t(x). \tag{16.24}
> $$
>
> 则成立以下统一结论：
>
> 1. **概率流 ODE**：$p_t$ 精确满足连续性方程 $\partial_t p_t + \operatorname{div}(p_t b_t) = 0$。若速度场在闭区间上生成唯一的流且连续性方程初值问题唯一，则确定性常微分方程 $\dot{x} = b_t(x)$（$x(0)\sim\mu_0$）在 $t=1$ 将 $\mu_0$ 精确推前至 $\mu_1$。内点密度光滑本身不足以保证这一点，例如 $\mu_0=\delta_0$ 不可能通过确定性映射分裂成两个原子；
> 2. **去噪得分恒等式**：对一切 $t\in(0,1)$，边缘得分具有精确条件期望表示
>
> $$
> s_t(x) = -\frac{1}{\gamma(t)}\,\mathbb{E}\bigl[Z \mid X_t = x\bigr]; \tag{16.25}
> $$
> 3. **一参等价扩散 SDE 族**：对使以下 SDE 及相应 Fokker–Planck 初值问题在 $[0,1]$ 上适定的非负连续扩散日程函数 $\varepsilon:[0,1]\to[0,\infty)$，以 $Y_0\sim\mu_0$ 启动的随机微分方程
>
> $$
> \mathrm{d} Y_t = \Bigl(b_t(Y_t) + \varepsilon(t)\, s_t(Y_t)\Bigr)\mathrm{d} t + \sqrt{2\varepsilon(t)}\,\mathrm{d} W_t \tag{16.26}
> $$
>
>   在每一时刻 $t\in[0,1]$ 都生成与 $X_t$ 完全相同的边缘密度 $p_t$；
> 4. **可计算二次回归目标**：对固定的 $0<t<1$，$b_t$ 与 $s_t$ 分别是无偏条件二次损失 $\mathbb{E}\bigl[\|\widehat{b}_t(X_t) - (\partial_t I_t + \dot\gamma_t Z)\|_2^2\bigr]$ 与 $\mathbb{E}\bigl[\|\gamma(t)\widehat{s}_t(X_t) + Z\|_2^2\bigr]$ 的唯一函数空间极小值点。

**证明.** (1) 任取光滑紧支检验函数 $\varphi\in C_c^\infty({\mathbb{R}}^d)$。一方面 $\frac{\mathrm{d}}{\mathrm{d} t}\mathbb{E}[\varphi(X_t)] = \int \varphi(x)\partial_t p_t(x)\,\mathrm{d} x$；另一方面由链式法则与条件期望的塔性质，

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t}\mathbb{E}\bigl[\varphi(X_t)\bigr]
  &= \mathbb{E}\!\left[\bigl\langle \nabla\varphi(X_t),\, \partial_t I(t,X_0,X_1) + \dot\gamma(t) Z\bigr\rangle\right] \\
  &= \mathbb{E}\!\left[\bigl\langle \nabla\varphi(X_t),\, b_t(X_t)\bigr\rangle\right]
   = -\int_{{\mathbb{R}}^d} \varphi(x)\,\operatorname{div}\bigl(p_t(x) b_t(x)\bigr)\,\mathrm{d} x.
\end{aligned}
$$

由 $\varphi$ 任意性立得 $\partial_t p_t + \operatorname{div}(p_t b_t) = 0$。

(2) 对任意 $\varphi\in C_c^\infty({\mathbb{R}}^d)$ 分部积分得 $\int \varphi(x)\nabla_x p_t(x)\,\mathrm{d} x = -\mathbb{E}[\nabla\varphi(I_t + \gamma(t) Z)]$。给定 $(X_0,X_1)$，对标准高斯变量 $Z\sim\mathcal{N}(0,I_d)$ 应用卷七第 5 章 Stein 引理（一维分部积分）得 $\mathbb{E}_Z[Z\varphi(I_t + \gamma(t)Z)] = \gamma(t)\mathbb{E}_Z[\nabla\varphi(I_t + \gamma(t)Z)]$。于是

$$
\begin{aligned}
\int_{{\mathbb{R}}^d} \varphi(x)\nabla_x p_t(x)\,\mathrm{d} x
  &= -\frac{1}{\gamma(t)}\,\mathbb{E}\bigl[Z\,\varphi(X_t)\bigr] \\
  &= -\frac{1}{\gamma(t)}\int_{{\mathbb{R}}^d} \varphi(x)\,\mathbb{E}[Z\mid X_t = x]\,p_t(x)\,\mathrm{d} x.
\end{aligned}
$$

由此 $\nabla_x p_t(x) = -\frac{1}{\gamma(t)}\mathbb{E}[Z\mid X_t = x]\,p_t(x)$，两边同除 $p_t(x)$ 即证 (16.25)。

(3) SDE (16.26) 对应的 Fokker–Planck 算子作用于 $p_t$ 得

$$
\begin{aligned}
-\operatorname{div}\bigl(p_t(b_t + \varepsilon(t) s_t)\bigr) + \varepsilon(t)\Delta p_t
  &= -\operatorname{div}(p_t b_t) - \varepsilon(t)\operatorname{div}\bigl(p_t\nabla\log p_t\bigr) \\
  &\quad + \varepsilon(t)\Delta p_t
   = -\operatorname{div}(p_t b_t) = \partial_t p_t,
\end{aligned}
$$

因为 $p_t\nabla\log p_t = \nabla p_t$ 且 $\operatorname{div}(\nabla p_t)=\Delta p_t$，两项扩散修正精确相消。故 (16.26) 保持同一边缘路径 $\{p_t\}$。

(4) 与定理 16.17(2) 相同，平方损失关于条件期望正交分解，故唯一极小值点正是条件期望 $b_t$ 与 $-\gamma(t)^{-1}\mathbb{E}[Z\mid X_t]$。 $\blacksquare$

上述连续性方程与速度回归也适用于不加额外噪声的退化情形 $\gamma\equiv 0$，此时不能使用含 $1/\gamma$ 的得分公式。若再取 $\varepsilon\equiv 0$，即为确定性条件流匹配。对采用线性高斯加噪的扩散模型，按生成方向排列边缘，若 $X_0$ 为独立标准高斯，可用 $I_t=\alpha_t X_1+\sigma_t X_0$ 表示相应的单时刻边缘。以概率流速度为 $b_t$，取 $\varepsilon(t)=g(1-t)^2/2$（正向时间区间为 $[0,1]$），即得倒计时时钟下的反向 SDE。有限时间加噪的末态一般只近似标准高斯。

### 16.3.3 Schrödinger 桥与迭代比例拟合（IPF）

在随机插值框架中，路径族 $p_t$ 由人为指定的插值核 $I,\gamma$ 决定；若转而追问“在所有把 $\mu_0$ 输送到 $\mu_1$ 的随机过程之中，哪一条在路径空间上最贴近给定参考扩散过程”，便引出**Schrödinger 桥**（Schrödinger bridge）及其求解引擎——**迭代比例拟合**（IPF / 动态 Sinkhorn）。

> [!NOTE] 定义 16.20（Schrödinger 桥问题与迭代比例拟合（IPF））
> 设路径空间为 $\Omega \coloneqq C([0,1],{\mathbb{R}}^d)$，参考测度 $\mathbb{W}_\varepsilon\in\mathcal{P}(\Omega)$ 为扩散系数 $\sqrt{\varepsilon}$ 的布朗运动 $\mathrm{d} X_t = \sqrt{\varepsilon}\,\mathrm{d} W_t$（初始分布 $\mu_0$，转移核 $p_\varepsilon(y\mid x) = (2\pi\varepsilon)^{-d/2}\exp(-\frac{\|x-y\|_2^2}{2\varepsilon})$）。给定两端边缘分布 $\mu_0,\mu_1\in\mathcal{P}_2({\mathbb{R}}^d)$：
>
> 1. **动态 Schrödinger 桥**定义为路径空间上的熵投影问题：
>
> $$
> \mathbb{P}^*
>     \coloneqq \operatorname*{arg\,min}_{\substack{\mathbb{Q}\in\mathcal{P}(\Omega) \\ \mathbb{Q}_0 = \mu_0,\ \mathbb{Q}_1 = \mu_1}}
>       \mathrm{KL}\bigl(\mathbb{Q} \Vert \mathbb{W}_\varepsilon\bigr). \tag{16.27}
> $$
> 2. **迭代比例拟合**（Iterative Proportional Fitting, IPF，亦称动态 Sinkhorn 迭代）自 $\mathbb{P}^{(0)} \coloneqq \mathbb{W}_\varepsilon$ 启动，在“固定终态边缘 $\mu_1$”与“固定初态边缘 $\mu_0$”两个半桥（half-bridge）子流形之间交替作路径相对熵投影：
>
> $$
> \mathbb{P}^{(2k+1)} \coloneqq \operatorname*{arg\,min}_{\mathbb{Q}_1 = \mu_1} \mathrm{KL}\bigl(\mathbb{Q}\Vert\mathbb{P}^{(2k)}\bigr),
>     \qquad
>     \mathbb{P}^{(2k+2)} \coloneqq \operatorname*{arg\,min}_{\mathbb{Q}_0 = \mu_0} \mathrm{KL}\bigl(\mathbb{Q}\Vert\mathbb{P}^{(2k+1)}\bigr). \tag{16.28}
> $$

> [!IMPORTANT] 定理 16.21（Schrödinger 桥的动静等价、势方程与 IPF 收敛）
> 假设 $\mu_0,\mu_1$ 满足有限熵条件 $\inf_{\mathbb{Q}_0=\mu_0,\mathbb{Q}_1=\mu_1}\mathrm{KL}(\mathbb{Q}\Vert\mathbb{W}_\varepsilon) < \infty$（特别地，当 $\mu_0,\mu_1$ 关于 Lebesgue 测度绝对连续且具紧支集有界密度时自动成立）。则：
>
> 1. **动静等价性**：动态 Schrödinger 桥 (16.27) 存在唯一解 $\mathbb{P}^*$，其给定首尾端点的条件路径分布严格等于参考布朗桥 $\mathbb{P}^*_{\cdot\mid 0,1} = \mathbb{W}_{\varepsilon;\cdot\mid 0,1}$，而首尾联合边缘 $\pi^* \coloneqq \mathbb{P}^*_{0,1}$ 恰为静态熵正则最优传输问题
>
> $$
> \min_{\pi\in\Pi(\mu_0,\mu_1)}
>       \left\{\int_{{\mathbb{R}}^d\times{\mathbb{R}}^d} \frac{1}{2}\|x-y\|_2^2\,\mathrm{d}\pi(x,y)
>              + \varepsilon\,\mathrm{KL}(\pi \Vert \mu_0\otimes\mu_1)\right\}
> $$
>
>   的唯一最优耦合。
> 2. **Schrödinger 势系统与受控扩散 SDE**：存在势系统 $(\varphi_t,\widehat{\varphi}_t)$，其在任意内部时刻 $t\in(0,1)$ 均为光滑且处处严格为正的函数，分别求解反向与正向热方程
>
> $$
> \partial_t \varphi_t + \frac{\varepsilon}{2}\Delta\varphi_t = 0,
>     \qquad
>     \partial_t \widehat{\varphi}_t - \frac{\varepsilon}{2}\Delta\widehat{\varphi}_t = 0. \tag{16.29}
> $$
>
>   在端点处，$\widehat{\varphi}_0$ 为支集含于 $\operatorname{supp}(\mu_0)$ 的非负测度，$\varphi_1\ge 0$ 为在 $\operatorname{supp}(\mu_1)$ 外为零的非负可测函数，而 $\varphi_0$ 与 $\widehat{\varphi}_1$ 分别在 $\mu_0$ 与 $\mu_1$ 几乎处处有限且严格为正；有限熵条件自动蕴含 $\mu_1$ 对 Lebesgue 测度绝对连续，两者分别在测度意义下满足初值条件 $\varphi_0\,\widehat{\varphi}_0 = \mu_0$，并在几乎处处意义下满足终值条件（在 $\varphi_1=0$ 处乘积取零） $\varphi_1\widehat{\varphi}_1 = \frac{\mathrm{d}\mu_1}{\mathrm{d} x}$。对一切内部时刻 $t\in(0,1)$，最优桥的边缘密度分解为 $p_t^*(x) = \varphi_t(x)\widehat{\varphi}_t(x)$，其正向与反向动力学分别由受控 SDE 给出：
>
> $$
> \mathrm{d} X_t = \varepsilon\nabla\log\varphi_t(X_t)\,\mathrm{d} t + \sqrt{\varepsilon}\,\mathrm{d} W_t,
>     \qquad
>     \mathrm{d} X_t = -\varepsilon\nabla\log\widehat{\varphi}_t(X_t)\,\mathrm{d} t + \sqrt{\varepsilon}\,\mathrm{d}\bar{W}_t.
> $$
> 3. **IPF 的动态 Sinkhorn 等价与单调收敛**：每步半桥投影 (16.28) 均保留前一步给定所约束端点的条件路径分布，并重置该端点的边缘。在光滑适定情形可借助时间反演实现；在首尾边缘 $(X_0,X_1)$ 上，IPF 序列 $\mathbb{P}^{(k)}_{0,1}$ 精确执行连续空间上的 Sinkhorn 缩放迭代 (16.15)（核为热核 $p_\varepsilon(y\mid x)$）。进一步，沿 IPF 迭代恒成立 KL 勾股单调下降恒等式
>
> $$
> \mathrm{KL}\bigl(\mathbb{P}^*\Vert\mathbb{P}^{(k)}\bigr)
>     = \mathrm{KL}\bigl(\mathbb{P}^*\Vert\mathbb{P}^{(k+1)}\bigr)
>       + \mathrm{KL}\bigl(\mathbb{P}^{(k+1)}\Vert\mathbb{P}^{(k)}\bigr), \tag{16.30}
> $$
>
>   当两端分布均紧支撑时，$\mathbb{P}^{(k)}$ 以指数速率收敛至 $\mathbb{P}^*$；且在零噪声极限 $\varepsilon\downarrow 0$ 下，Schrödinger 桥收敛至定理 16.9 的 Benamou–Brenier 位移插值（给定两端后路径为直线）。

**证明.** (1) 将任意可行路径测度 $\mathbb{Q}$ 按首尾端点分解为 $\mathbb{Q} = \mathbb{Q}_{0,1}\otimes\mathbb{Q}_{\cdot\mid 0,1}$。由相对熵的链式分解公式，

$$
\mathrm{KL}(\mathbb{Q}\Vert\mathbb{W}_\varepsilon)
  = \mathrm{KL}(\mathbb{Q}_{0,1}\Vert\mathbb{W}_{\varepsilon;0,1})
    + \mathbb{E}_{\mathbb{Q}_{0,1}}\!\left[\mathrm{KL}\bigl(\mathbb{Q}_{\cdot\mid 0,1}\Vert\mathbb{W}_{\varepsilon;\cdot\mid 0,1}\bigr)\right].
$$

对固定耦合 $\pi = \mathbb{Q}_{0,1}$，第二项非负且当且仅当 $\mathbb{Q}_{\cdot\mid 0,1} = \mathbb{W}_{\varepsilon;\cdot\mid 0,1}$ 时取零。对第一项，记 $\mu_1$ 密度为 $\rho_1$，代入高斯热核 $p_\varepsilon(y\mid x)=(2\pi\varepsilon)^{-d/2}\exp(-\frac{\|x-y\|_2^2}{2\varepsilon})$ 得

$$
\varepsilon\,\mathrm{KL}(\pi\Vert\mathbb{W}_{\varepsilon;0,1})
  = \int \frac{1}{2}\|x-y\|_2^2\,\mathrm{d}\pi(x,y)
    + \varepsilon\,\mathrm{KL}(\pi\Vert\mu_0\otimes\mu_1) + \mathrm{const}(\mu_1,\varepsilon),
$$

其中常数项仅依赖 $\mu_1$ 与 $\varepsilon$ 而与 $\pi$ 无关。由此静态熵正则 OT 与动态 Schrödinger 桥完全等价。

(2) 由有限熵条件知 $\mu_1\ll\mathbb{W}_{\varepsilon;1}$ 对 Lebesgue 测度绝对连续，由正热核的 Schrödinger 乘积分解定理，最优耦合的 Radon–Nikodym 导数具非负乘积分解 $\frac{\mathrm{d}\pi^*}{\mathrm{d}\mathbb{W}_{\varepsilon;0,1}}(x,y) = f(x)g(y)$，其中 $f,g\ge 0$ 为非负可测函数且 $g$ 在 $\operatorname{supp}(\mu_1)$ 外为零，从而 $\frac{\mathrm{d}\mathbb{P}^*}{\mathrm{d}\mathbb{W}_\varepsilon}(\omega) = f(X_0)g(X_1)$。令终端函数 $\varphi_1 \coloneqq g \ge 0$ 并定义 $\varphi_t(x)\coloneqq\mathbb{E}_{\mathbb{W}_\varepsilon}[g(X_1)\mid X_t=x]$；对一切 $t\in(0,1)$，高斯热核的处处严格正性与光滑性保证 $\varphi_t\in C^\infty({\mathbb{R}}^d)$ 处处严格为正，并由 Kolmogorov 后向方程满足 $\partial_t\varphi_t + \frac{\varepsilon}{2}\Delta\varphi_t = 0$。对称地，令初值非负测度 $\widehat{\varphi}_0(\mathrm{d} x) \coloneqq f(x)\,\mu_0(\mathrm{d} x)$ 并经热半群前推得 $\widehat{\varphi}_t(x) \coloneqq \int_{{\mathbb{R}}^d} p_{\varepsilon t}(x\mid z)\,\widehat{\varphi}_0(\mathrm{d} z)$，则对一切 $t\in(0,1)$ 有 $\widehat{\varphi}_t\in C^\infty({\mathbb{R}}^d)$ 处处严格为正且满足正向热方程 $\partial_t\widehat{\varphi}_t - \frac{\varepsilon}{2}\Delta\widehat{\varphi}_t = 0$。内部平滑可由端点卷积在至少一点有限推出，因更短时间的高斯核及其各阶导数在局部一致受该端点高斯核的常数倍控制。两端不作全空间光滑断言，直接核验边缘即得测度等式 $\varphi_0\,\widehat{\varphi}_0 = \mu_0$ 与几乎处处密度等式 $\varphi_1\widehat{\varphi}_1 = \frac{\mathrm{d}\mu_1}{\mathrm{d} x}$。在内部时刻 $t\in(0,1)$，由路径密度分解，$0<s<t<1$ 的正向转移核为 $p_{\varepsilon(t-s)}(y\mid x)\varphi_t(y)/\varphi_s(x)$，对测试函数展开到一阶并用反向热方程即得漂移 $\varepsilon\nabla\log\varphi_s$ 与扩散系数 $\sqrt\varepsilon$。再检验乘积密度 $p_t^* = \varphi_t\widehat{\varphi}_t > 0$ 满足正向受控 SDE 的 Fokker–Planck 方程：利用 $p_t^*\nabla\log\varphi_t = \widehat{\varphi}_t\nabla\varphi_t$ 与乘积求导，

$$
\begin{aligned}
-\operatorname{div}\bigl(p_t^*\cdot\varepsilon\nabla\log\varphi_t\bigr) + \frac{\varepsilon}{2}\Delta(\varphi_t\widehat{\varphi}_t)
  &= -\varepsilon\bigl(\langle\nabla\widehat{\varphi}_t,\nabla\varphi_t\rangle + \widehat{\varphi}_t\Delta\varphi_t\bigr) \\
  &\quad + \frac{\varepsilon}{2}\bigl(\widehat{\varphi}_t\Delta\varphi_t + 2\langle\nabla\varphi_t,\nabla\widehat{\varphi}_t\rangle + \varphi_t\Delta\widehat{\varphi}_t\bigr) \\
  &= -\frac{\varepsilon}{2}\widehat{\varphi}_t\Delta\varphi_t + \frac{\varepsilon}{2}\varphi_t\Delta\widehat{\varphi}_t
   = \partial_t(\varphi_t\widehat{\varphi}_t).
\end{aligned}
$$

且由 $\nabla\log p_t^* = \nabla\log\varphi_t + \nabla\log\widehat{\varphi}_t$，对反向转移核 $p_{\varepsilon(t-s)}(x\mid y)\widehat{\varphi}_s(x)/\widehat{\varphi}_t(y)$ 同样展开，换回递减的时间记号，得反向漂移为 $\varepsilon\nabla\log\varphi_t - \varepsilon\nabla\log p_t^* = -\varepsilon\nabla\log\widehat{\varphi}_t$。

(3) 对奇数步半桥，分解 $\mathrm{KL}(\mathbb{Q}\Vert\mathbb{P}^{(2k)}) = \mathrm{KL}(\mathbb{Q}_1\Vert\mathbb{P}^{(2k)}_1) + \mathbb{E}_{\mathbb{Q}_1}[\mathrm{KL}(\mathbb{Q}_{\cdot\mid 1}\Vert\mathbb{P}^{(2k)}_{\cdot\mid 1})]$ 可见唯一极小点满足 $\frac{\mathrm{d}\mathbb{P}^{(2k+1)}}{\mathrm{d}\mathbb{P}^{(2k)}}(\omega) = \frac{\mathrm{d}\mu_1}{\mathrm{d}\mathbb{P}^{(2k)}_1}(X_1)$，即保持 $\mathbb{P}^{(2k)}$ 的反向条件路径不变而将终态重置为 $\mu_1$（对应反演 $\mathbb{P}^{(2k)}$ 的正向 SDE）；偶数步对称地保持正向路径并重置初态为 $\mu_0$。因为 $\mathbb{P}^*$ 与 $\mathbb{P}^{(2k+1)}$ 共享同一终态边缘 $\mu_1$，直接展开对数似然比：

$$
\begin{aligned}
\mathrm{KL}(\mathbb{P}^*\Vert\mathbb{P}^{(2k)}) - \mathrm{KL}(\mathbb{P}^*\Vert\mathbb{P}^{(2k+1)})
  &= \mathbb{E}_{\mathbb{P}^*}\!\left[\log\frac{\mathrm{d}\mu_1}{\mathrm{d}\mathbb{P}^{(2k)}_1}(X_1)\right] \\
  &= \mathrm{KL}(\mu_1\Vert\mathbb{P}^{(2k)}_1)
   = \mathrm{KL}(\mathbb{P}^{(2k+1)}\Vert\mathbb{P}^{(2k)}),
\end{aligned}
$$

偶数步同理即证 (16.30)。在紧支集上热核 $p_\varepsilon(x,y)$ 上下界一致正，由命题 16.15 的 Birkhoff 射影收缩即得 IPF 指数收敛。
最后，给任一二次最优耦合的两个坐标分别作有限分区，在每个积块上保留其质量、改用两边缘在对应区间的条件分布之积。这样得到的耦合相对乘积测度有有限 KL，且选取均方量化误差趋零的分区即可使代价趋于最优值。先固定分区令 $\varepsilon\downarrow0$，再细化分区，由极小性与 KL 非负性知 $\pi^*$ 的二次代价趋于最优值。耦合集弱紧，且 $\mu_1$ 绝对连续，交换两端应用 Brenier 定理得二次最优耦合唯一，故耦合弱收敛。给定两端的路径为直线插值加 $\sqrt\varepsilon$ 倍标准布朗桥，因而路径分布也弱收敛至相应直线插值的分布。 $\blacksquare$

#### 例 16.22（平稳 Ornstein–Uhlenbeck 过程的时间反演检验）

取正向 SDE $\mathrm{d} X_t = -X_t\,\mathrm{d} t + \sqrt{2}\,\mathrm{d} W_t$（即 $f(x,t)=-x,\,g(t)=\sqrt{2}$），初值 $X_0\sim\mathcal{N}(0,1)$。其显式解 $X_t = e^{-t}X_0 + \sqrt{2}\int_0^t e^{-(t-s)}\,\mathrm{d} W_s$ 在任意时刻保持平稳标准正态 $p_t=\mathcal{N}(0,1)$，故精确得分为 $\nabla\log p_t(x)=-x$。代入定理 16.16：

- 在倒计时时钟 $s=T-t$ 下，反向 SDE 漂移为 $-(-x) + 2(-x) = -x$，与正向过程同分布（体现时间可逆性），间隔 $1$ 单位时间的自协方差为 $\operatorname{Cov}(X_0,X_1)=e^{-1}$；
- 概率流 ODE 速度则为 $\tilde{f}(x,t)=-x - \frac{1}{2}\cdot 2(-x) = 0$，所有粒子原地静止，边缘仍处处为 $\mathcal{N}(0,1)$，但跨时自协方差变为 $1$。这警示我们：概率流 ODE 仅保证*单时刻边缘分布*与扩散一致，而路径相关性与终端耦合结构截然不同。




**表 16.1：静态传输、熵正则传输与连续时间生成动力学核心范式对比**


| 范式 | 核心数学对象 | 求解 / 训练机制 | 主要优势与局限 |
| --- | --- | --- | --- |
| 静态 OT / LP | 最优耦合 $\pi^*$、Brenier 映射 | 线性规划、单调重排 | 精确几何距离；高维 $O(n^3)$ 难扩展 |
| 熵正则 Sinkhorn | $P^*=\operatorname{diag}(u)K\operatorname{diag}(v)$、$S_\varepsilon$ | 对数域交替缩放 | 每轮 $O(n^2)$ 线性收敛，总开销视 $\varepsilon$ 与精度而定；须去偏防方差坍缩 |
| 反向扩散 SDE | 得分 $\nabla\log p_t$、反向漂移 | 去噪得分匹配 | 生成多样稳健；需多步随机离散 |
| 条件流匹配 | 边际速度 $\mathbb{E}[u_t(\cdot\mid Z)\mid X_t]$ | 回归 $X_1-X_0$ + ODE | 可用直线条件路径训练；无需前向加噪至高斯 |
| 随机插值 | $I(t,X_0,X_1)+\gamma(t)Z$ | 联合回归 $b_t$ 与 $s_t$ | 统一扩散与流匹配；自由调节 $\varepsilon(t)$ |
| Schrödinger 桥 | 路径 $\mathrm{KL}(\mathbb{Q}\\|\mathbb{W}_\varepsilon)$ | IPF / 动态 Sinkhorn 迭代 | 兼顾可行的端点约束与随机最优路径 |

## 16.4 数值实验：对数域 Sinkhorn、Wasserstein 重心与生成采样

本节用纯 Python（NumPy 与 SciPy，固定随机种子）构建三组端到端数值实验，验证本章核心定理与反例：

1. **对数域稳定 Sinkhorn、LP 核对与去偏反例**：在离散传输问题上验证对数域 Sinkhorn 随 $\varepsilon\downarrow 0$ 收敛至 `scipy.optimize.linprog` 精确解，并实测验证 $\mu=\frac{1}{2}\delta_0+\frac{1}{2}\delta_1$ 在 $\varepsilon=1$ 时的自传输正偏差 $\mathrm{OT}_1(\mu,\mu) > \mathrm{OT}_1(\mu,\delta_{1/2})$ 及去偏 Sinkhorn 散度 $S_1$ 的精确修复；
2. **2D 离散云的 Wasserstein 重心插值**：对两组分离的二维点云求最优耦合，沿 McCann 位移插值 $(1-t)x_i + t y_j$ 计算 $t=0.5$ 重心，定量对比位移插值与欧氏线性混合的横向方差；
3. **2D 混合高斯的条件流匹配与反向 OU 扩散采样**：分别用纯 NumPy 训练两层神经速度场（CFM）与闭式得分驱动的反向 OU SDE / 概率流 ODE，从标准高斯先验生成双峰二维混合目标分布并校验样本二阶矩和右半平面占比。

### 对数域 Sinkhorn、2D 位移重心、CFM 与反向 OU 扩散采样

```python
import numpy as np
from scipy.optimize import linprog, linear_sum_assignment
from scipy.special import logsumexp

rng = np.random.default_rng(17)

# 1. 对数域稳定 Sinkhorn 与 LP 精确解及去偏反例检验
def log_sinkhorn(a, b, C, eps, iters=600):
    la, lb = np.log(a), np.log(b)
    f = np.zeros_like(a)
    g = np.zeros_like(b)
    for _ in range(iters):
        f = eps * (la - logsumexp((g[None, :] - C) / eps, 1))
        g = eps * (lb - logsumexp((f[:, None] - C) / eps, 0))
    lp = (f[:, None] + g[None, :] - C) / eps
    P = np.exp(lp)
    kl = np.sum(P * (lp - la[:, None] - lb[None, :]))
    raw_c = float(np.sum(P * C))
    return P, raw_c, float(raw_c + eps * kl)

x1 = np.array([0.0, 0.3, 0.7, 1.0])
y1 = np.array([0.1, 0.4, 0.8, 1.1])
a1 = np.array([0.25, 0.30, 0.25, 0.20])
b1 = np.array([0.15, 0.25, 0.35, 0.25])
C1 = (x1[:, None] - y1[None, :]) ** 2
n = len(a1)
A_eq = np.vstack([np.kron(np.eye(n), np.ones((1, n))),
                  np.kron(np.ones((1, n)), np.eye(n))])
w2_lp = float(linprog(C1.ravel(), A_eq=A_eq,
                      b_eq=np.r_[a1, b1]).fun)
for eps in (0.20, 0.05, 0.01):
    P, raw, _ = log_sinkhorn(a1, b1, C1, eps, iters=1500)
    m_err = max(np.max(np.abs(P.sum(1) - a1)),
                np.max(np.abs(P.sum(0) - b1)))
    print(f"eps={eps:4.2f} raw={raw:.5f} LP={w2_lp:.5f} "
          f"err={m_err:.1e}")
assert abs(raw - w2_lp) < 1e-3 and m_err < 1e-12

# 反例: 两点分布自传输偏差 vs 去偏 Sinkhorn 散度
mu, d1 = np.array([0.5, 0.5]), np.array([1.0])
C_s = np.array([[0.0, 1.0], [1.0, 0.0]])
_, _, ot_mm = log_sinkhorn(mu, mu, C_s, 1.0)
_, _, ot_md = log_sinkhorn(mu, d1, np.full((2, 1), 0.25), 1.0)
_, _, ot_dd = log_sinkhorn(d1, d1, np.zeros((1, 1)), 1.0)
s_mm, s_md = ot_mm - ot_mm, ot_md - 0.5 * (ot_mm + ot_dd)
print(f"Bias eps=1: OT(m,m)={ot_mm:.4f} "
      f"> OT(m,d)={ot_md:.4f}")
print(f"Debiased S: S(m,m)={s_mm:.1e}  S(m,d)={s_md:.4f}")
assert ot_mm > ot_md and abs(s_mm) < 1e-12 and s_md > 0.05

# 2. 2D 离散点云 Wasserstein 重心插值 vs 线性混合
m = 40
X0 = rng.normal([-2.0, 0.0], 0.3, size=(m, 2))
X1 = rng.normal([2.0, 0.0], 0.3, size=(m, 2))
u_w = np.full(m, 1.0 / m)
C2 = np.sum((X0[:, None, :] - X1[None, :, :]) ** 2, axis=-1)
# 等权点云的最优耦合可由最小代价指派给出
rows, cols = linear_sum_assignment(C2)
P2 = np.zeros_like(C2)
P2[rows, cols] = u_w
mid = 0.5 * (X0[:, None, :] + X1[None, :, :]).reshape(-1, 2)
w_m = P2.ravel()
w_varx = float(w_m @ ((mid[:, 0] - w_m @ mid[:, 0]) ** 2))
l_varx = float(np.var(np.vstack([X0, X1])[:, 0]))
print(f"2D Barycenter t=0.5: W2_var={w_varx:.4f} "
      f"lin={l_varx:.4f}")
assert w_varx < 0.25 and l_varx > 3.5

# 3. 2D 混合高斯: CFM 神经流 vs 反向 OU 扩散与概率流 ODE
mus, s0, H = np.array([[-2.0, 0.0], [2.0, 0.0]]), 0.3, 48
W1, b1 = rng.normal(0.0, 0.5, (3, H)), np.zeros(H)
W2, b2 = rng.normal(0.0, 0.2, (H, 2)), np.zeros(2)
params = [W1, b1, W2, b2]
ms = [np.zeros_like(p) for p in params]
vs = [np.zeros_like(p) for p in params]
for step in range(1, 701):
    z0 = rng.normal(size=(256, 2))
    idx = rng.integers(0, 2, 256)
    z1 = mus[idx] + rng.normal(0.0, s0, (256, 2))
    t = rng.uniform(0.0, 1.0, (256, 1))
    inp = np.hstack([(1.0 - t) * z0 + t * z1, t])
    h = np.tanh(inp @ W1 + b1)
    diff = (h @ W2 + b2 - (z1 - z0)) / 256.0
    dh = (diff @ W2.T) * (1.0 - h * h)
    grads = [inp.T @ dh, dh.sum(0), h.T @ diff, diff.sum(0)]
    for k, (p, g) in enumerate(zip(params, grads)):
        ms[k] = 0.9 * ms[k] + 0.1 * g
        vs[k] = 0.999 * vs[k] + 0.001 * g * g
        mh = ms[k] / (1.0 - 0.9 ** step)
        vh = vs[k] / (1.0 - 0.999 ** step)
        p -= 0.015 * mh / (np.sqrt(vh) + 1e-8)

def vel(x, tv):
    t_col = np.full((len(x), 1), tv)
    return np.tanh(np.hstack([x, t_col]) @ W1 + b1) @ W2 + b2
N_gen, dt_c = 800, 1.0 / 40
x_cfm = rng.normal(size=(N_gen, 2))
for i in range(40):
    t0 = i * dt_c
    k1 = vel(x_cfm, t0)
    k2 = vel(x_cfm + 0.5 * dt_c * k1, t0 + 0.5 * dt_c)
    k3 = vel(x_cfm + 0.5 * dt_c * k2, t0 + 0.5 * dt_c)
    k4 = vel(x_cfm + dt_c * k3, t0 + dt_c)
    x_cfm += (dt_c / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)

# 精确混合高斯得分驱动的反向 OU SDE 与概率流 ODE (T=3 -> 0)
def ou_score(x, tv):
    et = np.exp(-tv)
    vt = (et * s0) ** 2 + (1.0 - et * et)
    d0, d1 = et * mus[0] - x, et * mus[1] - x
    l0 = -0.5 * np.sum(d0 * d0, 1) / vt
    l1 = -0.5 * np.sum(d1 * d1, 1) / vt
    lm = np.maximum(l0, l1)
    w0, w1 = np.exp(l0 - lm), np.exp(l1 - lm)
    p0 = (w0 / (w0 + w1))[:, None]
    return (p0 * d0 + (1.0 - p0) * d1) / vt

T_end, steps = 3.0, 150
dt_s = T_end / steps
x_sde = rng.normal(size=(N_gen, 2))
x_ode = x_sde.copy()
for i in range(steps):
    tn = T_end - i * dt_s
    x_sde += (x_sde + 2.0 * ou_score(x_sde, tn)) * dt_s
    x_sde += np.sqrt(2.0 * dt_s) * rng.normal(
        size=x_sde.shape)
    x_ode += (x_ode + ou_score(x_ode, tn)) * dt_s

for tag, pts in (("CFM", x_cfm), ("SDE", x_sde),
                 ("ODE", x_ode)):
    ex2 = float(np.mean(pts[:, 0] ** 2))
    ey2 = float(np.mean(pts[:, 1] ** 2))
    pos = float(np.mean(pts[:, 0] > 0.0))
    print(f"{tag}: E[x^2]={ex2:.2f} E[y^2]={ey2:.2f} "
          f"P(x>0)={pos:.2f}")
    assert 3.4 < ex2 < 4.8 and 0.04 < ey2 < 0.22
    assert 0.42 < pos < 0.58
```

**实际运行输出与解读**：

```text
eps=0.20 raw=0.11869 LP=0.06850 err=5.6e-17
eps=0.05 raw=0.07253 LP=0.06850 err=1.9e-16
eps=0.01 raw=0.06850 LP=0.06850 err=8.0e-16
Bias eps=1: OT(m,m)=0.3799 > OT(m,d)=0.2500
Debiased S: S(m,m)=0.0e+00  S(m,d)=0.0601
2D Barycenter t=0.5: W2_var=0.0816 lin=4.5541
CFM: E[x^2]=4.20 E[y^2]=0.09 P(x>0)=0.49
SDE: E[x^2]=4.05 E[y^2]=0.12 P(x>0)=0.49
ODE: E[x^2]=4.09 E[y^2]=0.11 P(x>0)=0.56
```

实验输出从三方面验证了本章理论：(1) 在离散传输上，对数域稳定 Sinkhorn 保持 $10^{-16}$ 量级边缘精度，且随正则参数从 $0.20$ 降至 $0.01$，原始传输成本由 $0.11869$ 单调收敛至线性规划精确解 $0.06850$；在两点均匀分布自传输反例中，$\varepsilon=1$ 时 $\mathrm{OT}_1(\mu,\mu)=0.3799 > \mathrm{OT}_1(\mu,\delta_{1/2})=0.2500$（与警示盒精确公式 $\log\frac{2}{1+e^{-1}}\approx 0.3799$ 完全一致），而去偏 Sinkhorn 散度精确恢复 $S_1(\mu,\mu)=0$ 且 $S_1(\mu,\delta_{1/2})=0.0601>0$。(2) 在二维点云插值中，中点 $t=0.5$ 的 Wasserstein 重心横向方差仅 $0.0816$，远低于欧氏线性混合的双峰方差 $4.5541$。(3) 在二维混合高斯生成任务中，CFM（$\mathbb{E}[x^2]=4.20,\,\mathbb{E}[y^2]=0.09$）、反向 OU SDE（$4.05,\,0.12$）与概率流 ODE（$4.09,\,0.11$）的横向二阶矩接近理论值 $4.09$。纵向二阶矩的目标为 $0.09$，SDE 和 ODE 分别偏高约 $33\%$ 和 $22\%$，右半平面占比依次为 $0.49,0.49,0.56$。除有限样本波动外，反向 OU 实验还包含时间离散误差及用标准高斯代替 $p_3$ 的初始误差。

> [!NOTE] 多维视角与跨卷贯通：从对偶线性规划到几何流形与随机生成
> 本章将几何、分析、优化与随机微分方程结合在一起：
>
> 1. **分析与几何接口**：定理 16.3 的 Kantorovich 对偶是卷三第 5 章测度弱紧性与本卷第 11 章 Fenchel–Rockafellar 凸对偶在概率空间上的范例；定理 16.5 与 Otto 演算则直接对接卷五第 7 章的 Ricci 曲率合成理论（Lott–Sturm–Villani 位移凸性）。
> 2. **数值计算与采样接口**：对数域 Sinkhorn 依赖第 1 章的 Log-Sum-Exp 平移防护规避小 $\varepsilon$ 下溢；命题 16.11 将第 15 章的过阻尼 Langevin 采样重释为相对熵的 Wasserstein 梯度流，其梯度耗散率正是卷七第 5 章的 Fisher 信息。
> 3. **生成建模接口**：反向扩散 SDE、概率流 ODE、条件流匹配（CFM）、随机插值与 Schrödinger 桥 IPF 揭示了连续性方程、条件期望正交投影（卷七第 2 章）与信息几何勾股投影（卷七第 5 章）的深层耦合，并将直接支撑第 17 章平均场神经网络与神经算子的数学分析。

## 本章习题

1. **16.1** **[基础]**  计算 $\mu=\delta_0$ 与 $\nu=\frac{1}{2}\delta_{-1}+\frac{1}{2}\delta_1$ 之间的 $W_2(\mu,\nu)$ 与 $W_1(\mu,\nu)$，并说明为何该问题不存在 Monge 最优映射；再运用定理 16.4 推导两个一维高斯分布 $\mathcal{N}(m_0,\sigma_0^2)$ 与 $\mathcal{N}(m_1,\sigma_1^2)$ 的 $W_2$ 闭式解。
2. **16.2** **[基础]**  设 $\mu_0=\mathcal{N}(-m,\sigma^2),\,\mu_1=\mathcal{N}(m,\sigma^2)$（$m>0,\sigma>0$）。分别写出 $t\in[0,1]$ 处的 McCann 位移插值 $\mu_t$ 与欧氏线性混合 $\nu_t=(1-t)\mu_0+t\mu_1$，计算两者在任意时刻 $t$ 的均值与方差并比较中点 $t=1/2$ 的几何形态。
3. **16.3** **[进阶]**  分别用（a）Kantorovich–Rubinstein 对偶定理 16.3 与（b）耦合上的 Jensen 不等式，证明对任意 $\mu,\nu\in\mathcal{P}_1({\mathbb{R}}^d)$ 皆有 $\|\mathbb{E}_\mu[X]-\mathbb{E}_\nu[Y]\|_2 \le W_1(\mu,\nu)$；进一步证明在 $d=1$ 时取等号的充要条件是两累积分布函数互不交叉（即 $F_\mu\le F_\nu$ 处处成立或 $F_\nu\le F_\mu$ 处处成立）。
4. **16.4** **[进阶]**  设独立随机变量 $X_0,X_1\sim\mathcal{N}(0,1)$，构造直线条件插值 $X_t=(1-t)X_0+t X_1$（$t\in[0,1]$）。求边际化流匹配速度场 $u_t(x)=\mathbb{E}[X_1-X_0\mid X_t=x]$，显式求解常微分方程 $\dot{y}_t = u_t(y_t)$（初值 $Y_0\sim\mathcal{N}(0,1)$），并解释为何 $(Y_0,Y_1)$ 与 $(X_0,X_1)$ 在每一时刻边缘分布完全相同，终端相关系数却分别为 $1$ 与 $0$。
5. **16.5** **[挑战]**  对熵正则最优计划 $P^*=\operatorname{diag}(u)K\operatorname{diag}(v)$（$K_{ij}=e^{-C_{ij}/\varepsilon}$），证明其满足对数交叉比充要条件：对任意行 $i,j$ 与列 $k,\ell$ 有 $\log\frac{P_{ik}^* P_{j\ell}^*}{P_{i\ell}^* P_{jk}^*} = -\frac{1}{\varepsilon}(C_{ik}+C_{j\ell}-C_{i\ell}-C_{jk})$。进而对两点均匀分布 $\mu=\frac{1}{2}\delta_0+\frac{1}{2}\delta_1$ 与二次代价 $c(x,y)=(x-y)^2$，严格证明：(i) $\mathrm{OT}_\varepsilon(\mu,\mu) = \varepsilon\log\frac{2}{1+e^{-1/\varepsilon}}$；(ii) 存在唯一阈值 $\varepsilon_0>0$ 使当 $\varepsilon>\varepsilon_0$ 时 $\mathrm{OT}_\varepsilon(\mu,\mu) > \mathrm{OT}_\varepsilon(\mu,\delta_{1/2})$；(iii) 对一切 $\varepsilon>0$ 恒有去偏散度 $S_\varepsilon(\mu,\delta_{1/2}) > 0$。
6. **16.6** **[编程]**  编写自包含 Python 程序，在 $8\times 8$ 随机欧氏平方代价矩阵上验证命题 16.15 的 Sinkhorn 全局线性收敛：分别在 $\varepsilon\in\{0.6, 0.25, 0.10\}$ 下记录迭代的 Hilbert 射影距离 $d_H(u^{(\ell)}, u^*)$、边缘残差 $\|P^{(\ell)}\mathbf{1}-a\|_1$ 以及对数交叉比最优性残差，拟合经验每步收缩率并与理论 Birkhoff 上界 $\lambda(K)^2$ 对比。
