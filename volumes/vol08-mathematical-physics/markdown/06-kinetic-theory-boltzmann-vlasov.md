# 第 6 章 动理学理论：Boltzmann/Landau/Vlasov 方程与 H-定理

> [!TIP] 以相空间介观分布函数架通微观粒子力学与宏观流体方程
> 微观力学以 $N \sim 10^{23}$ 个粒子的可逆 Hamilton 方程（第 1 章）描述气体与等离子体，宏观流体力学则以少数连续场（密度、速度、温度）满足的 Euler 与 Navier–Stokes 方程（第 4 章）刻画宏观流动。Hilbert 第六问题追问如何从微观力学公理化导出宏观流体力学，而**动理学理论**（kinetic theory）以单粒子相空间分布函数 $f(t,x,v)$ 架起两者之间的介观桥梁。
>
> 在短程稀薄碰撞标度下，由 $N$-体 Liouville 方程经 BBGKY 层级在 Boltzmann–Grad 极限导出非线性 Boltzmann 方程（Lanford 定理），其 H-定理揭示了不可逆时间箭头如何自初始分子混沌假设涌现；小角度放牧碰撞极限导出 Landau–Fokker–Planck 算子，空间齐次三维库仑情形下 Fisher 信息单调性排除了有限时间爆破，而退化扩散与输运的交换子结构（亚热化）给出全相空间指数弛豫；当 Knudsen 数趋零时，Hilbert、Chapman–Enskog 展开与 Bardos–Golse–Levermore 项目依次导出可压 Euler 与不可压 Navier–Stokes–Fourier 方程。在长程弱耦合平均场标度下，对正则力核可依 Wasserstein 稳定性证明经验测度收敛至无碰撞 Vlasov 方程，并在严格守恒熵的前提下借助相空间丝化展现 Landau 阻尼。

## 6.1 BBGKY 层级、Boltzmann 方程与 Lanford 定理

考虑 $d \ge 2$ 维空间 $\Omega = {\mathbb{R}}^d$（或环面 ${\mathbb{T}}^d$）中 $N$ 个直径为 $\varepsilon > 0$ 的全同弹性硬球，相空间构型域为 $\mathcal{D}_N^\varepsilon \coloneqq \{(X_N,V_N)\in(\Omega\times{\mathbb{R}}^d)^N : |x_i-x_j|>\varepsilon,\ \forall i\neq j\}$，其中 $Z_N=(z_1,\dots,z_N),\,z_i=(x_i,v_i)$。对称联合密度 $F_N(t,Z_N)$ 在 $\mathcal{D}_N^\varepsilon$ 内满足 Liouville 方程 $\partial_t F_N + \sum_{i=1}^N v_i\cdot\nabla_{x_i} F_N = 0$，在接触边界 $|x_i-x_j|=\varepsilon$（法向 $\nu \coloneqq (x_i-x_j)/\varepsilon\in\mathbb{S}^{d-1}$）上满足镜面反射连续性 $F_N(t,Z_N')=F_N(t,Z_N)$，反射速度为

$$
v_i' \coloneqq v_i - \bigl((v_i-v_j)\cdot\nu\bigr)\nu,
  \qquad
  v_j' \coloneqq v_j + \bigl((v_i-v_j)\cdot\nu\bigr)\nu.
$$

对 $1\le s\le N$，定义**$s$-体边缘分布** $f_N^{(s)}(t,Z_s)\coloneqq \int F_N(t,Z_s,z_{s+1},\dots,z_N)\,\mathrm{d} z_{s+1}\cdots\mathrm{d} z_N$。对 Liouville 方程积分并由散度定理处理排除球面 $|x_i-x_{s+1}|=\varepsilon$ 上的边界项，即得**BBGKY 层级**（BBGKY hierarchy）：

$$
\bigl(\partial_t + \mathcal{T}_s^\varepsilon\bigr) f_N^{(s)}
  = (N - s)\varepsilon^{d-1}\,\mathcal{C}_{s,s+1}^\varepsilon f_N^{(s+1)}, \tag{6.1}
$$

其中 $\mathcal{T}_s^\varepsilon$ 为 $s$-体硬球自由流与内部反射生成元，碰撞算子按出射半球与入射半球拆分为

$$
\begin{aligned}
\bigl(\mathcal{C}_{s,s+1}^\varepsilon f_N^{(s+1)}\bigr)(Z_s)
  &\coloneqq \sum_{i=1}^s \int_{\mathbb{S}^{d-1}\times{\mathbb{R}}^d} \bigl((v_{s+1}-v_i)\cdot\nu\bigr)_+ \\
  &\quad \times\Bigl[f_N^{(s+1)}(Z_s^{i,\prime}, x_i+\varepsilon\nu, v_{s+1}') \\
  &\qquad - f_N^{(s+1)}(Z_s, x_i-\varepsilon\nu, v_{s+1})\Bigr]\mathrm{d}\nu\,\mathrm{d} v_{s+1}.
\end{aligned}
$$

保持平均自由程倒数 $\ell^{-1}$ 有限的极限标度

$$
N\to\infty,\quad \varepsilon\to 0,\quad N\varepsilon^{d-1}\to\ell^{-1}\in(0,+\infty)
  \quad(\text{体积分数 } N\varepsilon^d\to 0) \tag{6.2}
$$

称为**Boltzmann–Grad 极限**（Boltzmann–Grad limit）。当 $s=1$ 且碰撞前 $f_N^{(2)}$ 因子化为 $f\otimes f$（**分子混沌假设**（molecular chaos））时，(6.1) 形式封闭为单粒子 Boltzmann 方程。

> [!NOTE] 定义 6.1（Boltzmann 方程、碰撞核与软/硬势分类）
> 弹性二体碰撞 $(v,v_*)\mapsto(v',v_*')$ 保持动量 $v'+v_*'=v+v_*$ 与能量 $|v'|^2+|v_*'|^2=|v|^2+|v_*|^2$，由单位向量 $\sigma\in\mathbb{S}^{d-1}$ 参数化为
>
> $$
> v' = \frac{v+v_*}{2} + \frac{|v-v_*|}{2}\sigma,
>   \qquad
>   v_*' = \frac{v+v_*}{2} - \frac{|v-v_*|}{2}\sigma, \tag{6.3}
> $$
>
> 偏转角 $\theta\in[0,\pi]$ 满足 $\cos\theta \coloneqq \frac{v-v_*}{|v-v_*|}\cdot\sigma$。给定非负**碰撞核**（collision kernel）$B(|v-v_*|,\cos\theta)$，**Boltzmann 碰撞算子**与**Boltzmann 方程**定义为
>
> $$
> \partial_t f + v\cdot\nabla_x f = Q(f,f),
>   \quad
>   Q(f,g)(v) \coloneqq \int_{{\mathbb{R}}^d\times\mathbb{S}^{d-1}} B\,(f'g_*' - f g_*)\,\mathrm{d}\sigma\,\mathrm{d} v_*, \tag{6.4}
> $$
>
> 其中 $f'=f(v'),\,g_*'=g(v_*')$。三维逆幂排斥势 $\psi(r)=\psi_0 r^{-(s-1)}$（$s>1$）诱导分离核 $B(|z|,\cos\theta)=|z|^\gamma b(\cos\theta)$，其中 $\gamma=\frac{s-5}{s-1}$ 且 $b(\cos\theta)\sim\theta^{-2-\frac{2}{s-1}}$（$\theta\to 0^+$）。据此分为：(1) **硬球**（hard spheres），$\gamma=1,\,b=\mathrm{const}$；(2) **硬势**（hard potentials），$\gamma>0$（$s>5$）；(3) **Maxwell 分子**（Maxwell molecules），$\gamma=0$（$s=5$）；(4) **软势**（soft potentials），$\gamma<0$（$2<s<5$，临界值 $\gamma=-3,s=2$ 对应库仑势）。若施加可积条件 $\int_{\mathbb{S}^{d-1}} b(\cos\theta)\,\mathrm{d}\sigma < \infty$，称**Grad 角截断**（Grad angular cutoff），此时 $Q = Q^+ - Q^-$ 可拆为增益与损失项；无截断核则因小角奇性附带分数阶速度正则化效应。

> [!IMPORTANT] 定理 6.2（Lanford 短时收敛定理）
> 设连续概率密度初值 $f_0(x,v)\le C_0 e^{-\beta|v|^2/2}$（$C_0,\beta>0$）。在标度 (6.2) 下，设对称硬球初态满足一致界 $f_N^{(s)}(0,Z_s)\le C_0^s\exp(-\frac{\beta}{2}\sum_{i=1}^s|v_i|^2)$ 及**初始分子混沌**：对每个固定 $s\ge 1$，$f_N^{(s)}(0)\to f_0^{\otimes s}$ 在 $\mathcal{D}_s^0$ 的任意紧集上一致成立。则存在显式正时间 $t_0>0$（约五分之一平均自由时间），使在 $[0,t_0]$ 上对一切固定 $s\ge 1$，$f_N^{(s)}(t)$ 在重碰撞零测集外局部一致（且弱测度）收敛至 $f(t)^{\otimes s}$，其中 $f(t)$ 为碰撞算子带系数 $\ell^{-1}$ 的硬球 Boltzmann 方程以 $f_0$ 为初值的唯一温和解。

**证明概要（BBGKY 树展开与时间箭头的涌现）.** 记 $\mathbf{S}_s^\varepsilon(t)$ 为 $s$-体硬球流算子，对 (6.1) 反复应用 Duhamel 公式得树展开

$$
\begin{aligned}
f_N^{(s)}(t)
  &= \sum_{n=0}^{N-s} \alpha_{N,s,n} \int_{0\le t_n\le\cdots\le t_1\le t}
  \mathbf{S}_s^\varepsilon(t-t_1)\,\mathcal{C}_{s,s+1}^\varepsilon \\
  &\quad \cdots \mathcal{C}_{s+n-1,s+n}^\varepsilon \mathbf{S}_{s+n}^\varepsilon(t_n)
  f_N^{(s+n)}(0)\,\mathrm{d} t_1\cdots\mathrm{d} t_n,
\end{aligned}
$$

其中 $\alpha_{N,s,n} \coloneqq \frac{(N-s)!}{(N-s-n)!}\varepsilon^{n(d-1)}\to\ell^{-n}$。将其与极限 Boltzmann 层级展开 $\sum_{n\ge 0} I_n^{(s)}(t)$ 逐项比对：(1) **加权范数级数收敛**：在指数速度加权范数 $\|\cdot\|_{\beta,s}$ 下，每次碰撞算子产生 $m$ 项求和及线性因子 $|v_i-v_{m+1}|$，通过微调 $\beta\mapsto\beta-\delta\beta$ 吸收速度增长，并对每个新增速度积分（每步产生 $\beta^{-d/2}$ 因子），结合 $n$ 重单形积分得

$$
\|I_{n,N}^{(s)}(t)\|_{\beta/2, s}
  \le \bigl(C_d \ell^{-1} C_0 \beta^{-(d+1)/2} t\bigr)^n \frac{(s+n)!}{s!\,n!}\,C_0^s,
$$

故当 $t < t_0 \coloneqq (4 C_d \ell^{-1} C_0 \beta^{-(d+1)/2})^{-1}$ 时级数对 $N,\varepsilon$ 一致绝对收敛。(2) **伪轨迹与重碰撞消去**：每一展开项对应一棵 $n$-节点碰撞树及反向追踪的**伪轨迹**（pseudo-trajectory）。对固定终端构型 $Z_s$，演化中出现非指定粒子对发生**重碰撞**（recollision）的相空间坏集测度随 $\varepsilon\to 0$ 趋零；在坏集之外硬球伪轨迹逐点收敛至极限伪轨迹，由初始混沌立得逐项收敛。

微观硬球动力学严格时间可逆；在 $[-t_0,0]$ 上同样可证收敛，但极限方程右端变为 $-Q(f,f)$。时间箭头源于 $t=0$ 处的初始分子混沌假设：对 $t>0$ 碰撞前粒子因子化成立，而碰撞后粒子间已在零测重碰撞集中形成精密关联；若在 $t>0$ 突然反转全部速度，新初态不再满足初始混沌，系统将沿重碰撞轨迹精确回退。 $\blacksquare$

> [!IMPORTANT] 引理 6.3（碰撞算子的弱形式对称化与碰撞不变量）
> 设 $B(|v-v_*|,\cos\theta)>0$，$f\ge 0$ 快速衰减。对任意多项式增长连续函数 $\varphi(v)$，在下列积分绝对收敛时（奇异核可先截断，再在极限存在时去掉截断）成立四重对称恒等式：
>
> $$
> \begin{aligned}
>   &\int_{{\mathbb{R}}^d} Q(f,f)(v)\,\varphi(v)\,\mathrm{d} v \\
>   &\quad = \frac{1}{4}\int_{{\mathbb{R}}^{2d}\times\mathbb{S}^{d-1}}
>   B\,(f'f_*' - ff_*)\bigl(\varphi + \varphi_* - \varphi' - \varphi_*'\bigr)\,\mathrm{d}\sigma\,\mathrm{d} v_*\,\mathrm{d} v.
> \end{aligned} \tag{6.5}
> $$
>
> 进一步，连续函数 $\varphi:{\mathbb{R}}^d\to{\mathbb{R}}$ 对一切弹性碰撞满足**碰撞不变量**（collision invariant）方程 $\varphi(v)+\varphi(v_*)=\varphi(v')+\varphi(v_*')$，当且仅当 $\varphi(v)=a+b\cdot v+c|v|^2$（$a,c\in{\mathbb{R}},\,b\in{\mathbb{R}}^d$）。

**证明.** 对 $I[\varphi] \coloneqq \iiint B\,(f'f_*'-ff_*)\varphi(v)\,\mathrm{d}\sigma\,\mathrm{d} v_*\,\mathrm{d} v$ 依次施作两类保测对合：(1) 交换标签 $(v,v_*,\sigma)\mapsto(v_*,v,-\sigma)$，得 $I[\varphi]=\iiint B\,(f'f_*'-ff_*)\varphi(v_*)\,\mathrm{d}\sigma\,\mathrm{d} v_*\,\mathrm{d} v$；(2) 碰撞前后对合 $(v,v_*,\sigma)\mapsto(v',v_*',k)$（$k=(v-v_*)/|v-v_*|$，Jacobian 绝对值为 $1$），保持 $B$ 不变并将 $f'f_*'-ff_*$ 反号，得 $I[\varphi]=-\iiint B\,(f'f_*'-ff_*)\varphi(v')\,\mathrm{d}\sigma\,\mathrm{d} v_*\,\mathrm{d} v$，再与 (1) 复合得 $-\varphi(v_*')$ 项。四式取平均即证 (6.5)。

对碰撞不变量刻画，充分性显然。必要性：令 $\psi(v)\coloneqq\varphi(v)-\varphi(0)$（$\psi(0)=0$）。对任意 $v\perp w$，弹性碰撞 $(v+w,0)\mapsto(v,w)$ 给出正交可加性 $\psi(v+w)=\psi(v)+\psi(w)$。拆为奇偶部 $\psi=\psi_{\mathrm{odd}}+\psi_{\mathrm{even}}$：对等长向量 $v,w$，碰撞 $(v,-v)\mapsto(w,-w)$ 表明 $\psi_{\mathrm{even}}(v)=g(|v|^2)$ 仅依赖模长，而正交可加性化为 $g(r_1+r_2)=g(r_1)+g(r_2)$，由连续性得 $\psi_{\mathrm{even}}(v)=c|v|^2$。对奇部，取 $u_\perp\perp u$ 使 $|u_\perp|=|u|$，则对 $s,t>0$，$su+\sqrt{st}\,u_\perp$ 与 $tu-\sqrt{st}\,u_\perp$ 正交，由正交可加性与奇性得 $\psi_{\mathrm{odd}}((s+t)u)=\psi_{\mathrm{odd}}(su)+\psi_{\mathrm{odd}}(tu)$；结合连续性，$\psi_{\mathrm{odd}}$ 在每条过原点的直线上线性，再沿标准正交基用正交可加性，即得 $b\in{\mathbb{R}}^d$ 使 $\psi_{\mathrm{odd}}(v)=b\cdot v$。 $\blacksquare$

> [!IMPORTANT] 定理 6.4（Boltzmann H-定理与 Maxwellian 平衡态唯一性）
> 设 $f(t,x,v)>0$ 为 ${\mathbb{T}}^d\times{\mathbb{R}}^d$ 上光滑快速衰减的 Boltzmann 方程 (6.4) 解且 $B>0$。定义**Boltzmann H-泛函** $H(f)(t)\coloneqq\iint_{{\mathbb{T}}^d\times{\mathbb{R}}^d} f\ln f\,\mathrm{d} x\,\mathrm{d} v$ 与**熵耗散泛函**
>
> $$
> D(f)(t,x) \coloneqq \frac{1}{4}\int_{{\mathbb{R}}^{2d}\times\mathbb{S}^{d-1}}
>   B\,(f'f_*' - ff_*)\ln\frac{f'f_*'}{ff_*}\,\mathrm{d}\sigma\,\mathrm{d} v_*\,\mathrm{d} v \ge 0.
> $$
>
> 则成立**Boltzmann H-定理**：
>
> $$
> \frac{\mathrm{d}}{\mathrm{d} t} H(f)(t) = -\int_{{\mathbb{T}}^d} D(f)(t,x)\,\mathrm{d} x \le 0. \tag{6.6}
> $$
>
> 此外：(1) $D(f)(t,x)=0$ 当且仅当 $f(t,x,\cdot)$ 为**局域 Maxwellian**（local Maxwellian）
>
> $$
> M_{\rho,u,T}(v) \coloneqq \frac{\rho}{(2\pi T)^{d/2}}
>   \exp\!\left(-\frac{|v-u|^2}{2T}\right)\qquad(\rho>0,\ T>0); \tag{6.7}
> $$
>
> (2) 若 $D(f)\equiv 0$ 且 $f$ 满足完整方程 (6.4)，则 $\rho,u,T$ 必为时空常数，即无外力时 ${\mathbb{T}}^d$ 上唯一平衡态是**全局 Maxwellian**。

**证明.** 求导并代入 (6.4) 得 $\frac{\mathrm{d} H}{\mathrm{d} t}=\iint (\ln f+1)(-v\cdot\nabla_x f + Q(f,f))\,\mathrm{d} x\,\mathrm{d} v$。输运项为散度 $-v\cdot\nabla_x(f\ln f)$，在 ${\mathbb{T}}^d$ 上积分为零；碰撞项对 $1$ 积分为零，对 $\varphi=\ln f$ 用式 (6.5) 得 $\int Q(f,f)\ln f\,\mathrm{d} v = -D(f)$，证毕 (6.6)。由 $(a-b)\ln(a/b)\ge 0$ 仅在 $a=b$ 取等，故 $D(f)=0 \iff \ln f'+\ln f_*'=\ln f+\ln f_*$；由引理 6.3 与可积性（$c<0$）配方即得 (6.7)。

若 $f=M_{\rho,u,T}$ 满足 (6.4)，则 $(\partial_t + v\cdot\nabla_x)\ln M_{\rho,u,T}=0$ 对所有 $v$ 成立。按 $v$ 的次数比较：三次项给出 $\nabla_x T=0$；二次项给出 $\partial_i u_j+\partial_j u_i=-\frac{1}{T}\partial_t T\,\delta_{ij}$，在 ${\mathbb{T}}^d$ 上对 $\operatorname{div}_x u=-\frac{d}{2T}\partial_t T$ 积分得 $\partial_t T=0$，再由周期域 Korn 恒等式 $\int_{{\mathbb{T}}^d}|\nabla_x u|^2\,\mathrm{d} x = \frac{1}{2}\int_{{\mathbb{T}}^d}|\nabla_x u+(\nabla_x u)^T|^2\,\mathrm{d} x - \int_{{\mathbb{T}}^d}(\operatorname{div}_x u)^2\,\mathrm{d} x = 0$ 知 $\nabla_x u=0$；一次与零次项继而给出 $\partial_t u=0,\,\nabla_x\rho=0,\,\partial_t\rho=0$。 $\blacksquare$

> **注 6.5（DiPerna–Lions 重正化弱解）**：
对大初值非齐次 Boltzmann 方程，二次项 $Q(f,f)$ 缺乏先验 $L^2$ 界。在 Grad 角截断与有限质量、能量、熵初值下，DiPerna–Lions 建立全局**重正化弱解**（renormalized solution）：取次线性函数 $\beta(f)=\ln(1+f)$ 使 $\partial_t\beta(f)+v\cdot\nabla_x\beta(f)=\frac{Q(f,f)}{1+f}$。其核心为：(1) 借熵耗散 $D(f)\in L^1_{t,x}$ 与不等式 $f'f_*'\le K ff_*+(\ln K)^{-1}(f'f_*'-ff_*)\ln\frac{f'f_*'}{ff_*}$ 控制 $\frac{Q^\pm}{1+f}$ 的 $L^1_{\mathrm{loc}}$ 一致可积性；(2) 借输运算子的**速度平均引理**（velocity averaging lemma）获得速度矩 $\int f_n\psi(v)\,\mathrm{d} v$ 的 $L^1$ 强紧性以通过非线性极限。

#### 例 6.6（硬球碰撞核与三维 Rutherford 截面发散）

三维质心系中，由瞄准距 $p(\theta)$ 得 $B(|z|,\cos\theta)=\frac{p}{\sin\theta}|\frac{\mathrm{d} p}{\mathrm{d}\theta}||z|$。对直径 $\varepsilon$ 硬球，$p=\varepsilon\cos(\theta/2)$ 给出常数角核 $B_{\mathrm{HS}}=\frac{\varepsilon^2}{4}|z|$（总截面 $\pi\varepsilon^2|z|<\infty$）。而对三维库仑势 $\psi(r)=\psi_0/r$，$p=\frac{2\psi_0}{|z|^2}\cot(\theta/2)$ 给出 Rutherford 核 $B_{\mathrm{C}}(|z|,\cos\theta)=\frac{\psi_0^2}{|z|^3\sin^4(\theta/2)}$，连动量传输截面

$$
M(|z|) \coloneqq \int_{\mathbb{S}^2}(1-\cos\theta)B_{\mathrm{C}}\,\mathrm{d}\sigma
  = \frac{8\pi\psi_0^2}{|z|^3}\int_0^\pi\frac{\cos(\theta/2)}{\sin(\theta/2)}\,\mathrm{d}\theta = +\infty
$$

都在 $\theta\to 0^+$ 对数发散，迫使库仑等离子体引入 Debye 屏蔽并走向放牧碰撞 Landau 极限。

### 0D 空间齐次 Boltzmann 硬球气体的 DSMC 弛豫与 H-泛函监控

Bird 无时间计数器（NTC）DSMC 算法以 $N$ 个粒子模拟空间齐次硬球 Boltzmann 方程：按概率 $|v_i-v_j|/g_{\max}$ 抽取碰撞对并依 (6.3) 均匀采样 $\sigma\in\mathbb{S}^2$。对绕 $v_x$ 轴对称双峰初态，在柱坐标 $(v_x, w)$（$w=v_y^2+v_z^2,\,\mathrm{d}^3 v=\pi\,\mathrm{d} v_x\,\mathrm{d} w$）中无维数灾难地监控三维 H-泛函向 $H(M_{\mathrm{eq}})$ 弛豫的趋势。

```python
import numpy as np

rng = np.random.default_rng(42)
N, u0, vth = 40000, 1.6, 0.45
v = rng.normal(0.0, vth, size=(N, 3))
v[:N // 2, 0] += u0
v[N // 2:, 0] -= u0
v -= v.mean(axis=0)  # 零净动量双峰初态

p0, E0 = v.mean(axis=0).copy(), 0.5 * np.mean(np.sum(v * v, axis=1))
Teq = (2.0 / 3.0) * E0
Heq = -1.5 * (1.0 + np.log(2.0 * np.pi * Teq))

def calc_H(vel):
    w = vel[:, 1] ** 2 + vel[:, 2] ** 2
    h, ex, ew = np.histogram2d(
        vel[:, 0], w, bins=[24, 16], range=[[-4.5, 4.5], [0.0, 14.0]]
    )
    dvx, dw = ex[1] - ex[0], ew[1] - ew[0]
    p = h / (len(vel) * dvx * dw)
    m = p > 0
    return float(np.sum(p[m] * np.log(p[m])) * dvx * dw - np.log(np.pi))

H_hist = [calc_H(v)]
gmax, dt = 10.0, 0.08
for step in range(1, 31):
    nc = int(0.5 * N * gmax * dt)
    i, j = rng.integers(0, N, size=nc), rng.integers(0, N, size=nc)
    tests = rng.random(nc)
    ct = 2.0 * rng.random(nc) - 1.0
    st = np.sqrt(np.maximum(0.0, 1.0 - ct * ct))
    phi = 2.0 * np.pi * rng.random(nc)
    sig = np.stack([st * np.cos(phi), st * np.sin(phi), ct], axis=1)
    for k, (a, b) in enumerate(zip(i, j)):
        g = np.linalg.norm(v[a] - v[b])  # 上次碰撞可能已改变速度
        assert g <= gmax
        if tests[k] * gmax >= g:
            continue
        vc = 0.5 * (v[a] + v[b])
        hv = 0.5 * g * sig[k]
        v[a], v[b] = vc + hv, vc - hv
    if step % 3 == 0:
        H_hist.append(calc_H(v))

assert np.linalg.norm(v.mean(axis=0) - p0) < 1e-13
assert abs(0.5 * np.mean(np.sum(v * v, axis=1)) - E0) < 1e-13
assert np.all(np.diff(H_hist) < 5e-3) and H_hist[0] - H_hist[-1] > 1.5
assert abs(H_hist[-1] - Heq) < 0.02
assert abs(np.var(v[:, 0]) - Teq) < 0.06 and abs(np.var(v[:, 1]) - Teq) < 0.06
```

## 6.2 Landau 方程、Fisher 信息与亚热化（Hypocoercivity）

当长程等离子体以极小偏转角发生高频掠射（放牧）碰撞时，Boltzmann 积分算子收敛为非局部非线性 Fokker–Planck 算子。

> [!IMPORTANT] 命题 6.7（放牧碰撞极限与 Landau 碰撞算子）
> 设碰撞核列 $B_n(|z|,\cos\theta)$ 集中在 $\theta\to 0^+$，即对任意 $\theta_0>0$ 有 $\int_{\theta\ge\theta_0}(1-\cos\theta)B_n\,\mathrm{d}\sigma\to 0$，且动量传输截面 $M_n(|z|)\coloneqq\int_{\mathbb{S}^{d-1}}(1-\cos\theta)B_n\,\mathrm{d}\sigma\to M_\infty(|z|)$（三维 Debye 屏蔽库仑势除以库仑对数 $8\pi\ln\lambda$ 后得 $M_\infty(|z|)\propto|z|^{-3}$）。对光滑快速衰减的 $f$，再设 $ff_* |z|^2 M_n(|z|)$ 有与 $n$ 无关的可积控制函数。则 $Q_{B_n}(f,f)$ 依分布收敛至**Landau 碰撞算子**（Landau collision operator）：
>
> $$
> Q_L(f,f)(v)
>   \coloneqq \nabla_v\cdot\int_{{\mathbb{R}}^d} a(v-v_*)
>   \bigl(f(v_*)\nabla_v f(v) - f(v)\nabla_{v_*}f(v_*)\bigr)\,\mathrm{d} v_*, \tag{6.8}
> $$
>
> 其中 $a(z)\coloneqq\Psi(|z|)\Pi_{z^\perp}$，$\Pi_{z^\perp}\coloneqq I_d - \frac{z\otimes z}{|z|^2}$，$\Psi(|z|)\coloneqq\frac{|z|^2 M_\infty(|z|)}{4(d-1)}$。该算子严格守恒 $1,v,|v|^2$，并满足 Landau 熵耗散：
>
> $$
> -\int_{{\mathbb{R}}^d} Q_L(f,f)\ln f\,\mathrm{d} v
>   = \frac{1}{2}\int_{{\mathbb{R}}^{2d}} ff_*\Psi(|z|)\bigl|\Pi_{z^\perp}(\nabla\ln f - \nabla\ln f_*)\bigr|^2\,\mathrm{d} v\,\mathrm{d} v_* \ge 0.
> $$

**证明.** 取紧支光滑 $\varphi(v)$，由 (6.5) 得 $\int Q_{B_n}(f,f)\varphi\,\mathrm{d} v = \frac{1}{2}\iint ff_*\int_{\mathbb{S}^{d-1}} B_n(\varphi'+\varphi_*'-\varphi-\varphi_*)\,\mathrm{d}\sigma\,\mathrm{d} v_*\,\mathrm{d} v$。记 $z=v-v_*,\,k=z/|z|$，分解 $\sigma = k\cos\theta + \phi\sin\theta$（$\phi\in\mathbb{S}^{d-2}_{k^\perp}$），则 $\delta v\coloneqq v'-v=-\delta v_*=-\frac{1-\cos\theta}{2}z+\frac{|z|\sin\theta}{2}\phi$。作二阶 Taylor 展开并在赤道球面 $\mathbb{S}^{d-2}_{k^\perp}$ 求平均（$\int\phi\,\mathrm{d}\phi=0$，且 $\frac{1}{|\mathbb{S}^{d-2}|}\int\phi\otimes\phi\,\mathrm{d}\phi=\frac{1}{d-1}\Pi_{k^\perp}$），利用 $\sin^2\theta=2(1-\cos\theta)+O(\theta^4)$ 令 $n\to\infty$，得

$$
\begin{aligned}
\int_{{\mathbb{R}}^d} Q_L(f,f)\,\varphi\,\mathrm{d} v
  &= \frac{1}{2}\int_{{\mathbb{R}}^{2d}} ff_*\Bigl[
    -\frac{M_\infty(|z|)}{2} z\cdot(\nabla\varphi - \nabla\varphi_*) \\
  &\qquad + \Psi(|z|)\Pi_{z^\perp} : (\nabla^2\varphi + \nabla^2\varphi_*)
  \Bigr]\mathrm{d} v_*\,\mathrm{d} v.
\end{aligned}
$$

直接算得 $\nabla_z\cdot a(z)=-(d-1)\frac{\Psi(|z|)}{|z|^2}z=-\frac{1}{4}M_\infty(|z|)z$。借 $v\leftrightarrow v_*$ 对称性分部积分，精确还原出弱形式 $-\frac{1}{2}\iint (\nabla\varphi-\nabla\varphi_*)\cdot a(z)(f_*\nabla f-f\nabla f_*)\,\mathrm{d} v_*\,\mathrm{d} v$，即 (6.8)。取 $\varphi\in\{1,v,|v|^2\}$ 时 $\nabla\varphi-\nabla\varphi_*\in\operatorname{ker}(a(z))={\mathbb{R}} z$ 证守恒律；取 $\varphi=\ln f$ 结合 $\Pi_{z^\perp}^2=\Pi_{z^\perp}$ 证熵耗散。 $\blacksquare$

对三维库仑势（$\gamma=-3,\,\Psi(|z|)=|z|^{-1}$），记 $\bar{a}[f]\coloneqq a*f$。因 $\nabla^2:a(z)=\nabla\cdot(-2z/|z|^3)=-8\pi\delta_0$，空间齐次 Landau–Coulomb 方程可改写为非守恒形式

$$
\partial_t f = \bar{a}[f] : \nabla^2 f + 8\pi f^2. \tag{6.9}
$$

此式表面酷似三维 $L^p$（$p>3/2$）有限时间爆破的半线性热方程 $\partial_t u=\Delta u+8\pi u^2$。然而借助**Fisher 信息**（Fisher information）$I(f)\coloneqq\int_{{\mathbb{R}}^d}\frac{|\nabla f|^2}{f}\,\mathrm{d} v = 4\int_{{\mathbb{R}}^d}|\nabla\sqrt{f}|^2\,\mathrm{d} v$ 与二体张量空间 ${\mathbb{R}}^{2d}\ni V=(v,v_*)$ 上的线性退化扩散算子

$$
(\widetilde{Q}_L F)(v,v_*) \coloneqq (\nabla_v-\nabla_{v_*})\cdot\Bigl(a(v-v_*)(\nabla_v-\nabla_{v_*})F\Bigr), \tag{6.10}
$$

Guillen–Silvestre 证明了 Fisher 信息单调递减，彻底排除了爆破。

> [!IMPORTANT] 定理 6.8（Guillen–Silvestre Fisher 信息单调性与全局光滑性）
> (1) **张量提升恒等式**：对光滑正概率密度 $f$，有 $Q_L(f,f)(v)=\int_{{\mathbb{R}}^d}\widetilde{Q}_L(f\otimes f)\,\mathrm{d} v_*$、$I(f\otimes f)=2I(f)$，且
>
> $$
> \langle I'(f),\, Q_L(f,f)\rangle = \frac{1}{2}\langle I'(f\otimes f),\, \widetilde{Q}_L(f\otimes f)\rangle. \tag{6.11}
> $$
>
> (2) **单调性与全局正则性**：在 $d=3$ 中对 $\Psi(|z|)=|z|^{\gamma+2}$，只要 $|\gamma|\le\sqrt{19}$（涵盖库仑情形 $\gamma=-3$），沿光滑、充分衰减的空间齐次 Landau 流有 $\frac{\mathrm{d}}{\mathrm{d} t}I(f(t))\le 0$。对 $\gamma\in[-3,1]$，若初值满足 $0\le f_0(v)\le C e^{-\beta|v|^2}$（$C,\beta>0$），则存在全局解，在正时间为 $C^\infty$。

**证明（提升恒等式与球面几何机制）.** 对零积分微扰 $g$，变分得 $\langle I'(f),g\rangle=\int g|\nabla\ln f|^2\,\mathrm{d} v + 2\int f\nabla\ln f\cdot\nabla(g/f)\,\mathrm{d} v$。令 $F=f\otimes f,\,G=\widetilde{Q}_L F$，因 $\nabla_V\ln F=(\nabla\ln f,\nabla\ln f_*)$ 且 $\nabla_v\ln f_*=0,\,\nabla_{v_*}\ln f=0$，展开得

$$
\begin{aligned}
\langle I'(F), G\rangle
  &= \int_{{\mathbb{R}}^{2d}} G\bigl(|\nabla\ln f|^2 + |\nabla\ln f_*|^2\bigr)\,\mathrm{d} V \\
  &\quad + 2\int_{{\mathbb{R}}^{2d}}\Bigl(\nabla f\cdot\nabla_v\frac{G}{f} + \nabla f_*\cdot\nabla_{v_*}\frac{G}{f_*}\Bigr)\,\mathrm{d} V.
\end{aligned}
$$

由对称性 $G(v,v_*)=G(v_*,v)$ 先对 $v_*$ 积分即得 $2\langle I'(f),Q_L(f,f)\rangle$，证毕 (6.11)。

对 (2)，在质心–相对坐标 $c=\frac{v+v_*}{2},\,z=v-v_*$ 下，$\widetilde{Q}_L$ 退化为每个固定 $(c,r=|z|)$ 球面上的加权 Laplace–Beltrami 算子 $4\Psi(r)\Delta_{\mathbb{S}^2_r}=4r^\gamma\Delta_{\mathbb{S}^2}$。将总 Fisher 信息拆为质心、径向与球面分量：$\partial_c$ 与 $\widetilde{Q}_L$ 交换，故质心分量递减；$\partial_r$ 与 $r^\gamma\Delta_{\mathbb{S}^2}$ 产生幅度正比于 $|\gamma|$ 的交换子项。利用 $F$ 关于相对速度的偶性与球面上偶函数的强化 Bakry–Émery 估计，当 $|\gamma|\le\sqrt{19}$ 时球面耗散完全吸收径向交换子，从而 $\langle I'(F),\widetilde{Q}_L F\rangle\le 0$，由 (6.11) 得 $\frac{\mathrm{d}}{\mathrm{d} t}I(f)\le 0$。最后由三维 Sobolev 嵌入 $\dot{H}^1({\mathbb{R}}^3)\hookrightarrow L^6({\mathbb{R}}^3)$ 得 $\|f(t)\|_{L^3}=\|\sqrt{f}\|_{L^6}^2\le\frac{C_{\mathrm{Sob}}}{4}I(f(t_0))$（$t\ge t_0>0$，局部正则化保证 $I(f(t_0))<\infty$）。在库仑情形，结合速度矩估计和条件正则性定理，可在有限时间内控制带权 $L^\infty$ 范数，从而将局部光滑解延拓至全局。 $\blacksquare$

转向空间非齐次动理学方程时，碰撞或扩散算子仅作用于速度 $v$ 而对空间 $x$ 退化。**亚热化**（hypocoercivity）框架通过退化耗散与自由输运的交换子恢复全相空间矫顽性，与卷十第 15 章欠阻尼 Langevin 采样器的相空间指数混合属于同一几何结构。

> [!IMPORTANT] 定理 6.9（亚热化框架与动理学 Fokker–Planck 指数收敛）
> 在 ${\mathbb{T}}^d\times{\mathbb{R}}^d$ 上取全局 Maxwellian $M(v)=(2\pi)^{-d/2}e^{-|v|^2/2}$ 及加权空间 $\mathcal{H}\coloneqq L^2({\mathbb{T}}^d\times{\mathbb{R}}^d, M\,\mathrm{d} x\,\mathrm{d} v)$。设零均值涨落 $h=(f-M)/M$ 满足动理学 Fokker–Planck 方程（即环面上欠阻尼 Langevin 前向方程）
>
> $$
> \partial_t h + L h = 0, \qquad L \coloneqq A^*A + B, \tag{6.12}
> $$
>
> 其中 $A\coloneqq\nabla_v,\,A^*=-\nabla_v+v,\,B\coloneqq v\cdot\nabla_x$（$B^*=-B$），交换子 $C\coloneqq[A,B]=\nabla_x$。令 $a=\frac{1}{2},\,b=\frac{1}{4},\,c=\frac{1}{2}$，定义修正 $H^1$ Lyapunov 泛函
>
> $$
> \mathcal{E}(h) \coloneqq \frac{1}{2}\|h\|^2 + \frac{a}{2}\|Ah\|^2 + b\langle Ah, Ch\rangle + \frac{c}{2}\|Ch\|^2. \tag{6.13}
> $$
>
> 若 ${\mathbb{T}}^d$ 上零均值函数的 Poincaré 常数为 $C_P\ge 1$，则对式 (6.12) 的任意光滑解恒有
>
> $$
> \mathcal{E}\bigl(h(t)\bigr) \le e^{-\lambda t}\mathcal{E}\bigl(h(0)\bigr),
>   \qquad \lambda \coloneqq \frac{1}{4C_P + 3} > 0, \tag{6.14}
> $$
>
> 从而 $\|h(t)\|_{H^1(M)} \le C e^{-(\lambda/2)t}\|h(0)\|_{H^1(M)}$。

**证明.** 检验交换子代数：$[A_i, A_j^*]=\delta_{ij}$，$C=[A,B]=\nabla_x$ 且 $C$ 与 $A,A^*,B$ 均交换。对实值解利用 $\langle u, Bu\rangle=0$ 与 $A_i A_j^*=A_j^*A_i+\delta_{ij}$ 逐项求导：

$$
\begin{aligned}
\frac{1}{2}\frac{\mathrm{d}}{\mathrm{d} t}\|h\|^2 &= -\|Ah\|^2,
  \qquad \frac{1}{2}\frac{\mathrm{d}}{\mathrm{d} t}\|Ch\|^2 = -\|ACh\|^2, \\
  \frac{1}{2}\frac{\mathrm{d}}{\mathrm{d} t}\|Ah\|^2 &= -\|A^2 h\|^2 - \|Ah\|^2 - \langle Ah, Ch\rangle, \\
  \frac{\mathrm{d}}{\mathrm{d} t}\langle Ah, Ch\rangle &= -\|Ch\|^2 - \langle Ah, Ch\rangle - 2\langle A^2 h, ACh\rangle,
\end{aligned}
$$

其中交叉项导数由 $\langle BAh, Ch\rangle+\langle Ah, BCh\rangle=0$ 精确释放出缺失的空间耗散 $-\|Ch\|^2=-\|\nabla_x h\|^2$。线性组合并用 Young 不等式估计交叉残项：

$$
\begin{aligned}
|(a+b)\langle Ah, Ch\rangle| &\le \frac{b}{2}\|Ch\|^2 + \frac{(a+b)^2}{2b}\|Ah\|^2, \\
  |2b\langle A^2 h, ACh\rangle| &\le a\|A^2 h\|^2 + \frac{b^2}{a}\|ACh\|^2.
\end{aligned}
$$

代入 $a=\frac{1}{2},b=\frac{1}{4},c=\frac{1}{2}$，各平方项系数分别为 $\|A^2 h\|^2:0$、$\|ACh\|^2:-\frac{3}{8}$、$\|Ch\|^2:-\frac{1}{8}$、$\|Ah\|^2:-\frac{3}{8}$，故 $\frac{\mathrm{d}\mathcal{E}}{\mathrm{d} t}\le -\frac{1}{8}(\|Ah\|^2+\|Ch\|^2)$。另一方面，记 $\bar{h}(x)\coloneqq\int h M\,\mathrm{d} v$，由高斯与环面 Poincaré 不等式得 $\|h\|^2=\|h-\bar{h}\|^2+\|\bar{h}\|^2\le\|Ah\|^2+C_P\|Ch\|^2$，于是

$$
\mathcal{E}(h) \le \frac{1}{2}\|h\|^2 + \frac{3}{8}\|Ah\|^2 + \frac{3}{8}\|Ch\|^2
  \le \frac{4C_P+3}{8}\bigl(\|Ah\|^2 + \|Ch\|^2\bigr).
$$

联立即得 $\frac{\mathrm{d}\mathcal{E}}{\mathrm{d} t}\le -\frac{1}{4C_P+3}\mathcal{E}$，由 Grönwall 引理证毕 (6.14)；因 $b^2<ac$，$\mathcal{E}(h)$ 与 $H^1(M)$ 范数平方等价。 $\blacksquare$

该机制可推广至具有碰撞谱隙的线性化 Boltzmann 与 Landau 方程（去除全局守恒模）：碰撞谱隙控制非平衡投影 $\|(\mathrm{Id}-\Pi)h\|$，输运交换子控制流体模态空间梯度，从而导出全相空间定量指数衰减。

## 6.3 流体动力学极限：Chapman–Enskog 与 Hilbert 展开

令平均自由程与宏观特征尺度之比为**Knudsen 数**（Knudsen number）$\mathrm{Kn}\coloneqq\ell/L\eqqcolon\varepsilon$，声学标度下的 Boltzmann 方程为

$$
\partial_t f_\varepsilon + v\cdot\nabla_x f_\varepsilon = \frac{1}{\varepsilon} Q(f_\varepsilon, f_\varepsilon). \tag{6.15}
$$

> [!IMPORTANT] 命题 6.10（Hilbert 展开与可压 Euler 方程组）
> 对 (6.15) 作**Hilbert 展开** $f_\varepsilon = f_0 + \varepsilon f_1 + \varepsilon^2 f_2 + \cdots$。则 $O(\varepsilon^{-1})$ 阶方程给出局域 Maxwellian $f_0=M_{\rho,u,T}(v)$，而 $O(\varepsilon^0)$ 阶线性方程存在解 $f_1$ 的必要可解性条件恰好是 $d$ 维**可压 Euler 方程组**：
>
> $$
> \left\{
> \begin{aligned}
>   &\partial_t\rho + \operatorname{div}_x(\rho u) = 0, \\
>   &\partial_t(\rho u) + \operatorname{div}_x(\rho u\otimes u + p I_d) = 0, \\
>   &\partial_t E_{\mathrm{tot}} + \operatorname{div}_x\bigl((E_{\mathrm{tot}} + p)u\bigr) = 0,
> \end{aligned}
> \right. \tag{6.16}
> $$
>
> 其中 $E_{\mathrm{tot}}\coloneqq\frac{1}{2}\rho|u|^2+\frac{d}{2}\rho T$，压强 $p=\rho T$，绝热指数 $\gamma_{\mathrm{ad}}=\frac{d+2}{d}$，线性声速 $c_s=\sqrt{\frac{d+2}{d}T}$。

**证明.** 比较 $\varepsilon^{-1}$ 阶得 $Q(f_0,f_0)=0\implies f_0=M_{\rho,u,T}$（定理 6.4）。$\varepsilon^0$ 阶为 $\partial_t M + v\cdot\nabla_x M = Q(M,f_1)+Q(f_1,M)$。由引理 6.3，右端与 $\varphi\in\{1,v,\frac{1}{2}|v|^2\}$ 正交，故左端满足矩闭合 $\int\varphi(\partial_t M+v\cdot\nabla_x M)\,\mathrm{d} v=0$。令 $v=u+\sqrt{T}V$（$V\sim\mathcal{N}(0,I_d)$），直接算得 $\int M\,\mathrm{d} v=\rho$、$\int v M\,\mathrm{d} v=\rho u$、$\int v\otimes v M\,\mathrm{d} v=\rho u\otimes u+\rho T I_d$、$\int\frac{|v|^2}{2}M\,\mathrm{d} v=E_{\mathrm{tot}}$ 及 $\int\frac{|v|^2}{2}v M\,\mathrm{d} v=(E_{\mathrm{tot}}+\rho T)u$，代入即证 (6.16)。围绕静止态 $(\bar{\rho},0,\bar{T})$ 作等熵线性化，消元得 $\partial_{tt}\delta\rho=\frac{d+2}{d}\bar{T}\Delta_x\delta\rho$，故 $c_s=\sqrt{\frac{d+2}{d}\bar{T}}$。 $\blacksquare$

> [!IMPORTANT] 定理 6.11（Chapman–Enskog 展开、粘性系数与热导率）
> 保持局部 Maxwellian $M=M_{\rho,u,T}$ 携带 $f_\varepsilon$ 的精确宏观矩 $(\rho,u,T)$，作**Chapman–Enskog 展开** $f_\varepsilon = M(1+\varepsilon g_1+\varepsilon^2 g_2+\cdots)$（满足 $g_k\perp\{1,v,|v|^2\}$ 于 $L^2(M)$）。定义对称半正定线性化碰撞算子 $\mathcal{L}_M g\coloneqq -M^{-1}(Q(M,Mg)+Q(Mg,M))$，记 $V\coloneqq(v-u)/\sqrt{T}$、$M_1(V)\coloneqq(2\pi)^{-d/2}e^{-|V|^2/2}$，及**Burnett 函数**
>
> $$
> A(V)\coloneqq V\otimes V - \frac{|V|^2}{d}I_d,
>   \qquad
>   B(V)\coloneqq\frac{1}{2}\bigl(|V|^2 - (d+2)\bigr)V.
> $$
>
> 则在 $O(\varepsilon)$ 阶闭合下，$(\rho,u,T)$ 满足带 Newton 粘性应力 $\sigma=2\varepsilon\mu D(u)$（$D(u)\coloneqq\frac{1}{2}(\nabla_x u+(\nabla_x u)^T)-\frac{1}{d}(\operatorname{div}_x u)I_d$）与 Fourier 热流 $q=-\varepsilon\kappa\nabla_x T$ 的可压 Navier–Stokes–Fourier 方程组：
>
> $$
> \left\{
> \begin{aligned}
>   &\partial_t\rho + \operatorname{div}_x(\rho u) = 0, \\
>   &\partial_t(\rho u) + \operatorname{div}_x(\rho u\otimes u + p I_d) = \operatorname{div}_x\bigl(2\varepsilon\mu D(u)\bigr), \\
>   &\partial_t E_{\mathrm{tot}} + \operatorname{div}_x\bigl((E_{\mathrm{tot}}+p)u\bigr)
>    = \operatorname{div}_x\bigl(2\varepsilon\mu D(u)u + \varepsilon\kappa\nabla_x T\bigr),
> \end{aligned}
> \right. \tag{6.17}
> $$
>
> 设 $A,B$ 属于线性化算子的值域（如硬球情形），则粘性与热导率由严格正内积给出（$\widehat{A}\coloneqq\mathcal{L}_M^{-1}A,\,\widehat{B}\coloneqq\mathcal{L}_M^{-1}B\in(\operatorname{ker}\mathcal{L}_M)^\perp$）：
>
> $$
> \mu = \frac{\rho T}{(d-1)(d+2)}\int_{{\mathbb{R}}^d} A:\widehat{A}\,M_1\,\mathrm{d} V,
>   \quad
>   \kappa = \frac{\rho T}{d}\int_{{\mathbb{R}}^d} B\cdot\widehat{B}\,M_1\,\mathrm{d} V. \tag{6.18}
> $$

**证明.** 展开时间导数 $\partial_t = \partial_t^{(0)} + \varepsilon\partial_t^{(1)} + \cdots$，以零阶 Euler 方程 (6.16) 消去 $D_t^{(0)}\coloneqq\partial_t^{(0)}+u\cdot\nabla_x$ 作用在 $(\ln\rho,u,\ln T)$ 上的导数（$D_t^{(0)}\ln\rho=-\operatorname{div}_x u$、$D_t^{(0)}u=-T\nabla_x\ln\rho-\nabla_x T$、$D_t^{(0)}\ln T=-\frac{2}{d}\operatorname{div}_x u$），直接化简得

$$
\bigl(\partial_t^{(0)} + v\cdot\nabla_x\bigr)\ln M
  = A(V):D(u) + B(V)\cdot\frac{\nabla_x T}{\sqrt{T}}.
$$

因 $A,B\perp\operatorname{ker}(\mathcal{L}_M)$，一阶方程 $\mathcal{L}_M g_1=-(\partial_t^{(0)}+v\cdot\nabla_x)\ln M$ 具唯一垂直解 $g_1=-\widehat{A}:D(u)-\widehat{B}\cdot\frac{\nabla_x T}{\sqrt{T}}$。代入精确动量与能量通量：$\sigma_{ij}=-\varepsilon\rho T\int A_{ij} M_1 g_1\,\mathrm{d} V$、$q_i=\varepsilon\rho T^{3/2}\int B_i M_1 g_1\,\mathrm{d} V$。由 $\mathcal{L}_M$ 的 $O(d)$-旋转不变性（对称无迹矩阵空间维数为 $\frac{(d-1)(d+2)}{2}$）立得 $\sigma=2\varepsilon\mu D(u)$、$q=-\varepsilon\kappa\nabla_x T$ 及式 (6.18)。因 Boltzmann 算子满足 $\mathcal{L}_M\propto\rho$，故 $\widehat{A},\widehat{B}\propto\rho^{-1}$，从而 $\mu(T),\kappa(T)$ 与气体密度 $\rho$ 无关，印证了稀薄气体粘性独立于压强的经典预言。 $\blacksquare$

#### 例 6.12（BGK 模型与单原子气体 Prandtl 数对比）

对单弛豫时间 BGK 算子 $\mathcal{L}_{\mathrm{BGK}}g\coloneqq\nu_0(g-P_{\operatorname{ker}}g)$，有 $\widehat{A}=\nu_0^{-1}A,\,\widehat{B}=\nu_0^{-1}B$。利用标准高斯矩 $\mathbb{E}[|V|^2]=d,\,\mathbb{E}[|V|^4]=d(d+2),\,\mathbb{E}[|V|^6]=d(d+2)(d+4)$ 算得 $\int A:A\,M_1=(d-1)(d+2)$ 与 $\int|B|^2 M_1=\frac{d(d+2)}{2}$，代入 (6.18) 得 $\mu_{\mathrm{BGK}}=p/\nu_0$、$\kappa_{\mathrm{BGK}}=\frac{d+2}{2}p/\nu_0$。三维定压比热 $c_p=\frac{5}{2}$，故 $\mathrm{Pr}_{\mathrm{BGK}}=\frac{c_p\mu}{\kappa}=1$；而真实 Maxwell 分子算子对二次、三次多项式特征函数 $A,B$ 的特征值比为 $\lambda_B/\lambda_A=\frac{2}{3}$，给出 $\mathrm{Pr}=\frac{2}{3}$，与单原子稀有气体实验一致。

> [!IMPORTANT] 定理 6.13（BGL 不可压 NSF 标度与 Golse–Saint-Raymond 严格极限）
> 在不可压扩散标度 $\mathrm{St}=\mathrm{Ma}=\mathrm{Kn}=\varepsilon$（$\mathrm{Re}=O(1)$）下，围绕全局 Maxwellian $M(v)=(2\pi)^{-d/2}e^{-|v|^2/2}$ 考虑涨落 $f_\varepsilon=M(1+\varepsilon g_\varepsilon)$ 满足的方程
>
> $$
> \varepsilon\partial_t f_\varepsilon + v\cdot\nabla_x f_\varepsilon = \frac{1}{\varepsilon} Q(f_\varepsilon, f_\varepsilon). \tag{6.19}
> $$
>
> 在三维全空间，设碰撞核为硬球（或截断 Maxwell 分子），$f_\varepsilon$ 为注 6.5 的 DiPerna–Lions 重正化弱解，初值满足一致相对熵界 $H(f_\varepsilon(0)\mid M)\le C_0\varepsilon^2$ 且 $g_\varepsilon(0)$ 弱收敛至不可压宏观初值。则存在子列使 $g_\varepsilon\rightharpoonup \rho+u\cdot v+\theta\frac{|v|^2-d}{2}$ 于 $L^1_{\mathrm{loc}}$，其中 $(u,\theta)$ 为不可压 Navier–Stokes–Fourier 方程组的全局有限能量弱解（要得到以极限初始能量为右端的能量不等式，还需初始相对熵经 $\varepsilon^{-2}$ 缩放后收敛到该能量）：
>
> $$
> \left\{
> \begin{aligned}
>   &\partial_t u + (u\cdot\nabla_x)u + \nabla_x p = \mu\Delta_x u, \qquad \operatorname{div}_x u = 0, \\
>   &\partial_t\theta + u\cdot\nabla_x\theta = \frac{2}{d+2}\kappa\Delta_x\theta, \qquad \rho + \theta = 0.
> \end{aligned}
> \right. \tag{6.20}
> $$

**核心分析机理概述.** 该**Bardos–Golse–Levermore（BGL）项目**严格极限依托三大支柱：(1) **相对熵与耗散界**：$H$-定理给出 $H(f_\varepsilon(t)\mid M)+\varepsilon^{-2}\int_0^t\int D(f_\varepsilon)\,\mathrm{d} x\,\mathrm{d} s\le C_0\varepsilon^2$，控制流体涨落主部的 $L^2$ 范数，并迫使非流体分量 $g_\varepsilon-\Pi g_\varepsilon$ 以 $O(\varepsilon)$ 趋零且在通量中涌现 $\mu,\kappa$；(2) **非线性截断与 $L^1$ 速度平均紧性**：将大涨落 $|g_\varepsilon|\gtrsim\varepsilon^{-1}$ 纳入熵界余项，配合改进的 $L^1$ 速度平均引理获得截断动量与温度矩的强紧性，从而对二次对流项取极限；(3) **声学波滤波**：利用补偿紧性（$\operatorname{div}$–$\operatorname{curl}$ 结构）证明 $O(\varepsilon^{-1})$ 高频声波的二次相互作用仅贡献梯度项，经 Leray 无散投影后严格消去，最终导出 (6.20)。 $\blacksquare$

## 6.4 Vlasov–Poisson 方程、平均场与 Landau 阻尼

在长程弱耦合的稀薄高温等离子体或星系中，按 $1/N$ 标度弱化二体力 $F:{\mathbb{R}}^d\to{\mathbb{R}}^d$ 得牛顿系统 $\dot{x}_i=v_i,\,\dot{v}_i=\frac{1}{N}\sum_{j=1}^N F(x_i-x_j)$。当 $F(0)=0$ 时，经验测度 $\mu_N(t)\coloneqq\frac{1}{N}\sum_{i=1}^N\delta_{(x_i(t),v_i(t))}$ 在分布意义下精确满足无碰撞**Vlasov 方程**：

$$
\partial_t f + v\cdot\nabla_x f + E(t,x)\cdot\nabla_v f = 0,
  \qquad E(t,x) \coloneqq (F * \rho_f)(t,x), \tag{6.21}
$$

其中 $\rho_f(t,x)\coloneqq\int_{{\mathbb{R}}^d} f(t,x,v)\,\mathrm{d} v$。对环面 ${\mathbb{T}}^d$ 上带均匀中和背景密度 $1$ 的排斥静电等离子体，自洽电场满足 Poisson 方程 $E=-\nabla_x\phi$、$-\Delta_x\phi=\rho_f-1$，合称**Vlasov–Poisson 方程组**（Vlasov–Poisson system）。借助卷十第 16 章最优传输中的 $1$-Wasserstein 距离 $W_1$（取和范数 $|(x,v)|_1\coloneqq|x|+|v|$），可直接证明正则核的平均场极限。

> [!IMPORTANT] 定理 6.14（Dobrušin Wasserstein 稳定性与平均场极限）
> 设 $F:{\mathbb{R}}^d\to{\mathbb{R}}^d$ 满足 $|F(x)-F(y)|\le L|x-y|$ 与 $F(0)=0$。对式 (6.21) 的任意两条测度弱解 $\mu_t,\nu_t\in C([0,T],\mathcal{P}_1({\mathbb{R}}^{2d}))$，成立**Dobrušin 稳定性估计**：
>
> $$
> W_1(\mu_t, \nu_t) \le e^{\max(1, 2L)\,t}\,W_1(\mu_0, \nu_0),
>   \qquad \forall t\in[0,T]. \tag{6.22}
> $$
>
> 由此若初始经验测度满足 $W_1(\mu_N(0),f_0)\to 0$，则 $\sup_{t\in[0,T]}W_1(\mu_N(t),f(t))\to 0$。

**证明.** 由 $F$ 的 Lipschitz 性，自洽力场 $E_\mu(t,x)=\int F(x-y)\,\mathrm{d}\mu_t$ 关于 $x$ 一致 $L$-Lipschitz，故特征流方程 $\dot{x}=v,\,\dot{v}=E_\mu(t,x)$ 诱导全局唯一特征流 $\Phi_t^\mu$ 且 $\mu_t=(\Phi_t^\mu)_\#\mu_0$（同理 $\nu_t=(\Phi_t^\nu)_\#\nu_0$）。取初值 $W_1$-最优耦合 $\pi_0\in\Pi(\mu_0,\nu_0)$，作推前耦合 $\pi_t\coloneqq(\Phi_t^\mu\times\Phi_t^\nu)_\#\pi_0\in\Pi(\mu_t,\nu_t)$，记 $z(t)=(x(t),v(t))=\Phi_t^\mu(z_0)$、$\tilde{z}(t)=(\tilde{x}(t),\tilde{v}(t))=\Phi_t^\nu(\tilde{z}_0)$，及 $D_x(t)\coloneqq\int|x(t)-\tilde{x}(t)|\,\mathrm{d}\pi_0$、$D_v(t)\coloneqq\int|v(t)-\tilde{v}(t)|\,\mathrm{d}\pi_0$、$D(t)\coloneqq D_x(t)+D_v(t)$。显然 $W_1(\mu_t,\nu_t)\le D(t)$ 且 $\frac{\mathrm{d}}{\mathrm{d} t}D_x\le D_v$。利用 $\pi_t$ 的边缘性质：

$$
\begin{aligned}
\bigl|E_\mu(t,x(t)) - E_\nu(t,\tilde{x}(t))\bigr|
  &\le \int \bigl|F(x(t)-y) - F(\tilde{x}(t)-\tilde{y})\bigr|\,\mathrm{d}\pi_t \\
  &\le L|x(t)-\tilde{x}(t)| + L\,D_x(t).
\end{aligned}
$$

关于 $\pi_0$ 积分得 $\frac{\mathrm{d}}{\mathrm{d} t}D_v\le 2L\,D_x$，相加得 $\frac{\mathrm{d}}{\mathrm{d} t}D(t)\le\max(1,2L)\,D(t)$，由 Grönwall 引理证毕 (6.22)。令 $\mu_t=\mu_N(t),\,\nu_t=f(t)$ 立得平均场极限。 $\blacksquare$

对奇异库仑核需先作正则化截断再平衡 $N\to\infty$（见习题 6.5）。在连续 Vlasov–Poisson 方程中，任意归一化的纯速度分布 $f^0(v)$ 皆为空间齐次平衡态；围绕 $f^0$ 作小扰动 $f=f^0+h$ 得线性化方程

$$
\partial_t h + v\cdot\nabla_x h + E[h]\cdot\nabla_v f^0(v) = 0,
  \qquad -\Delta_x\phi[h] = \int_{{\mathbb{R}}^d} h\,\mathrm{d} v. \tag{6.23}
$$

> [!IMPORTANT] 定理 6.15（线性化色散关系与 Penrose 稳定性判准）
> 设 $f^0$ 光滑且快速衰减。在 ${\mathbb{T}}^d\times{\mathbb{R}}^d$ 上对 (6.23) 作空间 Fourier 变换（$k\in{\mathbb{Z}}^d\setminus\{0\}$）与时间 Laplace 变换 $\widehat{h}_k(\omega)\coloneqq\int_0^\infty e^{i\omega t}\widetilde{h}_k(t)\,\mathrm{d} t$（先取 $\operatorname{Im}\omega$ 足够大），得
>
> $$
> D(k,\omega)\,\widehat{\rho}_k(\omega) = i\int_{{\mathbb{R}}^d}\frac{\widetilde{h}_k(0,v)}{\omega - k\cdot v}\,\mathrm{d} v,
>   \quad
>   D(k,\omega) \coloneqq 1 - \frac{1}{|k|^2}\int_{{\mathbb{R}}^d}\frac{k\cdot\nabla_v f^0(v)}{k\cdot v - \omega}\,\mathrm{d} v. \tag{6.24}
> $$
>
> 记一维边缘分布 $f^0_{\hat{k}}(w)\coloneqq\int_{v\cdot\hat{k}=w} f^0(v)\,\mathrm{d} v_\perp$（$\hat{k}=k/|k|$）。波数 $k$ 的指数增长不稳定模对应 $D(k,\omega)=0$ 在 $\operatorname{Im}\omega>0$ 中的根。假设各边缘只有有限个非退化临界点，且 $D(k,\cdot)$ 无实轴零点，则上半平面根数等于 Nyquist 曲线 $\Lambda_{\hat{k}}(c)\coloneqq\mathrm{p.v.}\int_{\mathbb{R}}\frac{(f^0_{\hat{k}})'(w)}{w-c}\,\mathrm{d} w + i\pi(f^0_{\hat{k}})'(c)$ 在射线 $(|k|^2,+\infty)$ 上由下向上与由上向下穿越实轴的次数之差。因此，不稳定模存在时必有局部极小值点 $w_0$ 满足**Penrose 判准**：
>
> $$
> \int_{-\infty}^{+\infty}\frac{f^0_{\hat{k}}(w) - f^0_{\hat{k}}(w_0)}{(w - w_0)^2}\,\mathrm{d} w > |k|^2. \tag{6.25}
> $$
>
> 当 $f^0_{\hat{k}}$ 的极大值点均为全局最大值点时（如对称双峰分布），该判准也是充分的。特别地，一切单峰分布（如 Maxwellian）对所有波数均线性稳定。

**证明.** 由 $\widetilde{E}_k=-\frac{ik}{|k|^2}\widetilde{\rho}_k$，变换 (6.23) 得 $(-i\omega+ik\cdot v)\widehat{h}_k-\frac{ik\cdot\nabla_v f^0}{|k|^2}\widehat{\rho}_k=\widetilde{h}_k(0,v)$；除以 $i(k\cdot v-\omega)$ 并对 $v$ 积分即证 (6.24)。沿 $v=w\hat{k}+v_\perp$ 分解得 $D(k,\omega)=1-|k|^{-2}G_{\hat{k}}(\omega/|k|)$，其中 $G_{\hat{k}}(\zeta)\coloneqq\int_{\mathbb{R}}\frac{(f^0_{\hat{k}})'(w)}{w-\zeta}\,\mathrm{d} w$ 在上半平面 $\mathbb{H}_+$ 全纯且 $|\zeta|\to\infty$ 时趋零。由 Sokhotski–Plemelj 公式得边界值 $G_{\hat{k}}(c+i0^+)=\Lambda_{\hat{k}}(c)$。依辐角原理，$G_{\hat{k}}(\zeta)=|k|^2$ 在 $\mathbb{H}_+$ 的根数等于闭曲线 $\Lambda_{\hat{k}}({\mathbb{R}})$ 关于正实点 $|k|^2$ 的卷绕数，即它在 $(|k|^2,+\infty)$ 上由下向上与由上向下穿越实轴的次数之差。曲线仅在临界点 $(f^0_{\hat{k}})'(w_0)=0$ 交实轴，此处分部积分得 $\Lambda_{\hat{k}}(w_0)=\int_{\mathbb{R}}\frac{f^0_{\hat{k}}(w)-f^0_{\hat{k}}(w_0)}{(w-w_0)^2}\,\mathrm{d} w$。曲线在局部极小值点处向上穿越，在局部极大值点处向下穿越，故有根时必存在满足 (6.25) 的极小值点。全局最大值点处该积分非正，故单峰分布必稳定；极大值点均为全局最大值点时，$(|k|^2,+\infty)$ 上没有向下的穿越，(6.25) 即保证卷绕数为正。 $\blacksquare$

> [!IMPORTANT] 定理 6.16（线性与非线性 Landau 阻尼（Mouhot–Villani 定理））
> (1) **线性 Landau 阻尼**：设 $f^0$ 满足一致 Penrose 稳定条件 $\inf_{k\neq 0,\operatorname{Im}\omega\ge 0}|D(k,\omega)|\ge\kappa_0>0$，且 $f^0$ 与 $h_0$ 在复带 $|\operatorname{Im} v|<\lambda$ 上解析且一致快速衰减，$h_0$ 关于 $x$ 光滑。则存在 $\lambda'\in(0,\lambda)$ 使线性解 (6.23) 满足
>
> $$
> \bigl|\widetilde{\rho}_k(t)\bigr|\le C e^{-\lambda'|k|t},
>   \qquad
>   \|E(t)\|_{L^2({\mathbb{T}}^d)}\le C e^{-\lambda' t}, \tag{6.26}
> $$
>
> 而 $h(t,x,v)$ 的非零空间模通常呈相空间丝化振荡（速度梯度可随时间线性增长），整体弱收敛至空间平均 $\frac{1}{|{\mathbb{T}}^d|}\int_{{\mathbb{T}}^d} h_0\,\mathrm{d} x$。
>
> (2) **非线性 Landau 阻尼**：若 $f^0$ 为解析或 Gevrey-$s$（$1\le s<3$，即 $|\widehat{f^0}(\eta)|\lesssim e^{-\lambda|\eta|^{1/s}}$）稳定平衡态，并满足一致 Penrose 条件及足够的速度矩界，则对带相应速度权的相空间同阶范数充分小的零总质量初始扰动 $h_0$，非线性 Vlasov–Poisson 解全局存在，电场以指数（或伸展指数 $e^{-\lambda' t^{1/s}}$）速率衰减至零，且 $f(t,x,v)\rightharpoonup f_{\pm\infty}(v)$（$t\to\pm\infty$）。

**证明（线性机制与非线性回波概述）.** 对 (1)，纯自由输运解 $\widetilde{h}_k^{\mathrm{free}}(t,v)=\widetilde{h}_{0,k}(v)e^{-ik\cdot vt}$ 给出 $\widetilde{\rho}_k^{\mathrm{free}}(t)=\widehat{h}_{0,k}(kt)$，由解析性知 $|\widetilde{\rho}_k^{\mathrm{free}}(t)|\le C_0 e^{-\lambda|k|t}$。将 (6.24) 逆变换为 Volterra 方程 $\widetilde{\rho}_k(t)+\int_0^t K_k(t-s)\widetilde{\rho}_k(s)\,\mathrm{d} s=\widetilde{\rho}_k^{\mathrm{free}}(t)$，其中 $K_k(\tau)=\tau\widehat{f^0}(k\tau)=O(\tau e^{-\lambda|k|\tau})$。因 $D(k,\omega)=1+\int_0^\infty e^{i\omega\tau}K_k(\tau)\,\mathrm{d}\tau$ 在 $\operatorname{Im}\omega\ge 0$ 有一致下界 $\kappa_0$，其可解析延拓至某闭半平面 $\operatorname{Im}\omega\ge-\lambda'|k|$（$\lambda'\in(0,\lambda)$）且无零点。乘权 $e^{\lambda'|k|t}$ 后在 $L^2_t$ 中用 Plancherel 定理和无零点条件求逆，再将加权 $L^2_t$ 界代回 Volterra 方程，对卷积使用 Cauchy–Schwarz 不等式，即得 (6.26)。

对 (2)，非线性卷积 $E\cdot\nabla_v h$ 可将高速度丝化模态 $\eta\sim k_1 t$ 通过另一空间模态 $k_2$ 在共振时刻 $t_{\mathrm{echo}}\approx\eta/|k_2|$ 折返至低频密度，诱发**等离子体回波**（plasma echo）。在有限 Sobolev 正则性下级联回波可破坏阻尼；而在 Gevrey-$s$（$s<3$）类中，滑动权重 $e^{\lambda(t)\langle k,\eta+kt\rangle^{1/s}}$ 的超多项式衰减足以压制回波放大，锁定全局阻尼。 $\blacksquare$

#### 例 6.17（一维 Maxwellian 等离子体色散与弱 Landau 阻尼率）

取 $k>0$。对 $f^0(v)=(2\pi)^{-1/2}e^{-v^2/2}$，记 $\zeta\coloneqq\frac{\omega}{\sqrt{2}k}$ 与复等离子体色散函数 $Z(\zeta)\coloneqq\frac{1}{\sqrt{\pi}}\int_{\mathbb{R}}\frac{e^{-s^2}}{s-\zeta}\,\mathrm{d} s=i\sqrt{\pi}e^{-\zeta^2}\operatorname{erfc}(-i\zeta)$，则 (6.24) 化为 $D(k,\omega)=1+\frac{1}{k^2}(1+\zeta Z(\zeta))$。在长波极限 $k\ll 1$（$|\zeta|\gg 1$，延拓至 $\operatorname{Im}\zeta<0$）下代入 $Z(\zeta)\sim-\zeta^{-1}-\frac{1}{2}\zeta^{-3}-\frac{3}{4}\zeta^{-5}+i\sqrt{\pi}e^{-\zeta^2}$，即得 Bohm–Gross 频率 $\omega_r\approx\sqrt{1+3k^2}$ 与弱 Landau 阻尼率

$$
\gamma_L(k) \approx -\sqrt{\frac{\pi}{8}}\,\frac{1}{k^3}\exp\!\left(-\frac{1}{2k^2} - \frac{3}{2}\right) < 0.
$$

对 $k=0.5$，直接数值求解 $D(k,\omega)=0$ 得精确根 $\omega_r\approx 1.41566,\,\gamma_L\approx -0.15336$。

### 1D1V Vlasov–Poisson 半拉格朗日求解器：线性 Landau 阻尼与非线性回弹

以 Strang 时间分裂 FFT 谱移位求解一维周期 Vlasov–Poisson 方程，依次验证：(a) 线性微扰（$\alpha=0.01$）的衰减率精确匹配例 6.17 理论值且微观 $L^2$ 范数守恒；(b) 强扰动（$\alpha=0.5$）下电场先衰减后因势阱粒子俘获而回弹。

```python
import numpy as np
from scipy.special import wofz
from scipy.optimize import root

def vp_solve(f0_fn, L, vmax, nx, nv, dt, nsteps):
    x = np.linspace(0.0, L, nx, endpoint=False)
    v = np.linspace(-vmax, vmax, nv, endpoint=False)
    dx, dv = L / nx, 2.0 * vmax / nv
    kx = 2.0 * np.pi * np.fft.fftfreq(nx, d=dx)
    kv = 2.0 * np.pi * np.fft.fftfreq(nv, d=dv)
    f = f0_fn(x[:, None], v[None, :]).astype(np.float64)
    sx = np.exp(-1j * kx[:, None] * v[None, :] * (0.5 * dt))

    def get_E(arr):
        rk = np.fft.fft(np.sum(arr, axis=1) * dv - 1.0)
        Ek = np.zeros_like(rk)
        nz = kx != 0
        Ek[nz] = -1j * rk[nz] / kx[nz]
        return np.fft.ifft(Ek).real

    En, l2 = np.empty(nsteps + 1), np.empty(nsteps + 1)
    for n in range(nsteps + 1):
        E = get_E(f)
        En[n], l2[n] = np.sqrt(np.sum(E * E) * dx), np.sum(f * f) * dx * dv
        if n < nsteps:
            f = np.fft.ifft(np.fft.fft(f, axis=0) * sx, axis=0).real
            sv = np.exp(-1j * get_E(f)[:, None] * kv[None, :] * dt)
            f = np.fft.ifft(np.fft.fft(f, axis=1) * sv, axis=1).real
            f = np.fft.ifft(np.fft.fft(f, axis=0) * sx, axis=0).real
    return np.arange(nsteps + 1) * dt, En, l2

k0 = 0.5
L = 2.0 * np.pi / k0
def disp(xy):
    z = (xy[0] + 1j * xy[1]) / (np.sqrt(2.0) * k0)
    D = 1.0 + (1.0 + z * 1j * np.sqrt(np.pi) * wofz(z)) / (k0 ** 2)
    return [D.real, D.imag]

_, gam_th = root(disp, [1.4, -0.15]).x
maxw = lambda x, v, a: np.exp(-0.5 * v ** 2) / np.sqrt(2.0 * np.pi) * (
    1.0 + a * np.cos(k0 * x)
)
ts, En, l2 = vp_solve(lambda x, v: maxw(x, v, 0.01), L, 6.0, 32, 128, 0.1, 250)
pks = [i for i in range(1, len(En) - 1) if En[i] > En[i - 1]
       and En[i] > En[i + 1] and 2.0 <= ts[i] <= 20.0]
gam_num, _ = np.polyfit(ts[pks], np.log(En[pks]), 1)
assert abs(gam_num - gam_th) / abs(gam_th) < 0.01
assert abs(l2[-1] - l2[0]) / l2[0] < 1e-11

ts2, En2, l2_2 = vp_solve(lambda x, v: maxw(x, v, 0.5), L, 6.0, 64, 128, 0.1, 350)
imin = int(np.argmin(En2[:200]))
assert En2[imin] < 0.02 * En2[0] and np.max(En2[imin:]) > 10.0 * En2[imin]
assert abs(l2_2[-1] - l2_2[0]) / l2_2[0] < 5e-3
```

> [!WARNING] 动理学理论中的三类典型概念误区
> 1. **Loschmidt 反演悖论与 H-定理来源**：微观力学时间可逆，Lanford 定理在 $[-t_0,0]$ 上同样成立（但导出 $-Q$）；不可逆性完全来自 $t=0$ 施加的碰撞前分子混沌假设，碰撞后的多体关联被编码在重碰撞零测集中。
> 2. **将 Landau 阻尼误解为熵增耗散**：无碰撞 Vlasov–Poisson 方程严格守恒 Gibbs 熵与一切 Casimir 泛函；电场衰减源于速度相混合导致的弱收敛 $f(t)\rightharpoonup f_\infty$，若缺乏足够 Gevrey 正则性，非线性回波可能破坏阻尼。
> 3. **将 Landau–Coulomb 方程简单类比为爆破半线性热方程**：式 (6.9) 虽含 $+8\pi f^2$，但非局部扩散矩阵 $\bar{a}[f]$ 的球面几何使 Fisher 信息单调递减并锁住三维 $L^3$ 范数，彻底排除了有限时间爆破。

> [!NOTE] Hilbert 第六问题的多尺度贯通与跨卷坐标
> 微观、介观与宏观动理学极限构成如下多尺度图谱：
>
> ![矢量示意图](./figures/tikz-b6bcdc0680.svg)
>
> 跨卷坐标：(1) 微观保体积辛流承接第 1 章分析力学，流体极限衔接第 4 章 Euler 与 Navier–Stokes 方程；(2) 第 6.2 节亚热化交换子机制与卷十第 15 章欠阻尼 Langevin 动力学属于同一退化扩散几何；(3) 第 6.4 节 Dobrušin $W_1$ 稳定性直接依托卷十第 16 章最优传输与 Kantorovich–Rubinstein 对偶。

## 本章习题

1. **6.1** **[基础]**  设碰撞核 $B(|v-v_*|,\cos\theta)>0$ 对几乎所有参数严格为正，$f(v)>0$ 为快速衰减光滑分布函数。请独立利用四重对合变量代换，验证 $\int_{{\mathbb{R}}^d} Q(f,f)\,\varphi(v)\,\mathrm{d} v = 0$ 对 $\varphi\in\{1,v_1,\dots,v_d,|v|^2\}$ 成立，并严格证明熵耗散 $D(f)=0$ 当且仅当 $f$ 为某个 Maxwellian 分布 $M_{\rho,u,T}(v)$。
2. **6.2** **[基础]**  考虑空间齐次 BGK 松弛模型 $\partial_t f(t,v) = \nu\bigl(M[f](v) - f(t,v)\bigr)$（常数 $\nu>0$），其中 $M[f]$ 是与 $f$ 具有相同质量 $\rho$、体速度 $u$ 与温度 $T$ 的 Maxwellian 分布。证明 $\rho,u,T$ 随时间严格守恒，求出任意初值 $f_0(v)$ 时的精确闭式解 $f(t,v)$，并利用凸性证明相对熵 $H(f(t)\mid M[f_0])$ 以不低于 $\nu$ 的指数速率单调衰减。
3. **6.3** **[进阶]**  对标度化 Boltzmann 方程 $\partial_t f_\varepsilon + v\cdot\nabla_x f_\varepsilon = \varepsilon^{-1} Q(f_\varepsilon,f_\varepsilon)$ 作 Hilbert 展开 $f_\varepsilon = f_0 + \varepsilon f_1 + \cdots$。已知零阶项为局域 Maxwellian $M_{\rho,u,T}(v)$，请直接计算 $M_{\rho,u,T}$ 的前几阶速度矩，由一阶方程的碰撞不变量正交条件完整导出 $d$ 维可压 Euler 方程组 (6.16)，并证明三维情形线性声波的绝热传播速度为 $c_s = \sqrt{\frac{5}{3} T}$。
4. **6.4** **[进阶]**  在定理 6.15 的正则性与非退化假设下，对一维周期域上的 Vlasov–Poisson 方程在空间齐次平衡态 $f^0(v)$ 附近线性化，应用空间 Fourier 变换与时间 Laplace 变换推导色散函数 $D(k,\omega) = 1 - \frac{1}{k^2}\int_{\mathbb{R}}\frac{(f^0)'(v)}{v-\omega/k}\,\mathrm{d} v$（$\operatorname{Im}\omega>0$）。结合 Sokhotski–Plemelj 公式与辐角原理，证明不稳定模存在时必有局部极小值点满足 Penrose 判准 (6.25)，并对对称双峰分布说明不稳定波数区间 $(0, k_{\mathrm{crit}})$ 的产生机制。
5. **6.5** **[挑战]**  考虑二维欧氏空间 ${\mathbb{R}}^2$ 上 Vlasov 方程的正则化库仑力核 $K_\delta(x) \coloneqq \frac{1}{2\pi}\frac{x}{|x|^2+\delta^2}$（$\delta>0$）。计算 $K_\delta$ 关于欧氏范数的精确 Lipschitz 常数 $L_\delta = \sup_x \|\nabla K_\delta(x)\|_2$，应用 Dobrušin 稳定性证明两弱解间的 $W_1$ 估计；进而设经验测度初值满足 $W_1(\mu_N(0),f_0)\le C N^{-\alpha}$（$\alpha>0$），求在有限时间 $[0,T]$ 上保证 $W_1(\mu_N^{\delta_N}(t), f^{\delta_N}(t))\to 0$ 所需的截断尺度 $\delta_N$ 下界阶，并说明其对数瓶颈的根源。
6. **6.6** **[编程]**  编写自包含 Python（NumPy/SciPy）程序，用时间分裂半拉格朗日法模拟 1D1V 对称暖双流平衡态 $f^0(v)=\frac{1}{2\sqrt{2\pi}\sigma}\bigl(e^{-(v-u_0)^2/(2\sigma^2)}+e^{-(v+u_0)^2/(2\sigma^2)}\bigr)$（取 $u_0=1.5,\,\sigma=0.4,\,k=0.5$）在微小余弦扰动下的双流不稳定性。计算 Penrose 临界波数 $k_{\mathrm{crit}}$ 验证 $k < k_{\mathrm{crit}}$，借色散函数求根获得理论增长率 $\gamma_{\mathrm{th}}$，在指数增长窗口内拟合电场 $L^2$ 范数的数值增长率 $\gamma_{\mathrm{num}}$，并以断言验证相对误差小于 $1\%$ 且微观 $L^2$ 范数近似守恒。
