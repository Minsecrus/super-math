# 第 2 章 向量场流、Lie 导数与 Frobenius 可积性

> [!TIP] 流、导数与运动的可达性：从速度场到几何约束
> 第 1 章从代数导子的观点建立了切丛与向量场空间 ${\mathfrak{X}}(M)$。从动力学的视角看，光滑向量场 $X\in{\mathfrak{X}}(M)$ 同时刻画了流形上的定常速度场：质点沿速度场漂移便生成单参数微分同胚族（*流*），而顺流观察各类几何量（函数、向量场、微分形式与张量场）的瞬时变化率即得 *Lie 导数* $\mathcal{L}_X$。
>
> 由此自然引出两类贯通现代几何与控制论的核心问题：第一，两股流 $\Phi_t^X$ 与 $\Phi_s^Y$ 何时可交换？答案精确落于 Lie 括号 $[X,Y]$ 是否为零。第二，若每点仅允许沿切空间的 $k$ 维子空间 $\mathcal{D}_p\subset T_pM$ 移动（例如无滑移滚动的独轮车或平行泊车），质点的全部可达位置是被锁死在某个 $k$ 维子流形上，还是能借助不同方向的来回切换“扭出”缺失维度从而抵达整个空间？*Frobenius 可积性定理*以对合条件 $[\Gamma(\mathcal{D}),\Gamma(\mathcal{D})]\subseteq\Gamma(\mathcal{D})$ 划定了可积与非完整运动的精确分界线。
>
> 在四大试水标本上，这一分化一目了然：$S^1$ 上的 $\partial_\theta$ 生成圆周旋转，$T^2$ 上的 $\partial_\theta,\partial_\phi$ 处处线性无关且彼此对易，其流生成环面平移群；而 $S^2$ 上绕三根坐标轴旋转的向量场满足非交换的 ${\mathfrak{so}}(3)$ 对易关系，彼此无法同时拉直为坐标网；在 ${\mathbb{R}}^3$ 中，处处光滑的接触平面场 $\ker(\mathrm{d} z - x\,\mathrm{d} y)$ 更是不存在任何二维积分子流形。

## 2.1 单参数微分同胚流、Lie 括号与李代数结构

将常微分方程的局部理论移植到光滑流形上，积分曲线与局部流在无穷小对称（向量场）与有限对称（微分同胚）之间架起桥梁。

> [!NOTE] 定义 2.1（积分曲线、局部流与完备向量场）
> 设 $M$ 为光滑流形，$X\in{\mathfrak{X}}(M)$。
>
> 1. 光滑曲线 $\gamma: I\to M$（$I\subseteq{\mathbb{R}}$ 为开区间）称为 $X$ 的**积分曲线**（integral curve），若对所有 $t\in I$，
>
> $$
> \dot{\gamma}(t) \coloneqq \mathrm{d}\gamma_t\!\left(\left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=t}\right) = X_{\gamma(t)}.
> $$
> 2. 设 $\mathcal{D}\subseteq{\mathbb{R}}\times M$ 为包含 $\{0\}\times M$ 的开集，且对每点 $p\in M$，切片 $I_p=\{t\in{\mathbb{R}}: (t,p)\in\mathcal{D}\}$ 均为含 $0$ 的开区间。光滑映射 $\Phi:\mathcal{D}\to M$（记 $\Phi_t(p)=\Phi(t,p)$）称为 $X$ 生成的**局部流**（local flow），若对每点 $p\in M$：
>
> - $\Phi_0(p)=p$，且 $t\mapsto\Phi_t(p)$ 是 $X$ 过 $p$ 的积分曲线；
> - **局部群律**：只要 $(s,p),(t,\Phi_s(p)),(t+s,p)\in\mathcal{D}$，恒有 $\Phi_t(\Phi_s(p))=\Phi_{t+s}(p)$。
> 3. 若极大局部流的定义域满足 $\mathcal{D}={\mathbb{R}}\times M$，则称 $X$ 为**完备向量场**（complete vector field），此时 $\{\Phi_t\}_{t\in{\mathbb{R}}}$ 构成群同态 ${\mathbb{R}}\to\operatorname{Diff}(M)$，称为**单参数微分同胚群**（亦简称**全局流**）。

> [!IMPORTANT] 定理 2.2（极大局部流的存在唯一性与紧流形完备性）
> 设 $X\in{\mathfrak{X}}(M)$ 为光滑流形 $M$ 上的光滑向量场。
>
> 1. 存在唯一的极大开集 $\mathcal{D}\subseteq{\mathbb{R}}\times M$（含 $\{0\}\times M$）及唯一的极大局部流 $\Phi:\mathcal{D}\to M$ 以 $X$ 为无穷小生成元，且对每个固定 $t$，映射 $\Phi_t:\mathcal{D}_t\to\mathcal{D}_{-t}$ 为开集间的微分同胚，逆为 $\Phi_{-t}$（其中 $\mathcal{D}_t=\{p\in M: (t,p)\in\mathcal{D}\}$）。
> 2. 若 $X$ 具有紧致支集（特别地，若 $M$ 为紧致流形），则 $X$ 必为完备向量场。

**证明.** (1) 在局部图卡 $(U,\varphi)$ 下写 $X=\sum_{i=1}^n X^i(x)\frac{\partial}{\partial x^i}$，积分曲线方程即一阶自治常微分方程组 $\dot{x}^i(t)=X^i(x^1(t),\dots,x^n(t))$。由卷三第 3、14 章常微分方程解的存在唯一性与对初值的光滑依赖定理，对每点 $p\in M$ 存在预紧开邻域 $V_p\subseteq U$ 与 $\varepsilon_p>0$，使光滑局部流 $\Phi^{(p)}:(-\varepsilon_p,\varepsilon_p)\times V_p\to M$ 存在且唯一。

对任意固定点 $p$，若两条积分曲线 $\gamma_1,\gamma_2$ 均过 $p$（$\gamma_1(0)=\gamma_2(0)=p$），记它们重合的集合为 $E=\{t\in I_1\cap I_2:\gamma_1(t)=\gamma_2(t)\}$。因 $M$ 为 Hausdorff 空间，$E$ 在 $I_1\cap I_2$ 中闭；而由局部唯一性，$E$ 又开；结合 $0\in E$ 与区间连通性，必有 $E=I_1\cap I_2$。由此可将过 $p$ 的一切积分曲线取并得到唯一极大积分曲线 $\gamma_p:(a(p),b(p))\to M$，并令 $\mathcal{D}=\{(t,p): t\in(a(p),b(p))\}$，$\Phi(t,p)=\gamma_p(t)$。

为验证 $\mathcal{D}$ 开且 $\Phi$ 光滑，对 $(t_0,p_0)\in\mathcal{D}$（不妨设 $t_0>0$），紧弧段 $\gamma_{p_0}([0,t_0])$ 可被有限个具有局部流的开集 $V_1,\dots,V_m$ 覆盖。选取分割 $0=s_0<s_1<\cdots<s_m=t_0$ 使 $\gamma_{p_0}([s_{k-1},s_k])\subseteq V_k$ 且 $s_k-s_{k-1}<\varepsilon_k$。将有限个光滑局部流 $\Phi_{s_k-s_{k-1}}^{(k)}$ 依次复合即知 $\Phi$ 在 $(t_0,p_0)$ 的某乘积邻域上定义良好且光滑。对于群律，固定 $s$，曲线 $t\mapsto\Phi_t(\Phi_s(p))$ 与 $t\mapsto\Phi_{t+s}(p)$ 皆为 $X$ 过点 $\Phi_s(p)$ 的积分曲线，由唯一性即相等；特别地 $\Phi_{-t}\circ\Phi_t=\mathrm{id}$ 给出局部微分同胚性。

(2) 取紧集 $K$ 包含 $\operatorname{supp} X$（当 $M$ 紧时可取 $K=M$）。在 $M\setminus K$ 上 $X\equiv 0$，积分曲线恒定，全局存在。对每点 $p\in K$，存在开邻域 $U_p$ 与 $\varepsilon_p>0$ 使 $(-\varepsilon_p,\varepsilon_p)\times U_p\subseteq\mathcal{D}$。由 $K$ 的紧致性取有限子覆盖 $U_{p_1},\dots,U_{p_r}$，令 $\varepsilon=\min(\varepsilon_{p_1},\dots,\varepsilon_{p_r})>0$。于是 $(-\varepsilon,\varepsilon)\times M\subseteq\mathcal{D}$。

对任意 $t\in{\mathbb{R}}$，取正整数 $N$ 使 $|t|/N<\varepsilon$，定义 $\widetilde{\Phi}_t \coloneqq (\Phi_{t/N})^N : M\to M$。容易验证当 $|s|/N, |t|/N, |s+t|/N<\varepsilon$ 时，由局部群律 $\Phi_{t/N}\circ\Phi_{s/N}=\Phi_{(t+s)/N}=\Phi_{s/N}\circ\Phi_{t/N}$，两映射可交换，故

$$
\widetilde{\Phi}_t\circ\widetilde{\Phi}_s
  = (\Phi_{t/N})^N(\Phi_{s/N})^N
  = (\Phi_{(t+s)/N})^N = \widetilde{\Phi}_{t+s}.
$$

由此 $t\mapsto\widetilde{\Phi}_t(p)$ 是定义在全实轴 ${\mathbb{R}}$ 上过 $p$ 的积分曲线，故 $\mathcal{D}={\mathbb{R}}\times M$，$X$ 完备。 $\blacksquare$

> [!WARNING] 有限时间爆破与拓扑缺失：非完备向量场反例
> 紧致性条件不可轻易去掉，以下两个简单反例揭示不完备性的两种根源：
>
> 1. **无穷远有限时间爆破**：在 ${\mathbb{R}}$ 上取光滑向量场 $X=x^2\frac{\partial}{\partial x}$，常微分方程 $\dot{x}=x^2$ 过初值 $x_0$ 的极大积分曲线为
>
> $$
> \Phi_t(x_0) = \frac{x_0}{1 - t x_0}.
> $$
>
>   当 $x_0>0$ 时存在区间仅为 $(-\infty, 1/x_0)$，质点在有限时间 $t=1/x_0$ 逃逸至 $+\infty$。尽管对每个 $x_0$ 都有开邻域上的局部流，但时间步长 $\varepsilon(x_0)$ 随 $x_0\to\infty$ 趋于零，无法取一致下界。
> 2. **流形拓扑不完备**：在挖去原点的平面 $M={\mathbb{R}}^2\setminus\{0\}$ 上取常向量场 $X=\partial_x$。向量场处处有界，但从 $(-1,0)$ 出发的积分曲线 $(t-1,0)$ 在 $t=1$ 时撞上缺失的原点而终止。

第 1 章证明了 ${\mathfrak{X}}(M)\cong\operatorname{Der}_{\mathbb{R}}(C^\infty(M))$。两个导子的普通复合 $X\circ Y$ 含二阶导数，不再是导子；但取其交换子后二阶混合偏导精确抵消，重新回到一阶导子空间。

> [!NOTE] 定义 2.3（Lie 括号）
> 对任意 $X,Y\in{\mathfrak{X}}(M)$，定义它们的 **Lie 括号** $[X,Y]\in{\mathfrak{X}}(M)$ 为作用于光滑函数的交换子：
>
> $$
> [X,Y](f) \coloneqq X\bigl(Y(f)\bigr) - Y\bigl(X(f)\bigr),
>   \qquad \forall f\in C^\infty(M).
> $$

> [!IMPORTANT] 命题 2.4（Lie 括号的局部公式、李代数结构与自然性）
> 设 $X,Y,Z\in{\mathfrak{X}}(M)$，$f,g\in C^\infty(M)$。
>
> 1. $[X,Y]$ 确为光滑向量场；在局部坐标 $(x^1,\dots,x^n)$ 下若 $X=\sum_i X^i\partial_{x^i}$、$Y=\sum_j Y^j\partial_{x^j}$，则
>
> $$
> [X,Y] = \sum_{k=1}^n \sum_{i=1}^n
>     \left(X^i\frac{\partial Y^k}{\partial x^i}
>     - Y^i\frac{\partial X^k}{\partial x^i}\right)\frac{\partial}{\partial x^k}. \tag{2.1}
> $$
> 2. 括号满足 ${\mathbb{R}}$-双线性、反对称性 $[X,Y]=-[Y,X]$，以及 **Jacobi 恒等式**：
>
> $$
> \bigl[X,[Y,Z]\bigr] + \bigl[Y,[Z,X]\bigr] + \bigl[Z,[X,Y]\bigr] = 0.
> $$
>
>   从而 $({\mathfrak{X}}(M),[\cdot,\cdot])$ 构成实向量空间上的（一般为无穷维）李代数（参见卷四第 13 章）。
> 3. 对光滑函数乘法，括号不是 $C^\infty(M)$-双线性的，而满足导子修正律：
>
> $$
> [fX, gY] = fg[X,Y] + f(Xg)Y - g(Yf)X.
> $$
> 4. **$f$-相关向量场的自然性**：设 $F:M\to N$ 为光滑映射。若向量场 $X\in{\mathfrak{X}}(M)$ 与 $\widetilde{X}\in{\mathfrak{X}}(N)$ 满足 $\mathrm{d} F_p(X_p)=\widetilde{X}_{F(p)}$（$\forall p\in M$），称 $X$ 与 $\widetilde{X}$ 是 **$F$-相关的**（记作 $X\sim_F\widetilde{X}$）。若 $X_1\sim_F\widetilde{X}_1$ 且 $X_2\sim_F\widetilde{X}_2$，则 $[X_1,X_2]\sim_F[\widetilde{X}_1,\widetilde{X}_2]$；特别当 $F$ 为微分同胚时，$F_*[X_1,X_2]=[F_*X_1,F_*X_2]$。

**证明.** (1) 检验 Leibniz 法则：对 $u,v\in C^\infty(M)$，

$$
\begin{aligned}
XY(uv) &= X\bigl(uYv + vYu\bigr) \\
         &= (Xu)(Yv) + u(XYv) + (Xv)(Yu) + v(XYu),
\end{aligned}
$$

交换 $X,Y$ 后相减，交叉一阶项 $(Xu)(Yv)+(Xv)(Yu)$ 精确抵消，余下 $[X,Y](uv)=u[X,Y]v + v[X,Y]u$。由第 1 章结论知 $[X,Y]\in{\mathfrak{X}}(M)$。取 $u=x^k$ 即得坐标公式 (2.1)（亦可见二阶偏导因 Schwarz 对称定理相互抵消）。

(2) 将 $[X,[Y,Z]]$ 展开为结合代数 $\operatorname{End}_{\mathbb{R}}(C^\infty(M))$ 中的算子乘积 $XYZ - XZY - YZX + ZYX$，轮换 $X,Y,Z$ 后 12 项两两正负相消，总和恒为零。

(3) 对任意 $h\in C^\infty(M)$ 直接计算：

$$
\begin{aligned}
[fX, gY](h) &= fX\bigl(g(Yh)\bigr) - gY\bigl(f(Xh)\bigr) \\
              &= f(Xg)(Yh) + fg(XYh) - g(Yf)(Xh) - fg(YXh),
\end{aligned}
$$

合并同类项即得修正律。

(4) 显然 $X\sim_F\widetilde{X}$ 等价于对所有 $h\in C^\infty(N)$ 恒有 $X(h\circ F)=(\widetilde{X}h)\circ F$。若 $X_i\sim_F\widetilde{X}_i$（$i=1,2$），则对任意 $h\in C^\infty(N)$：

$$
\begin{aligned}
[X_1,X_2](h\circ F)
  &= X_1\bigl(X_2(h\circ F)\bigr) - X_2\bigl(X_1(h\circ F)\bigr) \\
  &= X_1\bigl((\widetilde{X}_2 h)\circ F\bigr)
     - X_2\bigl((\widetilde{X}_1 h)\circ F\bigr) \\
  &= \bigl([\widetilde{X}_1,\widetilde{X}_2]h\bigr)\circ F,
\end{aligned}
$$

即 $[X_1,X_2]\sim_F[\widetilde{X}_1,\widetilde{X}_2]$。 $\blacksquare$

#### 例 2.5（$S^2$ 上的旋转向量场与 ${\mathfrak{so}}(3)$）

在 ${\mathbb{R}}^3$ 上考虑绕三根坐标轴的无穷小旋转向量场

$$
R_1 = y\partial_z - z\partial_y, \quad
  R_2 = z\partial_x - x\partial_z, \quad
  R_3 = x\partial_y - y\partial_x.
$$

因为每个 $R_k$ 都与球面法向量 $x\partial_x+y\partial_y+z\partial_z$ 正交，故它们与包含映射 $\iota: S^2\hookrightarrow{\mathbb{R}}^3$ 相关，限制为 $S^2$ 上的光滑切向量场。直接套用 (2.1)（或对坐标函数 $x,y,z$ 作用）可得

$$
[R_1,R_2] = -R_3, \qquad
  [R_2,R_3] = -R_1, \qquad
  [R_3,R_1] = -R_2.
$$

三者张成 ${\mathfrak{X}}(S^2)$ 的一个三维李子代数，同构于李代数 ${\mathfrak{so}}(3)$；它们的非零括号直接反映了三维空间中绕不同轴的有限旋转不可交换。

## 2.2 Lie 导数、张量场与分布

为了沿流微分化切向量场、微分形式乃至一般张量场，先简要引入余切丛与张量场的记号。

> [!NOTE] 定义 2.6（余切丛、张量场、拉回与推前）
> 1. $M$ 的**余切丛**定义为 $T^*M=\bigsqcup_{p\in M}T_p^*M$，局部图卡坐标为 $(x^1,\dots,x^n,\xi_1,\dots,\xi_n)$（对应 $\sum\xi_i(\mathrm{d} x^i)_p$），构成 $2n$ 维光滑流形。其光滑截面称为**微分 1-形式**，全体记作 $\Omega^1(M)$。
> 2. 对非负整数 $r,s$，点 $p$ 处的 $(r,s)$-张量空间为 $T^r_s(T_pM) = (T_pM)^{\otimes r}\otimes (T_p^*M)^{\otimes s}$。并集 $T^r_s M=\bigsqcup_{p\in M}T^r_s(T_pM)$ 的光滑截面称为 **$(r,s)$-型光滑张量场**，全体记作 $\mathcal{T}^r_s(M)$（特别地 $\mathcal{T}^0_0(M)=C^\infty(M)$，$\mathcal{T}^1_0(M)={\mathfrak{X}}(M)$，$\mathcal{T}^0_1(M)=\Omega^1(M)$）。在局部坐标下它写作
>
> $$
> T = \sum T^{i_1\dots i_r}_{j_1\dots j_s}(x)\,
>         \partial_{x^{i_1}}\otimes\cdots\otimes\partial_{x^{i_r}}
>         \otimes\mathrm{d} x^{j_1}\otimes\cdots\otimes\mathrm{d} x^{j_s}.
> $$
> 3. 设 $\varphi:M\to N$ 为微分同胚。定义**拉回算子** $\varphi^*:\mathcal{T}^r_s(N)\to\mathcal{T}^r_s(M)$：对函数 $(\varphi^* f)=f\circ\varphi$；对向量场 $(\varphi^* Y)_p = (\mathrm{d}\varphi_p)^{-1}(Y_{\varphi(p)})$；对 1-形式 $(\varphi^*\omega)_p(v)=\omega_{\varphi(p)}(\mathrm{d}\varphi_p(v))$；对一般张量场按多重线性延伸：
>
> $$
> \begin{gathered}
> (\varphi^* T)_p(\alpha^1,\dots,\alpha^r, v_1,\dots,v_s) \\
>     = T_{\varphi(p)}\bigl((\varphi^{-1})^*\alpha^1,\dots,
>       \mathrm{d}\varphi_p(v_1),\dots,\mathrm{d}\varphi_p(v_s)\bigr).
> \end{gathered}
> $$
>
>   相应地，定义**推前算子** $\varphi_*=(\varphi^{-1})^*$。

由于流 $\Phi_t$ 在每点小邻域内均为局部微分同胚，它可将 $\Phi_t(p)$ 处的张量拉回至同一纤维 $T^r_s(T_pM)$ 中再作差求极限。

> [!NOTE] 定义 2.7（Lie 导数）
> 设 $X\in{\mathfrak{X}}(M)$ 生成局部流 $\Phi_t$，$T\in\mathcal{T}^r_s(M)$ 为光滑张量场。定义 $T$ 沿 $X$ 的 **Lie 导数** $\mathcal{L}_X T\in\mathcal{T}^r_s(M)$ 为
>
> $$
> (\mathcal{L}_X T)_p \coloneqq \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} (\Phi_t^* T)_p
>   = \lim_{t\to 0}\frac{(\Phi_t^* T)_p - T_p}{t},
>   \qquad \forall p\in M.
> $$

下面定理表明 Lie 导数将几何的“流拉回求导”与代数的“Lie 括号及张量导子”统一起来。

> [!IMPORTANT] 定理 2.8（Lie 导数的基本恒等式与 $\mathcal{L}_X Y={[X,Y]}$）
> 设 $X,Y\in{\mathfrak{X}}(M)$，$f\in C^\infty(M)$，$\omega\in\Omega^1(M)$，$S,T$ 为任意光滑张量场。则：
>
> 1. $\mathcal{L}_X f = X(f) = \mathrm{d} f(X)$；
> 2. $\mathcal{L}_X Y = [X,Y]$；
> 3. **张量积 Leibniz 法则**：$\mathcal{L}_X(S\otimes T)=(\mathcal{L}_X S)\otimes T + S\otimes(\mathcal{L}_X T)$，且 $\mathcal{L}_X$ 与任意缩并算子可交换；
> 4. 对 1-形式 $\omega\in\Omega^1(M)$，有
>
> $$
> (\mathcal{L}_X\omega)(Y) = X\bigl(\omega(Y)\bigr) - \omega([X,Y]), \tag{2.2}
> $$
>
>   更一般地，对任意 $(0,s)$-协变张量场 $T$，
>
> $$
> (\mathcal{L}_X T)(Y_1,\dots,Y_s)
>     = X\bigl(T(Y_1,\dots,Y_s)\bigr)
>       - \sum_{k=1}^s T(Y_1,\dots,[X,Y_k],\dots,Y_s);
> $$
> 5. $\mathcal{L}_X$ 是由条件 (1)–(3) 唯一确定的张量代数导子，且满足 $[\mathcal{L}_X,\mathcal{L}_Y]=\mathcal{L}_{[X,Y]}$。

**证明.** (1) $(\mathcal{L}_X f)(p)=\left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0}f(\Phi_t(p))=X_p(f)$。

(2) 固定点 $p\in M$ 与任意 $f\in C^\infty(M)$。由 $(\Phi_t^* Y)_p = (\mathrm{d}\Phi_{-t})_{\Phi_t(p)}(Y_{\Phi_t(p)})$，按推前定义有

$$
\bigl((\Phi_t^* Y)_p\bigr)(f)
  = Y_{\Phi_t(p)}(f\circ\Phi_{-t}).
$$

引入二元光滑函数 $F(s,t) \coloneqq Y_{\Phi_s(p)}(f\circ\Phi_{-t})$（在 $(0,0)$ 的小邻域光滑），则上式恰为 $F(t,t)$。由二元链式法则：

$$
(\mathcal{L}_X Y)_p(f) = \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} F(t,t)
  = \frac{\partial F}{\partial s}(0,0) + \frac{\partial F}{\partial t}(0,0).
$$

先算第一项：固定 $t=0$ 得 $F(s,0)=(Yf)(\Phi_s(p))$，求导即得 $\frac{\partial F}{\partial s}(0,0)=X_p(Yf)$。再算第二项：固定 $s=0$，在 $p$ 处局部坐标下写 $Y_p=\sum_i Y^i(p)\partial_{x^i}|_p$，由光滑函数混合偏导交换性（$t$ 与 $x^i$ 偏导可换序）得

$$
\frac{\partial F}{\partial t}(0,0)
  = \left.\frac{\partial}{\partial t}\right|_{t=0} Y_p(f\circ\Phi_{-t})
  = Y_p\!\left(\left.\frac{\partial}{\partial t}\right|_{t=0} f\circ\Phi_{-t}\right)
  = Y_p(-Xf).
$$

两项相加即得 $(\mathcal{L}_X Y)_p(f) = X_p(Yf) - Y_p(Xf) = [X,Y]_p(f)$。因 $f,p$ 任意，故 $\mathcal{L}_X Y=[X,Y]$。

(3) 由拉回保持张量积 $\Phi_t^*(S\otimes T)=(\Phi_t^* S)\otimes(\Phi_t^* T)$，利用双线性乘积的求导法则立得 Leibniz 法则。再由拉回与缩并自然可交换（例如 $(\Phi_t^*\omega)_p((\Phi_t^* Y)_p)=\omega_{\Phi_t(p)}(Y_{\Phi_t(p)})=(\Phi_t^*(\omega(Y)))(p)$），对 $t=0$ 求导并套用乘积法则直接推出 $\mathcal{L}_X$ 与缩并可交换。

(4) 对缩并等式 $\mathcal{L}_X(\omega(Y))=(\mathcal{L}_X\omega)(Y)+\omega(\mathcal{L}_X Y)$ 代入 (1) 与 (2) 即得 (2.2)；一般 $(0,s)$-张量同理由多次缩并归纳即得。

(5) 任意张量场在局部可写成函数、向量场与 1-形式张量积的有限和，而 $\mathcal{L}_X$ 在 1-形式上的作用已被 (2.2) 唯一确定，故唯一性成立。最后，$[\mathcal{L}_X,\mathcal{L}_Y]=\mathcal{L}_X\mathcal{L}_Y-\mathcal{L}_Y\mathcal{L}_X$ 仍是与缩并可交换的张量导子，它在函数上与 $\mathcal{L}_{[X,Y]}$ 相等，在向量场上由 Jacobi 恒等式有 $[X,[Y,Z]]-[Y,[X,Z]]=[[X,Y],Z]$ 亦相等，由唯一性即得 $[\mathcal{L}_X,\mathcal{L}_Y]=\mathcal{L}_{[X,Y]}$。 $\blacksquare$

有了 $\mathcal{L}_X Y=[X,Y]$，我们立即解决“两股流何时可交换”这一核心几何问题，并得到将对易向量场组同时拉直为坐标轴的引理。

> [!IMPORTANT] 定理 2.9（流的可交换性判据与同时拉直定理）
> 1. 设 $X,Y\in{\mathfrak{X}}(M)$ 生成局部流 $\Phi^X,\Phi^Y$。则两流局部可交换（即对任意 $p\in M$ 及充分小的 $s,t$ 均有 $\Phi_t^X\circ\Phi_s^Y(p)=\Phi_s^Y\circ\Phi_t^X(p)$）当且仅当 $[X,Y]=0$。若 $X,Y$ 完备，则等价于全局恒等式 $\Phi_t^X\circ\Phi_s^Y=\Phi_s^Y\circ\Phi_t^X$（$\forall s,t\in{\mathbb{R}}$）。
> 2. **流盒与同时拉直引理**：设向量场 $X_1,\dots,X_k\in{\mathfrak{X}}(M)$ 在点 $p\in M$ 处线性无关，且在 $p$ 的某邻域内两两对易（$[X_a,X_b]=0$，$1\le a,b\le k$）。则存在 $p$ 附近的局部图卡 $(U,(t^1,\dots,t^n))$，使得在 $U$ 上
>
> $$
> X_a = \frac{\partial}{\partial t^a}, \qquad a=1,\dots,k.
> $$

**证明.** 先建立流拉回的导数公式：对固定 $t_0$，由局部群律 $\Phi_{t_0+h}^* = \Phi_{t_0}^*\circ\Phi_h^*$（其中 $\Phi_t=\Phi_t^X$）及线性映射 $\Phi_{t_0}^*$ 的连续性，得

$$
\left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=t_0} (\Phi_t^* Y)_p
  = \Phi_{t_0}^*\!\left(\left.\frac{\mathrm{d}}{\mathrm{d} h}\right|_{h=0}(\Phi_h^* Y)\right)_p
  = \bigl(\Phi_{t_0}^*(\mathcal{L}_X Y)\bigr)_p. \tag{2.3}
$$

(1) **必要性**：设两流局部可交换。固定充分小 $t$，对等式 $\Phi_{-t}^X\circ\Phi_s^Y\circ\Phi_t^X(p)=\Phi_s^Y(p)$ 关于 $s$ 在 $s=0$ 求导，左端由链式法则给出 $\mathrm{d}\Phi_{-t}^X(Y_{\Phi_t^X(p)})=((\Phi_t^X)^*Y)_p$，右端为 $Y_p$。故 $(\Phi_t^X)^*Y\equiv Y$，再对 $t=0$ 求导得 $[X,Y]=\mathcal{L}_X Y=0$。

**充分性**：若 $[X,Y]=0$，则由 (2.3) 有 $\frac{\mathrm{d}}{\mathrm{d} t}((\Phi_t^X)^*Y)_p=0$，故对区间内所有 $t$ 均有 $(\Phi_t^X)^*Y = (\Phi_0^X)^*Y = Y$，等价于 $(\Phi_t^X)_* Y = Y$。固定 $t$，考察曲线 $\sigma(s)=\Phi_t^X(\Phi_s^Y(p))$：其初值为 $\sigma(0)=\Phi_t^X(p)$，速度为

$$
\dot{\sigma}(s) = \mathrm{d}\Phi_t^X\bigl(Y_{\Phi_s^Y(p)}\bigr)
  = \bigl((\Phi_t^X)_* Y\bigr)_{\sigma(s)} = Y_{\sigma(s)}.
$$

因此 $\sigma(s)$ 是 $Y$ 过 $\Phi_t^X(p)$ 的积分曲线。由积分曲线唯一性，$\Phi_t^X(\Phi_s^Y(p))=\Phi_s^Y(\Phi_t^X(p))$。完备情形只需把任意 $s,t$ 拆分为有限个充分小步长反复应用局部可交换性。

(2) 在 $p$ 处取初始图卡 $(W, (u^1,\dots,u^n))$ 使 $u(p)=0$，经线性变换坐标后不妨设 $X_a(p)=\partial_{u^a}|_p$（$a=1,\dots,k$）。在原点附近的小开集 $V\subseteq{\mathbb{R}}^n$ 上定义光滑映射

$$
\Psi(t^1,\dots,t^k, y^{k+1},\dots,y^n)
  \coloneqq \Phi_{t^1}^{X_1}\circ\cdots\circ\Phi_{t^k}^{X_k}(0,\dots,0,y^{k+1},\dots,y^n).
$$

在原点处直接求偏导：$\mathrm{d}\Psi_0(\partial_{t^a})=X_a(p)=\partial_{u^a}|_p$（$1\le a\le k$），$\mathrm{d}\Psi_0(\partial_{y^\alpha})=\partial_{u^\alpha}|_p$（$k+1\le\alpha\le n$），故 $\mathrm{d}\Psi_0$ 为单位阵（可逆）。由逆函数定理，$\Psi$ 在更小开邻域上是微分同胚，其逆给出新图卡 $(t^1,\dots,t^k,y^{k+1},\dots,y^n)$。最关键的一步：因 $[X_a,X_b]=0$，由 (1) 各流两两可交换。对任意 $a\in\{1,\dots,k\}$，可将 $\Phi_{t^a}^{X_a}$ 移至复合最外层：

$$
\Psi(t,y) = \Phi_{t^a}^{X_a}\!\left(
    \Phi_{t^1}^{X_1}\circ\cdots\circ\widehat{\Phi_{t^a}^{X_a}}\circ\cdots
    \circ\Phi_{t^k}^{X_k}(0,y)\right),
$$

对 $t^a$ 求偏导即得 $\mathrm{d}\Psi(\partial_{t^a}) = X_a\circ\Psi$，即在新坐标下 $X_a = \partial_{t^a}$ 处处成立。 $\blacksquare$

自然地，若我们不仅给定单个或一组向量场，而是在流形每点只指定一个 $k$ 维容许速度子空间，便引出分布的概念。

> [!NOTE] 定义 2.10（光滑分布与对合性）
> 1. $M$ 上的一个 **$k$ 维光滑分布**（smooth distribution）$\mathcal{D}\subseteq TM$ 是为每点 $p\in M$ 指定一个 $k$ 维线性子空间 $\mathcal{D}_p\subseteq T_pM$，并要求每点存在开邻域 $U$ 及 $k$ 个光滑向量场 $X_1,\dots,X_k\in{\mathfrak{X}}(U)$，使得对所有 $q\in U$，
>
> $$
> \mathcal{D}_q = \mathrm{span}_{\mathbb{R}}\{X_1(q),\dots,X_k(q)\}.
> $$
>
>   等价地（局部对偶刻画），每点存在邻域 $U$ 及 $n-k$ 个处处线性无关的光滑 1-形式 $\omega^1,\dots,\omega^{n-k}\in\Omega^1(U)$，使得 $\mathcal{D}_q = \bigcap_{\alpha=1}^{n-k}\ker(\omega^\alpha_q)$。
> 2. 称局部光滑向量场 $X\in{\mathfrak{X}}(U)$ 属于分布 $\mathcal{D}$（记作 $X\in\Gamma(U,\mathcal{D})$），若 $X_q\in\mathcal{D}_q$（$\forall q\in U$）。若对任意开集 $U$ 及任意 $X,Y\in\Gamma(U,\mathcal{D})$，均有 $[X,Y]\in\Gamma(U,\mathcal{D})$，则称 $\mathcal{D}$ 为**对合分布**（involutive distribution）。

由命题 2.4 中的修正律 $[fX,gY]=fg[X,Y]+f(Xg)Y-g(Yf)X$ 易见：检验分布 $\mathcal{D}$ 对合只需在局部标架 $\{X_1,\dots,X_k\}$ 上验证 $[X_a,X_b]\in\Gamma(U,\mathcal{D})$（$1\le a<b\le k$）即可。特别地，任何 1 维光滑分布自动对合（因 $[X,X]=0$），它总能局部积分为积分曲线族（即定理 2.9 中 $k=1$ 的流盒定理）。但当 $k\ge 2$ 时，对合性成为真正的非线性障碍。

## 2.3 Frobenius 可积性定理与非完整约束

> [!NOTE] 定义 2.11（积分子流形、完全可积性与叶状结构）
> 设 $\mathcal{D}\subseteq TM$ 为 $k$ 维光滑分布。
>
> 1. 连通浸入子流形 $\iota: S\hookrightarrow M$ 称为 $\mathcal{D}$ 的**积分子流形**（integral manifold），若对所有 $p\in S$ 有 $\mathrm{d}\iota_p(T_p S)=\mathcal{D}_{\iota(p)}$。
> 2. 称 $\mathcal{D}$ 为**完全可积的**（completely integrable），若每点 $p\in M$ 存在**平坦图卡**（flat chart）$(U,(x^1,\dots,x^n))$，使得在 $U$ 上
>
> $$
> \mathcal{D}|_U = \mathrm{span}_{\mathbb{R}}\!\left\{\frac{\partial}{\partial x^1},\dots,\frac{\partial}{\partial x^k}\right\}.
> $$
>
>   此时水平切片 $\{x^{k+1}=c^{k+1},\dots,x^n=c^n\}$ 构成填满 $U$ 的一族 $k$ 维嵌入积分子流形。将这些局部切片沿全流形极大延拓拼合，便将 $M$ 无交分解为由极大连通积分子流形（**叶**，leaves）构成的 $k$ 维**叶状结构**（foliation）。

下面的 Frobenius 定理证明：高维分布能否局部拉直为坐标切片，完全等价于其是否对合。

> [!IMPORTANT] 定理 2.12（Frobenius 可积性定理——向量场版本）
> 光滑 $k$ 维分布 $\mathcal{D}\subseteq TM$ 完全可积，当且仅当 $\mathcal{D}$ 是对合分布。

**证明.** **必要性（可积 $\Rightarrow$ 对合）**：若 $\mathcal{D}$ 完全可积，在任一平坦图卡 $(U,(x^1,\dots,x^n))$ 上 $\mathcal{D}|_U=\mathrm{span}\{\partial_{x^1},\dots,\partial_{x^k}\}$。因 $[\partial_{x^a},\partial_{x^b}]=0\in\Gamma(U,\mathcal{D})$，由局部标架判据立知 $\mathcal{D}$ 对合。

**充分性（对合 $\Rightarrow$ 可积）**：设 $\mathcal{D}$ 对合，任取 $p\in M$。选定 $p$ 附近局部坐标 $(u^1,\dots,u^n)$ 与张成 $\mathcal{D}$ 的光滑局部基 $Y_1,\dots,Y_k$，写

$$
Y_a = \sum_{b=1}^k P_a^b(u)\frac{\partial}{\partial u^b}
      + \sum_{\alpha=k+1}^n Q_a^\alpha(u)\frac{\partial}{\partial u^\alpha},
  \qquad a=1,\dots,k.
$$

因 $Y_1(p),\dots,Y_k(p)$ 线性无关，系数矩阵在 $p$ 处秩为 $k$；适当重排坐标索引后可设 $k\times k$ 方阵 $P(p)=(P_a^b(p))_{1\le a,b\le k}$ 可逆。由连续性，在更小开邻域 $V\ni p$ 上 $P(u)$ 处处可逆，记其光滑逆矩阵为 $A(u)=P(u)^{-1}=(A_c^a(u))$。

构造新的光滑局部基向量场 $X_c \coloneqq \sum_{a=1}^k A_c^a(u) Y_a$（$c=1,\dots,k$）。因 $A(u)P(u)=I_k$，展开即得典范化形式

$$
X_c = \frac{\partial}{\partial u^c}
      + \sum_{\alpha=k+1}^n B_c^\alpha(u)\frac{\partial}{\partial u^\alpha},
  \qquad c=1,\dots,k, \tag{2.4}
$$

其中 $B_c^\alpha=\sum_{a=1}^k A_c^a Q_a^\alpha\in C^\infty(V)$。显然 $X_1,\dots,X_k$ 仍在 $V$ 上张成 $\mathcal{D}$。

现在计算任意一对 $[X_a, X_b]$：由 (2.4)，每个 $X_c$ 的前 $k$ 个坐标分量恒为常数（$\delta_c^1,\dots,\delta_c^k$），故由公式 (2.1)，括号 $[X_a,X_b]$ 的前 $k$ 个分量全为零，即

$$
[X_a, X_b] = \sum_{\alpha=k+1}^n C_{ab}^\alpha(u)\frac{\partial}{\partial u^\alpha}.
$$

另一方面，由于 $\mathcal{D}$ 对合且 $X_a,X_b\in\Gamma(V,\mathcal{D})$，必存在光滑函数 $\lambda_{ab}^c\in C^\infty(V)$ 使得

$$
[X_a, X_b] = \sum_{c=1}^k \lambda_{ab}^c(u) X_c
  = \sum_{c=1}^k \lambda_{ab}^c(u)\frac{\partial}{\partial u^c}
    + \sum_{\alpha=k+1}^n \Bigl(\sum_{c=1}^k \lambda_{ab}^c B_c^\alpha\Bigr)
      \frac{\partial}{\partial u^\alpha}.
$$

比较等式两端 $\partial_{u^1},\dots,\partial_{u^k}$ 的系数，立得 $\lambda_{ab}^c\equiv 0$（$\forall c=1,\dots,k$），从而

$$
[X_a, X_b] \equiv 0, \qquad \forall\, 1\le a,b\le k.
$$

最后直接调用定理 2.9(2)（同时拉直引理）：在 $p$ 附近存在图卡 $(U,(t^1,\dots,t^n))$ 使 $X_a=\partial_{t^a}$（$a=1,\dots,k$），因而 $\mathcal{D}|_U=\mathrm{span}\{\partial_{t^1},\dots,\partial_{t^k}\}$。这证明 $\mathcal{D}$ 完全可积。 $\blacksquare$

在实际几何与偏微分方程中，分布常由若干 1-形式约束方程 $\omega^1=0,\dots,\omega^{n-k}=0$ 隐式给出（称为 **Pfaff 方程组**）。此时 Frobenius 条件具有简洁的对偶微分理想表述。为完整起见，此处沿用全卷统一的外微分公式（第 3 章将系统展开）：对 1-形式 $\omega\in\Omega^1(M)$，其外微分 $\mathrm{d}\omega$ 作为交错双线性型定义为

$$
(\mathrm{d}\omega)(X,Y) = X\bigl(\omega(Y)\bigr) - Y\bigl(\omega(X)\bigr) - \omega([X,Y]). \tag{2.5}
$$

> [!IMPORTANT] 定理 2.13（Frobenius 可积性定理——微分理想版本）
> 设 $k$ 维光滑分布 $\mathcal{D}\subseteq TM$ 局部由线性无关 1-形式 $\omega^1,\dots,\omega^{n-k}\in\Omega^1(U)$ 零化（即 $\mathcal{D}|_U=\bigcap_{\alpha=1}^{n-k}\ker\omega^\alpha$）。记由这些 1-形式在局部外代数 $\Omega^*(U)$ 中生成的理想为 $\mathcal{I}(\mathcal{D})$（其元素为 $\sum_{\alpha=1}^{n-k}\eta_\alpha\wedge\omega^\alpha$ 之和）。则以下三条件等价：
>
> 1. $\mathcal{D}|_U$ 完全可积（即对合）；
> 2. 存在光滑 1-形式矩阵 $\theta^\alpha_\beta\in\Omega^1(U)$（$1\le\alpha,\beta\le n-k$）使得
>
> $$
> \mathrm{d}\omega^\alpha = \sum_{\beta=1}^{n-k}\theta^\alpha_\beta\wedge\omega^\beta,
>     \qquad \alpha=1,\dots,n-k;
> $$
> 3. 理想 $\mathcal{I}(\mathcal{D})$ 为**微分理想**（对 $\mathrm{d}$ 封闭），即 $\mathrm{d}\mathcal{I}(\mathcal{D})\subseteq\mathcal{I}(\mathcal{D})$。
>
> 特别当分布余维数为 $1$（$\mathcal{D}=\ker\omega$）时，可积充要条件简化为单一方程 $\omega\wedge\mathrm{d}\omega = 0$。

**证明.** $(2)\Leftrightarrow(3)$：若 $\mathrm{d}\omega^\alpha\in\mathcal{I}(\mathcal{D})$，因 $\mathrm{d}(\eta\wedge\omega^\alpha)=\mathrm{d}\eta\wedge\omega^\alpha+(-1)^{\deg\eta}\eta\wedge\mathrm{d}\omega^\alpha\in\mathcal{I}(\mathcal{D})$，故 $\mathrm{d}\mathcal{I}(\mathcal{D})\subseteq\mathcal{I}(\mathcal{D})$；反之显然，因 $\omega^\alpha\in\mathcal{I}(\mathcal{D})$ 且 2-形式落入 $\mathcal{I}(\mathcal{D})$ 必可表为 $\sum\theta^\alpha_\beta\wedge\omega^\beta$。

$(2)\Rightarrow(1)$：对任意 $X,Y\in\Gamma(U,\mathcal{D})$，有 $\omega^\beta(X)=\omega^\beta(Y)=0$。由外积约定 $(\theta\wedge\omega)(X,Y)=\theta(X)\omega(Y)-\theta(Y)\omega(X)$ 得 $(\theta^\alpha_\beta\wedge\omega^\beta)(X,Y)=0$。代入 (2.5)：

$$
0 = (\mathrm{d}\omega^\alpha)(X,Y) = 0 - 0 - \omega^\alpha([X,Y]),
$$

故 $[X,Y]\in\bigcap_\alpha\ker\omega^\alpha=\Gamma(U,\mathcal{D})$，$\mathcal{D}$ 对合。

$(1)\Rightarrow(2)$：对每点 $p\in U$，取开邻域 $V_p\subseteq U$，将 $\omega^1,\dots,\omega^{n-k}$ 补全为 $T^*V_p$ 的光滑局部余标架 $\{\omega^1,\dots,\omega^{n-k},\eta^1,\dots,\eta^k\}$，并取其对偶切标架 $\{Z_1,\dots,Z_{n-k}, X_1,\dots,X_k\}$（于是 $X_1,\dots,X_k$ 张成 $\mathcal{D}|_{V_p}$）。在 $V_p$ 上将 2-形式 $\mathrm{d}\omega^\alpha$ 在余标架的楔积基下展开：

$$
\mathrm{d}\omega^\alpha
  = \sum_{\beta<\gamma} f^\alpha_{\beta\gamma}\,\omega^\beta\wedge\omega^\gamma
  + \sum_{\beta,a} g^\alpha_{\beta a}\,\eta^a\wedge\omega^\beta
  + \sum_{a<b} h^\alpha_{ab}\,\eta^a\wedge\eta^b.
$$

将两端作用于 $(X_a,X_b)$（$1\le a<b\le k$）：因 $\omega^\beta(X_a)=0$ 且 $\eta^c(X_a)=\delta^c_a$，前两项全为零，第三项恰给出 $h^\alpha_{ab}$。而由 (2.5) 与 $\mathcal{D}$ 对合，有

$$
h^\alpha_{ab} = (\mathrm{d}\omega^\alpha)(X_a,X_b) = -\omega^\alpha([X_a,X_b]) = 0.
$$

故第三项消失，剩余两项均可提出右因子 $\omega^\beta$，即在 $V_p$ 上存在 $\theta^{(p)\alpha}{}_\beta\in\Omega^1(V_p)$ 满足 $\mathrm{d}\omega^\alpha|_{V_p}=\sum_\beta\theta^{(p)\alpha}{}_\beta\wedge\omega^\beta|_{V_p}$。最后取 $U$ 上从属于开覆盖 $\{V_p\}_{p\in U}$ 的光滑单位分解 $\{\rho_j\}$（$\operatorname{supp}\rho_j\subseteq V_{p_j}$），令 $\theta^\alpha_\beta \coloneqq \sum_j \rho_j \theta^{(p_j)\alpha}{}_\beta \in \Omega^1(U)$（在 $U\setminus V_{p_j}$ 上零延拓），则 $\sum_\beta\theta^\alpha_\beta\wedge\omega^\beta = \sum_j \rho_j\,\mathrm{d}\omega^\alpha = \mathrm{d}\omega^\alpha$ 在整个 $U$ 上成立。余维数 $1$ 情形见习题 2.3。 $\blacksquare$

> **注 2.14（整体叶状结构、Reeb 叶状结构与稳定性定理）**：
Frobenius 定理保证了完全可积分布的*局部*平坦图卡，但各片极大连通积分子流形（叶）的*整体*拓扑行为可以相当复杂：一片叶通常仅为浸入而非嵌入子流形（例如二维环面 $T^2={\mathbb{R}}^2/{\mathbb{Z}}^2$ 上无理斜率常向量场 $\partial_x+\alpha\partial_y$ 的每片叶均在 $T^2$ 中稠密）。对余维数 $1$ 的叶状结构，两类核心整体现象尤为重要：

1. **Reeb 叶状结构**（Reeb foliation）：在实心环面 $D^2\times S^1$（坐标 $(r,\varphi,\theta)$，$r\le 1$）内部，取一族向边界环面 $T^2=\partial(D^2\times S^1)$ 渐近贴靠的平面叶（例如 $r<1$ 上函数 $\theta - e^{1/(1-r^2)}$ 的水平集），并把边界 $T^2$ 自身作为唯一紧叶；将两份这样的实心环面沿边界交换经纬粘合，便在闭单连通三维球面 $S^3=(D^2\times S^1)\cup_{T^2}(S^1\times D^2)$ 上构造出光滑余维数 $1$ 叶状结构。此例说明单连通闭流形上也可存在含非紧叶的非平凡叶状结构，且所有非紧叶均螺旋累积于紧叶 $T^2$ 上。
2. **Reeb 稳定性定理**（Reeb stability）：沿叶 $L$ 中的闭环追踪邻近叶的横截返回映射芽，可定义 $L$ 的**叶和乐群**（leaf holonomy group，为 $\pi_1(L)$ 的商群在横截微分同胚芽群中的像）。**Reeb 局部稳定性定理**断言：若紧叶 $L$ 具有有限和乐群（特别当 $\pi_1(L)$ 有限时），则 $L$ 在 $M$ 中存在饱和管状邻域，其中每片邻近叶均紧致且为 $L$ 的有限覆叠。**Reeb 整体稳定性定理**进一步表明：在闭连通流形 $M$ 的余维数 $1$ 叶状结构中，只要存在一片紧叶 $L$ 满足 $\pi_1(L)$ 有限，则 $M$ 的全部叶均紧致、具有有限基本群且共享同一紧致万有覆叠——当叶状结构横截可定向时，所有叶皆微分同胚于 $L$ 且 $M$ 纤维化为底 $S^1$、纤维 $L$ 的纤维丛；一般情形下（取横截定向二重覆叠可知）除至多两片为一般叶的 ${\mathbb{Z}}/2$-商的例外叶外，其余各叶均彼此微分同胚。特别地，$S^3$ 的任意余维数 $1$ 叶状结构都不可能含有 $S^2$ 叶（因 $\pi_1(S^2)=0$ 而 $S^3$ 既不以 $S^2$ 纤维化于 $S^1$，亦不等于 ${\mathbb{RP}}^3\#{\mathbb{RP}}^3$），Reeb 叶状结构的紧叶必为 $T^2$ 且携带非平凡单侧和乐。

当 Frobenius 条件失效时，分布呈现出不同的几何结构——非完整几何与接触几何。

#### 例 2.15（接触分布、海森堡群与非完整运动）

在 ${\mathbb{R}}^3$（坐标 $(x,y,z)$）上考虑 1-形式 $\alpha = \mathrm{d} z - x\,\mathrm{d} y$（与之等价地亦可取 $\mathrm{d} z - y\,\mathrm{d} x$）。二维平面分布 $\mathcal{D}=\ker\alpha$ 处处由光滑基

$$
X = \frac{\partial}{\partial x}, \qquad
  Y = \frac{\partial}{\partial y} + x\frac{\partial}{\partial z}
$$

张成。从两个等价视角检验其可积性：

1. **向量场视角**：直接计算 Lie 括号得
  
$$
[X,Y] = \frac{\partial}{\partial z} \notin \mathcal{D},
$$

  在每一点都有 $\mathcal{D}_p + [\mathcal{D},\mathcal{D}]_p = T_p{\mathbb{R}}^3$（**括号生成条件**，bracket-generating）。
2. **微分理想视角**：计算 $\mathrm{d}\alpha = -\mathrm{d} x\wedge\mathrm{d} y$，于是
  
$$
\alpha\wedge\mathrm{d}\alpha = -\mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z \neq 0
$$

  处处非零，称为**标准接触分布**（contact distribution）。

由定理 2.12 与定理 2.13，$\mathcal{D}$ 在 ${\mathbb{R}}^3$ 上不存在任何局部二维积分子流形。进一步地，若在 ${\mathbb{R}}^3$ 上赋予三维**海森堡群**（Heisenberg group）乘法 $(x_1,y_1,z_1)\cdot(x_2,y_2,z_2)=(x_1+x_2, y_1+y_2, z_1+z_2+x_1 y_2)$，则 $X,Y$ 及 $[X,Y]=\partial_z$ 恰为左不变向量场。即便质点只能沿容许平面 $\mathcal{D}$ 移动，绕一个边长 $\varepsilon$ 的闭合方形控制循环 $\Phi_Y^{-\varepsilon}\circ\Phi_X^{-\varepsilon}\circ\Phi_Y^{\varepsilon}\circ\Phi_X^{\varepsilon}(0)$ 后，$(x,y)$ 回到原点，却在“禁行方向” $z$ 上产生精确净位移 $\Delta z = \varepsilon^2$。这正是汽车平行泊车等非完整系统能够横向移位的微分几何机制。

例 2.15 表明：当分布强烈违背 Frobenius 对合性时，禁止运动的方向恰恰可以通过容许方向的 Lie 括号生成，从而将“不可积障碍”转化为“全局可控性”。将这一现象系统度量化的理论，正是次黎曼几何与 Chow–Rashevskii 连通性定理。

> [!NOTE] 定义 2.16（括号生成条件与次黎曼（Carnot–Carathéodory）几何）
> 设 $M$ 为 $n$ 维连通光滑流形，$\mathcal{D}\subseteq TM$ 为 $k$ 维光滑分布（称为**水平分布**，horizontal distribution）。按归纳法定义向量场模滤链：
>
> $$
> \mathcal{D}^{(1)} \coloneqq \Gamma(\mathcal{D}), \qquad
>   \mathcal{D}^{(j+1)} \coloneqq \mathcal{D}^{(j)} + \bigl[\mathcal{D}^{(1)},\, \mathcal{D}^{(j)}\bigr]
>   \quad (j\ge 1).
> $$
>
>
> 1. 若对每点 $p\in M$ 均存在正整数 $r(p)$ 使得 $\mathcal{D}^{(r(p))}_p = T_p M$，则称 $\mathcal{D}$ 满足**括号生成条件**（bracket-generating condition，亦称 **Hörmander 条件**），最小此类 $r(p)$ 称为分布在该点的**阶**（step）。
> 2. 若在分布 $\mathcal{D}$ 上额外配备光滑逐点正定内积 $g_{\mathcal{D}}$，称三元组 $(M,\mathcal{D},g_{\mathcal{D}})$ 为**次黎曼流形**（sub-Riemannian manifold）。称分段光滑曲线 $\gamma:[a,b]\to M$ 为**水平曲线**（horizontal curve），若 $\dot\gamma(t)\in\mathcal{D}_{\gamma(t)}$ 几乎处处成立。定义**Carnot–Carathéodory 距离**为
>
> $$
> d_{\mathrm{CC}}(p, q)
>     \coloneqq \inf\left\{\int_a^b \bigl|\dot\gamma(t)\bigr|_{g_{\mathcal{D}}}\,\mathrm{d} t
>     : \gamma \text{ 为连接 } p, q \text{ 的水平曲线}\right\}
> $$
>
>   （无水平曲线连接时约定为 $+\infty$）。

> [!IMPORTANT] 定理 2.17（Chow–Rashevskii 连通性定理）
> 设 $M$ 为连通光滑流形，光滑分布 $\mathcal{D}\subseteq TM$ 处处满足 Hörmander 括号生成条件。则：
>
> 1. $M$ 中任意两点 $p, q$ 均可由一条分段光滑水平曲线（由 $\mathcal{D}$ 的有限个局部截面之积分曲线段拼接而成）相连接；
> 2. 对 $\mathcal{D}$ 上任意次黎曼度量 $g_{\mathcal{D}}$，Carnot–Carathéodory 距离 $d_{\mathrm{CC}}$ 处处有限，且其诱导的度量拓扑与 $M$ 原有的流形拓扑一致。

**证明.** (1) 记 $\mathcal{O}_p$ 为从 $p$ 出发经有限步局部截面流复合 $\Phi_{t_m}^{X_m}\circ\cdots\circ\Phi_{t_1}^{X_1}(p)$（$X_i\in\Gamma_{\mathrm{loc}}(\mathcal{D})$）所能到达的点集（水平可达轨道）。显然 $q\in\mathcal{O}_p$ 是 $M$ 上的等价关系；因 $M$ 连通，只需证明对每点 $p\in M$，$\mathcal{O}_p$ 均包含 $p$ 的某个开邻域（从而每个等价类既开又闭，必等于全流形 $M$）。

取 $p$ 的开邻域 $U$ 使 $\mathcal{D}|_U=\operatorname{span}\{X_1,\dots,X_k\}$。我们归纳构造维数严格递增的嵌入子流形 $N_d\subset \mathcal{O}_p\cap U$（$0\le d\le n$），每个 $N_d$ 均由映射 $\Psi_d(t_1,\dots,t_d)=\Phi_{t_d}^{Y_d}\circ\cdots\circ\Phi_{t_1}^{Y_1}(p)$（$Y_j\in\Gamma(U,\mathcal{D})$）在某开立方体 $W_d\subset{\mathbb{R}}^d$ 上的像给出。初始取 $N_0=\{p\}$。假设已构得 $d<n$ 维嵌入子流形 $N_d=\Psi_d(W_d)$，断言存在点 $q=\Psi_d(t^*)\in N_d$ 与向量场 $Y_{d+1}\in\Gamma(U,\mathcal{D})$ 满足 $Y_{d+1}(q)\notin T_q N_d$：否则全部基向量场 $X_1,\dots,X_k$ 处处切于 $N_d$，由命题 2.4(4) 对包含映射 $N_d\hookrightarrow U$ 应用自然性，切于子流形的向量场关于 Lie 括号封闭，由此归纳推出一切高阶迭代括号 $\mathcal{D}^{(r)}$ 在 $N_d$ 上仍落入 $T N_d$ 内，与 $d<n$ 及 Hörmander 条件 $\mathcal{D}^{(r)}_q=T_q M$ 矛盾。

于是取定 $q=\Psi_d(t^*)$ 与 $Y_{d+1}\in\Gamma(U,\mathcal{D})$ 使 $Y_{d+1}(q)\notin T_q N_d$。考虑映射 $\Psi_{d+1}(t_1,\dots,t_d,s)\coloneqq \Phi_s^{Y_{d+1}}(\Psi_d(t_1,\dots,t_d))$：它在 $(t^*,0)$ 处的微分的像为 $T_q N_d \oplus {\mathbb{R}} Y_{d+1}(q)$，维数为 $d+1$。由常秩定理，在 $(t^*,0)$ 的充分小开立方体邻域 $W_{d+1}$ 上，$\Psi_{d+1}(W_{d+1})$ 是 $(d+1)$ 维嵌入子流形 $N_{d+1}\subset\mathcal{O}_p\cap U$。归纳至 $d=n$，得含某点 $q_0=\Phi_{s_n}^{Y_n}\circ\cdots\circ\Phi_{s_1}^{Y_1}(p)$ 的 $n$ 维开集 $N_n\subset\mathcal{O}_p\cap U$。最后施加逆流微分同胚 $F\coloneqq \Phi_{-s_1}^{Y_1}\circ\cdots\circ\Phi_{-s_n}^{Y_n}$：因 $F$ 仅拼接有限段水平流，故 $F(N_n)\subseteq\mathcal{O}_p$，且 $F(q_0)=p$，从而 $F(N_n)$ 即含于 $\mathcal{O}_p$ 内的 $p$ 之开邻域。

(2) 任意将 $g_{\mathcal{D}}$ 延拓为 $M$ 上的整体黎曼度量 $g$（第 4.1 节），则对每条水平曲线有 $|\dot\gamma|_{g_{\mathcal{D}}}=|\dot\gamma|_g$，故 $d_g\le d_{\mathrm{CC}}$，从而流形开集必为 $d_{\mathrm{CC}}$-开集。反之，在上述归纳构造的每一步中，反证论证适用于 $N_d$ 上围绕当前基准点的任意小开邻域，故总可选取任意小的步长参数 $|t_j|,|s_j|$，使 $F(N_n)$ 中每点均可由总长度 $<\varepsilon$ 的水平折线与 $p$ 相连，即 $F(N_n)\subseteq B_{\mathrm{CC}}(p,\varepsilon)$。因此每个 $d_{\mathrm{CC}}$-开球包含 $p$ 的流形开邻域，两种拓扑一致。 $\blacksquare$

需要指出的是，尽管 $d_{\mathrm{CC}}$ 与流形拓扑等价，其度量几何却呈现显著的**各向异性标度**：在海森堡群（$2$ 阶分布，例 2.15）中，沿允许方向移动 $\varepsilon$ 级水平弧长在 $z$ 轴产生 $\varepsilon^2$ 级净位移，故 $d_{\mathrm{CC}}((0,0,0),(0,0,z))\asymp |z|^{1/2}$，导致次黎曼球的体积按 $r^4$ 缩放、Hausdorff 维数为 $4$（严格大于拓扑维数 $3$）。同样地，第 2.4 节的独轮车模型（$2$ 阶括号生成）与习题 2.6 的四维前轮转向汽车（$3$ 阶括号生成 $\{X_1,X_2,[X_1,X_2],[X_1,[X_1,X_2]]\}$ 满秩）均满足 Chow–Rashevskii 条件，因而只要起终姿态位于自由构型空间的同一连通开区域，就可在该区域内通过进退和转向完成泊车。

> [!NOTE] 微分几何中的可积性门槛：对合、曲率与规范场
> Frobenius 定理是微分几何中遇到的第一个“局部可积性障碍”定理，它揭示了一条贯穿全卷的深层主线：
>
> - **本章（流形与分布）**：两股流不对易 $\iff [X,Y]\neq 0$；闭合回路产生 $O(\varepsilon^2)$ 阶漂移 $\varepsilon^2[X,Y]$；若漂移逸出分布 $\mathcal{D}$，便阻碍局部积分子流形（叶状坐标）的存在。
> - **第 4 章（黎曼几何）**：协变导数沿不同坐标方向不对易产生黎曼曲率张量 $R(X,Y)=\nabla_X\nabla_Y-\nabla_Y\nabla_X-\nabla_{[X,Y]}$，它是度量能否局部等距拉平为欧氏度量的精确障碍。
> - **第 15 章（主丛与规范理论）**：主丛上的联络 $A$ 恰是指定一族 $G$-等变水平分布 $\mathcal{H}\subset TP$；该水平分布违背 Frobenius 对合条件的障碍量，正是 Yang–Mills 规范场强（曲率 2-形式）$F_A=\mathrm{d} A+\tfrac12[A\wedge A]$。
>
> 可见，从平行泊车的侧移到电磁与规范场的曲率，背后共享着同一套数学机制：无穷小环路上的交换子。

## 2.4 数值实验：非完整约束的 Lie 括号生成与 RK4 环路漂移

本节用纯 `numpy` 对两个经典三维非完整系统进行数值实验：(1) 例 2.15 中的海森堡接触分布 $X=\partial_x,\ Y=\partial_y+x\partial_z$；(2) 三维独轮车（平行泊车简化模型），构型空间 $Q={\mathbb{R}}^2\times S^1$（坐标 $(x,y,\theta)$），仅允许前进 $X_1=\cos\theta\,\partial_x+\sin\theta\,\partial_y$ 与原地转向 $X_2=\partial_\theta$。我们用中心差分数值计算 Lie 括号 $[X,Y]$，再用四阶 Runge–Kutta（RK4）积分四段闭合控制环路

$$
c(\varepsilon) = \Phi_Y^{-\varepsilon}\circ\Phi_X^{-\varepsilon}
                   \circ\Phi_Y^{\varepsilon}\circ\Phi_X^{\varepsilon}(0),
$$

检验终点漂移是否精确满足 Baker–Campbell–Hausdorff 二阶展开 $c(\varepsilon)=p+\varepsilon^2[X,Y]_p + O(\varepsilon^3)$（见习题 2.5）。

——

#### 非完整分布的 Lie 括号计算与闭合控制环路 RK4 积分

对独轮车系统，解析计算可得 $[X_1,X_2]=\sin\theta\,\partial_x-\cos\theta\,\partial_y$，在初始姿态 $\theta=0$ 处恰为 $-\partial_y$（纯侧移方向）。理论精确解给出四段控制后终点为 $(\varepsilon(1-\cos\varepsilon), -\varepsilon\sin\varepsilon, 0)$，从而 $\Delta y/\varepsilon^2 = -\sin\varepsilon/\varepsilon \to -1$。下方代码同时校验海森堡群与独轮车模型的数值括号与 RK4 漂移精度。

——

```python
import numpy as np

def num_jac(vf, p, h=1e-6):
    n = len(p)
    J = np.zeros((n, n))
    for j in range(n):
        e = np.zeros(n)
        e[j] = h
        J[:, j] = (vf(p + e) - vf(p - e)) / (2.0 * h)
    return J

def lie_bracket(X, Y, p):
    # 按坐标公式 [X,Y] = (DY)X - (DX)Y 计算 Lie 括号
    return num_jac(Y, p) @ X(p) - num_jac(X, p) @ Y(p)

def rk4_flow(vf, y0, T, steps=200):
    y = np.array(y0, dtype=float)
    dt = T / steps
    for _ in range(steps):
        k1 = vf(y)
        k2 = vf(y + 0.5 * dt * k1)
        k3 = vf(y + 0.5 * dt * k2)
        k4 = vf(y + dt * k3)
        y = y + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
    return y

def loop_comm(X, Y, p0, eps):
    p = rk4_flow(X, p0, eps)
    p = rk4_flow(Y, p, eps)
    p = rk4_flow(X, p, -eps)
    p = rk4_flow(Y, p, -eps)
    return p

p0 = np.zeros(3)

# 1. 海森堡接触分布: X = d/dx, Y = d/dy + x d/dz
XH = lambda p: np.array([1.0, 0.0, 0.0])
YH = lambda p: np.array([0.0, 1.0, p[0]])
bH = np.round(lie_bracket(XH, YH, p0), 8)
print("Heisenberg [X,Y](0) =", bH)
for eps in [0.4, 0.2, 0.1, 0.05]:
    q = loop_comm(XH, YH, p0, eps)
    r = q[2] / (eps ** 2)
    print(f"Heis eps={eps:.2f}: dz={q[2]:+.8f}, dz/e2={r:.8f}")

# 2. 独轮车非完整模型: 前进 X1 与原地转向 X2
XU = lambda p: np.array([np.cos(p[2]), np.sin(p[2]), 0.0])
YU = lambda p: np.array([0.0, 0.0, 1.0])
bU = np.round(lie_bracket(XU, YU, p0), 8)
print("Unicycle [X1,X2](0) =", bU)
for eps in [0.4, 0.2, 0.1, 0.05]:
    q = loop_comm(XU, YU, p0, eps)
    err = abs(q[1] - (-eps * np.sin(eps)))
    print(f"Uni eps={eps:.2f}: dx={q[0]:+.6f}, dy={q[1]:+.6f}, "
          f"dy/e2={q[1]/eps**2:+.6f}, err={err:.2e}")
```

上述代码实际运行结果（每段 RK4 步数 $200$）整理如表 2.1 所示：

**表 2.1：非完整分布的 Lie 括号与闭合环路 RK4 漂移实测数据**

| 步长 $\varepsilon$ | 海森堡 $\Delta z/\varepsilon^2$ | 独轮车 $\Delta x$ | 独轮车 $\Delta y/\varepsilon^2$ | 侧移绝对误差 |
| --- | --- | --- | --- | --- |
| $0.40$ | $1.00000000$ | $+0.031576$ | $-0.973546$ | $1.39\times 10^{-16}$ |
| $0.20$ | $1.00000000$ | $+0.003987$ | $-0.993347$ | $3.47\times 10^{-17}$ |
| $0.10$ | $1.00000000$ | $+0.000500$ | $-0.998334$ | $2.95\times 10^{-17}$ |
| $0.05$ | $1.00000000$ | $+0.000062$ | $-0.999583$ | $1.30\times 10^{-18}$ |

**结果解读**：数值 Lie 括号在原点精准输出海森堡方向 $(0,0,1)$ 与独轮车侧移方向 $(0,-1,0)$。在海森堡分布中，高阶括号 $[X,[X,Y]]=[Y,[X,Y]]=0$，故 $\Delta z/\varepsilon^2\equiv 1$ 精确至机器精度（$\Delta x,\Delta y\sim 10^{-17}$）；在独轮车系统中，当步长减半时 $\Delta x=\varepsilon(1-\cos\varepsilon)\approx\tfrac12\varepsilon^3$ 按立方律衰减（每次缩为约 $1/8$），而纯侧移比值 $\Delta y/\varepsilon^2=-\sin\varepsilon/\varepsilon$ 以 $O(\varepsilon^2)$ 收敛至 $-1$，与 $[X_1,X_2]_0=-\partial_y$ 完全吻合。

## 本章习题

1. **2.1** **[基础]**  (a) 求 ${\mathbb{R}}^2$ 上向量场 $X=x\partial_x+2y\partial_y$ 与 $Y=-y\partial_x+x\partial_y$ 的显式全局流 $\Phi_t^X,\Phi_s^Y$，计算 $[X,Y]$ 并直接验证两流是否可交换；(b) 求 ${\mathbb{R}}$ 上光滑向量场 $Z=(1+x^2)\partial_x$ 过初值 $x_0$ 的极大积分曲线及其存在区间，说明 $Z$ 不完备。
2. **2.2** **[基础]**  设 $X=F\partial_x+G\partial_y+H\partial_z$ 为 ${\mathbb{R}}^3$ 上的光滑向量场，$\mu=\mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z$ 为标准体积形式。直接利用 Lie 导数对楔积的 Leibniz 法则 $\mathcal{L}_X(\alpha\wedge\beta)=(\mathcal{L}_X\alpha)\wedge\beta+\alpha\wedge(\mathcal{L}_X\beta)$ 及公式 (2.2)，证明

$$
\mathcal{L}_X\mu = (\operatorname{div} X)\,\mu
  = \left(\frac{\partial F}{\partial x}
    + \frac{\partial G}{\partial y}
    + \frac{\partial H}{\partial z}\right)\mu,
$$

并由此说明无散向量场（$\operatorname{div} X=0$）生成的局部流保持体积形式 $\Phi_t^*\mu=\mu$。
3. **2.3** **[进阶]**  设 $\omega\in\Omega^1(M)$ 为光滑流形 $M^n$ 上处处非零的 1-形式，$\mathcal{D}=\ker\omega$ 为余维数 $1$ 光滑分布。(a) 完整证明定理 2.13 的余维数 $1$ 特例：$\mathcal{D}$ 完全可积 $\iff \omega\wedge\mathrm{d}\omega=0$；(b) 分别检验 1-形式 $\eta=yz\,\mathrm{d} x+xz\,\mathrm{d} y+xy\,\mathrm{d} z$（在其非零点集，即 ${\mathbb{R}}^3$ 去掉三条坐标轴所得开集上）与 ${\mathbb{R}}^3$ 上 1-形式 $\alpha=\mathrm{d} z-y\,\mathrm{d} x$ 所定义分布的可积性，并对可积者显式写出积分子流形族。
4. **2.4** **[进阶]**  设 $G$ 为李群（如 $\mathrm{GL}_n({\mathbb{R}})$），对任意 $g\in G$ 记左平移微分同胚 $L_g(h)=gh$。称 $X\in{\mathfrak{X}}(G)$ 为**左不变向量场**，若对所有 $g\in G$ 有 $(L_g)_* X = X$。记全体左不变向量场集合为 ${\mathfrak{g}}$。证明：(a) ${\mathfrak{g}}$ 对 Lie 括号封闭，且求值映射 $X\mapsto X_e$ 给出线性同构 ${\mathfrak{g}}\xrightarrow{\sim} T_e G$；(b) 任意 $X\in{\mathfrak{g}}$ 必为完备向量场，且其全局流由右平移给出：$\Phi_t^X(g)=g\cdot\Phi_t^X(e)$。
5. **2.5** **[挑战]**  （Baker–Campbell–Hausdorff 二阶交换子公式的流形证明）设 $X,Y\in{\mathfrak{X}}(M)$ 为光滑向量场，$p\in M$，对充分小的 $t\in{\mathbb{R}}$ 定义闭合控制曲线

$$
c(t) = \Phi_{-t}^Y\circ\Phi_{-t}^X\circ\Phi_t^Y\circ\Phi_t^X(p).
$$

证明对任意 $f\in C^\infty(M)$，均有 $(f\circ c)'(0)=0$ 以及

$$
\left.\frac{\mathrm{d}^2}{\mathrm{d} t^2}\right|_{t=0}(f\circ c)(t) = 2\,[X,Y]_p(f),
$$

从而在 $p$ 附近任意局部坐标下满足 $c(t) = p + t^2[X,Y]_p + O(t^3)$。
6. **2.6** **[编程]**  考虑四维前轮转向汽车的运动学模型（轴距 $L=1$），构型空间坐标 $(x,y,\theta,\phi)\in{\mathbb{R}}^2\times S^1\times(-\tfrac{\pi}{2},\tfrac{\pi}{2})$，容许控制向量场为前进 $X_1=\cos\theta\,\partial_x+\sin\theta\,\partial_y+\tan\phi\,\partial_\theta$ 与转动方向盘 $X_2=\partial_\phi$。编写自包含的纯 `numpy` 程序：(a) 在原点 $q_0=0$ 处数值计算一阶括号 $B_1=[X_1,X_2]$ 与二阶嵌套括号 $B_2=[X_1,[X_1,X_2]]$，验证向量组 $\{X_1,X_2,B_1,B_2\}$ 满秩（秩为 $4$）；(b) 构造对应于 $[X_1,[X_1,X_2]]$ 的 10 段嵌套交换子闭合控制环路，用 RK4 数值积分验证该环路产生以侧移为主导的渐近位移，满足 $\Delta y/\varepsilon^3\to +1$、纵向残差 $\Delta x=O(\varepsilon^5)$，且姿态角复原至 $\Delta\theta,\Delta\phi\approx 0$。
