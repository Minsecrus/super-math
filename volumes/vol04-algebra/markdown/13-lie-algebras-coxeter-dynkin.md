# 第 13 章 李代数结构、Coxeter 群与 Dynkin 图分类

> [!TIP] 从矩阵换位子到 Dynkin 图
> 李代数是带括号运算 $[x,y]$ 的向量空间，括号满足反对称性与 Jacobi 恒等式；它是李群在单位元处的线性化（第 14 章），但其结构理论可以完全在线性代数内部展开。本章处理复数域上有限维李代数的结构与分类。Levi 分解把任意李代数拆成可解根基与半单部分的半直积。可解部分没有有限的分类表：从维数 $7$ 起，幂零李代数已出现依赖连续参数的族。半单部分则由 Killing 型、根空间分解与根系完全控制，最终归结为一张有限的图表：$A_n, B_n, C_n, D_n, E_6, E_7, E_8, F_4, G_2$。由根的反射生成的 Weyl 群是 Coxeter 群，其长度函数与交换条件是第 15 章 Bruhat 分解与 Hecke 代数的组合基础。
>
>   三大试水宇宙中的对照如下。**非交换线性**：$M_n(k)$ 上的换位子给出 ${\mathfrak{gl}}_n(k)$；Engel 定理与 Lie 定理分别是“同时严格上三角化”与“同时上三角化”的李代数版本；矩阵的 Jordan 分解 $A=A_s+A_n$ 推广为半单李代数的抽象 Jordan 分解；${\mathfrak{sl}}_n$ 的 Weyl 群是对角矩阵群的正规化子（单项矩阵）模对角矩阵得到的 $S_n$。**几何**：多项式环 $k[x_1,\dots,x_n]$ 的导子构成多项式向量场李代数，${\mathfrak{sl}}_2$ 以 $x\partial_y,\ y\partial_x,\ x\partial_x-y\partial_y$ 作用于 ${\mathbb{C}}[x,y]$，$n$ 次齐次部分恰是 ${\mathfrak{sl}}_2$ 唯一的 $n+1$ 维不可约表示（特征 $p$ 时此结论失效，见第 13.1 节末）。**算术**：根之间的配对 $\langle\beta,\alpha^\vee\rangle$（Cartan 整数）取整数值，且受 $4\cos^2\theta\in\{0,1,2,3\}$ 限制，因此把短根的长度平方归一化为 $2$ 后，根的整系数组合构成整格。$A_2$ 的六个根正是 Eisenstein 整数环 ${\mathbb{Z}}[\omega]$（$\omega=e^{2\pi i/3}$，即 ${\mathbb{Q}}(\sqrt{-3})$ 的整数环）的六个单位；$B_2$ 的根是 ${\mathbb{Z}}[i]$ 中的四个单位与四个范数为 $2$ 的元素 $\pm1\pm i$；$G_2$ 的根是 ${\mathbb{Z}}[\omega]$ 中范数为 $1$ 与范数为 $3$ 的全部元素。

## 13.1 可解与幂零李代数

本节 $k$ 为任意域，李代数均指 $k$ 上有限维李代数；凡需要特征 $0$ 或代数闭的结论都逐一标出。

### 13.1.1 李代数、理想与经典例子

> [!NOTE] 定义 13.1（李代数、理想与表示）
> 域 $k$ 上的**李代数**（Lie algebra）是 $k$-向量空间 ${\mathfrak{g}}$ 连同双线性映射 $[\cdot,\cdot]\colon{\mathfrak{g}}\times{\mathfrak{g}}\to{\mathfrak{g}}$，满足 $[x,x]=0$ 与 **Jacobi 恒等式**（Jacobi identity）$[x,[y,z]]+[y,[z,x]]+[z,[x,y]]=0$。保括号的线性映射称为李代数同态。子空间 ${\mathfrak{a}}$ 称为**理想**（ideal），若 $[{\mathfrak{g}},{\mathfrak{a}}]\subseteq{\mathfrak{a}}$；$\mathfrak{z}({\mathfrak{g}})=\{x\mid[x,{\mathfrak{g}}]=0\}$ 为中心。线性映射 $D$ 若满足 $D[x,y]=[Dx,y]+[x,Dy]$ 则称为**导子**（derivation），全体导子构成李代数 $\operatorname{Der}({\mathfrak{g}})$。李代数同态 $\rho\colon{\mathfrak{g}}\to{\mathfrak{gl}}(V)$ 称为 ${\mathfrak{g}}$ 在 $V$ 上的**表示**，此时称 $V$ 为 ${\mathfrak{g}}$-模。

由 $[x+y,x+y]=0$ 得 $[x,y]=-[y,x]$，故理想无左右之分；商空间 ${\mathfrak{g}}/{\mathfrak{a}}$ 继承括号，同态的核是理想，且 ${\mathfrak{g}}/\operatorname{ker}\varphi\cong\operatorname{im}\varphi$。Jacobi 恒等式等价于说 $\operatorname{ad} x\colon y\mapsto[x,y]$ 是导子，也等价于 $\operatorname{ad}[x,y]=[\operatorname{ad} x,\operatorname{ad} y]$，即 $\operatorname{ad}\colon{\mathfrak{g}}\to{\mathfrak{gl}}({\mathfrak{g}})$ 是表示，称为**伴随表示**（adjoint representation），其核为 $\mathfrak{z}({\mathfrak{g}})$。形如 $\operatorname{ad} x$ 的导子称为**内导子**（inner derivation）；对任意导子 $D$ 有 $[D,\operatorname{ad} x]=\operatorname{ad}(Dx)$，故内导子构成 $\operatorname{Der}({\mathfrak{g}})$ 的理想。

#### 例 13.2（经典李代数）

  任一结合 $k$-代数 $A$ 以换位子 $[a,b]=ab-ba$ 成为李代数。取 $A=M_n(k)$ 得 ${\mathfrak{gl}}_n(k)$，矩阵单位满足 $[E_{ij},E_{kl}]=\delta_{jk}E_{il}-\delta_{li}E_{kj}$。因 $\operatorname{tr}(AB)=\operatorname{tr}(BA)$，迹零矩阵构成子代数 ${\mathfrak{sl}}_n(k)$，维数 $n^2-1$。对可逆矩阵 $J$，集合 $\{X\mid X^{\mathsf T}J+JX=0\}$ 恰是满足 $B(Xu,v)+B(u,Xv)=0$ 的无穷小变换之全体，其中 $B(u,v)=u^{\mathsf T}Jv$，它对括号封闭。$\operatorname{char} k \neq 2$ 时，$J$ 取对称非退化矩阵得**正交李代数**（orthogonal Lie algebra）${\mathfrak{so}}_n$（维数 $n(n-1)/2$）；取 $J=\left(\begin{smallmatrix}0&I_n\\-I_n&0\end{smallmatrix}\right)$ 得**辛李代数**（symplectic Lie algebra）${\mathfrak{sp}}_{2n}$，其元素形如 $\left(\begin{smallmatrix}a&b\\c&-a^{\mathsf T}\end{smallmatrix}\right)$（$b,c$ 对称），维数 $n(2n+1)$。上三角矩阵 ${\mathfrak{b}}_n$ 与严格上三角矩阵 ${\mathfrak{n}}_n$ 也是 ${\mathfrak{gl}}_n$ 的子代数。最基本的非交换例子是 ${\mathfrak{sl}}_2$：基 $e=E_{12},\ h=E_{11}-E_{22},\ f=E_{21}$ 满足
  
$$
[h,e]=2e,\qquad [h,f]=-2f,\qquad [e,f]=h . \tag{13.1}
$$

  在几何宇宙中，$\operatorname{Der}(k[x_1,\dots,x_n])=\bigoplus_i k[x_1,\dots,x_n]\,\partial_i$ 是无限维李代数；$e\mapsto x\partial_y,\ f\mapsto y\partial_x,\ h\mapsto x\partial_x-y\partial_y$ 满足 (13.1)，从而 ${\mathfrak{sl}}_2$ 作用在 $k[x,y]$ 上并保持每个齐次分量。

### 13.1.2 导出列、下中心列与 Engel 定理

> [!NOTE] 定义 13.3（可解与幂零）
> 李代数 ${\mathfrak{g}}$ 的**导出列**（derived series）为 $D^0{\mathfrak{g}}={\mathfrak{g}}$，$D^{i+1}{\mathfrak{g}}=[D^i{\mathfrak{g}},D^i{\mathfrak{g}}]$；**下中心列**（lower central series）为 $C^0{\mathfrak{g}}={\mathfrak{g}}$，$C^{i+1}{\mathfrak{g}}=[{\mathfrak{g}},C^i{\mathfrak{g}}]$。若某 $D^m{\mathfrak{g}}=0$，称 ${\mathfrak{g}}$ **可解**（solvable）；若某 $C^m{\mathfrak{g}}=0$，称 ${\mathfrak{g}}$ **幂零**（nilpotent）。

由 Jacobi 恒等式，$[{\mathfrak{g}},[{\mathfrak{a}},\mathfrak{b}]]\subseteq[[{\mathfrak{g}},{\mathfrak{a}}],\mathfrak{b}]+[{\mathfrak{a}},[{\mathfrak{g}},\mathfrak{b}]]$，归纳可知两列中各项都是理想。又 $D^i{\mathfrak{g}}\subseteq C^i{\mathfrak{g}}$，故幂零蕴含可解。

> [!IMPORTANT] 命题 13.4（可解性与幂零性的遗传）
> (1) 可解（幂零）李代数的子代数与商仍可解（幂零）。(2) 若 ${\mathfrak{a}}$ 为理想且 ${\mathfrak{a}}$ 与 ${\mathfrak{g}}/{\mathfrak{a}}$ 可解，则 ${\mathfrak{g}}$ 可解。(3) 若 ${\mathfrak{a}}\subseteq\mathfrak{z}({\mathfrak{g}})$ 且 ${\mathfrak{g}}/{\mathfrak{a}}$ 幂零，则 ${\mathfrak{g}}$ 幂零。(4) 两个可解理想之和仍是可解理想。

**证明.** (1) 对子代数 ${\mathfrak{h}}$ 有 $D^i{\mathfrak{h}}\subseteq D^i{\mathfrak{g}}$；对满同态 $\pi$ 有 $\pi(D^i{\mathfrak{g}})=D^i\pi({\mathfrak{g}})$，幂零情形相同。(2) 若 $D^m({\mathfrak{g}}/{\mathfrak{a}})=0$，则 $D^m{\mathfrak{g}}\subseteq{\mathfrak{a}}$，于是 $D^{m+n}{\mathfrak{g}}\subseteq D^n{\mathfrak{a}}$，取 $n$ 使 $D^n{\mathfrak{a}}=0$。(3) 若 $C^m{\mathfrak{g}}\subseteq{\mathfrak{a}}$，则 $C^{m+1}{\mathfrak{g}}\subseteq[{\mathfrak{g}},{\mathfrak{a}}]=0$。(4) 设 $I,J$ 为可解理想，则 $(I+J)/J\cong I/(I\cap J)$ 可解，由 (2) 得 $I+J$ 可解。 $\blacksquare$

例如 $D^1{\mathfrak{b}}_n\subseteq{\mathfrak{n}}_n$，而 $C^i{\mathfrak{n}}_n$ 由只在 $(p,q)$ 位置（$q-p\ge i+1$）上有非零元的矩阵组成，即位于第 $i+1$ 条及更高的上对角线上，$C^{n-1}{\mathfrak{n}}_n=0$，故 ${\mathfrak{b}}_n$ 可解、${\mathfrak{n}}_n$ 幂零。由 $[\mathrm{diag}(t),E_{ij}]=(t_i-t_j)E_{ij}$ 得 $C^i{\mathfrak{b}}_n={\mathfrak{n}}_n$（$i\ge1$），因此 $n\ge2$ 时 ${\mathfrak{b}}_n$ 不幂零；同理二维李代数 $\langle x,y\mid[x,y]=y\rangle$ 可解而不幂零。

> [!IMPORTANT] 定理 13.5（Engel 定理）
> 设 $V\neq0$ 是任意域 $k$ 上的有限维向量空间，${\mathfrak{g}}\subseteq{\mathfrak{gl}}(V)$ 是由幂零自同态组成的子代数。则：
>
> 1. 存在 $0\neq v\in V$ 使 ${\mathfrak{g}} v=0$；
> 2. 存在 $V$ 的基使 ${\mathfrak{g}}$ 中一切元素均为严格上三角矩阵；
> 3. 一般地，有限维李代数 ${\mathfrak{g}}$ 幂零当且仅当对一切 $x\in{\mathfrak{g}}$，$\operatorname{ad} x$ 是幂零的。

**证明.** 先说明：若 $x\in{\mathfrak{gl}}(V)$ 幂零，$x^m=0$，则 $\operatorname{ad} x$ 在 ${\mathfrak{gl}}(V)$ 上幂零。事实上 $\operatorname{ad} x=L_x-R_x$，其中左乘 $L_x$ 与右乘 $R_x$ 交换，展开 $(L_x-R_x)^{2m-1}$ 的每一项都含 $L_x^j R_x^{2m-1-j}$，而 $j$ 与 $2m-1-j$ 必有一个 $\ge m$。

  (1) 对 $\dim{\mathfrak{g}}$ 归纳，${\mathfrak{g}}=0$ 时显然。设 ${\mathfrak{h}}\subsetneq{\mathfrak{g}}$ 为极大真子代数。对 $y\in{\mathfrak{h}}$，$\operatorname{ad} y$ 保持 ${\mathfrak{h}}$，从而诱导 ${\mathfrak{g}}/{\mathfrak{h}}$ 上的幂零自同态；这些自同态构成 ${\mathfrak{gl}}({\mathfrak{g}}/{\mathfrak{h}})$ 中由幂零元组成、维数小于 $\dim{\mathfrak{g}}$ 的子代数，由归纳假设（用于 ${\mathfrak{g}}/{\mathfrak{h}}\neq0$）存在 $x\in{\mathfrak{g}}\setminus{\mathfrak{h}}$ 使 $[{\mathfrak{h}},x]\subseteq{\mathfrak{h}}$。于是 ${\mathfrak{h}}+kx$ 是严格包含 ${\mathfrak{h}}$ 的子代数，由极大性它等于 ${\mathfrak{g}}$，且 ${\mathfrak{h}}$ 是余维 $1$ 的理想。由归纳假设 $W=\{v\in V\mid{\mathfrak{h}} v=0\}\neq0$。对 $y\in{\mathfrak{h}}$、$w\in W$ 有 $y(xw)=x(yw)+[y,x]w=0$，故 $xW\subseteq W$。$x|_W$ 幂零，从而有 $0\neq v\in W$ 使 $xv=0$，于是 ${\mathfrak{g}} v=0$。

  (2) 取 (1) 中的 $v=e_1$，对 $V/ke_1$ 上的诱导作用重复 (1)，归纳得到基 $e_1,\dots,e_n$ 使 ${\mathfrak{g}} e_i\subseteq\mathrm{span}(e_1,\dots,e_{i-1})$。

  (3) 若 $C^m{\mathfrak{g}}=0$，则 $(\operatorname{ad} x)^m{\mathfrak{g}}\subseteq C^m{\mathfrak{g}}=0$。反之，把 (2) 用于 $\operatorname{ad}{\mathfrak{g}}\subseteq{\mathfrak{gl}}({\mathfrak{g}})$，得到 ${\mathfrak{g}}$ 的基 $v_1,\dots,v_n$ 使 $I_j=\mathrm{span}(v_1,\dots,v_j)$ 满足 $[{\mathfrak{g}},I_j]\subseteq I_{j-1}$，于是 $C^j{\mathfrak{g}}\subseteq I_{n-j}$，$C^n{\mathfrak{g}}=0$。 $\blacksquare$

### 13.1.3 Lie 定理

> [!IMPORTANT] 引理 13.6（不变性引理）
> 设 $\operatorname{char} k=0$，${\mathfrak{h}}$ 是 ${\mathfrak{g}}$ 的理想，$V$ 是有限维 ${\mathfrak{g}}$-模，$\lambda\colon{\mathfrak{h}}\to k$ 线性。则 $V_\lambda=\{v\in V\mid av=\lambda(a)v,\ \forall a\in{\mathfrak{h}}\}$ 是 ${\mathfrak{g}}$-子模。

**证明.** 若 $V_\lambda=0$ 则无需证明。设 $0\neq v\in V_\lambda$，$x\in{\mathfrak{g}}$。令 $W$ 为 $v,xv,x^2v,\dots$ 张成的子空间，$n=\dim W$，则 $v,xv,\dots,x^{n-1}v$ 是 $W$ 的基。对 $a\in{\mathfrak{h}}$，由 $ax^iv=x(ax^{i-1}v)+[a,x]x^{i-1}v$ 及 $[a,x]\in{\mathfrak{h}}$ 归纳可得 $ax^iv\equiv\lambda(a)x^iv \pmod{\mathrm{span}(v,\dots,x^{i-1}v)}$。因此 $W$ 在 ${\mathfrak{h}}$ 与 $x$ 下稳定，$a|_W$ 是对角元全为 $\lambda(a)$ 的上三角矩阵，$\operatorname{Tr}_W(a)=n\lambda(a)$。把它用于 $[a,x]\in{\mathfrak{h}}$：$n\lambda([a,x])=\operatorname{Tr}_W(ax-xa)=0$，因特征为 $0$ 得 $\lambda([a,x])=0$。于是对 $w\in V_\lambda$ 有 $a(xw)=x(aw)+[a,x]w=\lambda(a)xw$，即 $xw\in V_\lambda$。 $\blacksquare$

> [!IMPORTANT] 定理 13.7（Lie 定理）
> 设 $k$ 是特征 $0$ 的代数闭域，${\mathfrak{g}}$ 可解，$V\neq0$ 是有限维 ${\mathfrak{g}}$-模。则 $V$ 中有 ${\mathfrak{g}}$ 的公共特征向量；从而 $V$ 有基使 ${\mathfrak{g}}$ 的作用全为上三角矩阵，即存在子模旗 $0=V_0\subset V_1\subset\cdots\subset V_n=V$，$\dim V_i/V_{i-1}=1$。

**证明.** 对 $\dim{\mathfrak{g}}$ 归纳。因 ${\mathfrak{g}}$ 可解，$[{\mathfrak{g}},{\mathfrak{g}}]\neq{\mathfrak{g}}$（${\mathfrak{g}}\neq0$ 时），取包含 $[{\mathfrak{g}},{\mathfrak{g}}]$ 的余维 $1$ 子空间 ${\mathfrak{h}}$，它自动是理想且可解。由归纳假设存在 $\lambda\in{\mathfrak{h}}^*$ 使 $V_\lambda\neq0$。写 ${\mathfrak{g}}={\mathfrak{h}}\oplus kx$。由引理 13.6，$V_\lambda$ 在 $x$ 下稳定；$k$ 代数闭，$x|_{V_\lambda}$ 有特征向量 $v$，它是 ${\mathfrak{g}}$ 的公共特征向量。对 $V/kv$ 归纳即得旗。 $\blacksquare$

> [!IMPORTANT] 推论 13.8
> 在特征 $0$ 代数闭域上，${\mathfrak{g}}$ 可解当且仅当 $[{\mathfrak{g}},{\mathfrak{g}}]$ 幂零。

**证明.** 若 $[{\mathfrak{g}},{\mathfrak{g}}]$ 幂零，由命题 13.4(2) 得 ${\mathfrak{g}}$ 可解。反之对伴随表示用 Lie 定理，$\operatorname{ad}{\mathfrak{g}}$ 在某基下为上三角，$\operatorname{ad}[{\mathfrak{g}},{\mathfrak{g}}]=[\operatorname{ad}{\mathfrak{g}},\operatorname{ad}{\mathfrak{g}}]$ 为严格上三角，故 $\operatorname{ad}_{[{\mathfrak{g}},{\mathfrak{g}}]}x$ 对 $x\in[{\mathfrak{g}},{\mathfrak{g}}]$ 幂零，由 Engel 定理得 $[{\mathfrak{g}},{\mathfrak{g}}]$ 幂零。 $\blacksquare$

### 13.1.4 根基、Levi 分解与 Jordan–Chevalley 分解

由命题 13.4(4)，有限维李代数 ${\mathfrak{g}}$ 有唯一的极大可解理想，称为**根基**（radical），记为 $\operatorname{rad}{\mathfrak{g}}$。若 $\operatorname{rad}{\mathfrak{g}}=0$，称 ${\mathfrak{g}}$ **半单**（semisimple）；若 ${\mathfrak{g}}$ 非交换且除 $0,{\mathfrak{g}}$ 外无理想，称 ${\mathfrak{g}}$ **单**（simple）。单李代数满足 $[{\mathfrak{g}},{\mathfrak{g}}]={\mathfrak{g}}$，故不可解，从而半单。${\mathfrak{g}}/\operatorname{rad}{\mathfrak{g}}$ 总是半单的：其可解理想的原像是 ${\mathfrak{g}}$ 的可解理想（命题 13.4(2)），必含于 $\operatorname{rad}{\mathfrak{g}}$。

> [!IMPORTANT] 定理 13.9（Levi 分解）
> 设 $\operatorname{char} k=0$。存在半单子代数 $\mathfrak{s}\subseteq{\mathfrak{g}}$ 使 ${\mathfrak{g}}=\mathfrak{s}\oplus\operatorname{rad}{\mathfrak{g}}$（向量空间直和），即 ${\mathfrak{g}}\cong\mathfrak{s}\ltimes\operatorname{rad}{\mathfrak{g}}$；任意两个这样的 $\mathfrak{s}$（**Levi 子代数**，Levi subalgebra）在形如 $\exp(\operatorname{ad} z)$（$z\in[{\mathfrak{g}},\operatorname{rad}{\mathfrak{g}}]$）的自同构下共轭。

**存在性的证明要点.** 记 $\mathfrak{r}=\operatorname{rad}{\mathfrak{g}}$，对 $\dim\mathfrak{r}$ 归纳，$\mathfrak{r}=0$ 时取 $\mathfrak{s}={\mathfrak{g}}$。若 $\mathfrak{r}$ 真包含 ${\mathfrak{g}}$ 的非零理想 $\mathfrak{m}$，对 ${\mathfrak{g}}/\mathfrak{m}$ 用归纳假设得 Levi 子代数 $\bar{\mathfrak{s}}$，其原像 ${\mathfrak{g}}'$ 的根基为 $\mathfrak{m}$，再对 ${\mathfrak{g}}'$ 用归纳假设即可。于是设 $\mathfrak{r}$ 是极小非零理想，从而交换（$[\mathfrak{r},\mathfrak{r}]$ 是真含于 $\mathfrak{r}$ 的理想）。若 $[{\mathfrak{g}},\mathfrak{r}]=0$，伴随表示可视为半单李代数 ${\mathfrak{g}}/\mathfrak{r}$ 的表示，由 Weyl 完全可约定理（定理 13.21，其证明不依赖本定理）$\mathfrak{r}$ 有 $\operatorname{ad}{\mathfrak{g}}$-稳定的补，它就是所求的理想。否则 $[{\mathfrak{g}},\mathfrak{r}]=\mathfrak{r}$，且 $\mathfrak{z}({\mathfrak{g}})=0$。令 ${\mathfrak{g}}$ 以 $(x\cdot\varphi)(y)=[x,\varphi(y)]-\varphi([x,y])$ 作用于 $\operatorname{Hom}_k({\mathfrak{g}},\mathfrak{r})$，取
  
$$
\begin{aligned}
      \mathcal{V}&=\{\varphi\mid\varphi|_{\mathfrak{r}}\in k\cdot\mathrm{id}_{\mathfrak{r}}\},\\
      \mathcal{W}&=\{\varphi\mid\varphi|_{\mathfrak{r}}=0\},\qquad \mathcal{P}=\operatorname{ad}\mathfrak{r}.
    \end{aligned}
$$

  则 $\mathcal{V}\supseteq\mathcal{W}\supseteq\mathcal{P}$ 都是子模（$x\cdot\operatorname{ad} z=\operatorname{ad}[x,z]$），${\mathfrak{g}}\cdot\mathcal{V}\subseteq\mathcal{W}$，$\dim\mathcal{V}/\mathcal{W}=1$。对 $z\in\mathfrak{r}$ 与 $\varphi|_{\mathfrak{r}}=c\,\mathrm{id}$，由 $\mathfrak{r}$ 交换得 $z\cdot\varphi=-c\,\operatorname{ad} z\in\mathcal{P}$，故半单李代数 ${\mathfrak{g}}/\mathfrak{r}$ 作用于 $\mathcal{V}/\mathcal{P}$。由 Weyl 定理，$\mathcal{W}/\mathcal{P}$ 有一维补，其上作用平凡；取其代表元 $\varphi_0$ 使 $\varphi_0|_{\mathfrak{r}}=-\mathrm{id}$，则 $x\cdot\varphi_0\in\mathcal{P}$ 对一切 $x\in{\mathfrak{g}}$ 成立。因 $\operatorname{ad}|_{\mathfrak{r}}$ 单射，$x\mapsto\operatorname{ad}^{-1}(x\cdot\varphi_0)$ 是 ${\mathfrak{g}}\to\mathfrak{r}$ 的线性映射，在 $\mathfrak{r}$ 上为恒等；其核 $\{x\mid x\cdot\varphi_0=0\}$ 是子代数，且是 $\mathfrak{r}$ 的补。 $\blacksquare$

上述论证与 Weyl 定理证明的第三步同型。用上同调的语言，交换理想 $\mathfrak{r}$ 给出的扩张 $0\to\mathfrak{r}\to{\mathfrak{g}}\to{\mathfrak{g}}/\mathfrak{r}\to0$ 的分裂障碍是 $H^2({\mathfrak{g}}/\mathfrak{r},\mathfrak{r})$ 中的一个类，而对半单李代数与有限维模 $H^2$ 为零（Whitehead 第二引理；群扩张的类似情形见第 6.1 节）。共轭性的证明从略。例如 ${\mathfrak{gl}}_n={\mathfrak{sl}}_n\oplus k\cdot I$，$\operatorname{rad}{\mathfrak{gl}}_n=k\cdot I$；仿射变换群的李代数 ${\mathfrak{gl}}_n\ltimes k^n$ 的根基为 $k\cdot I\ltimes k^n$，Levi 子代数为 ${\mathfrak{sl}}_n$；三维欧氏运动群的李代数为 ${\mathfrak{so}}_3\ltimes{\mathbb{R}}^3$，根基为 ${\mathbb{R}}^3$。

> [!IMPORTANT] 命题 13.10（Jordan–Chevalley 分解）
> 设 $V$ 是有限维复向量空间，$x\in\operatorname{End}(V)$。存在唯一的 $x_s,x_n\in\operatorname{End}(V)$ 使 $x=x_s+x_n$，$x_s$ 可对角化，$x_n$ 幂零，$x_sx_n=x_nx_s$。此外：(1) 存在无常数项的多项式 $p,q\in{\mathbb{C}}[T]$ 使 $x_s=p(x)$，$x_n=q(x)$；(2) 在 ${\mathfrak{gl}}(V)$ 中 $(\operatorname{ad} x)_s=\operatorname{ad} x_s$，$(\operatorname{ad} x)_n=\operatorname{ad} x_n$。

**证明.** 复数域上 $x$ 的特征多项式分裂，分解的存在性、唯一性以及 $x_s = p(x)$、$x_n = q(x)$ 为 $x$ 的多项式直接由第 1 章定理 1.20 给出。为使 $p, q$ 无常数项：若 $0$ 是 $x$ 的特征值，则在 $\operatorname{ker} x$ 上 $x_s = 0$ 迫使 $p(0) = 0$；若 $x$ 可逆，由 Cayley–Hamilton 定理（定理 1.5）可将 $\mathrm{id}_V$ 写为 $x$ 的无常数项多项式，从而消去 $p$ 的常数项，并取 $q(T) = T - p(T)$。(2) 记 $x_s$ 的特征值为 $a_i$，在其特征基下 $\operatorname{ad} x_s(E_{ij})=(a_i-a_j)E_{ij}$，故 $\operatorname{ad} x_s$ 可对角化；$\operatorname{ad} x_n$ 幂零（Engel 定理证明的第一段），且 $[\operatorname{ad} x_s,\operatorname{ad} x_n]=\operatorname{ad}[x_s,x_n]=0$，由唯一性得结论。 $\blacksquare$

对完全域上的算子，经 Galois 下降同样有 Jordan–Chevalley 分解；对非完全域可能失败：在 $k={\mathbb{F}}_p(t)$ 上，$Ae_i=e_{i+1}$（$i<p$）、$Ae_p=te_1$ 的特征多项式为 $T^p-t=(T-t^{1/p})^p$，故 $A_s=t^{1/p}I$ 不定义在 $k$ 上。

> [!WARNING] 特征 $p$ 下的失效与障碍
> Lie 定理与本章后续的 Weyl 定理都依赖特征 $0$。在 ${\mathbb{F}}_p$ 上取 ${\mathfrak{g}}=\langle x,y\mid[x,y]=y\rangle$（可解），令 $V$ 有基 $v_0,\dots,v_{p-1}$，$xv_i=iv_i$，$yv_i=v_{i+1}$（下标模 $p$）。直接验证 $[x,y]v_i=(i+1)v_{i+1}-iv_{i+1}=yv_i$，故 $V$ 是 ${\mathfrak{g}}$-模；$x$ 的特征值 $0,1,\dots,p-1$ 互异，任何非零子模含某个 $v_i$，再用 $y$ 得到全部 $v_j$，所以 $V$ 是 $p$ 维不可约模，没有公共特征向量。不变性引理的证明恰在“$n\lambda([a,x])=0\Rightarrow\lambda([a,x])=0$”处用到 $n=\dim W$ 在 $k$ 中可逆。同样，$p\ge3$ 时 ${\mathfrak{sl}}_2({\mathbb{F}}_p)$ 的 Killing 型 $K(a,b)=4\operatorname{tr}(ab)$ 非退化，但 ${\mathfrak{sl}}_2({\mathbb{F}}_p)$ 在 $p$ 次齐次多项式空间 $V={\mathbb{F}}_p[x,y]_p$ 上的表示（$e,f,h$ 按例 13.2 作为微分算子作用）不完全可约：$W=\mathrm{span}(x^p,y^p)$ 被 $e,f,h$ 零化，是子模；若有稳定补 $U$，则 $e(V)=e(U)\subseteq U$，而 $e(x^{p-1}y)=x^p$，于是 $x^p\in U\cap W=0$，矛盾。不分裂扩张 $0\to W\to V\to V/W\to0$ 的类位于 $\operatorname{Ext}^1(V/W,W)\cong H^1({\mathfrak{g}},\operatorname{Hom}(V/W,W))$（见注 13.18），这一上同调群度量了完全可约性的障碍。

## 13.2 Killing 型与半单性

从本节起取 $k={\mathbb{C}}$，李代数与表示均为有限维。结论对一切特征 $0$ 的代数闭域成立；Cartan 判据与 Weyl 定理经扩张基域对一切特征 $0$ 的域成立。

### 13.2.1 Killing 型与 Cartan 判据

> [!NOTE] 定义 13.11（不变型与 Killing 型）
> ${\mathfrak{g}}$ 上的对称双线性型 $\beta$ 称为**不变的**（invariant），若 $\beta([x,y],z)=\beta(x,[y,z])$。对表示 $\rho\colon{\mathfrak{g}}\to{\mathfrak{gl}}(V)$，**迹型**（trace form）$\beta_V(x,y)=\operatorname{Tr}(\rho(x)\rho(y))$ 是不变型，因为 $\operatorname{Tr}([X,Y]Z)=\operatorname{Tr}(X[Y,Z])$。伴随表示的迹型 $K(x,y)=\operatorname{Tr}(\operatorname{ad} x\,\operatorname{ad} y)$ 称为 **Killing 型**（Killing form）。

Killing 型有以下性质：(a) 若 ${\mathfrak{a}}$ 是理想，则 ${\mathfrak{a}}^\perp=\{x\mid K(x,{\mathfrak{a}})=0\}$ 也是理想：对 $x\in{\mathfrak{a}}^\perp$、$y\in{\mathfrak{g}}$、$z\in{\mathfrak{a}}$，$K([y,x],z)=-K(x,[y,z])=0$；(b) 若 ${\mathfrak{a}}$ 是理想，则 ${\mathfrak{a}}$ 自身的 Killing 型等于 $K|_{{\mathfrak{a}}\times{\mathfrak{a}}}$：对 $x,y\in{\mathfrak{a}}$，$\operatorname{ad} x\,\operatorname{ad} y$ 把 ${\mathfrak{g}}$ 映入 ${\mathfrak{a}}$，其迹等于在 ${\mathfrak{a}}$ 上的迹；(c) 对 $\varphi\in\operatorname{Aut}({\mathfrak{g}})$ 有 $K(\varphi x,\varphi y)=K(x,y)$。

#### 例 13.12（${\mathfrak{sl}}_2$ 与 ${\mathfrak{sl}}_n$ 的 Killing 型）

  在基 $(e,h,f)$ 下，$\operatorname{ad} h=\mathrm{diag}(2,0,-2)$；$\operatorname{ad} e$ 把 $h\mapsto-2e$、$f\mapsto h$；$\operatorname{ad} f$ 把 $e\mapsto-h$、$h\mapsto2f$。于是 $K(h,h)=8$，$K(e,f)=4$，其余基元配对为零，即 $K(x,y)=4\operatorname{tr}(xy)$，Gram 矩阵行列式为 $-128\neq0$。一般地 $K_{{\mathfrak{sl}}_n}(x,y)=2n\operatorname{tr}(xy)$。对二维李代数 $\langle x,y\mid[x,y]=y\rangle$，$K(x,x)=1$，$K(y,\cdot)=0$，Killing 型退化且在 $[{\mathfrak{g}},{\mathfrak{g}}]=ky$ 上为零。

> [!IMPORTANT] 定理 13.13（Cartan 可解判据）
> 设 $V$ 是有限维复向量空间，${\mathfrak{g}}\subseteq{\mathfrak{gl}}(V)$ 为子代数，且对一切 $x\in[{\mathfrak{g}},{\mathfrak{g}}]$、$y\in{\mathfrak{g}}$ 有 $\operatorname{Tr}(xy)=0$。则 ${\mathfrak{g}}$ 可解。

**证明.** 只需证每个 $x\in[{\mathfrak{g}},{\mathfrak{g}}]$ 是幂零自同态：此时由 Engel 定理 $[{\mathfrak{g}},{\mathfrak{g}}]$ 幂零，从而 ${\mathfrak{g}}$ 可解。取 $x_s$ 的特征基 $e_1,\dots,e_n$，$x_s=\mathrm{diag}(a_1,\dots,a_n)$，令 $\bar s=\mathrm{diag}(\bar a_1,\dots,\bar a_n)$（复共轭），它在 $x$ 的每个广义特征空间 $V^{a}$ 上作用为数乘 $\bar a$，因此与 $x_n$ 交换，$\bar sx_n$ 幂零。于是
  
$$
\operatorname{Tr}(\bar s x)=\operatorname{Tr}(\bar s x_s)+\operatorname{Tr}(\bar s x_n)=\textstyle\sum_i|a_i|^2 .
$$

  另一方面，在 ${\mathfrak{gl}}(V)$ 的基 $E_{ij}$ 下 $\operatorname{ad}\bar s(E_{ij})=(\bar a_i-\bar a_j)E_{ij}$，$\operatorname{ad} x_s(E_{ij})=(a_i-a_j)E_{ij}$。取插值多项式 $R$ 使 $R(a_i-a_j)=\bar a_i-\bar a_j$ 对一切 $i,j$ 成立（$a_i-a_j=a_k-a_l$ 时右端亦相等，故条件相容，且 $R(0)=0$），则 $\operatorname{ad}\bar s=R(\operatorname{ad} x_s)$。由命题 13.10，$\operatorname{ad} x_s=(\operatorname{ad} x)_s=P(\operatorname{ad} x)$，$P$ 无常数项，故 $\operatorname{ad}\bar s$ 是 $\operatorname{ad} x$ 的无常数项多项式 $\sum_{k\ge1}c_k(\operatorname{ad} x)^k$。由于 $x\in{\mathfrak{g}}$，对 $y\in{\mathfrak{g}}$ 有 $[\bar s,y]=\sum_{k\ge1}c_k(\operatorname{ad} x)^ky\in[{\mathfrak{g}},{\mathfrak{g}}]$。写 $x=\sum_j[y_j,z_j]$（$y_j,z_j\in{\mathfrak{g}}$），由 $\operatorname{Tr}(\bar s[y,z])=\operatorname{Tr}([\bar s,y]z)$ 与假设得
  
$$
\operatorname{Tr}(\bar sx)=\textstyle\sum_j\operatorname{Tr}([\bar s,y_j]z_j)=0 .
$$

  所以一切 $a_i=0$，$x_s=0$，$x$ 幂零。 $\blacksquare$

> [!IMPORTANT] 推论 13.14（Killing 型的可解判据）
> ${\mathfrak{g}}$ 可解当且仅当 $K(x,y)=0$ 对一切 $x\in[{\mathfrak{g}},{\mathfrak{g}}]$、$y\in{\mathfrak{g}}$ 成立。

**证明.** 必要性：由 Lie 定理，$\operatorname{ad}{\mathfrak{g}}$ 在某基下上三角，$\operatorname{ad}[{\mathfrak{g}},{\mathfrak{g}}]$ 严格上三角，两者乘积严格上三角，迹为零。充分性：把定理 13.13 用于 $\operatorname{ad}{\mathfrak{g}}\subseteq{\mathfrak{gl}}({\mathfrak{g}})$，注意 $[\operatorname{ad}{\mathfrak{g}},\operatorname{ad}{\mathfrak{g}}]=\operatorname{ad}[{\mathfrak{g}},{\mathfrak{g}}]$，得 $\operatorname{ad}{\mathfrak{g}}\cong{\mathfrak{g}}/\mathfrak{z}({\mathfrak{g}})$ 可解，再由命题 13.4(2) 得 ${\mathfrak{g}}$ 可解。 $\blacksquare$

> [!IMPORTANT] 定理 13.15（Cartan 半单判据）
> ${\mathfrak{g}}$ 半单当且仅当 Killing 型 $K$ 非退化。

**证明.** 设 ${\mathfrak{g}}$ 半单，$\mathfrak{s}={\mathfrak{g}}^\perp$ 是理想，其 Killing 型为 $K|_{\mathfrak{s}}=0$，由推论 13.14 $\mathfrak{s}$ 可解，故 $\mathfrak{s}\subseteq\operatorname{rad}{\mathfrak{g}}=0$。反之设 $K$ 非退化而 $\operatorname{rad}{\mathfrak{g}}\neq0$。$\operatorname{rad}{\mathfrak{g}}$ 的导出列各项都是 ${\mathfrak{g}}$ 的理想，其最后一个非零项 ${\mathfrak{a}}$ 是交换理想。对 $x\in{\mathfrak{a}}$、$y\in{\mathfrak{g}}$，$\operatorname{ad} x\,\operatorname{ad} y$ 把 ${\mathfrak{g}}$ 映入 ${\mathfrak{a}}$ 且把 ${\mathfrak{a}}$ 映为 $0$，故 $(\operatorname{ad} x\,\operatorname{ad} y)^2=0$，$K(x,y)=0$，即 ${\mathfrak{a}}\subseteq{\mathfrak{g}}^\perp=0$，矛盾。 $\blacksquare$

### 13.2.2 半单李代数的单理想分解与导子

> [!IMPORTANT] 定理 13.16（单理想分解）
> 设 ${\mathfrak{g}}$ 半单。(1) 对任意理想 ${\mathfrak{a}}$，${\mathfrak{g}}={\mathfrak{a}}\oplus{\mathfrak{a}}^\perp$ 是理想直和，且 $[{\mathfrak{a}},{\mathfrak{a}}^\perp]=0$。(2) ${\mathfrak{g}}={\mathfrak{g}}_1\oplus\cdots\oplus{\mathfrak{g}}_t$，${\mathfrak{g}}_i$ 为单理想；${\mathfrak{g}}$ 的单理想恰为这些 ${\mathfrak{g}}_i$，每个理想是其中若干个的直和，故分解唯一。(3) $[{\mathfrak{g}},{\mathfrak{g}}]={\mathfrak{g}}$；${\mathfrak{g}}$ 的理想与商都是半单的，且 ${\mathfrak{g}}_i$ 的 Killing 型是 $K|_{{\mathfrak{g}}_i}$。

**证明.** (1) ${\mathfrak{a}}\cap{\mathfrak{a}}^\perp$ 是理想，其 Killing 型为 $K$ 的限制，恒为零，由推论 13.14 可解，故为零；$K$ 非退化给出 $\dim{\mathfrak{a}}^\perp\ge\dim{\mathfrak{g}}-\dim{\mathfrak{a}}$，于是 ${\mathfrak{g}}={\mathfrak{a}}\oplus{\mathfrak{a}}^\perp$，且 $[{\mathfrak{a}},{\mathfrak{a}}^\perp]\subseteq{\mathfrak{a}}\cap{\mathfrak{a}}^\perp=0$。(2) 取极小非零理想 ${\mathfrak{g}}_1$，则 ${\mathfrak{g}}={\mathfrak{g}}_1\oplus{\mathfrak{g}}_1^\perp$。因 $[{\mathfrak{g}}_1^\perp,{\mathfrak{g}}_1]=0$，${\mathfrak{g}}_1$ 的理想就是 ${\mathfrak{g}}$ 的理想，故 ${\mathfrak{g}}_1$ 无非平凡理想；它非交换（否则是可解理想），从而单。${\mathfrak{g}}_1^\perp$ 的可解理想同样是 ${\mathfrak{g}}$ 的可解理想，故 ${\mathfrak{g}}_1^\perp$ 半单，对维数归纳即得分解。若 ${\mathfrak{a}}$ 是单理想，则 ${\mathfrak{a}}=[{\mathfrak{g}},{\mathfrak{a}}]=\sum_i[{\mathfrak{g}}_i,{\mathfrak{a}}]$，$[{\mathfrak{g}}_i,{\mathfrak{a}}]\subseteq{\mathfrak{g}}_i\cap{\mathfrak{a}}$，某个 ${\mathfrak{g}}_i\cap{\mathfrak{a}}\neq0$，由两者皆单得 ${\mathfrak{a}}={\mathfrak{g}}_i$。一般理想 ${\mathfrak{a}}$ 由 (1) 半单，从而是单理想之和。(3) $[{\mathfrak{g}},{\mathfrak{g}}]=\bigoplus_i[{\mathfrak{g}}_i,{\mathfrak{g}}_i]=\bigoplus_i{\mathfrak{g}}_i$；商 ${\mathfrak{g}}/{\mathfrak{a}}\cong{\mathfrak{a}}^\perp$ 是理想，故半单；最后一条由性质 (b)。 $\blacksquare$

> [!IMPORTANT] 定理 13.17（半单李代数的导子皆为内导子）
> 若 ${\mathfrak{g}}$ 半单，则 $\operatorname{ad}\colon{\mathfrak{g}}\to\operatorname{Der}({\mathfrak{g}})$ 是同构。

**证明.** $\operatorname{ad}$ 单射，因为 $\mathfrak{z}({\mathfrak{g}})$ 是可解理想。记 $M=\operatorname{ad}{\mathfrak{g}}$，$D=\operatorname{Der}({\mathfrak{g}})$，$M$ 是 $D$ 的理想。$D$ 上的迹型 $\kappa(d_1,d_2)=\operatorname{Tr}(d_1d_2)$ 不变，在 $M$ 上的限制就是 $K$，非退化。令 $M^\perp$ 为 $M$ 关于 $\kappa$ 的正交补，它是理想且 $M\cap M^\perp=0$，于是 $[M,M^\perp]\subseteq M\cap M^\perp=0$。对 $d\in M^\perp$、$x\in{\mathfrak{g}}$，$\operatorname{ad}(dx)=[d,\operatorname{ad} x]=0$，故 $dx\in\mathfrak{z}({\mathfrak{g}})=0$，$d=0$。由 $\dim M^\perp\ge\dim D-\dim M$ 得 $D=M$。 $\blacksquare$

> **注 13.18（第一上同调与扩张）**：
  对 ${\mathfrak{g}}$-模 $E$，满足 $a([x,y])=xa(y)-ya(x)$ 的线性映射 $a\colon{\mathfrak{g}}\to E$ 称为 $1$-上闭链，形如 $a(x)=xv$ 的称为上边缘，商为 $H^1({\mathfrak{g}},E)$。$H^1({\mathfrak{g}},{\mathbb{C}})=({\mathfrak{g}}/[{\mathfrak{g}},{\mathfrak{g}}])^*$，$H^1({\mathfrak{g}},{\mathfrak{g}})=\operatorname{Der}({\mathfrak{g}})/\operatorname{ad}{\mathfrak{g}}$；定理 13.16(3) 与定理 13.17 说明二者对半单 ${\mathfrak{g}}$ 为零。模扩张 $0\to U\to V\to W\to0$ 选定线性截面后，${\mathfrak{g}}$ 的作用写成 $(u,w)\mapsto(xu+a(x)w,xw)$，$a$ 是 $\operatorname{Hom}(W,U)$ 值 $1$-上闭链，扩张分裂当且仅当 $a$ 是上边缘，于是扩张类与 $\operatorname{Ext}^1(W,U)\cong H^1({\mathfrak{g}},\operatorname{Hom}(W,U))$ 对应。这与群的交叉同态（第 6.1 节）及结合代数的外导子 $\mathit{HH}^1$（第 6.2 节）同型。

### 13.2.3 Casimir 算子与 Weyl 完全可约定理

> [!IMPORTANT] 引理 13.19
> 设 ${\mathfrak{g}}$ 半单，$\rho\colon{\mathfrak{g}}\to{\mathfrak{gl}}(V)$ 是忠实表示，则迹型 $\beta_V$ 非退化。

**证明.** $\mathfrak{s}=\operatorname{ker}\beta_V$ 是理想，$\rho(\mathfrak{s})\subseteq{\mathfrak{gl}}(V)$ 满足 $\operatorname{Tr}(xy)=0$（$x,y\in\rho(\mathfrak{s})$），由定理 13.13 可解，故 $\mathfrak{s}\cong\rho(\mathfrak{s})$ 是可解理想，$\mathfrak{s}=0$。 $\blacksquare$

设 ${\mathfrak{g}}$ 半单，$\rho$ 忠实，$x_1,\dots,x_m$ 是 ${\mathfrak{g}}$ 的基，$y_1,\dots,y_m$ 是关于 $\beta_V$ 的对偶基，即 $\beta_V(x_i,y_j)=\delta_{ij}$。称 $c_V=\sum_i\rho(x_i)\rho(y_i)\in\operatorname{End}(V)$ 为 **Casimir 算子**（Casimir operator）。

> [!IMPORTANT] 命题 13.20
> $c_V$ 与基的选取无关，与一切 $\rho(x)$ 交换，且 $\operatorname{Tr}_V(c_V)=\dim{\mathfrak{g}}$。

**证明.** 无关性：$\sum_ix_i\otimes y_i\in{\mathfrak{g}}\otimes{\mathfrak{g}}$ 是 $\mathrm{id}_{\mathfrak{g}}$ 在同构 $\operatorname{End}({\mathfrak{g}})\cong{\mathfrak{g}}\otimes{\mathfrak{g}}^*\cong{\mathfrak{g}}\otimes{\mathfrak{g}}$（后者经 $\beta_V$）下的像。交换性：对 $x\in{\mathfrak{g}}$ 写 $[x,x_i]=\sum_ja_{ij}x_j$，$[x,y_i]=\sum_jb_{ij}y_j$。由不变性，$a_{ij}=\beta_V([x,x_i],y_j)=-\beta_V(x_i,[x,y_j])=-b_{ji}$。于是
  
$$
[\rho(x),c_V]=\textstyle\sum_{i,j}a_{ij}\rho(x_j)\rho(y_i)+\sum_{i,j}b_{ij}\rho(x_i)\rho(y_j)=\sum_{i,j}(a_{ij}+b_{ji})\rho(x_j)\rho(y_i)=0 .
$$

  最后 $\operatorname{Tr}_V(c_V)=\sum_i\beta_V(x_i,y_i)=m$。 $\blacksquare$

例如 ${\mathfrak{sl}}_2$ 在 ${\mathbb{C}}^2$ 上，$\beta_V(x,y)=\operatorname{tr}(xy)$，基 $(e,h,f)$ 的对偶基为 $(f,h/2,e)$，$c_V=ef+h^2/2+fe=\tfrac32I$，迹为 $3=\dim{\mathfrak{sl}}_2$。

> [!IMPORTANT] 定理 13.21（Weyl 完全可约定理）
> 半单李代数 ${\mathfrak{g}}$ 的每个有限维表示都完全可约，即每个子模都有子模补。

**证明.** 由定理 13.16(3)，$\rho({\mathfrak{g}})$ 半单。若 $\rho({\mathfrak{g}})=0$，结论显然；以下以 $\rho({\mathfrak{g}})$ 代替 ${\mathfrak{g}}$，设 $\rho$ 忠实。先注意半单 ${\mathfrak{g}}$ 的一维表示平凡：$\rho([x,y])=[\rho(x),\rho(y)]=0$ 而 ${\mathfrak{g}}=[{\mathfrak{g}},{\mathfrak{g}}]$。设 $W\subseteq V$ 为子模。

  **第一步**：$\dim V/W=1$ 且 $W$ 不可约。${\mathfrak{g}}$ 在 $V/W$ 上平凡，故 $\rho(x)V\subseteq W$，从而 $c_V(V)\subseteq W$，$c_V$ 在 $V/W$ 上为零。$c_V|_W$ 是不可约模的自同态，由 Schur 引理为数乘 $a$。于是 $a\dim W=\operatorname{Tr}_V(c_V)=\dim{\mathfrak{g}}\neq0$，$a\neq0$。$\operatorname{ker} c_V$ 是子模，与 $W$ 交为零，又 $c_V$ 的像在 $W$ 中，故 $\dim\operatorname{ker} c_V\ge1$，$V=W\oplus\operatorname{ker} c_V$。

  **第二步**：$\dim V/W=1$，对 $\dim W$ 归纳。若 $W$ 可约，取子模 $0\neq W'\subsetneq W$。在 $V/W'$ 中 $W/W'$ 余维为 $1$，由归纳有补 $\tilde V/W'$，$\dim\tilde V/W'=1$；再对 $W'\subset\tilde V$ 用归纳得 $\tilde V=W'\oplus L$，$\dim L=1$。由 $\tilde V\cap W=W'$ 得 $L\cap W=L\cap W'=0$，故 $V=W\oplus L$。

  **第三步**：一般情形。$\operatorname{Hom}(V,W)$ 以 $(x\cdot f)(v)=xf(v)-f(xv)$ 成为 ${\mathfrak{g}}$-模。令 $\mathcal{V}=\{f\mid f|_W\in{\mathbb{C}}\cdot\mathrm{id}_W\}$，$\mathcal{W}=\{f\mid f|_W=0\}$，直接验证 ${\mathfrak{g}}\cdot\mathcal{V}\subseteq\mathcal{W}$，二者都是子模，且 $\dim\mathcal{V}/\mathcal{W}=1$。由第二步 $\mathcal{V}=\mathcal{W}\oplus{\mathbb{C}} f$，${\mathbb{C}} f$ 为子模；${\mathfrak{g}}\cdot f\subseteq\mathcal{W}\cap{\mathbb{C}} f=0$，故 $f$ 是模同态，且 $f|_W=a\,\mathrm{id}_W$，$a\neq0$。于是 $\operatorname{ker} f$ 是 $W$ 的子模补。 $\blacksquare$

由注 13.18，Weyl 定理等价于：对一切有限维模 $E$，$H^1({\mathfrak{g}},E)=0$（Whitehead 第一引理）。它是有限群 Maschke 定理（第 3.1 节）在李代数中的对应。定理的三个条件各自不可缺少：半单性（${\mathbb{C}}$ 以 $t\mapsto\left(\begin{smallmatrix}0&t\\0&0\end{smallmatrix}\right)$ 作用于 ${\mathbb{C}}^2$，子模 ${\mathbb{C}} e_1$ 无补），特征 $0$（第 13.1 节末 ${\mathfrak{sl}}_2({\mathbb{F}}_p)$ 的反例），以及有限维（第 14.2 节的 Verma 模）。

### 13.2.4 抽象 Jordan 分解

> [!IMPORTANT] 定理 13.22（抽象 Jordan 分解）
> 设 ${\mathfrak{g}}$ 半单，$x\in{\mathfrak{g}}$。存在唯一的 $x_s,x_n\in{\mathfrak{g}}$ 使 $x=x_s+x_n$，$\operatorname{ad} x_s$ 可对角化，$\operatorname{ad} x_n$ 幂零，$[x_s,x_n]=0$。若 $[x,y]=0$，则 $[x_s,y]=[x_n,y]=0$。对 ${\mathfrak{g}}$ 的任意有限维表示 $\rho$，$\rho(x_s)=\rho(x)_s$，$\rho(x_n)=\rho(x)_n$。

**证明.** 设 $\operatorname{ad} x=\sigma+\nu$ 为 ${\mathfrak{gl}}({\mathfrak{g}})$ 中的 Jordan–Chevalley 分解，${\mathfrak{g}}=\bigoplus_\lambda{\mathfrak{g}}_\lambda$ 为 $\operatorname{ad} x$ 的广义特征空间分解。由 $(\operatorname{ad} x-\lambda-\mu)[y,z]=[(\operatorname{ad} x-\lambda)y,z]+[y,(\operatorname{ad} x-\mu)z]$ 得
  
$$
(\operatorname{ad} x-\lambda-\mu)^N[y,z]=\textstyle\sum_{j=0}^N\binom Nj\bigl[(\operatorname{ad} x-\lambda)^jy,(\operatorname{ad} x-\mu)^{N-j}z\bigr],
$$

  故 $[{\mathfrak{g}}_\lambda,{\mathfrak{g}}_\mu]\subseteq{\mathfrak{g}}_{\lambda+\mu}$。$\sigma$ 在 ${\mathfrak{g}}_\lambda$ 上为数乘 $\lambda$，因此 $\sigma[y,z]=(\lambda+\mu)[y,z]=[\sigma y,z]+[y,\sigma z]$，$\sigma$ 是导子。由定理 13.17，$\sigma=\operatorname{ad} x_s$，$x_s\in{\mathfrak{g}}$；令 $x_n=x-x_s$，则 $\operatorname{ad} x_n=\nu$。$\operatorname{ad}$ 单射给出 $[x_s,x_n]=0$ 与唯一性。若 $[x,y]=0$，则 $\operatorname{ad} y$ 与 $\operatorname{ad} x$ 交换，从而与 $\operatorname{ad} x$ 的多项式 $\sigma$ 交换，$\operatorname{ad}[x_s,y]=[\sigma,\operatorname{ad} y]=0$。 $\blacksquare$

**表示相容性的证明要点.** 令 ${\mathfrak{g}}'=\rho({\mathfrak{g}})\subseteq{\mathfrak{gl}}(V)$，考察 ${\mathfrak{gl}}(V)$ 的子代数 $L$：它由正规化 ${\mathfrak{g}}'$、保持每个子模 $W$ 且 $\operatorname{Tr}(y|_W)=0$ 的 $y$ 组成。$\rho(x)_s,\rho(x)_n$ 是 $\rho(x)$ 的无常数项多项式，故保持每个子模；由命题 13.10(2)，$\operatorname{ad}\rho(x)_s=(\operatorname{ad}\rho(x))_s$ 是 $\operatorname{ad}\rho(x)$ 的多项式，故正规化 ${\mathfrak{g}}'$；又 $\rho(x)_n|_W$ 幂零，$\operatorname{Tr}(\rho(x)_s|_W)=\operatorname{Tr}(\rho(x)|_W)=0$，所以二者属于 $L$。${\mathfrak{g}}'\subseteq L$ 是理想（${\mathfrak{g}}'=[{\mathfrak{g}}',{\mathfrak{g}}']$ 保证迹条件）。由定理 13.17，$L$ 中元素在 ${\mathfrak{g}}'$ 上的伴随作用是内导子，故 $L={\mathfrak{g}}'\oplus C_L({\mathfrak{g}}')$；$C_L({\mathfrak{g}}')$ 中元素与 ${\mathfrak{g}}'$ 交换，由 Weyl 定理与 Schur 引理在每个不可约直和项上为数乘，又迹为零，故为零。于是 $\rho(x)_s,\rho(x)_n\in\rho({\mathfrak{g}})$，再比较伴随作用的 Jordan 分解即得 $\rho(x_s)=\rho(x)_s$。 $\blacksquare$

特别地，对 ${\mathfrak{sl}}_n\subseteq{\mathfrak{gl}}_n$，抽象 Jordan 分解与矩阵的 Jordan 分解一致（$\operatorname{tr} x_n=0$ 保证 $x_s\in{\mathfrak{sl}}_n$）。需注意：$x=\left(\begin{smallmatrix}a&1\\0&-a\end{smallmatrix}\right)$（$a\neq0$）有两个互异特征值，故 $x_s=x$、$x_n=0$，严格上三角部分并不是幂零部分。对非半单的线性李代数，矩阵 Jordan 分解的两部分可能不在 ${\mathfrak{g}}$ 中：${\mathfrak{g}}={\mathbb{C}} x\subseteq{\mathfrak{gl}}_2$，$x=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$，两部分 $I$ 与 $E_{12}$ 都不在 ${\mathfrak{g}}$ 中。

### 13.2.5 李代数上同调与 Whitehead 引理

注 13.18 的导子障碍与第 13.1 节 Levi 分解的扩张障碍均统一于李代数上同调。

> [!NOTE] 定义 13.23（Chevalley–Eilenberg 复形与李代数上同调）
> 设 ${\mathfrak{g}}$ 为域 $k$ 上的李代数，$M$ 为 ${\mathfrak{g}}$-模。**Chevalley–Eilenberg 复形**（Chevalley–Eilenberg complex）$C^\bullet({\mathfrak{g}}, M)$ 的第 $p$ 项为 $C^p({\mathfrak{g}}, M) \coloneqq \operatorname{Hom}_k\bigl(\bigwedge^p {\mathfrak{g}}, M\bigr)$（即 ${\mathfrak{g}}^p \to M$ 的交错多重线性映射空间），上边缘算子 $d \colon C^p({\mathfrak{g}}, M) \to C^{p+1}({\mathfrak{g}}, M)$ 定义为
>
> $$
> \begin{aligned}
>       (df)(x_0, \dots, x_p) &= \sum_{i=0}^p (-1)^i x_i \cdot f(x_0, \dots, \widehat{x_i}, \dots, x_p) \\
>       &\quad + \sum_{0 \le i < j \le p} (-1)^{i+j} f\bigl([x_i, x_j],\, x_0, \\
>       &\qquad\qquad \dots, \widehat{x_i}, \dots, \widehat{x_j}, \dots, x_p\bigr).
>     \end{aligned}
> $$
>
>   复形满足 $d^2 = 0$，其上同调 $H^p({\mathfrak{g}}, M) \coloneqq H^p(C^\bullet({\mathfrak{g}}, M))$ 称为 ${\mathfrak{g}}$ 取值于 $M$ 的**李代数上同调**（Lie algebra cohomology）。

验证 $d^2 = 0$ 可用 Cartan 魔术公式：对 $x \in {\mathfrak{g}}$，定义缩并 $(\iota_x f)(x_1, \dots, x_{p-1}) \coloneqq f(x, x_1, \dots, x_{p-1})$ 与李导数作用

$$
\begin{aligned}
    (L_x f)(x_1, \dots, x_p) &\coloneqq x \cdot f(x_1, \dots, x_p) \\
    &\quad - \sum_{j=1}^p f(x_1, \dots, [x, x_j], \dots, x_p).
  \end{aligned}
$$

直接展开即得 $L_x = d\iota_x + \iota_x d$、$[L_x, L_y] = L_{[x, y]}$ 与 $[L_x, \iota_y] = \iota_{[x, y]}$，且 $L_x d = d L_x$（对次数归纳：由 $\iota_x d^2 = (L_x - d\iota_x)d = d^2 \iota_x$ 及零次情形 $(d^2 m)(x, y) = x(ym) - y(xm) - [x, y]m = 0$ 推出 $d^2 = 0$）。从同调代数角度，$H^p({\mathfrak{g}}, M) \cong \operatorname{Ext}^p_{U({\mathfrak{g}})}(k, M)$（对应 Chevalley–Eilenberg 自由分解 $U({\mathfrak{g}}) \otimes_k \bigwedge^\bullet {\mathfrak{g}} \to k$，见第 14.2 节与第 16.2 节）。低次上同调具有直接代数意义：

- $H^0({\mathfrak{g}}, M) = M^{\mathfrak{g}}$ 为不变元子空间；
- $H^1({\mathfrak{g}}, M) = \operatorname{Der}({\mathfrak{g}}, M)/\mathrm{InnDer}({\mathfrak{g}}, M)$，分类模扩张（注 13.18）；
- $H^2({\mathfrak{g}}, M)$ 分类以阿贝尔理想 $M$ 为核的李代数扩张 $0 \to M \to \widetilde{\mathfrak{g}} \to {\mathfrak{g}} \to 0$ 的等价类（$2$-上闭链 $\omega \in C^2({\mathfrak{g}}, M)$ 在 ${\mathfrak{g}} \oplus M$ 上定义括号 $[(x, m), (y, n)] = ([x, y],\, xn - ym + \omega(x, y))$，上闭链条件恰为 Jacobi 恒等式）；特别地，$H^2({\mathfrak{g}}, k)$ 分类 ${\mathfrak{g}}$ 的**中心扩张**（central extension）。

> [!IMPORTANT] 定理 13.24（Whitehead 第一与第二引理）
> 设 ${\mathfrak{g}}$ 为特征 $0$ 域上的有限维半单李代数，$M$ 为有限维 ${\mathfrak{g}}$-模。
>
> 1. 若 $M$ 不可约且非平凡，则对一切 $p \ge 0$ 有 $H^p({\mathfrak{g}}, M) = 0$。
> 2. （**Whitehead 第一引理**）$H^1({\mathfrak{g}}, M) = 0$；
> 3. （**Whitehead 第二引理**）$H^2({\mathfrak{g}}, M) = 0$。

**证明.** (1) 设 $\rho \colon {\mathfrak{g}} \to {\mathfrak{gl}}(M)$ 为非平凡不可约表示。由定理 13.16，$\operatorname{ker}\rho$ 是理想直和项，写 ${\mathfrak{g}} = \overline{\mathfrak{g}} \oplus \operatorname{ker}\rho$，其中 $\overline{\mathfrak{g}} \neq 0$ 半单且忠实作用于 $M$。取 $\overline{\mathfrak{g}}$ 上关于迹型 $\beta_M$ 的 Casimir 元 $c_M \in Z(U(\overline{\mathfrak{g}})) \subseteq Z(U({\mathfrak{g}}))$（命题 13.20）。作为 $U({\mathfrak{g}})$ 的中心元，$c_M$ 经第一变元 $k$ 或第二变元 $M$ 在 $H^p({\mathfrak{g}}, M) \cong \operatorname{Ext}^p_{U({\mathfrak{g}})}(k, M)$ 上诱导同一作用（第 5.3 节）。在平凡模 $k$ 上 $c_M$ 作用为零；在不可约模 $M$ 上，由 Schur 引理 $\operatorname{End}_{\overline{\mathfrak{g}}}(M)$ 为除环，又由命题 13.20 有 $\operatorname{Tr}_M(c_M) = \dim\overline{\mathfrak{g}} \neq 0$，故 $c_M$ 在 $M$ 上作用为可逆算子（$k$ 代数闭时即纯量 $\dim\overline{\mathfrak{g}}/\dim M$）。故 $H^p({\mathfrak{g}}, M) = 0$。

  (2)(3) 由 Weyl 完全可约定理，$M$ 分解为平凡模与非平凡不可约模的直和。结合 (1)，只需证 $H^1({\mathfrak{g}}, k) = H^2({\mathfrak{g}}, k) = 0$。因 $d$ 与 ${\mathfrak{g}}$-作用 $L_x$ 交换，$C^\bullet({\mathfrak{g}}, k)$ 按 Weyl 定理分解为同型子复形直和 $C^\bullet({\mathfrak{g}}, k)^{\mathfrak{g}} \oplus \bigoplus_{\tau \neq k} C^\bullet({\mathfrak{g}}, k)_\tau$。对任一非平凡不可约类型 $\tau$，取 ${\mathfrak{g}}/\operatorname{ker}\rho_\tau$ 的迹型 Casimir $c_\tau = \sum_a u_a v_a$，则 $L_{c_\tau} = \sum_a L_{u_a}L_{v_a} = d h + h d$（$h = \sum_a \iota_{u_a}L_{v_a}$）在复形上零伦，同时由上述论证在 $C^\bullet({\mathfrak{g}}, k)_\tau$ 上作用为可逆算子，故 $H^\bullet(C^\bullet({\mathfrak{g}}, k)_\tau) = 0$。于是 $H^p({\mathfrak{g}}, k) \cong H^p(C^\bullet({\mathfrak{g}}, k)^{\mathfrak{g}})$。
  当 $p = 1$ 时，$C^1({\mathfrak{g}}, k)^{\mathfrak{g}} = ({\mathfrak{g}}/[{\mathfrak{g}}, {\mathfrak{g}}])^* = 0$（定理 13.16(3)），故 $H^1({\mathfrak{g}}, k) = 0$。当 $p = 2$ 时，设 $f \in C^2({\mathfrak{g}}, k)^{\mathfrak{g}}$，则由 $L_x f = 0$ 与交错性得 $f([x, y], z) = -f(y, [x, z]) = f([x, z], y)$，同时 $L_y f = 0$ 给出 $f([x, y], z) = -f([y, z], x)$；轮换三次得 $f([x, y], z) = f([x, z], y) = -f([z, x], y) = -f([z, y], x) = f([y, z], x) = -f([x, y], z)$，在特征 $0$ 下迫使 $f([x, y], z) = 0$。由 $[{\mathfrak{g}}, {\mathfrak{g}}] = {\mathfrak{g}}$ 得 $f = 0$，即 $C^2({\mathfrak{g}}, k)^{\mathfrak{g}} = 0$，故 $H^2({\mathfrak{g}}, k) = 0$。 $\blacksquare$

注意 $p = 3$ 时 $H^3({\mathfrak{g}}, k)$ 对非零半单李代数不为零：Cartan 三形式 $\omega(x, y, z) \coloneqq K([x, y], z) \in C^3({\mathfrak{g}}, k)^{\mathfrak{g}}$ 满足 $d\omega = 0$ 且非零（对应紧单李群的 $H^3(K, {\mathbb{R}}) \neq 0$，例如 $H^3(\mathrm{SU}(2), {\mathbb{R}}) = H^3(S^3, {\mathbb{R}}) \cong {\mathbb{R}}$）。Whitehead 第一与第二引理分别给出 Weyl 完全可约定理与 Levi 分解的完整上同调解释。

## 13.3 根系与 Dynkin 图分类

本节 ${\mathfrak{g}}$ 为复半单李代数，$K$ 为其 Killing 型。

### 13.3.1 Cartan 子代数、${\mathfrak{sl}}_2$-三元组与根空间分解

> [!NOTE] 定义 13.25（环面子代数与 Cartan 子代数）
> 由半单元（$\operatorname{ad} x$ 可对角化的 $x$）组成的子代数称为**环面子代数**（toral subalgebra）；极大环面子代数称为 **Cartan 子代数**（Cartan subalgebra）。

若 ${\mathfrak{g}}\neq0$，它含非零半单元：否则由定理 13.22 每个 $\operatorname{ad} x$ 幂零，由 Engel 定理 ${\mathfrak{g}}$ 幂零，与半单矛盾。环面子代数 ${\mathfrak{h}}$ 必交换：若 $x\in{\mathfrak{h}}$ 使 $\operatorname{ad}_{\mathfrak{h}} x\neq0$，因 $\operatorname{ad}_{\mathfrak{h}} x$ 可对角化，有 $y\in{\mathfrak{h}}$ 使 $[x,y]=cy$，$c\neq0$；则 $(\operatorname{ad} y)x=-cy\neq0$ 而 $(\operatorname{ad} y)^2x=0$，与 $\operatorname{ad} y$ 可对角化矛盾。对一般李代数，Cartan 子代数定义为自正规化的幂零子代数；对复半单李代数两种定义一致，且任意两个 Cartan 子代数在 $\operatorname{Aut}({\mathfrak{g}})$ 下共轭（Chevalley 共轭定理，证明从略），因而下述根系与 ${\mathfrak{h}}$ 的选取无关。

> [!IMPORTANT] 定理 13.26（根空间分解）
> 设 ${\mathfrak{h}}$ 为 Cartan 子代数。对 $\alpha\in{\mathfrak{h}}^*$ 令 ${\mathfrak{g}}_\alpha=\{x\mid[t,x]=\alpha(t)x,\ \forall t\in{\mathfrak{h}}\}$，$\Phi=\{\alpha\neq0\mid{\mathfrak{g}}_\alpha\neq0\}$（其元素称为**根**，root）。则 (1) ${\mathfrak{g}}={\mathfrak{g}}_0\oplus\bigoplus_{\alpha\in\Phi}{\mathfrak{g}}_\alpha$；(2) $[{\mathfrak{g}}_\alpha,{\mathfrak{g}}_\beta]\subseteq{\mathfrak{g}}_{\alpha+\beta}$；(3) 当 $\alpha+\beta\neq0$ 时 $K({\mathfrak{g}}_\alpha,{\mathfrak{g}}_\beta)=0$，$K$ 在 ${\mathfrak{g}}_0$ 上非退化，并给出 ${\mathfrak{g}}_\alpha$ 与 ${\mathfrak{g}}_{-\alpha}$ 的非退化配对；(4) ${\mathfrak{g}}_0={\mathfrak{h}}$，特别地 $K|_{\mathfrak{h}}$ 非退化。

**证明.** (1) $\operatorname{ad}{\mathfrak{h}}$ 是交换的可对角化算子族，可同时对角化。(2) 由 Jacobi 恒等式。(3) 对 $x\in{\mathfrak{g}}_\alpha$、$y\in{\mathfrak{g}}_\beta$、$t\in{\mathfrak{h}}$，$\alpha(t)K(x,y)=K([t,x],y)=-\beta(t)K(x,y)$；其余由 $K$ 非退化。(4) 记 $\mathfrak{c}={\mathfrak{g}}_0=\{x\mid[x,{\mathfrak{h}}]=0\}\supseteq{\mathfrak{h}}$。(a) 若 $x\in\mathfrak{c}$，由定理 13.22 有 $x_s,x_n\in\mathfrak{c}$。(b) $\mathfrak{c}$ 中的半单元属于 ${\mathfrak{h}}$：若 $x\in\mathfrak{c}$ 半单，则 ${\mathfrak{h}}+{\mathbb{C}} x$ 由互相交换的半单元张成，是环面子代数，由极大性 $x\in{\mathfrak{h}}$。(c) 于是对 $x\in\mathfrak{c}$，$\operatorname{ad}_{\mathfrak{c}}x=\operatorname{ad}_{\mathfrak{c}}x_n$ 幂零，由 Engel 定理 $\mathfrak{c}$ 幂零。(d) 对 $\operatorname{ad}\colon\mathfrak{c}\to{\mathfrak{gl}}({\mathfrak{g}})$ 用 Lie 定理，$\operatorname{ad}[\mathfrak{c},\mathfrak{c}]$ 严格上三角，故 $K([\mathfrak{c},\mathfrak{c}],\mathfrak{c})=0$，由 (3) 得 $[\mathfrak{c},\mathfrak{c}]=0$。(e) 若 $x\in\mathfrak{c}$ 使 $\operatorname{ad} x$ 幂零，则对 $y\in\mathfrak{c}$，$\operatorname{ad} x\,\operatorname{ad} y$ 是两个交换算子之积且其一幂零，故 $K(x,y)=0$，由 (3) 得 $x=0$。综合 (a)(b)(e)，$\mathfrak{c}$ 中每个 $x$ 满足 $x_n=0$，$x=x_s\in{\mathfrak{h}}$。 $\blacksquare$

由 $K|_{\mathfrak{h}}$ 非退化，对 $\alpha\in{\mathfrak{h}}^*$ 有唯一 $t_\alpha\in{\mathfrak{h}}$ 使 $K(t_\alpha,t)=\alpha(t)$；令 $(\alpha,\beta)=K(t_\alpha,t_\beta)$。为研究根，需要 ${\mathfrak{sl}}_2$ 表示的以下事实（完整分类见第 14.2 节）。

> [!IMPORTANT] 引理 13.27（${\mathfrak{sl}}_2$ 的有限维表示）
> 设 $V$ 是 ${\mathfrak{sl}}_2$ 的有限维表示。(1) $h$ 在 $V$ 上可对角化，特征值为整数；记 $V_m$ 为 $m$-特征空间，则 $eV_m\subseteq V_{m+2}$，$fV_m\subseteq V_{m-2}$。(2) 不可约表示 $V(n)$ 有基 $v_0,\dots,v_n$ 使 $hv_j=(n-2j)v_j$，$fv_j=(j+1)v_{j+1}$，$ev_j=(n-j+1)v_{j-1}$（$v_{-1}=v_{n+1}=0$），其权 $n,n-2,\dots,-n$ 无间断且各重数为 $1$；$e\colon V(n)_m\to V(n)_{m+2}$ 在 $m<n$ 时单射。$V(n)$ 可实现为 ${\mathbb{C}}[x,y]$ 的 $n$ 次齐次分量。(3) $V$ 的不可约直和项中，最高权为偶数的个数是 $\dim V_0$，为奇数的个数是 $\dim V_1$。

**证明.** 由 Weyl 定理只需考虑不可约 $V$。由 $[h,e]=2e$ 得 $he=e(h+2)$，故 $e$ 把 $h$ 的 $\lambda$-特征向量映为 $(\lambda+2)$-特征向量或零。取 $h$ 的特征值 $\lambda$ 使 $\lambda+2$ 不是特征值，取特征向量 $v_0$，则 $ev_0=0$。令 $v_j=f^jv_0/j!$。归纳计算得 $hv_j=(\lambda-2j)v_j$，$fv_j=(j+1)v_{j+1}$，以及
  
$$
ev_j=\tfrac1j(hv_{j-1}+fev_{j-1})=\tfrac1j\bigl((\lambda-2j+2)+(j-1)(\lambda-j+2)\bigr)v_{j-1}=(\lambda-j+1)v_{j-1}.
$$

  非零的 $v_j$ 属于不同特征值，线性无关；取最小的 $n$ 使 $v_{n+1}=0$，则 $0=ev_{n+1}=(\lambda-n)v_n$，故 $\lambda=n$。$\mathrm{span}(v_0,\dots,v_n)$ 稳定，等于 $V$。这给出 (1)(2)；在 ${\mathbb{C}}[x,y]_n$ 中取 $v_j=\binom nj x^{n-j}y^j$ 即为实现。(3) 每个 $V(n)$ 恰在 $n$ 为偶数时贡献 $\dim V_0$ 一维，在 $n$ 为奇数时贡献 $\dim V_1$ 一维。 $\blacksquare$

> [!IMPORTANT] 定理 13.28（根的基本性质）
> (1) $\Phi$ 张成 ${\mathfrak{h}}^*$，且 $\alpha\in\Phi\Rightarrow-\alpha\in\Phi$；对 $x\in{\mathfrak{g}}_\alpha$、$y\in{\mathfrak{g}}_{-\alpha}$ 有 $[x,y]=K(x,y)t_\alpha$。(2) $(\alpha,\alpha)\neq0$；令 $h_\alpha=2t_\alpha/(\alpha,\alpha)$，对任意 $0\neq e_\alpha\in{\mathfrak{g}}_\alpha$ 存在 $f_\alpha\in{\mathfrak{g}}_{-\alpha}$ 使 $(e_\alpha,h_\alpha,f_\alpha)$ 满足 (13.1)，称为 **${\mathfrak{sl}}_2$-三元组**（$\mathfrak{sl}_2$-triple），张成子代数 $\mathfrak{s}_\alpha\cong{\mathfrak{sl}}_2$。(3) $\dim{\mathfrak{g}}_\alpha=1$，且 $c\alpha\in\Phi$（$c\in{\mathbb{C}}$）当且仅当 $c=\pm1$。(4) 对 $\alpha,\beta\in\Phi$，$\beta(h_\alpha)=2(\beta,\alpha)/(\alpha,\alpha)\in{\mathbb{Z}}$，且 $\beta-\beta(h_\alpha)\alpha\in\Phi$。(5) 若 $\beta\neq\pm\alpha$，则 $\{k\in{\mathbb{Z}}\mid\beta+k\alpha\in\Phi\}$ 是区间 $[-r,q]$，$r-q=\beta(h_\alpha)$；若 $\alpha+\beta\in\Phi$，则 $[{\mathfrak{g}}_\alpha,{\mathfrak{g}}_\beta]={\mathfrak{g}}_{\alpha+\beta}$。(6) $(\alpha,\beta)\in{\mathbb{Q}}$；$\Phi$ 的实张成 $E$ 满足 $\dim_{\mathbb{R}} E=\dim_{\mathbb{C}}{\mathfrak{h}}$，且 $(\cdot,\cdot)$ 在 $E$ 上正定。

**证明.** (1) 若 $t\in{\mathfrak{h}}$ 被一切根零化，则 $\operatorname{ad} t=0$，$t\in\mathfrak{z}({\mathfrak{g}})=0$。若 $-\alpha\notin\Phi$，则 $K({\mathfrak{g}}_\alpha,{\mathfrak{g}})=0$，矛盾。$[x,y]\in{\mathfrak{g}}_0={\mathfrak{h}}$，且对 $t\in{\mathfrak{h}}$，$K(t,[x,y])=K([t,x],y)=\alpha(t)K(x,y)=K(t,K(x,y)t_\alpha)$。

  (2) 若 $(\alpha,\alpha)=\alpha(t_\alpha)=0$，取 $x\in{\mathfrak{g}}_\alpha$、$y\in{\mathfrak{g}}_{-\alpha}$ 使 $K(x,y)=1$，则 $[x,y]=t_\alpha$，$[t_\alpha,x]=[t_\alpha,y]=0$，$\mathrm{span}(x,y,t_\alpha)$ 可解。由 Lie 定理，$\operatorname{ad} t_\alpha=[\operatorname{ad} x,\operatorname{ad} y]$ 在某基下严格上三角，幂零；但 $t_\alpha\in{\mathfrak{h}}$ 半单，故 $\operatorname{ad} t_\alpha=0$，$t_\alpha=0$，矛盾。取 $f_\alpha$ 使 $K(e_\alpha,f_\alpha)=2/(\alpha,\alpha)$，则 $[e_\alpha,f_\alpha]=h_\alpha$，而 $\alpha(h_\alpha)=2$ 给出其余两式。

  (3) 令 $M={\mathfrak{h}}\oplus\bigoplus_{c\neq0,\,c\alpha\in\Phi}{\mathfrak{g}}_{c\alpha}$，它是 $\mathfrak{s}_\alpha$-子模，$h_\alpha$ 在 ${\mathfrak{g}}_{c\alpha}$ 上作用为 $2c$，在 ${\mathfrak{h}}$ 上为零；由引理 13.27，$2c\in{\mathbb{Z}}$。$\operatorname{ker}\alpha\subseteq{\mathfrak{h}}$ 被 $\mathfrak{s}_\alpha$ 零化，于是 $\operatorname{ker}\alpha\oplus\mathfrak{s}_\alpha$ 是子模，它已含零权空间 $M_0={\mathfrak{h}}$。由 Weyl 定理写 $M=(\operatorname{ker}\alpha\oplus\mathfrak{s}_\alpha)\oplus M'$，则 $M'_0=0$，故 $M'$ 无偶最高权的直和项，$M'_2=M'_4=0$。因此 ${\mathfrak{g}}_\alpha=M_2={\mathbb{C}} e_\alpha$，${\mathfrak{g}}_{2\alpha}=M_4=0$。同理 $\alpha/2$ 不是根（否则 $\alpha=2\cdot\frac\alpha2$ 不是根），$M'_1={\mathfrak{g}}_{\alpha/2}=0$，$M'$ 也无奇最高权的直和项，$M'=0$。

  (4)(5) $\beta=\pm\alpha$ 时显然。设 $\beta\neq\pm\alpha$，由 (3) 诸 $\beta+k\alpha$ 均不为 $0$ 或 $\pm\alpha$，$N=\bigoplus_{k\in{\mathbb{Z}}}{\mathfrak{g}}_{\beta+k\alpha}$ 是 $\mathfrak{s}_\alpha$-子模，$h_\alpha$ 在 ${\mathfrak{g}}_{\beta+k\alpha}$ 上作用为 $\beta(h_\alpha)+2k$，故 $\beta(h_\alpha)\in{\mathbb{Z}}$。$N$ 的各权空间至多一维且权的奇偶性相同，由引理 13.27(3)，$N$ 不可约，权构成无间断的链 $\beta(h_\alpha)+2q,\dots,\beta(h_\alpha)-2r$，且关于 $0$ 对称，即 $\beta(h_\alpha)=r-q$。于是 $s_\alpha\beta\coloneqq\beta-\beta(h_\alpha)\alpha=\beta+(q-r)\alpha$ 在链中。$\operatorname{ad} e_\alpha$ 在非最高权上单射，故 $\alpha+\beta\in\Phi$ 时 $[{\mathfrak{g}}_\alpha,{\mathfrak{g}}_\beta]={\mathfrak{g}}_{\alpha+\beta}$。

  (6) 取根 $\alpha_1,\dots,\alpha_l$ 构成 ${\mathfrak{h}}^*$ 的基。对 $\beta=\sum c_i\alpha_i\in\Phi$，方程组 $2(\beta,\alpha_j)/(\alpha_j,\alpha_j)=\sum_ic_i\,2(\alpha_i,\alpha_j)/(\alpha_j,\alpha_j)$ 的系数为整数且矩阵可逆，故 $c_i\in{\mathbb{Q}}$；于是 $\Phi$ 的实张成 $E$ 以 $\alpha_1,\dots,\alpha_l$ 为基，$\dim_{\mathbb{R}} E=l$。又 $(\beta,\beta)=\operatorname{Tr}\bigl((\operatorname{ad} t_\beta)^2\bigr)=\sum_{\gamma\in\Phi}(\gamma,\beta)^2$，两边除以 $(\beta,\beta)^2$ 得 $1/(\beta,\beta)=\sum_\gamma\bigl((\gamma,\beta)/(\beta,\beta)\bigr)^2\in{\mathbb{Q}}$，于是 $(\gamma,\beta)\in{\mathbb{Q}}$。对 $\lambda$ 属于 $\Phi$ 的实张成 $E$，$(\lambda,\lambda)=\sum_\gamma(\gamma,\lambda)^2\ge0$，等号成立时 $\lambda$ 与一切根正交，从而 $\lambda=0$。 $\blacksquare$

#### 例 13.29（经典李代数的根系）

  ${\mathfrak{g}}={\mathfrak{sl}}_n$，${\mathfrak{h}}$ 为迹零对角矩阵：它由半单元组成，且其中特征值互异的元素的中心化子就是对角矩阵，故 ${\mathfrak{h}}$ 极大。由 $[t,E_{ij}]=(t_i-t_j)E_{ij}$，$\Phi=\{\varepsilon_i-\varepsilon_j\mid i\neq j\}$，共 $n(n-1)$ 个根；$\alpha=\varepsilon_i-\varepsilon_j$ 的三元组为 $(E_{ij},E_{ii}-E_{jj},E_{ji})$。由 $K=2n\operatorname{tr}(xy)$，$(\cdot,\cdot)$ 与标准内积成比例。类似地，对 ${\mathfrak{so}}_{2n},{\mathfrak{sp}}_{2n}$ 分别取 $J=\left(\begin{smallmatrix}0&I_n\\I_n&0\end{smallmatrix}\right)$ 与 $J=\left(\begin{smallmatrix}0&I_n\\-I_n&0\end{smallmatrix}\right)$，对 ${\mathfrak{so}}_{2n+1}$ 在前者之外再添一个对角元 $1$，则 $\mathrm{diag}(t_1,\dots,t_n,-t_1,\dots,-t_n)$（${\mathfrak{so}}_{2n+1}$ 时末尾再添 $0$）构成 Cartan 子代数。${\mathfrak{so}}_{2n+1},{\mathfrak{sp}}_{2n},{\mathfrak{so}}_{2n}$ 的根集分别为 $\{\pm\varepsilon_i\pm\varepsilon_j\ (i<j),\ \pm\varepsilon_i\}$、$\{\pm\varepsilon_i\pm\varepsilon_j\ (i<j),\ \pm2\varepsilon_i\}$、$\{\pm\varepsilon_i\pm\varepsilon_j\ (i<j)\}$，即 $B_n,C_n,D_n$ 型；维数校验 $\dim{\mathfrak{g}}=n+|\Phi|$：$n+2n^2=n(2n+1)$，$n+2n(n-1)=n(2n-1)$。

### 13.3.2 抽象根系、Weyl 群与 Cartan 矩阵

> [!NOTE] 定义 13.30（根系与 Weyl 群）
> 设 $E$ 为有限维实内积空间，对 $\alpha\neq0$ 记 $\alpha^\vee=2\alpha/(\alpha,\alpha)$，$\langle\lambda,\alpha^\vee\rangle=(\lambda,\alpha^\vee)$，$s_\alpha(\lambda)=\lambda-\langle\lambda,\alpha^\vee\rangle\alpha$（关于 $\alpha^\perp$ 的反射）。有限子集 $\Phi\subseteq E$ 称为（约化）**根系**（root system），若：(R1) $0\notin\Phi$ 且 $\Phi$ 张成 $E$；(R2) ${\mathbb{R}}\alpha\cap\Phi=\{\pm\alpha\}$；(R3) $s_\alpha(\Phi)=\Phi$；(R4) $\langle\beta,\alpha^\vee\rangle\in{\mathbb{Z}}$。$\dim E$ 称为秩。由 $s_\alpha$ 生成的群 $W\subseteq\mathrm{O}(E)$ 称为 **Weyl 群**（Weyl group）；它忠实地置换有限集 $\Phi$，故有限。

由定理 13.28，复半单李代数的根集 $\Phi\subseteq E$ 是根系，且 $\langle\beta,\alpha^\vee\rangle=\beta(h_\alpha)$，余根对应 $h_\alpha$。例如 ${\mathfrak{sl}}_n$ 的 Weyl 群由对换 $s_{\varepsilon_i-\varepsilon_j}=(i\,j)$ 生成，即 $S_n$。

> [!IMPORTANT] 命题 13.31（两根的相对位置）
> 设 $\alpha,\beta\in\Phi$，$\beta\neq\pm\alpha$，夹角为 $\theta$。则 $\langle\alpha,\beta^\vee\rangle\langle\beta,\alpha^\vee\rangle=4\cos^2\theta\in\{0,1,2,3\}$；当乘积为 $1,2,3$ 时，长度平方之比为 $1,2,3$，夹角为 $\pi/3,\pi/4,\pi/6$（内积为正）或 $2\pi/3,3\pi/4,5\pi/6$（内积为负）。若 $(\alpha,\beta)>0$ 则 $\alpha-\beta\in\Phi$；若 $(\alpha,\beta)<0$ 则 $\alpha+\beta\in\Phi$。

**证明.** 乘积等于 $4(\alpha,\beta)^2/((\alpha,\alpha)(\beta,\beta))=4\cos^2\theta$，是 $[0,4)$ 中的整数（$=4$ 意味着平行）。乘积为零时两根正交。乘积非零时，两因子同号且至少一个为 $\pm1$，比值 $\langle\alpha,\beta^\vee\rangle/\langle\beta,\alpha^\vee\rangle=(\alpha,\alpha)/(\beta,\beta)$ 给出长度比。若 $(\alpha,\beta)>0$，不妨 $\langle\alpha,\beta^\vee\rangle=1$，则 $s_\beta\alpha=\alpha-\beta\in\Phi$；另一情形 $s_\alpha\beta=\beta-\alpha\in\Phi$。以 $-\beta$ 代 $\beta$ 得后一断言。 $\blacksquare$

> [!IMPORTANT] 引理 13.32（根串）
> 设 $\alpha,\beta\in\Phi$，$\beta\neq\pm\alpha$。则 $\{k\in{\mathbb{Z}}\mid\beta+k\alpha\in\Phi\}$ 是区间 $[-r,q]$，且 $r-q=\langle\beta,\alpha^\vee\rangle$。

**证明.** 若链中断，存在 $p<s$ 使 $\beta+p\alpha,\beta+s\alpha\in\Phi$ 而 $\beta+(p+1)\alpha,\beta+(s-1)\alpha\notin\Phi$。由命题 13.31，$(\alpha,\beta+p\alpha)\ge0$，$(\alpha,\beta+s\alpha)\le0$，相减得 $(s-p)(\alpha,\alpha)\le0$，矛盾。$s_\alpha$ 把链反向：$s_\alpha(\beta+q\alpha)=\beta-(\langle\beta,\alpha^\vee\rangle+q)\alpha$ 是链的另一端 $\beta-r\alpha$。 $\blacksquare$

> [!IMPORTANT] 定理 13.33（单根）
> 取 $t\in E$ 使 $(t,\alpha)\neq0$ 对一切根成立，令 $\Phi^+=\{\alpha\mid(t,\alpha)>0\}$（**正根**，positive root），$\Delta$ 为不能写成两个正根之和的正根（**单根**，simple root）。则：(1) $\Phi^+$ 中每个根是 $\Delta$ 的非负整系数组合，$\Phi=\Phi^+\sqcup(-\Phi^+)$；(2) 不同单根内积 $\le0$；(3) $\Delta$ 是 $E$ 的基，记 $\Delta=\{\alpha_1,\dots,\alpha_r\}$；(4) 单反射 $s_i=s_{\alpha_i}$ 置换 $\Phi^+\setminus\{\alpha_i\}$；(5) 每个非单的正根 $\gamma$ 有某个 $j$ 使 $\gamma-\alpha_j\in\Phi^+$；(6) $W$ 由 $s_1,\dots,s_r$ 生成，且 $\Phi=W\Delta$。

**证明.** (1) 对 $(t,\alpha)$ 归纳：非单的正根 $\alpha=\beta+\gamma$，$\beta,\gamma\in\Phi^+$ 的 $(t,\cdot)$ 值更小。(2) 若 $(\alpha,\beta)>0$，则 $\alpha-\beta\in\Phi$，它为正则 $\alpha=\beta+(\alpha-\beta)$ 非单，为负则 $\beta$ 非单。(3) 由 (1) 张成 $E$。若有非平凡关系，写成 $\sum_{i\in I}c_i\alpha_i=\sum_{j\in J}c_j\alpha_j\eqqcolon v$，$I\cap J=\emptyset$，一切 $c_i,c_j>0$，不妨 $I\neq\emptyset$。由 (2)，$(v,v)=\sum_{i\in I,\,j\in J}c_ic_j(\alpha_i,\alpha_j)\le0$，故 $v=0$；但 $(t,v)=\sum_{i\in I}c_i(t,\alpha_i)>0$，矛盾。(4) $\beta\in\Phi^+\setminus\{\alpha_i\}$ 在某个 $j\neq i$ 处系数为正（由 (R2)），$s_i\beta=\beta-\langle\beta,\alpha_i^\vee\rangle\alpha_i$ 保持该系数，故仍为正且 $\neq\alpha_i$。(5) $0<(\gamma,\gamma)=\sum_jk_j(\gamma,\alpha_j)$ 给出某个 $(\gamma,\alpha_j)>0$，故 $\gamma-\alpha_j\in\Phi$，其在另一单根处系数为正，故为正根。(6) 令 $W'=\langle s_1,\dots,s_r\rangle$。对正根 $\gamma\notin\Delta$ 按高度 $\sum k_j$ 归纳：取 (5) 中的 $j$，$\langle\gamma,\alpha_j^\vee\rangle>0$，$s_j\gamma$ 是更低的正根，故 $\gamma\in W'\Delta$；又 $-\alpha_i=s_i\alpha_i$，于是 $\Phi=W'\Delta$。对 $\beta=w\alpha_i$（$w\in W'$），$s_\beta=ws_iw^{-1}\in W'$，故 $W=W'$。 $\blacksquare$

> [!NOTE] 定义 13.34（Cartan 矩阵与 Dynkin 图）
> 根系 $\Phi$ 关于单根 $\Delta=\{\alpha_1,\dots,\alpha_r\}$ 的 **Cartan 矩阵**（Cartan matrix）为 $A=(a_{ij})$，$a_{ij}=\langle\alpha_i,\alpha_j^\vee\rangle=2(\alpha_i,\alpha_j)/(\alpha_j,\alpha_j)$。于是 $a_{ii}=2$，$i\neq j$ 时 $a_{ij}\in\{0,-1,-2,-3\}$、$a_{ij}=0\Leftrightarrow a_{ji}=0$，且 $(a_{ij}(\alpha_j,\alpha_j))$ 对称正定。**Dynkin 图**（Dynkin diagram）以 $1,\dots,r$ 为顶点，$i,j$ 之间连 $a_{ij}a_{ji}$ 条边，两根不等长时在边上加箭头指向短根。

Cartan 矩阵在同时重排行列的意义下与 $\Delta$ 的选取无关（不同正根系由 $W$ 共轭，见定理 13.40(4)），并且决定根系：若 $\Phi,\Phi'$ 有相同的 Cartan 矩阵，则 $\alpha_i\mapsto\alpha_i'$ 延拓的线性同构满足 $s_i(\alpha_j)=\alpha_j-a_{ji}\alpha_i\mapsto s_i'(\alpha_j')$，于是把 $W$ 映到 $W'$，把 $\Phi=W\Delta$ 映到 $\Phi'$。$\Phi$ 不可约（不能分成两个互相正交的非空子集）当且仅当 Dynkin 图连通。

#### 例 13.35（秩 $2$ 根系与二次整数环）

  在 ${\mathbb{C}}\cong{\mathbb{R}}^2$ 上取内积 $(z,w)=\operatorname{Re}(z\bar w)$。$A_2$：$\Delta=\{1,\omega\}$，$\Phi^+=\{1,\omega,1+\omega\}$，$\Phi={\mathbb{Z}}[\omega]^\times$，$A=\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)$。$B_2$：$\alpha_1=1-i$（长），$\alpha_2=i$（短），$\Phi^+=\{i,\,1-i,\,1,\,1+i\}$，$(\alpha_1,\alpha_2)=-1$，$A=\left(\begin{smallmatrix}2&-2\\-1&2\end{smallmatrix}\right)$。$G_2$：$\alpha_1=1$（短），$\alpha_2=\omega-1$（长，$|\alpha_2|^2=3$），$(\alpha_1,\alpha_2)=-\tfrac32$，$A=\left(\begin{smallmatrix}2&-1\\-3&2\end{smallmatrix}\right)$；短正根为 $\alpha_1=1$、$\alpha_1+\alpha_2=\omega$、$2\alpha_1+\alpha_2=1+\omega$，长正根为 $\alpha_2=\omega-1$、$3\alpha_1+\alpha_2=\omega+2$、$3\alpha_1+2\alpha_2=2\omega+1=\sqrt{-3}$。它们的 Weyl 群依次是 $6,8,12$ 阶二面体群。

### 13.3.3 Dynkin 图的分类与 Serre 定理

> [!IMPORTANT] 定理 13.36（Dynkin 图分类）
> 不可约根系的 Dynkin 图恰为下表所列：$A_n\ (n\ge1)$、$B_n\ (n\ge2)$、$C_n\ (n\ge3)$、$D_n\ (n\ge4)$、$E_6,E_7,E_8,F_4,G_2$，彼此不同构，且每一个都由某个根系实现。

| 型 | Dynkin 图 | $\|\Phi^+\|$ | $\dim{\mathfrak{g}}$ | $\|W\|$ |
| --- | --- | --- | --- | --- |
| $A_n$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(1,0) (2,0)–(3,0); \draw[densely dotted] (1,0)–(2,0); \foreach \i in {0,...,3} \fill (\i,0) circle (0.9pt);} | $\frac{n(n+1)}2$ | $n(n+2)$ | $(n+1)!$ |
| $B_n$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(1,0) (2,0)–(3,0); \draw[densely dotted] (1,0)–(2,0); \draw[double distance=1.3pt] (3,0)–(4,0); \draw (3.38,0.24)–(3.62,0)–(3.38,-0.24); \foreach \i in {0,...,4} \fill (\i,0) circle (0.9pt);} | $n^2$ | $n(2n+1)$ | $2^nn!$ |
| $C_n$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(1,0) (2,0)–(3,0); \draw[densely dotted] (1,0)–(2,0); \draw[double distance=1.3pt] (3,0)–(4,0); \draw (3.62,0.24)–(3.38,0)–(3.62,-0.24); \foreach \i in {0,...,4} \fill (\i,0) circle (0.9pt);} | $n^2$ | $n(2n+1)$ | $2^nn!$ |
| $D_n$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(1,0) (2,0)–(3,0) (3,0)–(4,0.7) (3,0)–(4,-0.7); \draw[densely dotted] (1,0)–(2,0); \foreach \p in {(0,0),(1,0),(2,0),(3,0),(4,0.7),(4,-0.7)} \fill \p circle (0.9pt);} | $n(n-1)$ | $n(2n-1)$ | $2^{n-1}n!$ |
| $E_6$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(4,0) (2,0)–(2,0.8); \foreach \p in {(0,0),(1,0),(2,0),(3,0),(4,0),(2,0.8)} \fill \p circle (0.9pt);} | $36$ | $78$ | $51\,840$ |
| $E_7$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(5,0) (2,0)–(2,0.8); \foreach \p in {(0,0),(1,0),(2,0),(3,0),(4,0),(5,0),(2,0.8)} \fill \p circle (0.9pt);} | $63$ | $133$ | $2\,903\,040$ |
| $E_8$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(6,0) (2,0)–(2,0.8); \foreach \p in {(0,0),(1,0),(2,0),(3,0),(4,0),(5,0),(6,0),(2,0.8)} \fill \p circle (0.9pt);} | $120$ | $248$ | $696\,729\,600$ |
| $F_4$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(1,0) (2,0)–(3,0); \draw[double distance=1.3pt] (1,0)–(2,0); \draw (1.38,0.24)–(1.62,0)–(1.38,-0.24); \foreach \i in {0,...,3} \fill (\i,0) circle (0.9pt);} | $24$ | $52$ | $1\,152$ |
| $G_2$ | \tikz[baseline=-0.6ex,x=3mm,y=3mm]{\draw (0,0)–(1,0) (0,0.18)–(1,0.18) (0,-0.18)–(1,-0.18); \draw (0.62,0.34)–(0.38,0)–(0.62,-0.34); \foreach \i in {0,1} \fill (\i,0) circle (0.9pt);} | $6$ | $14$ | $12$ |

**证明要点.** 令 $e_i=\alpha_i/|\alpha_i|$，则 $\{e_i\}$ 线性无关，$(e_i,e_j)\le0$，$4(e_i,e_j)^2=a_{ij}a_{ji}\in\{0,1,2,3\}$；满足这三条的单位向量组称为**容许组**（admissible set），其图以 $4(e_i,e_j)^2$ 条边连接 $e_i,e_j$。容许组的子组仍容许。(i) 由 $0<(\sum e_i,\sum e_i)=n+2\sum_{i<j}(e_i,e_j)$ 且相连时 $2(e_i,e_j)\le-1$，$n$ 个向量的容许组中相连的对数 $<n$；而 $k$ 个顶点的圈有 $k$ 对相连，故图中无圈。(ii) 设 $e$ 的邻点为 $\eta_1,\dots,\eta_k$（两两正交），在 $\mathrm{span}(e,\eta_1,\dots,\eta_k)$ 中补单位向量 $\eta_0\perp\eta_i$，则 $1=\sum_{i\ge0}(e,\eta_i)^2$ 且 $(e,\eta_0)\neq0$，故 $\sum_{i\ge1}4(e,\eta_i)^2<4$：每个顶点至多 $3$ 条边，含三重边的连通图只有 $G_2$。(iii) 单边链 $e_1,\dots,e_k$ 可收缩为 $e'=\sum e_i$，$(e',e')=k-(k-1)=1$，所得仍为容许组；由此不能有两个分叉点、两条双边或分叉点与双边并存（收缩后出现 $4$ 条边的顶点）。(iv) 双边链 $u_1-\cdots-u_p=v_q-\cdots-v_1$：令 $\varepsilon=\sum iu_i$、$\eta=\sum jv_j$，则 $(\varepsilon,\varepsilon)=p(p+1)/2$，$(\eta,\eta)=q(q+1)/2$，$(\varepsilon,\eta)^2=p^2q^2/2$，严格 Cauchy–Schwarz 给出 $(p-1)(q-1)<2$，即 $B_n/C_n$ 或 $F_4$。(v) 分叉图的三臂（含中心）长为 $p,q,r$：同法得 $\frac1p+\frac1q+\frac1r>1$，解为 $(2,2,r)$（$D_n$）与 $(2,3,3),(2,3,4),(2,3,5)$（$E_6,E_7,E_8$）。箭头只在 $B_n$ 与 $C_n$ 间产生区别。存在性：$A$–$D$ 由例 13.29 实现；$E_8=D_8\cup\{\tfrac12(\pm1,\dots,\pm1)\text{（偶数个负号）}\}\subseteq{\mathbb{R}}^8$，$E_7,E_6$ 为其子根系；$F_4=B_4\cup\{\tfrac12(\pm1,\pm1,\pm1,\pm1)\}$；$G_2$ 见例 13.35。 $\blacksquare$

另一种组织方式是排除“仿射图”：在单边情形，$\tilde A_n$（$n+1$ 个点的圈）、$\tilde D_n$、$\tilde E_6,\tilde E_7,\tilde E_8$ 的二次型 $q(x)=\sum x_i^2-\sum_{\text{边}}x_ix_j$ 有正的零向量（如 $\tilde D_4$ 中心取 $2$、四个端点取 $1$），因此不能作为 Dynkin 图的子图（习题 13.5）。第 4.2 节 Gabriel 定理用 Tits 二次型的正定性判定 ADE 型箭图，用到的是同一组计算。

> [!IMPORTANT] 定理 13.37（Serre 关系与存在唯一性）
> 设 ${\mathfrak{g}}$ 半单，${\mathfrak{h}},\Delta,A$ 如上，取 $e_i\in{\mathfrak{g}}_{\alpha_i}$、$f_i\in{\mathfrak{g}}_{-\alpha_i}$ 使 $(e_i,h_i,f_i)$ 为 ${\mathfrak{sl}}_2$-三元组，$h_i=h_{\alpha_i}$。则 $e_i,f_i,h_i$ 生成 ${\mathfrak{g}}$，且满足
>
> $$
> \begin{gathered}
> [h_i,h_j]=0,\quad [h_i,e_j]=a_{ji}e_j,\quad [h_i,f_j]=-a_{ji}f_j,\quad [e_i,f_j]=\delta_{ij}h_i,\\
>     (\operatorname{ad} e_i)^{1-a_{ji}}e_j=0,\qquad (\operatorname{ad} f_i)^{1-a_{ji}}f_j=0\quad(i\neq j).
> \end{gathered}
> $$
>
>   反之（Serre 定理），对任一根系的 Cartan 矩阵 $A$，由上述生成元与关系定义的李代数 ${\mathfrak{g}}(A)$ 是有限维半单李代数，以 $\mathrm{span}(h_i)$ 为 Cartan 子代数，根系为 $\Phi$。因此复半单李代数的同构类与根系的同构类、亦即 Dynkin 图一一对应，单李代数对应连通图。

**证明要点.** 前三组关系来自 $\alpha_j(h_i)=\langle\alpha_j,\alpha_i^\vee\rangle=a_{ji}$ 与 $\alpha_i-\alpha_j\notin\Phi$。Serre 关系：$\alpha_j$ 处的 $\alpha_i$-根串有 $r=0$，由引理 13.32，$q=-a_{ji}$，故 $\alpha_j+(1-a_{ji})\alpha_i\notin\Phi$。生成性：对正根按高度归纳并用定理 13.33(5) 与定理 13.28(5)。存在性：先取不含 Serre 关系的李代数 $\tilde{\mathfrak{g}}$，证明其正、负部分是由 $e_i$、$f_i$ 生成的自由李代数（在 $f_i$ 生成的张量代数与 $U({\mathfrak{h}})$ 的张量积上构造 $\tilde{\mathfrak{g}}$ 的表示）；Serre 关系生成的理想只位于正负部分；商 ${\mathfrak{g}}(A)$ 中 $\operatorname{ad} e_i,\operatorname{ad} f_i$ 局部幂零，于是权集在 $W$ 下不变，非零权空间的权只能是根或 $0$，得有限维；连通性给出单性。唯一性：复半单李代数 ${\mathfrak{g}}$ 由上述 $e_i,f_i,h_i$ 生成且满足这些关系，故是 ${\mathfrak{g}}(A)$ 的商；两者维数都等于 $r+|\Phi|$，从而同构。 $\blacksquare$

例如 ${\mathfrak{sl}}_3$ 中 $e_1=E_{12}$、$e_2=E_{23}$、$h_1=E_{11}-E_{22}$、$h_2=E_{22}-E_{33}$：$[e_1,e_2]=E_{13}\neq0$，而 $[e_1,[e_1,e_2]]=[E_{12},E_{13}]=0$，与 $1-a_{21}=2$ 吻合。复半单李代数的紧实形式及相应紧李群（如 $\mathfrak{su}(n)$ 与 $\mathrm{SU}(n)$、${\mathfrak{so}}(n)$ 与 $\mathrm{Spin}(n)$）留待第 14 章与卷五第 15–16 章。

### 13.3.4 Coxeter 群、长度函数与交换条件

> [!NOTE] 定义 13.38（Coxeter 系）
> 设 $S$ 为有限集，$m\colon S\times S\to\{1,2,3,\dots\}\cup\{\infty\}$ 满足 $m(s,s)=1$，$m(s,t)=m(t,s)\ge2$（$s\neq t$）。由群展示（第 2.3 节）$W=\langle S\mid(st)^{m(s,t)}=1,\ m(s,t)<\infty\rangle$ 定义的 $(W,S)$ 称为 **Coxeter 系**（Coxeter system），$W$ 称为 **Coxeter 群**。$W$ 中元素 $w$ 的**长度**（length）$\ell(w)$ 是把 $w$ 写成 $S$ 中元素之积所需的最少个数，达到最少个数的表达式称为**既约表达式**（reduced expression）。

例如 $S_n=W(A_{n-1})$ 有展示 $s_i^2=1$、$(s_is_{i+1})^3=1$、$(s_is_j)^2=1$（$|i-j|\ge2$），$s_i=(i\ i{+}1)$；$m(s,t)=m$ 的秩 $2$ Coxeter 群是 $2m$ 阶二面体群 $I_2(m)$。

> [!IMPORTANT] 命题 13.39（几何表示）
> 在 Coxeter 系中，每个 $s\in S$ 的阶为 $2$，不同的 $s$ 互不相同，$st$ 的阶恰为 $m(s,t)$。

**证明.** 在 $V=\bigoplus_{s\in S}{\mathbb{R}} e_s$ 上定义对称型 $B(e_s,e_t)=-\cos(\pi/m(s,t))$（$m=\infty$ 时取 $-1$），令 $\sigma_s(v)=v-2B(v,e_s)e_s$。则 $\sigma_s^2=1$，$\sigma_s$ 保持 $B$。设 $m=m(s,t)<\infty$，在 $V_{s,t}={\mathbb{R}} e_s\oplus{\mathbb{R}} e_t$ 上 $B(ae_s+be_t,ae_s+be_t)=(a-b\cos\frac\pi m)^2+b^2\sin^2\frac\pi m>0$，故 $V_{s,t}$ 是欧氏平面，$\sigma_s,\sigma_t$ 是关于夹角 $\pi/m$ 的两条直线的反射，乘积是转角 $2\pi/m$ 的旋转；而 $\sigma_s,\sigma_t$ 在 $V_{s,t}$ 的 $B$-正交补上恒等，故 $\sigma_s\sigma_t$ 的阶为 $m$。若 $m=\infty$，在基 $e_s,e_t$ 下 $(\sigma_s\sigma_t)^k e_s=e_s+2k(e_s+e_t)$，阶无限。由展示，$s\mapsto\sigma_s$ 延拓为同态 $W\to\mathrm{GL}(V)$；$\sigma_s\neq1$，且 $s\neq t$ 时 $\sigma_s e_s=-e_s\neq\sigma_te_s$，故 $s\neq1$、$s\neq t$；$st$ 的阶不小于 $\sigma_s\sigma_t$ 的阶，又由关系不超过 $m(s,t)$。 $\blacksquare$

> [!IMPORTANT] 定理 13.40（Weyl 群的长度与交换条件）
> 设 $\Phi$ 为根系，$\Delta$、$s_i$ 如上，$N(w)=\{\alpha\in\Phi^+\mid w\alpha\in-\Phi^+\}$，$n(w)=|N(w)|$。
>
> 1. 若 $w\alpha_i\in\Phi^+$，则 $n(ws_i)=n(w)+1$；若 $w\alpha_i\in-\Phi^+$，则 $n(ws_i)=n(w)-1$。
> 2. （交换条件）若 $w=s_{i_1}\cdots s_{i_k}$ 且 $w\alpha_j\in-\Phi^+$，则存在 $m$ 使 $ws_j=s_{i_1}\cdots\widehat{s_{i_m}}\cdots s_{i_k}$。
> 3. $\ell(w)=n(w)$；特别地 $\ell(ws_j)<\ell(w)$ 当且仅当 $w\alpha_j\in-\Phi^+$。
> 4. $W$ 在正根系（等价地，单根系）集合上单可迁；存在唯一的 $w_0$ 使 $w_0\Phi^+=-\Phi^+$，$\ell(w_0)=|\Phi^+|$ 为最大长度。
> 5. 若 $\langle\lambda,\alpha_i^\vee\rangle\ge0$ 对一切 $i$ 成立，则 $\operatorname{Stab}_W(\lambda)$ 由满足 $\langle\lambda,\alpha_i^\vee\rangle=0$ 的 $s_i$ 生成。

**证明.** (1) 由定理 13.33(4)，$N(ws_i)\setminus\{\alpha_i\}=s_i\bigl(N(w)\setminus\{\alpha_i\}\bigr)$；又 $\alpha_i\in N(ws_i)\Leftrightarrow w\alpha_i\in\Phi^+\Leftrightarrow\alpha_i\notin N(w)$。

  (2) 令 $\beta_m=s_{i_{m+1}}\cdots s_{i_k}\alpha_j$，则 $\beta_k=\alpha_j>0$，$\beta_0=w\alpha_j<0$。取 $m$ 使 $\beta_m>0$ 而 $\beta_{m-1}=s_{i_m}\beta_m<0$；$s_{i_m}$ 只把 $\alpha_{i_m}$ 变负，故 $\beta_m=\alpha_{i_m}$。记 $u=s_{i_{m+1}}\cdots s_{i_k}$，由 $u\alpha_j=\alpha_{i_m}$ 得 $us_ju^{-1}=s_{i_m}$，即 $s_{i_m}us_j=u$，代入得 $ws_j=s_{i_1}\cdots s_{i_{m-1}}u$。

  (3) 由 (1)，$n(w)\le\ell(w)$。设 $w=s_{i_1}\cdots s_{i_k}$ 既约。若 $n(w)<k$，则由 (1) 某步 $w'=s_{i_1}\cdots s_{i_{m-1}}$ 满足 $w'\alpha_{i_m}<0$，由 (2) $w's_{i_m}$ 可写成 $m-2$ 个单反射之积，于是 $w$ 有长为 $k-2$ 的表达式，矛盾。

  (4) 若 $w\Phi^+=\Phi^+$，则 $n(w)=0=\ell(w)$，$w=1$。可迁性：对另一正根系 $\Psi^+$ 按 $|\Psi^+\cap-\Phi^+|$ 归纳，若它非零，则有 $\alpha_i\in\Delta$ 使 $-\alpha_i\in\Psi^+$（否则 $\Delta\subseteq\Psi^+$，从而 $\Phi^+\subseteq\Psi^+$），用 $s_i$ 作用使该数减一。取 $\Psi^+=-\Phi^+$ 得 $w_0$，$\ell(w_0)=n(w_0)=|\Phi^+|$，而 $n(w)\le|\Phi^+|$。

  (5) 设 $w\lambda=\lambda$，$w\neq1$。取既约表达式的末字母 $s_j$，则 $\ell(ws_j)<\ell(w)$，由 (3) $w\alpha_j<0$。于是 $0\le(\lambda,\alpha_j)=(w\lambda,w\alpha_j)=(\lambda,w\alpha_j)\le0$，$s_j\lambda=\lambda$，$ws_j\in\operatorname{Stab}_W(\lambda)$ 长度更小，归纳即得。 $\blacksquare$

> [!IMPORTANT] 定理 13.41（一般 Coxeter 群与有限 Coxeter 群）
> (1) 对任意 Coxeter 系，$W\to\mathrm{GL}(V)$ 是单射，且交换条件成立：若 $\ell(ws)<\ell(w)$，$w=s_1\cdots s_k$，则存在 $i$ 使 $ws=s_1\cdots\widehat{s_i}\cdots s_k$。(2) 反之，设群 $W$ 由对合元集 $S$ 生成，且存在同态 $\varepsilon\colon W\to\{\pm1\}$ 将每个 $s\in S$ 送到 $-1$。若交换条件成立，则 $(W,S)$ 是 Coxeter 系，$m(s,t)$ 为 $st$ 的阶。(3) 特别地，根系的 Weyl 群关于单反射是 Coxeter 系，$m_{ij}=2,3,4,6$ 分别对应 $a_{ij}a_{ji}=0,1,2,3$。(4) $W$ 有限当且仅当 $B$ 正定；不可约有限 Coxeter 群恰为 $A_n,B_n,D_n,E_6,E_7,E_8,F_4,H_3,H_4,I_2(m)$（$m\ge5$；$G_2$ 的 Weyl 群即 $I_2(6)$），其中 $|H_3|=120$，$|H_4|=14\,400$，$|I_2(m)|=2m$。

**证明要点.** (1) 在 $V$ 中令 $\Phi_W=\{we_s\}$，对长度归纳证明每个 $we_s$ 的坐标全非负或全非正，且 $\ell(ws)>\ell(w)$ 当且仅当 $we_s$ 为正（归纳中化归到秩 $2$ 子群 $\langle s,t\rangle$ 的二面体计算），然后逐字重复定理 13.40 的论证。(2) 因 $\varepsilon(w)=(-1)^{\ell(w)}$，右乘一个生成元必使长度增减 $1$。由交换条件可证任意两个既约表达式可经辫关系 $sts\cdots=tst\cdots$（各 $m(s,t)$ 个因子）互相转化，从而 $W$ 中的一切关系由 $s^2=1$ 与辫关系推出。(3) 由 (2) 与定理 13.40(2)，夹角 $\pi-\pi/m_{ij}$ 由命题 13.31 读出。(4) $W$ 有限时可平均出 $W$-不变的正定内积，与 $B$ 比较得正定；反之 $B$ 正定时 $W$ 落在紧群 $\mathrm{O}(V,B)$ 中，再用几何表示的基本区域论证 $W$ 离散，从而有限。分类与定理 13.36 的容许组论证相同，只是边权取 $4\cos^2(\pi/m)$，允许 $m=5$。 $\blacksquare$

> [!WARNING] Coxeter 图、Dynkin 图与晶体学限制
> (1) Coxeter 图丢失长短根信息：$B_n$ 与 $C_n$ 的 Weyl 群都是 $2^nn!$ 阶带号置换群，但 $n\ge3$ 时 ${\mathfrak{so}}_{2n+1}\not\cong{\mathfrak{sp}}_{2n}$；区分它们的不变量是 Cartan 矩阵本身，$A(C_n)=A(B_n)^{\mathsf T}$，二者互为对偶根系 $\{\alpha^\vee\}$。小秩时出现例外同构 $D_2=A_1\times A_1$、$D_3=A_3$、$B_2=C_2$，即 ${\mathfrak{so}}_4\cong{\mathfrak{sl}}_2\oplus{\mathfrak{sl}}_2$、${\mathfrak{so}}_6\cong{\mathfrak{sl}}_4$、${\mathfrak{so}}_5\cong{\mathfrak{sp}}_4$，这解释了分类表中的下标范围。(2) $H_3,H_4,I_2(5)$ 是有限反射群却不是 Weyl 群：Weyl 群保持根格 ${\mathbb{Z}}\Phi$，其中 $s_is_j$ 在 $\alpha_i,\alpha_j$ 张成的平面上是转角 $2\pi/m$ 的旋转、在正交补上恒等，其迹 $(r-2)+2\cos(2\pi/m)$ 必为整数，迫使 $m\in\{2,3,4,6\}$；$4\cos^2(\pi/5)=(3+\sqrt5)/2\notin{\mathbb{Z}}$，障碍是二次无理数 $\sqrt5$。(3) 极大交换子代数不必是 Cartan 子代数：${\mathfrak{sl}}_2$ 中 ${\mathbb{C}} e$ 是极大交换的，但 $\operatorname{ad} e$ 幂零，${\mathbb{C}} e$ 不是环面子代数。

### 13.3.5 实半单李代数：Cartan 分解与 Iwasawa 分解

实数域上的半单李代数不再仅由其复化的 Dynkin 图决定：同一个复半单李代数 ${\mathfrak{g}}_{\mathbb{C}}$ 可以拥有多个不同构的**实形式**（real form），即满足 ${\mathfrak{g}}_0 \otimes_{\mathbb{R}} {\mathbb{C}} \cong {\mathfrak{g}}_{\mathbb{C}}$ 的实李代数 ${\mathfrak{g}}_0$（例如 ${\mathfrak{sl}}_n({\mathbb{C}})$ 有紧实形式 $\mathfrak{su}(n)$、分裂实形式 ${\mathfrak{sl}}_n({\mathbb{R}})$ 以及 $\mathfrak{su}(p, q)$ 等）。由 Weyl 定理，每个复半单李代数都存在同构意义下唯一的**紧实形式**（compact real form）$\mathfrak{u}$，其 Killing 型负定。研究一般实半单李代数的两把结构钥匙是 Cartan 分解与 Iwasawa 分解。

> [!NOTE] 定义 13.42（Cartan 对合与 Cartan 分解）
> 设 ${\mathfrak{g}}$ 为实半单李代数，$B$ 为其 Killing 型。${\mathfrak{g}}$ 的对合自同构 $\theta$（即 $\theta^2 = \mathrm{id}$）称为 **Cartan 对合**（Cartan involution），若对称双线性型 $B_\theta(x, y) \coloneqq -B(x, \theta y)$ 在 ${\mathfrak{g}}$ 上正定。将 ${\mathfrak{g}}$ 按 $\theta$ 的 $+1$ 与 $-1$ 特征空间分解为
>
> $$
> \begin{aligned}
>       {\mathfrak{g}} &= \mathfrak{k} \oplus \mathfrak{p}, \\
>       [\mathfrak{k}, \mathfrak{k}] \subseteq \mathfrak{k}, &\quad [\mathfrak{k}, \mathfrak{p}] \subseteq \mathfrak{p}, \quad [\mathfrak{p}, \mathfrak{p}] \subseteq \mathfrak{k},
>     \end{aligned}
> $$
>
>   称为 ${\mathfrak{g}}$ 的 **Cartan 分解**（Cartan decomposition）。

每个实半单李代数都存在 Cartan 对合，且任意两个 Cartan 对合在内自同构群下共轭（证明从略，利用复化 ${\mathfrak{g}}_{\mathbb{C}}$ 上紧实形式对应的共轭对合）。在 Cartan 分解中，$B|_{\mathfrak{k}}$ 负定、$B|_{\mathfrak{p}}$ 正定，且 $\mathfrak{u} = \mathfrak{k} \oplus i\mathfrak{p}$ 恰是 ${\mathfrak{g}}_{\mathbb{C}}$ 的紧实形式；若 $G$ 为以 ${\mathfrak{g}}$ 为李代数、中心有限的连通实半单李群，则对应 $\mathfrak{k}$ 的连通子群 $K$ 是 $G$ 的极大紧子群，且映射 $K \times \mathfrak{p} \to G$，$(k, X) \mapsto k\exp X$ 是全局微分同胚（极分解的推广）。

进一步取 $\mathfrak{p}$ 中的极大交换子空间 $\mathfrak{a} \subseteq \mathfrak{p}$。对任意 $H \in \mathfrak{a}$，由 $\theta H = -H$ 与 $B$ 的不变性得 $B_\theta(\operatorname{ad} H(x), y) = B_\theta(x, \operatorname{ad} H(y))$，即 $\operatorname{ad} \mathfrak{a}$ 是关于正定内积 $B_\theta$ 对称的交换算子族，从而可在 ${\mathfrak{g}}$ 上同时实对角化：${\mathfrak{g}} = {\mathfrak{g}}_0 \oplus \bigoplus_{\lambda \in \Sigma} {\mathfrak{g}}_\lambda$（$\Sigma \subset \mathfrak{a}^* \setminus \{0\}$ 为**限制根系**，restricted root system）。选定正限制根集 $\Sigma^+$，令 $\mathfrak{n} \coloneqq \bigoplus_{\lambda \in \Sigma^+} {\mathfrak{g}}_\lambda$（幂零子代数）。

> [!IMPORTANT] 定理 13.43（Iwasawa 分解）
> 在以上记号下：
>
> 1. （李代数层）${\mathfrak{g}} = \mathfrak{k} \oplus \mathfrak{a} \oplus \mathfrak{n}$ 为向量空间直和，且 $\mathfrak{a} \oplus \mathfrak{n}$ 是可解子代数。
> 2. （李群层）设 $G$ 为以 ${\mathfrak{g}}$ 为李代数的连通实半单李群，$K, A, N$ 分别为对应 $\mathfrak{k}, \mathfrak{a}, \mathfrak{n}$ 的连通解析子群，则乘法映射
>
> $$
> K \times A \times N \xrightarrow{\ \sim\ } G, \qquad (k, a, n) \mapsto kan
> $$
>
>     是全局微分同胚。

**(1) 的证明.** 对任意 $x \in {\mathfrak{g}}_{-\lambda}$（$\lambda \in \Sigma^+$），有 $\theta x \in {\mathfrak{g}}_\lambda \subseteq \mathfrak{n}$，故 $x = (x + \theta x) - \theta x \in \mathfrak{k} + \mathfrak{n}$。又 ${\mathfrak{g}}_0 = ({\mathfrak{g}}_0 \cap \mathfrak{k}) \oplus ({\mathfrak{g}}_0 \cap \mathfrak{p})$，而由 $\mathfrak{a}$ 在 $\mathfrak{p}$ 中的极大性有 ${\mathfrak{g}}_0 \cap \mathfrak{p} = \mathfrak{a}$，故 ${\mathfrak{g}}_0 \subseteq \mathfrak{k} + \mathfrak{a}$，从而 ${\mathfrak{g}} = \mathfrak{k} + \mathfrak{a} + \mathfrak{n}$。设 $k + a + n = 0$（$k \in \mathfrak{k}, a \in \mathfrak{a}, n \in \mathfrak{n}$）。作用 $\theta$ 得 $k - a + \theta n = 0$，相减得 $2a + (n - \theta n) = 0$。由于 $\mathfrak{a} \subseteq {\mathfrak{g}}_0$、$n \in \bigoplus_{\lambda > 0} {\mathfrak{g}}_\lambda$、$\theta n \in \bigoplus_{\lambda > 0} {\mathfrak{g}}_{-\lambda}$ 位于不同 $\operatorname{ad}\mathfrak{a}$-权空间，三者各自为零，即 $a = n = 0$，从而 $k = 0$。故直和成立。群层微分同胚的证明从略（利用 $A \times N$ 的单连通可解性与 $G/K$ 上的轨道论证）。 $\blacksquare$

#### 例 13.44（${\mathfrak{sl}}_n({\mathbb{R}})$ 与 $\mathrm{SL}_n({\mathbb{R}})$ 的分解）

  在 ${\mathfrak{g}} = {\mathfrak{sl}}_n({\mathbb{R}})$ 上取 Cartan 对合 $\theta(X) = -X^{\mathsf T}$，则 $\mathfrak{k} = {\mathfrak{so}}(n)$（反对称阵），$\mathfrak{p}$ 为迹零对称阵；取 $\mathfrak{a}$ 为迹零实对角阵，$\mathfrak{n}$ 为严格上三角阵。相应的群分解 $\mathrm{SL}_n({\mathbb{R}}) = \mathrm{SO}(n) \cdot A \cdot N$ 正是线性代数中对可逆矩阵列向量作 Gram–Schmidt 正交化得到的 $QR$ 分解（将上三角阵拆为正对角阵与单位上三角阵之积）。特别地，当 $n = 2$ 时，$K = \mathrm{SO}(2)$，$G/K \cong \mathbb{H} = \{\tau \in {\mathbb{C}} : \operatorname{Im}\tau > 0\}$ 为上半平面；这一分解是第 14.3 节 $\mathrm{SL}_2({\mathbb{R}})$ 表示与卷六第 3.2 节模形式分析的共同基础。

### 13.3.6 Kac–Moody 代数、仿射李代数与 Virasoro 代数

回顾第 13.3.3 小节，Dynkin 图分类中通过正定性排除了半正定二次型对应的仿射图 $\tilde A_n, \tilde D_n, \tilde E_{6,7,8}$。若保留 Serre 展示而放弃正定性，便自然进入无限维李代数的核心领域。

> [!NOTE] 定义 13.45（广义 Cartan 矩阵与 Kac–Moody 代数）
> 整数矩阵 $A = (a_{ij})_{n \times n}$ 称为**广义 Cartan 矩阵**（generalized Cartan matrix），若对一切 $i, j$ 满足 $a_{ii} = 2$，$i \neq j$ 时 $a_{ij} \le 0$，且 $a_{ij} = 0 \Leftrightarrow a_{ji} = 0$。取维数为 $2n - \operatorname{rank} A$ 的复向量空间 ${\mathfrak{h}}$ 连同线性无关集 $\{\alpha_1, \dots, \alpha_n\} \subset {\mathfrak{h}}^*$ 与 $\{h_1, \dots, h_n\} \subset {\mathfrak{h}}$ 使 $\alpha_j(h_i) = a_{ji}$，由 ${\mathfrak{h}}$ 与生成元 $e_i, f_i$（$1 \le i \le n$）按定理 13.37 的关系 $[h, h'] = 0$、$[h, e_j] = \alpha_j(h)e_j$、$[h, f_j] = -\alpha_j(h)f_j$、$[e_i, f_j] = \delta_{ij}h_i$ 以及 Serre 关系 $(\operatorname{ad} e_i)^{1-a_{ji}}e_j = (\operatorname{ad} f_i)^{1-a_{ji}}f_j = 0$（$i \neq j$）定义的李代数 ${\mathfrak{g}}(A)$ 称为 **Kac–Moody 代数**（Kac–Moody algebra）。

不可分解对称化广义 Cartan 矩阵按特征值符号恰分三类：有限型（即定理 13.36 中的有限维单李代数）、**仿射型**（affine type，所有真主子式为正而 $\det A = 0$）与不定型。仿射型 Kac–Moody 代数具有极为具体的中心扩张实现：

#### 例 13.46（未扭仿射李代数）

  设 ${\mathfrak{g}}$ 为复有限维单李代数，$(\cdot, \cdot)$ 为规范化不变对称双线性型（使最高根 $\theta$ 满足 $(\theta, \theta) = 2$）。考虑**环路代数**（loop algebra）$L{\mathfrak{g}} \coloneqq {\mathfrak{g}} \otimes_{\mathbb{C}} {\mathbb{C}}[t, t^{-1}]$（括号为 $[x \otimes f, y \otimes g] = [x, y] \otimes fg$）。其上 $2$-上闭链 $\omega(x \otimes f, y \otimes g) \coloneqq (x, y)\operatorname{Res}_{t=0}(f'\,g\,dt)$ 给出 $H^2(L{\mathfrak{g}}, {\mathbb{C}})$ 的生成元，相应的中心扩张再配以次数导子 $d = t\frac{d}{dt}$ 得到**未扭仿射李代数**（untwisted affine Lie algebra）
  
$$
\widehat{{\mathfrak{g}}} \coloneqq \bigl({\mathfrak{g}} \otimes_{\mathbb{C}} {\mathbb{C}}[t, t^{-1}]\bigr) \oplus {\mathbb{C}} K \oplus {\mathbb{C}} d,
$$

  括号由 $[K, \widehat{{\mathfrak{g}}}] = 0$、$[d, x \otimes t^m] = m\,(x \otimes t^m)$ 及
  
$$
[x \otimes t^m, y \otimes t^n] = [x, y] \otimes t^{m+n} + m\,\delta_{m+n,0}\,(x, y)\,K
$$

  给出。$\widehat{{\mathfrak{g}}}$ 的 Cartan 子代数为 $\widehat{{\mathfrak{h}}} = {\mathfrak{h}} \oplus {\mathbb{C}} K \oplus {\mathbb{C}} d$，根系由实根 $\{\alpha + n\delta : \alpha \in \Phi, n \in {\mathbb{Z}}\}$ 与重数为 $\operatorname{rank}{\mathfrak{g}}$ 的虚根 $\{n\delta : n \in {\mathbb{Z}} \setminus \{0\}\}$ 组成（$\delta(d) = 1, \delta({\mathfrak{h}} \oplus {\mathbb{C}} K) = 0$），增补单根 $\alpha_0 = \delta - \theta$ 后恰对应仿射 Dynkin 图 $\tilde X_r$（如 $\widehat{{\mathfrak{sl}}}_2$ 对应 $\tilde A_1$，广义 Cartan 矩阵为 $\left(\begin{smallmatrix}2 & -2 \\ -2 & 2\end{smallmatrix}\right)$）。仿射 Weyl 群为 $W_{\mathrm{aff}} = W \ltimes Q^\vee$，Weyl–Kac 分母公式给出 Dedekind $\eta$ 函数的乘积展开与 Macdonald 恒等式（衔接卷六第 3.2 节模形式）。

与环路代数密切伴生的是圆周微分同胚的无穷小对称代数。复环面 ${\mathbb{C}}^\times$ 上的多项式向量场构成 **Witt 代数** $\mathfrak{w} \coloneqq \operatorname{Der}({\mathbb{C}}[t, t^{-1}]) = \bigoplus_{n \in {\mathbb{Z}}} {\mathbb{C}} L_n$，其中 $L_n = -t^{n+1}\frac{d}{dt}$，满足 $[L_m, L_n] = (m - n)L_{m+n}$。可以计算 $H^2(\mathfrak{w}, {\mathbb{C}}) \cong {\mathbb{C}}$，其唯一的非平凡中心扩张即 **Virasoro 代数**（Virasoro algebra）：

$$
\mathrm{Vir} \coloneqq \bigoplus_{n \in {\mathbb{Z}}} {\mathbb{C}} L_n \oplus {\mathbb{C}} c, \qquad [c, L_n] = 0,
$$

$$
[L_m, L_n] = (m - n)L_{m+n} + \frac{m^3 - m}{12}\,\delta_{m+n,0}\,c.
$$

在 $\widehat{{\mathfrak{g}}}$ 的非临界水平（中心元 $K$ 作用为纯量 $k \neq -h^\vee$，$h^\vee$ 为对偶 Coxeter 数）最高权表示上，**Sugawara 构造**由正规序二次表达式自然构造出 $\mathrm{Vir}$ 的作用，其中心荷（$c$ 的特征值）为 $c = k\dim{\mathfrak{g}}/(k + h^\vee)$；这一联系构成了二维共形场论与顶点算子代数的代数支柱。

## 13.4 符号计算：由 Cartan 矩阵生成根系与 Weyl 群

### 13.4.1 根串算法与 SymPy 实现

对正根 $\beta=\sum_jk_j\alpha_j$，$\langle\beta,\alpha_i^\vee\rangle=\sum_jk_ja_{ji}$ 只依赖 Cartan 矩阵。按高度逐层生成：已知高度 $\le h$ 的全部正根后，对每个高度 $h$ 的 $\beta$ 与满足 $\alpha_i\ne\beta$ 的 $i$，数出 $r=\max\{k\mid\beta-k\alpha_i\in\Phi\}$，由引理 13.32 得 $q=r-\langle\beta,\alpha_i^\vee\rangle$，当 $q>0$ 时 $\beta+\alpha_i\in\Phi^+$；定理 13.33(5) 保证每个高度 $h+1$ 的正根都这样得到。对 Weyl 群，用**基本权**（fundamental weight）$\omega_j$（$\langle\omega_j,\alpha_i^\vee\rangle=\delta_{ij}$）作坐标：$\lambda=\sum c_j\omega_j$ 时 $c_j=\langle\lambda,\alpha_j^\vee\rangle$，而 $\alpha_i=\sum_ja_{ij}\omega_j$，故 $s_i$ 把 $c$ 变为 $c-c_i\cdot(a_{i1},\dots,a_{ir})$。由定理 13.40(5)，$\omega_r$ 的稳定子群由 $s_1,\dots,s_{r-1}$ 生成，它是删去第 $r$ 个顶点后的 Dynkin 图的 Weyl 群，于是 $|W|=|W\omega_r|\cdot|W(\Gamma\setminus\{r\})|$；而 $\sum_j\omega_j$ 的稳定子群平凡，其轨道长即 $|W|$，可作独立核对。

——

#### Python / SymPy：由 Cartan 矩阵生成正根并计算 Weyl 群阶

脚本采用本章约定 $a_{ij}=\langle\alpha_i,\alpha_j^\vee\rangle$ 与通行的顶点编号（$B_2$ 中 $\alpha_1$ 长，$G_2$ 中 $\alpha_1$ 短，$D_4$ 中心为 $2$，$E_8$ 为链 $1$–$3$–$4$–$5$–$6$–$7$–$8$ 并在 $4$ 处接 $2$），输出行列式、正根数、最高根系数、Weyl 群阶，并对秩不超过 $4$ 的情形用正则权轨道核对。

```python
from math import prod
from sympy import Matrix, eye

def cartan(t):
    # 约定 a(i,j) 为 alpha i 与 alpha j 之余根的配对
    if t == "A2": return Matrix([[2, -1], [-1, 2]])
    if t == "B2": return Matrix([[2, -2], [-1, 2]])
    if t == "G2": return Matrix([[2, -1], [-3, 2]])
    edges = {"D4": [(1, 2), (2, 3), (2, 4)],
             "E8": [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4)]}[t]
    n = max(max(e) for e in edges)
    A = 2 * eye(n)
    for i, j in edges:
        A[i - 1, j - 1] = A[j - 1, i - 1] = -1
    return A

def positive_roots(A):
    r = A.shape[0]
    unit = lambda i: tuple(int(i == j) for j in range(r))
    roots = {unit(i) for i in range(r)}
    layer = sorted(roots)
    while layer:                       # 按高度逐层生成
        nxt = []
        for b in layer:
            for i in range(r):
                p = sum(b[j] * A[j, i] for j in range(r))
                down, c = 0, list(b)   # 向下延伸的根串长度
                while True:
                    c[i] -= 1
                    if tuple(c) not in roots: break
                    down += 1
                if down - p > 0:       # 向上还能延伸
                    new = tuple(b[j] + (j == i) for j in range(r))
                    if new not in roots:
                        roots.add(new); nxt.append(new)
        layer = nxt
    return roots

def orbit(A, lam):                     # 基本权坐标下的 Weyl 轨道
    r, seen, todo = A.shape[0], {lam}, [lam]
    while todo:
        c = todo.pop()
        for i in range(r):
            d = tuple(c[j] - c[i] * A[i, j] for j in range(r))
            if d not in seen:
                seen.add(d); todo.append(d)
    return seen

def orbit_chain(A):                    # 轨道与抛物稳定子群的递推
    sizes = []
    while A.shape[0] > 0:
        r = A.shape[0]
        w = tuple(int(j == r - 1) for j in range(r))
        sizes.append(len(orbit(A, w)))
        A = A[:r - 1, :r - 1]          # 删去最后一个顶点
    return sizes

for t in ["A2", "B2", "G2", "D4", "E8"]:
    A = cartan(t)
    R = positive_roots(A)
    top = max(R, key=sum)
    rho = tuple([1] * A.shape[0])
    rho_orb = len(orbit(A, rho)) if A.shape[0] <= 4 else "-"
    chain = orbit_chain(A)
    print(t, "det", A.det(), "|Phi+|", len(R), "highest", top,
          "|W|", prod(chain), "|W.rho|", rho_orb)
print("E8 chain", orbit_chain(cartan("E8")))
```

  **运行结果**：五种类型依次输出行列式 $3,2,1,4,1$，正根数 $3,4,6,12,120$，Weyl 群阶 $6,8,12,192,696729600$；秩不超过 $4$ 时正则权轨道长 $6,8,12,192$ 与递推结果一致。最高根的系数为 $A_2$：$(1,1)$，$B_2$：$(1,2)$（即长根 $\varepsilon_1+\varepsilon_2$），$G_2$：$(3,2)$，$D_4$：$(1,2,1,1)$，$E_8$：$(2,3,4,6,5,4,3,2)$，高度 $29$，与关系式 $|\Phi|=r\,h$（$h=\mathrm{ht}(\theta)+1$ 为 Coxeter 数，此处不证）给出的 $8\times30=240$ 一致。最后一行打印 E8 chain [240, 56, 27, 16, 10, 3, 2, 2]：$240$ 是 $E_8$ 的根数（$\omega_8$ 即最高根），$56,27,16$ 依次是 $E_7,E_6,D_5$ 的极小（minuscule）表示的维数，乘积即 $696\,729\,600$。由 $\alpha_i=\sum_ja_{ij}\omega_j$，行列式等于权格 $P=\bigoplus_j{\mathbb{Z}}\omega_j$ 对根格 $Q=\bigoplus_i{\mathbb{Z}}\alpha_i$ 的指数；$E_8$ 的根格行列式为 $1$，是偶幺模格。

——

### 13.4.2 ${\mathfrak{sl}}_2$ 括号关系的 Lean 4 陈述

——

#### Lean 4：在核心语言中验证 ${\mathfrak{sl}}_2$ 的结构常数

为不依赖库的具体接口名，下面在 Lean 4 核心语言中自定义 $2\times2$ 整数矩阵、乘法与换位子，并以三条定理陈述 (13.1)。各定理的两边都是不含变量的闭项，证明思路是让 `decide` 借助派生的可判定相等性对两边逐分量求值比较。

```lean
-- 2 x 2 整数矩阵的最小结构
structure M2 where
  a : Int
  b : Int
  c : Int
  d : Int
deriving DecidableEq, Repr

def M2.mul (x y : M2) : M2 :=
  { a := x.a * y.a + x.b * y.c, b := x.a * y.b + x.b * y.d,
    c := x.c * y.a + x.d * y.c, d := x.c * y.b + x.d * y.d }

def M2.sub (x y : M2) : M2 :=
  { a := x.a - y.a, b := x.b - y.b, c := x.c - y.c, d := x.d - y.d }

def M2.smul (k : Int) (x : M2) : M2 :=
  { a := k * x.a, b := k * x.b, c := k * x.c, d := k * x.d }

-- 换位子括号 [x, y] = xy - yx
def br (x y : M2) : M2 := M2.sub (M2.mul x y) (M2.mul y x)

def sl2E : M2 := { a := 0, b := 1, c := 0, d := 0 }
def sl2F : M2 := { a := 0, b := 0, c := 1, d := 0 }
def sl2H : M2 := { a := 1, b := 0, c := 0, d := -1 }

theorem sl2_he : br sl2H sl2E = M2.smul 2 sl2E := by decide
theorem sl2_hf : br sl2H sl2F = M2.smul (-2) sl2F := by decide
theorem sl2_ef : br sl2E sl2F = sl2H := by decide
```

  这些定理陈述的是 ${\mathfrak{sl}}_2$ 在标准基下的全部结构常数；由双线性与反对称性，它们决定 ${\mathfrak{sl}}_2$ 的括号。若改用库中的矩阵类型，同样的陈述可写成矩阵等式，再以逐项计算完成；代数结构在类型类层级中的组织方式见第 18 章。

——

> [!NOTE] 分类不变量账本与跨章贯通
> - **完全不变量**：复半单李代数在同构下由根系完全分类，根系由 Cartan 矩阵（同时重排行列）或 Dynkin 图完全分类；单李代数对应连通图 $A_n,B_n,C_n,D_n,E_{6,7,8},F_4,G_2$。有限维表示完全可约（Weyl），不可约表示由支配整权分类（第 14.3 节）。有限 Coxeter 群由正定 Coxeter 图分类，Weyl 群恰为其中 $m_{ij}\in\{2,3,4,6\}$ 者。
> - **可解部分、上同调与推广**：一般李代数由 Levi 分解约化为根基、Levi 子代数及其作用；Chevalley–Eilenberg 上同调与 Whitehead 第一、第二引理（$H^1 = H^2 = 0$）统一刻画 Weyl 完全可约性与 Levi 分裂，而 $H^2$ 的非零类导出仿射 Kac–Moody 代数 $\widehat{\mathfrak{g}}$ 与 Virasoro 代数的中心扩张；实半单李代数则由 Cartan 分解 ${\mathfrak{g}} = \mathfrak{k} \oplus \mathfrak{p}$ 与 Iwasawa 分解 $G = KAN$ 掌控。
> - **ADE 的再现**：单边 Dynkin 图 $A_n,D_n,E_6,E_7,E_8$ 同时分类有限表示型箭图（第 4.2 节 Gabriel 定理，不可分解表示对应正根），其判据是同一个二次型的正定性。
> - **长度函数的去向**：$\ell(w)$ 给出 $\mathrm{GL}_n$ 的 Bruhat 分解计数 $|\mathrm{GL}_n({\mathbb{F}}_q)|=|B|\sum_{w\in S_n}q^{\ell(w)}$（第 15.1 节）；Coxeter 展示的二次形变给出 Hecke 代数，Serre 关系的 $q$-形变给出量子群 $U_q({\mathfrak{g}})$（第 15.3 节）。
> - **几何与物理接口**：Casimir 元在 $U({\mathfrak{g}})$ 中居中心（第 14.2 节），紧李群 $\mathrm{SU}(n)$、$\mathrm{Spin}(n)$ 作为规范群与旋量结构出现于卷五第 15–16 章；$B_n,D_n$ 的旋量表示来自 Clifford 代数（第 1.3 节）。

## 本章习题

1. **13.1** **[基础]**
    (a) 验证例 13.12 中 ${\mathfrak{sl}}_2$ 的 Killing 型 $K(x,y)=4\operatorname{tr}(xy)$，并由定理 13.15 推出 ${\mathfrak{sl}}_2$ 半单。(b) 证明 ${\mathfrak{sl}}_2$ 是单李代数：对非零理想中的元素 $x=ae+bh+cf$ 反复作用 $\operatorname{ad} e,\operatorname{ad} f$。(c) 写出 $(e,h,f)$ 关于 $K$ 的对偶基，并证明 Casimir 算子 $\tfrac14(\operatorname{ad} e\,\operatorname{ad} f+\operatorname{ad} f\,\operatorname{ad} e)+\tfrac18(\operatorname{ad} h)^2$ 在伴随表示上等于恒等映射。
2. **13.2** **[基础]**
    (a) 计算 ${\mathfrak{b}}_2$ 与 ${\mathfrak{n}}_3$ 的导出列与下中心列，验证 ${\mathfrak{b}}_2$ 可解不幂零、${\mathfrak{n}}_3$ 幂零。(b) 求 ${\mathfrak{b}}_2$ 的 Killing 型，验证它在 $[{\mathfrak{b}}_2,{\mathfrak{b}}_2]\times{\mathfrak{b}}_2$ 上为零（推论 13.14）且退化。(c) 对 ${\mathfrak{n}}_3$ 在 ${\mathbb{C}}^3$ 上的标准表示与伴随表示，分别求出定理 13.5(1) 所断言的公共零化向量，并说明后者为何给出 $\mathfrak{z}({\mathfrak{n}}_3)\neq0$。
3. **13.3** **[进阶]**
    设 $E={\mathbb{R}}^n$（$n\ge2$），$\Phi=\{\pm\varepsilon_i\pm\varepsilon_j\ (i<j)\}\cup\{\pm\varepsilon_i\}$。(a) 验证 $\Phi$ 满足 (R1)–(R4)。(b) 取 $t=(n,n-1,\dots,1)$，求 $\Phi^+$ 与 $\Delta$，证明 $|\Phi^+|=n^2$，并按本章约定写出 Cartan 矩阵。(c) 证明 $W$ 是全体带号置换矩阵组成的群，阶为 $2^nn!$。(d) 证明对偶根系 $\Phi^\vee=\{\alpha^\vee\}$ 是 $C_n$ 型，且其 Cartan 矩阵是 (b) 中矩阵的转置。
4. **13.4** **[进阶]**
    在 $S_n=W(A_{n-1})$ 中取 $s_i=(i\ i{+}1)$。(a) 利用定理 13.40(3) 证明 $\ell(w)$ 等于逆序数 $\#\{i<j\mid w(i)>w(j)\}$。(b) 求最长元 $w_0$ 及 $\ell(w_0)$。(c) 证明 $\sum_{w\in S_n}q^{\ell(w)}=\prod_{i=1}^{n}(1+q+\cdots+q^{i-1})$（提示：按 $w^{-1}(n)$ 的位置分解）。(d) 对 $w=s_1s_2s_1\in S_3$ 与 $j=2$ 直接验证交换条件。
5. **13.5** **[挑战]**
    （单边图的 ADE 判定）设 $\Gamma$ 是有限连通单图，顶点 $1,\dots,n$，令 $q_\Gamma(x)=\sum_ix_i^2-\sum_{\{i,j\}\text{ 为边}}x_ix_j$。(a) 对 $\tilde A_n$（$n\ge2$，$n+1$ 个顶点的圈）、$\tilde D_4$（四个端点的星形）、$\tilde D_n$（$n\ge5$，$n-3$ 个顶点的链两端各接两个端点）、$\tilde E_6=T_{3,3,3}$、$\tilde E_7=T_{2,4,4}$、$\tilde E_8=T_{2,3,6}$ 各给出正整数向量 $\delta$ 使 $q_\Gamma(\delta)=0$（$T_{p,q,r}$ 表示中心加上长为 $p-1,q-1,r-1$ 的三条臂）。(b) 证明：若 $\Gamma$ 含上述某图作为子图（不要求是诱导子图），则 $q_\Gamma$ 不正定。(c) 由此证明 $q_\Gamma$ 正定的连通单图只能是 $A_n,D_n,E_6,E_7,E_8$，并利用第 13.3.3 小节的根系实现说明它们确实正定。
6. **13.6** **[编程]**
    推广第 13.4.1 小节的脚本：(a) 按本章约定写出 $F_4,E_6,E_7$ 的 Cartan 矩阵，生成正根并验证 $|\Phi^+|=24,36,63$；(b) 求最高根 $\theta$ 与 Coxeter 数 $h=\mathrm{ht}(\theta)+1$，验证 $|\Phi|=rh$；(c) 用轨道递推计算 $|W|$ 并与 $1152$、$51840$、$2903040$ 比对，打印各自的轨道长序列；(d) 由 Cartan 矩阵构造 Coxeter 矩阵 $m_{ij}$，对 $G_2$ 与 $F_4$ 打印之。
