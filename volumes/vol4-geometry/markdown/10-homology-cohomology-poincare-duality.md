# 第 10 章 同调、上同调环与 Poincaré 对偶

> [!TIP] 从非阿贝尔回路迈向高维空洞、乘法环与流形对偶
> 基本群虽能刻画一维回路的非交换结构，但无法探测二维及以上的高维空洞：球面 $S^2, S^3$ 与复射影平面 ${\mathbb{CP}}^2$ 均单连通，基本群全为零。同调理论以可交换的链复形换取各维空洞的系统可算性：$H_k(S^n)$ 在 $k=n$ 处精准捕获 $n$ 维空腔，$H_1({\mathbb{RP}}^2;{\mathbb{Z}})\cong{\mathbb{Z}}/2$ 保留了不可定向扭转，而 $H_2(T^2;{\mathbb{Z}})\cong{\mathbb{Z}}$ 辨认出二维闭壳。对偶地，上同调不仅与同调经万有系数定理紧密耦合，还天然携带杯积乘法，将分次群升级为分次交换环——借此可区分具有完全相同同调群的 ${\mathbb{CP}}^2$ 与 $S^2\vee S^4$，以及 $T^2$ 与 $S^1\vee S^1\vee S^2$。当空间是闭定向 $n$ 维流形时，Poincaré 对偶通过与基本类 $[M]$ 作帽积，将 $k$ 维上同调与 $(n-k)$ 维同调刚性锁定；推广到向量丛则化为 Thom 同构与 Euler 类，成为示性类与指标理论的拓扑枢纽。

## 10.1 CW 复形、奇异与胞腔同调、切除公理与 Lefschetz 不动点

> [!NOTE] 定义 10.1（CW 复形与奇异同调）
> 1. **CW 复形** $X$ 由离散 $0$-骨架 $X^0$ 出发逐维构造：对每个 $n\ge 1$，将一族闭 $n$-圆盘 $D^n_\alpha$ 沿贴附映射 $\varphi_\alpha:\partial D^n_\alpha\to X^{n-1}$ 粘合到 $X^{n-1}$ 上得 $n$-骨架 $X^n=X^{n-1}\cup_{\{\varphi_\alpha\}}\bigsqcup_\alpha D^n_\alpha$；令 $X=\bigcup_{n\ge 0} X^n$ 并赋予弱拓扑（子集 $A\subseteq X$ 闭当且仅当每个 $A\cap X^n$ 在 $X^n$ 中闭）。开圆盘像 $e^n_\alpha$ 称为 $n$-胞腔。
> 2. 记标准 $n$-单纯形 $\Delta^n=\{(t_0,\dots,t_n)\in{\mathbb{R}}^{n+1}_{\ge 0}:\sum t_i=1\}$，顶点记为 $v_0,\dots,v_n$。空间 $X$ 中的**奇异 $n$-单纯形**指连续映射 $\sigma:\Delta^n\to X$。令 $C_n(X)$ 为全体奇异 $n$-单纯形生成的自由阿贝尔群，边缘算子 $\partial_n:C_n(X)\to C_{n-1}(X)$ 定义为
>
> $$
> \partial_n\sigma=\sum_{i=0}^{n}(-1)^i\,\sigma\big|_{[v_0,\dots,\hat v_i,\dots,v_n]}.
> $$
>
>   直接验证 $\partial_{n-1}\circ\partial_n=0$（每对删去两顶点 $v_i,v_j$ 的 $(n-2)$-面以相反符号出现两次）。调用卷一·第 10 章同调代数，称 $(C_*(X),\partial)$ 为**奇异链复形**，其同调群
>
> $$
> H_n(X)=\operatorname{ker}\partial_n/\operatorname{im}\partial_{n+1}
> $$
>
>   称为 $X$ 的第 $n$ 个**奇异同调群**。对任意阿贝尔群 $G$，令 $C_n(X;G)=C_n(X)\otimes_{\mathbb{Z}} G$ 定义系数在 $G$ 中的同调群 $H_n(X;G)$；通过增广 $\varepsilon:C_0(X)\to{\mathbb{Z}}$（$\sum n_i\sigma_i\mapsto\sum n_i$）定义**约化同调群** $\tilde H_n(X)$（对非空空间 $X$，仅在 $n=0$ 时与普通同调不同，满足 $H_0(X)\cong\tilde H_0(X)\oplus{\mathbb{Z}}$）。

连续映射 $f:X\to Y$ 诱导链映射 $f_\#:C_n(X)\to C_n(Y)$（$\sigma\mapsto f\circ\sigma$），进而诱导同态 $f_*:H_n(X)\to H_n(Y)$，使 $H_n:{\mathbf{Top}}\to{\mathbf{Ab}}$ 成为协变函子。对子空间对 $(X,A)$，商链复形 $C_n(X,A)=C_n(X)/C_n(A)$ 的同调记作相对同调群 $H_n(X,A)$。短正合链复形列 $0\to C_*(A)\to C_*(X)\to C_*(X,A)\to 0$ 经蛇引理（卷一·第 10 章）诱导出**空间对长正合列**：

$$
\cdots\to H_n(A)\xrightarrow{i_*} H_n(X)\xrightarrow{j_*} H_n(X,A)\xrightarrow{\partial_*} H_{n-1}(A)\to\cdots.
$$

> [!IMPORTANT] 定理 10.2（同伦不变性、切除定理与 Mayer–Vietoris 序列）
> 1. **同伦不变性**：若 $f\simeq g:X\to Y$，则 $f_*=g_*:H_n(X)\to H_n(Y)$ 对一切 $n\ge 0$ 成立。
> 2. **切除定理**：若子空间 $Z\subseteq A\subseteq X$ 满足 $\overline Z\subseteq \operatorname{int}(A)$，则包含 $(X\setminus Z,A\setminus Z)\hookrightarrow(X,A)$ 诱导同构 $H_n(X\setminus Z,A\setminus Z)\xrightarrow{\sim} H_n(X,A)$。
> 3. **Mayer–Vietoris 长正合列**：若 $X=\operatorname{int}(A)\cup\operatorname{int}(B)$，则有自然长正合列
>
> $$
> \cdots\to H_n(A\cap B)\xrightarrow{\Phi} H_n(A)\oplus H_n(B)\xrightarrow{\Psi} H_n(X)\xrightarrow{\partial_*} H_{n-1}(A\cap B)\to\cdots,
> $$
>
>   其中 $\Phi(x)=(i_{A*}x,-i_{B*}x)$，$\Psi(a,b)=j_{A*}a+j_{B*}b$。

**证明.** (1) 设 $F:X\times I\to Y$ 是从 $f$ 到 $g$ 的同伦。将棱柱 $\Delta^n\times I$（底顶点 $v_0,\dots,v_n$，顶顶点 $w_0,\dots,w_n$）剖分为 $n+1$ 个 $(n+1)$-单纯形，定义**棱柱算子** $P:C_n(X)\to C_{n+1}(Y)$：

$$
P(\sigma)=\sum_{i=0}^{n}(-1)^i\, F\circ(\sigma\times\mathrm{id}_I)\big|_{[v_0,\dots,v_i,w_i,\dots,w_n]}.
$$

计算 $\partial P(\sigma)+P\partial(\sigma)$：所有内部斜交面 $[v_0,\dots,v_{i-1},w_i,\dots,w_n]$ 与 $[v_0,\dots,v_i,w_{i+1},\dots,w_n]$ 成对相消，仅余顶面 $w_0\cdots w_n$（即 $g_\#\sigma$）与底面 $-v_0\cdots v_n$（即 $-f_\#\sigma$），故 $\partial P+P\partial=g_\#-f_\#$。由此 $f_\#,g_\#$ 链同伦，诱导相同的同调同态。

(2) 记开覆盖 $\mathcal{U}=\{\operatorname{int}(A),\operatorname{int}(B)\}$（其中 $B=X\setminus Z$，故 $X=\operatorname{int}(A)\cup\operatorname{int}(B)$）。令 $C_n^{\mathcal{U}}(X)=C_n(A)+C_n(B)\subseteq C_n(X)$ 为由各自像落在 $A$ 或 $B$ 中的奇异单纯形张成的子复形。通过重心重分算子 $S:C_n(X)\to C_n(X)$ 及链同伦 $T:C_n(X)\to C_{n+1}(X)$（满足 $\partial T+T\partial=\mathrm{id}-S$，由非循环模型或标准单纯形锥算子逐维构造），对每个奇异单纯形 $\sigma$ 由 Lebesgue 数引理存在最小迭代次数 $m(\sigma)$ 使 $S^{m(\sigma)}\sigma\in C_n^{\mathcal{U}}(X)$。定义链同伦 $D(\sigma)=\sum_{k=0}^{m(\sigma)-1}T S^k(\sigma)$ 与链映射 $\rho=\mathrm{id}-\partial D-D\partial$；展开得 $\rho(\sigma)=S^{m(\sigma)}\sigma+\sum_{k=0}^{m(\sigma)-1}TS^k(\partial\sigma)-D(\partial\sigma)$，其中后两项之差为 $\sum_j\pm\sum_{m(\sigma_j)\le k<m(\sigma)}TS^k\sigma_j$（$\sigma_j$ 为 $\sigma$ 的各面，$S^k\sigma_j\in C_*^{\mathcal{U}}(X)$ 且 $T$ 保持 $C_*^{\mathcal{U}}(X)$），故 $\rho$ 将 $C_*(X)$ 映入 $C_*^{\mathcal{U}}(X)$，且满足 $\iota\circ\rho\simeq\mathrm{id}$ 与 $\rho\circ\iota=\mathrm{id}$。故包含 $\iota:C_*(A)+C_*(B)\hookrightarrow C_*(X)$ 为链同伦等价。于是商复形同构

$$
C_*(B)/C_*(A\cap B)\xrightarrow{\;\sim\;}\bigl(C_*(A)+C_*(B)\bigr)/C_*(A)\hookrightarrow C_*(X)/C_*(A)
$$

由五引理诱导同调同构 $H_n(B,A\cap B)\xrightarrow{\sim} H_n(X,A)$，正是切除定理。

(3) 链复形短正合列 $0\to C_*(A\cap B)\to C_*(A)\oplus C_*(B)\to C_*(A)+C_*(B)\to 0$ 的长正合列中，利用上一步链同伦等价将 $H_n(C_*(A)+C_*(B))$ 替换为 $H_n(X)$ 即得 Mayer–Vietoris 序列。 $\blacksquare$

奇异同调与上同调满足的上述结构性质，恰可以抽离为一组公理体系，在 CW 复形范畴上唯一刻画普通同调与上同调理论。

> [!NOTE] 定义 10.3（Eilenberg–Steenrod 公理体系）
> 设 $\{h_n\}_{n\in{\mathbb{Z}}}$ 是一族定义在拓扑空间对范畴上的协变函子 $h_n\colon {\mathbf{Top}}^{(2)} \to {\mathbf{Ab}}$，配备自然边缘同态 $\partial_n\colon h_n(X,A)\to h_{n-1}(A)$（记 $h_n(X) \coloneqq h_n(X,\emptyset)$）。称 $(h_*,\partial_*)$ 为**普通同调理论**，若它满足以下五条 **Eilenberg–Steenrod 公理**：
>
> 1. **同伦公理**：若连续映射 $f\simeq g\colon (X,A)\to(Y,B)$ 同伦，则 $f_* = g_*\colon h_n(X,A)\to h_n(Y,B)$；
> 2. **正合性公理**：对任意空间对 $(X,A)$，包含 $i\colon A\hookrightarrow X$ 与 $j\colon (X,\emptyset)\hookrightarrow(X,A)$ 诱导出长正合列
>
> $$
> \cdots\to h_n(A)\xrightarrow{i_*} h_n(X)\xrightarrow{j_*} h_n(X,A)\xrightarrow{\partial_n} h_{n-1}(A)\to\cdots;
> $$
> 3. **切除公理**：若 $Z\subseteq A\subseteq X$ 且 $\overline Z\subseteq\operatorname{int}(A)$，则包含 $(X\setminus Z, A\setminus Z)\hookrightarrow(X,A)$ 诱导同构 $h_n(X\setminus Z, A\setminus Z)\xrightarrow{\sim} h_n(X,A)$；
> 4. **可加性公理**：对任意不交并 $X = \bigsqcup_\alpha X_\alpha$，包含诱导同构 $\bigoplus_\alpha h_n(X_\alpha)\xrightarrow{\sim} h_n(X)$；
> 5. **维数公理**：对单点空间 $\{\mathrm{pt}\}$，当 $n \neq 0$ 时 $h_n(\mathrm{pt}) = 0$（而 $G \coloneqq h_0(\mathrm{pt})$ 称为该理论的系数群）。
>
> 对偶地，将函子改为逆变 $h^n\colon ({\mathbf{Top}}^{(2)})^{\mathrm{op}}\to{\mathbf{Ab}}$、边缘改为上边缘 $\delta^n\colon h^n(A)\to h^{n+1}(X,A)$、可加性改为直积同构 $h^n(\bigsqcup_\alpha X_\alpha)\xrightarrow{\sim}\prod_\alpha h^n(X_\alpha)$（约化形式即为楔和公理 $\tilde h^n(\bigvee_\alpha X_\alpha)\xrightarrow{\sim}\prod_\alpha\tilde h^n(X_\alpha)$），即得**普通上同调理论**的公理体系。

定理 10.2 与奇异链复形的构造表明，奇异同调 $H_*(-;G)$ 与奇异上同调 $H^*(-;G)$ 满足全部五条公理。反之，**Eilenberg–Steenrod 唯一性定理**断言：在 CW 复形范畴上，任意满足上述五条公理且系数群为 $G$ 的同调/上同调理论都自然同构于 $H_*(-;G)$ / $H^*(-;G)$（证明思想正是下文定理 10.4 的胞腔归纳）。第 11 章将借此公理体系证明 Eilenberg–MacLane 空间对上同调的可表性 $H^n(X;G)\cong[X, K(G,n)]$，而第 12 章放弃第 (5) 条维数公理后，便开启了 $K$-理论与配边等广义上同调理论。

由定理 10.2，对 $S^n$（$n\ge 1$）覆盖以南北两个开半球（交集同伦于 $S^{n-1}$），归纳立得 $\tilde H_k(S^n)\cong{\mathbb{Z}}$（$k=n$）且其余维数为 $0$。对映射 $f:S^n\to S^n$，诱导同态 $f_*:\tilde H_n(S^n)\to\tilde H_n(S^n)$ 为乘以整数 $\deg(f)$，称为**映射度**（degree）；它满足同伦不变性、$\deg(f\circ g)=\deg(f)\deg(g)$、反射度为 $-1$、对径映射度为 $(-1)^{n+1}$ 以及局部度求和公式 $\deg(f)=\sum_{x\in f^{-1}(y)}\deg(f|_x)$。

为高效计算任意 CW 复形的同调，需要胞腔链复形。

> [!IMPORTANT] 定理 10.4（胞腔同调与胞腔边缘公式）
> 设 $X$ 为 CW 复形。令 $C_n^{\mathrm{CW}}(X)=H_n(X^n,X^{n-1})$，其为以 $X$ 的全部 $n$-胞腔为基的自由阿贝尔群。定义 $d_n:C_n^{\mathrm{CW}}(X)\to C_{n-1}^{\mathrm{CW}}(X)$ 为相对长正合列边缘与包含的复合
>
> $$
> d_n:H_n(X^n,X^{n-1})\xrightarrow{\;\partial_n\;} H_{n-1}(X^{n-1})\xrightarrow{\;j_{n-1}\;} H_{n-1}(X^{n-1},X^{n-2}).
> $$
>
> 则 $d_{n-1}\circ d_n=0$，且胞腔链复形的同调群同构于奇异同调群：
>
> $$
> H_n^{\mathrm{CW}}(X)=\operatorname{ker} d_n/\operatorname{im} d_{n+1}\cong H_n(X).
> $$
>
> 进一步，对 $n\ge 2$ 及每个 $n$-胞腔 $e^n_\alpha$，有**胞腔边缘公式**：
>
> $$
> d_n(e^n_\alpha)=\sum_\beta d_{\alpha\beta}\, e^{n-1}_\beta,
>   \qquad d_{\alpha\beta}=\deg\bigl(S^{n-1}_\alpha\xrightarrow{\varphi_\alpha} X^{n-1}\xrightarrow{q_\beta} S^{n-1}_\beta\bigr), \tag{10.1}
> $$
>
> 其中 $q_\beta$ 将 $X^{n-1}\setminus e^{n-1}_\beta$ 压成一点并将 $\overline{e^{n-1}_\beta}/\partial e^{n-1}_\beta$ 视为 $S^{n-1}_\beta$。

**证明.** 第一步：检验三个基本性质：(a) 对好偶 $(X^n,X^{n-1})$，由切除定理 $H_k(X^n,X^{n-1})\cong\tilde H_k(X^n/X^{n-1})\cong\tilde H_k(\bigvee_\alpha S^n_\alpha)$，故 $k\ne n$ 时为零，$k=n$ 时为以 $n$-胞腔为基的自由阿贝尔群。(b) 由对 $(X^n,X^{n-1})$ 的长正合列，对 $k>n$ 有 $H_k(X^n)\cong H_k(X^{n-1})\cong\cdots\cong H_k(X^0)=0$。(c) 同理，对 $k<n$ 有 $H_k(X^{n-1})\xrightarrow{\sim} H_k(X^n)$，$k=n$ 时 $H_n(X^n)\twoheadrightarrow H_n(X^{n+1})$ 满射；结合奇异链像紧致故落入有限骨架的事实，得出 $H_k(X^n)\to H_k(X)$ 在 $k<n$ 时为同构、$k=n$ 时为满射。

第二步：由 $d_{n-1}\circ d_n=j_{n-2}\circ(\partial_{n-1}\circ j_{n-1})\circ\partial_n=0$ 知 $(C_*^{\mathrm{CW}}(X),d)$ 是链复形。检视长正合列片段：

```mermaid
flowchart LR
    n0_0["H_n+1(X^n+1,X^n)"]
    n0_1["H_n(X^n)"]
    n0_2["H_n(X^n+1)"]
    n0_3["0"]
    n1_1["H_n(X^n,X^n-1)"]
    n1_2["H_n-1(X^n-1)"]
    n2_2["H_n-1(X^n-1,X^n-2)"]
    n0_0 -->|"\partial_n+1"| n0_1
    n0_0 -->|"d_n+1"| n1_1
    n0_1 -->|"i_n"| n0_2
    n0_1 -->|"j_n"| n1_1
    n0_2 --> n0_3
    n1_1 -->|"\partial_n"| n1_2
    n1_1 -->|"d_n"| n2_2
    n1_2 -->|"j_n-1"| n2_2
```

由 (b) 知 $H_n(X^{n-1})=0$ 与 $H_{n-1}(X^{n-2})=0$，故 $j_n$ 与 $j_{n-1}$ 均单射。于是 $H_n(X)\cong H_n(X^{n+1})\cong H_n(X^n)/\operatorname{im}\partial_{n+1}$；借单射 $j_n$ 将 $H_n(X^n)$ 映同构于 $\operatorname{im} j_n=\operatorname{ker}\partial_n=\operatorname{ker}(j_{n-1}\circ\partial_n)=\operatorname{ker} d_n$，同时将 $\operatorname{im}\partial_{n+1}$ 映同构于 $\operatorname{im}(j_n\circ\partial_{n+1})=\operatorname{im} d_{n+1}$。故 $j_n$ 诱导同构 $H_n(X)\xrightarrow{\sim}\operatorname{ker} d_n/\operatorname{im} d_{n+1}$。

第三步：对特征映射 $\Phi_\alpha:(D^n_\alpha,\partial D^n_\alpha)\to(X^n,X^{n-1})$，边界算子自然性给出 $d_n(e^n_\alpha)=j_{n-1}\varphi_{\alpha*}(\partial[D^n_\alpha])$。复合投影 $q_{\beta*}:\tilde H_{n-1}(X^{n-1}/X^{n-2})\to\tilde H_{n-1}(S^{n-1}_\beta)\cong{\mathbb{Z}}$ 恰好读出 $d_n(e^n_\alpha)$ 在基元 $e^{n-1}_\beta$ 上的整数系数，它由映射 $q_\beta\circ\varphi_\alpha:S^{n-1}_\alpha\to S^{n-1}_\beta$ 的度 $d_{\alpha\beta}$ 给出。 $\blacksquare$

#### 例 10.5（四类标本与复射影空间的同调群）

1. **复射影空间 ${\mathbb{CP}}^n$**：标准 CW 构造在每个偶维数 $0,2,4,\dots,2n$ 各有一个胞腔，奇维数无胞腔。所有胞腔边缘算子 $d_k$ 必为零，立得
  
$$
H_k({\mathbb{CP}}^n;{\mathbb{Z}})\cong
    \begin{cases}
      {\mathbb{Z}}, & k=0,2,4,\dots,2n,\\
      0, & \text{其他}.
    \end{cases}
$$
2. **环面 $T^2$（及一般闭可定向曲面 $\Sigma_g$）**：$\Sigma_g$ 有 $1$ 个 $0$-胞腔、$2g$ 个 $1$-胞腔、$1$ 个 $2$-胞腔（贴附字 $\prod_{i=1}^g[a_i,b_i]$）。仅有一个 $0$-胞腔故 $d_1=0$；每个 $1$-胞腔在交换子乘积中正反各出现一次，故 $d_2=0$。于是 $H_0\cong H_2\cong{\mathbb{Z}}$，$H_1(\Sigma_g;{\mathbb{Z}})\cong{\mathbb{Z}}^{2g}$（对 $T^2$ 为 ${\mathbb{Z}}^2$）。
3. **实射影空间 ${\mathbb{RP}}^n$**：每维 $0\le k\le n$ 恰有一个胞腔 $e^k$，且 $k$-胞腔贴附映射 $\varphi_k:S^{k-1}\to{\mathbb{RP}}^{k-1}$ 为 $2$ 叶对径覆叠。将 ${\mathbb{RP}}^{k-2}$ 压成一点后，$q\circ\varphi_k:S^{k-1}\to S^{k-1}$ 将南北两开半球分别同胚映至目标球面，两半球由对径映射（度 $(-1)^k$）相联系，故由局部度求和得 $d_k(e^k)=\bigl(1+(-1)^k\bigr)e^{k-1}$，即 $k$ 偶（$>0$）时为乘以 $2$，$k$ 奇时为零。胞腔链复形为
  
$$
0\to {\mathbb{Z}} \xrightarrow{d_n} \cdots \xrightarrow{\;0\;} {\mathbb{Z}} \xrightarrow{\;2\;} {\mathbb{Z}} \xrightarrow{\;0\;} {\mathbb{Z}} \to 0.
$$

  由此计算得
  
$$
H_k({\mathbb{RP}}^n;{\mathbb{Z}})\cong
    \begin{cases}
      {\mathbb{Z}}, & k=0,\text{ 或 }k=n\text{ 且 }n\text{ 为奇},\\
      {\mathbb{Z}}/2, & k\text{ 为奇且 }0<k<n,\\
      0, & \text{其他}.
    \end{cases}
$$

  而在 ${\mathbb{Z}}/2$ 系数下，所有乘 $2$ 映射全变为零，故对一切 $0\le k\le n$ 均有 $H_k({\mathbb{RP}}^n;{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2$。

> [!IMPORTANT] 定理 10.6（Hopf 迹公式与 Lefschetz 不动点定理）
> 1. **Hopf 迹公式**：设 $(C_*,d)$ 是有限长有限维 ${\mathbb{Q}}$-链复形，$\phi_\#:C_*\to C_*$ 是链映射，则
>
> $$
> \sum_{k}(-1)^k \operatorname{tr}\bigl(\phi_\#|_{C_k}\bigr)
>     =\sum_{k}(-1)^k \operatorname{tr}\bigl(\phi_*|_{H_k(C_*)}\bigr). \tag{10.2}
> $$
> 2. **Lefschetz 不动点定理**：设 $X$ 是有限单纯复形（或其收缩核），$f:X\to X$ 为连续映射。定义**Lefschetz 数**
>
> $$
> L(f)=\sum_{k\ge 0}(-1)^k \operatorname{tr}\bigl(f_*|_{H_k(X;{\mathbb{Q}})}\bigr)\in{\mathbb{Z}}.
> $$
>
>   若 $L(f)\ne 0$，则 $f$ 至少有一个不动点。特别地，取 $X=D^n$（$H_0\cong{\mathbb{Q}}$，余维为零）得 $L(f)=1\ne 0$，立得任意维数**Brouwer 不动点定理**。

**证明.** (1) 记 $Z_k=\operatorname{ker} d_k, B_k=\operatorname{im} d_{k+1}$。在 ${\mathbb{Q}}$-向量空间上，两个短正合列 $0\to Z_k\to C_k\xrightarrow{d_k} B_{k-1}\to 0$ 与 $0\to B_k\to Z_k\to H_k\to 0$ 均与 $\phi_\#$ 相容。对短正合列上自同态，迹具有可加性，故

$$
\operatorname{tr}(\phi_\#|_{C_k})=\operatorname{tr}(\phi_\#|_{Z_k})+\operatorname{tr}(\phi_\#|_{B_{k-1}}),\qquad
  \operatorname{tr}(\phi_\#|_{Z_k})=\operatorname{tr}(\phi_\#|_{B_k})+\operatorname{tr}(\phi_*|_{H_k}).
$$

合并后乘以 $(-1)^k$ 并对全部 $k$ 求和，含 $\operatorname{tr}(\phi_\#|_{B_k})$ 的项相邻伸缩完全抵消（有限长），即得 (10.2)。

(2) 只需证有限单纯复形 $K$ 的情形（对收缩核 $r:K\to X$，$L(f)=L(i\circ f\circ r)$，若 $i(f(r(x)))=x$ 则 $x\in X$ 且 $f(x)=x$）。反设对一切 $x\in|K|$ 均有 $f(x)\ne x$。因 $|K|$ 紧致，赋予欧氏度量后有 $\varepsilon=\inf_{x\in|K|}d(x,f(x))>0$。对 $K$ 作充分多次重心重分得单纯复形 $K'$，使其网格直径 $\operatorname{mesh}(K')<\varepsilon/3$；由连续映射的单纯逼近定理，存在 $K'$ 的进一步重分 $K''$ 及单纯映射 $g:K''\to K'$ 满足 $g\simeq f$ 且对一切 $x\in|K|$，$g(x)$ 与 $f(x)$ 落在 $K'$ 的同一闭单纯形中，从而 $d(g(x),f(x))<\varepsilon/3$。

检验任意单纯形 $\sigma\in K''$ 的像 $g(\sigma)$ 与 $\sigma$ 是否相交：对任意 $x,y\in\sigma$，有 $d(x,y)<\varepsilon/3$，故

$$
d(y,g(x))\ge d(x,f(x))-d(x,y)-d(f(x),g(x))>\varepsilon-\tfrac{\varepsilon}{3}-\tfrac{\varepsilon}{3}=\tfrac{\varepsilon}{3}>0.
$$

因而 $\sigma\cap g(\sigma)=\emptyset$。现在考察链复形 $C_*(K'';{\mathbb{Q}})$ 上的复合链映射 $\phi_\#=s_\#\circ g_\#$，其中 $s_\#:C_*(K';{\mathbb{Q}})\to C_*(K'';{\mathbb{Q}})$ 为重分链映射（将 $K'$ 中每个单纯形映为其所含 $K''$-子单纯形的带符号和，在同调上诱导恒同）。对任意基元 $\sigma\in K''$，由于 $g(\sigma)$ 与 $\sigma$ 不相交，$s_\#(g_\#(\sigma))$ 的支集完全落在 $g(\sigma)$ 内，故其展开式中 $\sigma$ 的系数必为 $0$。于是对每一维 $k$，矩阵 $\phi_\#|_{C_k(K'';{\mathbb{Q}})}$ 的主对角元全为零，即 $\operatorname{tr}(\phi_\#|_{C_k})=0$。由 Hopf 迹公式 (10.2) 得

$$
L(f)=L(g)=\sum_k(-1)^k\operatorname{tr}\bigl(\phi_*|_{H_k(K'';{\mathbb{Q}})}\bigr)=\sum_k(-1)^k\operatorname{tr}\bigl(\phi_\#|_{C_k}\bigr)=0,
$$

与 $L(f)\ne 0$ 矛盾。 $\blacksquare$

当 $f=\mathrm{id}_X$ 时，$L(\mathrm{id}_X)=\sum_k(-1)^k b_k(X)=\sum_k(-1)^k c_k=\chi(X)$ 恰为 Euler 示性数，证明了组合示性数仅依赖同调（因而是同伦不变量）。

## 10.2 上同调群、杯积环、万有系数与 Künneth 公式

对空间 $X$ 与阿贝尔群 $G$，将奇异链复形 $(C_*(X),\partial)$ 施加逆变函子 $\operatorname{Hom}_{\mathbb{Z}}(-,G)$，得到**奇异上链复形** $C^n(X;G)=\operatorname{Hom}_{\mathbb{Z}}(C_n(X),G)$，上边缘算子 $\delta^n:C^n(X;G)\to C^{n+1}(X;G)$ 定义为 $(\delta^n\varphi)(\sigma)=\varphi(\partial_{n+1}\sigma)$。显然 $\delta^{n+1}\circ\delta^n=0$，其上同调群记作 $H^n(X;G)=\operatorname{ker}\delta^n/\operatorname{im}\delta^{n-1}$，给出逆变函子 $H^n(-;G):{\mathbf{Top}}^{\mathrm{op}}\to{\mathbf{Ab}}$。相对上链 $C^n(X,A;G)$ 定义为在 $C_n(A)$ 上为零的上链，给出 $H^n(X,A;G)$ 与空间对长正合列、切除与 Mayer–Vietoris 性质。

上同调群与同调群之间的精确关系由万有系数定理给出，它是卷三·第 5 章（定理 5.35）中一般主理想整环（PID）上链复形万有系数定理在 $R={\mathbb{Z}}$ 与奇异链复形上的特化（导出函子 $\operatorname{Ext}^1_{\mathbb{Z}}$ 与 $\operatorname{Tor}_1^{\mathbb{Z}}$ 亦见卷三·第 5 章）。

> [!IMPORTANT] 定理 10.7（万有系数定理（UCT））
> 对任意拓扑空间 $X$（或空间对）与阿贝尔群 $G$，存在自然短正合列
>
> $$
> 0\longrightarrow \operatorname{Ext}^1_{\mathbb{Z}}\bigl(H_{n-1}(X),G\bigr)
>   \longrightarrow H^n(X;G)
>   \xrightarrow{\;h\;} \operatorname{Hom}_{\mathbb{Z}}\bigl(H_n(X),G\bigr)
>   \longrightarrow 0, \tag{10.3}
> $$
>
> 其中求值同态 $h([\varphi])([\sigma])=\varphi(\sigma)$。该短正合列分裂（但分裂不自然）。对同调亦有分裂自然短正合列
>
> $$
> 0\longrightarrow H_n(X)\otimes_{\mathbb{Z}} G
>   \longrightarrow H_n(X;G)
>   \longrightarrow \operatorname{Tor}_1^{\mathbb{Z}}\bigl(H_{n-1}(X),G\bigr)
>   \longrightarrow 0. \tag{10.4}
> $$

**证明.** 仅证上同调版本 (10.3)（同调版本将 $\operatorname{Hom}_{\mathbb{Z}}(-,G)$ 换为 $-\otimes_{\mathbb{Z}} G$ 即可完全平行证出）。记 $Z_n=\operatorname{ker}\partial_n, B_n=\operatorname{im}\partial_{n+1}\subseteq C_n(X)$。因为 $C_n(X)$ 自由阿贝尔且 ${\mathbb{Z}}$ 为主理想整环，子群 $Z_n$ 与 $B_{n-1}$ 均自由阿贝尔。故短正合列 $0\to Z_n\xrightarrow{i_n} C_n\xrightarrow{\partial_n} B_{n-1}\to 0$ 存在分裂映射 $p_n:C_n\to Z_n$（$p_n\circ i_n=\mathrm{id}_{Z_n}$）。

施加 $\operatorname{Hom}_{\mathbb{Z}}(-,G)$ 得分裂短正合链复形列（视 $Z_*,B_{*-1}$ 为零微分的链复形）

$$
0\to \operatorname{Hom}(B_{*-1},G)\xrightarrow{\partial^*} \operatorname{Hom}(C_*,G)\xrightarrow{i^*} \operatorname{Hom}(Z_*,G)\to 0.
$$

其长正合列中，连接同态恰好是包含 $j_{n-1}:B_{n-1}\hookrightarrow Z_{n-1}$ 诱导的限制 $j_{n-1}^*:\operatorname{Hom}(Z_{n-1},G)\to\operatorname{Hom}(B_{n-1},G)$：

$$
\operatorname{Hom}(Z_{n-1},G)\xrightarrow{j_{n-1}^*}\operatorname{Hom}(B_{n-1},G)\to H^n(X;G)\xrightarrow{i_n^*}\operatorname{Hom}(Z_n,G)\xrightarrow{j_n^*}\operatorname{Hom}(B_n,G).
$$

由此提取出短正合列 $0\to\operatorname{coker}(j_{n-1}^*)\to H^n(X;G)\to\operatorname{ker}(j_n^*)\to 0$。另一方面，对自由分解 $0\to B_k\xrightarrow{j_k} Z_k\to H_k(X)\to 0$ 施加 $\operatorname{Hom}_{\mathbb{Z}}(-,G)$ 得正合列

$$
0\to\operatorname{Hom}(H_k(X),G)\to\operatorname{Hom}(Z_k,G)\xrightarrow{j_k^*}\operatorname{Hom}(B_k,G)\to\operatorname{Ext}^1_{\mathbb{Z}}(H_k(X),G)\to 0.
$$

因此 $\operatorname{ker}(j_n^*)\cong\operatorname{Hom}(H_n(X),G)$ 而 $\operatorname{coker}(j_{n-1}^*)\cong\operatorname{Ext}^1_{\mathbb{Z}}(H_{n-1}(X),G)$，即得 (10.3)。最后，分裂映射 $p_n:C_n\to Z_n$ 将每个 $\psi\in\operatorname{Hom}(H_n(X),G)\subseteq\operatorname{Hom}(Z_n,G)$ 拉回为上循环 $p_n^*\psi\in C^n(X;G)$（对任意 $c\in C_{n+1}$，因 $\partial_{n+1}c\in B_n\subseteq Z_n$、$p_n|_{Z_n}=\mathrm{id}_{Z_n}$ 且 $\psi|_{B_n}=0$，有 $(\delta^n(p_n^*\psi))(c)=\psi(p_n(\partial_{n+1}c))=\psi(\partial_{n+1}c)=0$），给出 $h$ 的右逆，故序列分裂。 $\blacksquare$

对于有限生成同调群 $H_k(X)\cong F_k\oplus T_k$（$F_k$ 自由、$T_k$ 有限挠），因 $\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}},{\mathbb{Z}})=0$ 且 $\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/m,{\mathbb{Z}})\cong{\mathbb{Z}}/m$，当 $G={\mathbb{Z}}$ 时 (10.3) 揭示出一条直观规律：上同调保持自由部分不动，却将同调的挠部分*上移一维*：$H^n(X;{\mathbb{Z}})\cong F_n\oplus T_{n-1}$。例如对 ${\mathbb{RP}}^2$，$H_*({\mathbb{RP}}^2;{\mathbb{Z}})=({\mathbb{Z}},{\mathbb{Z}}/2,0)$，立即给出 $H^*({\mathbb{RP}}^2;{\mathbb{Z}})=({\mathbb{Z}},0,{\mathbb{Z}}/2)$。

上同调超越同调的核心新结构是定义在交换幺环 $R$ 系数上的**杯积**（cup product）。

> [!NOTE] 定义 10.8（杯积与上同调环）
> 设 $R$ 为交换幺环。对上链 $\varphi\in C^p(X;R)$ 与 $\psi\in C^q(X;R)$，定义 $\varphi\smile\psi\in C^{p+q}(X;R)$ 为
>
> $$
> (\varphi\smile\psi)(\sigma)=\varphi\bigl(\sigma\big|_{[v_0,\dots,v_p]}\bigr)\,\psi\bigl(\sigma\big|_{[v_p,\dots,v_{p+q}]}\bigr), \tag{10.5}
> $$
>
> 其中 $\sigma:\Delta^{p+q}\to X$ 为任意奇异 $(p+q)$-单纯形。

> [!IMPORTANT] 定理 10.9（上同调环结构与分级交换性）
> 1. 杯积满足分次 Leibniz 法则：对 $\varphi\in C^p(X;R),\psi\in C^q(X;R)$ 有
>
> $$
> \delta(\varphi\smile\psi)=(\delta\varphi)\smile\psi+(-1)^p\,\varphi\smile(\delta\psi).
> $$
>
>   从而杯积诱导双线性乘法 $\smile:H^p(X;R)\times H^q(X;R)\to H^{p+q}(X;R)$，使直和 $H^*(X;R)=\bigoplus_{k\ge 0} H^k(X;R)$ 成为带单位元 $1\in H^0(X;R)$ 的结合分次 $R$-代数，且任意连续映射 $f:X\to Y$ 诱导分次环同态 $f^*:H^*(Y;R)\to H^*(X;R)$。相对杯积 $H^p(X,A;R)\times H^q(X,B;R)\to H^{p+q}(X,A\cup B;R)$（$A,B$ 开或子复形）亦同理良定义。
> 2. **分级交换性**：对任意 $\alpha\in H^p(X,A;R)$ 与 $\beta\in H^q(X,A;R)$，有
>
> $$
> \alpha\smile\beta=(-1)^{pq}\,\beta\smile\alpha.
> $$

**证明.** (1) 对奇异 $(p+q+1)$-单纯形 $\sigma$ 直接展开：

$$
\begin{aligned}
(\delta\varphi\smile\psi)(\sigma)
  &= \sum_{i=0}^{p+1}(-1)^i\varphi(\sigma|_{[v_0,\dots,\hat v_i,\dots,v_{p+1}]})\psi(\sigma|_{[v_{p+1},\dots,v_{p+q+1}]}),\\
  (-1)^p(\varphi\smile\delta\psi)(\sigma)
  &= \sum_{i=p}^{p+q+1}(-1)^i\varphi(\sigma|_{[v_0,\dots,v_p]})\psi(\sigma|_{[v_p,\dots,\hat v_i,\dots,v_{p+q+1}]}).
\end{aligned}
$$

第一式末项（$i=p+1$）与第二式首项（$i=p$）恰为符号相反的同一项，相加相消，余下各项合并正是 $(\varphi\smile\psi)(\partial\sigma)=\delta(\varphi\smile\psi)(\sigma)$。由此上循环之积仍为上循环，上循环与上边缘之积为上边缘，结合律、分配律与 $f^*(\alpha\smile\beta)=f^*\alpha\smile f^*\beta$ 均从上链层直接遗传。

(2) 对奇异 $n$-单纯形 $\sigma:[v_0,\dots,v_n]\to X$，记 $\bar\sigma$ 为将顶点顺序完全倒置 $[v_n,\dots,v_0]$ 所得单纯形；倒置需 $n(n+1)/2$ 次对换，令 $\varepsilon_n=(-1)^{n(n+1)/2}$，定义 $\rho:C_n(X)\to C_n(X)$ 为 $\rho(\sigma)=\varepsilon_n\bar\sigma$。直接计算并利用 $\varepsilon_n=(-1)^n\varepsilon_{n-1}$ 得 $\partial\rho=\rho\partial$，故 $\rho$ 是链映射。在共轭意义下，

$$
(\rho^*\varphi\smile\rho^*\psi)(\sigma)=\varepsilon_p\varepsilon_q\,\varphi(\sigma|_{[v_p,\dots,v_0]})\psi(\sigma|_{[v_{p+q},\dots,v_p]})
$$

而 $\rho^*(\psi\smile\varphi)(\sigma)=\varepsilon_{p+q}\psi(\sigma|_{[v_{p+q},\dots,v_p]})\varphi(\sigma|_{[v_p,\dots,v_0]})$。由 $R$ 交换及恒等式 $\varepsilon_{p+q}=(-1)^{pq}\varepsilon_p\varepsilon_q$，有 $\rho^*\varphi\smile\rho^*\psi=(-1)^{pq}\rho^*(\psi\smile\varphi)$。

再证 $\rho$ 与 $\mathrm{id}$ 链同伦：利用 $\Delta^n\times I$ 的投影 $\pi$ 与倒置顶顶点顺序 $w_n,\dots,w_0$，定义棱柱同伦 $P:C_n(X)\to C_{n+1}(X)$：

$$
P(\sigma)=\sum_{i=0}^{n}(-1)^i\varepsilon_{n-i}(\sigma\circ\pi)\big|_{[v_0,\dots,v_i,w_n,\dots,w_i]}.
$$

逐项计算 $\partial P+P\partial$，中间 $j=i$ 交叉项因 $(-1)^{n+i}\varepsilon_{n-i+1}=-\varepsilon_{n-i}$ 两两抵消，且 $j\ne i$ 项与 $-P\partial$ 严格吻合，最终留存 $\varepsilon_n[w_n,\dots,w_0]-[v_0,\dots,v_n]=\rho(\sigma)-\sigma$。故 $\rho^*=\mathrm{id}$ 于上同调上（且保 $C_*(A)$），立得 $\alpha\smile\beta=(-1)^{pq}\beta\smile\alpha$。 $\blacksquare$

上同调环的乘法结构极大增强了区分拓扑空间的能力。设 $X=\bigvee_\alpha X_\alpha$ 为良好基点花束，则逐维有 $\tilde H^k(\bigvee_\alpha X_\alpha;R)\cong\prod_\alpha \tilde H^k(X_\alpha;R)$ 且与杯积相容（对有限花束给出分次环直积同构 $\tilde H^*(\bigvee_{i=1}^m X_i;R)\cong\prod_{i=1}^m \tilde H^*(X_i;R)$），不同分支间一切正维数上同调类的杯积皆为零。由此立即区分两对具有完全同构同调群与上同调群的经典空间：

- **${\mathbb{CP}}^2$ 与 $S^2\vee S^4$**：二者同调群均在 $0,2,4$ 维为 ${\mathbb{Z}}$、余维为零。在 $H^*(S^2\vee S^4;{\mathbb{Z}})$ 中，任何 $2$-维类 $\alpha$ 满足 $\alpha\smile\alpha=0$；但在下一节将证 $H^*({\mathbb{CP}}^2;{\mathbb{Z}})\cong{\mathbb{Z}}[\alpha]/(\alpha^3)$，生成元平方 $\alpha^2\ne 0$，故二者不同伦等价（从而 ${\mathbb{CP}}^2$ 的 $4$-胞腔贴附映射即 Hopf 映射 $S^3\to S^2$ 非零伦）。
- **$T^2$ 与 $S^1\vee S^1\vee S^2$**：二者同调群均为 $({\mathbb{Z}},{\mathbb{Z}}^2,{\mathbb{Z}})$。在 $H^*(S^1\vee S^1\vee S^2;{\mathbb{Z}})$ 中任意两正维数类杯积皆零；但在环面 $T^2$ 上，下一定理与第 10.4 节计算表明 $H^*(T^2;{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}[\alpha,\beta]$，满足 $\alpha\smile\beta=-\beta\smile\alpha\ne 0$，故二者不同伦等价。

> [!IMPORTANT] 定理 10.10（上同调 Künneth 公式）
> 设 $R$ 为交换幺环，投影 $p_1:X\times Y\to X, p_2:X\times Y\to Y$ 定义外部叉积 $\times:H^p(X;R)\times H^q(Y;R)\to H^{p+q}(X\times Y;R)$，$a\times b=p_1^*(a)\smile p_2^*(b)$。若 $X,Y$ 为 CW 复形（或一般拓扑空间）且对每个 $k$，$H^k(Y;R)$ 为有限生成自由 $R$-模（特别地 $R$ 为域且各 $H^k(Y;R)$ 有限维），则叉积诱导分次 $R$-代数同构
>
> $$
> \times: H^*(X;R)\otimes_R H^*(Y;R)\xrightarrow{\;\sim\;} H^*(X\times Y;R), \tag{10.6}
> $$
>
> 其中张量积代数乘法为 $(a\otimes b)\cdot(c\otimes d)=(-1)^{|b||c|}(a\smile c)\otimes(b\smile d)$。一般地，对主理想整环 $R$ 与有限型空间，存在含 $\bigoplus_{p+q=n+1}\operatorname{Tor}_1^R(H^p(X;R),H^q(Y;R))$ 为商项的 $H^n(X\times Y;R)$ 分裂短正合列。

**证明要点.** 当 $X,Y$ 为 CW 复形时，对 $X$ 的骨架维数归纳：对 $0$-骨架（点之不交并），两端均为直积显然同构；由五引理，若对 $X^{n-1}$ 成立，则将 $(X^n,X^{n-1})\times Y$ 归结到 $(D^n,\partial D^n)\times Y$ 的相对叉积同构（对 $n$ 归纳并由 Mayer–Vietoris 序列验证，$H^k(Y;R)$ 自由保证了 $-\otimes_R H^*(Y;R)$ 保正合性）。对有限维复形即证毕；一般情形通过投影极限与自由性完成。乘法相容性直接由分级交换性验得：

$$
\begin{aligned}
(a\times b)\smile(c\times d)
  &= p_1^*a\smile p_2^*b\smile p_1^*c\smile p_2^*d\\
  &= (-1)^{|b||c|}\,p_1^*(a\smile c)\smile p_2^*(b\smile d). 
\end{aligned}
$$ $\blacksquare$

对 $T^n=(S^1)^n$ 反复应用定理 10.10，因 $H^*(S^1;{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}[\alpha]$（$|\alpha|=1$）每维均有限生成自由，立得 $H^*(T^n;{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}[\alpha_1,\dots,\alpha_n]$（外代数）。

> [!WARNING] UCT 分裂的非自然性与非循环空间的盲区
> 使用万有系数定理与同调群时须注意两个常见误区：
>
> 1. **UCT 短正合列虽分裂，但分裂不自然**：考虑商映射 $q:{\mathbb{RP}}^2\to {\mathbb{RP}}^2/{\mathbb{RP}}^1\cong S^2$。在 $2$ 维整系数上同调上，$H^2(S^2;{\mathbb{Z}})\cong{\mathbb{Z}}$ 而 $H^2({\mathbb{RP}}^2;{\mathbb{Z}})\cong{\mathbb{Z}}/2$。通过胞腔上链可知 $q^*:H^2(S^2;{\mathbb{Z}})\to H^2({\mathbb{RP}}^2;{\mathbb{Z}})$ 是满同态 ${\mathbb{Z}}\twoheadrightarrow{\mathbb{Z}}/2$（非零）。然而 $H_2({\mathbb{RP}}^2;{\mathbb{Z}})=0$ 且 $H_1(S^2;{\mathbb{Z}})=0$，故在 (10.3) 中，$\operatorname{Hom}(H_2(q),{\mathbb{Z}})=0$ 且 $\operatorname{Ext}^1_{\mathbb{Z}}(H_1(q),{\mathbb{Z}})=0$。若 (10.3) 存在自然分裂，则 $q^*$ 必等于上述两个零映射之直和即为零，矛盾。
> 2. **全零约化同调不蕴含可缩**：将两个 $2$-胞腔沿字 $a^5b^{-3}$ 与 $b^3(ab)^{-2}$ 附着到 $S^1\vee S^1$ 所得 $2$-复形 $X$，其胞腔边缘矩阵 $d_2=\bigl(\begin{smallmatrix}5&-2\\-3&1\end{smallmatrix}\bigr)$ 行列式为 $-1$，故对一切 $k$ 均有 $\tilde H_k(X;{\mathbb{Z}})=0$（无圈空间）；但其基本群 $\pi_1(X)=\langle a,b\mid a^5=b^3=(ab)^2\rangle$ 满射到正十二面体旋转群 $A_5$（实为阶 $120$ 的二元二十面体群），故 $X$ 远非可缩。

在光滑流形上，第 3 章通过外微分形式建立了纯分析的 de Rham 上同调 $H^*_{\mathrm{dR}}(M)$，而本节通过连续奇异单纯形建立了纯拓扑的奇异上同调 $H^*(M;{\mathbb{R}})$。下面的 de Rham 定理证明两者不仅逐维同构，而且保持乘法环结构。

> [!IMPORTANT] 定理 10.11（de Rham 定理）
> 设 $M$ 为光滑流形。记 $C_k^{\mathrm{sm}}(M)$ 为由光滑奇异 $k$-单纯形（即能延拓为 $\Delta^k\subset{\mathbb{R}}^k$ 某开邻域上光滑映射的 $\sigma\colon\Delta^k\to M$）生成的自由阿贝尔群，$C^k_{\mathrm{sm}}(M;{\mathbb{R}})\coloneqq\operatorname{Hom}_{\mathbb{Z}}(C_k^{\mathrm{sm}}(M),{\mathbb{R}})$。定义积分映射
>
> $$
> \mathcal{I}\colon \Omega^k(M) \longrightarrow C^k_{\mathrm{sm}}(M;{\mathbb{R}}),
>   \qquad
>   \mathcal{I}(\omega)(\sigma) \coloneqq \int_{\Delta^k} \sigma^*\omega.
> $$
>
> 则 $\mathcal{I}$ 是上链映射，且结合光滑逼近诱导的典范同构 $H^*(M;{\mathbb{R}})\xrightarrow{\sim} H^*_{\mathrm{sm}}(M;{\mathbb{R}})$，诱导出自然分次 ${\mathbb{R}}$-线性同构（进而为分次 ${\mathbb{R}}$-代数同构，将楔积映为杯积）：
>
> $$
> \mathcal{I}^*\colon H^k_{\mathrm{dR}}(M) \xrightarrow{\;\sim\;} H^k(M; {\mathbb{R}}),
>   \qquad \forall\, k \ge 0. \tag{10.7}
> $$

**证明.** 先说明两点预备事实：(a) 由 Whitney 光滑逼近定理，任意连续奇异单纯形可逐维相对边界光滑逼近，从而包含 $C_*^{\mathrm{sm}}(M)\hookrightarrow C_*(M)$ 是链同伦等价，诱导自然同构 $H^*(M;{\mathbb{R}})\xrightarrow{\sim} H^*_{\mathrm{sm}}(M;{\mathbb{R}})$（以下将二者等同）；(b) 对任意光滑 $(k+1)$-单纯形 $\sigma$ 与 $\omega\in\Omega^k(M)$，由第 3 章 Stokes 定理，

$$
\mathcal{I}(\mathrm{d}\omega)(\sigma)
  = \int_{\Delta^{k+1}} \sigma^*\mathrm{d}\omega
  = \int_{\partial\Delta^{k+1}} \sigma^*\omega
  = \mathcal{I}(\omega)(\partial\sigma)
  = \bigl(\delta\mathcal{I}(\omega)\bigr)(\sigma),
$$

故 $\mathcal{I}$ 为自然上链映射，在一切开子集 $U\subseteq M$ 上诱导自然同态 $\mathcal{I}^*_U\colon H^k_{\mathrm{dR}}(U)\to H^k(U;{\mathbb{R}})$。下面分四步由局部拼合证明 $\mathcal{I}^*_M$ 为同构。

**第 1 步（好覆盖与凸开集基例）**：赋予 $M$ 任意黎曼度规（第 4.1 节）。由 Whitehead 测地凸邻域定理，每点存在任意小的测地凸开邻域，且有限个测地凸球的非空交仍测地凸（从而微分同胚于 ${\mathbb{R}}^n$ 且可缩）。由第二可数性，$M$ 存在可数**好覆盖**（good cover）$\mathcal{U}=\{U_\alpha\}$，其每个非空有限交均微分同胚于 ${\mathbb{R}}^n$。对任意凸开集 $U\cong{\mathbb{R}}^n$，当 $k>0$ 时由 Poincaré 引理（第 3.3 节）与同伦不变性有 $H^k_{\mathrm{dR}}(U)=0=H^k(U;{\mathbb{R}})$；当 $k=0$ 时二者均为常函数空间 ${\mathbb{R}}$，且 $\mathcal{I}^0_U(1)(\sigma_0)=1$，故 $\mathcal{I}^*_U$ 是同构。

**第 2 步（Mayer–Vietoris 粘合步）**：若开集 $U=V\cup W$ 满足 $\mathcal{I}^*_V,\mathcal{I}^*_W,\mathcal{I}^*_{V\cap W}$ 均为同构。de Rham 上同调（借光滑单位分解，第 3.3 节）与光滑奇异上同调（借小链等价 $C_*^{\mathrm{sm}}(V)+C_*^{\mathrm{sm}}(W)\simeq C_*^{\mathrm{sm}}(U)$）均满足 Mayer–Vietoris 长正合列，且积分映射 $\mathcal{I}$ 在两序列间诱导出（至多差符号的）交换梯图（对连接同态 $\delta$，将 $V\cap W$ 上闭形式 $\eta$ 借从属于 $\{V,W\}$ 的光滑单位分解 $\{\rho_V,\rho_W\}$ 写为 $\eta = (\rho_W\eta) - (-\rho_V\eta)$，与上链层拆分严格匹配）。应用五引理立知 $\mathcal{I}^*_U$ 是同构。

**第 3 步（好覆盖的有限并）**：设 $U=U_1\cup\cdots\cup U_m$ 为好覆盖中有限个开集之并（或有限个非空有限交之并），对 $m$ 施数学归纳法：$m=1$ 已由第 1 步证毕；若对 $m-1$ 成立，令 $V=U_1\cup\cdots\cup U_{m-1}$、$W=U_m$，则 $V\cap W = \bigcup_{j=1}^{m-1}(U_j\cap U_m)$ 仍是 $m-1$ 个可缩交集之并，故 $\mathcal{I}^*_{V\cap W}$ 与 $\mathcal{I}^*_V$ 均由归纳假设同构，再由第 2 步得 $\mathcal{I}^*_U$ 同构。特别地，对任意紧致光滑流形已证毕。

**第 4 步（一般非紧流形的奇偶不交化）**：在非紧流形 $M$ 上，借单位分解构造光滑真耗尽函数 $f\colon M\to[0,\infty)$（每个 $f^{-1}([a,b])$ 均紧致）。对每个整数 $m\ge 0$，紧片 $A_m\coloneqq f^{-1}([m,m+1])$ 可被好覆盖 $\mathcal{U}$ 中有限个含于开条带 $f^{-1}(m-\frac{1}{3}, m+\frac{4}{3})$ 内的开集覆盖，记该有限并为 $W_m$。构造两个开集：

$$
V_{\mathrm{even}} \coloneqq \bigsqcup_{k=0}^\infty W_{2k},
  \qquad
  V_{\mathrm{odd}} \coloneqq \bigsqcup_{k=0}^\infty W_{2k+1}.
$$

因同奇偶的 $W_m$ 落入互不相交的函数值区间，上述均为*两两不交并*；两种上同调均将不交并变为直积 $\prod_k$，结合第 3 步立知 $\mathcal{I}^*_{V_{\mathrm{even}}}$ 与 $\mathcal{I}^*_{V_{\mathrm{odd}}}$ 均为同构。进一步，交叉项

$$
V_{\mathrm{even}} \cap V_{\mathrm{odd}}
  = \bigsqcup_{m=0}^\infty (W_m \cap W_{m+1})
$$

亦为两两不交并（因 $W_m\cap W_{m+1}\subseteq f^{-1}(m+\frac{2}{3}, m+\frac{4}{3})$ 两两不交），且每块 $W_m\cap W_{m+1}$ 是有限个好覆盖交集之并，故由第 3 步知 $\mathcal{I}^*_{V_{\mathrm{even}}\cap V_{\mathrm{odd}}}$ 亦为同构。最后因 $M = V_{\mathrm{even}}\cup V_{\mathrm{odd}}$，再施一次第 2 步五引理即证 $\mathcal{I}^*_M$ 是同构。 $\blacksquare$

## 10.3 定向流形基本类、Poincaré 对偶与向量丛 Thom 同构

设 $M$ 为 $n$ 维拓扑流形（Hausdorff 且每点有同胚于 ${\mathbb{R}}^n$ 的开邻域；无边紧流形称为**闭流形**）。对任意 $x\in M$ 与含 $x$ 的欧氏坐标开邻域 $U\cong{\mathbb{R}}^n$，由切除定理得**局部同调群**

$$
H_i(M,M\setminus\{x\};R)\cong H_i({\mathbb{R}}^n,{\mathbb{R}}^n\setminus\{0\};R)\cong\tilde H_{i-1}(S^{n-1};R)\cong
  \begin{cases}
    R, & i=n,\\
    0, & i\ne n.
  \end{cases}
$$

为简洁起见，常记 $H_i(M\mid A;R)=H_i(M,M\setminus A;R)$。

> [!NOTE] 定义 10.12（流形定向与基本类）
> 设 $R$ 为交换幺环。流形 $M$ 在 $x$ 处的**局部 $R$-定向**是指 $H_n(M\mid x;R)\cong R$ 的一个生成元（即与 $R$ 中可逆元对应的元素）$\mu_x$。流形 $M$ 的一个**整体 $R$-定向**是指逐点选取 $x\mapsto\mu_x$，满足局部相容条件：每点 $x\in M$ 有坐标开球 $B\ni x$ 及生成元 $\mu_B\in H_n(M\mid B;R)$，使一切 $y\in B$ 处的 $\mu_y$ 均为 $\mu_B$ 在包含诱导同态 $H_n(M\mid B;R)\to H_n(M\mid y;R)$ 下的像。当 $R={\mathbb{Z}}$ 时简称为定向。若 $M$ 为闭 $n$-流形，称类 $[M]\in H_n(M;R)$ 为**基本类**（fundamental class），若其对每一点 $x\in M$ 映为 $H_n(M\mid x;R)$ 的生成元 $\mu_x$。

令 $\tilde M=\{\mu_x:x\in M,\;\mu_x\text{ 为 }H_n(M\mid x;{\mathbb{Z}})\text{ 的生成元}\}$，以 $U(\mu_B)=\{\mu_y:y\in B,\;\mu_B\mapsto\mu_y\}$ 为基赋予拓扑，即得 $2$ 叶**定向覆叠** $\tilde M\to M$。连通流形 $M$ 可定向当且仅当 $\tilde M$ 有两个连通分支（特别地，任意单连通流形均可定向，且任意流形均 ${\mathbb{Z}}/2$-可定向）。

> [!IMPORTANT] 定理 10.13（基本类存在唯一性）
> 设 $M$ 为连通 $n$-流形，$R$ 为交换幺环。
>
> 1. 对任意紧子集 $A\subseteq M$，有 $H_i(M\mid A;R)=0$（$i>n$）；且若 $M$ 已给 $R$-定向 $\{x\mapsto\mu_x\}$，则存在唯一类 $\mu_A\in H_n(M\mid A;R)$ 在一切 $x\in A$ 处映为 $\mu_x$。
> 2. 若 $M$ 为闭连通 $n$-流形，则 $H_i(M;R)=0$（$i>n$）；当 $M$ 为 $R$-可定向时，$H_n(M;R)\xrightarrow{\sim} H_n(M\mid x;R)\cong R$ 为同构，故存在与定向相容的唯一基本类 $[M]\in H_n(M;R)$；当 $M$ 非 ${\mathbb{Z}}$-可定向时，$H_n(M;{\mathbb{Z}})=0$ 而 $H_n(M;{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2$。

**证明.** (2) 只需对 (1) 取 $A=M$（若 $M$ 不可定向，连通定向覆叠强制任意截面的值在 $R$ 中满足 $2r=0$）。证 (1) 只需沿紧子集结构分四步归纳：

- **拼合步**：若结论对紧集 $A,B$ 及 $A\cap B$ 成立，由相对 Mayer–Vietoris 序列
  
$$
0\to H_n(M\mid A\cup B)\xrightarrow{\Phi} H_n(M\mid A)\oplus H_n(M\mid B)\xrightarrow{\Psi} H_n(M\mid A\cap B)
$$

  （左端零项来自 $H_{n+1}(M\mid A\cap B)=0$），且高维 $i>n$ 项夹在零群间故消失；对局部相容截面，$\mu_A$ 与 $\mu_B$ 在 $A\cap B$ 处必均映为唯一的 $\mu_{A\cap B}$，故 $(\mu_A,-\mu_B)\in\operatorname{ker}\Psi=\operatorname{im}\Phi$，存在唯一 $\mu_{A\cup B}$ 映至二者。
- **有限图卡覆盖归约**：紧集 $A$ 可表为有限个各自落入欧氏图卡 ${\mathbb{R}}^n\subseteq M$ 内的紧集之并 $A_1\cup\cdots\cup A_m$，对 $m$ 归纳结合拼合步即归结到 $A\subseteq{\mathbb{R}}^n\subseteq M$。
- **有限凸集并**：若 $A\subseteq{\mathbb{R}}^n$ 紧凸，切除得 $H_i(M\mid A)\cong H_i({\mathbb{R}}^n\mid A)\xrightarrow{\sim} H_i({\mathbb{R}}^n\mid x)$（因 ${\mathbb{R}}^n\setminus A$ 与 ${\mathbb{R}}^n\setminus\{x\}$ 均形变收缩至大球面），结论平凡；对有限凸紧集并再由拼合步归纳成立。
- **任意紧集 $A\subseteq{\mathbb{R}}^n$**：任取相对闭链 $z\in C_i({\mathbb{R}}^n,{\mathbb{R}}^n\setminus A)$，$\partial z$ 的紧支集距 $A$ 有正距离 $\delta>0$；用有限个半径小于 $\delta$ 的闭球覆盖 $A$ 并记其为 $K$，则 $z$ 决定 $\alpha_K\in H_i(M\mid K)$ 映至 $[z]$。当 $i>n$ 时由上步 $\alpha_K=0$ 故 $[z]=0$；当 $i=n$ 时若 $[z]_x=0$（$\forall x\in A$），则每个球上 $\alpha_K$ 均映为零，故 $\alpha_K=0$ 证得唯一性，而存在性直接由包含 $A$ 的单个大球 $B$ 的 $\mu_B$ 限制给出。  $\blacksquare$

为表述 Poincaré 对偶，引入联系上同调与同调的**帽积**（cap product）：对 $\varphi\in C^k(X;R)$ 与奇异 $n$-单纯形 $\sigma:\Delta^n\to X$（$k\le n$），定义 $\varphi\frown\sigma\in C_{n-k}(X;R)$ 为

$$
\varphi\frown\sigma=\varphi\bigl(\sigma\big|_{[v_{n-k},\dots,v_n]}\bigr)\,\sigma\big|_{[v_0,\dots,v_{n-k}]}. \tag{10.8}
$$

直接展开边缘运算可得

$$
\partial(\varphi\frown\sigma)=\varphi\frown\partial\sigma+(-1)^{n-k}(\delta\varphi)\frown\sigma.
$$

由此帽积在同调与上同调上良定义，给出 $R$-双线性映射

$$
\frown:H^k(X;R)\times H_n(X;R)\longrightarrow H_{n-k}(X;R)
$$

及相对形式 $H^k(X,A;R)\times H_n(X,A;R)\to H_{n-k}(X;R)$，且满足三个基本恒等式：

1. 左模结合律：$(\alpha\smile\beta)\frown c=\alpha\frown(\beta\frown c)$；
2. 求值伴随律：$\langle \psi,\varphi\frown c\rangle=\langle\psi\smile\varphi,c\rangle$（$\psi\in H^{n-k},\varphi\in H^k$）；
3. 投影公式：$f_*\bigl((f^*\alpha)\frown c\bigr)=\alpha\frown f_*(c)$。

对于非紧开集 $U\subseteq M$，定义**紧支上同调**为紧集按包含定向的直极限

$$
H^k_c(U;R)=\varinjlim_{K\subseteq U\text{ 紧}} H^k(U,U\setminus K;R).
$$

当 $U=M$ 紧致时，$K=M$ 为最大元，故 $H^k_c(M;R)=H^k(M;R)$。对任意 $R$-定向 $n$-流形 $M$ 的开子集 $U$ 及紧子集 $K\subseteq U$，切除给出 $H_n(U,U\setminus K;R)\cong H_n(M\mid K;R)$，从而由定理 10.13(1) 有唯一局部基本类 $\mu_K\in H_n(U,U\setminus K;R)$。相对帽积 $\alpha\mapsto\alpha\frown\mu_K:H^k(U,U\setminus K;R)\to H_{n-k}(U;R)$ 在 $K\subseteq K'$ 时由投影公式与 $\mu_{K'}\mapsto\mu_K$ 相容，从而诱导极限同态

$$
D_U:H^k_c(U;R)\longrightarrow H_{n-k}(U;R).
$$

> [!IMPORTANT] 定理 10.14（Poincaré 对偶定理）
> 设 $M$ 是 $R$-定向的 $n$ 维拓扑流形。则对任意开集 $U\subseteq M$ 与一切 $k\in{\mathbb{Z}}$，映射 $D_U:H^k_c(U;R)\to H_{n-k}(U;R)$ 是同构。特别地，若 $M$ 为闭 $R$-定向 $n$-流形，基本类为 $[M]\in H_n(M;R)$，则
>
> $$
> D_M:H^k(M;R)\xrightarrow{\;\sim\;} H_{n-k}(M;R),\qquad D_M(\alpha)=\alpha\frown[M] \tag{10.9}
> $$
>
> 对一切 $k\in{\mathbb{Z}}$ 均为同构。

**证明.** 对开集 $U\subseteq M$ 沿开覆盖作 Mayer–Vietoris 归纳，分五步完成：

**第 1 步（$U\cong{\mathbb{R}}^n$）**：闭球 $B_r\subseteq{\mathbb{R}}^n$ 共尾，故 $H^k_c({\mathbb{R}}^n;R)\cong H^k({\mathbb{R}}^n,{\mathbb{R}}^n\setminus\{0\};R)$ 在 $k=n$ 时为 $R$，其余维数为 $0$；这与 $H_{n-k}({\mathbb{R}}^n;R)$ 吻合。当 $k=n$ 时，对任意 $\alpha\in H^n({\mathbb{R}}^n,{\mathbb{R}}^n\setminus B_r;R)$，由求值伴随律 $\langle 1,\alpha\frown\mu_{B_r}\rangle=\langle 1\smile\alpha,\mu_{B_r}\rangle=\langle\alpha,\mu_{B_r}\rangle$。因为 $H_n({\mathbb{R}}^n,{\mathbb{R}}^n\setminus B_r;R)\cong R\cdot\mu_{B_r}$ 自由，$h:H^n({\mathbb{R}}^n,{\mathbb{R}}^n\setminus B_r;R)\xrightarrow{\sim}\operatorname{Hom}_R(R\cdot\mu_{B_r},R)$ 为同构，故 $\alpha\mapsto\alpha\frown\mu_{B_r}$ 为同构，从而 $D_{{\mathbb{R}}^n}$ 是同构。

**第 2 步**（Mayer–Vietoris 粘合步）：设 $U=V\cup W$（$V,W$ 开），假设 $D_V,D_W,D_{V\cap W}$ 均为同构。对紧集 $K\subseteq V$ 与 $L\subseteq W$，相对上同调 Mayer–Vietoris 序列取关于 $(K,L)$ 的直极限（直极限在阿贝尔群范畴中正合）得紧支上同调的长正合列，并与同调 Mayer–Vietoris 序列构成（至多差符号的）交换梯图：

```mermaid
flowchart LR
    n0_0["H^k_c(V\cap W)"]
    n0_1["H^k_c(V)⊕ H^k_c(W)"]
    n0_2["H^k_c(U)"]
    n0_3["H^k+1_c(V\cap W)"]
    n1_0["H_n-k(V\cap W)"]
    n1_1["H_n-k(V)⊕ H_n-k(W)"]
    n1_2["H_n-k(U)"]
    n1_3["H_n-k-1(V\cap W)"]
    n0_0 --> n0_1
    n0_0 -->|"D_V\cap W"| n1_0
    n0_1 --> n0_2
    n0_1 -->|"D_V⊕ D_W"| n1_1
    n0_2 -->|"δ"| n0_3
    n0_2 -->|"D_U"| n1_2
    n0_3 -->|"D_V\cap W"| n1_3
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 -->|"\partial_*"| n1_3
```

由前两个方格来自帽积投影公式（精确交换）及末格由上链层 $\partial(\varphi\frown\sigma)$ 验证（交换至多差符号 $(-1)^k$），应用五引理（卷一·第 10 章）即得 $D_U$ 为同构。

**第 3 步（${\mathbb{R}}^n$ 中任意开集）**：若 $U$ 为有限个凸开集 $V_1,\dots,V_m\subseteq{\mathbb{R}}^n$ 之并，因凸集之交仍凸（同胚于 ${\mathbb{R}}^n$），对 $m$ 归纳结合第 1、2 步知 $D_U$ 同构。对一般开集 $U\subseteq{\mathbb{R}}^n$，将 $U$ 写为可数个开球 $B_1,B_2,\dots$ 之并，令 $U_m=B_1\cup\cdots\cup B_m$，则 $U_1\subseteq U_2\subseteq\cdots$ 递增并覆盖 $U$。因任意紧子集与奇异链均落入某 $U_m$，有 $H^k_c(U)\cong\varinjlim H^k_c(U_m)$ 与 $H_{n-k}(U)\cong\varinjlim H_{n-k}(U_m)$，故 $D_U=\varinjlim D_{U_m}$ 为同构。

**第 4 步（有限个图卡之并）**：若 $U=U_1\cup\cdots\cup U_m$（每个 $U_j\cong{\mathbb{R}}^n$），对 $m$ 归纳：记 $V=U_1\cup\cdots\cup U_{m-1}, W=U_m$，则 $V\cap W$ 是 $W\cong{\mathbb{R}}^n$ 的开子集，故 $D_{V\cap W}$ 由第 3 步同构，$D_W$ 由第 1 步同构，$D_V$ 由归纳假设同构；由第 2 步得 $D_U$ 同构。特别地，任意闭流形 $M$ 可被有限个图卡覆盖，证毕。

**第 5 步（一般非紧流形）**：对按包含偏序的全体满足 $D_U$ 同构的开子集族应用 Zorn 引理（链的并由紧支直极限保持同构），若极大开集 $U\ne M$，取含 $x\in M\setminus U$ 的图卡 $W\cong{\mathbb{R}}^n$，因 $U\cap W\subseteq W$ 由第 3 步同构，第 2 步给出 $U\cup W$ 亦满足条件，矛盾。故 $U=M$。 $\blacksquare$

> [!IMPORTANT] 推论 10.15（奇数维流形示性数与射影空间上同调环）
> 1. 任意奇数维闭流形 $M^{2m+1}$（无论是否可定向）满足 $\chi(M)=0$。
> 2. 复射影空间与实射影空间的上同调环分别为截断多项式环：
>
> $$
> \begin{aligned}
> H^*({\mathbb{CP}}^n;{\mathbb{Z}}) &\cong {\mathbb{Z}}[\alpha]/(\alpha^{n+1}) \quad (|\alpha|=2),\\
>     H^*({\mathbb{RP}}^n;{\mathbb{Z}}/2) &\cong {\mathbb{Z}}/2[\beta]/(\beta^{n+1}) \quad (|\beta|=1).
> \end{aligned}
> $$

**证明.** (1) 取系数域 $R={\mathbb{Z}}/2$，则任意闭流形均 ${\mathbb{Z}}/2$-可定向。由 UCT 与定理 10.14，各维 $\mathbb{F}_2$-Betti 数满足 $b_k(M;\mathbb{F}_2)=\dim_{\mathbb{F}_2} H^k(M;{\mathbb{Z}}/2)=\dim_{\mathbb{F}_2} H_{2m+1-k}(M;{\mathbb{Z}}/2)=b_{2m+1-k}(M;\mathbb{F}_2)$。于是

$$
\chi(M)=\sum_{k=0}^{2m+1}(-1)^k b_k(M;\mathbb{F}_2)=\sum_{k=0}^{m}\bigl((-1)^k+(-1)^{2m+1-k}\bigr)b_k(M;\mathbb{F}_2)=0.
$$

(2) 对 ${\mathbb{CP}}^n$ 沿 $n$ 归纳，$n=0,1$ 显然。设对 ${\mathbb{CP}}^{n-1}$ 成立。包含 $i:{\mathbb{CP}}^{n-1}\hookrightarrow{\mathbb{CP}}^n$ 在 $2(n-1)$ 维以下为胞腔同构，故对生成元 $\alpha\in H^2({\mathbb{CP}}^n;{\mathbb{Z}})$，其幂 $\alpha^k$（$0\le k\le n-1$）生成 $H^{2k}({\mathbb{CP}}^n;{\mathbb{Z}})\cong{\mathbb{Z}}$。为证 $\alpha^n=\alpha\smile\alpha^{n-1}$ 生成 $H^{2n}({\mathbb{CP}}^n;{\mathbb{Z}})\cong{\mathbb{Z}}$，由定理 10.14 与求值伴随律，对偶配对

$$
H^2({\mathbb{CP}}^n;{\mathbb{Z}})\times H^{2n-2}({\mathbb{CP}}^n;{\mathbb{Z}})\longrightarrow {\mathbb{Z}},\qquad
  (x,y)\longmapsto \langle x\smile y,[{\mathbb{CP}}^n]\rangle=\langle x,y\frown[{\mathbb{CP}}^n]\rangle
$$

是幺模非退化配对（因 $H_2({\mathbb{CP}}^n;{\mathbb{Z}})\cong{\mathbb{Z}}$ 无挠，$D_{{\mathbb{CP}}^n}$ 将生成元 $\alpha^{n-1}$ 映至 $H_2({\mathbb{CP}}^n;{\mathbb{Z}})$ 的生成元，而 $\alpha$ 为其对偶基）。故 $\langle \alpha\smile\alpha^{n-1},[{\mathbb{CP}}^n]\rangle=\pm 1$，表明 $\alpha^n$ 为 $H^{2n}({\mathbb{CP}}^n;{\mathbb{Z}})$ 的生成元。${\mathbb{RP}}^n$ 在 ${\mathbb{Z}}/2$ 系数下的归纳证明完全相同，只需将每步维数步长由 $2$ 改为 $1$。 $\blacksquare$

射影空间的 $\mathbb{F}_2$-上同调环结构（推论 10.15(2)）立即将第 9 章二维的 Borsuk–Ulam 定理推广到任意维数。

> [!IMPORTANT] 定理 10.16（一般 $n$ 维 Borsuk–Ulam 定理）
> 对任意正整数 $n\ge 1$ 与任意连续映射 $g\colon S^n\to{\mathbb{R}}^n$，必存在对径点对 $x,-x\in S^n$ 使得 $g(x)=g(-x)$。等价地，不存在连续奇映射 $f\colon S^n\to S^{n-1}$（即满足 $f(-x)=-f(x)$）。

**证明.** 若 $g(x)\neq g(-x)$ 处处成立，则 $f(x)\coloneqq \frac{g(x)-g(-x)}{\|g(x)-g(-x)\|}$ 为连续奇映射 $S^n\to S^{n-1}$，故两命题等价。当 $n=1$ 时由介值定理显然。设 $n\ge 2$ 且反设存在连续奇映射 $f\colon S^n\to S^{n-1}$。商去对径作用得连续映射 $\bar f\colon{\mathbb{RP}}^n\to{\mathbb{RP}}^{n-1}$。取 $S^n$ 中连接基点 $x_0$ 与 $-x_0$ 的路径 $\gamma$，其投影 $\bar\gamma$ 生成 $H_1({\mathbb{RP}}^n;\mathbb{F}_2)\cong\mathbb{F}_2$。因 $f$ 为奇映射，提升路径 $f\circ\gamma$ 连接 $f(x_0)$ 与 $-f(x_0)$，故其投影 $\bar f\circ\bar\gamma$ 在 $2$-叶覆叠 $S^{n-1}\to{\mathbb{RP}}^{n-1}$ 下对应非平凡叠变换，从而生成 $H_1({\mathbb{RP}}^{n-1};\mathbb{F}_2)\cong\mathbb{F}_2$。即 $\bar f_*\colon H_1({\mathbb{RP}}^n;\mathbb{F}_2)\to H_1({\mathbb{RP}}^{n-1};\mathbb{F}_2)$ 是同构；由域系数万有系数定理对偶，上同调拉回 $\bar f^*\colon H^1({\mathbb{RP}}^{n-1};\mathbb{F}_2)\to H^1({\mathbb{RP}}^n;\mathbb{F}_2)$ 亦为同构。记推论 10.15(2) 中的生成元为 $\alpha\in H^1({\mathbb{RP}}^{n-1};\mathbb{F}_2)$ 与 $\beta\in H^1({\mathbb{RP}}^n;\mathbb{F}_2)$，则 $\bar f^*(\alpha)=\beta$。然而在 $H^*({\mathbb{RP}}^{n-1};\mathbb{F}_2)$ 中 $\alpha^n=0$，而 $\bar f^*$ 为环同态，故

$$
\beta^n = \bigl(\bar f^*(\alpha)\bigr)^n = \bar f^*(\alpha^n) = 0,
$$

与 $H^n({\mathbb{RP}}^n;\mathbb{F}_2) = \mathbb{F}_2\cdot\beta^n \neq 0$ 矛盾。 $\blacksquare$

直接推论包括经典**火腿三明治定理**：${\mathbb{R}}^n$ 中任意 $n$ 个有限测度可测集可被同一张仿射超平面同时平分体积。

将定理 10.14 的非紧形式应用于带边流形的内部，以及球面内紧子集的补空间，可得 Poincaré 对偶的两个核心衍生形式。

> [!IMPORTANT] 定理 10.17（带边流形的 Poincaré–Lefschetz 对偶定理）
> 设 $M$ 为紧致 $R$-定向带边 $n$-流形，边界 $\partial M$ 具有开领邻域 $\partial M\times[0,1)\subseteq M$。
>
> 1. 存在唯一的**相对基本类** $[M,\partial M]\in H_n(M,\partial M;R)$，其在每内点 $x\in M\setminus\partial M$ 处限制为局部定向生成元 $\mu_x$，且在边缘同态 $\partial_*\colon H_n(M,\partial M;R)\to H_{n-1}(\partial M;R)$ 下满足 $\partial_*[M,\partial M]=[\partial M]$。
> 2. 对一切 $k\in{\mathbb{Z}}$，与 $[M,\partial M]$ 作帽积诱导出两族同构：
>
> $$
> \begin{aligned}
> -\frown[M,\partial M] &\colon H^k(M,\partial M;R) \xrightarrow{\;\sim\;} H_{n-k}(M;R), \\
>     -\frown[M,\partial M] &\colon H^k(M;R) \xrightarrow{\;\sim\;} H_{n-k}(M,\partial M;R).
> \end{aligned} \tag{10.10}
> $$

**证明.** 记内部无边流形为 $\mathring M\coloneqq M\setminus\partial M$。利用边界开领 $\partial M\times[0,1)$，紧集族 $K_\varepsilon\coloneqq M\setminus(\partial M\times[0,\varepsilon))$ 在 $\mathring M$ 中共尾；由形变收缩与切除定理，$(M,\partial M)\simeq(M, M\setminus K_\varepsilon)$，故存在相对基本类 $[M,\partial M]\in H_n(M,\partial M;R)\cong H_n(\mathring M,\mathring M\setminus K_\varepsilon;R)$ 且

$$
H^k_c(\mathring M;R)
  = \varinjlim_{\varepsilon\to 0^+} H^k(\mathring M,\mathring M\setminus K_\varepsilon;R)
  \cong H^k(M,\partial M;R).
$$

又 $\mathring M\hookrightarrow M$ 是同伦等价（沿领部向内推入），故 $H_{n-k}(\mathring M;R)\xrightarrow{\sim} H_{n-k}(M;R)$。将非紧 Poincaré 对偶（定理 10.14）应用于 $\mathring M$，立得式 (10.10) 的第一族同构。

为证第二族同构，将帽积 $-\frown[M,\partial M]$ 与闭边界的 $-\frown[\partial M]$（由 $\partial_*[M,\partial M]=[\partial M]$ 兼容）作用于空间对 $(M,\partial M)$ 的上同调长正合列与同调长正合列之间，构成（至多差符号的）交换梯图：

```mermaid
flowchart LR
    n0_0["H^k(M,\partial M)"]
    n0_1["H^k(M)"]
    n0_2["H^k(\partial M)"]
    n0_3["H^k+1(M,\partial M)"]
    n1_0["H_n-k(M)"]
    n1_1["H_n-k(M,\partial M)"]
    n1_2["H_n-k-1(\partial M)"]
    n1_3["H_n-k-1(M)"]
    n0_0 --> n0_1
    n0_0 -->|"\sim"| n1_0
    n0_1 --> n0_2
    n0_1 --> n1_1
    n0_2 --> n0_3
    n0_2 -->|"\sim"| n1_2
    n0_3 -->|"\sim"| n1_3
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
```

其中第一、四列为已证第一族同构，第三列为闭流形 $\partial M$ 的 Poincaré 对偶同构。由五引理立得中间竖箭头 $H^k(M;R)\xrightarrow{\sim} H_{n-k}(M,\partial M;R)$ 亦为同构。 $\blacksquare$

作为重要应用，若闭定向流形 $M^{4k}$ 是紧定向带边流形 $N^{4k+1}$ 的边界（$M=\partial N$），则上述梯图与杯积自然性立即表明：包含诱导的像 $\operatorname{im}\bigl(i^*\colon H^{2k}(N;{\mathbb{R}})\to H^{2k}(M;{\mathbb{R}})\bigr)$ 是 $M$ 上非退化相交型的半维数自正交子空间，迫使符号差 $\sigma(M)=0$——这将在第 19 章作为符号差为定向配边不变量的核心拓扑依据。

> [!IMPORTANT] 定理 10.18（Alexander 对偶定理与 Jordan–Brouwer 分离定理）
> 1. **Alexander 对偶定理**：设 $K\subsetneq S^n$ 为非空紧致局部可缩子空间（例如紧致嵌入子流形或有限 CW 子复形）。则对一切 $k\in{\mathbb{Z}}$，存在同构
>
> $$
> \tilde H_k(S^n \setminus K; {\mathbb{Z}}) \cong \tilde H^{n - k - 1}(K; {\mathbb{Z}}). \tag{10.11}
> $$
> 2. **Jordan–Brouwer 分离定理**：对任意 $n\ge 2$ 及任意拓扑嵌入 $h\colon S^{n-1}\hookrightarrow S^n$（或嵌入 ${\mathbb{R}}^n$ 中），补空间 $S^n\setminus h(S^{n-1})$ 恰好有**两个**连通分支，且 $h(S^{n-1})$ 是这两个分支的公共边界（在 ${\mathbb{R}}^n$ 中分为有界内部与无界外部；$n=2$ 即经典 **Jordan 曲线定理**）。

**证明.** (1) 对开定向 $n$-流形 $S^n\setminus K$ 应用非紧 Poincaré 对偶（定理 10.14），得 $H_{n-j}(S^n\setminus K;{\mathbb{Z}})\xleftarrow{\sim} H^j_c(S^n\setminus K;{\mathbb{Z}})$。任何紧子集 $L\subseteq S^n\setminus K$ 的补集 $U\coloneqq S^n\setminus L$ 均为 $K$ 在 $S^n$ 中的开邻域。对空间对 $(S^n, U)$ 切除闭集 $K\subset U$，得同构 $H^j(S^n\setminus K, U\setminus K;{\mathbb{Z}})\xrightarrow{\sim} H^j(S^n, U;{\mathbb{Z}})$；对所有 $U\supset K$ 取直极限即得

$$
H_{n-j}(S^n\setminus K;{\mathbb{Z}}) \cong \varinjlim_{U\supset K} H^j(S^n, U;{\mathbb{Z}}).
$$

在 $(S^n, U)$（$U\subsetneq S^n$）的约化上同调长正合列 $\tilde H^{j-1}(S^n)\to\tilde H^{j-1}(U)\xrightarrow{\delta} H^j(S^n,U)\to\tilde H^j(S^n)$ 中：当 $1\le j\le n-1$ 时两端均零，故 $\tilde H^{j-1}(U)\xrightarrow{\sim} H^j(S^n,U)$；当 $j=n$ 时，取点 $x_0\in S^n\setminus U$，由 $H^n(S^n,S^n\setminus\{x_0\})\xrightarrow{\sim} H^n(S^n)\cong{\mathbb{Z}}$ 分解通过 $H^n(S^n,U)$ 知 $H^n(S^n,U)\twoheadrightarrow{\mathbb{Z}}$ 满射且核为 $\tilde H^{n-1}(U)$，其在对偶下与增广映射 $H_0(S^n\setminus K)\twoheadrightarrow{\mathbb{Z}}$ 相容，从而 $\tilde H_0(S^n\setminus K;{\mathbb{Z}})\cong\varinjlim_{U\supset K}\tilde H^{n-1}(U;{\mathbb{Z}})$；当 $j=0$ 时两边均为零。由于 $K$ 紧致局部可缩（存在趋近于 $K$ 的邻域系满足 $\varinjlim_{U\supset K}\tilde H^m(U;{\mathbb{Z}})\cong\tilde H^m(K;{\mathbb{Z}})$），置 $k=n-j$ 即证式 (10.11)。

(2) 先对任意嵌入圆盘 $h\colon D^m\hookrightarrow S^n$ 应用式 (10.11)：因 $D^m$ 可缩，故 $\tilde H_i(S^n\setminus h(D^m);{\mathbb{Z}})\cong\tilde H^{n-i-1}(D^m;{\mathbb{Z}})=0$，特别地 $S^n\setminus h(D^m)$ 连通。现设 $K=h(S^{n-1})\subset S^n$，式 (10.11) 给出

$$
\tilde H_0(S^n\setminus K;{\mathbb{Z}}) \cong \tilde H^{n-1}(S^{n-1};{\mathbb{Z}}) \cong {\mathbb{Z}},
$$

故 $S^n\setminus K$ 恰有两个连通分支 $U_1, U_2$。最后证 $K = \partial U_1 = \partial U_2$：显然 $\partial U_i\subseteq K$；反之任取 $p\in K$ 及 $p$ 在 $S^n$ 中的开邻域 $V$，在 $S^{n-1}$ 中取含 $h^{-1}(p)$ 的小开盘 $D$ 使 $h(D)\subseteq V$。剩余部分 $K'\coloneqq h(S^{n-1}\setminus D)\cong D^{n-1}$ 满足 $S^n\setminus K'$ 连通，故可在 $S^n\setminus K'$ 中用道路连接 $U_1$ 与 $U_2$ 中的两点；该道路必在 $K\setminus K' = h(D)\subseteq V$ 内穿出 $U_1$ 与 $U_2$，从而 $V$ 同时与 $U_1, U_2$ 相交，即 $p\in\overline{U_1}\cap\overline{U_2}$。 $\blacksquare$

同样由 Alexander 对偶立即可得：任意闭不可定向 $(n-1)$-流形（如 ${\mathbb{RP}}^2$ 或 Klein 瓶之于 ${\mathbb{R}}^3$）均不能拓扑嵌入 ${\mathbb{R}}^n$（否则其 $H^{n-1}(K;{\mathbb{Z}})$ 含 $2$-挠，迫使 $\tilde H_0(S^n\setminus K;{\mathbb{Z}})$ 含挠，与约化 $0$-维同调必为自由阿贝尔群矛盾）。

作为 Poincaré 对偶向纤维丛的自然推广，考察流形（或仿紧空间）$M$ 上的实秩 $r$ 向量丛 $\pi:E\to M$，记零截面 $s_0:M\hookrightarrow E$，去零空间 $E_0=E\setminus s_0(M)$，纤维 $E_x=\pi^{-1}(x)\cong{\mathbb{R}}^r$。称 $E$ 为**$R$-定向向量丛**，若对每点 $x\in M$ 选取纤维相对上同调 $H^r(E_x,E_x\setminus\{0\};R)\cong R$ 的生成元 $u_x$，使得在任意局部平凡化 $\pi^{-1}(U)\cong U\times{\mathbb{R}}^r$ 下 $u_x$ 来自常数生成元 $1\times u_0\in H^r(U\times({\mathbb{R}}^r,{\mathbb{R}}^r\setminus\{0\});R)$（等价于转移函数落入 $\mathrm{GL}^+_r({\mathbb{R}})$ 当 $R={\mathbb{Z}}$；而对 $R={\mathbb{Z}}/2$ 任何向量丛皆可定向）。

> [!IMPORTANT] 定理 10.19（Thom 同构定理与 Euler 类）
> 设 $\pi:E\to M$ 为实秩 $r$ 的 $R$-定向向量丛（$M$ 具有限平凡化开覆盖，如紧流形）。
>
> 1. 存在唯一的**Thom 类** $u_E\in H^r(E,E_0;R)$，其在每根纤维上的限制 $i_x^*(u_E)\in H^r(E_x,E_x\setminus\{0\};R)$ 恰为给定定向生成元 $u_x$（且对 $k<r$ 有 $H^k(E,E_0;R)=0$）。
> 2. **Thom 同构**：对一切 $k\ge 0$，由相对杯积定义的映射
>
> $$
> \Phi:H^k(M;R)\xrightarrow{\;\sim\;} H^{k+r}(E,E_0;R),\qquad \Phi(\alpha)=\pi^*(\alpha)\smile u_E
> $$
>
>   是群同构。
> 3. 记包含 $j:(E,\emptyset)\to(E,E_0)$，定义向量丛 $E$ 的**Euler 类**为
>
> $$
> e(E)=s_0^*\bigl(j^*(u_E)\bigr)\in H^r(M;R).
> $$
>
>   若 $E$ 存在处处非零的连续截面 $s:M\to E_0$，则 $e(E)=0$。

**证明.** (1)–(2) 当 $E=U\times{\mathbb{R}}^r$ 为平凡丛时，相对 Künneth 公式（因 $H^*({\mathbb{R}}^r,{\mathbb{R}}^r\setminus\{0\};R)$ 仅在 $r$ 维为自由模 $R\cdot u_0$）直接给出同构 $H^k(U;R)\xrightarrow{\sim} H^{k+r}(U\times{\mathbb{R}}^r,U\times({\mathbb{R}}^r\setminus\{0\});R)$，$\alpha\mapsto\alpha\times u_0=\pi^*(\alpha)\smile p_2^*(u_0)$；故 $u_E=p_2^*(u_0)$ 存在唯一且 $H^k(E,E_0;R)=0$（$k<r$）。

一般地，设 $E|_U$ 与 $E|_V$ 以及 $E|_{U\cap V}$ 均已满足 (1)–(2)，其中 $E_U=\pi^{-1}(U), E_{U,0}=E_U\cap E_0$。考察相对上同调 Mayer–Vietoris 序列在 $r$ 维处的片段：

$$
\begin{gathered}
0=H^{r-1}(E_{U\cap V},E_{U\cap V,0})
  \to H^r(E_{U\cup V},E_{U\cup V,0})\\
  \to H^r(E_U,E_{U,0})\oplus H^r(E_V,E_{V,0})
  \to H^r(E_{U\cap V},E_{U\cap V,0}).
\end{gathered}
$$

由唯一性，$u_{E|_U}$ 与 $u_{E|_V}$ 在 $E_{U\cap V}$ 上的限制均等于 $u_{E|_{U\cap V}}$，故必粘合为唯一的 $u_{E|_{U\cup V}}\in H^r(E_{U\cup V},E_{U\cup V,0};R)$，且 $k<r$ 处夹零消失。再将 $\Phi(\alpha)=\pi^*(\alpha)\smile u_E$ 作用在 $M=U\cup V$ 与 $(E_{U\cup V},E_{U\cup V,0})$ 的 Mayer–Vietoris 序列梯图上，由相对杯积自然性梯图交换，五引理立证 $\Phi$ 在 $U\cup V$ 上亦为同构。沿有限平凡化开覆盖归纳即证毕。

(3) 任意截面 $s:M\to E$ 经纤维线性同伦 $s_t(x)=t s(x)$ 与零截面 $s_0$ 同伦，故 $s_0^*=s^*$。若 $s(M)\subseteq E_0$，则复合 $j\circ s:(M,\emptyset)\to(E,E_0)$ 分解通过 $(E_0,E_0)$，而 $H^r(E_0,E_0;R)=0$，从而 $e(E)=s_0^*j^*(u_E)=s^*j^*(u_E)=0$。 $\blacksquare$

Euler 类 $e(E)$ 是阻碍向量丛存在无零点截面的第一拓扑不变量，将在第 16 章中作为示性类体系的核心成员出现，并在该章的 Chern–Weil 理论中与流形曲率 Pfaffian 形式精确对接（Gauss–Bonnet–Chern 定理）。

> [!NOTE] 拓扑对偶与微分分析对偶的跨章贯通
> 在光滑定向 $n$-流形 $M$ 上，第 3 章建立的 de Rham 上同调与本章奇异上同调满足 de Rham 同构 $H^k_\mathrm{dR}(M)\cong H^k(M;{\mathbb{R}})$（定理 10.11）。在此桥梁下，本章两大对偶定理展现出清晰的分析镜像：
>
> - **Poincaré 对偶**：拓扑端由帽积 $D_M(\alpha)=\alpha\frown[M]$ 给出 $H^k_c(M;{\mathbb{R}})\xrightarrow{\sim} H_{n-k}(M;{\mathbb{R}})$；分析端在紧支微分形式 $\Omega^{\bullet}_c(M)$ 上定义 Kronecker 积分配对 $\langle\omega,\eta\rangle_\kappa=\int_M\omega\wedge\eta$，经 Stokes 公式降为非退化配对 $H^k_\mathrm{dR}(M)\times H^{n-k}_{\mathrm{dR},c}(M)\to{\mathbb{R}}$，给出同构 $H^k_\mathrm{dR}(M)\xrightarrow{\sim}\bigl(H^{n-k}_{\mathrm{dR},c}(M)\bigr)^*$。
> - **Thom 同构**：对光滑定向秩 $r$ 向量丛 $\pi:E\to M$，紧支 de Rham 形式的沿纤维积分 $\pi_*:\Omega^{\bullet}_{cv}(E)\to\Omega^{\bullet-r}(M)$ 恰为 Thom 同构 $\Phi(\omega)=\pi^*\omega\wedge u_E$ 的逆映射（其中 $u_E$ 由每根纤维上积分为 $1$ 的闭形式代表）；当 $M$ 为闭流形且 $E=TM$ 时，$\int_M e(TM)=\chi(M)$ 预告了流形曲率积分的拓扑刚性。

## 10.4 几何拓扑镜像：单纯同调、模 2 挠与杯积计算

——

#### 数值与代码镜像：单纯边界矩阵、实数与模 2 Betti 数及环面杯积数值验证

本节用纯 `numpy` 在两个显式二维单纯复形上落实本章全部核心概念：

1. 构造 $3\times 3$ 周期网格三角化的闭环面 $T^2$（$V=9,E=27,F=18$）与 $6$ 顶点最小三角化的实射影平面 ${\mathbb{RP}}^2$（二十面体对径商，$V=6,E=15,F=10$），按全局顶点全序组装整系数边界矩阵 $\partial_1,\partial_2$ 并验证 $\partial_1\partial_2=0$。
2. 分别用实数矩阵秩与 $\mathbb{F}_2$ 上 Gauss 消元计算 Betti 数 $(b_0,b_1,b_2)$，直接观测 ${\mathbb{RP}}^2$ 的 ${\mathbb{Z}}/2$ 挠跳变：$b_1({\mathbb{R}})=0$ 而 $b_1(\mathbb{F}_2)=1$，$b_2({\mathbb{R}})=0$ 而 $b_2(\mathbb{F}_2)=1$。
3. 通过奇异值分解求取 $T^2$ 的整系数基本类 $2$-闭链 $[T^2]\in\operatorname{ker}\partial_2$，构造经纬穿越 $1$-上循环 $\alpha,\beta\in\operatorname{ker}\partial_2^T$，按定义 10.8 的 Alexander–Whitney 顶点序公式 $(\alpha\smile\beta)([v_0,v_1,v_2])=\alpha([v_0,v_1])\beta([v_1,v_2])$ 显式计算杯积求值，验证反对称性与非退化性。

——

```python
import numpy as np

def rank_f2(M):
    A = (M.copy() % 2).astype(int)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] == 1:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c] == 1:
                A[i] ^= A[r]
        r += 1
    return r

def build_boundaries(n_verts, tris):
    pairs = ((0, 1), (0, 2), (1, 2))
    edges = sorted({tuple(sorted((t[i], t[j])))
                    for t in tris for i, j in pairs})
    eidx = {e: i for i, e in enumerate(edges)}
    faces = sorted(tuple(sorted(t)) for t in tris)
    d1 = np.zeros((n_verts, len(edges)), dtype=int)
    for j, (u, v) in enumerate(edges):
        d1[v, j], d1[u, j] = 1, -1
    d2 = np.zeros((len(edges), len(faces)), dtype=int)
    for k, (u, v, w) in enumerate(faces):
        d2[eidx[(v, w)], k] = 1
        d2[eidx[(u, w)], k] = -1
        d2[eidx[(u, v)], k] = 1
    return edges, eidx, faces, d1, d2

def betti_numbers(n_verts, tris):
    res = build_boundaries(n_verts, tris)
    edges, eidx, faces, d1, d2 = res
    assert np.all(d1 @ d2 == 0)
    r1_R = int(np.linalg.matrix_rank(d1.astype(float)))
    r2_R = int(np.linalg.matrix_rank(d2.astype(float)))
    b_R = (n_verts - r1_R, len(edges) - r1_R - r2_R,
           len(faces) - r2_R)
    r1_2, r2_2 = rank_f2(d1), rank_f2(d2)
    b_2 = (n_verts - r1_2, len(edges) - r1_2 - r2_2,
           len(faces) - r2_2)
    return b_R, b_2, edges, eidx, faces, d1, d2

# 1. 构造 3x3 网格三角化的环面 T2 与 6 顶点 RP2
def vid(i, j):
    return 3 * (i % 3) + (j % 3)

tris_T2 = []
for i in range(3):
    for j in range(3):
        a, b = vid(i, j), vid(i + 1, j)
        c, d = vid(i + 1, j + 1), vid(i, j + 1)
        tris_T2.extend([(a, b, c), (a, c, d)])

tris_RP2 = [
    (0,1,2), (0,2,3), (0,3,4), (0,4,5), (0,5,1),
    (1,2,4), (2,3,5), (3,4,1), (4,5,2), (5,1,3),
]

out_T = betti_numbers(9, tris_T2)
bR_T, b2_T, e_T, eidx_T, f_T, d1_T, d2_T = out_T
bR_P, b2_P = betti_numbers(6, tris_RP2)[:2]
print(f'T2 : Betti(R)={bR_T}, Betti(F2)={b2_T}')
print(f'RP2: Betti(R)={bR_P}, Betti(F2)={b2_P}')

# 2. 求 T2 整数基本类 [T2] 并计算 1-上循环杯积
_, _, Vt = np.linalg.svd(d2_T.astype(float))
z = np.round(Vt[-1] / np.min(np.abs(Vt[-1]))).astype(int)
if z[0] < 0:
    z = -z
assert np.all(d2_T @ z == 0) and set(z) == {-1, 1}

alpha = np.zeros(len(e_T), dtype=int)
beta = np.zeros(len(e_T), dtype=int)
for idx, (u, v) in enumerate(e_T):
    iu, ju = divmod(u, 3)
    iv, jv = divmod(v, 3)
    if (iu, iv) == (2, 0): alpha[idx] = 1
    elif (iu, iv) == (0, 2): alpha[idx] = -1
    if (ju, jv) == (2, 0): beta[idx] = 1
    elif (ju, jv) == (0, 2): beta[idx] = -1
assert np.all(d2_T.T @ alpha == 0)
assert np.all(d2_T.T @ beta == 0)

def cup_eval(c1, c2):
    val = 0
    for k, (v0, v1, v2) in enumerate(f_T):
        e01, e12 = eidx_T[(v0, v1)], eidx_T[(v1, v2)]
        val += z[k] * c1[e01] * c2[e12]
    return int(val)

print('<a cup b, [T2]> =', cup_eval(alpha, beta))
print('<b cup a, [T2]> =', cup_eval(beta, alpha))
print('<a cup a, [T2]> =', cup_eval(alpha, alpha))
print('<b cup b, [T2]> =', cup_eval(beta, beta))
```

上述代码实际运行输出如下：

```text
T2 : Betti(R)=(1, 2, 1), Betti(F2)=(1, 2, 1)
RP2: Betti(R)=(1, 0, 0), Betti(F2)=(1, 1, 1)
<a cup b, [T2]> = -1
<b cup a, [T2]> = 1
<a cup a, [T2]> = 0
<b cup b, [T2]> = 0
```

**结果解读**：环面 $T^2$ 无挠且可定向，实数与 $\mathbb{F}_2$ 的 Betti 数均为 $(1,2,1)$（$\chi=0$）；实射影平面 ${\mathbb{RP}}^2$ 在 ${\mathbb{R}}$ 系数下 Betti 数为 $(1,0,0)$（$H_1={\mathbb{Z}}/2$ 在域 ${\mathbb{R}}$ 下消去，$H_2=0$ 因不可定向），切换至 $\mathbb{F}_2$ 后出现 $(1,1,1)$，准确印证万有系数定理式 (10.4) 中 $\operatorname{Tor}_1^{\mathbb{Z}}({\mathbb{Z}}/2,{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2$ 与不可定向流形 ${\mathbb{Z}}/2$-基本类的存在性。在单纯 $T^2$ 上，杯积配对满足 $\langle\alpha\smile\beta,[T^2]\rangle=-1=-\langle\beta\smile\alpha,[T^2]\rangle$ 及 $\langle\alpha\smile\alpha,[T^2]\rangle=\langle\beta\smile\beta,[T^2]\rangle=0$，精确数值印证了外代数结构 $H^*(T^2;{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}[\alpha,\beta]$ 与 Poincaré 对偶的幺模性。

## 本章习题

1. **10.1** **[基础]**  用胞腔同调与万有系数定理（定理 10.7）计算乘积流形 $S^2\times S^3$ 与闭不可定向曲面 $N_k$（$k\ge 1$）的全部整系数同调群 $H_i(-;{\mathbb{Z}})$ 与上同调群 $H^i(-;{\mathbb{Z}})$。
2. **10.2** **[基础]**  应用 Lefschetz 不动点定理（定理 10.6）证明：(a) 任意连续映射 $f:{\mathbb{CP}}^{2m}\to{\mathbb{CP}}^{2m}$ 必有不动点，并构造一个无不动点的连续自映射 $g:{\mathbb{CP}}^{2m+1}\to{\mathbb{CP}}^{2m+1}$；(b) 偶数维球面 $S^{2m}$ 不存在处处非零的连续切向量场（毛球定理）。
3. **10.3** **[进阶]**  利用上同调环结构（推论 10.15）证明：(a) ${\mathbb{CP}}^2$ 不存在定向反转的连续自同伦等价（即对任意连续映射 $f:{\mathbb{CP}}^2\to{\mathbb{CP}}^2$，在 $H^4({\mathbb{CP}}^2;{\mathbb{Z}})$ 上的诱导乘法因子必为非负完全平方数）；(b) 若 $m>n\ge 1$，则任意连续映射 $f:{\mathbb{RP}}^m\to{\mathbb{RP}}^n$ 在一切 $k\ge 1$ 维 ${\mathbb{Z}}/2$-上同调上均诱导零同态。
4. **10.4** **[进阶]**  设 $M$ 为闭连通可定向流形。利用 Poincaré 对偶（定理 10.14）与 UCT 证明：(a) 若 $\dim M=4$ 且 $H_1(M;{\mathbb{Z}})\cong{\mathbb{Z}}^r\oplus T$（$T$ 为有限阿贝尔群），完全确定全部 $H_k(M;{\mathbb{Z}})$ 与 $H^k(M;{\mathbb{Z}})$（用 $r,T$ 及 $b_2(M)$ 表示）；(b) 若 $\dim M=4k+2$，证明杯积配对在 $H^{2k+1}(M;{\mathbb{Q}})$ 上反对称非退化，从而 $b_{2k+1}(M)$ 与 Euler 示性数 $\chi(M)$ 必均为偶数。
5. **10.5** **[挑战]**  （Gysin 长正合列与复射影空间上同调环的独立推导）设 $\pi:E\to M$ 是实秩 $r$ 的 ${\mathbb{Z}}$-定向向量丛，Euler 类为 $e(E)\in H^r(M;{\mathbb{Z}})$，其单位球面丛 $S(E)\subset E_0$ 为 $E_0$ 的形变收缩核。结合空间对 $(E,E_0)$ 的长正合列与 Thom 同构（定理 10.19），推导 **Gysin 长正合列**
  
$$
\cdots\to H^{k-r}(M)\xrightarrow{\;\smile e(E)\;} H^k(M)\xrightarrow{\;\pi^*\;} H^k(S(E))\to H^{k-r+1}(M)\to\cdots,
$$

  并将其应用于 ${\mathbb{CP}}^n$ 上的重言复线丛（实秩 $2$，球面丛为 $S^{2n+1}\to{\mathbb{CP}}^n$），不依赖 Poincaré 对偶独立证明 $H^*({\mathbb{CP}}^n;{\mathbb{Z}})\cong{\mathbb{Z}}[\alpha]/(\alpha^{n+1})$。
6. **10.6** **[编程]**  编写自包含 `numpy` 程序：(a) 在第 10.4 节的 $6$ 顶点单纯 ${\mathbb{RP}}^2$ 上，用 $\mathbb{F}_2$ 行化简求 $1$-上循环空间基并找出非上边缘类 $\alpha\in Z^1({\mathbb{RP}}^2;\mathbb{F}_2)\setminus B^1({\mathbb{RP}}^2;\mathbb{F}_2)$，用 Alexander–Whitney 公式计算 $\langle\alpha\smile\alpha,[{\mathbb{RP}}^2]_2\rangle\bmod 2$，验证其非零；(b) 构造 $3\times 3$ 周期反折网格三角化的 Klein 瓶（$V=9,E=27,F=18$），分别计算实数与 $\mathbb{F}_2$ 系数下的 Betti 数。
