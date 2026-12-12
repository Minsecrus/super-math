# 第 9 章 基本群、覆叠空间与 Seifert–van Kampen 定理

> [!TIP] 用回路的代数不可化约性探测拓扑空洞
> 微分几何用曲率张量刻画局部弯曲，却难以直接判别两个空间是否同胚或同伦等价：将环面 $T^2$ 连续压扁或拉伸，局部曲率剧变，但其一维“贯穿孔洞”的个数保持不变。基本群的构想是以基点 $x_0$ 为起止点发射闭合回路，按定端点连续形变（同伦）分类，再以回路首尾拼接赋予乘法结构。在四类核心标本上，这一代数量立即展现出清晰分层：球面 $S^2$ 上任何回路均可缩成一点，基本群平凡；圆周 $S^1$ 上回路的净缠绕圈数给出 $\pi_1(S^1)\cong{\mathbb{Z}}$；环面 $T^2=S^1\times S^1$ 的经纬回路相互可交换，给出 ${\mathbb{Z}}\oplus{\mathbb{Z}}$；而高维实射影空间 ${\mathbb{RP}}^n$（$n\ge 2$）虽然局部与 $S^n$ 同胚，却因对径粘合存在一条绕两圈方可缩的 $2$-挠回路，$\pi_1({\mathbb{RP}}^n)\cong{\mathbb{Z}}/2$。更深一层，空间的所有连通覆叠空间与其基本群的子群之间存在一一反序对应，使几何展开化为纯粹的群论结构。

## 9.1 道路同伦、基本群与函子性

设 $I=[0,1]$。拓扑空间 $X$ 中的一条**道路**是指连续映射 $f:I\to X$，称 $f(0)$ 与 $f(1)$ 分别为起点与终点。若 $f(0)=f(1)=x_0$，则称 $f$ 为以 $x_0$ 为基点的**回路**（loop）。

> [!NOTE] 定义 9.1（道路同伦与基本群）
> 设 $f_0,f_1:I\to X$ 为具有相同起点 $x_0$ 与终点 $x_1$ 的两条道路。称 $f_0$ 与 $f_1$ **道路同伦**（记作 $f_0\simeq f_1$），若存在连续映射 $F:I\times I\to X$ 满足
>
> $$
> F(s,0)=f_0(s),\quad F(s,1)=f_1(s),\quad F(0,t)=x_0,\quad F(1,t)=x_1
> $$
>
> 对一切 $s,t\in I$ 成立。记 $f$ 所在的道路同伦等价类为 $[f]$。对满足 $f(1)=g(0)$ 的道路 $f,g$，定义拼接道路 $f\cdot g:I\to X$ 与逆道路 $\bar f:I\to X$：
>
> $$
> (f\cdot g)(s)=
>   \begin{cases}
>     f(2s), & 0\le s\le \tfrac{1}{2},\\
>     g(2s-1), & \tfrac{1}{2}\le s\le 1,
>   \end{cases}
>   \qquad \bar f(s)=f(1-s).
> $$
>
> 以 $x_0\in X$ 为基点的全部回路的道路同伦类集合记作 $\pi_1(X,x_0)$，在其上定义乘法 $[f][g]=[f\cdot g]$，称为 $(X,x_0)$ 的**基本群**。

> [!IMPORTANT] 命题 9.2（基本群的群结构与基点变换）
> 1. 道路同伦是等价关系，且拼接运算在同伦类上良定义；$\pi_1(X,x_0)$ 关于 $[f][g]=[f\cdot g]$ 构成群，单位元为常回路 $[c_{x_0}]$，逆元为 $[f]^{-1}=[\bar f]$。
> 2. 设 $h:I\to X$ 是从 $x_0$ 到 $x_1$ 的道路，则基点变换映射
>
> $$
> \beta_h:\pi_1(X,x_1)\longrightarrow \pi_1(X,x_0),\qquad
>     \beta_h([f])=[h\cdot f\cdot \bar h]
> $$
>
>   是群同构，且仅依赖于 $h$ 的道路同伦类 $[h]$。

**证明.** (1) 自反性与对称性分别由常同伦 $F(s,t)=f(s)$ 与逆同伦 $F(s,1-t)$ 给出；传递性由分段拼合 $H(s,t)=F(s,2t)$（$t\le 1/2$）与 $G(s,2t-1)$（$t\ge 1/2$）及闭集粘贴引理给出。若 $f_0\simeq f_1$（经 $f_t$）且 $g_0\simeq g_1$（经 $g_t$），则 $f_t\cdot g_t$ 给出 $f_0\cdot g_0\simeq f_1\cdot g_1$，故乘法良定义。

为验证群公理，注意对任意连续保端映射 $\phi:I\to I$（$\phi(0)=0,\phi(1)=1$），重参数化 $f\circ\phi$ 与 $f$ 经线性同伦 $\phi_t(s)=(1-t)\phi(s)+ts$ 诱导的 $f\circ\phi_t$ 道路同伦。由此：

- 结合律：$f\cdot(g\cdot h)$ 是 $(f\cdot g)\cdot h$ 经分段线性映射 $\phi$（将 $[0,1/2],[1/2,3/4],[3/4,1]$ 分别映到 $[0,1/4],[1/4,1/2],[1/2,1]$）的重参数化，故 $[(f\cdot g)\cdot h]=[f\cdot(g\cdot h)]$。
- 单位元：$f\cdot c_{x_0}$ 是 $f$ 经 $\phi(s)=\min(2s,1)$ 的重参数化，故 $[f][c_{x_0}]=[f]$；同理 $[c_{x_0}][f]=[f]$。
- 逆元：对 $t\in I$ 定义 $f_t(s)=f(\min(s,1-t))$，令 $h_t=f_t\cdot \bar f_t$。则 $h_0=f\cdot\bar f$，$h_1=c_{x_0}\cdot c_{x_0}=c_{x_0}$，且端点恒为 $x_0$，故 $[f][\bar f]=[c_{x_0}]$；以 $\bar f$ 代 $f$ 得 $[\bar f][f]=[c_{x_0}]$。

(2) 对 $[f],[g]\in\pi_1(X,x_1)$，由 $[\bar h\cdot h]=[c_{x_1}]$ 有

$$
\beta_h([f][g])=[h\cdot f\cdot g\cdot\bar h]
  =[h\cdot f\cdot \bar h\cdot h\cdot g\cdot\bar h]
  =\beta_h([f])\beta_h([g]),
$$

故 $\beta_h$ 是同态，且直接验证 $\beta_{\bar h}\circ\beta_h=\mathrm{id}$ 与 $\beta_h\circ\beta_{\bar h}=\mathrm{id}$，因此为同构。 $\blacksquare$

若 $X$ 道路连通，则不同基点处的基本群彼此同构，常简记作 $\pi_1(X)$。若 $X$ 道路连通且 $\pi_1(X)=0$（平凡群），则称 $X$ 为**单连通空间**；此时任意两点间恰有一个道路同伦类（若 $f,g$ 起点终点相同，则 $f\cdot\bar g$ 为回路且同伦于常回路，故 $f\simeq f\cdot\bar g\cdot g\simeq g$）。

设 ${\mathbf{Top}}_*$ 为带基点拓扑空间与保基点连续映射构成的范畴。每个连续映射 $\varphi:(X,x_0)\to(Y,y_0)$ 诱导群同态

$$
\varphi_*:\pi_1(X,x_0)\longrightarrow \pi_1(Y,y_0),\qquad
  \varphi_*([f])=[\varphi\circ f],
$$

满足 $(\psi\circ\varphi)_*=\psi_*\circ\varphi_*$ 与 $(\mathrm{id}_X)_*=\mathrm{id}$，故 $\pi_1:{\mathbf{Top}}_*\to{\mathbf{Grp}}$ 是协变函子。

> [!IMPORTANT] 命题 9.3（同伦等价不变性与积空间公式）
> 1. 若 $\varphi:X\to Y$ 是同伦等价，则对任意 $x_0\in X$，诱导同态 $\varphi_*:\pi_1(X,x_0)\to \pi_1(Y,\varphi(x_0))$ 是群同构。
> 2. 对任意带基点空间 $(X,x_0)$ 与 $(Y,y_0)$，投影诱导同构
>
> $$
> \pi_1(X\times Y,(x_0,y_0))\cong \pi_1(X,x_0)\times \pi_1(Y,y_0).
> $$

**证明.** (1) 先证更一般的引理：若 $H:X\times I\to Y$ 是从 $\varphi_0$ 到 $\varphi_1$ 的自由同伦（不必固定基点），记 $h(t)=H(x_0,t)$ 为基点轨迹，则 $\varphi_{0*}=\beta_h\circ\varphi_{1*}:\pi_1(X,x_0)\to\pi_1(Y,\varphi_0(x_0))$。事实上，对任意回路 $f$ 及 $t\in I$，设 $h_t(s)=h(st)$，则家族 $g_t=h_t\cdot (H_t\circ f)\cdot \bar h_t$ 是以 $\varphi_0(x_0)$ 为固定基点的回路同伦，连接 $g_0=\varphi_0\circ f$（重参数化后）与 $g_1=h\cdot(\varphi_1\circ f)\cdot\bar h$。

现设 $\psi:Y\to X$ 是 $\varphi$ 的同伦逆，即 $\psi\circ\varphi\simeq\mathrm{id}_X$ 且 $\varphi\circ\psi\simeq\mathrm{id}_Y$。令 $y_0=\varphi(x_0), x_1=\psi(y_0)$。由上述引理（取 $\varphi_0=\psi\circ\varphi$，$\varphi_1=\mathrm{id}_X$），存在从 $x_1$ 到 $x_0$ 的道路 $h$ 使 $\psi_*\circ\varphi_*=\beta_h\circ(\mathrm{id}_X)_*=\beta_h:\pi_1(X,x_0)\to\pi_1(X,x_1)$ 为同构，故 $\varphi_*$ 单射且 $\psi_*:\pi_1(Y,y_0)\to\pi_1(X,x_1)$ 满射。同理对 $\varphi\circ\psi\simeq\mathrm{id}_Y$ 在基点 $y_0$ 处应用引理得 $\varphi_*\circ\psi_*$ 为同构，从而 $\psi_*$ 亦单射。既是同构，$\varphi_*=\psi_*^{-1}\circ\beta_h$ 必为同构。

(2) 由积拓扑泛性质，映射 $f:I\to X\times Y$ 连续当且仅当分量 $p_1\circ f,p_2\circ f$ 连续；同伦 $I\times I\to X\times Y$ 亦然。故 $[f]\mapsto([p_1\circ f],[p_2\circ f])$ 为双射且显然保拼接乘法。 $\blacksquare$

直接计算非平凡基本群的第一个基石是圆周 $S^1$，其证明自然引出覆叠提升机制。

> [!NOTE] 定义 9.4（覆叠空间）
> 连续满射 $p:\tilde X\to X$ 称为**覆叠映射**（称 $\tilde X$ 为 $X$ 的**覆叠空间**），若对每一点 $x\in X$，存在 $x$ 的开邻域 $U\subseteq X$，使得 $p^{-1}(U)=\bigsqcup_{\alpha} \tilde U_\alpha$ 为一族两两不相交的开集之并，且对每个 $\alpha$，限制 $p|_{\tilde U_\alpha}:\tilde U_\alpha\to U$ 均为同胚。称这样的开邻域 $U$ 被 $p$ **均匀覆叠**，各 $\tilde U_\alpha$ 称为 $U$ 上方的**叶**（sheet）。

> [!IMPORTANT] 引理 9.5（同伦提升性质）
> 设 $p:\tilde X\to X$ 是覆叠映射，$F:Y\times I\to X$ 是连续映射，$\tilde F_0:Y\times\{0\}\to \tilde X$ 满足 $p\circ\tilde F_0=F|_{Y\times\{0\}}$。则存在唯一的连续映射 $\tilde F:Y\times I\to\tilde X$ 使得 $p\circ\tilde F=F$ 且 $\tilde F|_{Y\times\{0\}}=\tilde F_0$。

**证明.** 先固定 $y_0\in Y$，在某邻域 $N\times I$ 上局部构造提升。对每一点 $(y_0,t)\in\{y_0\}\times I$，取 $F(y_0,t)$ 的均匀覆叠开邻域 $U_t$ 及乘积开邻域 $N_t\times(a_t,b_t)\ni(y_0,t)$ 使 $F(N_t\times(a_t,b_t))\subseteq U_t$。由 $\{y_0\}\times I$ 紧致，可取有限子覆盖并得到 $y_0$ 的开邻域 $N$ 及分划 $0=t_0<t_1<\cdots<t_m=1$，使每个 $F(N\times[t_i,t_{i+1}])\subseteq U_i$，其中 $U_i$ 被均匀覆叠。对 $i$ 归纳：假设 $\tilde F$ 已在 $N\times[0,t_i]$ 上连续定义。取包含 $\tilde F(y_0,t_i)$ 的叶 $\tilde U_i\subseteq p^{-1}(U_i)$。缩小 $N$ 为 $N\cap (\tilde F(\cdot,t_i))^{-1}(\tilde U_i)$（仍含 $y_0$），令 $\tilde F|_{N\times[t_i,t_{i+1}]}=(p|_{\tilde U_i})^{-1}\circ F|_{N\times[t_i,t_{i+1}]}$。有限步后得到 $N\times I$ 上的连续提升 $\tilde F$。

次证 $Y=\mathrm{pt}$ 时的唯一性。设 $\tilde\gamma,\tilde\gamma':I\to\tilde X$ 均为 $\gamma:I\to X$ 的提升且 $\tilde\gamma(0)=\tilde\gamma'(0)$。取分划 $0=t_0<\cdots<t_m=1$ 使 $\gamma([t_i,t_{i+1}])\subseteq U_i$ 均匀覆叠。若已证 $\tilde\gamma=\tilde\gamma'$ 于 $[0,t_i]$，则因 $[t_i,t_{i+1}]$ 连通，像 $\tilde\gamma([t_i,t_{i+1}])$ 与 $\tilde\gamma'([t_i,t_{i+1}])$ 必各自落入 $p^{-1}(U_i)$ 的单个叶中；又二者在 $t_i$ 处相等，故落入同一叶 $\tilde U_i$。由于 $p|_{\tilde U_i}$ 单射，得 $\tilde\gamma=\tilde\gamma'$ 于 $[t_i,t_{i+1}]$，归纳完成。

最后，局部构造出的各 $\tilde F_N:N\times I\to\tilde X$ 在重叠区 $(N\cap N')\times I$ 的每条竖线 $\{y\}\times I$ 上初值同为 $\tilde F_0(y,0)$，由上述唯一性必处处吻合，从而拼成 $Y\times I$ 上唯一的整体连续提升。 $\blacksquare$

取 $Y=\mathrm{pt}$ 得**道路提升唯一存在性**；取 $Y=I$ 并注意常道路的唯一提升必为常道路，即得**定端点道路同伦提升唯一存在性**。

> [!IMPORTANT] 定理 9.6（圆周的基本群）
> 记 $S^1=\{z\in{\mathbb{C}}:|z|=1\}$，基点 $x_0=1$，回路 $\omega_n(s)=e^{2\pi i n s}$（$n\in{\mathbb{Z}}$）。则映射 $\Phi:{\mathbb{Z}}\to\pi_1(S^1,1)$，$n\mapsto[\omega_n]$ 是群同构。

**证明.** 考虑指数映射 $p:{\mathbb{R}}\to S^1$，$p(s)=e^{2\pi i s}$。对 $S^1$ 上任意真开弧 $U$，$p^{-1}(U)$ 为一族长度为 $\operatorname{Length}(U)/(2\pi)<1$ 的不交开区间之并，每段被 $p$ 同胚映至 $U$，故 $p$ 是覆叠映射，且 $p^{-1}(1)={\mathbb{Z}}$。

显然 $\Phi$ 为同态：$\tilde\omega_n(s)=ns$ 是 $\omega_n$ 从 $0$ 出发的提升，且 $\omega_m\cdot\omega_n$ 从 $0$ 出发的提升终点为 $m+n$。对任意回路 $f:I\to S^1$（$f(0)=f(1)=1$），由引理 9.5 存在唯一提升 $\tilde f:I\to{\mathbb{R}}$ 满足 $\tilde f(0)=0$。因 $p(\tilde f(1))=f(1)=1$，存在整数 $n=\tilde f(1)\in{\mathbb{Z}}$。在凸空间 ${\mathbb{R}}$ 中，$\tilde f$ 与 $\tilde\omega_n$ 经线性同伦 $(1-t)\tilde f(s)+t\tilde\omega_n(s)$ 定端点同伦；与 $p$ 复合得 $f\simeq\omega_n$，故 $\Phi$ 满射。

若 $[\omega_m]=[\omega_n]$，则存在以 $1$ 为固定端点的道路同伦 $F:I\times I\to S^1$ 连接 $\omega_m$ 与 $\omega_n$。由引理 9.5，存在唯一提升 $\tilde F:I\times I\to{\mathbb{R}}$ 满足 $\tilde F(0,t)=0$。于是 $\tilde F(\cdot,0)=\tilde\omega_m$，$\tilde F(\cdot,1)=\tilde\omega_n$，且 $t\mapsto\tilde F(1,t)$ 是常道路 $1$ 的提升，必为常数。故 $m=\tilde F(1,0)=\tilde F(1,1)=n$，从而 $\Phi$ 单射。 $\blacksquare$

由命题 9.3 立即得到 $n$ 维环面 $\pi_1(T^n)\cong{\mathbb{Z}}^n$，特别地 $\pi_1(T^2)\cong{\mathbb{Z}}\oplus{\mathbb{Z}}$。定理 9.6 还直接给出三个经典应用：

> [!IMPORTANT] 推论 9.7（代数基本定理、二维 Brouwer 与 Borsuk–Ulam 定理）
> 1. **代数基本定理**：任意非常数复系数多项式 $P(z)=z^n+a_1 z^{n-1}+\cdots+a_n$（$n\ge 1$）在 ${\mathbb{C}}$ 中必有零点（复分析与代数证法另见卷二·第 7 章与卷三·第 8 章）。
> 2. **二维 Brouwer 不动点定理**：任意连续映射 $h:D^2\to D^2$ 必有不动点；此处补全卷一·第 3 章（定理 3.3）所依赖的 $\pi_1(S^1)\cong{\mathbb{Z}}$ 闭环（高维与异路证法另见本卷第 1、3、10 章及卷五·第 9 章）。
> 3. **二维 Borsuk–Ulam 定理**：对任意连续映射 $f:S^2\to{\mathbb{R}}^2$，存在对径点 $x,-x\in S^2$ 使得 $f(x)=f(-x)$。

**证明.** (1) 反设 $P(z)$ 无零点。对每个 $r\ge 0$ 定义 $S^1$ 中基于 $1$ 的回路

$$
f_r(s)=\frac{P(re^{2\pi i s})/P(r)}{|P(re^{2\pi i s})/P(r)|}.
$$

随 $r$ 连续变化，$f_r$ 与常回路 $f_0\equiv 1$ 同伦，故 $[f_r]=0\in\pi_1(S^1,1)$。取充分大的 $r>\max(1,|a_1|+\cdots+|a_n|)$，则 $|z|=r$ 上有 $|z^n|>|a_1 z^{n-1}+\cdots+a_n|$，故 $P_t(z)=z^n+t(a_1 z^{n-1}+\cdots+a_n)$（$t\in I$）在圆周 $|z|=r$ 上无零点。以 $P_t$ 替换 $P$ 给出 $f_r$ 到 $\omega_n(s)=e^{2\pi i n s}$ 的同伦。由定理 9.6，$n[\omega_1]=[\omega_n]=[f_r]=0$，迫使 $n=0$，矛盾。

(2) 反设对一切 $x\in D^2$ 均有 $h(x)\ne x$。作从 $h(x)$ 出发过 $x$ 的射线，记其与 $\partial D^2=S^1$ 的唯一交点为 $r(x)$。则 $r:D^2\to S^1$ 连续且满足 $r\circ i=\mathrm{id}_{S^1}$（$i:S^1\hookrightarrow D^2$ 为包含），即 $r$ 为收缩映射。取基本群函子得 $r_*\circ i_*=\mathrm{id}_{\pi_1(S^1)}$；然 $D^2$ 凸故 $\pi_1(D^2)=0$，导出 $\mathrm{id}_{\mathbb{Z}}$ 分解通过零群，矛盾。

(3) 反设对一切 $x\in S^2$ 有 $f(x)\ne f(-x)$，定义奇映射 $g:S^2\to S^1$ 为 $g(x)=\frac{f(x)-f(-x)}{|f(x)-f(-x)|}$，满足 $g(-x)=-g(x)$。取赤道回路 $\eta(s)=(\cos 2\pi s,\sin 2\pi s,0)$，令 $h=g\circ\eta:I\to S^1$，则对 $s\in[0,1/2]$ 有 $h(s+1/2)=-h(s)$。取 $h$ 到 ${\mathbb{R}}$ 的连续提升 $\tilde h$，于是 $\tilde h(s+1/2)-\tilde h(s)=q(s)/2$，其中 $q(s)$ 取奇整数值且关于 $s\in[0,1/2]$ 连续，故 $q(s)\equiv q$ 为常奇数。于是 $\tilde h(1)-\tilde h(0)=(\tilde h(1)-\tilde h(1/2))+(\tilde h(1/2)-\tilde h(0))=q\ne 0$，表明 $[h]\ne 0\in\pi_1(S^1)$。但赤道 $\eta$ 在 $S^2$ 内经北半球显式收缩至北极点（例如 $H(s,t)=(\cos\tfrac{\pi t}{2}\cos 2\pi s,\cos\tfrac{\pi t}{2}\sin 2\pi s,\sin\tfrac{\pi t}{2})$），故 $h=g\circ\eta$ 在 $S^1$ 中零伦，矛盾。 $\blacksquare$

## 9.2 覆叠空间分类、万有覆叠与拓扑 Galois 对应

本节系统建立覆叠空间的提升判准、万有覆叠构造及覆叠空间与基本群子群的完整分类定理。

> [!IMPORTANT] 命题 9.8（覆叠诱导单射与叶数公式）
> 设 $p:(\tilde X,\tilde x_0)\to(X,x_0)$ 为覆叠映射。
>
> 1. $p_*:\pi_1(\tilde X,\tilde x_0)\to\pi_1(X,x_0)$ 是单射，且其像子群 $H=p_*\pi_1(\tilde X,\tilde x_0)$ 恰由那些从 $\tilde x_0$ 出发的提升仍为回路的 $X$ 中回路同伦类组成。
> 2. 若 $X$ 与 $\tilde X$ 均道路连通，则纤维基数 $|p^{-1}(x_0)|$（即覆叠的**叶数**）等于子群指标 $[\pi_1(X,x_0):H]$。

**证明.** (1) 若 $\tilde f_0$ 是 $\tilde X$ 中基于 $\tilde x_0$ 的回路，且 $f_0=p\circ\tilde f_0$ 经同伦 $f_t$ 缩为常回路 $c_{x_0}$，则由引理 9.5，$f_t$ 唯一提升为以 $\tilde f_0$ 为起点的定端点回路同伦 $\tilde f_t$，终点为常回路 $c_{\tilde x_0}$，故 $[\tilde f_0]=0$，$p_*$ 单射。像的刻画同理直接由同伦提升给出。

(2) 对右陪集 $H[g]\in H\backslash\pi_1(X,x_0)$，取 $g$ 从 $\tilde x_0$ 出发的唯一提升 $\tilde g$，定义 $\Psi(H[g])=\tilde g(1)\in p^{-1}(x_0)$。若 $[h]\in H$，则 $h$ 从 $\tilde x_0$ 出发的提升 $\tilde h$ 是回路，故 $h\cdot g$ 的提升为 $\tilde h\cdot\tilde g$，终点仍为 $\tilde g(1)$，因此 $\Psi$ 良定义。因 $\tilde X$ 道路连通，对任意 $\tilde x\in p^{-1}(x_0)$ 可取道路 $\tilde g$ 连结 $\tilde x_0$ 与 $\tilde x$，则 $g=p\circ\tilde g$ 为回路且 $\Psi(H[g])=\tilde x$，故 $\Psi$ 满射。若 $\Psi(H[g_1])=\Psi(H[g_2])$，则 $\tilde g_1\cdot\overline{\tilde g_2}$ 是 $\tilde X$ 中基于 $\tilde x_0$ 的回路，其投影 $g_1\cdot\bar g_2$ 给出 $[g_1][g_2]^{-1}\in H$，即 $H[g_1]=H[g_2]$，故 $\Psi$ 双射。 $\blacksquare$

称拓扑空间 $Y$ **局部道路连通**，若对每一点 $y\in Y$ 及任意邻域 $U\ni y$，存在道路连通开邻域 $V$ 满足 $y\in V\subseteq U$。覆叠映射作为局部同胚，将局部道路连通性遗传给 $\tilde X$。

> [!IMPORTANT] 定理 9.9（一般映射的提升判准与唯一性）
> 设 $p:(\tilde X,\tilde x_0)\to(X,x_0)$ 为覆叠映射，$f:(Y,y_0)\to(X,x_0)$ 为连续映射。
>
> 1. **存在性**：若 $Y$ 道路连通且局部道路连通，则存在连续提升 $\tilde f:(Y,y_0)\to(\tilde X,\tilde x_0)$（满足 $p\circ\tilde f=f$）当且仅当
>
> $$
> f_*\bigl(\pi_1(Y,y_0)\bigr)\subseteq p_*\bigl(\pi_1(\tilde X,\tilde x_0)\bigr). \tag{9.1}
> $$
> 2. **唯一性**：若 $Y$ 连通，且两个连续提升 $\tilde f_1,\tilde f_2:Y\to\tilde X$ 在至少一点处相等，则 $\tilde f_1=\tilde f_2$ 处处成立。

**证明.** (1) 必要性由 $f_*=p_*\circ\tilde f_*$ 立即得出。证充分性：对任意 $y\in Y$，因 $Y$ 道路连通，取从 $y_0$ 到 $y$ 的道路 $\gamma$，将 $f\circ\gamma$ 从 $\tilde x_0$ 唯一提升为 $\widetilde{f\circ\gamma}$，并定义 $\tilde f(y)=\widetilde{f\circ\gamma}(1)$。若 $\gamma'$ 是另一条从 $y_0$ 到 $y$ 的道路，则 $(f\circ\gamma')\cdot\overline{(f\circ\gamma)}=f\circ(\gamma'\cdot\bar\gamma)$ 是基于 $x_0$ 的回路，其同伦类属于 $f_*\pi_1(Y,y_0)\subseteq p_*\pi_1(\tilde X,\tilde x_0)$。由命题 9.8(1)，该回路从 $\tilde x_0$ 出发的提升是回路；按唯一性，其前半段是 $\widetilde{f\circ\gamma'}$，后半段是 $\overline{\widetilde{f\circ\gamma}}$，故中点重合：$\widetilde{f\circ\gamma'}(1)=\widetilde{f\circ\gamma}(1)$，从而 $\tilde f$ 良定义且满足 $p\circ\tilde f=f$。

为证 $\tilde f$ 在 $y$ 处连续，取 $f(y)$ 的均匀覆叠开邻域 $U$ 及含 $\tilde f(y)$ 的叶 $\tilde U$，使 $p|_{\tilde U}:\tilde U\to U$ 同胚。由 $Y$ 局部道路连通及 $f$ 连续，存在道路连通开邻域 $V\ni y$ 满足 $f(V)\subseteq U$。对任意 $y'\in V$，取固定道路 $\gamma$（$y_0\to y$）接上 $V$ 中道路 $\eta$（$y\to y'$），则 $f\circ(\gamma\cdot\eta)$ 的提升为 $\widetilde{f\circ\gamma}\cdot ((p|_{\tilde U})^{-1}\circ f\circ\eta)$，其终点恰为 $(p|_{\tilde U})^{-1}(f(y'))$。因此 $\tilde f|_V=(p|_{\tilde U})^{-1}\circ f|_V$ 连续。

(2) 令 $A=\{y\in Y:\tilde f_1(y)=\tilde f_2(y)\}$。对任意 $y\in Y$，取 $f(y)$ 的均匀覆叠开邻域 $U$ 及分别含 $\tilde f_1(y),\tilde f_2(y)$ 的叶 $\tilde U_1,\tilde U_2$，再取邻域 $N\ni y$ 使 $\tilde f_i(N)\subseteq\tilde U_i$。若 $y\in A$，则 $\tilde U_1=\tilde U_2$，由 $p|_{\tilde U_1}$ 单射得 $N\subseteq A$；若 $y\notin A$，则 $\tilde U_1\cap\tilde U_2=\emptyset$，故 $N\cap A=\emptyset$。于是 $A$ 在连通空间 $Y$ 中既开又闭且非空，必有 $A=Y$。 $\blacksquare$

若覆叠空间 $\tilde X$ 单连通，则由定理 9.9 它能覆叠 $X$ 的任意其他连通覆叠空间，故称其为 $X$ 的**万有覆叠空间**。万有覆叠的存在需要一项精确的局部拓扑条件：称 $X$ **半局部单连通**，若每一点 $x\in X$ 均有邻域 $U$ 使包含诱导同态 $\pi_1(U,x)\to\pi_1(X,x)$ 为零同态（注意不要求 $U$ 自身单连通，只要求 $U$ 中回路能在整个 $X$ 中缩为一点）。

> [!IMPORTANT] 定理 9.10（万有覆叠与子群覆叠的存在性）
> 设 $X$ 道路连通、局部道路连通且半局部单连通。则对基点 $x_0\in X$ 与任意子群 $H\le \pi_1(X,x_0)$，存在道路连通覆叠空间 $p_H:(X_H,\tilde x_0)\to(X,x_0)$ 满足 $(p_H)_*\pi_1(X_H,\tilde x_0)=H$。特别地，取 $H=\{1\}$ 给出万有覆叠空间 $p:\tilde X\to X$。

**证明.** 先构造 $H=\{1\}$ 时的万有覆叠 $\tilde X$。作为集合，令

$$
\tilde X=\bigl\{[\gamma]\;\big|\;\gamma:I\to X\text{ 是以 }x_0\text{ 为起点的道路}\bigr\},
  \qquad p([\gamma])=\gamma(1).
$$

因 $X$ 道路连通，$p$ 为满射。记 $\mathcal{U}$ 为满足 $\pi_1(U)\to\pi_1(X)$ 平凡的全部道路连通开集 $U\subseteq X$ 之族。若 $V\subseteq U\in\mathcal{U}$ 道路连通开，则 $V\in\mathcal{U}$；由局部道路连通与半局部单连通性，$\mathcal{U}$ 构成 $X$ 的拓扑基。

对任意 $U\in\mathcal{U}$ 与终点 $\gamma(1)\in U$ 的道路 $\gamma$，定义

$$
U_{[\gamma]}=\bigl\{[\gamma\cdot\eta]\;\big|\;\eta\text{ 是 }U\text{ 中以 }\gamma(1)\text{ 为起点的道路}\bigr\}\subseteq\tilde X.
$$

因为 $U$ 道路连通且 $\pi_1(U)\to\pi_1(X)$ 平凡，任意两点间 $U$ 内道路在 $X$ 中彼此同伦，故 $p|_{U_{[\gamma]}}:U_{[\gamma]}\to U$ 为双射。进一步，若 $[\gamma']\in U_{[\gamma]}$（即 $\gamma'\simeq\gamma\cdot\eta$），则易验 $U_{[\gamma']}=U_{[\gamma]}$。由此：(i) 若 $[\gamma'']\in U_{[\gamma]}\cap V_{[\gamma']}$，取 $W\in\mathcal{U}$ 满足 $\gamma''(1)\in W\subseteq U\cap V$，则 $[\gamma'']\in W_{[\gamma'']}\subseteq U_{[\gamma'']}\cap V_{[\gamma'']}=U_{[\gamma]}\cap V_{[\gamma']}$，故 $\{U_{[\gamma]}\}$ 构成 $\tilde X$ 的拓扑基；(ii) 对任一 $V\in\mathcal{U}$ 且 $V\subseteq U$，任取 $[\gamma']\in U_{[\gamma]}$ 使 $\gamma'(1)\in V$，有 $p^{-1}(V)\cap U_{[\gamma]}=V_{[\gamma']}$，故 $p|_{U_{[\gamma]}}:U_{[\gamma]}\to U$ 为同胚；(iii) 固定 $U\in\mathcal{U}$ 时，不同 $U_{[\gamma]}$ 若相交必重合，故它们构成 $p^{-1}(U)$ 的两两不交开叶分划。综上，$p:\tilde X\to X$ 为覆叠映射。

对任意 $[\gamma]\in\tilde X$，截断道路 $\gamma_t(s)=\gamma(st)$ 给出 $\tilde X$ 中从 $\tilde x_0=[c_{x_0}]$ 到 $[\gamma]$ 的连续提升 $t\mapsto[\gamma_t]$，故 $\tilde X$ 道路连通。若回路 $\gamma$（基于 $x_0$）的提升 $t\mapsto[\gamma_t]$ 为回路，则 $[\gamma]=[\gamma_1]=[c_{x_0}]$，即 $[\gamma]=1\in\pi_1(X,x_0)$。由命题 9.8(1)，$p_*\pi_1(\tilde X,\tilde x_0)=\{1\}$，且 $p_*$ 单射，故 $\pi_1(\tilde X,\tilde x_0)=0$。

对一般子群 $H\le\pi_1(X,x_0)$，在 $\tilde X$ 上定义等价关系：$[\gamma]\sim_H[\gamma']$ 当且仅当 $\gamma(1)=\gamma'(1)$ 且 $[\gamma\cdot\bar\gamma']\in H$。因 $H$ 为子群，此为等价关系，且若 $\gamma(1)=\gamma'(1)\in U\in\mathcal{U}$，则 $[\gamma]\sim_H[\gamma']\iff[\gamma\cdot\eta]\sim_H[\gamma'\cdot\eta]$，即两叶 $U_{[\gamma]},U_{[\gamma']}$ 若粘合一点则整叶完全粘合。由此商映射 $q:\tilde X\to X_H=\tilde X/\!\sim_H$ 使诱导投影 $p_H:X_H\to X$ 仍为覆叠映射，且以 $\bar x_0=q([c_{x_0}])$ 为基点时，回路 $\gamma$ 提升至 $X_H$ 闭合并回 $\bar x_0$ 当且仅当 $[\gamma]\sim_H[c_{x_0}]$ 即 $[\gamma]\in H$，故 $(p_H)_*\pi_1(X_H,\bar x_0)=H$。 $\blacksquare$

> [!WARNING] 半局部单连通性的必要性：夏威夷耳环反例
> 定理 9.10 中半局部单连通性不可省去：若 $p:\tilde X\to X$ 为单连通覆叠，则每一点的均匀覆叠邻域 $U$ 均同胚地提升为 $\tilde U\subseteq\tilde X$，$U$ 内任意回路提升到 $\tilde U$ 后在 $\tilde X$ 中可缩，投影回 $X$ 即知 $\pi_1(U)\to\pi_1(X)$ 平凡。
>
> 经典反例是平面上的**夏威夷耳环**（Hawaiian earring）：
>
> $$
> E=\bigcup_{n=1}^{\infty}\Bigl\{(x,y)\in{\mathbb{R}}^2:\bigl(x-\tfrac{1}{n}\bigr)^2+y^2=\tfrac{1}{n^2}\Bigr\}.
> $$
>
> 它紧致、道路连通且局部道路连通，但在原点 $o=(0,0)$ 的任意邻域 $U$ 内都完整包含所有充分小的圆周 $C_n$。对每个 $n$，将其他圆周压回原点的收缩 $r_n:E\to C_n$ 表明 $C_n$ 在 $E$ 中非零伦，因此 $\pi_1(U,o)\to\pi_1(E,o)$ 永不平凡，$E$ 不存在万有覆叠。事实上，由收缩族 $\{r_n\}$ 诱导的同态 $\pi_1(E,o)\to\prod_{n=1}^\infty{\mathbb{Z}}$ 为满射（在区间 $[1-\frac{1}{n},1-\frac{1}{n+1}]$ 上绕 $C_n$ 走 $k_n$ 圈即得连续回路），故 $\pi_1(E,o)$ 不可数（区别于可数圆周花束的可数自由群）。另需注意：夏威夷耳环上的锥 $CE=(E\times I)/(E\times\{0\})$ 可缩，因而半局部单连通，却在底面原点处不满足更强的“局部单连通”条件。

称两个覆叠 $p_1:\tilde X_1\to X$ 与 $p_2:\tilde X_2\to X$ 间的同胚 $\varphi:\tilde X_1\to\tilde X_2$ 为**覆叠同构**，若 $p_2\circ\varphi=p_1$。当 $\tilde X_1=\tilde X_2=\tilde X$ 时，全体覆叠自同构构成**覆叠变换群**（deck transformation group），记作 $G(\tilde X/X)$（或 $\operatorname{Deck}(\tilde X/X)$）。若对纤维 $p^{-1}(x_0)$ 中任意两点 $\tilde x_1,\tilde x_2$，均存在 $\tau\in G(\tilde X/X)$ 满足 $\tau(\tilde x_1)=\tilde x_2$，则称 $p:\tilde X\to X$ 为**正规覆叠**（或 Galois 覆叠）。

> [!IMPORTANT] 定理 9.11（覆叠空间分类定理与拓扑 Galois 对应）
> 设 $X$ 道路连通、局部道路连通且半局部单连通，固定基点 $x_0\in X$。
>
> 1. 映射 $[p:(\tilde X,\tilde x_0)\to(X,x_0)]\mapsto p_*\pi_1(\tilde X,\tilde x_0)$ 给出 $X$ 的带基点连通覆叠同构类与 $\pi_1(X,x_0)$ 的全部子群之间的一一对应；遗忘基点后，给出 $X$ 的连通覆叠同构类与 $\pi_1(X,x_0)$ 的全部子群共轭类之间的一一对应。
> 2. 设 $p:(\tilde X,\tilde x_0)\to(X,x_0)$ 为连通覆叠，$H=p_*\pi_1(\tilde X,\tilde x_0)$，记 $N(H)$ 为 $H$ 在 $\pi_1(X,x_0)$ 中的正规化子。则存在自然群同构
>
> $$
> G(\tilde X/X)\cong N(H)/H.
> $$
>
>   特别地，该覆叠为正规覆叠当且仅当 $H\trianglelefteq \pi_1(X,x_0)$，此时 $G(\tilde X/X)\cong \pi_1(X,x_0)/H$；对万有覆叠有 $G(\tilde X/X)\cong \pi_1(X,x_0)$。

**证明.** (1) 满射性已由定理 9.10 证毕。证带基点单射性：若两个连通覆叠 $p_1:(\tilde X_1,\tilde x_1)\to(X,x_0)$ 与 $p_2:(\tilde X_2,\tilde x_2)\to(X,x_0)$ 具有相同的像子群 $H$，因 $\tilde X_1,\tilde X_2$ 局部道路连通，由定理 9.9(1) 存在提升 $\varphi:(\tilde X_1,\tilde x_1)\to(\tilde X_2,\tilde x_2)$ 满足 $p_2\circ\varphi=p_1$ 及逆方向提升 $\psi:(\tilde X_2,\tilde x_2)\to(\tilde X_1,\tilde x_1)$ 满足 $p_1\circ\psi=p_2$。则 $\psi\circ\varphi$ 是 $p_1$ 自身且固定 $\tilde x_1$ 的提升，由唯一性（定理 9.9(2)）必有 $\psi\circ\varphi=\mathrm{id}_{\tilde X_1}$；同理 $\varphi\circ\psi=\mathrm{id}_{\tilde X_2}$，故 $\varphi$ 为保基点覆叠同构。

关于遗忘基点：若在纤维 $p^{-1}(x_0)$ 中将基点由 $\tilde x_0$ 改为 $\tilde x_1$，取道路 $\tilde\gamma$ 连结 $\tilde x_0$ 至 $\tilde x_1$，令 $\gamma=p\circ\tilde\gamma$（基于 $x_0$ 的回路）。由命题 9.2(2) 得 $p_*\pi_1(\tilde X,\tilde x_1)=[\gamma]^{-1} H[\gamma]$。反之，对任意 $[g]\in\pi_1(X,x_0)$，取 $g$ 从 $\tilde x_0$ 出发的提升终点 $\tilde x_1$，即得共轭子群 $[g]^{-1}H[g]$。因此两个连通覆叠无基点同构当且仅当其像子群在 $\pi_1(X,x_0)$ 中共轭。

(2) 对任意 $[g]\in N(H)$，取 $g$ 从 $\tilde x_0$ 出发的提升 $\tilde g$，记终点为 $\tilde x_1=\tilde g(1)\in p^{-1}(x_0)$。如上，$p_*\pi_1(\tilde X,\tilde x_1)=[g]^{-1}H[g]=H$。由定理 9.9，存在唯一覆叠自同构 $\tau_g\in G(\tilde X/X)$ 满足 $\tau_g(\tilde x_0)=\tilde x_1$。反过来，若 $\tau\in G(\tilde X/X)$，取道路 $\tilde g$ 从 $\tilde x_0$ 至 $\tau(\tilde x_0)$ 并令 $g=p\circ\tilde g$，则 $[g]^{-1}H[g]=p_*\pi_1(\tilde X,\tau(\tilde x_0))=p_*\tau_*\pi_1(\tilde X,\tilde x_0)=H$，故 $[g]\in N(H)$ 且 $\tau=\tau_g$。

检验同态性：设 $[g_1],[g_2]\in N(H)$，对应 $\tau_1,\tau_2$。道路 $\tilde g_1\cdot(\tau_1\circ\tilde g_2)$ 是 $g_1\cdot g_2$ 从 $\tilde x_0$ 出发的提升，其终点为 $\tau_1(\tilde g_2(1))=\tau_1(\tau_2(\tilde x_0))$，故 $\tau_{g_1g_2}=\tau_{g_1}\circ\tau_{g_2}$。由此 $\Phi:N(H)\to G(\tilde X/X)$（$[g]\mapsto\tau_g$）为满同态。其核由满足 $\tau_g(\tilde x_0)=\tilde x_0$（即 $\tilde g$ 为回路）的 $[g]$ 构成，恰为 $H$。由第一同构定理得 $N(H)/H\cong G(\tilde X/X)$。最后，$G(\tilde X/X)$ 在 $p^{-1}(x_0)$ 上传递当且仅当对一切 $[g]\in\pi_1(X,x_0)$ 均存在 $\tau_g$，即 $N(H)=\pi_1(X,x_0)$，等价于 $H\trianglelefteq \pi_1(X,x_0)$。 $\blacksquare$

#### 例 9.12（四类核心标本的覆叠谱系）

- $X=S^1$：$\pi_1(S^1)\cong{\mathbb{Z}}$ 阿贝尔，全部子群均为正规子群：零子群对应万有覆叠 $p:{\mathbb{R}}\to S^1$（$G({\mathbb{R}}/S^1)\cong{\mathbb{Z}}$ 平移）；非零子群 $n{\mathbb{Z}}$（$n\ge 1$）对应 $n$ 叶覆叠 $z\mapsto z^n$（$G\cong{\mathbb{Z}}/n$ 旋转）。
- $X=T^2$：$\pi_1(T^2)\cong{\mathbb{Z}}^2$。万有覆叠为 ${\mathbb{R}}^2\to{\mathbb{R}}^2/{\mathbb{Z}}^2$；秩 $1$ 子群 ${\mathbb{Z}}\cdot(p,q)$ 对应无限柱面覆叠 $S^1\times{\mathbb{R}}\to T^2$；有限指标子格 $\Lambda\le{\mathbb{Z}}^2$ 对应以 ${\mathbb{R}}^2/\Lambda\cong T^2$ 为总空间的有限叶环面覆叠，叶数为 $[{\mathbb{Z}}^2:\Lambda]$。
- $X={\mathbb{RP}}^n$（$n\ge 2$）：下一节将证 $S^n$ 单连通，故对径商映射 $q:S^n\to{\mathbb{RP}}^n$ 是 $2$ 叶万有覆叠，其覆叠变换群为 $\{\pm\mathrm{id}\}\cong{\mathbb{Z}}/2$。由定理 9.11(2) 立即得出 $\pi_1({\mathbb{RP}}^n)\cong{\mathbb{Z}}/2$，且 ${\mathbb{RP}}^n$ 恰有两个连通覆叠：自身与 $S^n$。

> [!NOTE] 拓扑 Galois 对应与域扩张、余单子的跨卷统一
> 定理 9.11 并非偶然借用“Galois”之名。对比卷三·第 7 章的域扩张 Galois 理论：对有限 Galois 扩张 $L/K$，中间域 $K\subseteq E\subseteq L$ 与 $\mathrm{Gal}(L/K)$ 的子群一一反序对应，正规子群对应正规子扩张；在拓扑端，对半局部单连通空间 $X$，万有覆叠 $\tilde X\to X$ 扮演代数闭包/分裂域角色，中间连通覆叠 $\tilde X\to X_H\to X$ 与 $\pi_1(X,x_0)$ 的子群反序对应，正规子群对应覆叠变换群传递的正规覆叠。
>
> 从范畴论视角（卷一·第 7 章单子与余单子理论）看，记 $G=\pi_1(X,x_0)$，纤维函子
>
> $$
> \operatorname{Fib}_{x_0}:\mathbf{Cov}(X)\xrightarrow{\;\sim\;}G\text{-}{\mathbf{Set}},
>   \qquad (p:\tilde X\to X)\longmapsto p^{-1}(x_0)
> $$
>
> 将（含不连通的）覆叠空间范畴等价地映为 $G$ 的右作用集合范畴（路径提升赋予单值化作用 $\tilde x\cdot[g]=\tilde g(1)$），后者与 ${\mathbf{Set}}$ 上单子 $G\times(-)$ 的 Eilenberg–Moore 代数范畴等价（纤维函子 $\operatorname{Fib}_{x_0}$ 由此具有单子性）：连通覆叠对应传递 $G$-集，基点选定给出稳定子群 $H$，商映射 $\tilde X\to \tilde X/H$ 对应轨空间分解。Grothendieck 正是将纤维函子的自同构群抽象为平展基本群，统一了代数数论与代数拓扑。

## 9.3 Seifert–van Kampen 定理与曲面基本群计算

设 $\{G_\alpha\}$ 为一族群。调用卷三·第 2 章中自由群与自由积的构造，**自由积** $*_\alpha G_\alpha$ 由各 $G_\alpha\setminus\{1\}$ 中元素排成的有限约化字（相邻字母来自不同 $G_\alpha$）组成，具备余积泛性质：任意一族同态 $\phi_\alpha:G_\alpha\to K$ 唯一延拓为同态 $\phi:*_\alpha G_\alpha\to K$。对给定同态 $i_1:H\to G_1, i_2:H\to G_2$，**融合自由积**定义为商群

$$
G_1*_H G_2=(G_1*G_2)\big/\langle\!\langle i_1(h)i_2(h)^{-1}:h\in H\rangle\!\rangle,
$$

恰是群范畴 ${\mathbf{Grp}}$ 中的推出（卷一·第 5 章）。Seifert–van Kampen 定理表明：$\pi_1$ 函子在良好开覆盖下把拓扑空间的粘合推出保结构地映成群范畴的融合自由积。

> [!IMPORTANT] 定理 9.13（Seifert–van Kampen 定理）
> 设 $X=\bigcup_\alpha A_\alpha$，其中每个 $A_\alpha$ 是含基点 $x_0$ 的道路连通开集。记包含诱导同态为 $j_\alpha:\pi_1(A_\alpha,x_0)\to\pi_1(X,x_0)$ 与 $i_{\alpha\beta}:\pi_1(A_\alpha\cap A_\beta,x_0)\to\pi_1(A_\alpha,x_0)$，并由泛性质得 $\Phi:*_\alpha \pi_1(A_\alpha,x_0)\to\pi_1(X,x_0)$。
>
> 1. 若每对交集 $A_\alpha\cap A_\beta$ 均道路连通，则 $\Phi$ 为满射。
> 2. 若进一步每组三重交集 $A_\alpha\cap A_\beta\cap A_\gamma$ 均道路连通，则 $\operatorname{ker}\Phi$ 恰为由全部 $i_{\alpha\beta}(\omega)i_{\beta\alpha}(\omega)^{-1}$（$\omega\in\pi_1(A_\alpha\cap A_\beta,x_0)$）生成的正规子群 $N$，从而诱导群同构
>
> $$
> \pi_1(X,x_0)\cong \bigl(*_\alpha \pi_1(A_\alpha,x_0)\bigr)/N.
> $$
>
> 特别地，当开覆盖仅含两片 $X=A\cup B$ 且 $A,B,A\cap B$ 均道路连通时，$\pi_1(X,x_0)\cong \pi_1(A,x_0)*_{\pi_1(A\cap B,x_0)}\pi_1(B,x_0)$。

**证明.** (1) 设 $f:I\to X$ 为基于 $x_0$ 的回路。由紧度量空间 $I$ 的 Lebesgue 数引理，存在分划 $0=s_0<s_1<\cdots<s_m=1$，使每个子段 $f_r=f|_{[s_{r-1},s_r]}$（重参数化为 $[0,1]$ 上道路）落入某开集 $A_{\alpha_r}$。对每个内分点 $1\le r\le m-1$，点 $f(s_r)\in A_{\alpha_r}\cap A_{\alpha_{r+1}}$；因两重交集道路连通，取其中从 $x_0$ 到 $f(s_r)$ 的道路 $g_r$（令 $g_0=g_m=c_{x_0}$）。于是每个 $h_r=g_{r-1}\cdot f_r\cdot \bar g_r$ 是 $A_{\alpha_r}$ 中基于 $x_0$ 的回路，且

$$
[f]=[f_1\cdots f_m]=[(g_0\cdot f_1\cdot\bar g_1)\cdots(g_{m-1}\cdot f_m\cdot\bar g_m)]
  =\Phi\bigl([h_1]\cdots[h_m]\bigr),
$$

故 $\Phi$ 满射。

(2) 显然 $j_\alpha\circ i_{\alpha\beta}=j_\beta\circ i_{\beta\alpha}$，故 $N\subseteq\operatorname{ker}\Phi$，诱导满同态 $\bar\Phi:Q=(*_\alpha\pi_1(A_\alpha))/N\to\pi_1(X)$。称形式乘积 $[f_1]\cdots[f_k]$（每个 $f_r$ 属于某 $A_{\alpha_r}$ 且 $f_1\cdots f_k\simeq f$）为 $[f]$ 的一个**因子分解**。若两个因子分解能经有限次以下两步操作及其逆相互转化，则称它们等价：(a) 将同属一个 $\pi_1(A_\alpha)$ 的相邻项 $[f_r],[f_{r+1}]$ 合并为 $[f_r\cdot f_{r+1}]$；(b) 若 $f_r$ 位于 $A_\alpha\cap A_\beta$，将其所在组别从 $\pi_1(A_\alpha)$ 改视为 $\pi_1(A_\beta)$。操作 (a) 不改 $*_\alpha\pi_1(A_\alpha)$ 中元素，操作 (b) 不改其在商群 $Q$ 中的像。因此，只需证明 $[f]$ 的任意两个因子分解 $[f_1]\cdots[f_k]$ 与 $[f'_1]\cdots[f'_\ell]$ 彼此等价，即证 $\bar\Phi$ 单射。

取定端点同伦 $F:I\times I\to X$ 连接 $f_1\cdots f_k$（底边 $t=0$）与 $f'_1\cdots f'_\ell$（顶边 $t=1$）。由 $I\times I$ 的 Lebesgue 数引理，取矩形网格分划 $0=s_0<\cdots<s_m=1$（细化底边与顶边分划）与 $0=t_0<\cdots<t_n=1$（可加细使 $n\ge 3$），使每个小矩形 $R_{ij}=[s_{i-1},s_i]\times[t_{j-1},t_j]$ 被 $F$ 映入某开集 $A_{ij}$。由于每个 $F^{-1}(A_{ij})$ 是含 $R_{ij}$ 的开集，可对中间行（$2\le j\le n-1$）的竖边作微小水平扰动，使 $I\times I$ 中任一点至多属于三个矩形（即消除四矩形共点）。按从底到顶、每行从左到右的次序重标全部矩形为 $R_1,\dots,R_{mn}$。

对每个 $r=0,1,\dots,mn$，记 $\gamma_r$ 为 $I\times I$ 中自左边界 $s=0$ 至右边界 $s=1$、分隔前 $r$ 个矩形与其余矩形的折线路径，则 $F\circ\gamma_r$ 是基于 $x_0$ 的回路，$\gamma_0$ 为底边，$\gamma_{mn}$ 为顶边。对网格上每个满足 $F(v)\ne x_0$ 的顶点 $v$，因 $v$ 至多属于三个矩形，其对应的两重或三重交集道路连通，故可选取落在该交集内从 $x_0$ 至 $F(v)$ 的道路 $g_v$（对底边顶点额外要求 $g_v$ 落在对应 $f_p$ 所在的 $A_\alpha$ 中，顶边同理）。沿 $\gamma_r$ 在各顶点插入 $\bar g_v\cdot g_v$，即给出 $[F\circ\gamma_r]$ 的因子分解；每一小段落在相邻两矩形之交，在操作 (b) 下不同选法等价。

从 $\gamma_r$ 跨过单个矩形 $R_{r+1}$ 推至 $\gamma_{r+1}$ 时，两折线在 $R_{r+1}$ 外完全重合，而在 $R_{r+1}$ 内部被 $F$ 整体映入单个开集 $A_{r+1}$：经操作 (b) 将 $R_{r+1}$ 边界上的所有折线段均归入 $\pi_1(A_{r+1})$，再经操作 (a) 合并后，因 $R_{r+1}$ 凸，两段路在 $A_{r+1}$ 中定端点同伦，故乘积完全相同。由此 $\gamma_0,\gamma_1,\dots,\gamma_{mn}$ 对应的因子分解依次等价。最后，底边 $\gamma_0$ 的分解借操作 (a) 归并为 $[f_1]\cdots[f_k]$，顶边 $\gamma_{mn}$ 归并为 $[f'_1]\cdots[f'_\ell]$，故二者等价。 $\blacksquare$

利用定理 9.13 可以系统计算一维图、高维球面、二维闭曲面与纽结补空间的基本群：

> [!IMPORTANT] 推论 9.14（花束、有限图与高维球面）
> 1. 圆周花束 $\bigvee_{i=1}^n S^1$ 的基本群是秩为 $n$ 的自由群 $F_n\cong{\mathbb{Z}}*\cdots*{\mathbb{Z}}$。
> 2. 任意有限连通图 $\Gamma$（顶点数 $V$、边数 $E$）取极大生成树 $T$ 后，商映射 $\Gamma\to\Gamma/T\cong\bigvee_{E-V+1} S^1$ 为同伦等价，故 $\pi_1(\Gamma)$ 为秩 $E-V+1=1-\chi(\Gamma)$ 的自由群。由此立得**Schreier 指标公式**：若 $H\le F_n$ 是指标为 $d<\infty$ 的子群，则对应的 $d$ 叶连通覆叠图有 $d$ 个顶点与 $dn$ 条边，从而 $H$ 是自由群且
>
> $$
> \operatorname{rank}(H)=dn-d+1=1+d(n-1). \tag{9.2}
> $$
> 3. 对一切 $n\ge 2$，$\pi_1(S^n)=0$（高维球面均单连通）。

**证明.** (1) 取每个圆周 $S^1_i$ 及其余圆周在楔点处的小开弧邻域之并作为开集 $A_i$，则 $A_i$ 形变收缩至 $S^1_i$，任意多个 $A_i$ 之交形变收缩至楔点，由定理 9.13 得 $\pi_1(\bigvee_{i=1}^n S^1)\cong *_{i=1}^n\pi_1(S^1_i)\cong F_n$。

(2) 极大生成树 $T$ 含全部 $V$ 个顶点及 $V-1$ 条边且可缩。对每条非树边 $e_\alpha\in E(\Gamma\setminus T)$，取 $T\cup e_\alpha$ 在 $\Gamma$ 中的开邻域 $A_\alpha$ 使之形变收缩至 $T\cup e_\alpha\simeq S^1$，任意多片之交形变收缩至 $T$（单连通），由定理 9.13 得 $\pi_1(\Gamma)$ 为以 $E-(V-1)$ 条非树边为基的自由群。对 $F_n=\pi_1(\bigvee_{i=1}^n S^1)$ 的指标 $d$ 子群 $H$，由定理 9.11 与命题 9.8(2)，其对应覆叠空间是 $d$ 叶连通图，恰有 $d$ 个顶点与 $dn$ 条边，代入得 (9.2)。

(3) 取 $U=S^n\setminus\{N\}$ 与 $V=S^n\setminus\{S\}$，均同胚于 ${\mathbb{R}}^n$（单连通），且 $U\cap V\cong S^{n-1}\times{\mathbb{R}}$ 在 $n\ge 2$ 时道路连通。由定理 9.13 得 $\pi_1(S^n)=0$。 $\blacksquare$

> [!IMPORTANT] 命题 9.15（附着 $2$-胞腔对基本群的影响）
> 设 $X$ 道路连通，$Y=X\cup_{\{\varphi_\alpha\}}\bigsqcup_\alpha D^2_\alpha$ 是沿贴附映射 $\varphi_\alpha:\partial D^2_\alpha\to X$ 附着一族 $2$-胞腔所得空间。对每个 $\alpha$ 取从 $x_0$ 到 $\varphi_\alpha(1)$ 的道路 $\gamma_\alpha$，记回路 $r_\alpha=\gamma_\alpha\cdot\varphi_\alpha\cdot\bar\gamma_\alpha$。则包含 $X\hookrightarrow Y$ 诱导满同态 $\pi_1(X,x_0)\twoheadrightarrow\pi_1(Y,x_0)$，其核恰为由全部 $[r_\alpha]$ 生成的正规子群。

**证明.** 为使开集含同一基点，先把 $Y$ 扩大为与之同伦等价的空间 $Z$：对每个 $\alpha$ 取矩形带 $S_\alpha=I\times I$，将下边 $I\times\{0\}$ 沿 $\gamma_\alpha$ 粘到 $X$，将右边 $\{1\}\times I$ 粘到 $D^2_\alpha$ 中从边界点 $1$ 出发的一段径向弧上，并将全部左边 $\{0\}\times I$ 粘成同一线段 $L$（其下端为 $x_0$）。各带的上边不粘任何东西，故 $Z$ 形变收缩回 $Y$。取 $L$ 内一点 $z_0$ 为基点（沿 $L$ 与 $x_0$ 相连），在每个开胞腔 $\operatorname{int}(D^2_\alpha)$ 中取不在 $S_\alpha$ 上的点 $y_\alpha$，令

$$
A=Z\setminus\textstyle\bigcup_\alpha\{y_\alpha\},\qquad B=Z\setminus X.
$$

二者都是含 $z_0$ 的道路连通开集：$A$ 形变收缩到 $X$（先把各 $D^2_\alpha\setminus\{y_\alpha\}$ 自 $y_\alpha$ 径向推到边界，再把各带连同 $L$ 压向其下边与右边）；$B$ 由各开胞腔与去掉下边的带组成，可缩。$A\cap B$ 被开集 $A_\alpha=(A\cap B)\setminus\bigcup_{\beta\ne\alpha}\operatorname{int}(D^2_\beta)$ 覆盖：每个 $A_\alpha$ 形变收缩到 $\operatorname{int}(D^2_\alpha)$ 中绕 $y_\alpha$ 的一个小圆周经 $S_\alpha$ 与 $L$ 相连之并，而任意多个 $A_\alpha$ 之交形变收缩到各带之并（可缩）。由定理 9.13，$\pi_1(A\cap B,z_0)$ 由这些绕 $y_\alpha$ 的回路生成；把小圆周在 $D^2_\alpha\setminus\{y_\alpha\}$ 中径向推到边界、把带上的道路推到 $L\cup\gamma_\alpha$ 上，可见该回路在 $A$ 中同伦于 $r_\alpha$（经 $L$ 平移基点）。再对 $Z=A\cup B$ 应用定理 9.13：因 $\pi_1(B)=0$，$\pi_1(Z)$ 是 $\pi_1(A)\cong\pi_1(X,x_0)$ 模去 $\pi_1(A\cap B)$ 之像所生成的正规子群，即 $\pi_1(Y,x_0)\cong\pi_1(Z)\cong\pi_1(X,x_0)/\langle\!\langle [r_\alpha]\rangle\!\rangle$，且此同构由包含 $X\hookrightarrow Y$ 诱导。 $\blacksquare$

#### 例 9.16（闭曲面与环面纽结补空间的基本群）

1. **可定向闭曲面 $\Sigma_g$（$g\ge 1$）**：将正 $4g$ 边形按边界字 $a_1b_1a_1^{-1}b_1^{-1}\cdots a_gb_ga_g^{-1}b_g^{-1}$ 成对粘合，全部 $4g$ 个顶点归并成 $1$ 个顶点，$1$-骨架为 $\bigvee_{i=1}^{2g} S^1$，内部为单个 $2$-胞腔。由命题 9.15 得
  
$$
\pi_1(\Sigma_g)\cong\Bigl\langle a_1,b_1,\dots,a_g,b_g\;\Big|\;\prod_{i=1}^{g}[a_i,b_i]=1\Bigr\rangle.
$$

  当 $g=1$ 时 $[a_1,b_1]=1$ 恢复 $\pi_1(T^2)\cong{\mathbb{Z}}^2$；其阿贝尔化为 ${\mathbb{Z}}^{2g}$，立即区分不同亏格 $g$ 的闭曲面。
2. **不可定向闭曲面 $N_k$（$k\ge 1$）**：由正 $2k$ 边形按边界字 $c_1^2c_2^2\cdots c_k^2$ 粘合而成，得
  
$$
\pi_1(N_k)\cong\bigl\langle c_1,\dots,c_k\;\big|\;c_1^2c_2^2\cdots c_k^2=1\bigr\rangle.
$$

  取 $k=1$ 给出 $\pi_1({\mathbb{RP}}^2)\cong\langle c_1\mid c_1^2=1\rangle\cong{\mathbb{Z}}/2$；取 $k=2$ 给出 Klein 瓶 $K=N_2$，其标准矩形粘合字 $aba^{-1}b=1$ 经变量代换 $c_1=a, c_2=a^{-1}b$ 与 $c_1^2c_2^2=1$ 同构。$N_k$ 的阿贝尔化为 ${\mathbb{Z}}^{k-1}\oplus{\mathbb{Z}}/2$，含 $2$-挠，故与所有 $\Sigma_g$ 均不同伦等价。
3. **$(p,q)$-环面纽结补空间**：设正整数 $p,q$ 互素，环面纽结 $K_{p,q}\subset T^2\subset{\mathbb{R}}^3\subset S^3$ 为嵌入 $z\mapsto(z^p,z^q)$ 的像。在 $S^3={\mathbb{R}}^3\cup\{\infty\}$ 中添加无穷远点开球 $B$（$B\cap({\mathbb{R}}^3\setminus K_{p,q})\cong S^2\times{\mathbb{R}}$ 单连通），故 $\pi_1({\mathbb{R}}^3\setminus K_{p,q})\cong\pi_1(S^3\setminus K_{p,q})$。将 $S^3=\partial(D^2\times D^2)=(S^1\times D^2)\cup(D^2\times S^1)$ 拆为两个实心环面，纽结 $K_{p,q}$ 在两者交界环面 $T^2$ 上沿经纬分别绕 $p,q$ 圈。在第一实心环面中沿每个子午盘径向推离 $K_{p,q}$ 的 $p$ 个交点，使 $(S^1\times D^2)\setminus K_{p,q}$ 形变收缩到映射柱 $X_p$（由 $S^1\times[0,1/2]$ 沿 $(z,0)\sim(e^{2\pi i/p}z,0)$ 商得，形变收缩至中心圆周 $S^1$）；同理第二实心环面补集形变收缩至映射柱 $X_q$，二者交集 $X_p\cap X_q=S^1\times\{1/2\}$ 的生成元分别映至 $\pi_1(X_p)\cong{\mathbb{Z}}$ 的 $p$ 倍与 $\pi_1(X_q)\cong{\mathbb{Z}}$ 的 $q$ 倍。由定理 9.13 得
  
$$
\pi_1({\mathbb{R}}^3\setminus K_{p,q})\cong\langle a,b\mid a^p=b^q\rangle. \tag{9.3}
$$

  当 $p,q>1$ 时，中心子群 $C=\langle a^p\rangle$ 对应的商群为 $({\mathbb{Z}}/p)*({\mathbb{Z}}/q)$（非阿贝尔，中心平凡），故 $\pi_1({\mathbb{R}}^3\setminus K_{p,q})\not\cong{\mathbb{Z}}$，从而 $K_{p,q}$ 均非平凡纽结（如 $(2,3)$-三叶结）；且 $({\mathbb{Z}}/p)*({\mathbb{Z}}/q)$ 的阿贝尔化阶数 $pq$ 与最大挠元阶数 $\max(p,q)$ 唯一确定无序对 $\{p,q\}$，说明不同 $(p,q)$ 环面纽结补空间的基本群两两不同构。

## 9.4 拓扑镜像：有限覆叠图与多边形粘合字约化

——

#### 数值与代码镜像：有限覆叠图 Schreier 自由基与多边形闭曲面识别

本节用纯 Python 实现两个组合拓扑算法，直接镜像定理 9.11、推论 9.14 与例 9.16：

1. **有限覆叠图分析器**：将 $n$ 个圆周花束的 $d$ 叶覆叠编码为单值化置换组 $\rho(g)\in S_d$；通过广度优先搜索（BFS）构造极大生成树 $T$ 并提取每条非树边对应的 Schreier 约化字，检验秩公式 $1+d(n-1)$；同时枚举固定根节点映至各纤维点的图同构，计算覆叠变换群阶数 $|G(\tilde X/X)|$ 以判定正规性（$|G|=d$）。
2. **多边形粘合字拓扑识别器**：输入有向边边界字，通过并查集追踪等价顶点数 $V$，检查每条边是否一正一反出现以判定可定向性，计算 Euler 示性数 $\chi=V-E+1$ 与阿贝尔化关系向量，自动识别曲面拓扑类型 $\Sigma_g$ 或 $N_k$。

——

```python
from collections import deque

def reduce_word(w):
    res = []
    for g, s in w:
        if res and res[-1][0] == g and res[-1][1] == -s:
            res.pop()
        else:
            res.append((g, s))
    return res

def inv_word(w):
    return [(g, -s) for g, s in reversed(w)]

def fmt_word(w):
    if not w:
        return '1'
    return ''.join(g if s == 1 else g + '^-1' for g, s in w)

def analyze_cover(perms):
    gens = list(perms.keys())
    n, d = len(gens), len(perms[gens[0]])
    # BFS 构造极大生成树并记录各顶点的树路径字
    tw = {0: []}
    te = set()
    q = deque([0])
    while q:
        u = q.popleft()
        for g in gens:
            v = perms[g][u]
            if v not in tw:
                tw[v] = tw[u] + [(g, 1)]
                te.add((u, g, v))
                q.append(v)
            up = perms[g].index(u)
            if up not in tw:
                tw[up] = tw[u] + [(g, -1)]
                te.add((up, g, u))
                q.append(up)
    assert len(tw) == d
    # 非树边给出 Schreier 自由基
    basis = []
    for g in gens:
        for u in range(d):
            v = perms[g][u]
            if (u, g, v) not in te:
                w = tw[u] + [(g, 1)] + inv_word(tw[v])
                basis.append(reduce_word(w))
    # 枚举覆叠变换群阶数以判定正规覆叠
    deck = 0
    for target in range(d):
        phi = {0: target}
        dq = deque([0])
        ok = True
        while dq and ok:
            u = dq.popleft()
            for g in gens:
                v, iv = perms[g][u], perms[g][phi[u]]
                if v in phi:
                    if phi[v] != iv:
                        ok = False
                        break
                else:
                    phi[v] = iv
                    dq.append(v)
        if ok and len(set(phi.values())) == d:
            deck += 1
    return len(basis), 1 + d * (n - 1), deck, basis

c1 = {'a': [1, 2, 0], 'b': [1, 2, 0]}
c2 = {'a': [1, 2, 0], 'b': [1, 0, 2]}
for name, c in [('normal-3', c1), ('non-normal-3', c2)]:
    rk, sch, dk, bas = analyze_cover(c)
    print(f'{name}: rank={rk}, Schreier={sch}, |Deck|={dk}')
    print('  basis:', [fmt_word(w) for w in bas])

def analyze_polygon(word):
    m = len(word)
    pos = {}
    for i, (lab, sgn) in enumerate(word):
        pos.setdefault(lab, []).append((i, sgn))
    E = len(pos)
    ori = all(len(v) == 2 and v[0][1] + v[1][1] == 0
              for v in pos.values())
    par = list(range(m))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            par[rx] = ry
    for occ in pos.values():
        (i1, s1), (i2, s2) = occ
        p1, q1 = i1, (i1 + 1) % m
        u1, v1 = (p1, q1) if s1 == 1 else (q1, p1)
        p2, q2 = i2, (i2 + 1) % m
        u2, v2 = (p2, q2) if s2 == 1 else (q2, p2)
        union(u1, u2)
        union(v1, v2)
    V = len({find(i) for i in range(m)})
    chi = V - E + 1
    kind = f'Sigma_{(2-chi)//2}' if ori else f'N_{2-chi}'
    ab = [v[0][1] + v[1][1] for v in pos.values()]
    return V, E, chi, ori, kind, ab

polys = [
    ('T2', [('a',1),('b',1),('a',-1),('b',-1)]),
    ('Sigma2', [('a',1),('b',1),('a',-1),('b',-1),
                ('c',1),('d',1),('c',-1),('d',-1)]),
    ('RP2', [('a',1),('a',1)]),
    ('Klein', [('a',1),('b',1),('a',-1),('b',1)]),
    ('Hex', [('a',1),('b',1),('c',1),
             ('a',-1),('b',-1),('c',-1)]),
]
for name, w in polys:
    V, E, chi, ori, kind, ab = analyze_polygon(w)
    print(f'{name:6s}: V={V}, E={E}, chi={chi}, '
          f'ori={ori}, type={kind}, ab={ab}')
```

上述代码实际运行输出如下：
{

```text
normal-3: rank=4, Schreier=4, |Deck|=3
  basis: ['aaa', 'ba^-1', 'aba', 'a^-1b']
non-normal-3: rank=4, Schreier=4, |Deck|=1
  basis: ['aaa', 'ba^-1', 'ab', 'a^-1ba']
T2    : V=1, E=2, chi=0, ori=True, type=Sigma_1, ab=[0, 0]
Sigma2: V=1, E=4, chi=-2, ori=True, type=Sigma_2, ab=[0, 0, 0, 0]
RP2   : V=1, E=1, chi=1, ori=False, type=N_1, ab=[2]
Klein : V=1, E=2, chi=0, ori=False, type=N_2, ab=[0, 2]
Hex   : V=2, E=3, chi=0, ori=True, type=Sigma_1, ab=[0, 0, 0]
```

}
**结果解读**：两个 $8$ 字图 $S^1\vee S^1$ 的 $3$ 叶覆叠均满足 Schreier 秩公式 $1+3(2-1)=4$，表明自由群 $F_2$ 包含同构于 $F_4$ 的指标 $3$ 子群。其中 `normal-3` 对应满同态 $F_2\to{\mathbb{Z}}/3$（$a,b\mapsto 1$）之核，四个基元字的总指数和均为 $3$ 的倍数，$|G|=3$ 确为正规覆叠；`non-normal-3` 的覆叠变换群退化为平凡群（$|G|=1$），其稳定子群自正规化。多边形分析中，六边形对边同向粘合字 $abca^{-1}b^{-1}c^{-1}$ 虽归并出 $V=2$ 个顶点与 $E=3$ 条边，但仍满足 $\chi=2-3+1=0$ 且可定向，自动识别为环面 $\Sigma_1=T^2$；而 ${\mathbb{RP}}^2$ 与 Klein 瓶的阿贝尔化关系向量中出现系数 $2$，直接预告了下一章同调群中的 ${\mathbb{Z}}/2$ 挠分量。

## 本章习题

1. **9.1** **[基础]**  设 $X$ 道路连通。证明：对任意两点 $x_0,x_1\in X$，基点变换同构 $\beta_h:\pi_1(X,x_1)\to\pi_1(X,x_0)$ 与连接 $x_0$ 和 $x_1$ 的道路 $h$ 无关，当且仅当 $\pi_1(X,x_0)$ 是阿贝尔群。
2. **9.2** **[基础]**  证明不存在连续收缩映射 $r:{\mathbb{RP}}^2\to{\mathbb{RP}}^1$，并证明任意连续映射 $f:{\mathbb{RP}}^2\to S^1$ 必零伦（同伦于常映射）。
3. **9.3** **[进阶]**  利用覆叠空间分类定理（定理 9.11），不计基点分类 $S^1\vee S^1$ 的全部 $2$ 叶与 $3$ 叶连通覆叠空间：分别确定其同构类总数、其中正规覆叠与非正规覆叠的个数，并说明所有覆叠变换群的结构。
4. **9.4** **[进阶]**  用 Seifert–van Kampen 定理计算：(a) 将圆盘 $D^2$ 沿 $z\mapsto z^m$（$m\ge 1$）贴附到 $S^1$ 所得空间 $X_m$ 的基本群；(b) 将两条 Möbius 带沿边界圆周粘合所得空间的基本群，并显式证明 $\langle a,b\mid a^2=b^2\rangle\cong\langle u,v\mid uvu^{-1}v=1\rangle$（即 Klein 瓶基本群）。
5. **9.5** **[挑战]**  （Nielsen–Schreier 定理的拓扑证明）利用覆叠空间与图论论证证明：自由群 $F_n$ 的任意子群 $H$（不必有限指标）仍是自由群；若 $[F_n:H]=d<\infty$，证明 $\operatorname{rank}(H)=1+d(n-1)$；并由此构造性说明 $F_2$ 包含同构于任意 $F_m$（$m\ge 2$）以及可数秩自由群 $F_\infty$ 的子群。
6. **9.6** **[编程]**  编写 Python 程序，通过枚举 $S_d\times S_d$ 中传递置换对 $(\sigma_a,\sigma_b)$ 并在 $S_d$ 共轭等价下取规范代表，统计 $S^1\vee S^1$ 在叶数 $d=2,3,4$ 时的带基点子群个数、无基点连通覆叠同构类总数、正规覆叠数与非正规覆叠数，验证习题 9.3 的理论结果与 Schreier 秩公式。
