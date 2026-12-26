# 配套习题全解（第 1–22 章全 132 题）

## 第 1 章\quad光滑流形、切丛与横截性

**1.1.** 先将 ${\mathbb{RP}}^n$ 视作 $S^n$ 在对径等价关系 $x\sim -x$ 下的商空间（因 ${\mathbb{R}}^{n+1}\setminus\{0\}\to S^n, x\mapsto x/\|x\|$ 连续满射且与等价关系相容，两商拓扑一致）。

1. **Hausdorff 性**：设 $[x]\neq [y]\in{\mathbb{RP}}^n$，取单位代表元 $x,y\in S^n$，则 $y\neq\pm x$。令 $\delta=\tfrac13\min(\|x-y\|,\|x+y\|)>0$。记 $B_\delta(p)=\{z\in S^n:\|z-p\|<\delta\}$，则对称开集 $V_x=B_\delta(x)\cup B_\delta(-x)$ 与 $V_y=B_\delta(y)\cup B_\delta(-y)$ 不相交且均为 $\pi$-饱和集，故 $\pi(V_x),\pi(V_y)$ 为分离 $[x],[y]$ 的不相交开邻域。
2. **第二可数性**：因每张仿射图卡 $U_i$ 同胚于 ${\mathbb{R}}^n$（满足第二可数），而 ${\mathbb{RP}}^n=\bigcup_{i=0}^n U_i$ 是有限个第二可数开集之并，故 ${\mathbb{RP}}^n$ 具可数拓扑基。
3. **$\pi:S^n\to{\mathbb{RP}}^n$ 为局部微分同胚**：对任意 $p\in S^n$，存在某坐标 $p^i\neq 0$，不妨设 $p^i>0$。在开半球 $H_i^+=\{x\in S^n: x^i>0\}$ 上，投影 $\psi_i(x)=(x^0,\dots,\widehat{x^i},\dots,x^n)$ 是 $S^n$ 的光滑图卡（其逆用 $x^i=\sqrt{1-\sum_{k\neq i}(x^k)^2}$ 给出）。复合映射
  
$$
(\varphi_i\circ\pi\circ\psi_i^{-1})(u)
    = \frac{u}{\sqrt{1-\|u\|^2}}, \qquad \|u\|<1,
$$

  光滑且有显式光滑逆 $v\mapsto v/\sqrt{1+\|v\|^2}$。故 $\pi|_{H_i^+}:H_i^+\to U_i$ 是微分同胚，从而 $\pi$ 处处为局部微分同胚。
4. **${\mathbb{RP}}^1\cong S^1$**：利用复数记法 $S^1=\{e^{i\theta}\}$，定义 $f:S^1\to S^1$ 为 $f(z)=z^2$。因 $f(-z)=f(z)$ 且仅对径点有相同像，$f$ 诱导双射 $\bar{f}:{\mathbb{RP}}^1\to S^1$。在局部角度坐标下 $\bar{f}$ 即 $\theta\mapsto 2\theta$，光滑且导数恒为 $2\neq 0$，故 $\bar{f}$ 为微分同胚。

**1.2.** 记 $\mathcal{H}_n=\{A\in M_n({\mathbb{C}}): A^*=A\}$ 为 $n\times n$ Hermite 矩阵构成的实向量空间。其对角元为 $n$ 个实数，严格上三角元为 $\frac{n(n-1)}{2}$ 个复数（即 $n(n-1)$ 个实自由度），故 $\dim_{\mathbb{R}}\mathcal{H}_n = n^2$。

定义光滑映射 $F:M_n({\mathbb{C}})\to\mathcal{H}_n$ 为 $F(U)=U^*U$，则 $\mathrm{U}(n)=F^{-1}(I)$。对任意 $U\in\mathrm{U}(n)$ 与 $H\in M_n({\mathbb{C}})$，方向导数为

$$
\mathrm{d} F_U(H) = H^*U + U^*H.
$$

对任意 $A\in\mathcal{H}_n$，取 $H=\tfrac12 U A$，由 $U^*U=I$ 与 $A^*=A$ 得

$$
\mathrm{d} F_U\!\left(\tfrac12 UA\right)
  = \tfrac12 A^* U^* U + \tfrac12 U^* U A = A,
$$

故 $\mathrm{d} F_U$ 满射。由定理 1.11，$\mathrm{U}(n)$ 为 $M_n({\mathbb{C}})$ 的闭嵌入子流形，实维数为 $2n^2-n^2=n^2$，单位元切空间为 $T_I\mathrm{U}(n)=\ker\mathrm{d} F_I=\{X\in M_n({\mathbb{C}}): X^*+X=0\}={\mathfrak{u}}(n)$。

进而考察行列式限制在 $\mathrm{U}(n)$ 上的光滑映射 $\det:\mathrm{U}(n)\to S^1\subset{\mathbb{C}}^\times$（因 $U^*U=I\Rightarrow |\det U|=1$），则 $\mathrm{SU}(n)=\det^{-1}(1)$。对任意 $U\in\mathrm{SU}(n)$ 及 $X\in{\mathfrak{u}}(n)$，矩阵 $H=UX\in T_U\mathrm{U}(n)$（验证 $(UX)^*U+U^*(UX)=X^*+X=0$），计算切映射：

$$
\mathrm{d}(\det)_U(UX) = \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0}\det(U)\det(I+tX) = \operatorname{tr}(X).
$$

对任意纯虚数 $i\theta\in T_1 S^1 = i{\mathbb{R}}$，取对角反 Hermite 矩阵 $X=\frac{i\theta}{n}I\in{\mathfrak{u}}(n)$，即得 $\mathrm{d}(\det)_U(UX)=i\theta$，故满射。再由定理 1.11，$\mathrm{SU}(n)$ 是 $\mathrm{U}(n)$（从而也是 $M_n({\mathbb{C}})$）的嵌入子流形，实维数为 $n^2-1$，且

$$
T_I\mathrm{SU}(n) = T_I\mathrm{U}(n)\cap\ker\mathrm{d}(\det)_I = \{X\in M_n({\mathbb{C}}): X^*+X=0,\ \operatorname{tr} X=0\} = {\mathfrak{su}}(n).
$$

**1.3.** (a) 首先检验单射性：设 $\iota(s)=\iota(t)$，即 $s^2-1=t^2-1$ 且 $s(s^2-1)=t(t^2-1)$。若 $s^2\neq 1$，则两式相除直接得 $s=t$；若 $s^2=1$，由于定义域为 $(-1,\infty)$，仅可能 $s=1$，同理 $t=1$，故 $\iota$ 为单射。

其次检验浸入性：$\iota'(t)=(2t, 3t^2-1)$。令 $2t=0$ 得 $t=0$，此时第二分量为 $-1\neq 0$，故 $\iota'(t)\neq (0,0)$ 处处成立，即 $\iota$ 为单射浸入。

然而 $\iota$ 不是嵌入：考虑序列 $t_k = -1 + 1/k\in (-1,\infty)$，其在像空间中有 $\iota(t_k)\to (0,0)=\iota(1)$。若 $\iota$ 为到像上的同胚，则必有 $t_k=\iota^{-1}(\iota(t_k))\to 1$，但实际上 $t_k\to -1\notin(-1,\infty)$，矛盾。因此 $\iota$ 在 $t=1$ 处逆映射不连续，非嵌入。

(b) 设 $M$ 紧致，$f:M\to N$ 为单射浸入。要证 $f$ 为嵌入，只需证 $f:M\to f(M)$ 为同胚，即 $f$ 将闭集映为闭集。任取闭子集 $K\subseteq M$：因 $M$ 紧致，$K$ 亦紧致；因 $f$ 连续，$f(K)$ 在 $N$ 中紧致；又因流形 $N$ 为 Hausdorff 空间，紧子集 $f(K)$ 在 $N$（从而在子空间 $f(M)$）中必为闭集。故 $f^{-1}:f(M)\to M$ 连续，$f$ 是光滑嵌入。

**1.4.** (a) 在 $S^n\subset{\mathbb{R}}^{n+1}$ 上取标准外法向诱导定向：$(e_1,\dots,e_n)$ 是 $T_x S^n$ 的正定向基 $\iff (x, e_1,\dots,e_n)$ 是 ${\mathbb{R}}^{n+1}$ 的正定向基。因 $A:S^n\to S^n$ 为微分同胚（单点原像），只需在单点 $x\in S^n$ 判定 $\mathrm{d} A_x$ 是否保定向。由 $\mathrm{d} A_x(e_j)=-e_j$ 以及 $A(x)=-x$，比较 $(A(x), \mathrm{d} A_x(e_1),\dots,\mathrm{d} A_x(e_n))=(-x,-e_1,\dots,-e_n)$ 与 $(x,e_1,\dots,e_n)$ 的过渡矩阵，恰为 $-I_{n+1}$，其行列式为 $(-1)^{n+1}$。故 $\mathrm{d} A_x$ 保定向当且仅当 $(-1)^{n+1}=+1$（即 $n$ 为奇数），因此 $\deg(A)=(-1)^{n+1}$。

对 ${\mathbb{RP}}^n = S^n/\{I, A\}$：若 ${\mathbb{RP}}^n$ 可定向，拉回定向至覆盖空间 $S^n$（习题 1.1 已证 $\pi$ 为局部微分同胚），由于 $\pi\circ A=\pi$，该定向必为 $A$ 所保持（因 $n\ge 1$ 时 $S^n$ 连通，自映射的映射度不依赖定向选取），从而 $\deg(A)=+1$，强制 $n$ 为奇数。反之，若 $n$ 为奇数，$A$ 保 $S^n$ 的标准定向，于是 $S^n$ 上任意定向图册经 $\pi$ 局部推前至 ${\mathbb{RP}}^n$ 时，重叠处转移映射只差恒等或 $A$，Jacobian 行列式恒正，故 ${\mathbb{RP}}^n$ 可定向。

(b) 反证法：假设存在光滑收缩 $r:D^n\to S^{n-1}$ 使 $r|_{S^{n-1}}=\mathrm{id}_{S^{n-1}}$。将 $D^n$ 视为带边紧致定向流形（$\partial D^n=S^{n-1}$），由 Sard 定理在 $S^{n-1}$ 中选取 $r$ 的正则值 $q$（$q$ 也是 $\mathrm{id}_{S^{n-1}}$ 的正则值）。于是 $W=r^{-1}(q)$ 是紧致带边 1 维流形，其边界 $\partial W = W\cap S^{n-1} = \{q\}$ 仅含**一个点**。但紧致带边 1 维流形的连通分支只能是无边界圆周或有两个端点的闭区间，边界点总数必为偶数，矛盾。

若光滑映射 $f:D^n\to D^n$ 无不动点，则对每点 $x\in D^n$ 有 $f(x)\neq x$。从 $x$ 沿远离 $f(x)$ 的方向 $u(x)=(x-f(x))/\|x-f(x)\|$ 作射线，交球面 $S^{n-1}$ 于唯一一点 $r(x)=x+t(x)u(x)$。取非负根 $t(x)=-\langle x,u\rangle+\sqrt{\langle x,u\rangle^2+1-\|x\|^2}$。由于 $\|x\|\le 1$ 且在 $\|x\|=1$ 处因 $f(x)\in D^n$ 必有 $\langle x, x-f(x)\rangle = 1-\langle x,f(x)\rangle>0$，根号内恒严格为正。故 $r:D^n\to S^{n-1}$ 光滑且 $r|_{S^{n-1}}=\mathrm{id}_{S^{n-1}}$，与无收缩定理矛盾。因此 $f$ 必有不动点。

**1.5.** (a) 在 $S^2\cong{\mathbb{C}}\cup\{\infty\}$ 的北极邻域取定向坐标 $w=1/z$（使 $w=0$ 对应 $\infty$）。对 $w\neq 0$，局部表示化为

$$
g(w) = \frac{1}{p(1/w)}
  = \frac{w^d}{1 + a_{d-1}w + \cdots + a_0 w^d}.
$$

在 $w=0$ 附近分母非零，故 $g(w)$ 在 $w=0$ 处解析（从而光滑）且 $g(0)=0$，这证明 $\tilde{p}$ 在 $\infty$ 处光滑。

为求 $\deg(\tilde{p})$，考虑多项式族 $p_t(z)=z^d + t(a_{d-1}z^{d-1}+\cdots+a_0)$（$t\in[0,1]$）。在 $w=1/z$ 坐标下，$g_t(w)=w^d/(1+t\sum_{k=0}^{d-1}a_k w^{d-k})$ 的分母当 $|w|$ 充分小时对所有 $t\in[0,1]$ 一致非零，故 $H(t,z)=\widetilde{p_t}(z)$ 构成 $[0,1]\times S^2\to S^2$ 的光滑同伦，将 $\tilde{p}$ 同伦于 $q(z)=z^d$。取正则值 $w_0=1\in{\mathbb{C}}\subset S^2$，方程 $z^d=1$ 恰有 $d$ 个互异根 $z_k=e^{2\pi i k/d}$。由于复全纯函数 $q(z)$ 在每根处的实 Jacobian 行列式等于 $|q'(z_k)|^2 = d^2 > 0$（皆保定向），由定理 1.20 得

$$
\deg(\tilde{p}) = \deg(q) = \sum_{k=0}^{d-1} (+1) = d.
$$

(b) 因 $d\ge 1$，$\deg(\tilde{p})=d\neq 0$，故 $\tilde{p}:S^2\to S^2$ 必为满射。特别地，存在 $z_0\in S^2$ 使 $\tilde{p}(z_0)=0$；而 $\tilde{p}(\infty)=\infty\neq 0$，故 $z_0\in{\mathbb{C}}$ 且 $p(z_0)=0$，此即代数基本定理。

(c) 设 $F:W^{n+1}\to N^n$ 光滑且 $F|_{\partial W}=f$。由 Sard 定理在 $N$ 中取 $F$ 与 $f$ 的公共正则值 $q$。则 $C=F^{-1}(q)$ 为紧致带边 1 维定向子流形，其带定向边界恰为 $\partial C = f^{-1}(q)$（边界诱导符号与定理 1.20 证明第二步完全一致，即每点 $p\in f^{-1}(q)$ 获号 $\operatorname{sgn}\det(\mathrm{d} f_p)$）。由于紧致定向带边 1 维流形的每个闭区间分支两端点符号一正一负抵消，圆周分支无端点，故总边界符号和为零，即 $\deg(f)=\sum_{p\in f^{-1}(q)}\operatorname{sgn}\det(\mathrm{d} f_p)=0$。

**1.6.** 在球面零点 $p\in S^2$ 处取右手法正交切基 $(e_1,e_2)$（使 $\det(e_1,e_2,p)=+1$），沿小测地圆 $q(\alpha)=\cos r\,p + \sin r(\cos\alpha\,e_1+\sin\alpha\,e_2)$ 投影向量场 $V(q)$ 到 $(e_1,e_2)$ 平面并累计幅角增量，除以 $2\pi$ 即得孤立零点指标（适用于任意退化或高阶零点，如单零点场的 $+2$ 阶零点）。对 $T^2$ 上的非退化零点直接求线性化 Jacobian 行列式符号。完整自包含代码如下：

```python
import numpy as np

def tangent_basis(p):
    ref = np.array([1.0, 0.0, 0.0])
    if abs(p[0]) >= 0.9:
        ref = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(p, ref)
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(p, e1)
    return e1, e2

def index_S2(V_fn, p, r=1e-3, N=1000):
    e1, e2 = tangent_basis(p)
    ang = np.linspace(0.0, 2.0 * np.pi, N + 1)
    vx = np.empty(N + 1)
    vy = np.empty(N + 1)
    for k, a in enumerate(ang):
        u = np.cos(a) * e1 + np.sin(a) * e2
        q = np.cos(r) * p + np.sin(r) * u
        v = V_fn(q)
        vx[k], vy[k] = np.dot(v, e1), np.dot(v, e2)
    z = vx + 1j * vy
    dth = np.angle(z[1:] / z[:-1])
    return int(np.round(np.sum(dth) / (2.0 * np.pi)))

# 1. 偶极场: e3 的切投影
V_dip = lambda p: np.array([0.0, 0.0, 1.0]) - p[2] * p
z_dip = [np.array([0., 0., 1.]), np.array([0., 0., -1.])]
ind_dip = [index_S2(V_dip, p) for p in z_dip]
print("Dipole S2:", ind_dip, "sum =", sum(ind_dip))

# 2. 四极梯度场: 势函数 x 平方减 y 平方在 S2 上的切梯度
def V_quad(p):
    g = np.array([2.0 * p[0], -2.0 * p[1], 0.0])
    return g - np.dot(g, p) * p

z_quad = [
    np.array([1., 0., 0.]), np.array([-1., 0., 0.]),
    np.array([0., 1., 0.]), np.array([0., -1., 0.]),
    np.array([0., 0., 1.]), np.array([0., 0., -1.]),
]
ind_quad = [index_S2(V_quad, p) for p in z_quad]
print("Quadrupole S2:", ind_quad, "sum =", sum(ind_quad))

# 3. 单零点场: 唯一零点在北极 N=(0,0,1), 指标 +2
def V_single(p):
    x, y, z = p
    return np.array([1.0 - z - x*x, -x*y, x*(1.0 - z)])

ind_s = index_S2(V_single, np.array([0.0, 0.0, 1.0]))
print("Single-zero S2 at N:", ind_s)

# 4. 环面 T2: V(th, ph) = (sin th, sin ph)
zeros_T2 = [(0., 0.), (0., np.pi), (np.pi, 0.), (np.pi, np.pi)]
ind_T2 = [int(np.sign(np.cos(a) * np.cos(b)))
          for a, b in zeros_T2]
print("Torus T2:", ind_T2, "sum =", sum(ind_T2))
```

**实际运行输出与解读**：

```text
Dipole S2: [1, 1] sum = 2
Quadrupole S2: [1, 1, 1, 1, -1, -1] sum = 2
Single-zero S2 at N: 2
Torus T2: [1, -1, -1, 1] sum = 0
```

在 $S^2$ 上，四极梯度场的极大值点 $(\pm 1,0,0)$ 与极小值点 $(0,\pm 1,0)$ 指标均为 $+1$，而两个鞍点 $(0,0,\pm 1)$ 指标均为 $-1$，六点总和 $4\times 1 + 2\times(-1)=2$；单零点场在北极的二阶退化零点由环绕数精准检出指标 $+2$，印证无论零点个数与阶数如何变化，指标总和恒等于 $\chi(S^2)=2$（环面上恒等于 $\chi(T^2)=0$）。

## 第 2 章\quad向量场流、Lie 导数与 Frobenius 可积性

**2.1.** (a) 对 $X=x\partial_x+2y\partial_y$，常微分方程组 $\dot{x}=x,\ \dot{y}=2y$ 解得全局流

$$
\Phi_t^X(x,y) = (e^t x,\, e^{2t} y).
$$

对 $Y=-y\partial_x+x\partial_y$，方程组 $\dot{x}=-y,\ \dot{y}=x$ 解得平面旋转全局流

$$
\Phi_s^Y(x,y) = (x\cos s - y\sin s,\, x\sin s + y\cos s).
$$

利用坐标公式 (2.1) 计算 Lie 括号：

$$
\begin{aligned}
[X,Y] &= \bigl(x\partial_x(-y)+2y\partial_y(-y) - (-y\partial_x(x)+x\partial_y(x))\bigr)\partial_x \\
        &\quad + \bigl(x\partial_x(x)+2y\partial_y(x) - (-y\partial_x(2y)+x\partial_y(2y))\bigr)\partial_y \\
        &= -y\,\partial_x - x\,\partial_y \neq 0.
\end{aligned}
$$

因 $[X,Y]\neq 0$，由定理 2.9 知两流不可交换。直接检验亦可确认：在点 $(1,0)$ 处取 $s=\pi/2, t=1$，得 $\Phi_1^X(\Phi_{\pi/2}^Y(1,0))=\Phi_1^X(0,1)=(0,e^2)$，而 $\Phi_{\pi/2}^Y(\Phi_1^X(1,0))=\Phi_{\pi/2}^Y(e,0)=(0,e)\neq(0,e^2)$。

(b) 对 $Z=(1+x^2)\partial_x$，分离变量 $\frac{\mathrm{d} x}{1+x^2}=\mathrm{d} t$ 积分得 $\arctan x - \arctan x_0 = t$，故极大积分曲线为

$$
\gamma_{x_0}(t) = \tan(t + \arctan x_0),
$$

其极大存在区间为 $\bigl(-\tfrac{\pi}{2}-\arctan x_0,\, \tfrac{\pi}{2}-\arctan x_0\bigr)$，长度恒为有限值 $\pi$。故 $Z$ 在 ${\mathbb{R}}$ 上不完备。

**2.2.** 对坐标 1-形式 $\mathrm{d} x$，套用 (2.2) 作用于任意坐标基向量 $\partial_{x^j}$（记 $x^1=x,x^2=y,x^3=z$）：

$$
(\mathcal{L}_X\mathrm{d} x)(\partial_{x^j})
  = X(\mathrm{d} x(\partial_{x^j})) - \mathrm{d} x([X,\partial_{x^j}])
  = 0 - \mathrm{d} x\!\left(-\frac{\partial X}{\partial x^j}\right)
  = \frac{\partial F}{\partial x^j},
$$

即 $\mathcal{L}_X(\mathrm{d} x)=\mathrm{d} F = F_x\mathrm{d} x + F_y\mathrm{d} y + F_z\mathrm{d} z$。同理 $\mathcal{L}_X(\mathrm{d} y)=\mathrm{d} G$，$\mathcal{L}_X(\mathrm{d} z)=\mathrm{d} H$。由楔积的 Leibniz 法则及 $\mathrm{d} x\wedge\mathrm{d} x=0$ 等交错性质得

$$
\begin{aligned}
\mathcal{L}_X\mu &= (\mathcal{L}_X\mathrm{d} x)\wedge\mathrm{d} y\wedge\mathrm{d} z
              + \mathrm{d} x\wedge(\mathcal{L}_X\mathrm{d} y)\wedge\mathrm{d} z
              + \mathrm{d} x\wedge\mathrm{d} y\wedge(\mathcal{L}_X\mathrm{d} z) \\
             &= \mathrm{d} F\wedge\mathrm{d} y\wedge\mathrm{d} z
              + \mathrm{d} x\wedge\mathrm{d} G\wedge\mathrm{d} z
              + \mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} H \\
             &= \left(\frac{\partial F}{\partial x}
                + \frac{\partial G}{\partial y}
                + \frac{\partial H}{\partial z}\right)
                \mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z
              = (\operatorname{div} X)\,\mu.
\end{aligned}
$$

与 (2.3) 类似，沿流满足 $\frac{\mathrm{d}}{\mathrm{d} t}(\Phi_t^*\mu)=\Phi_t^*(\mathcal{L}_X\mu)=\Phi_t^*((\operatorname{div} X)\mu)$。故若 $\operatorname{div} X\equiv 0$，则 $\frac{\mathrm{d}}{\mathrm{d} t}(\Phi_t^*\mu)\equiv 0$，由 $\Phi_0^*\mu=\mu$ 立得 $\Phi_t^*\mu=\mu$，即局部流保体积。

**2.3.** (a) 由定理 2.13（取 $n-k=1$），$\mathcal{D}=\ker\omega$ 完全可积当且仅当局部存在 1-形式 $\theta$ 使 $\mathrm{d}\omega=\theta\wedge\omega$。

若 $\mathrm{d}\omega=\theta\wedge\omega$，则 $\omega\wedge\mathrm{d}\omega = \omega\wedge\theta\wedge\omega = -\theta\wedge(\omega\wedge\omega) = 0$。

反之，假设 $\omega\wedge\mathrm{d}\omega = 0$。因 $\omega$ 处处非零，在任意点 $p$ 邻域 $U$ 内可将 $\omega$ 扩充为光滑局部余标架 $\{\omega, \eta^1,\dots,\eta^{n-1}\}$。将 2-形式 $\mathrm{d}\omega$ 展开为

$$
\mathrm{d}\omega = \theta\wedge\omega + \sum_{1\le a<b\le n-1} h_{ab}\,\eta^a\wedge\eta^b,
$$

其中 $\theta\in\Omega^1(U)$ 汇集一切含 $\omega$ 因子的项。两边左楔 $\omega$ 并利用 $\omega\wedge\omega=0$：

$$
0 = \omega\wedge\mathrm{d}\omega
    = \sum_{1\le a<b\le n-1} h_{ab}\,\omega\wedge\eta^a\wedge\eta^b.
$$

由于 $\{\omega\wedge\eta^a\wedge\eta^b : 1\le a<b\le n-1\}$ 在 $\bigwedge^3 T^*U$ 中线性无关，必有全部系数 $h_{ab}\equiv 0$，即 $\mathrm{d}\omega=\theta\wedge\omega$，从而 $\mathcal{D}$ 完全可积。

(b) 对 $\eta = yz\,\mathrm{d} x + xz\,\mathrm{d} y + xy\,\mathrm{d} z$，注意 $\eta = \mathrm{d}(xyz)$ 是恰当 1-形式，故 $\mathrm{d}\eta = 0$，从而 $\eta\wedge\mathrm{d}\eta=0$，所定义分布在 $\eta$ 的非零点集（${\mathbb{R}}^3$ 去掉三条坐标轴，坐标轴上 $\eta=0$ 故 $\ker\eta$ 不是 2 维分布）上完全可积。其积分子流形族即水平曲面族 $xyz = c$（$c\in{\mathbb{R}}$）在该开集中的连通分支。

对 $\alpha=\mathrm{d} z - y\,\mathrm{d} x$，有 $\mathrm{d}\alpha = -\mathrm{d} y\wedge\mathrm{d} x = \mathrm{d} x\wedge\mathrm{d} y$，计算得

$$
\alpha\wedge\mathrm{d}\alpha = \mathrm{d} z\wedge\mathrm{d} x\wedge\mathrm{d} y
  = \mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z \neq 0,
$$

故 $\ker\alpha$ 处处不可积。

**2.4.** (a) 设 $X,Y\in{\mathfrak{g}}$，则对任意 $g\in G$ 有 $(L_g)_*X=X$ 与 $(L_g)_*Y=Y$。因 $L_g$ 为微分同胚，由命题 2.4(4) 得

$$
(L_g)_*[X,Y] = [(L_g)_*X, (L_g)_*Y] = [X,Y],
$$

故 $[X,Y]\in{\mathfrak{g}}$，${\mathfrak{g}}$ 构成 ${\mathfrak{X}}(G)$ 的李子代数。

考察线性映射 $\operatorname{ev}_e:{\mathfrak{g}}\to T_eG,\ X\mapsto X_e$。若 $X_e=0$，则对所有 $g\in G$，有 $X_g = (\mathrm{d} L_g)_e(X_e)=0$，故 $\operatorname{ev}_e$ 单射。反之，对任意 $v\in T_eG$，定义向量场 $X^v_g \coloneqq (\mathrm{d} L_g)_e(v)$。它显然左不变：对任意 $h,g\in G$，由 $L_h\circ L_g=L_{hg}$ 及链式法则得

$$
(\mathrm{d} L_h)_g(X^v_g) = (\mathrm{d} L_h)_g(\mathrm{d} L_g)_e(v) = (\mathrm{d} L_{hg})_e(v) = X^v_{hg}.
$$

又因群乘法 $m:G\times G\to G$ 光滑，$g\mapsto (\mathrm{d} L_g)_e(v)=\mathrm{d} m_{(g,e)}(0_g, v)$ 为光滑截面，即 $X^v\in{\mathfrak{g}}$ 且 $\operatorname{ev}_e(X^v)=v$。故 $\operatorname{ev}_e:{\mathfrak{g}}\xrightarrow{\sim} T_eG$ 是线性同构。

(b) 设 $X\in{\mathfrak{g}}$，记过单位元 $e$ 的极大积分曲线为 $\gamma:(a,b)\to G$（含 $0\in(a,b)$）。对任意 $g\in G$，因 $X$ 左不变，曲线 $\sigma_g(t)\coloneqq L_g(\gamma(t))=g\cdot\gamma(t)$ 满足 $\sigma_g(0)=g$ 且

$$
\dot{\sigma}_g(t) = (\mathrm{d} L_g)_{\gamma(t)}(\dot{\gamma}(t))
  = (\mathrm{d} L_g)_{\gamma(t)}(X_{\gamma(t)}) = X_{g\cdot\gamma(t)} = X_{\sigma_g(t)}.
$$

因此 $\sigma_g(t)$ 是 $X$ 过 $g$ 的积分曲线，其存在区间至少包含统一的 $(a,b)$。特别取 $\varepsilon>0$ 使 $(-\varepsilon,\varepsilon)\subseteq(a,b)$，则局部流 $\Phi_t^X(g)=g\cdot\gamma(t)$ 对**一切** $g\in G$ 与 $|t|<\varepsilon$ 均有定义。与定理 2.2(2) 证明完全相同，利用一致时间步长 $\varepsilon$ 通过有限次复合将 $\Phi_t^X$ 延拓至全部 ${\mathbb{R}}\times G$，并保持 $\Phi_t^X(g)=g\cdot\Phi_t^X(e)$ 恒成立。故 $X$ 完备。

**2.5.** 引入四元光滑函数

$$
F(s_1,s_2,s_3,s_4) \coloneqq f\bigl(\Phi_{-s_4}^Y\circ\Phi_{-s_3}^X\circ\Phi_{s_2}^Y\circ\Phi_{s_1}^X(p)\bigr),
$$

则 $(f\circ c)(t) = F(t,t,t,t)$。记 $g(t)=(f\circ c)(t)$，由多元链式法则有

$$
g'(0) = \sum_{i=1}^4 \partial_i F(0), \qquad
  g''(0) = \sum_{i=1}^4 \partial_i^2 F(0)
         + 2\sum_{1\le i<j\le 4}\partial_i\partial_j F(0).
$$

逐项计算各一阶与二阶偏导在原点 $0=(0,0,0,0)$ 处的值。注意对任意光滑函数 $h$，由流的定义 $\left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=0}(h\circ\Phi_s^X)=Xh$ 及 $\left.\frac{\mathrm{d}^2}{\mathrm{d} s^2}\right|_{s=0}(h\circ\Phi_s^X)=X^2 h$（类似对 $\Phi_{-s}^X$ 给 $-Xh$ 与 $+X^2 h$）：

- 一阶偏导：$\partial_1 F(0)=X_p f$，$\partial_2 F(0)=Y_p f$，$\partial_3 F(0)=-X_p f$，$\partial_4 F(0)=-Y_p f$。四者之和恰为 $g'(0) = Xf+Yf-Xf-Yf = 0$。
- 纯二阶偏导：$\partial_1^2 F(0)=X_p(Xf)$，$\partial_2^2 F(0)=Y_p(Yf)$，$\partial_3^2 F(0)=X_p(Xf)$，$\partial_4^2 F(0)=Y_p(Yf)$，其和为 $2X^2 f + 2Y^2 f$（在点 $p$ 求值）。
- 混合二阶偏导（对 $i<j$，令其余变量为 $0$，先对后作用的流变量 $s_j$ 求导，再对先作用的流变量 $s_i$ 求导）：
  
$$
\begin{aligned}
\partial_1\partial_2 F(0) &= \partial_{s_1}|_0\partial_{s_2}|_0 f(\Phi_{s_2}^Y(\Phi_{s_1}^X(p))) = X_p(Yf), \\
    \partial_1\partial_3 F(0) &= \partial_{s_1}|_0\partial_{s_3}|_0 f(\Phi_{-s_3}^X(\Phi_{s_1}^X(p))) = -X_p(Xf), \\
    \partial_1\partial_4 F(0) &= \partial_{s_1}|_0\partial_{s_4}|_0 f(\Phi_{-s_4}^Y(\Phi_{s_1}^X(p))) = -X_p(Yf), \\
    \partial_2\partial_3 F(0) &= \partial_{s_2}|_0\partial_{s_3}|_0 f(\Phi_{-s_3}^X(\Phi_{s_2}^Y(p))) = -Y_p(Xf), \\
    \partial_2\partial_4 F(0) &= \partial_{s_2}|_0\partial_{s_4}|_0 f(\Phi_{-s_4}^Y(\Phi_{s_2}^Y(p))) = -Y_p(Yf), \\
    \partial_3\partial_4 F(0) &= \partial_{s_3}|_0\partial_{s_4}|_0 f(\Phi_{-s_4}^Y(\Phi_{-s_3}^X(p))) = +X_p(Yf).
\end{aligned}
$$

将六项混合偏导相加，得

$$
\sum_{i<j}\partial_i\partial_j F(0)
  = (XY - X^2 - XY - YX - Y^2 + XY)f\big|_p
  = \bigl(XY - YX - X^2 - Y^2\bigr)f\big|_p.
$$

代入 $g''(0)$ 公式，所有 $X^2 f$ 与 $Y^2 f$ 项精确抵消：

$$
g''(0) = 2(X^2 + Y^2)f\big|_p + 2(XY - YX - X^2 - Y^2)f\big|_p
         = 2\,[X,Y]_p(f).
$$

在 $p$ 附近局部坐标下，令 $f$ 依次取坐标函数 $x^k$，由 Taylor 展开 $x^k(c(t))=x^k(p)+t g'(0)+\tfrac12 t^2 g''(0)+O(t^3)$ 即得 $c(t) = p + t^2[X,Y]_p + O(t^3)$。

**2.6.** 记 $X_1=(\cos\theta,\sin\theta,\tan\phi,0)$，$X_2=(0,0,0,1)$。解析计算可得：

$$
B_1 = [X_1,X_2] = (0,0,-\sec^2\phi,0), \quad
  B_2 = [X_1,B_1] = (-\sin\theta\sec^2\phi,\cos\theta\sec^2\phi,0,0).
$$

在构型空间 ${\mathbb{R}}^2\times S^1\times(-\tfrac{\pi}{2},\tfrac{\pi}{2})$ 的任意点 $q=(x,y,\theta,\phi)$ 处，将这四个向量排成列矩阵，直接按行展开算得其行列式为

$$
\det[X_1, X_2, B_1, B_2] = \sec^4\phi \ge 1 > 0.
$$

特别在原点 $q_0=(0,0,0,0)$ 处四向量依次为 $e_1,e_4,-e_3,e_2$，矩阵满秩为 $4$。由于 $\{X_1,X_2,B_1,B_2\}$ 在连通构型空间上处处满秩，控制分布处处满足 Hörmander 括号生成条件；由定理 2.17 知，前轮转向汽车通过进退和转向即可到达任意目标姿态。

由于侧移 $B_2=[X_1,[X_1,X_2]]$ 属二阶嵌套括号，令一阶交换子 $C(\varepsilon)=\Phi_{X_2}^{-\varepsilon}\Phi_{X_1}^{-\varepsilon}\Phi_{X_2}^{\varepsilon}\Phi_{X_1}^{\varepsilon}$（近似 $\Phi_{B_1}^{\varepsilon^2}$），再构造 10 段嵌套控制环路 $C^{-1}(\varepsilon)\circ\Phi_{X_1}^{-\varepsilon}\circ C(\varepsilon)\circ\Phi_{X_1}^{\varepsilon}(q_0)$。解析积分可知其精确终点满足 $\Delta x=\varepsilon\bigl(1-\cos(\varepsilon\tan\varepsilon)\bigr)=\tfrac{1}{2}\varepsilon^5+O(\varepsilon^7)$、$\Delta y=\varepsilon\sin(\varepsilon\tan\varepsilon)=\varepsilon^3+O(\varepsilon^5)$ 与 $\Delta\theta=\Delta\phi=0$，主导位移恰为 $+\varepsilon^3[X_1,B_1]_{q_0}=(0,+\varepsilon^3,0,0)$。自包含代码如下：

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

def lie_br(X, Y, p):
    return num_jac(Y, p) @ X(p) - num_jac(X, p) @ Y(p)

def rk4(vf, y0, T, steps=80):
    y = np.array(y0, dtype=float)
    dt = T / steps
    for _ in range(steps):
        k1 = vf(y)
        k2 = vf(y + 0.5 * dt * k1)
        k3 = vf(y + 0.5 * dt * k2)
        k4 = vf(y + dt * k3)
        y = y + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
    return y

# 4D 汽车模型: 状态 (x, y, theta, phi)
XC = lambda p: np.array([np.cos(p[2]), np.sin(p[2]),
                         np.tan(p[3]), 0.0])
YC = lambda p: np.array([0.0, 0.0, 0.0, 1.0])
B1 = lambda p: lie_br(XC, YC, p)
B2 = lambda p: lie_br(XC, B1, p)

q0 = np.zeros(4)
M = np.column_stack([XC(q0), YC(q0), B1(q0), B2(q0)])
print("Lie basis matrix at 0:\n", np.round(M, 6))
print("Rank =", np.linalg.matrix_rank(M))

def comm(p, e):
    for vf, sgn in [(XC, 1), (YC, 1), (XC, -1), (YC, -1)]:
        p = rk4(vf, p, sgn * e)
    return p

def comm_inv(p, e):
    for vf, sgn in [(YC, 1), (XC, 1), (YC, -1), (XC, -1)]:
        p = rk4(vf, p, sgn * e)
    return p

# 10 段嵌套交换子环路生成三阶主导侧移
print("eps   dx        dy        dy/e3    dth      dphi")
for eps in [0.4, 0.2, 0.1, 0.05]:
    p = rk4(XC, q0, eps)
    p = comm(p, eps)
    p = rk4(XC, p, -eps)
    p = comm_inv(p, eps)
    print(f"{eps:.2f}  {p[0]:+.2e} {p[1]:+.6f} "
          f"{p[1]/eps**3:.6f} {p[2]:+.1e} {p[3]:+.1e}")
```

**实际运行输出与解读**：

```text
Lie basis matrix at 0:
 [[ 1.  0.  0.  0.]
 [ 0.  0.  0.  1.]
 [ 0.  0. -1.  0.]
 [ 0.  1.  0.  0.]]
Rank = 4
eps   dx        dy        dy/e3    dth      dphi
0.40  +5.71e-03 +0.067325 1.051952 +2.1e-17 -4.3e-17
0.20  +1.64e-04 +0.008106 1.013273 +7.8e-18 -2.2e-17
0.10  +5.03e-06 +0.001003 1.003330 +2.2e-19 -1.1e-17
0.05  +1.57e-07 +0.000125 1.000833 +2.2e-19 -5.4e-18
```

数值结果完全印证解析预测：矩阵满秩为 $4$，10 段闭合环路结束后车头朝向误差 $\Delta\theta$ 与方向盘转角误差 $\Delta\phi$ 均落于机器零精度 $10^{-17}$–$10^{-19}$ 量级；净侧移 $\Delta y$ 满足三次方标度律 $\Delta y/\varepsilon^3\to +1$，步长减半时高阶偏差按 $1/4$ 倍衰减；纵向残差 $\Delta x$ 并非精确为零，而是按五次方律 $\tfrac{1}{2}\varepsilon^5$ 快速衰减，步长减半时约缩为 $1/32$。这从计算层面精确解释了为何实际汽车平行泊车比理想独轮车需要更复杂的三阶“揉库”动作。

## 第 3 章\quad外微分形式、Stokes 定理与 de Rham 上同调

**3.1.** 记 $\alpha = P\,\mathrm{d} x + Q\,\mathrm{d} y + R\,\mathrm{d} z$，其中 $P = y^2 z + x$，$Q = 2xyz - z^3$，$R = xy^2 - 3yz^2 + 2z$。按外微分局部公式 (3.2) 逐项求偏导：

$$
\begin{aligned}
\frac{\partial Q}{\partial x} - \frac{\partial P}{\partial y} &= 2yz - 2yz = 0, \\
  \frac{\partial R}{\partial y} - \frac{\partial Q}{\partial z} &= (2xy - 3z^2) - (2xy - 3z^2) = 0, \\
  \frac{\partial P}{\partial z} - \frac{\partial R}{\partial x} &= y^2 - y^2 = 0.
\end{aligned}
$$

因此 $\mathrm{d}\alpha = 0$，显然亦有 $\mathrm{d}^2\alpha = \mathrm{d}(0) = 0$。因 ${\mathbb{R}}^3$ 是星形区域，由 Poincaré 引理（推论 3.17）知闭形式 $\alpha$ 必恰当。逐次积分求势函数 $f$：由 $\partial_x f = y^2 z + x$ 得 $f(x,y,z) = xy^2 z + \frac{1}{2}x^2 + g(y,z)$；代入 $\partial_y f = 2xyz + \partial_y g = 2xyz - z^3$ 得 $\partial_y g = -z^3$，故 $g(y,z) = -yz^3 + h(z)$；最后由 $\partial_z f = xy^2 - 3yz^2 + h'(z) = R$ 得 $h'(z) = 2z$，即 $h(z) = z^2 + C$。综上，

$$
f(x,y,z) = xy^2 z + \frac{1}{2}x^2 - yz^3 + z^2 + C \quad (C \in {\mathbb{R}})
$$

满足 $\mathrm{d} f = \alpha$。

**3.2.** (a) 直接外微分得

$$
\mathrm{d}\omega = \mathrm{d} x \wedge \mathrm{d} y \wedge \mathrm{d} z + \mathrm{d} y \wedge \mathrm{d} z \wedge \mathrm{d} x + \mathrm{d} z \wedge \mathrm{d} x \wedge \mathrm{d} y = 3\,\mathrm{d} x \wedge \mathrm{d} y \wedge \mathrm{d} z.
$$

利用内积的反导子律 $\iota_X(\mathrm{d} y\wedge\mathrm{d} z) = y\,\mathrm{d} z - z\,\mathrm{d} y$ 等，算得

$$
\begin{aligned}
\iota_X\omega &= x(y\,\mathrm{d} z - z\,\mathrm{d} y) + y(z\,\mathrm{d} x - x\,\mathrm{d} z) + z(x\,\mathrm{d} y - y\,\mathrm{d} x) = 0.
\end{aligned}
$$

再算 $\iota_X\mathrm{d}\omega = 3\,\iota_X(\mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z) = 3(x\,\mathrm{d} y\wedge\mathrm{d} z + y\,\mathrm{d} z\wedge\mathrm{d} x + z\,\mathrm{d} x\wedge\mathrm{d} y) = 3\omega$。另一方面，$X$ 生成的全局伸缩流为 $\phi_t(x,y,z) = (e^t x, e^t y, e^t z)$，拉回给出 $\phi_t^*\omega = e^{3t}\omega$，在 $t=0$ 处求导得 $\mathcal{L}_X\omega = 3\omega$。于是 $\mathrm{d}(\iota_X\omega) + \iota_X(\mathrm{d}\omega) = 0 + 3\omega = \mathcal{L}_X\omega$，Cartan 魔术公式得证。

(b) 在 (a) 中已算出 $\iota_X(\mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z) = \omega$。在单位球面 $S^2$ 上任意点 $p$，径向向量 $X_p$ 是 $S^2$ 的单位外法向；若 $(v_1, v_2)$ 是 $T_p S^2$ 的正定向标准正交基，则 $(X_p, v_1, v_2)$ 是 ${\mathbb{R}}^3$ 的正定向标准正交基，故 $(i^*\omega)_p(v_1, v_2) = (\mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z)(X_p, v_1, v_2) = 1 > 0$，证明 $i^*\omega$ 是 $S^2$ 上处处非零的面积形式。由广义 Stokes 定理（定理 3.12）应用于单位实心球 $B^3$，有

$$
\int_{S^2} i^*\omega = \int_{B^3} \mathrm{d}\omega = 3 \int_{B^3} \mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z = 3 \cdot \frac{4\pi}{3} = 4\pi.
$$

**3.3.** (a) 写矩阵元素 $A = (A^i{}_j), B = (B^j{}_k)$，由标量形式的分级交换律得

$$
\begin{aligned}
\operatorname{tr}(A \wedge B) &= \sum_{i,j} A^i{}_j \wedge B^j{}_i = \sum_{i,j} (-1)^{pq} B^j{}_i \wedge A^i{}_j = (-1)^{pq}\operatorname{tr}(B \wedge A).
\end{aligned}
$$

特别地，对偶数个 $1$-形式的楔积，如 $\operatorname{tr}(\theta^{\wedge 4}) = \operatorname{tr}(\theta \wedge \theta^{\wedge 3}) = (-1)^{1 \cdot 3}\operatorname{tr}(\theta^{\wedge 3}\wedge\theta) = -\operatorname{tr}(\theta^{\wedge 4})$，故 $\operatorname{tr}(\theta^{\wedge 4}) = 0$。

(b) 因 $\operatorname{tr}$ 为常系数线性泛函，与 $\mathrm{d}$ 交换。利用分级 Leibniz 律与 Maurer–Cartan 方程 $\mathrm{d}\theta = -\theta \wedge \theta$，得

$$
\begin{aligned}
\mathrm{d}\eta &= \operatorname{tr}\bigl(\mathrm{d}\theta \wedge \theta \wedge \theta - \theta \wedge \mathrm{d}\theta \wedge \theta + \theta \wedge \theta \wedge \mathrm{d}\theta\bigr) \\
  &= \operatorname{tr}\bigl(-\theta^{\wedge 4} + \theta^{\wedge 4} - \theta^{\wedge 4}\bigr) = -\operatorname{tr}(\theta^{\wedge 4}) = 0.
\end{aligned}
$$

(c) 对 $G = \mathrm{SU}(2)$，取李代数 ${\mathfrak{su}}(2)$ 的基 $E_1 = \frac{1}{2}\begin{pmatrix} i & 0 \\ 0 & -i \end{pmatrix}$，$E_2 = \frac{1}{2}\begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$，$E_3 = \frac{1}{2}\begin{pmatrix} 0 & i \\ i & 0 \end{pmatrix}$，它们满足 $E_1 E_2 = \frac{1}{2}E_3$（循环轮换）及 $E_k^2 = -\frac{1}{4}I$，故 $\operatorname{tr}(E_1 E_2 E_3) = \frac{1}{2}\operatorname{tr}(E_3^2) = -\frac{1}{4}$。在单位元 $e$ 处，由 $\theta_e(E_a) = E_a$ 及 $3$-形式楔积定义（对 $S_3$ 中 6 个置换按符号求和），有

$$
\eta_e(E_1, E_2, E_3) = \sum_{\sigma \in S_3}\operatorname{sgn}(\sigma)\,\operatorname{tr}(E_{\sigma(1)}E_{\sigma(2)}E_{\sigma(3)}).
$$

每个偶置换给出 $-\frac{1}{4}$，每个奇置换给出 $+\frac{1}{4}$（因 $E_a E_b = -E_b E_a$ 对 $a \neq b$），故 $\eta_e(E_1, E_2, E_3) = 3(-\frac{1}{4}) - 3(\frac{1}{4}) = -\frac{3}{2} \neq 0$。因为 $\eta$ 左不变，所以 $\eta$ 是 $\mathrm{SU}(2) \cong S^3$ 上处处非零的体积形式；由推论 3.14(1) 知 $\int_{\mathrm{SU}(2)}\eta \neq 0$，因此 $[\eta] \neq 0$ 生成 $H^3_{\mathrm{dR}}(\mathrm{SU}(2)) \cong {\mathbb{R}}$。

**3.4.** 记 $v(x) \coloneqq x - F(x) \neq 0$，单位方向向量 $u(x) \coloneqq v(x)/\|v(x)\|$。从 $x$ 出发沿方向 $u(x)$ 作射线 $\{x + s\,u(x) : s \ge 0\}$，其与 $S^{n-1}$ 的唯一交点写作 $r(x) = x + s(x)\,u(x)$，其中唯一非负根为

$$
s(x) = -\langle x, u(x)\rangle + \sqrt{\langle x, u(x)\rangle^2 + 1 - \|x\|^2}
$$

（等价地，以 $F(x)$ 为起点写作 $r(x) = F(x) + t(x)\,v(x)$，其中 $t(x) = 1 + s(x)/\|v(x)\|$）。引用第 1 章习题 1.4(b) 解答中的射线收缩光滑性结论：在 $B^n$ 上恒有 $1 - \|x\|^2 \ge 0$，且在边界 $\|x\| = 1$ 处因 $F(x) \in B^n$ 与 $F(x) \neq x$ 必有 $\langle x, u(x)\rangle = \frac{1 - \langle x, F(x)\rangle}{\|x - F(x)\|} > 0$，故根号内判别式在 $B^n$ 上严格为正，从而 $s(x)$ 与 $r : B^n \to S^{n-1}$ 处处光滑；又当 $x \in S^{n-1}$ 时 $1 - \|x\|^2 = 0$ 且 $\langle x, u(x)\rangle > 0$，立即给出 $s(x) = 0$（即 $t(x) = 1$），故 $r|_{S^{n-1}} = \mathrm{id}_{S^{n-1}}$。

**3.5.** 取 $V \coloneqq \{p \in {\mathbb{R}}^3 : \operatorname{dist}(p, C) < \frac{1}{2}\}$ 为圆周 $C$ 的开管状邻域，则 $V \cong S^1 \times D^2$，光滑同伦等价于 $S^1$。交集 $M \cap V = V \setminus C \cong S^1 \times (D^2 \setminus \{0\})$ 光滑形变收缩至环面 $S^1 \times S^1 = T^2$。由同伦不变性（定理 3.16）及例 3.19：

$$
\begin{aligned}
H^k_{\mathrm{dR}}(V) &\cong H^k_{\mathrm{dR}}(S^1) \cong ({\mathbb{R}}, {\mathbb{R}}, 0, 0), \\
  H^k_{\mathrm{dR}}(M \cap V) &\cong H^k_{\mathrm{dR}}(T^2) \cong ({\mathbb{R}}, {\mathbb{R}}^2, {\mathbb{R}}, 0),
\end{aligned}
$$

且对 ${\mathbb{R}}^3 = M \cup V$ 由 Poincaré 引理有 $H^0_{\mathrm{dR}}({\mathbb{R}}^3) \cong {\mathbb{R}}$，$H^k_{\mathrm{dR}}({\mathbb{R}}^3) = 0$（$k \ge 1$）。将其代入 Mayer–Vietoris 序列 (3.10)：

1. **$k=0$**：$0 \to {\mathbb{R}} \to H^0(M) \oplus {\mathbb{R}} \xrightarrow{j_0^*} {\mathbb{R}} \to H^1({\mathbb{R}}^3) = 0$。因 $M$ 显然连通，亦可直接由维数交错和得 $H^0_{\mathrm{dR}}(M) \cong {\mathbb{R}}$。
2. **$k=1$**：由于 $H^1({\mathbb{R}}^3) = H^2({\mathbb{R}}^3) = 0$，序列截断为同构
  
$$
0 \longrightarrow H^1_{\mathrm{dR}}(M) \oplus H^1_{\mathrm{dR}}(V) \xrightarrow{\;j_1^*\;} H^1_{\mathrm{dR}}(M \cap V) \longrightarrow 0.
$$

  已知 $H^1_{\mathrm{dR}}(V) \cong {\mathbb{R}}$ 与 $H^1_{\mathrm{dR}}(M \cap V) \cong {\mathbb{R}}^2$，故由维数公式立得 $H^1_{\mathrm{dR}}(M) \cong {\mathbb{R}}$。
3. **$k=2$**：由于 $H^2({\mathbb{R}}^3) = H^3({\mathbb{R}}^3) = 0$ 且 $H^2_{\mathrm{dR}}(V) = 0$，序列截断为同构
  
$$
0 \longrightarrow H^2_{\mathrm{dR}}(M) \oplus 0 \xrightarrow{\;j_2^*\;} H^2_{\mathrm{dR}}(M \cap V) \cong {\mathbb{R}} \longrightarrow 0,
$$

  故 $H^2_{\mathrm{dR}}(M) \cong {\mathbb{R}}$。
4. **$k=3$**：因 $H^3_{\mathrm{dR}}(V) = H^3_{\mathrm{dR}}(M\cap V) = H^3_{\mathrm{dR}}({\mathbb{R}}^3) = 0$（且 $M$ 非紧无顶阶障碍），序列 $0 \to H^3_{\mathrm{dR}}(M) \oplus 0 \to 0$ 给出 $H^3_{\mathrm{dR}}(M) = 0$。

综上，$H^0_{\mathrm{dR}}(M) \cong H^1_{\mathrm{dR}}(M) \cong H^2_{\mathrm{dR}}(M) \cong {\mathbb{R}}$，$H^3_{\mathrm{dR}}(M) = 0$（几何上 ${\mathbb{R}}^3 \setminus C$ 同伦等价于 $S^1 \vee S^2$）。可显式写出两类非平凡生成元：

- 对 $H^1_{\mathrm{dR}}(M)$，取光滑映射 $F : {\mathbb{R}}^3 \setminus C \to {\mathbb{R}}^2 \setminus \{0\}$，$F(x,y,z) = (x^2+y^2-1, z)$，拉回穿孔平面角形式 $\omega$ 得闭 $1$-形式
  
$$
\alpha_1 \coloneqq F^*\omega
    = \frac{-2z(x\,\mathrm{d} x + y\,\mathrm{d} y) + (x^2+y^2-1)\,\mathrm{d} z}{(x^2+y^2-1)^2 + z^2}.
$$

  它在整个 ${\mathbb{R}}^3 \setminus C$（含 $z$ 轴）上处处光滑且闭，沿环绕 $C$ 一周的小经圈 $\gamma(t) = (1+\varepsilon\cos t, 0, \varepsilon\sin t)$ 积分得 $\int_\gamma \alpha_1 = 2\pi \neq 0$，故 $[\alpha_1]$ 生成 $H^1_{\mathrm{dR}}(M)$（测量环路与 $C$ 的环绕数）。
- 对 $H^2_{\mathrm{dR}}(M)$，任取 $p_0 = (1,0,0) \in C$，以 $p_0$ 为中心的立体角闭 $2$-形式
  
$$
\eta_{p_0} \coloneqq \frac{(x-1)\,\mathrm{d} y\wedge\mathrm{d} z + y\,\mathrm{d} z\wedge\mathrm{d} x + z\,\mathrm{d} x\wedge\mathrm{d} y}{\bigl((x-1)^2 + y^2 + z^2\bigr)^{3/2}}
$$

  在 ${\mathbb{R}}^3 \setminus C \subset {\mathbb{R}}^3 \setminus \{p_0\}$ 上光滑且闭，沿包围整个圆周 $C$ 的大球面 $S^2_2$（半径 $2$）积分得 $4\pi \neq 0$，故 $[\eta_{p_0}]$ 生成 $H^2_{\mathrm{dR}}(M)$。

**3.6.** 先证 $\eta$ 为闭形式：记 $r = (x^2+y^2+z^2)^{1/2}$，由 $\partial_x(x r^{-3}) = r^{-3} - 3x^2 r^{-5}$ 及其对 $y, z$ 的轮换，得

$$
\mathrm{d}\eta = \bigl(3r^{-3} - 3(x^2+y^2+z^2)r^{-5}\bigr)\,\mathrm{d} x\wedge\mathrm{d} y\wedge\mathrm{d} z = 0.
$$

对椭球面 $(x,y,z) = (c_x + a\sin\phi\cos\theta,\, c_y + b\sin\phi\sin\theta,\, c_z + c\cos\phi)$（$\phi \in [0,\pi], \theta \in [0,2\pi]$），拉回 $\mathrm{d} y\wedge\mathrm{d} z$ 等三个面积分量得到外法向面积元 $(n_x, n_y, n_z)\,\mathrm{d}\phi\mathrm{d}\theta = (bc\sin^2\phi\cos\theta,\, ac\sin^2\phi\sin\theta,\, ab\sin\phi\cos\phi)\,\mathrm{d}\phi\mathrm{d}\theta$。数值验证代码如下：

```python
import numpy as np
from scipy.integrate import dblquad

# 计算立体角闭 2-形式沿任意椭球面的外法向通量
def solid_angle_flux(cx, cy, cz, a, b, c):
    def f(phi, th):
        sp, cp = np.sin(phi), np.cos(phi)
        st, ct = np.sin(th), np.cos(th)
        x = cx + a * sp * ct
        y = cy + b * sp * st
        z = cz + c * cp
        r3 = (x*x + y*y + z*z) ** 1.5
        nx = b * c * sp * sp * ct
        ny = a * c * sp * sp * st
        nz = a * b * sp * cp
        return (x * nx + y * ny + z * nz) / r3
    val, _ = dblquad(
        f, 0.0, 2.0*np.pi, lambda th: 0.0, lambda th: np.pi,
        epsabs=1e-11, epsrel=1e-11
    )
    return val

cases = [
    ('S2_unit', (0.0, 0.0, 0.0, 1.0, 1.0, 1.0)),
    ('Ellipsoid', (0.3, -0.2, 0.1, 2.0, 1.5, 1.0)),
    ('S2_shifted', (3.0, 0.0, 0.0, 1.0, 1.0, 1.0)),
]
for name, p in cases:
    fl = solid_angle_flux(*p)
    deg = fl / (4.0 * np.pi)
    print(f'{name:10s}: flux={fl:13.9f}, deg={deg:7.4f}')
```

**实测运行输出**：

```text
S2_unit   : flux= 12.566370614, deg= 1.0000
Ellipsoid : flux= 12.566370614, deg= 1.0000
S2_shifted: flux= -0.000000000, deg=-0.0000
```

单位球面与包围原点的偏心椭球在 ${\mathbb{R}}^3 \setminus \{0\}$ 中彼此光滑同伦（径向投影即建立同伦），通量均精确等于 $4\pi \approx 12.566370614$，证得 $[\eta] \neq 0 \in H^2_{\mathrm{dR}}({\mathbb{R}}^3 \setminus \{0\}) \cong H^2_{\mathrm{dR}}(S^2) \cong {\mathbb{R}}$；而平移球面所围实心球不含奇点 $0$，由 Stokes 定理 $\int_{\Sigma}\eta = \int_B \mathrm{d}\eta = 0$，数值输出误差达机器零级。

## 第 4 章\quad仿射联络、Levi-Civita 联络与 Cartan 活动标架

**4.1.** 极坐标下 $g_{rr} = 1, g_{\theta\theta} = r^2, g_{r\theta} = 0$，逆矩阵 $g^{rr} = 1, g^{\theta\theta} = r^{-2}$。唯一非零偏导数为 $\partial_r g_{\theta\theta} = 2r$。代入式 (4.5) 得全部非零 Christoffel 符号：

$$
\begin{aligned}
\Gamma^r_{\theta\theta} &= \frac{1}{2}g^{rr}(-\partial_r g_{\theta\theta}) = -r, \\
  \Gamma^\theta_{r\theta} = \Gamma^\theta_{\theta r} &= \frac{1}{2}g^{\theta\theta}(\partial_r g_{\theta\theta}) = \frac{1}{r},
\end{aligned}
$$

其余皆为零。测地线 ODE 组 (4.14) 写为

$$
\ddot r - r\dot\theta^2 = 0, \qquad \ddot\theta + \frac{2}{r}\dot r\dot\theta = 0.
$$

对欧氏直线（距原点垂距 $d > 0$，单位弧长参数 $s$）：取 $x(s) = d\cos\theta_0 - s\sin\theta_0$，$y(s) = d\sin\theta_0 + s\cos\theta_0$，则 $r(s) = \sqrt{d^2 + s^2}$，$\tan(\theta(s) - \theta_0) = s/d$。直接求导得

$$
\dot r = \frac{s}{r}, \quad \ddot r = \frac{d^2}{r^3}, \quad
  \dot\theta = \frac{d}{r^2}, \quad \ddot\theta = -\frac{2ds}{r^4}.
$$

代入方程组：$\ddot r - r\dot\theta^2 = \frac{d^2}{r^3} - r\frac{d^2}{r^4} = 0$，$\ddot\theta + \frac{2}{r}\dot r\dot\theta = -\frac{2ds}{r^4} + \frac{2}{r}\frac{s}{r}\frac{d}{r^2} = 0$。当 $d = 0$（过原点射线）时 $\dot\theta = 0, \ddot r = 0$，亦显然满足。

**4.2.** (a) 记 $\rho(v) \coloneqq R + r\cos v > 0$，则 $g_{uu} = \rho^2, g_{vv} = r^2, g_{uv} = 0$，唯一非零度规偏导为 $\partial_v g_{uu} = -2r\rho\sin v$。由式 (4.5) 得全部非零 Christoffel 符号：

$$
\Gamma^u_{uv} = \Gamma^u_{vu} = \frac{\partial_v g_{uu}}{2g_{uu}} = -\frac{r\sin v}{R + r\cos v}, \qquad
  \Gamma^v_{uu} = -\frac{\partial_v g_{uu}}{2g_{vv}} = \frac{(R + r\cos v)\sin v}{r}.
$$

故测地线方程组为

$$
\ddot u - \frac{2r\sin v}{R + r\cos v}\,\dot u\,\dot v = 0, \qquad
  \ddot v + \frac{(R + r\cos v)\sin v}{r}\,\dot u^2 = 0.
$$

(b) 对经线 $u(t) \equiv u_0$（$\dot u = 0$），第一方程恒成立，第二方程退化为 $\ddot v = 0$，故匀速参数化 $v(t) = a t + b$ 给出测地线。对纬圈 $v(t) \equiv v_0$（$\dot v = 0, \ddot v = 0, \dot u \neq 0$），第二方程化为 $\frac{(R + r\cos v_0)\sin v_0}{r}\dot u^2 = 0$；因 $R + r\cos v_0 > 0$，该式成立当且仅当 $\sin v_0 = 0$，即 $v_0 \in \{0, \pi\}$（外、内赤道），其余纬圈均非测地线。

(c) 将第一方程两边同乘 $\rho(v)^2$：

$$
\frac{\mathrm{d}}{\mathrm{d} t}\bigl(\rho(v)^2\dot u\bigr)
  = \rho^2\ddot u + 2\rho(-r\sin v)\dot v\,\dot u
  = \rho^2\Bigl(\ddot u - \frac{2r\sin v}{\rho}\dot u\dot v\Bigr) = 0,
$$

从而 $(R + r\cos v)^2 \dot u = \text{const}$ 沿任意测地线守恒（这是旋转对称 Killing 向量场 $\partial_u$ 对应的 Noether 守恒律）。

**4.3.** 由 $\theta^1 = \mathrm{d} r$ 与 $\theta^2 = f(r)\mathrm{d}\theta$ 外微分得

$$
\mathrm{d}\theta^1 = 0, \qquad \mathrm{d}\theta^2 = f'(r)\,\mathrm{d} r \wedge \mathrm{d}\theta = \frac{f'(r)}{f(r)}\,\theta^1 \wedge \theta^2.
$$

设反对称联络 $1$-形式 $\omega^1{}_2 = -\omega^2{}_1$，代入 Cartan 第一结构方程 (4.8)：

$$
\begin{aligned}
\mathrm{d}\theta^1 + \omega^1{}_2 \wedge \theta^2 &= \omega^1{}_2 \wedge \theta^2 = 0, \\
  \mathrm{d}\theta^2 + \omega^2{}_1 \wedge \theta^1 &= f'(r)\,\mathrm{d} r\wedge\mathrm{d}\theta - \omega^1{}_2 \wedge \mathrm{d} r = 0.
\end{aligned}
$$

由第一式知 $\omega^1{}_2$ 正比于 $\mathrm{d}\theta$，代入第二式得 $(f'(r)\,\mathrm{d}\theta + \omega^1{}_2)\wedge\mathrm{d} r = 0$，故唯一解为

$$
\omega^1{}_2 = -f'(r)\,\mathrm{d}\theta = -\frac{f'(r)}{f(r)}\,\theta^2.
$$

再由 Cartan 第二结构方程 (4.9)（二维中 $\omega^1{}_k\wedge\omega^k{}_2 = 0$）：

$$
\Omega^1{}_2 = \mathrm{d}\omega^1{}_2 = -f''(r)\,\mathrm{d} r \wedge \mathrm{d}\theta = -\frac{f''(r)}{f(r)}\,\theta^1 \wedge \theta^2.
$$

与 $\Omega^1{}_2 = K\,\theta^1 \wedge \theta^2$ 对比，得 $K = -f''(r)/f(r)$。代入三种特例：

- $f(r) = r$（欧氏平面 ${\mathbb{R}}^2$）：$K = -0/r = 0$；
- $f(r) = \sin r$（单位球面 $S^2$）：$K = -(-\sin r)/\sin r = +1$；
- $f(r) = \sinh r$（双曲平面 ${\mathbb{H}}^2$ 测地极坐标）：$K = -\sinh r/\sinh r = -1$。

**4.4.** (a) 设 $X, Y, Z \in {\mathfrak{g}}$ 为左不变向量场。由度规左不变性，$g(Y,Z), g(Z,X), g(X,Y)$ 在 $G$ 上均为常数，其方向导数全为零。Koszul 公式 (4.4) 简化为

$$
2g(\nabla_X Y, Z) = g([X, Y], Z) - g([Y, Z], X) + g([Z, X], Y).
$$

利用右不变性导出的 $\operatorname{ad}$-反对称条件 $g([A, B], C) = -g(B, [A, C])$，分别取 $(A,B,C)=(Y,Z,X)$ 与 $(X,Z,Y)$ 得

$$
\begin{aligned}
-g([Y, Z], X) &= g(Z, [Y, X]) = -g([X, Y], Z), \\
  g([Z, X], Y) &= -g([X, Z], Y) = g(Z, [X, Y]) = g([X, Y], Z).
\end{aligned}
$$

代入上式得 $2g(\nabla_X Y, Z) = g([X, Y], Z)$。因左不变场逐点张成切空间，故 $\nabla_X Y = \frac{1}{2}[X, Y]$。

(b) 设 $\{E_a\}$ 为 ${\mathfrak{g}}$ 的一组基，对任意曲线 $\gamma(t)$ 写 $\dot\gamma(t) = \sum_a c^a(t) E_a|_{\gamma(t)}$。由 (a) 与 $[E_a, E_b] = -[E_b, E_a]$，有

$$
D_t\dot\gamma = \sum_a \dot c^a E_a + \frac{1}{2}\sum_{a,b} c^a c^b [E_a, E_b] = \sum_a \dot c^a E_a.
$$

因此 $D_t\dot\gamma = 0 \iff \dot c^a \equiv 0$，即 $\dot\gamma(t) = X|_{\gamma(t)}$ 为某左不变向量场的积分曲线。满足 $\gamma(0) = e$ 的唯一积分曲线正是单参数子群 $\gamma(t) = \exp(tX)$。

(c) 将 $\nabla_A B = \frac{1}{2}[A, B]$ 代入曲率定义式 (4.7) 并应用 Jacobi 恒等式 $[X,[Y,Z]] - [Y,[X,Z]] = [[X,Y], Z]$：

$$
\begin{aligned}
R(X, Y)Z &= \frac{1}{4}[X, [Y, Z]] - \frac{1}{4}[Y, [X, Z]] - \frac{1}{2}[[X, Y], Z] \\
           &= \frac{1}{4}[[X, Y], Z] - \frac{1}{2}[[X, Y], Z] = -\frac{1}{4}[[X, Y], Z].
\end{aligned}
$$

再对 $A = Y, B = [X,Y], C = X$ 用 $\operatorname{ad}$-反对称性：

$$
\begin{aligned}
g(R(X, Y)Y, X) &= -\frac{1}{4}g([[X, Y], Y], X) = \frac{1}{4}g([Y, [X, Y]], X) \\
                 &= -\frac{1}{4}g([X, Y], [Y, X]) = \frac{1}{4}|[X, Y]|_g^2 \ge 0.
\end{aligned}
$$

因此对任意线性无关的 $X, Y \in {\mathfrak{g}}$，所张二维平面的截面曲率 $K(X, Y) = \frac{g(R(X, Y)Y, X)}{|X|_g^2 |Y|_g^2 - g(X, Y)^2} \ge 0$；特别当 $(X, Y)$ 为标准正交向量对时，直接有 $K(X, Y) = g(R(X, Y)Y, X) = \frac{1}{4}|[X, Y]|_g^2 \ge 0$。

**4.5.** (a) 将 $\tilde g = e^{2u} g$ 代入 Koszul 公式 (4.4)，利用 $X(e^{2u} g(Y,Z)) = e^{2u}\bigl(2X(u)g(Y,Z) + X g(Y,Z)\bigr)$ 及其轮换，消去公因子 $e^{2u}$ 得

$$
\begin{aligned}
2g(\tilde\nabla_X Y, Z)
  &= 2g(\nabla_X Y, Z) + 2X(u)g(Y, Z) + 2Y(u)g(Z, X) - 2Z(u)g(X, Y).
\end{aligned}
$$

因 $Z(u) = g(\operatorname{grad}_g u, Z)$，两边同除以 $2$ 并由 $g$ 非退化即得

$$
\tilde\nabla_X Y = \nabla_X Y + X(u)\,Y + Y(u)\,X - g(X, Y)\,\operatorname{grad}_g u.
$$

(b) 在二维流形上设 $\{\theta^1, \theta^2\}$ 为 $g$ 的局部标准正交余标架（对偶标架 $\{e_1, e_2\}$），则 $\tilde\theta^i = e^u \theta^i$ 为 $\tilde g$ 的标准正交余标架。记 $\mathrm{d} u = u_1\theta^1 + u_2\theta^2$（$u_i = e_i(u)$），利用 $\mathrm{d}\theta^1 + \omega^1{}_2 \wedge \theta^2 = 0$ 与 $\mathrm{d}\theta^2 - \omega^1{}_2 \wedge \theta^1 = 0$ 计算 $\mathrm{d}\tilde\theta^i$：

$$
\begin{aligned}
\mathrm{d}\tilde\theta^1 &= e^u(\mathrm{d} u \wedge \theta^1 + \mathrm{d}\theta^1)
    = e^u(-u_2\theta^1\wedge\theta^2 - \omega^1{}_2\wedge\theta^2)
    = -(\omega^1{}_2 + u_2\theta^1 - u_1\theta^2)\wedge\tilde\theta^2, \\
  \mathrm{d}\tilde\theta^2 &= e^u(\mathrm{d} u \wedge \theta^2 + \mathrm{d}\theta^2)
    = e^u(u_1\theta^1\wedge\theta^2 + \omega^1{}_2\wedge\theta^1)
    = (\omega^1{}_2 + u_2\theta^1 - u_1\theta^2)\wedge\tilde\theta^1.
\end{aligned}
$$

由 Cartan 第一结构方程解的唯一性，立得 $\tilde\omega^1{}_2 = \omega^1{}_2 + u_2\theta^1 - u_1\theta^2$。再计算 $\mathrm{d}(u_2\theta^1 - u_1\theta^2)$：

$$
\begin{aligned}
\mathrm{d}(u_2\theta^1 - u_1\theta^2)
  &= \mathrm{d} u_2 \wedge \theta^1 + u_2\mathrm{d}\theta^1 - \mathrm{d} u_1 \wedge \theta^2 - u_1\mathrm{d}\theta^2 \\
  &= -\bigl(e_1(u_1) + e_2(u_2) + u_1\omega^2{}_1(e_2) + u_2\omega^1{}_2(e_1)\bigr)\theta^1\wedge\theta^2.
\end{aligned}
$$

注意到对向量场 $W = \operatorname{grad}_g u = u_1 e_1 + u_2 e_2$，其散度为

$$
\begin{aligned}
\operatorname{div}_g W &= g(\nabla_{e_1} W, e_1) + g(\nabla_{e_2} W, e_2) \\
            &= e_1(u_1) + u_2\omega^1{}_2(e_1) + e_2(u_2) + u_1\omega^2{}_1(e_2).
\end{aligned}
$$

因此 $\mathrm{d}(u_2\theta^1 - u_1\theta^2) = -\operatorname{div}_g(\operatorname{grad}_g u)\,\theta^1\wedge\theta^2$。代入第二结构方程：

$$
\begin{aligned}
\tilde\Omega^1{}_2 = \mathrm{d}\tilde\omega^1{}_2
  &= \bigl(K - \operatorname{div}_g(\operatorname{grad}_g u)\bigr)\theta^1\wedge\theta^2 \\
  &= e^{-2u}\bigl(K - \operatorname{div}_g(\operatorname{grad}_g u)\bigr)\tilde\theta^1\wedge\tilde\theta^2,
\end{aligned}
$$

故 $\tilde K = e^{-2u}\bigl(K - \operatorname{div}_g(\operatorname{grad}_g u)\bigr) = e^{-2u}(K + \Delta_g u)$。

**4.6.** (a) 沿纬圈 $\gamma(t) = (\varphi_0, t)$，有 $\dot\varphi = 0, \dot\psi = 1$，平行移动方程 (4.13) 简化为线性常系数 ODE：

$$
\dot v^\varphi = \sin\varphi_0\cos\varphi_0\,v^\psi, \qquad
  \dot v^\psi = -\cot\varphi_0\,v^\varphi.
$$

(b) 对双曲上半平面 $g = y^{-2}(\mathrm{d} x^2 + \mathrm{d} y^2)$，由式 (4.5) 算得非零 Christoffel 符号为 $\Gamma^x_{xy} = \Gamma^x_{yx} = -\frac{1}{y}$、$\Gamma^y_{xx} = \frac{1}{y}$、$\Gamma^y_{yy} = -\frac{1}{y}$，故测地线方程组为

$$
\ddot x - \frac{2}{y}\dot x\dot y = 0, \qquad \ddot y + \frac{\dot x^2 - \dot y^2}{y} = 0.
$$

过 $(0,1)$ 且初切向量 $(0.6, 0.8)$ 的法线过 $x$ 轴上点 $x_c$ 满足 $(0 - x_c)\cdot 0.6 + 1\cdot 0.8 = 0 \implies x_c = \frac{4}{3}$，圆半径为 $\sqrt{(\frac{4}{3})^2 + 1^2} = \frac{5}{3}$。数值验证代码如下：

```python
import numpy as np
from scipy.integrate import solve_ivp

# (a) 沿球面纬圈数值积分平行移动 ODE 并比对球冠面积
lats = [('pi/6', np.pi/6), ('pi/4', np.pi/4),
        ('pi/3', np.pi/3), ('pi/2', np.pi/2)]
for tag, ph0 in lats:
    sp, cp = np.sin(ph0), np.cos(ph0)
    def pt_lat(t, v):
        return [sp * cp * v[1], -(cp / sp) * v[0]]
    sol = solve_ivp(pt_lat, [0.0, 2.0*np.pi], [1.0, 0.0],
                    rtol=1e-12, atol=1e-13)
    vf = sol.y[:, -1]
    ang = np.arctan2(sp * vf[1], vf[0]) % (2.0 * np.pi)
    area = 2.0 * np.pi * (1.0 - cp)
    diff = abs(((ang - area + np.pi) % (2.0*np.pi)) - np.pi)
    print(f'Lat {tag}: ang={ang:.10f}, area={area:.10f}, '
          f'diff={diff:.2e}')

# (b) 双曲上半平面测地线 ODE（检验正交半圆与速率守恒）
def geo_h2(t, s):
    x, y, dx, dy = s
    return [dx, dy, 2.0*dx*dy/y, (dy*dy - dx*dx)/y]

h2 = solve_ivp(geo_h2, [0.0, 2.0], [0.0, 1.0, 0.6, 0.8],
               rtol=1e-12, atol=1e-13)
hx, hy, hdx, hdy = h2.y
c_err = np.max(np.abs(np.hypot(hx - 4.0/3.0, hy) - 5.0/3.0))
spd = np.hypot(hdx, hdy) / hy
print(f'H2 geo: circ_err={c_err:.2e}, '
      f'spd_drift={np.max(np.abs(spd - spd[0])):.2e}')
```

**实测运行输出**：

```text
Lat pi/6: ang=0.8417872145, area=0.8417872145, diff=1.78e-14
Lat pi/4: ang=1.8403023690, area=1.8403023690, diff=1.51e-14
Lat pi/3: ang=3.1415926536, area=3.1415926536, diff=1.02e-14
Lat pi/2: ang=6.2831853072, area=6.2831853072, diff=8.88e-16
H2 geo: circ_err=3.78e-13, spd_drift=4.86e-14
```

四条纬圈的数值旋转角与理论球冠面积 $2\pi(1-\cos\varphi_0)$ 均吻合至 $10^{-14}$ 以上（赤道 $\varphi_0 = \frac{\pi}{2}$ 旋转 $2\pi \equiv 0$，恰反映赤道作为测地线的无偏转性）；双曲测地线轨道与正交半圆 $(x - \frac{4}{3})^2 + y^2 = (\frac{5}{3})^2$ 最大偏差仅 $3.78 \times 10^{-13}$，双曲速率 $|\dot\gamma|_g = \sqrt{\dot x^2 + \dot y^2}/y \equiv 1$ 漂移为 $4.86 \times 10^{-14}$。

## 第 5 章\quad曲率张量、变分公式、极小曲面与比较定理

**5.1.** (a) 定义 $(0,4)$-张量 $R_0(X, Y, Z, W) \coloneqq k\big(\langle Y, Z \rangle\langle X, W \rangle - \langle X, Z \rangle\langle Y, W \rangle\big)$，并设 $T \coloneqq R - R_0$（此处 $R(X, Y, Z, W) = \langle R(X, Y)Z, W \rangle$）。易验证 $R_0$ 满足定理 5.2(1)–(4) 的全部代数对称性，故 $T$ 亦满足这四条对称性。由题设 $K_p(\pi) = k$ 知对任意 $X, Y \in T_p M$ 成立

$$
T(X, Y, Y, X) = 0.
$$

对 $Y$ 用 $Y + Z$ 替换并利用 $T(X, Y, Z, X) = T(Z, X, X, Y) = T(X, Z, Y, X)$（由反对称性与成对交换对称性），得

$$
0 = T(X, Y+Z, Y+Z, X) = 2 T(X, Y, Z, X) \implies T(X, Y, Z, X) = 0.
$$

再对 $X$ 用 $X + W$ 替换，得 $T(X, Y, Z, W) + T(W, Y, Z, X) = 0$。利用成对对称与反对称，改写为

$$
T(X, Y, Z, W) = -T(W, Y, Z, X) = T(Y, W, Z, X) = T(Z, X, Y, W).
$$

由此知 $T(X, Y, Z, W)$ 在 $(X, Y, Z)$ 的循环置换下保持不变：

$$
T(X, Y, Z, W) = T(Y, Z, X, W) = T(Z, X, Y, W).
$$

最后应用第一 Bianchi 恒等式 $T(X, Y, Z, W) + T(Y, Z, X, W) + T(Z, X, Y, W) = 0$，即得 $3 T(X, Y, Z, W) = 0$，故 $T \equiv 0$，即

$$
R(X, Y)Z = k\big(\langle Y, Z \rangle X - \langle X, Z \rangle Y\big).
$$

取标准正交基 $\{e_1, \dots, e_n\}$ 缩并：

$$
\operatorname{Ric}(X, Y) = \sum_{i=1}^n k\big(\langle X, Y \rangle\langle e_i, e_i \rangle - \langle e_i, Y \rangle\langle X, e_i \rangle\big) = (n - 1)k\langle X, Y \rangle,
$$

再取迹即得 $\operatorname{Scal} = n(n - 1)k$。

(b) 设 $N = \binom{n}{2}$ 为 $\Lambda^2({\mathbb{R}}^n)^*$ 的维数。满足前二指标反对称、后二指标反对称及成对交换对称的张量全体构成 $\operatorname{Sym}^2(\Lambda^2({\mathbb{R}}^n)^*)$，其维数为 $\frac{N(N+1)}{2}$。定义线性映射（第一 Bianchi 反对称化算子）

$$
\mathfrak{b} : \operatorname{Sym}^2(\Lambda^2({\mathbb{R}}^n)^*) \longrightarrow \Lambda^4({\mathbb{R}}^n)^*, \quad
(\mathfrak{b}T)(X_1, X_2, X_3, X_4) = \sum_{\text{cyc}(1,2,3)} T(X_1, X_2, X_3, X_4).
$$

易见 $\operatorname{ker}(\mathfrak{b}) = \mathcal{C}_n$，且 $\mathfrak{b}$ 是满射（对任意 $\alpha \in \Lambda^4$，其本身已属 $\operatorname{Sym}^2(\Lambda^2)$ 且 $\mathfrak{b}(\alpha) = 3\alpha$）。由维数公式得

$$
\dim\mathcal{C}_n = \frac{N(N+1)}{2} - \binom{n}{4} = \frac{n^2(n^2 - 1)}{12}.
$$

代入 $n = 2, 3, 4$ 分别得独立分量数为 $1, 6, 20$。

**5.2.** (a) 对悬链面 $X(u, v) = (\cosh u\cos v, \cosh u\sin v, u)$：

$$
X_u = (\sinh u\cos v, \sinh u\sin v, 1), \quad X_v = (-\cosh u\sin v, \cosh u\cos v, 0),
$$

故 $E_X = \sinh^2 u + 1 = \cosh^2 u$，$F_X = 0$，$G_X = \cosh^2 u$，诱导度规为 $\mathrm{d} s_X^2 = \cosh^2 u(\mathrm{d} u^2 + \mathrm{d} v^2)$。

对螺旋面 $Y(u, v) = (\sinh u\cos v, \sinh u\sin v, v)$：

$$
Y_u = (\cosh u\cos v, \cosh u\sin v, 0), \quad Y_v = (-\sinh u\sin v, \sinh u\cos v, 1),
$$

故 $E_Y = \cosh^2 u$，$F_Y = 0$，$G_Y = \sinh^2 u + 1 = \cosh^2 u$，诱导度规亦为 $\mathrm{d} s_Y^2 = \cosh^2 u(\mathrm{d} u^2 + \mathrm{d} v^2)$。螺旋面上第三坐标决定 $v$，进而前两坐标决定 $u$。因第一基本形式完全一致，映射 $Y(u, v) \mapsto X(u, v)$ 是局部等距。

(b) 对悬链面，$X_u \times X_v = (-\cosh u\cos v, -\cosh u\sin v, \sinh u\cosh u)$，模长为 $\cosh^2 u$，单位法向 $\nu_X = (-\operatorname{sech} u\cos v, -\operatorname{sech} u\sin v, \tanh u)$。又

$$
\begin{aligned}
X_{uu} &= (\cosh u\cos v, \cosh u\sin v, 0), \\
X_{uv} &= (-\sinh u\sin v, \sinh u\cos v, 0), \\
X_{vv} &= (-\cosh u\cos v, -\cosh u\sin v, 0),
\end{aligned}
$$

与 $\nu_X$ 作内积得 $L_X = -1, M_X = 0, N_X = +1$。从而

$$
H_{\mathrm{sc}, X} = \frac{E_X N_X + G_X L_X}{2 E_X G_X} = 0, \qquad
K_X = \frac{L_X N_X - M_X^2}{E_X G_X} = -\operatorname{sech}^4 u.
$$

对螺旋面，$Y_u \times Y_v = (\cosh u\sin v, -\cosh u\cos v, \sinh u\cosh u)$，模长亦为 $\cosh^2 u$，单位法向 $\nu_Y = (\operatorname{sech} u\sin v, -\operatorname{sech} u\cos v, \tanh u)$。二阶导数为

$$
\begin{aligned}
Y_{uu} &= (\sinh u\cos v, \sinh u\sin v, 0), \\
Y_{uv} &= (-\cosh u\sin v, \cosh u\cos v, 0), \\
Y_{vv} &= (-\sinh u\cos v, -\sinh u\sin v, 0),
\end{aligned}
$$

作内积得 $L_Y = 0, M_Y = -1, N_Y = 0$。故 $H_{\mathrm{sc}, Y} = 0$，$K_Y = \frac{-(-1)^2}{\cosh^4 u} = -\operatorname{sech}^4 u = K_X$，恰与 Gauss 绝妙定理一致。

**5.3.** (a) 将 $\nabla_X Y = \frac{1}{2}[X, Y]$ 代入曲率定义式 (5.1) 并使用 Lie 代数的 Jacobi 恒等式：

$$
\begin{aligned}
R(X, Y)Z &= \frac{1}{4}[X, [Y, Z]] - \frac{1}{4}[Y, [X, Z]] - \frac{1}{2}[[X, Y], Z] \\
&= \frac{1}{4}\big([[X, Y], Z] + [Y, [X, Z]]\big) - \frac{1}{4}[Y, [X, Z]] - \frac{1}{2}[[X, Y], Z] \\
&= -\frac{1}{4}[[X, Y], Z].
\end{aligned}
$$

(b) 对标准正交左不变向量场 $X, Y$，利用双不变性 $\langle \operatorname{ad}_Z U, V \rangle = -\langle U, \operatorname{ad}_Z V \rangle$：

$$
\begin{aligned}
K(X, Y) &= \langle R(X, Y)Y, X \rangle = -\frac{1}{4}\langle [[X, Y], Y], X \rangle \\
&= \frac{1}{4}\langle \operatorname{ad}_Y([X, Y]), X \rangle = -\frac{1}{4}\langle [X, Y], \operatorname{ad}_Y X \rangle \\
&= \frac{1}{4}\langle [X, Y], [X, Y] \rangle = \frac{1}{4}|[X, Y]|^2 \ge 0.
\end{aligned}
$$

(c) 取 Lie 代数 ${\mathfrak{g}}$ 的标准正交基 $\{E_1, \dots, E_n\}$，则

$$
\begin{aligned}
\operatorname{Ric}(X, Y) &= \sum_{i=1}^n \langle R(E_i, X)Y, E_i \rangle = -\frac{1}{4}\sum_{i=1}^n \langle [[E_i, X], Y], E_i \rangle \\
&= \frac{1}{4}\sum_{i=1}^n \langle \operatorname{ad}_Y([E_i, X]), E_i \rangle
= -\frac{1}{4}\sum_{i=1}^n \langle [E_i, X], \operatorname{ad}_Y E_i \rangle \\
&= -\frac{1}{4}\sum_{i=1}^n \langle -\operatorname{ad}_X E_i, \operatorname{ad}_Y E_i \rangle
= -\frac{1}{4}\sum_{i=1}^n \langle \operatorname{ad}_Y \operatorname{ad}_X E_i, E_i \rangle \\
&= -\frac{1}{4}\operatorname{tr}(\operatorname{ad}_X \circ \operatorname{ad}_Y),
\end{aligned}
$$

其中最后一步用到了迹的循环不变性。若 $G$ 为紧致半单 Lie 群，则其 Killing 型 $B(X, Y) = \operatorname{tr}(\operatorname{ad}_X \circ \operatorname{ad}_Y)$ 严格负定，故 $\kappa \coloneqq -B$ 定义了 $G$ 上一个双不变度规。在该度规下 $\operatorname{Ric} = \frac{1}{4}\kappa > 0$，且紧致流形必测地完备，于是存在 $k > 0$ 使 $\operatorname{Ric} \ge (n-1)k\kappa$。由 Bonnet–Myers 定理 5.19 即得 $\pi_1(G)$ 为有限群。

**5.4.** (a) 设 $\gamma : [0, \ell] \to M$ 为任意测地线，$J$ 为沿 $\gamma$ 满足 $J(0) = J(\ell) = 0$ 的 Jacobi 场。将 Jacobi 方程 $D_t^2 J + R(J, \dot\gamma)\dot\gamma = 0$ 与 $J$ 作内积并在 $[0, \ell]$ 上分部积分：

$$
0 = \int_0^\ell \langle D_t^2 J + R(J, \dot\gamma)\dot\gamma, J \rangle\,\mathrm{d} t
= \Big.\langle D_t J, J \rangle\Big|_0^\ell - \int_0^\ell |D_t J|^2\,\mathrm{d} t
  + \int_0^\ell \langle R(J, \dot\gamma)\dot\gamma, J \rangle\,\mathrm{d} t.
$$

端点项为零；因截面曲率非正，对每点 $t$ 有 $\langle R(J, \dot\gamma)\dot\gamma, J \rangle \le 0$，故

$$
\int_0^\ell |D_t J|^2\,\mathrm{d} t = \int_0^\ell \langle R(J, \dot\gamma)\dot\gamma, J \rangle\,\mathrm{d} t \le 0.
$$

由此 $D_t J \equiv 0$，结合 $J(0) = 0$ 即得 $J \equiv 0$。故 $\gamma$ 上不存在共轭点。由第 5.2.3 节关于共轭点与 $\exp_p$ 临界点的等价刻画，对任意 $v \in T_p M$，微分 $(\mathrm{d}\exp_p)_v$ 非退化，从而 $\exp_p$ 处处为局部微分同胚。

(b) 沿 $\gamma(t) = \exp_p(tu)$ 求 $f(t) \coloneqq |J(t)|^2$ 在 $t = 0$ 处的各阶导数。已知 $J(0) = 0$，$J'(0) \coloneqq D_t J(0) = w$（$|w|=1$）。由 Jacobi 方程：

$$
\begin{aligned}
J''(0) &= -R(J(0), u)u = 0, \\
J'''(0) &= -\big((\nabla_u R)(J, u)u + R(J', u)u\big)\big|_{t=0} = -R(w, u)u.
\end{aligned}
$$

据此计算 $f$ 的导数：

$$
\begin{aligned}
f(0) &= 0, \qquad f'(0) = 2\langle J, J' \rangle|_0 = 0, \\
f''(0) &= 2\big(|J'|^2 + \langle J, J'' \rangle\big)|_0 = 2|w|^2 = 2, \\
f'''(0) &= 2\big(3\langle J', J'' \rangle + \langle J, J''' \rangle\big)|_0 = 0, \\
f^{(4)}(0) &= 2\big(4\langle J', J''' \rangle + 3|J''|^2 + \langle J, J^{(4)} \rangle\big)|_0 = -8\langle R(w, u)u, w \rangle.
\end{aligned}
$$

代入 Taylor 展开即得

$$
|J(t)|^2 = \frac{2}{2!}t^2 - \frac{8}{4!}\langle R(w, u)u, w \rangle t^4 + O(t^5)
= t^2 - \frac{t^4}{3}\langle R(w, u)u, w \rangle + O(t^5).
$$

在法坐标 $(x^1, \dots, x^n)$ 下，因 $J(t) = (\mathrm{d}\exp_p)_{tu}(tw) = t w^k \partial_k|_{tu}$，由 Gauss 引理补入径向分量，再对 $w$ 极化并记 $x = tu$，即得 $g_{kl}(x) = \delta_{kl} - \frac{1}{3}R_{kilj}(0) x^i x^j + O(|x|^3)$。应用矩阵行列式展开 $\det(I + A) = 1 + \operatorname{tr} A + O(\|A\|^2)$，有

$$
\det(g_{kl}(x)) = 1 - \frac{1}{3} \sum_{k=1}^n R_{kikj}(0) x^i x^j + O(|x|^3)
= 1 - \frac{1}{3} R_{ij}(0) x^i x^j + O(|x|^3),
$$

取平方根即证 $\sqrt{\det g_{kl}(x)} = 1 - \frac{1}{6}R_{ij}(0) x^i x^j + O(|x|^3)$。

**5.5.** (a) 因 $M^m$ 为双侧超曲面，其上存在全局单位法向量场 $\nu$（单侧时法向变分 $\phi\nu$ 无法整体定义，结论可能失效）。在面积第二变分公式 (5.12) 中选取常值测试函数 $\phi \equiv 1$，则 $\nabla\phi \equiv 0$，且由 $\overline{\operatorname{Ric}} > 0$ 与 $|\mathrm{I\!I}|^2 \ge 0$ 得

$$
Q(1, 1) \coloneqq -\int_M 1 \cdot L(1)\,\mathrm{d} V_g = -\int_M \big(|\mathrm{I\!I}|^2 + \overline{\operatorname{Ric}}(\nu, \nu)\big)\,\mathrm{d} V_g < 0.
$$

因此存在使面积严格减小的光滑法向变分，$M^m$ 必然不稳定（Morse 指标至少为 $1$）。

(b) 对单位球面 $S^3$，截面曲率恒为 $+1$，故 $\overline{\operatorname{Ric}}(\nu, \nu) = 2$。赤道 $S^2 \subset S^3$ 为全测地超曲面，故 $\mathrm{I\!I} \equiv 0$，稳定性算子化为

$$
L\phi = \Delta_{S^2}\phi + 2\phi, \qquad -L = -\Delta_{S^2} - 2.
$$

标准单位球面 $S^2$ 上 $-\Delta_{S^2}$ 的特征值为 $\lambda_\ell = \ell(\ell + 1)$（$\ell = 0, 1, 2, \dots$），对应 $\ell$ 次球谐函数空间，重数为 $2\ell + 1$。因此 $-L$ 的特征值为 $\mu_\ell = \ell(\ell + 1) - 2$：

- $\ell = 0$：$\mu_0 = -2 < 0$，重数 $1$（常数函数）；
- $\ell = 1$：$\mu_1 = 0$，重数 $3$（坐标函数 $x_1, x_2, x_3|_{S^2}$）；
- $\ell \ge 2$：$\mu_\ell \ge 4 > 0$。

故赤道 $S^2 \subset S^3$ 的 Morse 指标为 $1$（唯一负模式对应整体平移向北极或南极收缩），零度为 $3$。零空间的 $3$ 维基 $\{x_1, x_2, x_3\}$ 恰好是环境等距群 $\mathrm{SO}(4)$ 中不保持赤道不变的 $3$ 个独立旋转方向（$\dim\mathrm{SO}(4) - \dim\mathrm{SO}(3) = 6 - 3 = 3$）诱导的法向 Jacobi 场，旋转赤道仍得到全测地大球面，面积保持恒定。

**5.6.** 以下自包含 Python 脚本分别对 $a = 0.7, 1.0, 1.5$ 联立求解 $u'(s) = (\cos^2 u + a^2\sin^2 u)^{-1/2}$ 与 $j''(s) + K(u)j(s) = 0$，并计算半周长与 Sturm 比较界：

```python
import numpy as np
from scipy.integrate import solve_ivp, quad

def ellip_conj(a):
    def rhs(s, y):
        u, j, jp = y
        E = np.cos(u)**2 + (a * np.sin(u))**2
        K = (a * a) / (E * E)
        return [1.0 / np.sqrt(E), jp, -K * j]

    def hit_zero(s, y):
        return y[1]
    hit_zero.terminal = True
    hit_zero.direction = -1

    sol = solve_ivp(
        rhs, (0.0, 10.0), [0.5 * np.pi, 0.0, 1.0],
        events=hit_zero, rtol=1e-11, atol=1e-13
    )
    sc = sol.t_events[0][0]
    Lm, _ = quad(
        lambda u: np.sqrt(np.cos(u)**2 + (a*np.sin(u))**2),
        0.0, np.pi
    )
    Kmin, Kmax = min(a*a, 1.0/(a*a)), max(a*a, 1.0/(a*a))
    lo, hi = np.pi / np.sqrt(Kmax), np.pi / np.sqrt(Kmin)
    print(f"a={a:.2f}: s_conj={sc:.6f}, L={Lm:.6f}, "
          f"bound=[{lo:.5f}, {hi:.5f}]")

for a in [0.7, 1.0, 1.5]:
    ellip_conj(a)
```

**实际运行输出与解读：**

- `a=0.70`（扁椭球）：$s_{\mathrm{conj}} = 3.333629$，$L_{\mathrm{merid}} = 2.691184$，Sturm–Bonnet–Myers 界 $[2.19911, 4.48799]$；
- `a=1.00`（单位球面）：$s_{\mathrm{conj}} = 3.141593$，$L_{\mathrm{merid}} = 3.141593$，界 $[3.14159, 3.14159]$；
- `a=1.50`（长椭球）：$s_{\mathrm{conj}} = 2.701423$，$L_{\mathrm{merid}} = 3.966360$，界 $[2.09440, 4.71239]$。

所有算例中 $s_{\mathrm{conj}}(a)$ 均落在比较闭区间 $[\pi/\sqrt{K_{\max}}, \pi/\sqrt{K_{\min}}]$ 内；在常曲率球面 $a = 1.00$ 处该区间退化为单点 $[\pi, \pi]$ 且取等，而在 $a \neq 1$ 的非均质椭球上 $s_{\mathrm{conj}}(a)$ 严格落于开区间内部。几何解释如下：从赤道点 $p = (1,0,0)$ 出发沿经线越过极点抵达对跖赤道点 $-p = (-1,0,0)$ 的经线弧长为 $L_{\mathrm{merid}}(a)$，但它未必等于两点的黎曼距离。对长椭球 $a = 1.5 > 1$，极点处尖锐且 $K_{\mathrm{pole}} = a^2 = 2.25$ 很大，经线经过极区时强烈汇聚，导致首个共轭点早在 $s_{\mathrm{conj}} = 2.701 < L_{\mathrm{merid}} = 3.966$ 处即提前出现，故经线远未抵达 $-p$ 就已丧失极小性；实际上，映射 $\Psi(x,y,z) = \bigl(x, \sqrt{y^2 + z^2/a^2}, 0\bigr)$ 将 $M_a$ 映至连接 $\pm p$ 的半赤道且因 $a^{-2} < 1$ 在 ${\mathbb{R}}^3$ 中为 $1$-Lipschitz 映射，不增加曲线弧长，由此立得 $p$ 与 $-p$ 的真实黎曼距离是半赤道弧长 $\pi \approx 3.141593 < L_{\mathrm{merid}}(1.5)$。相反，对扁椭球 $a = 0.7 < 1$，极区平坦且 $K_{\mathrm{pole}} = a^2 = 0.49$ 较小，汇聚减弱，首个共轭点推迟至越过对跖点之后的 $s_{\mathrm{conj}} = 3.334 > L_{\mathrm{merid}} = 2.691$。此时映射 $\Phi(x,y,z) = \bigl(x, 0, \sqrt{a^2 y^2 + z^2}\bigr)$ 将 $M_a$ 映至连接 $\pm p$ 的上半经线且因 $a^2 < 1$ 在 ${\mathbb{R}}^3$ 中为 $1$-Lipschitz 映射，故 $M_a$ 上任意连接 $p$ 与 $-p$ 的曲线长度均不小于 $L_{\mathrm{merid}}(a)$，从而严密证明南北两条对称半经线均实现真实黎曼距离 $d(p, -p) = L_{\mathrm{merid}}(0.7)$；经线在 $s = L_{\mathrm{merid}}(0.7)$ 前保持极小并于 $-p$ 处与另一条最短经线交汇，因此 $-p$ 确为该经线的割点，且割点严格早于首个共轭点出现。

## 第 6 章\quad几何流与伪 Riemann 时空导引

**6.1.** (a) 因度规整体常数放缩不改变 Levi-Civita 联络与 $(1,3)$-型曲率张量，从而 $\operatorname{Ric}(c\, g_0) = \operatorname{Ric}(g_0)$ 对任意常数 $c > 0$ 成立。对 $g(t) = (1 - 2\lambda t)g_0$（在 $1 - 2\lambda t > 0$ 范围内）直接求导：

$$
\frac{\partial g}{\partial t} = -2\lambda g_0 = -2\operatorname{Ric}(g_0) = -2\operatorname{Ric}(g(t)),
$$

且 $g(0) = g_0$。最大存在区间依 $\lambda$ 符号分为三种情形：

- $\lambda > 0$：$t \in (-\infty, \frac{1}{2\lambda})$（正向有限灭绝时间 $T = \frac{1}{2\lambda}$）；
- $\lambda = 0$：$t \in (-\infty, +\infty)$（常值静态解 $g(t) \equiv g_0$）；
- $\lambda < 0$：$t \in (\frac{1}{2\lambda}, +\infty)$（正向对一切 $t \ge 0$ 永存扩张）。

(b) 记 $r^2 = x^2 + y^2$，则 $\rho^2 = (1 + r^2)^{-1}$，$\ln\rho = -\frac{1}{2}\ln(1 + r^2)$。利用极坐标欧氏 Laplace 算子 $\Delta_{\mathrm{Euc}} f(r) = f'' + \frac{1}{r}f'$ 计算：

$$
(\ln\rho)' = -\frac{r}{1 + r^2}, \qquad
\Delta_{\mathrm{Euc}}\ln\rho = -\frac{1 - r^2}{(1 + r^2)^2} - \frac{1}{1 + r^2} = -\frac{2}{(1 + r^2)^2}.
$$

故 $K = -\rho^{-2}\Delta_{\mathrm{Euc}}\ln\rho = \frac{2}{1 + r^2}$，在二维流形上 $\operatorname{Ric}(g_0) = K g_0 = \frac{2}{1 + r^2}g_0$。

另一方面，对 $Y = -2(x\partial_x + y\partial_y)$，其生成单参数伸缩流 $\phi_s(x, y) = e^{-2s}(x, y)$。计算拉回度规：

$$
\phi_s^* g_0 = \frac{e^{-4s}(\mathrm{d} x^2 + \mathrm{d} y^2)}{1 + e^{-4s} r^2}
= \frac{1 + r^2}{e^{4s} + r^2} g_0.
$$

对 $s$ 在 $s = 0$ 处求导即得 Lie 导数：

$$
\mathcal{L}_Y g_0 = \left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=0} \phi_s^* g_0
= \left.\frac{-4 e^{4s}(1 + r^2)}{(e^{4s} + r^2)^2}\right|_{s=0} g_0
= -\frac{4}{1 + r^2} g_0 = -2\operatorname{Ric}(g_0).
$$

又 $Y$ 是梯度场：取 $f \coloneqq -\ln(1 + r^2)$，则 $\operatorname{grad}_{g_0} f = (1 + r^2)\,\partial_r f\,\partial_r = -2r\,\partial_r = Y$，于是 $\mathcal{L}_Y g_0 = 2\operatorname{Hess}_{g_0} f$，上式即 $\operatorname{Ric}(g_0) + \operatorname{Hess}_{g_0} f = 0$。因此满足稳态（$\lambda = 0$）梯度 Ricci 孤立子方程 (6.2)（以 $r = \sinh s$ 代入即 $f = -2\ln\cosh s$，与正文一致）。

**6.2.** (a) 对未来定向类时向量 $u$，作固有正时 Lorentz 变换（存在标准正交标架以 $e_0 = u / |u|_L$ 为时间基向量），于是 $u = (|u|_L, \mathbf{0})$。在该标架下记 $v = (v^0, \mathbf{v})$；因 $v$ 亦为未来定向类时，必有 $v^0 > 0$ 且 $|v|_L^2 = (v^0)^2 - |\mathbf{v}|^2 > 0$，即 $v^0 = \sqrt{|v|_L^2 + |\mathbf{v}|^2} \ge |v|_L$。直接计算内积：

$$
-g(u, v) = |u|_L v^0 = |u|_L \sqrt{|v|_L^2 + |\mathbf{v}|^2} \ge |u|_L |v|_L.
$$

等号成立当且仅当 $|\mathbf{v}| = 0$，即 $v = (v^0, \mathbf{0}) = \frac{v^0}{|u|_L} u$，亦即 $u, v$ 正比例共线。

(b) 展开 $|u + v|_L^2$ 并应用 (a)：

$$
\begin{aligned}
|u + v|_L^2 &= -g(u + v, u + v) = |u|_L^2 + |v|_L^2 - 2g(u, v) \\
&\ge |u|_L^2 + |v|_L^2 + 2|u|_L |v|_L = (|u|_L + |v|_L)^2.
\end{aligned}
$$

两边开方得反向三角不等式 $|u + v|_L \ge |u|_L + |v|_L$。现设 $p, q \in {\mathbb{R}}^{1,3}$ 且 $q - p$ 未来定向类时；经平移和 Lorentz 变换可设 $p = (0, \mathbf{0})$，$q = (T, \mathbf{0})$（$T = |q - p|_L > 0$）。对任意分段光滑未来定向类时曲线 $c : [0, 1] \to {\mathbb{R}}^{1,3}$，因其时间分量 $c^0(\lambda)$ 严格递增，可用坐标时 $t \in [0, T]$ 重新参数化为 $c(t) = (t, \mathbf{x}(t))$，其中分段满足 $|\dot{\mathbf{x}}(t)| < 1$。则

$$
\tau(c) = \int_0^T \sqrt{1 - |\dot{\mathbf{x}}(t)|^2}\,\mathrm{d} t \le \int_0^T 1\,\mathrm{d} t = T = \tau(\gamma_0),
$$

等号成立当且仅当几乎处处 $\dot{\mathbf{x}}(t) = 0$，由连续性即 $\mathbf{x}(t) \equiv \mathbf{0}$，故直线测地段在保定向重参数化意义下唯一极大化固有时。

**6.3.** (a) 将 $g(t) = e^{2u(t)} g_0$ 代入归一化二维 Ricci 流 $\partial_t g = 2(\bar K - K_g)g$，左侧为 $2(\partial_t u) e^{2u} g_0$，右侧为 $2(\bar K - K_g) e^{2u} g_0$，消去 $2 e^{2u} g_0$ 并代入 $K_g = e^{-2u}(K_0 - \Delta_0 u)$ 即得

$$
\frac{\partial u}{\partial t} = \bar K - K_g = e^{-2u}(\Delta_0 u - K_0) + \bar K.
$$

对面积 $A(t) = \int_M \mathrm{d} V_{g(t)} = \int_M e^{2u}\,\mathrm{d} V_{g_0}$ 求时间导数，并应用二维 Gauss–Bonnet 定理 $\int_M K_g\,\mathrm{d} V_g = 2\pi\chi(M)$：

$$
\frac{\mathrm{d} A}{\mathrm{d} t} = \int_M 2(\partial_t u) e^{2u}\,\mathrm{d} V_{g_0}
= 2\int_M (\bar K - K_g)\,\mathrm{d} V_g = 2\big(\bar K A(t) - 2\pi\chi(M)\big).
$$

因初始 $A(0) = \operatorname{Area}(M, g_0)$ 使右侧为零，由一阶线性 ODE 解的唯一性知 $A(t) \equiv A(0)$ 恒为常数。

(b) 设 $\tilde g(\tilde t)$ 为未归一化 Ricci 流 $\partial_{\tilde t}\tilde g = -2\tilde K \tilde g$，由命题 6.4 且二维有 $\widetilde{\operatorname{Scal}} = 2\tilde K, |\widetilde{\operatorname{Ric}}|^2 = 2\tilde K^2$，得 $\partial_{\tilde t}\tilde K = \Delta_{\tilde g}\tilde K + 2\tilde K^2$。令 $g(t) = \psi(\tilde t)\tilde g(\tilde t)$ 为归一化流，其中 $\psi = A_0/\tilde A$ 满足 $\frac{\mathrm{d} t}{\mathrm{d}\tilde t} = \psi$ 及 $\frac{\mathrm{d}\psi}{\mathrm{d} t} = 2\bar K\psi$（因 $\partial_t g = \partial_{\tilde t}\tilde g + \psi^{-1}\frac{\mathrm{d}\psi}{\mathrm{d} t} g = (-2K_g + 2\bar K)g$）。由标度律 $K_g = \psi^{-1}\tilde K$ 与 $\Delta_g = \psi^{-1}\Delta_{\tilde g}$，直接求导：

$$
\begin{aligned}
\frac{\partial K_g}{\partial t}
&= -\psi^{-2}\frac{\mathrm{d}\psi}{\mathrm{d} t}\tilde K + \psi^{-2}\frac{\partial\tilde K}{\partial\tilde t} \\
&= -2\bar K K_g + \psi^{-2}(\Delta_{\tilde g}\tilde K + 2\tilde K^2) \\
&= \Delta_g K_g + 2 K_g(K_g - \bar K).
\end{aligned}
$$

设 $K_0 > 0$（从而 $\bar K > 0$），在任意时刻 $K_g$ 的空间极小值点处有 $\Delta_g K_g \ge 0$，故极小值 $k_{\min}(t)$ 在微分不等式意义下满足 $\dot k_{\min} \ge 2 k_{\min}(k_{\min} - \bar K)$；由于常函数 $k \equiv 0$ 是右侧 ODE 的解且 $k_{\min}(0) > 0$，比较原理保证 $k_{\min}(t) > 0$ 恒成立。同理若 $K_0 < 0$，在空间极大值点处 $\Delta_g K_g \le 0$，有 $\dot k_{\max} \le 2 k_{\max}(k_{\max} - \bar K)$，与零解比较即得 $k_{\max}(t) < 0$ 恒保持。

**6.4.** (a) 完全重复定理 6.16 的变分步骤（维数 $n$ 不影响 Palatini 恒等式与行列式变分公式 $\delta\sqrt{-g} = -\frac{1}{2}\sqrt{-g}\, g_{\mu\nu}\delta g^{\mu\nu}$），得 $n$ 维带宇宙学常数的场方程：

$$
R_{\mu\nu} - \frac{1}{2}\operatorname{Scal}\, g_{\mu\nu} + \Lambda g_{\mu\nu} = 8\pi G T_{\mu\nu}.
$$

两端同乘 $g^{\mu\nu}$ 缩并，利用 $g^{\mu\nu} g_{\mu\nu} = n$ 得

$$
\operatorname{Scal} - \frac{n}{2}\operatorname{Scal} + n\Lambda = 8\pi G T
\implies \left(1 - \frac{n}{2}\right)\operatorname{Scal} = 8\pi G T - n\Lambda.
$$

因 $n \ge 3$，有 $n - 2 > 0$，解出 $\operatorname{Scal} = \frac{2n\Lambda - 16\pi G T}{n - 2}$。

(b) 当 $n = 4$ 时，上式简化为 $\operatorname{Scal} = 4\Lambda - 8\pi G T$。代回场方程：

$$
R_{\mu\nu} = 8\pi G T_{\mu\nu} + \frac{1}{2}(4\Lambda - 8\pi G T) g_{\mu\nu} - \Lambda g_{\mu\nu}
= 8\pi G\!\left(T_{\mu\nu} - \frac{1}{2}T g_{\mu\nu}\right) + \Lambda g_{\mu\nu}.
$$

当 $T_{\mu\nu} = 0$（真空）时，迹反演方程立化为 $\operatorname{Ric} = \Lambda g$，即 $(M, g)$ 为 Einstein 常数等于 $\Lambda$ 的 Einstein 流形。若进一步要求常截面曲率 $K$，则 $(4 - 1)K = \Lambda \implies K = \Lambda/3$：$\Lambda > 0$ 对应常正曲率 de Sitter 时空，$\Lambda < 0$ 对应常负曲率反 de Sitter 时空。

**6.5.** (a) 先设 $\tau = 1/2$，记归一化密度 $u(x) \coloneqq (2\pi)^{-n/2} e^{-f(x)}$，满足 $\int_{{\mathbb{R}}^n} u\,\mathrm{d} x = 1$，并先在有限二阶矩 $\int_{{\mathbb{R}}^n} |x|^2 u\,\mathrm{d} x < \infty$ 与有限梯度能量 $\int_{{\mathbb{R}}^n} |\nabla f|^2 u\,\mathrm{d} x < \infty$ 下推导。令 $v(x) \coloneqq e^{|x|^2/4 - f(x)/2}$，则 $v^2\,\mathrm{d}\mu = u\,\mathrm{d} x$，故 $\int_{{\mathbb{R}}^n} v^2\,\mathrm{d}\mu = 1$。计算梯度模长：

$$
\nabla v = \frac{1}{2}(x - \nabla f) v \implies |\nabla v|^2\,\mathrm{d}\mu
= \left(\frac{|x|^2}{4} - \frac{x \cdot \nabla f}{2} + \frac{|\nabla f|^2}{4}\right) u\,\mathrm{d} x.
$$

由 Cauchy–Schwarz 不等式有 $|x \cdot \nabla f|\,u \le \frac{1}{2}(|x|^2 + |\nabla f|^2)u \in L^1({\mathbb{R}}^n)$，故上式三项均绝对可积且 $|\nabla v| \in L^2({\mathbb{R}}^n, \mathrm{d}\mu)$。为严格处理交叉项的分部积分，取沿径向单调不增的光滑截断函数 $\chi \in C_c^\infty({\mathbb{R}}^n)$ 满足 $0 \le \chi \le 1$、在 $B_1(0)$ 上 $\chi \equiv 1$ 且支集含于 $B_2(0)$，置 $\chi_R(x) \coloneqq \chi(x/R)$。在紧支集上分部积分得

$$
-\frac{1}{2}\int_{{\mathbb{R}}^n} \chi_R(x \cdot \nabla f) u\,\mathrm{d} x
= \frac{1}{2}\int_{{\mathbb{R}}^n} \chi_R (x \cdot \nabla u)\,\mathrm{d} x
= -\frac{1}{2}\int_{{\mathbb{R}}^n} \bigl(n\chi_R + x \cdot \nabla\chi_R\bigr) u\,\mathrm{d} x.
$$

因 $|x \cdot \nabla\chi_R(x)| = \bigl|(x/R)\cdot(\nabla\chi)(x/R)\bigr| \le 2\|\nabla\chi\|_\infty$ 一致有界且逐点趋于 $0$，而 $u$ 与 $(x\cdot\nabla f)u$ 均属 $L^1({\mathbb{R}}^n)$，令 $R \to \infty$ 并应用控制收敛定理即得

$$
-\frac{1}{2}\int_{{\mathbb{R}}^n} (x \cdot \nabla f) u\,\mathrm{d} x = -\frac{n}{2}\int_{{\mathbb{R}}^n} u\,\mathrm{d} x = -\frac{n}{2}.
$$

此外，$v^2\ln v \ge -\frac{1}{2e}$ 且 $\mu$ 为概率测度，结合 Gross 对数 Sobolev 不等式 $\int v^2\ln v\,\mathrm{d}\mu \le \int |\nabla v|^2\,\mathrm{d}\mu < \infty$ 可知 $v^2\ln v \in L^1({\mathbb{R}}^n,\mathrm{d}\mu)$，从而 $f u\,\mathrm{d} x = \frac{|x|^2}{2}u\,\mathrm{d} x - 2v^2\ln v\,\mathrm{d}\mu$ 给出 $f u \in L^1({\mathbb{R}}^n)$。此时 Gross 不等式两端均为有限实数：

$$
\int_{{\mathbb{R}}^n} \left(\frac{|x|^2}{4} - \frac{f}{2}\right) u\,\mathrm{d} x
\le \int_{{\mathbb{R}}^n} \left(\frac{|x|^2}{4} - \frac{n}{2} + \frac{|\nabla f|^2}{4}\right) u\,\mathrm{d} x.
$$

因 $\int_{{\mathbb{R}}^n} \frac{|x|^2}{4} u\,\mathrm{d} x < \infty$，从两端合法消去该有限项并同乘 $2$，移项整理即得

$$
\mathcal{W}\!\left(g_{\mathrm{Euc}}, f, \frac{1}{2}\right)
= \int_{{\mathbb{R}}^n} \left(\frac{1}{2}|\nabla f|^2 + f - n\right) u\,\mathrm{d} x \ge 0.
$$

因 $v > 0$，等号成立当且仅当 $v = e^{a\cdot x - |a|^2}$（$a \in {\mathbb{R}}^n$），即 $f(x) = \frac{|x - x_0|^2}{2}$（$x_0 = 2a$）。对一般 $\tau > 0$，由标度不变性 $\mathcal{W}(g_{\mathrm{Euc}}, f, \tau) = \mathcal{W}\!\left(\frac{1}{2\tau} g_{\mathrm{Euc}}, f, \frac{1}{2}\right)$ 及坐标缩放 $\tilde x = x/\sqrt{2\tau}$，立得 $\mathcal{W}(g_{\mathrm{Euc}}, f, \tau) \ge 0$，等号当且仅当 $f(x) = \frac{|x - x_0|^2}{4\tau}$。

最后去除有限二阶矩假定：对任意满足 $\int u\,\mathrm{d} x = 1$ 与 $\int |\nabla f|^2 u\,\mathrm{d} x < \infty$ 的光滑 $f$，记 $w \coloneqq \sqrt{u} \in H^1({\mathbb{R}}^n)$，用上述截断构造紧支归一化函数 $w_R \coloneqq c_R\chi_R w \in C_c^\infty({\mathbb{R}}^n)$，其中 $c_R = \bigl(\int \chi_R^2 u\,\mathrm{d} x\bigr)^{-1/2} \to 1^+$。对 $v_R \coloneqq (2\pi)^{n/4} e^{|x|^2/4} w_R \in C_c^\infty({\mathbb{R}}^n)$ 重复上述推导，紧支集保证二阶矩有限且边界项为零，从而得到

$$
\int_{{\mathbb{R}}^n} \Bigl(2|\nabla w_R|^2 - w_R^2\ln(w_R^2)\Bigr)\,\mathrm{d} x - \frac{n}{2}\ln(2\pi) - n \ge 0.
$$

当 $R \to \infty$ 时，由 $|\nabla\chi_R| \le C/R$ 得 $\int |\nabla w_R|^2\,\mathrm{d} x \to \int |\nabla w|^2\,\mathrm{d} x = \frac{1}{4}\int |\nabla f|^2 u\,\mathrm{d} x$；对熵项将 $u\ln u$ 拆为正负部，由 Sobolev 嵌入知 $u(\ln u)_+ \in L^1({\mathbb{R}}^n)$ 且 $\chi_R^2\ln(\chi_R^2) \in [-e^{-1}, 0]$ 逐点趋于 $0$，于是控制收敛与单调收敛定理共同给出 $\int w_R^2\ln(w_R^2)\,\mathrm{d} x \to \int u\ln u\,\mathrm{d} x \in [-\infty, +\infty)$，取极限即证 $\mathcal{W}(g_{\mathrm{Euc}}, f, 1/2) \ge 0$ 对无二阶矩限制的一般光滑 $f$ 依然成立，再由标度不变性推广至任意 $\tau > 0$。

(b) 在局部坐标 $(u, v)$ 下，$g_{uu} = g_{vv} = 0$，$g_{uv} = g_{vu} = \frac{1}{u^2 + v^2}$，逆度规 $g^{uu} = g^{vv} = 0$，$g^{uv} = g^{vu} = u^2 + v^2$。计算沿 $v = 0$ 的 Christoffel 符号：

$$
\begin{aligned}
\Gamma^u_{uu} &= \frac{1}{2} g^{uv}\big(2\partial_u g_{vu} - \partial_v g_{uu}\big)
= (u^2 + v^2)\,\partial_u\!\left(\frac{1}{u^2 + v^2}\right) = \frac{-2u}{u^2 + v^2}, \\
\Gamma^v_{uu} &= \frac{1}{2} g^{vu}\big(2\partial_u g_{uu} - \partial_u g_{uu}\big) = 0.
\end{aligned}
$$

因此 $v \equiv 0$ 保持测地线方程的 $v$ 分量恒成立，且 $u(\lambda)$ 满足

$$
\ddot u - \frac{2}{u}\dot u^2 = 0 \implies \frac{\mathrm{d}}{\mathrm{d}\lambda}\!\left(u^{-2}\dot u\right) = 0 \implies -\frac{1}{u(\lambda)} = c\lambda + d.
$$

取初值 $u(0) = 1, \dot u(0) = 1$（$c = 1, d = -1$），得类光测地线 $u(\lambda) = \frac{1}{1 - \lambda}, v(\lambda) = 0$。随着 $\lambda \to 1^-$，曲线在商环面 $T^2$ 上无限缠绕且切向量发散，无法延拓至 $\lambda = 1$。这严格证明紧致 Clifton–Pohl 环面测地不完备。

**6.6.** 以下自包含 Python 脚本实现四维有限差分 Kretschmann 标量计算及径向自由落体固有时与坐标时积分：

```python
import numpy as np
from scipy.integrate import quad

def g_schw(x, M=1.0):
    t, r, th, ph = x
    f = 1.0 - 2.0 * M / r
    return np.diag([-f, 1.0/f, r*r, (r*np.sin(th))**2])

def christoffel(x, M=1.0, h=1e-4):
    gi = np.linalg.inv(g_schw(x, M))
    dg = np.zeros((4, 4, 4))
    for k in range(4):
        xp, xm = x.copy(), x.copy()
        xp[k] += h; xm[k] -= h
        dg[k] = (g_schw(xp, M) - g_schw(xm, M)) / (2.0 * h)
    G = np.zeros((4, 4, 4))
    for m in range(4):
        for a in range(4):
            for b in range(4):
                t = dg[a, :, b] + dg[b, :, a] - dg[:, a, b]
                G[m, a, b] = 0.5 * np.sum(gi[m] * t)
    return G

def kretschmann(r, th=1.1, M=1.0, h=1e-4):
    x0 = np.array([0.0, r, th, 0.0])
    g = g_schw(x0, M)
    gi = np.linalg.inv(g)
    G0 = christoffel(x0, M, h)
    dG = np.zeros((4, 4, 4, 4))
    for k in range(4):
        xp, xm = x0.copy(), x0.copy()
        xp[k] += h; xm[k] -= h
        dG[k] = (christoffel(xp, M, h)
                 - christoffel(xm, M, h)) / (2.0 * h)
    R = np.zeros((4, 4, 4, 4))
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    R[a,b,c,d] = (
                        dG[c,a,b,d] - dG[d,a,b,c]
                        + np.dot(G0[a,c,:], G0[:,b,d])
                        - np.dot(G0[a,d,:], G0[:,b,c])
                    )
    Rd = np.einsum("am,mbcd->abcd", g, R)
    Ru = np.einsum("ai,bj,ck,dl,ijkl->abcd", gi, gi, gi, gi, Rd)
    return float(np.sum(Rd * Ru))

for r in [6.0, 3.0, 2.01, 1.0]:
    kn, ke = kretschmann(r), 48.0 / (r**6)
    print(f"r={r:4.2f}: K_num={kn:.6f}, exact={ke:.6f}, "
          f"err={abs(kn-ke)/ke:.2e}")

M, r0 = 1.0, 6.0
E = np.sqrt(1.0 - 2.0 * M / r0)
tau_h, _ = quad(lambda r: 1/np.sqrt(2*M/r - 2*M/r0), 2*M, r0)
tau_0, _ = quad(lambda r: 1/np.sqrt(2*M/r - 2*M/r0), 0.0, r0)
tau_ex = 0.5 * np.pi * np.sqrt(r0**3 / (2.0 * M))
t1, _ = quad(
    lambda r: E / ((1 - 2*M/r) * np.sqrt(2*M/r - 2*M/r0)),
    2.001*M, r0
)
t2, _ = quad(
    lambda r: E / ((1 - 2*M/r) * np.sqrt(2*M/r - 2*M/r0)),
    2.00001*M, r0
)
print(f"tau(6M->2M)={tau_h:.6f}, tau(6M->0)={tau_0:.6f} "
      f"(exact {tau_ex:.6f})")
print(f"t(6M->2.001M)={t1:.4f}, t(6M->2.00001M)={t2:.4f}")
```

**实际运行输出与解读：**

- **Kretschmann 标量**：在 $r = 6.0, 3.0, 1.0$ 处数值结果分别为 $0.001029$、$0.065844$、$48.000002$，与精确公式 $48M^2/r^6$ 的相对误差均在 $10^{-8}$ 量级；在视界外极近处 $r = 2.01$ 处，$\mathcal{K}_{\mathrm{num}} = 0.730345$ 逼近精确值 $0.727889$（相对误差 $3.38 \times 10^{-3}$ 略增，恰因 $g_{rr} = (1 - 2M/r)^{-1}$ 在坐标奇点处剧烈变化放大了二阶差分截断误差），而视界内部 $r = 1.0$ 又恢复至 $4.41 \times 10^{-8}$ 精度，清晰印证 $r = 2M$ 并非曲率奇点，真奇点仅在 $r = 0$。
- **固有时与坐标时对比**：粒子从 $r_0 = 6M$ 自由落入，仅需有限固有时 $\tau(6M \to 2M) = 14.826921 M$ 即平滑穿过事件视界，并于 $\tau(6M \to 0) = 16.324194 M$（与解析值 $\frac{\pi}{2}\sqrt{108} M = 16.324194 M$ 吻合至 7 位有效数字）抵达真奇点；然而无穷远静止观察者的坐标时从 $t(6M \to 2.001M) = 34.6719 M$ 激增至 $t(6M \to 2.00001M) = 43.8840 M$，每将 $r - 2M$ 缩小 $100$ 倍约增加 $2M\ln(100) \approx 9.2103 M$，对数发散至 $+\infty$。

## 第 7 章\quad度量几何、Gromov–Hausdorff 收敛与综合曲率

**7.1.** 设 $x, y \in X$，记 $L = d(x, y)$。在二进有理点集 $D = \{k/2^m : m \ge 0,\; 0 \le k \le 2^m\} \subset [0, 1]$ 上递归定义 $\gamma\colon D \to X$：令 $\gamma(0) = x,\,\gamma(1) = y$；若 $\gamma(k/2^m)$ 与 $\gamma((k+1)/2^m)$ 已定义，则取它们的一个中点作为 $\gamma((2k+1)/2^{m+1})$。

对 $m$ 归纳易证：对一切 $0 \le k < 2^m$ 有 $d(\gamma(k/2^m), \gamma((k+1)/2^m)) = L/2^m$。于是对任意二进有理点 $s < t$（通分为 $s = i/2^m, t = j/2^m$），由三角不等式一方面有

$$
d\bigl(\gamma(s), \gamma(t)\bigr)
\le \sum_{r=i}^{j-1} d\bigl(\gamma(r/2^m), \gamma((r+1)/2^m)\bigr)
= (t - s)L.
$$

另一方面，同理有 $d(\gamma(0),\gamma(s)) \le sL$ 与 $d(\gamma(t),\gamma(1)) \le (1-t)L$，故

$$
L = d\bigl(\gamma(0), \gamma(1)\bigr)
  \le sL + d\bigl(\gamma(s), \gamma(t)\bigr) + (1-t)L,
$$

从而 $d(\gamma(s), \gamma(t)) \ge (t-s)L$。因此 $\gamma\colon D \to X$ 满足等距关系 $d(\gamma(s), \gamma(t)) = |t-s|L$，特别是一致连续。因 $D$ 在 $[0,1]$ 中稠密且 $X$ 完备，$\gamma$ 唯一延拓为连续曲线 $\gamma\colon [0,1] \to X$，且保持 $d(\gamma(s), \gamma(t)) = |t-s|L$，故 $\operatorname{Length}(\gamma) = L = d(x,y)$，即 $(X, d)$ 是测地空间。

反例：取挖去原点的欧氏平面 $X = {\mathbb{R}}^2 \setminus \{0\}$ 并赋以标准欧氏度量 $d(u,v) = |u-v|$。任意两点可由绕过原点的折线相连且长度可任意逼近 $|u-v|$，故 $X$ 是长度空间；但对 $x = (-1,0)$ 与 $y = (1,0)$，欧氏平面中唯一长度为 $2$ 的曲线经过原点 $0 \notin X$，故 $X$ 中无极小测地线连接 $x, y$。

**7.2.** 对单点空间 $\{\mathrm{pt}\}$，唯一对应关系为 $R = X \times \{\mathrm{pt}\}$，其失真度为

$$
\operatorname{dis}(R)
= \sup_{x, x' \in X} \bigl|d_X(x, x') - 0\bigr|
= \operatorname{diam}(X).
$$

由定理 7.10 立得 $d_{\mathrm{GH}}(X, \{\mathrm{pt}\}) = \frac{1}{2}\operatorname{dis}(R) = \frac{1}{2}\operatorname{diam}(X)$。

对于平坦环面 $T_\varepsilon = S^1_1 \times S^1_\varepsilon$，因子圆周的直径分别为 $\pi$ 与 $\pi\varepsilon$，故在乘积度量 $d_{T_\varepsilon}((u_1,v_1),(u_2,v_2)) = \sqrt{d_1(u_1,u_2)^2 + d_\varepsilon(v_1,v_2)^2}$ 下，

$$
\operatorname{diam}(T_\varepsilon) = \sqrt{\pi^2 + (\pi\varepsilon)^2}
= \pi\sqrt{1+\varepsilon^2},
\qquad \operatorname{diam}(S^1_1) = \pi.
$$

由直径下界得

$$
d_{\mathrm{GH}}(T_\varepsilon, S^1_1)
\ge \frac{1}{2}\bigl|\operatorname{diam}(T_\varepsilon) - \operatorname{diam}(S^1_1)\bigr|
= \frac{\pi}{2}\bigl(\sqrt{1+\varepsilon^2} - 1\bigr).
$$

另一方面，取投影对应关系 $R_\pi = \{((u,v), u) : u \in S^1_1,\, v \in S^1_\varepsilon\}$。对任意两对元素，有

$$
0 \le \sqrt{d_1^2 + d_\varepsilon^2} - d_1
  = \frac{d_\varepsilon^2}{\sqrt{d_1^2+d_\varepsilon^2}+d_1}
  \le d_\varepsilon \le \pi\varepsilon,
$$

且当 $u_1 = u_2$ 且 $v_1, v_2$ 为 $S^1_\varepsilon$ 对径点时取到等号 $\pi\varepsilon$。故 $\operatorname{dis}(R_\pi) = \pi\varepsilon$，从而 $d_{\mathrm{GH}}(T_\varepsilon, S^1_1) \le \frac{1}{2}\operatorname{dis}(R_\pi) = \frac{\pi}{2}\varepsilon$。

**7.3.** 记 $r \coloneqq \operatorname{dist}(p, C) = \inf_{x \in C} d(p, x)$。取极小化点列 $\{x_n\} \subset C$ 使 $d(p, x_n) \to r$。对任意 $n, m$，因 $C$ 凸，连接 $x_n, x_m$ 的测地线中点 $m_{nm} \in C$，故 $d(p, m_{nm}) \ge r$。将 $t = 1/2$ 代入 $\mathrm{CAT}(0)$ 不等式 (7.4) 得

$$
r^2 \le d(p, m_{nm})^2
\le \frac{1}{2}d(p, x_n)^2 + \frac{1}{2}d(p, x_m)^2 - \frac{1}{4}d(x_n, x_m)^2,
$$

移项得

$$
d(x_n, x_m)^2
\le 2d(p, x_n)^2 + 2d(p, x_m)^2 - 4r^2 \to 0
\qquad (n,m\to\infty).
$$

故 $\{x_n\}$ 为 Cauchy 列。由 $X$ 完备且 $C$ 闭，其极限 $\bar{x} \in C$ 满足 $d(p,\bar{x}) = r$。若另有一点 $\bar{x}' \in C$ 亦实现 $r$，同式给出 $d(\bar{x}, \bar{x}')^2 \le 2r^2 + 2r^2 - 4r^2 = 0$，故最近点 $\pi_C(p) \coloneqq \bar{x}$ 唯一。

下证 $\pi_C$ 为 $1$-Lipschitz 映射。设 $p, q \in X$，简记 $\bar{p} = \pi_C(p),\,\bar{q} = \pi_C(q)$；若 $\bar{p} = \bar{q}$ 则结论平凡，以下设 $\bar{p} \neq \bar{q}$。由最近点性质，对测地线 $[\bar{p}\bar{q}] \subset C$ 上任一点 $z = \gamma(t)$（$t \in (0,1]$）均有 $d(p, z) \ge d(p, \bar{p})$。于是 (7.4) 给出

$$
0 \le d(p, z)^2 - d(p, \bar{p})^2
\le t\bigl(d(p,\bar{q})^2 - d(p,\bar{p})^2 - (1-t)d(\bar{p},\bar{q})^2\bigr).
$$

除以 $t > 0$ 并令 $t \to 0^+$，得 $d(p, \bar{q})^2 \ge d(p,\bar{p})^2 + d(\bar{p},\bar{q})^2$；同理有 $d(q, \bar{p})^2 \ge d(q,\bar{q})^2 + d(\bar{p},\bar{q})^2$。若 $p = \bar{p}$ 或 $q = \bar{q}$，两式已直接给出 $d(p, q) \ge d(\bar{p}, \bar{q})$，故以下设 $p \neq \bar{p}$ 且 $q \neq \bar{q}$。此时由上式知欧氏比较角 $\alpha \coloneqq \tilde{\measuredangle}_0(\bar{p}\,{}^p_{\bar{q}}) \ge \frac{\pi}{2}$；对任意 $z \in ]\bar{p}\bar{q}]$ 与 $p' \in ]\bar{p}p]$ 重复此论证（注意 $\pi_C(p') = \bar{p}$：若有 $c \in C$ 使 $d(p', c) < d(p', \bar{p})$，则 $d(p, c) \le d(p, p') + d(p', c) < d(p, \bar{p})$，矛盾），得 $\tilde{\measuredangle}_0(\bar{p}\,{}^{p'}_{z}) \ge \frac{\pi}{2}$；令 $p', z \to \bar{p}$，即得 Alexandrov 夹角 $\measuredangle[\bar{p}\,{}^p_{\bar{q}}] \ge \frac{\pi}{2}$。同理 $\measuredangle[\bar{q}\,{}^q_{\bar{p}}] \ge \frac{\pi}{2}$。

记 $\theta_1 \coloneqq \tilde{\measuredangle}_0(\bar{q}\,{}^{\bar{p}}_p)$ 与 $\theta_2 \coloneqq \tilde{\measuredangle}_0(\bar{q}\,{}^p_q)$。由 $\mathrm{CAT}(0)$ 夹角比较及夹角三角不等式，

$$
\theta_1 + \theta_2
\ge \measuredangle[\bar{q}\,{}^{\bar{p}}_p] + \measuredangle[\bar{q}\,{}^p_q]
\ge \measuredangle[\bar{q}\,{}^{\bar{p}}_q]
\ge \frac{\pi}{2}.
$$

在比较三角形 $\tilde{\triangle}_0(p\bar{p}\bar{q})$ 中因 $\alpha \ge \frac{\pi}{2}$，必有 $\theta_1 < \frac{\pi}{2}$ 且斜边 $d(p, \bar{q}) \ge d(\bar{p}, \bar{q})$。分两种情形讨论：

- 若 $\theta_2 \ge \frac{\pi}{2}$，则在比较三角形 $\tilde{\triangle}_0(p\bar{q}q)$ 中直接得 $d(p, q) \ge d(p, \bar{q}) \ge d(\bar{p}, \bar{q})$。
- 若 $\theta_2 < \frac{\pi}{2}$，则 $\frac{\pi}{2} \le \theta_1 + \theta_2 < \pi$。在欧氏平面 ${\mathbb{R}}^2$ 中沿公共边 $[\tilde{p}\tilde{\bar{q}}]$ 两侧粘合比较三角形 $\tilde{\triangle}_0(p\bar{p}\bar{q})$ 与 $\tilde{\triangle}_0(p\bar{q}q)$，得到平面四边形 $\tilde{p}\tilde{\bar{p}}\tilde{\bar{q}}\tilde{q}$，其边长满足 $|\tilde{p}-\tilde{q}| = d(p,q)$、$|\tilde{\bar{p}}-\tilde{\bar{q}}| = d(\bar{p},\bar{q})$，且两底角满足 $\angle\tilde{\bar{p}} = \alpha \in [\frac{\pi}{2},\pi)$ 与 $\angle\tilde{\bar{q}} = \theta_1+\theta_2 \in [\frac{\pi}{2},\pi)$。将 $\tilde{p},\tilde{q}$ 向直线 $\ell = \tilde{\bar{p}}\tilde{\bar{q}}$ 作正交投影，两垂足分别落于线段 $[\tilde{\bar{p}}\tilde{\bar{q}}]$ 的两外侧，故由正交投影不增距性即得 $d(p,q) = |\tilde{p}-\tilde{q}| \ge |\tilde{\bar{p}}-\tilde{\bar{q}}| = d(\bar{p},\bar{q})$。

综上，$\pi_C$ 是 $1$-Lipschitz 映射。

**7.4.** 记商映射为 $\sigma\colon L \to L/G$。因 $G$ 紧且等距作用，所有轨道均为紧集，故对任意 $p, x \in L/G$ 及任一原像 $\hat{p} \in \sigma^{-1}(p)$，总存在 $\hat{x} \in \sigma^{-1}(x)$ 达到轨道间距：$d_L(\hat{p}, \hat{x}) = d(p, x)$；且对任意 $x_i, x_j \in L/G$ 及其原像 $\hat{x}_i, \hat{x}_j$，恒有 $d(x_i, x_j) \le d_L(\hat{x}_i, \hat{x}_j)$。

任取四点 $p, x_1, x_2, x_3 \in L/G$，若 $k > 0$ 则假设四点落于半径 $< D_k/4$ 的开球内（从而对每个 $i$ 均有 $d(p, x_i) < D_k/2$）；若 $k \le 0$ 则无半径限制。先固定原像 $\hat{p} \in \sigma^{-1}(p)$，再分别选取 $\hat{x}_i \in \sigma^{-1}(x_i)$（$i=1,2,3$）使 $d_L(\hat{p}, \hat{x}_i) = d(p, x_i)$。于是对任意 $i, j$ 均有

$$
d(x_i, x_j) \le d_L(\hat{x}_i, \hat{x}_j)
\le d_L(\hat{p},\hat{x}_i) + d_L(\hat{p},\hat{x}_j)
= d(p, x_i) + d(p, x_j).
$$

当 $k > 0$ 时，因 $d_L(\hat{p},\hat{x}_i) < D_k/2$，每个三元组 $(\hat{p},\hat{x}_i,\hat{x}_j)$ 的周长严格小于 $2D_k$，故模型角 $\tilde{\measuredangle}_k(\hat{p}\,{}^{\hat{x}_i}_{\hat{x}_j})$ 皆有定义（$k\le 0$ 时 $D_k = \infty$ 自动成立）。由 $M^2_k$ 余弦定理，在两边长 $d(p,x_i) = d_L(\hat{p},\hat{x}_i)$ 与 $d(p,x_j) = d_L(\hat{p},\hat{x}_j)$ 固定时，对边越短夹角越小，故

$$
\tilde{\measuredangle}_k\bigl(p\,{}^{x_i}_{x_j}\bigr)
\le \tilde{\measuredangle}_k\bigl(\hat{p}\,{}^{\hat{x}_i}_{\hat{x}_j}\bigr).
$$

对三对下标求和并应用 $L$ 的 $\mathrm{CBB}(k)$ 四点比较 (7.3)，即得

$$
\sum_{\mathrm{cyc}} \tilde{\measuredangle}_k\bigl(p\,{}^{x_i}_{x_j}\bigr)
\le \sum_{\mathrm{cyc}} \tilde{\measuredangle}_k\bigl(\hat{p}\,{}^{\hat{x}_i}_{\hat{x}_j}\bigr)
\le 2\pi.
$$

轨道空间也是完备长度空间。事实上，任一 Cauchy 列都有相邻点距离之和有限的子列，依次选择实现轨道距离的代表元，即得 $L$ 中的收敛列，投影回去便得原列的极限。投影实现轨道距离的代表元之间的近似最短曲线又给出长度性质，由此证得 $k \le 0$ 时 $L/G$ 整体为 $\mathrm{CBB}(k)$，而 $k > 0$ 时任意半径 $< D_k/4$ 的开球内成立 $\mathrm{CBB}(k)$ 四点比较。取 $L = S^n$（满足 $\mathrm{CBB}(1)$，$D_1 = \pi$）与紧群 $G = \{\pm 1\}$，即知 ${\mathbb{RP}}^n = S^n/\{\pm 1\}$ 局部为 $\mathrm{CBB}(1)$（实际上整体也是 $\mathrm{CBB}(1)$）。

**7.5.** 沿 Brenier–McCann 映射 $F_t(x) = \exp_x(-t\nabla\varphi(x))$，变量替换 $\mu_t = (F_t)_*\mu_0$ 与 Monge–Ampère 关系 $\rho_t(F_t(x)) J_t(x) = \rho_0(x)$ 将 Boltzmann 熵化为对固定初始测度 $\mu_0$ 的积分：

$$
\begin{aligned}
\operatorname{Ent}_{\mathfrak{m}}(\mu_t)
&= \int_M \ln\bigl(\rho_t(y)\bigr)\,\mathrm{d}\mu_t(y)
 = \int_M \ln\bigl(\rho_t(F_t(x))\bigr)\,\mathrm{d}\mu_0(x) \\
&= \int_M \ln\rho_0(x)\,\mathrm{d}\mu_0(x)
   - \int_M \ln J_t(x)\,\mathrm{d}\mu_0(x).
\end{aligned}
$$

令 $D(t) = J_t(x)^{1/n} > 0$，则 $\ln J_t(x) = n\ln D(t)$。对 $t \in (0, 1)$ 两次求导，利用 (7.10) 及 $(D'/D)^2 \ge 0$ 得

$$
\begin{aligned}
\frac{\mathrm{d}^2}{\mathrm{d} t^2}\bigl(-\ln J_t(x)\bigr)
&= -n\left(\frac{D''(t)}{D(t)} - \left(\frac{D'(t)}{D(t)}\right)^2\right) \\
&\ge -n\frac{D''(t)}{D(t)}
 \ge \operatorname{Ric}\bigl(\dot\gamma_x(t), \dot\gamma_x(t)\bigr),
\end{aligned}
$$

其中 $\gamma_x(t) = F_t(x)$ 是常速极小测地线，速率 $|\dot\gamma_x(t)| = |\nabla\varphi(x)| = d(x, F_1(x))$。由条件 $\operatorname{Ric}_g \ge K g$，有

$$
\frac{\mathrm{d}^2}{\mathrm{d} t^2}\bigl(-\ln J_t(x)\bigr)
\ge K\,|\dot\gamma_x(t)|^2 = K\,d\bigl(x, F_1(x)\bigr)^2.
$$

将上式在 $M$ 上关于 $\mu_0$ 积分，并在光滑紧流形上交换求导与积分次序，即得

$$
\frac{\mathrm{d}^2}{\mathrm{d} t^2}\operatorname{Ent}_{\mathfrak{m}}(\mu_t)
\ge K \int_M d\bigl(x, F_1(x)\bigr)^2\,\mathrm{d}\mu_0(x)
= K\,W_2(\mu_0, \mu_1)^2.
$$

**7.6.** 在连续情形，单调重排 $T(x) = 0.25 + 3x$ 将 $\mu_0 = \mathrm{Unif}[0, 0.25]$ 推前为 $\mu_1 = \mathrm{Unif}[0.25, 1.0]$，精确传输代价为

$$
W_2^2 = 4\int_0^{0.25} (0.25 + 2x)^2\,\mathrm{d} x
= \frac{2}{3}\bigl(0.75^3 - 0.25^3\bigr) = \frac{13}{48},
$$

故 $W_2 = \sqrt{13/48} \approx 0.520416$；且位移插值 $\mu_t$ 是长度 $L(t) = 0.25 + 0.5 t$ 区间上的均匀分布，其精确熵 $\operatorname{Ent}(\mu_t) = -\ln(0.25 + 0.5 t)$ 严格凸。在离散网格上，用线形规划求最优耦合 $\pi$ 后，对每个搬运位置 $(1-t)x_i + t x_j$ 采用线性权重分摊到相邻两个格点以消除离散网格混叠：

```python
import numpy as np
from scipy.optimize import linprog

N = 40
h = 1.0 / N
x = (np.arange(N) + 0.5) * h
mu0 = np.zeros(N); mu0[:10] = 0.1
mu1 = np.zeros(N); mu1[10:] = 1.0 / 30.0
C = (x[:, None] - x[None, :])**2

A_eq = np.vstack([
    np.kron(np.eye(N), np.ones((1, N))),
    np.kron(np.ones((1, N)), np.eye(N)),
])
b_eq = np.concatenate([mu0, mu1])
res = linprog(C.ravel(), A_eq=A_eq, b_eq=b_eq, method="highs")
pi = res.x.reshape(N, N)
print(f"W2_LP={np.sqrt(res.fun):.6f}  "
      f"W2_exact={np.sqrt(13.0/48.0):.6f}")

for t in [0.0, 0.25, 0.5, 0.75, 1.0]:
    pos = (1.0 - t) * x[:, None] + t * x[None, :]
    u = np.clip(pos / h - 0.5, 0.0, N - 1.000001)
    k = u.astype(int)
    w = u - k
    w0, w1 = (pi * (1 - w)).ravel(), (pi * w).ravel()
    mut = np.bincount(k.ravel(), weights=w0, minlength=N)
    mut += np.bincount((k + 1).ravel(), weights=w1, minlength=N)
    m = mut > 1e-12
    ent = np.sum(mut[m] * np.log(mut[m] / h))
    ex = -np.log(0.25 + 0.5 * t)
    bd = (1.0 - t) * np.log(4.0) + t * np.log(4.0 / 3.0)
    print(f"t={t:4.2f}  Ent={ent:.4f}  "
          f"exact={ex:.4f}  chord={bd:.4f}")
```

实测输出：

```text
W2_LP=0.520617  W2_exact=0.520416
t=0.00  Ent=1.3863  exact=1.3863  chord=1.3863
t=0.25  Ent=0.9626  exact=0.9808  chord=1.1116
t=0.50  Ent=0.6931  exact=0.6931  chord=0.8370
t=0.75  Ent=0.4505  exact=0.4700  chord=0.5623
t=1.00  Ent=0.2877  exact=0.2877  chord=0.2877
```

离散线性规划所得 $W_2 = 0.520617$ 与解析值 $0.520416$ 吻合至 $2\times 10^{-4}$；在所有插值时刻 $t \in (0, 1)$，离散熵 $\operatorname{Ent}(\mu_t)$ 与精确熵高度一致且严格位于线性弦 `chord` 之下（如 $t=0.50$ 时 $0.6931 < 0.8370$），直观验证了欧氏区间上 $\mathrm{CD}(0,\infty)$ 的位移凸性。

## 第 8 章\quad辛流形、Poisson 几何、接触几何与现代辛拓扑

**8.1.** 假设存在 $\beta \in \Omega^1(M)$ 使 $\omega = \mathrm{d}\beta$。因为 $\mathrm{d}\omega = 0$，由外微分 Leibniz 律立刻得

$$
\mathrm{d}\bigl(\beta \wedge \omega^{n-1}\bigr)
= \mathrm{d}\beta \wedge \omega^{n-1} - \beta \wedge \mathrm{d}(\omega^{n-1})
= \omega^n.
$$

因 $M$ 是闭（紧致无边）流形，由 Stokes 定理得

$$
\int_M \omega^n = \int_M \mathrm{d}(\beta \wedge \omega^{n-1}) = \int_{\partial M} \beta \wedge \omega^{n-1} = 0.
$$

但这与 $\omega^n$ 是处处非零的体积形式（在典范定向下 $\int_M \omega^n > 0$）矛盾。故闭辛流形上的 $\omega$ 必非恰当，即 $[\omega] \neq 0 \in H^2_{\mathrm{dR}}(M)$。

对 $n \ge 2$，球面 $S^{2n}$ 满足 $H^2_{\mathrm{dR}}(S^{2n}) = 0$，即 $S^{2n}$ 上任何闭 $2$-形式都是恰当的。由上述结论即知 $S^{2n}$（$n \ge 2$）不能赋予任何辛形式。

**8.2.** 直接计算缩并：$\iota_{\partial_{\theta_1}}(\mathrm{d}\theta_1 \wedge \mathrm{d}\theta_2) = \mathrm{d}\theta_2$。显然 $\mathrm{d}(\mathrm{d}\theta_2) = 0$，故 $\mathcal{L}_X\omega = \mathrm{d}(\iota_X\omega) = 0$，$X = \partial_{\theta_1}$ 是辛向量场。

反证它不是 Hamilton 向量场：若存在全局光滑函数 $H \in C^\infty(T^2)$ 使 $\mathrm{d} H = \mathrm{d}\theta_2$，则沿闭合圆周 $\gamma(t) = (0, t)$（$t \in [0, 2\pi]$）积分得

$$
0 = H\bigl(\gamma(2\pi)\bigr) - H\bigl(\gamma(0)\bigr)
  = \int_\gamma \mathrm{d} H
  = \int_0^{2\pi} \mathrm{d} t = 2\pi,
$$

矛盾。也可从极值原理看：紧流形 $T^2$ 上任何光滑函数 $H$ 必有临界点（极大值点），该点处 $X_H = 0$，而 $X = \partial_{\theta_1}$ 处处非零。

$X = \partial_{\theta_1}$ 的时间-$\alpha$ 流为 $\varphi_\alpha(\theta_1, \theta_2) = (\theta_1 + \alpha \bmod 2\pi,\; \theta_2)$。当 $\alpha \notin 2\pi{\mathbb{Z}}$ 时，对所有点均有 $\theta_1 + \alpha \not\equiv \theta_1 \pmod{2\pi}$，故 $\varphi_\alpha$ 没有任何不动点。

**8.3.** 因为 $X, Y$ 是辛向量场，有 $\mathcal{L}_X\omega = 0$、$\mathcal{L}_Y\omega = 0$ 及 $\mathrm{d}\omega = 0$，从而 $\mathrm{d}(\iota_X\omega) = 0$ 与 $\mathrm{d}(\iota_Y\omega) = 0$。利用恒等式 $\iota_{[X,Y]} = \mathcal{L}_X\iota_Y - \iota_Y\mathcal{L}_X$ 与 Cartan 公式：

$$
\begin{aligned}
\iota_{[X,Y]}\omega
&= \mathcal{L}_X(\iota_Y\omega) - \iota_Y(\mathcal{L}_X\omega)
 = \mathcal{L}_X(\iota_Y\omega) \\
&= \mathrm{d}(\iota_X\iota_Y\omega) + \iota_X\mathrm{d}(\iota_Y\omega)
 = \mathrm{d}\bigl(\omega(Y, X)\bigr).
\end{aligned}
$$

这就证明了 $[X, Y]$ 是 Hamilton 向量场，其 Hamilton 函数恰为 $h = \omega(Y, X)$。

特别取 $X = X_f,\, Y = X_g$，则

$$
\iota_{[X_f, X_g]}\omega
= \mathrm{d}\bigl(\omega(X_g, X_f)\bigr)
= -\mathrm{d}\bigl(\omega(X_f, X_g)\bigr)
= -\mathrm{d}\{f, g\}
= \iota_{-X_{\{f,g\}}}\omega.
$$

由 $\omega$ 的非退化性立得 $X_{\{f,g\}} = -[X_f, X_g]$。最后验证 Jacobi 恒等式：利用 $\{f, g\} = X_g(f)$ 与上述负同态性质，

$$
\begin{aligned}
\{f, \{g, h\}\}
&= X_{\{g,h\}}(f) = -[X_g, X_h](f) \\
&= -X_g\bigl(X_h(f)\bigr) + X_h\bigl(X_g(f)\bigr) \\
&= -\{\{f, h\}, g\} + \{\{f, g\}, h\} \\
&= -\{g, \{h, f\}\} - \{h, \{f, g\}\}.
\end{aligned}
$$

移项即得 $\{f,\{g,h\}\} + \{g,\{h,f\}\} + \{h,\{f,g\}\} = 0$。

**8.4.** 记 ${\mathbb{R}}^{2n+2}$ 上的径向 Liouville 向量场为 $Y \coloneqq \frac{1}{2}\sum_{k=1}^{n+1}(x_k\partial_{x_k} + y_k\partial_{y_k})$，其与标准辛形式 $\omega_0 = \sum_{k=1}^{n+1} \mathrm{d} x_k\wedge\mathrm{d} y_k$ 的缩并恰为

$$
\tilde\alpha \coloneqq \iota_Y\omega_0
= \frac{1}{2}\sum_{k=1}^{n+1}(x_k\,\mathrm{d} y_k - y_k\,\mathrm{d} x_k),
$$

且 $\alpha = i^*\tilde\alpha$（$i\colon S^{2n+1}\hookrightarrow{\mathbb{R}}^{2n+2}$）。直接求外微分得 $\mathrm{d}\tilde\alpha = \omega_0$，于是

$$
\iota_Y\bigl(\omega_0^{n+1}\bigr)
= (n+1)\,(\iota_Y\omega_0)\wedge \omega_0^n
= (n+1)\,\tilde\alpha \wedge (\mathrm{d}\tilde\alpha)^n.
$$

在 $S^{2n+1}$ 上，径向向量场 $Y$ 处处横截于球面（外法向），而 $\omega_0^{n+1}$ 是 ${\mathbb{R}}^{2n+2}$ 的处处非零体积形式，故拉回至 $S^{2n+1}$ 后

$$
\alpha \wedge (\mathrm{d}\alpha)^n
= \frac{1}{n+1}\,i^*\bigl(\iota_Y \omega_0^{n+1}\bigr) \neq 0
$$

处处非零，即 $\alpha$ 是 $S^{2n+1}$ 上的接触形式。

为求 Reeb 向量场 $R$，考虑切于 $S^{2n+1}$ 的向量场

$$
R \coloneqq 2\sum_{k=1}^{n+1}\left(x_k\frac{\partial}{\partial y_k} - y_k\frac{\partial}{\partial x_k}\right).
$$

首先，$R(\sum(x_k^2+y_k^2)) = 0$，故 $R$ 切于 $S^{2n+1}$；其次，在 $S^{2n+1}$ 上计算

$$
\alpha(R) = \frac{1}{2}\sum_{k=1}^{n+1} 2(x_k^2 + y_k^2) = |z|^2 = 1;
$$

再次，$\iota_R(\mathrm{d}\tilde\alpha) = \iota_R\omega_0 = -2\sum_{k=1}^{n+1}(x_k\mathrm{d} x_k + y_k\mathrm{d} y_k) = -\mathrm{d}(|z|^2)$，其限制到 $S^{2n+1}$（$|z|^2 \equiv 1$）恒为零，故 $\iota_R\mathrm{d}\alpha = 0$。由唯一性，$R$ 正是 $\alpha$ 的 Reeb 向量场。在复坐标 $z_k = x_k + iy_k$ 下，$R(z) = 2iz$，其流 $\phi_t(z) = e^{2it}z$ 的全体轨道都是周期为 $\pi$ 的 Hopf 大圆。

**8.5.** 因为线性映射 $A \coloneqq PM\colon {\mathbb{R}}^{2n} \to {\mathbb{R}}^2$ 满射（$M$ 可逆且 $P$ 满射），半径为 $r$ 的球 $B^{2n}(r)$ 在 $A$ 下的像为

$$
A\bigl(B^{2n}(r)\bigr)
= \bigl\{w \in {\mathbb{R}}^2 : w^T (A A^T)^{-1} w \le r^2\bigr\}.
$$

验证如下：取 $A$ 的奇异值分解 $A = U\Sigma V^T$（$U \in \mathrm{O}(2),\, V \in \mathrm{O}(2n)$，$\Sigma = [\operatorname{diag}(\sigma_1,\sigma_2), 0]$），则 $A(B^{2n}(r))$ 恰是以半轴 $r\sigma_1, r\sigma_2$ 构成的椭圆，其面积为 $\pi r^2 \sigma_1\sigma_2 = \pi r^2\sqrt{\det(AA^T)} = \pi r^2\sqrt{\det(PMM^TP^T)}$。

记 $A = PM$ 的两行向量为 $u^T, v^T \in ({\mathbb{R}}^{2n})^*$（即 $u = M^T e_1,\, v = M^T f_1$，其中 $e_1, f_1$ 为 $(q_1, p_1)$ 对应的标准基向量）。则 $2\times 2$ Gram 矩阵为

$$
A A^T = \begin{pmatrix} \|u\|^2 & \langle u, v\rangle \\ \langle u, v\rangle & \|v\|^2 \end{pmatrix},
\quad
\det(A A^T) = \|u\|^2\|v\|^2 - \langle u, v\rangle^2.
$$

另一方面，因 $M \in \mathrm{Sp}(2n,{\mathbb{R}})$，其转置 $M^T$ 也属于 $\mathrm{Sp}(2n,{\mathbb{R}})$（由 $M J_0^{-1} M^T = J_0^{-1}$ 与 $J_0^{-1} = -J_0$ 立得 $M^T J_0 M = J_0 \iff M J_0 M^T = J_0$）。于是

$$
1 = \langle e_1, J_0 f_1\rangle
  = \langle e_1, M J_0 M^T f_1\rangle
  = \langle M^T e_1, J_0 M^T f_1\rangle
  = \langle u, J_0 v\rangle.
$$

因为 $J_0$ 是正交矩阵，有 $\|J_0 v\| = \|v\|$ 且 $\langle u, J_0 v\rangle^2$ 与 $\langle u, v\rangle^2$ 之和满足：向量 $v$ 与 $J_0 v$ 相互正交（$\langle v, J_0 v\rangle = 0$）且等长 $\|v\|$。将 $u$ 投影到正交二维子空间 $\operatorname{span}\{v, J_0 v\}$ 上，由 Bessel 不等式立即得

$$
\|u\|^2 \ge \frac{\langle u, v\rangle^2}{\|v\|^2}
          + \frac{\langle u, J_0 v\rangle^2}{\|J_0 v\|^2}
        = \frac{\langle u, v\rangle^2 + 1}{\|v\|^2}.
$$

两边同乘 $\|v\|^2$ 并移项，即得

$$
\det\bigl(PMM^TP^T\bigr) = \|u\|^2\|v\|^2 - \langle u, v\rangle^2 \ge 1.
$$

故投影椭圆面积 $\pi r^2 \sqrt{\det(PMM^TP^T)} \ge \pi r^2$。

**8.6.** 在实坐标 $z = (x_1, y_1, x_2, y_2) \in S^3$ 下，标准辛形式为 $\omega_0(u, v) = (u_1 v_2 - u_2 v_1) + (u_3 v_4 - u_4 v_3)$，轨道生成向量场为 $X^\#(z) = iz = (-y_1, x_1, -y_2, x_2)$；而 $S^2 \subset {\mathbb{R}}^3$ 上的标准面积形式为 $\omega_{S^2}(p)(w_1, w_2) = \langle p, w_1 \times w_2\rangle$，Fubini–Study 形式为 $\omega_{\mathrm{FS}} = \frac{1}{4}\omega_{S^2}$。利用中心差分计算 $\mathrm{d}\pi_z$ 并在 $50$ 个随机切向量对上验证：

```python
import numpy as np

def hopf(z):
    z1 = z[0] + 1j * z[1]
    z2 = z[2] + 1j * z[3]
    prod = np.conj(z1) * z2
    return np.array([2.0 * prod.real, 2.0 * prod.imag,
                     abs(z1)**2 - abs(z2)**2])

def d_hopf(z, v, eps=1e-7):
    return (hopf(z + eps * v) - hopf(z - eps * v)) / (2 * eps)

def omega0(u, v):
    return (u[0]*v[1] - u[1]*v[0]) + (u[2]*v[3] - u[3]*v[2])

rng = np.random.default_rng(123)
err_red, err_iso = 0.0, 0.0
for _ in range(50):
    z = rng.normal(size=4); z /= np.linalg.norm(z)
    u = rng.normal(size=4); u -= np.dot(u, z) * z
    v = rng.normal(size=4); v -= np.dot(v, z) * z
    p = hopf(z)
    du, dv = d_hopf(z, u), d_hopf(z, v)
    w_fs = 0.25 * np.dot(p, np.cross(du, dv))
    err_red = max(err_red, abs(omega0(u, v) - w_fs))
    X_orb = np.array([-z[1], z[0], -z[3], z[2]])
    err_iso = max(err_iso, abs(omega0(X_orb, u)))

print(f"max|i*w0 - pi*wFS| = {err_red:.2e}")
print(f"max|w0(Xorb, u)|   = {err_iso:.2e}")
```

实测输出：

```text
max|i*w0 - pi*wFS| = 1.18e-09
max|w0(Xorb, u)|   = 7.77e-16
```

结果证实：在全部 50 组随机采样点与切向量对上，$i^*\omega_0$ 与 $\pi^*(\frac{1}{4}\omega_{S^2})$ 一致至 $1.18\times 10^{-9}$（仅受中心差分步长限制），而轨道切向量 $X^\#(z)$ 与 $T_z S^3$ 处处辛正交至机器精度 $7.77\times 10^{-16}$，精确验证了 Marsden–Weinstein 辛约化定理在 ${\mathbb{C}}^2/\!/\mathrm{U}(1) = {\mathbb{CP}}^1 \cong S^2$ 上的具体实现。

## 第 9 章\quad基本群、覆叠空间与 Seifert–van Kampen 定理

**9.1.** 设 $h_1,h_2$ 是 $X$ 中两条从 $x_0$ 到 $x_1$ 的道路。对任意 $[f]\in\pi_1(X,x_1)$，由命题 9.2 有

$$
\begin{aligned}
\beta_{h_1}([f]) &= [h_1\cdot f\cdot\bar h_1]
  = [h_1\cdot\bar h_2]\,[h_2\cdot f\cdot\bar h_2]\,[h_2\cdot\bar h_1]\\
  &= [h_1\cdot\bar h_2]\,\beta_{h_2}([f])\,[h_1\cdot\bar h_2]^{-1}.
\end{aligned}
$$

记 $g=h_1\cdot\bar h_2$，它是基于 $x_0$ 的回路，故 $[g]\in\pi_1(X,x_0)$。

**充分性**：若 $\pi_1(X,x_0)$ 阿贝尔，则对任意 $[f]$ 有 $[g]\,\beta_{h_2}([f])\,[g]^{-1}=\beta_{h_2}([f])$，即 $\beta_{h_1}=\beta_{h_2}$，与道路选择无关。

**必要性**：设对任意两点与任意连接道路，$\beta_h$ 均与 $h$ 无关。取 $x_1=x_0$，任取 $[g],[f]\in\pi_1(X,x_0)$。分别取连接 $x_0$ 至 $x_0$ 的道路 $h_1=g$ 与 $h_2=c_{x_0}$，于是

$$
[g][f][g]^{-1}=\beta_g([f])=\beta_{c_{x_0}}([f])=[f],
$$

即 $[g][f]=[f][g]$，故 $\pi_1(X,x_0)$ 为阿贝尔群。

**9.2.** (1) 反设存在连续收缩 $r:{\mathbb{RP}}^2\to{\mathbb{RP}}^1$，即 $r\circ i=\mathrm{id}_{{\mathbb{RP}}^1}$，其中 $i:{\mathbb{RP}}^1\hookrightarrow{\mathbb{RP}}^2$ 为标准包含。注意到 ${\mathbb{RP}}^1\cong S^1$，故由定理 9.6 与例 9.12 有 $\pi_1({\mathbb{RP}}^1)\cong{\mathbb{Z}}$ 且 $\pi_1({\mathbb{RP}}^2)\cong{\mathbb{Z}}/2$。取基本群函子得复合

$$
{\mathbb{Z}}\xrightarrow{\;i_*\;}{\mathbb{Z}}/2\xrightarrow{\;r_*\;}{\mathbb{Z}}
$$

满足 $r_*\circ i_*=\mathrm{id}_{\mathbb{Z}}$。然而任何群同态 ${\mathbb{Z}}/2\to{\mathbb{Z}}$ 必将 $2$-挠元映至 ${\mathbb{Z}}$ 中唯一的有限阶元 $0$，即 $r_*=0$，不可能使 $r_*\circ i_*=\mathrm{id}_{\mathbb{Z}}$，矛盾。故不存在此类收缩。

(2) 设 $f:{\mathbb{RP}}^2\to S^1$ 连续，令 $y_0=f(x_0)$，不妨平移 $S^1$ 使 $y_0=1$。考虑万有覆叠 $p:({\mathbb{R}},0)\to(S^1,1)$，其像子群 $p_*\pi_1({\mathbb{R}},0)=\{0\}$。由于 $\pi_1({\mathbb{RP}}^2,x_0)\cong{\mathbb{Z}}/2$ 而 $\pi_1(S^1,1)\cong{\mathbb{Z}}$ 无非平凡挠元，诱导同态 $f_*:{\mathbb{Z}}/2\to{\mathbb{Z}}$ 必为零同态，从而

$$
f_*\bigl(\pi_1({\mathbb{RP}}^2,x_0)\bigr)=\{0\}=p_*\bigl(\pi_1({\mathbb{R}},0)\bigr).
$$

因 ${\mathbb{RP}}^2$ 道路连通且局部道路连通，由定理 9.9(1) 存在连续提升 $\tilde f:{\mathbb{RP}}^2\to{\mathbb{R}}$ 满足 $p\circ\tilde f=f$。在可缩空间 ${\mathbb{R}}$ 中，令 $\tilde H(x,t)=(1-t)\tilde f(x)$，则 $H=p\circ\tilde H:{\mathbb{RP}}^2\times I\to S^1$ 是从 $f$ 到常映射 $1$ 的连续同伦，故 $f$ 零伦。

**9.3.** 记 $X=S^1\vee S^1$，由推论 9.14 知 $\pi_1(X,x_0)\cong F_2=\langle a,b\rangle$。由定理 9.11 与命题 9.8(2)，$X$ 的 $d$ 叶连通覆叠同构类与 $F_2$ 中指标为 $d$ 的子群共轭类一一对应。等价地，在 $H\backslash F_2$ 上令 $\rho(g)(Hx)=Hxg^{-1}$，得到传递同态 $\rho:F_2\to S_d$（由 $(\sigma_a,\sigma_b)\in S_d^2$ 决定），子群共轭类对应传递置换对在 $S_d$ 同时共轭下的轨道。

**情形 $d=2$**：任意指标 $2$ 子群均正规，故 $H=\operatorname{ker}(\phi:F_2\twoheadrightarrow{\mathbb{Z}}/2)$。满同态 $\phi:F_2\to{\mathbb{Z}}/2$ 由非零对 $(\phi(a),\phi(b))\in({\mathbb{Z}}/2)^2\setminus\{(0,0)\}$ 唯一确定，共 $2^2-1=3$ 个，且 $\operatorname{Aut}({\mathbb{Z}}/2)=1$。因此 $S^1\vee S^1$ 恰有 $3$ 个 $2$ 叶连通覆叠（全部正规），覆叠变换群均为 ${\mathbb{Z}}/2$。

**情形 $d=3$**：先求带基点指标 $3$ 子群总数 $N_3$。传递同态 $F_2\to S_3$ 对应于将 $0$ 固定为基点纤维元 $H\cdot 1$ 后其余 $2$ 个纤维元有 $2!=2$ 种标号。在 $|S_3|^2=36$ 对 $(\sigma_a,\sigma_b)$ 中，非传递对分为两类：

- 轨道分解为 $1+1+1$：仅 $(\mathrm{id},\mathrm{id})$，共 $1$ 对；
- 轨道分解为 $2+1$：先选固定点（$3$ 种），其余两点上取 $S_2^2$ 中非 $(\mathrm{id},\mathrm{id})$ 的对（$4-1=3$ 种），共 $3\times 3=9$ 对。

故传递同态共有 $36-1-9=26$ 个，除以 $(3-1)!=2$ 得带基点指标 $3$ 子群数 $N_3=13$。

其中正规子群 $H\trianglelefteq F_2$ 满足 $F_2/H\cong{\mathbb{Z}}/3$。满同态 $F_2\twoheadrightarrow{\mathbb{Z}}/3$ 有 $3^2-1=8$ 个，而 $|\operatorname{Aut}({\mathbb{Z}}/3)|=2$，故恰有 $8/2=4$ 个正规指标 $3$ 子群，每个自成 $1$ 个共轭类，对应 $4$ 个正规 $3$ 叶覆叠，其覆叠变换群均为 ${\mathbb{Z}}/3$。

其余 $13-4=9$ 个非正规指标 $3$ 子群满足 $H\le N(H)<F_2$；因指标 $3$ 为素数，必有 $N(H)=H$。于是每个非正规子群恰有 $[F_2:N(H)]=3$ 个不同共轭，共形成 $9/3=3$ 个共轭类，对应 $3$ 个非正规 $3$ 叶覆叠，由定理 9.11(2) 其覆叠变换群 $N(H)/H$ 均平凡。综上，$3$ 叶连通覆叠共 $4+3=7$ 个同构类（$4$ 个正规、$3$ 个非正规）。

**9.4.** (a) $X_m=S^1\cup_{\varphi_m} D^2$ 是向 $S^1$ 沿 $\varphi_m(z)=z^m$ 附着单个 $2$-胞腔所得空间。因 $\pi_1(S^1,1)=\langle a\rangle\cong{\mathbb{Z}}$ 且 $[\varphi_m]=a^m$，由命题 9.15 直接得

$$
\pi_1(X_m)\cong\langle a\mid a^m=1\rangle\cong{\mathbb{Z}}/m.
$$

(b) 设 $M_1,M_2$ 为两条闭 Möbius 带，沿各自边界圆周 $\partial M_1\cong S^1\cong \partial M_2$ 粘合得空间 $K=M_1\cup_{S^1} M_2$。取稍大的开领邻域 $U\supset M_1$、$V\supset M_2$，使 $U$ 形变收缩至 $M_1$ 的中心圆周 $C_1\cong S^1$，$V$ 形变收缩至 $M_2$ 的中心圆周 $C_2\cong S^1$，且 $U\cap V\cong S^1\times(-1,1)$ 形变收缩至粘合圆周 $S^1$。

记 $\pi_1(U)=\langle a\rangle\cong{\mathbb{Z}}$、$\pi_1(V)=\langle b\rangle\cong{\mathbb{Z}}$ 及 $\pi_1(U\cap V)=\langle c\rangle\cong{\mathbb{Z}}$。由于 Möbius 带的边界圆周沿中心圆周缠绕两圈，包含诱导同态满足 $i_{1*}(c)=a^2$ 与 $i_{2*}(c)=b^2$。由定理 9.13 得

$$
\pi_1(K)\cong \langle a\rangle *_{\langle c\rangle}\langle b\rangle
  \cong \langle a,b\mid a^2=b^2\rangle.
$$

最后证 $\langle a,b\mid a^2=b^2\rangle\cong\langle u,v\mid uvu^{-1}v=1\rangle$：定义同态 $\Phi(a)=u$，$\Phi(b)=uv$，及逆方向同态 $\Psi(u)=a$，$\Psi(v)=a^{-1}b$。检验关系保持：由 $uvu^{-1}v=1$ 得 $uvu^{-1}=v^{-1}$，两边以 $u^{-1}(\cdot)u$ 共轭得 $v=u^{-1}v^{-1}u$，取逆得 $u^{-1}vu=v^{-1}$，即 $vu=uv^{-1}$。于是

$$
(uv)^2=u(vu)v=u(uv^{-1})v=u^2,\qquad
  \Phi(a^2b^{-2})=u^2(uv)^{-2}=1,
$$

且

$$
\Psi(uvu^{-1}v)=a(a^{-1}b)a^{-1}(a^{-1}b)=b a^{-2} b = b b^{-2} b = 1.
$$

又显然 $\Psi(\Phi(a))=a,\Psi(\Phi(b))=a(a^{-1}b)=b$ 与 $\Phi(\Psi(u))=u,\Phi(\Psi(v))=u^{-1}(uv)=v$，故 $\Phi,\Psi$ 互为群同构。

**9.5.** 取花束 $X=\bigvee_{i=1}^n S^1$，以楔点为基点 $x_0$，则 $\pi_1(X,x_0)\cong F_n$。花束是 $1$ 维 CW 复形，局部可缩（从而局部道路连通且半局部单连通）。由定理 9.10，对任意子群 $H\le F_n$ 存在道路连通覆叠空间 $p:(\tilde X,\tilde x_0)\to(X,x_0)$ 满足 $p_*\pi_1(\tilde X,\tilde x_0)=H$，且由命题 9.8(1) 有 $\pi_1(\tilde X,\tilde x_0)\cong H$。

拉回 $X$ 的 $0$-胞腔与 $1$-胞腔结构，可见 $\tilde X$ 是连通图（$1$ 维 CW 复形）：顶点集为 $p^{-1}(x_0)$，边集为开 $1$-胞腔的原像连通分支。按 Zorn 引理，考虑 $\tilde X$ 中所有不含圈的子树（按包含偏序）：任意链之并仍是无圈子图（任何圈紧致，必落在链中某个子树内，矛盾），故存在极大树 $T\subseteq \tilde X$。极大性保证 $T$ 含 $\tilde X$ 全部顶点（否则连通性允许接上一条连接 $T$ 与外部顶点的边而不生圈）。

虽然 $T$ 可能无限，但它仍可缩（任意紧子集落在有限子树内，对 $1$ 维树可在弱拓扑下逐层向根收缩），故对每条非树边 $e_\alpha\in E(\tilde X\setminus T)$ 取 $T\cup e_\alpha$ 的开邻域 $A_\alpha$ 使之形变收缩至 $T\cup e_\alpha\simeq S^1$，任意两重与三重交集形变收缩至单连通的 $T$。对任意无穷多开集族 $\{A_\alpha\}$ 应用定理 9.13，立即得出

$$
H\cong\pi_1(\tilde X,\tilde x_0)\cong *_{\alpha}\pi_1(A_\alpha)\cong *_{\alpha}{\mathbb{Z}},
$$

即为自由群，其自由基与 $\tilde X\setminus T$ 的非树边一一对应（Nielsen–Schreier 定理的树作用代数证法另见卷四第 2 章）。

若 $[F_n:H]=d<\infty$，由命题 9.8(2)，连通图 $\tilde X$ 有 $|V|=d$ 个顶点；每个顶点处恰有 $n$ 条入边与 $n$ 条出边，故总边数 $|E|=dn$。极大树 $T$ 含 $d$ 个顶点故有 $d-1$ 条边，从而非树边数为 $\operatorname{rank}(H)=|E|-(d-1)=dn-d+1=1+d(n-1)$。

特别取 $n=2$：对任意 $m\ge 2$，取 $d=m-1$，则指标 $d$ 子群（如满同态 $F_2\twoheadrightarrow{\mathbb{Z}}/d$ 之核）满足 $\operatorname{rank}(H)=1+(m-1)(2-1)=m$，即 $H\cong F_m$。为得 $F_\infty$，取 $\tilde X$ 为沿水平直线 ${\mathbb{R}}$ 排列的整数顶点 $\{k\in{\mathbb{Z}}\}$，水平有向边 $k\to k+1$ 标记为 $a$，每个顶点 $k$ 处附着一条标记为 $b$ 的自环。显然每点恰有 $a,b$ 入出边各一，构成 $S^1\vee S^1$ 的无限叶连通覆叠；极大树 $T$ 为整条水平轴 ${\mathbb{R}}$，剩余非树边为可数无穷条 $b$-自环（对应基元 $\{a^k b a^{-k}:k\in{\mathbb{Z}}\}$），故 $p_*\pi_1(\tilde X)\cong F_\infty$。

**9.6.** 利用 `itertools.permutations` 枚举 $S_d\times S_d$，从顶点 $0$ 沿正向边遍历（有限置换的逆是其正整数次幂），筛出传递置换对 $(\sigma_a,\sigma_b)$，同时数出非树边以验证秩公式；通过遍历 $g\in S_d$ 取字典序最小共轭对 $(g\sigma_a g^{-1},g\sigma_b g^{-1})$ 归并无基点同构类，并用唯一提升法统计覆叠变换群阶数。完整自包含 Python 代码如下：

```python
from itertools import permutations
from math import factorial

def cover_rank(sa, sb, d):
    seen, stack, rank = {0}, [0], 0
    while stack:
        u = stack.pop()
        for v in (sa[u], sb[u]):
            if v in seen:
                rank += 1
            else:
                seen.add(v)
                stack.append(v)
    return rank if len(seen) == d else None

def deck_order(sa, sb, d):
    cnt = 0
    for t in range(d):
        phi, stack, ok = {0: t}, [0], True
        while stack and ok:
            u = stack.pop()
            for p in (sa, sb):
                v, iv = p[u], p[phi[u]]
                if v in phi:
                    if phi[v] != iv:
                        ok = False
                else:
                    phi[v] = iv
                    stack.append(v)
        if ok and len(set(phi.values())) == d:
            cnt += 1
    return cnt

def canon(sa, sb, d, perms):
    best = None
    for g in perms:
        inv = [0] * d
        for i, gi in enumerate(g):
            inv[gi] = i
        ca = tuple(g[sa[inv[i]]] for i in range(d))
        cb = tuple(g[sb[inv[i]]] for i in range(d))
        pair = (ca, cb)
        if best is None or pair < best:
            best = pair
    return best

for d in (2, 3, 4):
    perms = list(permutations(range(d)))
    classes = {}
    hom_cnt = 0
    for sa in perms:
        for sb in perms:
            rank = cover_rank(sa, sb, d)
            if rank is None:
                continue
            assert rank == 1 + d
            hom_cnt += 1
            rep = canon(sa, sb, d, perms)
            if rep not in classes:
                classes[rep] = deck_order(sa, sb, d)
    n_sub = hom_cnt // factorial(d - 1)
    n_tot = len(classes)
    n_norm = sum(1 for v in classes.values() if v == d)
    print(f'd={d}: subgroups={n_sub}, unbased={n_tot}, '
          f'normal={n_norm}, non-normal={n_tot-n_norm}, '
          f'Schreier={1+d}')
```

实际运行输出：
{

```text
d=2: subgroups=3, unbased=3, normal=3, non-normal=0, Schreier=3
d=3: subgroups=13, unbased=7, normal=4, non-normal=3, Schreier=4
d=4: subgroups=71, unbased=26, normal=7, non-normal=19, Schreier=5
```

}
**结果解读**：数值结果对 $d=2,3$ 与习题 9.3 的手算完全一致；对 $d=4$，带基点子群总数 $N_4=71$ 吻合 Hall 递推式 $N_4=4\cdot 4!-(1!N_3+2!N_2+3!N_1)=96-(13+6+6)=71$，且 $7$ 个正规覆叠恰好来自商群 ${\mathbb{Z}}/4$（$(4^2-2^2)/2=6$ 个）与 Klein 四元群 ${\mathbb{Z}}/2\times{\mathbb{Z}}/2$（$|\mathrm{GL}_2(\mathbb{F}_2)|/6=1$ 个）之和；所有 $d$ 叶覆叠的基本群秩均为 $1+d$。

## 第 10 章\quad同调、上同调环与 Poincaré 对偶

**10.1.** (1) **$S^2\times S^3$**：赋予乘积 CW 结构，它恰有 $1$ 个 $0$-胞腔、$1$ 个 $2$-胞腔、$1$ 个 $3$-胞腔与 $1$ 个 $5$-胞腔（$1,4$ 维无胞腔）。在胞腔链复形中，仅 $d_3:C_3^{\mathrm{CW}}\to C_2^{\mathrm{CW}}$ 可能非零；由于 $3$-胞腔 $e^0\times e^3$ 的贴附映射将边界 $\partial D^3$ 映入 $0$-胞腔 $e^0\times e^0$（不经过 $2$-胞腔），由胞腔边缘公式 (10.1) 知 $d_3=0$。因此全部 $d_k=0$，立得

$$
H_i(S^2\times S^3;{\mathbb{Z}})\cong
  \begin{cases}
    {\mathbb{Z}}, & i=0,2,3,5,\\
    0, & \text{其他}.
  \end{cases}
$$

因各同调群均自由，定理 10.7 中 $\operatorname{Ext}^1_{\mathbb{Z}}(H_{i-1},{\mathbb{Z}})=0$，故 $H^i(S^2\times S^3;{\mathbb{Z}})\cong\operatorname{Hom}_{\mathbb{Z}}(H_i,{\mathbb{Z}})\cong H_i(S^2\times S^3;{\mathbb{Z}})$（在 $i=0,2,3,5$ 为 ${\mathbb{Z}}$，其余为 $0$）。

(2) **闭不可定向曲面 $N_k$（$k\ge 1$）**：采用正 $2k$ 边形粘合字 $c_1^2c_2^2\cdots c_k^2$ 对应的 CW 结构（$1$ 个 $0$-胞腔、$k$ 个 $1$-胞腔、$1$ 个 $2$-胞腔）。胞腔链复形为

$$
0\to{\mathbb{Z}}\xrightarrow{\;d_2\;}{\mathbb{Z}}^k\xrightarrow{\;d_1=0\;}{\mathbb{Z}}\to 0.
$$

每个 $1$-胞腔 $c_j$ 在边界字中以净指数 $+2$ 出现，故由公式 (10.1) 有 $d_2(1)=(2,2,\dots,2)$。显然 $d_2$ 单射，故 $H_2(N_k;{\mathbb{Z}})=0$。更换 ${\mathbb{Z}}^k$ 的基，将最后一个基元改为 $v=(1,1,\dots,1)$（其余为标准基 $e_1,\dots,e_{k-1}$），则 $d_2(1)=2v$，于是 $H_1(N_k;{\mathbb{Z}})\cong{\mathbb{Z}}^k/{\mathbb{Z}}(2v)\cong{\mathbb{Z}}^{k-1}\oplus{\mathbb{Z}}/2$，且 $H_0(N_k;{\mathbb{Z}})\cong{\mathbb{Z}}$。

再由定理 10.7（$\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}},{\mathbb{Z}})=0$，$\operatorname{Ext}^1_{\mathbb{Z}}({\mathbb{Z}}/2,{\mathbb{Z}})\cong{\mathbb{Z}}/2$）：

$$
\begin{aligned}
H^0(N_k;{\mathbb{Z}}) &\cong \operatorname{Hom}({\mathbb{Z}},{\mathbb{Z}})\cong{\mathbb{Z}},\\
  H^1(N_k;{\mathbb{Z}}) &\cong \operatorname{Hom}({\mathbb{Z}}^{k-1}\oplus{\mathbb{Z}}/2,{\mathbb{Z}})\oplus\operatorname{Ext}^1({\mathbb{Z}},{\mathbb{Z}})\cong{\mathbb{Z}}^{k-1},\\
  H^2(N_k;{\mathbb{Z}}) &\cong \operatorname{Hom}(0,{\mathbb{Z}})\oplus\operatorname{Ext}^1({\mathbb{Z}}^{k-1}\oplus{\mathbb{Z}}/2,{\mathbb{Z}})\cong{\mathbb{Z}}/2,
\end{aligned}
$$

其余维数均为 $0$。

**10.2.** (a) 由推论 10.15，$H^*({\mathbb{CP}}^{2m};{\mathbb{Z}})\cong{\mathbb{Z}}[\alpha]/(\alpha^{2m+1})$（$|\alpha|=2$）。设 $f:{\mathbb{CP}}^{2m}\to{\mathbb{CP}}^{2m}$ 连续，则诱导环同态 $f^*$ 在 $H^2({\mathbb{CP}}^{2m};{\mathbb{Z}})={\mathbb{Z}}\alpha$ 上为 $f^*(\alpha)=d\alpha$（$d\in{\mathbb{Z}}$）。由环同态性质，对一切 $0\le k\le 2m$ 有 $f^*(\alpha^k)=d^k\alpha^k$。在 ${\mathbb{Q}}$ 系数下 $H_{2k}({\mathbb{CP}}^{2m};{\mathbb{Q}})\cong H^{2k}({\mathbb{CP}}^{2m};{\mathbb{Q}})^*$，矩阵转置不改迹，且奇维数同调为零，故 Lefschetz 数为

$$
L(f)=\sum_{k=0}^{2m}(-1)^{2k}\operatorname{tr}\bigl(f_*|_{H_{2k}({\mathbb{CP}}^{2m};{\mathbb{Q}})}\bigr)
  =1+d+d^2+\cdots+d^{2m}.
$$

考察整数 $d$：若 $d=1$，则 $L(f)=2m+1\ge 1$；若 $d\ne 1$，则

$$
L(f)=\frac{d^{2m+1}-1}{d-1}>0
$$

（因 $d>1$ 时分子分母均正；$d\le 0$ 时分子 $\le -1$ 而分母 $\le -1$，商仍严格为正）。故对一切连续映射 $f$ 恒有 $L(f)\ne 0$，由定理 10.6 知 $f$ 必有不动点。

对奇数复维 ${\mathbb{CP}}^{2m+1}$，在齐次坐标上定义连续映射

$$
g\bigl([z_0:z_1:\cdots:z_{2m}:z_{2m+1}]\bigr)
  =\bigl[-\bar z_1:\bar z_0:\cdots:-\bar z_{2m+1}:\bar z_{2m}\bigr].
$$

若某点 $z$ 为不动点，则存在 $\lambda\in{\mathbb{C}}\setminus\{0\}$ 使对每个 $j=0,\dots,m$ 均有 $-\bar z_{2j+1}=\lambda z_{2j}$ 且 $\bar z_{2j}=\lambda z_{2j+1}$。取共轭代入得 $z_{2j}=\bar\lambda\bar z_{2j+1}=-|\lambda|^2 z_{2j}$，由于 $1+|\lambda|^2>0$ 迫使 $z_{2j}=0$ 进而 $z_{2j+1}=0$，与齐次坐标不全为零矛盾。故 $g$ 无不动点。

(b) 反设 $S^{2m}$ 存在处处非零连续切向量场 $v(x)$（$v(x)\perp x$）。归一化令 $|v(x)|=1$，定义连续同伦 $F(x,t)=(\cos\pi t)x+(\sin\pi t)v(x)\in S^{2m}$（$t\in[0,1]$），连接 $\mathrm{id}_{S^{2m}}$ 与对径映射 $-\mathrm{id}$。一方面，对径映射无不动点，故由定理 10.6 必有 $L(-\mathrm{id})=0$；另一方面，由同伦不变性 $L(-\mathrm{id})=L(\mathrm{id}_{S^{2m}})=\chi(S^{2m})=1+(-1)^{2m}=2\ne 0$，矛盾。

**10.3.** (a) 由推论 10.15，$H^*({\mathbb{CP}}^2;{\mathbb{Z}})\cong{\mathbb{Z}}[\alpha]/(\alpha^3)$（$|\alpha|=2$），其中 $\alpha$ 生成 $H^2({\mathbb{CP}}^2;{\mathbb{Z}})\cong{\mathbb{Z}}$，$\alpha^2$ 生成 $H^4({\mathbb{CP}}^2;{\mathbb{Z}})\cong{\mathbb{Z}}$。设 $f:{\mathbb{CP}}^2\to{\mathbb{CP}}^2$ 为任意连续映射，记 $f^*(\alpha)=d\alpha$（$d\in{\mathbb{Z}}$）。因 $f^*$ 是环同态（定理 10.9），有

$$
f^*(\alpha^2)=f^*(\alpha)\smile f^*(\alpha)=(d\alpha)\smile(d\alpha)=d^2\alpha^2.
$$

于是 $f_*([{\mathbb{CP}}^2])=d^2[{\mathbb{CP}}^2]$，映射度 $\deg(f)=d^2\ge 0$ 恒为非负完全平方数，不可能等于 $-1$。因而 ${\mathbb{CP}}^2$ 不存在任何定向反转的同伦等价（更不存在定向反转自同胚）。

(b) 设 $m>n\ge 1$，$f:{\mathbb{RP}}^m\to{\mathbb{RP}}^n$ 为连续映射。由推论 10.15，有 $H^*({\mathbb{RP}}^m;{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2[x]/(x^{m+1})$ 与 $H^*({\mathbb{RP}}^n;{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2[y]/(y^{n+1})$（$|x|=|y|=1$）。因 $f^*:H^1({\mathbb{RP}}^n;{\mathbb{Z}}/2)\to H^1({\mathbb{RP}}^m;{\mathbb{Z}}/2)$ 必映 $y$ 至 $cx$（$c\in{\mathbb{Z}}/2$），在 $n+1$ 维处利用 $y^{n+1}=0$ 及环同态性质得

$$
0=f^*(y^{n+1})=\bigl(f^*(y)\bigr)^{n+1}=c^{n+1}x^{n+1}.
$$

因为 $m\ge n+1$，元 $x^{n+1}\in H^{n+1}({\mathbb{RP}}^m;{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2$ 非零，故必有 $c^{n+1}=0\in{\mathbb{Z}}/2$，从而 $c=0$。由此对一切 $k\ge 1$，有 $f^*(y^k)=(cx)^k=0$，即 $f^*$ 在所有正维 ${\mathbb{Z}}/2$-上同调上均为零同态。

**10.4.** (a) 因 $M$ 为闭连通可定向 $4$-流形，$H_0(M;{\mathbb{Z}})\cong H_4(M;{\mathbb{Z}})\cong{\mathbb{Z}}$，且由定理 10.14 与定理 10.7（所有同调群有限生成，记 $H_k=F_k\oplus T_k$，则 $H^k\cong F_k\oplus T_{k-1}$ 且 $H^k\cong H_{4-k}$）：

- $H_0(M;{\mathbb{Z}})\cong{\mathbb{Z}}$，$H^0(M;{\mathbb{Z}})\cong{\mathbb{Z}}$；
- $H_4(M;{\mathbb{Z}})\cong{\mathbb{Z}}$，$H^4(M;{\mathbb{Z}})\cong{\mathbb{Z}}$（$T_3=0$，故 $H_3$ 无挠）；
- $H_1(M;{\mathbb{Z}})\cong{\mathbb{Z}}^r\oplus T$（已知），故 $H^1(M;{\mathbb{Z}})\cong\operatorname{Hom}({\mathbb{Z}}^r\oplus T,{\mathbb{Z}})\cong{\mathbb{Z}}^r$；
- 由 $H_3(M;{\mathbb{Z}})\cong H^1(M;{\mathbb{Z}})$ 得 $H_3(M;{\mathbb{Z}})\cong{\mathbb{Z}}^r$；
- 由 $H^3(M;{\mathbb{Z}})\cong H_1(M;{\mathbb{Z}})$ 得 $H^3(M;{\mathbb{Z}})\cong{\mathbb{Z}}^r\oplus T$；
- 由 $H^3\cong F_3\oplus T_2$ 得 $T_2\cong T$，故 $H_2(M;{\mathbb{Z}})\cong{\mathbb{Z}}^{b_2}\oplus T$，且 $H^2(M;{\mathbb{Z}})\cong H_2(M;{\mathbb{Z}})\cong{\mathbb{Z}}^{b_2}\oplus T$（与 $F_2\oplus T_1={\mathbb{Z}}^{b_2}\oplus T$ 自洽）。

(b) 设 $\dim M=4k+2$。考察 ${\mathbb{Q}}$-双线性配对

$$
\omega:H^{2k+1}(M;{\mathbb{Q}})\times H^{2k+1}(M;{\mathbb{Q}})\longrightarrow {\mathbb{Q}},\qquad
  \omega(\alpha,\beta)=\langle\alpha\smile\beta,[M]\rangle.
$$

因 $2k+1$ 为奇数，由定理 10.9 的分级交换性有

$$
\omega(\beta,\alpha)=\langle\beta\smile\alpha,[M]\rangle
  =(-1)^{(2k+1)^2}\langle\alpha\smile\beta,[M]\rangle=-\omega(\alpha,\beta),
$$

即 $\omega$ 反对称。再证非退化：若 $\alpha\in H^{2k+1}(M;{\mathbb{Q}})$ 满足对一切 $\beta$ 均有 $\omega(\alpha,\beta)=0$，则由求值伴随律 $\langle\beta,\alpha\frown[M]\rangle=\langle\beta\smile\alpha,[M]\rangle=0$ 对一切 $\beta\in H^{2k+1}(M;{\mathbb{Q}})\cong H_{2k+1}(M;{\mathbb{Q}})^*$ 成立，故 $\alpha\frown[M]=0$。由定理 10.14，$D_M$ 为同构，必有 $\alpha=0$。

线性代数中，有限维实/有理向量空间上存在非退化反对称双线性形式（可逆斜对称矩阵 $A^T=-A$ 满足 $\det(A)=(-1)^{\dim V}\det(A)\ne 0$）迫使维数为偶数，故 $b_{2k+1}(M)=\dim_{\mathbb{Q}} H^{2k+1}(M;{\mathbb{Q}})$ 必为偶数。由 Poincaré 对偶 $b_i(M)=b_{4k+2-i}(M)$，Euler 示性数为

$$
\chi(M)=2\sum_{i=0}^{2k}(-1)^i b_i(M)-b_{2k+1}(M),
$$

两项均为偶数，故 $\chi(M)$ 必为偶数。

**10.5.** 考察空间对 $(E,E_0)$ 的整系数上同调长正合列：

$$
\cdots\to H^k(E,E_0)\xrightarrow{\;j^*\;} H^k(E)\xrightarrow{\;i^*\;} H^k(E_0)\xrightarrow{\;\delta\;} H^{k+1}(E,E_0)\to\cdots.
$$

做三项标准等同：(1) 因 $\pi:E\to M$ 是同伦等价（逆为零截面 $s_0$），$\pi^*:H^k(M)\xrightarrow{\sim} H^k(E)$ 为同构；(2) 因 $S(E)\hookrightarrow E_0$ 为形变收缩，限制 $H^k(E_0)\xrightarrow{\sim} H^k(S(E))$ 为同构，在此等同下 $i^*\circ\pi^*$ 正是球面丛投影诱导映射 $(\pi|_{S(E)})^*:H^k(M)\to H^k(S(E))$；(3) 由定理 10.19，Thom 同构 $\Phi:H^{k-r}(M)\xrightarrow{\sim} H^k(E,E_0)$ 由 $\alpha\mapsto\pi^*(\alpha)\smile u_E$ 给出。

只需计算复合 $s_0^*\circ j^*\circ\Phi:H^{k-r}(M)\to H^k(M)$。利用杯积自然性与 $s_0^*\circ\pi^*=\mathrm{id}$，得

$$
\begin{aligned}
s_0^*\bigl(j^*(\Phi(\alpha))\bigr)
  &= s_0^*\bigl(j^*(\pi^*(\alpha)\smile u_E)\bigr)
  = s_0^*\bigl(\pi^*(\alpha)\smile j^*(u_E)\bigr)\\
  &= (s_0^*\pi^*\alpha)\smile s_0^*j^*(u_E)
  = \alpha\smile e(E).
\end{aligned}
$$

将上述三项同构代入 $(E,E_0)$ 长正合列，即得 Gysin 长正合列：

$$
\cdots\to H^{k-r}(M)\xrightarrow{\;\smile e(E)\;} H^k(M)\xrightarrow{\;\pi^*\;} H^k(S(E))\to H^{k-r+1}(M)\to\cdots.
$$

现取 $M={\mathbb{CP}}^n$，$E=\gamma^1_n=\{(L,v)\in{\mathbb{CP}}^n\times{\mathbb{C}}^{n+1}:v\in L\}$ 为重言复线丛（实秩 $r=2$，复结构赋予自然 ${\mathbb{Z}}$-定向）。赋 ${\mathbb{C}}^{n+1}$ 标准 Hermite 度量后，单位球面丛 $S(\gamma^1_n)$ 由单位向量 $v\in S^{2n+1}$ 唯一确定（$L={\mathbb{C}} v$），即 $S(\gamma^1_n)=S^{2n+1}$。因 $H^k(S^{2n+1};{\mathbb{Z}})$ 仅在 $k=0$ 与 $k=2n+1$ 为 ${\mathbb{Z}}$、其余皆为零，Gysin 长正合列在 $1\le k\le 2n$ 处给出：

- 当 $k=1$ 时，$0=H^{-1}({\mathbb{CP}}^n)\to H^1({\mathbb{CP}}^n)\to H^1(S^{2n+1})=0$，故 $H^1({\mathbb{CP}}^n)=0$；
- 当 $2\le k\le 2n$ 时，两端 $H^{k-1}(S^{2n+1})=H^k(S^{2n+1})=0$，故乘法映射
  
$$
\smile e(\gamma^1_n): H^{k-2}({\mathbb{CP}}^n;{\mathbb{Z}})\xrightarrow{\;\sim\;} H^k({\mathbb{CP}}^n;{\mathbb{Z}})
$$

  是同构。

令 $\alpha=e(\gamma^1_n)\in H^2({\mathbb{CP}}^n;{\mathbb{Z}})$。由 $H^0({\mathbb{CP}}^n)={\mathbb{Z}}\cdot 1$ 与 $H^1({\mathbb{CP}}^n)=0$ 沿上述同构每步加 $2$ 递推：所有奇维 $H^{2j+1}({\mathbb{CP}}^n)=0$，所有偶维 $H^{2j}({\mathbb{CP}}^n)={\mathbb{Z}}\cdot\alpha^j$（$0\le j\le n$），且对 $k>2n$ 有 $H^k({\mathbb{CP}}^n)=0$（${\mathbb{CP}}^n$ 是 $2n$ 维 CW 复形，故 $\alpha^{n+1}=0$）。因此 $H^*({\mathbb{CP}}^n;{\mathbb{Z}})\cong{\mathbb{Z}}[\alpha]/(\alpha^{n+1})$。

**10.6.** 利用 $\mathbb{F}_2$ 行化简求零空间与秩，先在 $6$ 顶点单纯 ${\mathbb{RP}}^2$ 上提取非上边缘 $1$-上循环 $\alpha$ 并验证 $\langle\alpha\smile\alpha,[{\mathbb{RP}}^2]_2\rangle\equiv 1\pmod 2$，再构造 $3\times 3$ 周期反折网格三角化的 Klein 瓶（右边界 $i=3$ 按 $j\mapsto (3-j)\bmod 3$ 反向粘回 $i=0$）并检验全部边恰属两个三角形且 $\partial_1\partial_2=0$。完整自包含 Python 代码如下：

```python
import numpy as np

def rref_f2(M):
    A = (M.copy() % 2).astype(int)
    rows, cols = A.shape
    pivs, r = [], 0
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
        pivs.append(c)
        r += 1
    return A, pivs

def nullspace_f2(M):
    A, pivs = rref_f2(M)
    cols = M.shape[1]
    free = [c for c in range(cols) if c not in pivs]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=int)
        v[f] = 1
        for r, p in enumerate(pivs):
            v[p] = A[r, f]
        basis.append(v)
    return basis

def build(n_verts, tris):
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

# 1. RP2 上求非恰当 1-上循环并验证模 2 杯积非零
tris_RP2 = [
    (0,1,2), (0,2,3), (0,3,4), (0,4,5), (0,5,1),
    (1,2,4), (2,3,5), (3,4,1), (4,5,2), (5,1,3),
]
edges, eidx, faces, d1, d2 = build(6, tris_RP2)
cocycles = nullspace_f2(d2.T)
r_cob = len(rref_f2(d1.T)[1])
alpha = None
for v in cocycles:
    if len(rref_f2(np.column_stack([d1.T, v]))[1]) > r_cob:
        alpha = v
        break
assert alpha is not None and np.all((d2.T @ alpha) % 2 == 0)
cup_sq = sum(alpha[eidx[(v0, v1)]] * alpha[eidx[(v1, v2)]]
             for v0, v1, v2 in faces) % 2
print('RP2: dim Z1(F2)=', len(cocycles), 'dim B1(F2)=', r_cob)
print('RP2: <alpha cup alpha, [RP2]_2> mod 2 =', int(cup_sq))

# 2. Klein 瓶的 3x3 网格三角化与实数及模 2 Betti 数
def vid_k(i, j):
    if i == 3:
        i, j = 0, (3 - j) % 3
    return 3 * i + (j % 3)

tris_K = []
for i in range(3):
    for j in range(3):
        a, b = vid_k(i, j), vid_k(i + 1, j)
        c, d = vid_k(i + 1, j + 1), vid_k(i, j + 1)
        tris_K.extend([(a, b, c), (a, c, d)])

eK, _, fK, d1K, d2K = build(9, tris_K)
assert np.all(d1K @ d2K == 0)
assert len(eK) == 27 and len(set(fK)) == 18
assert np.all(np.sum(np.abs(d2K), axis=1) == 2)
r1R = int(np.linalg.matrix_rank(d1K.astype(float)))
r2R = int(np.linalg.matrix_rank(d2K.astype(float)))
r12 = len(rref_f2(d1K)[1])
r22 = len(rref_f2(d2K)[1])
print('Klein: V=9, E=27, F=18')
print('Klein Betti(R) =', (9 - r1R, 27 - r1R - r2R, 18 - r2R))
print('Klein Betti(F2)=', (9 - r12, 27 - r12 - r22, 18 - r22))
```

实际运行输出：

```text
RP2: dim Z1(F2)= 6 dim B1(F2)= 5
RP2: <alpha cup alpha, [RP2]_2> mod 2 = 1
Klein: V=9, E=27, F=18
Klein Betti(R) = (1, 1, 0)
Klein Betti(F2)= (1, 2, 1)
```

**结果解读**：在 ${\mathbb{RP}}^2$ 上，$\dim Z^1(\mathbb{F}_2)=6,\dim B^1(\mathbb{F}_2)=5$ 给出 $H^1({\mathbb{RP}}^2;{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2$，其唯一非零类 $\alpha$ 的杯积平方在模 $2$ 基本类（全部 $10$ 个三角形之和）上求值为 $1$，直接数值印证 $H^*({\mathbb{RP}}^2;{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2[\alpha]/(\alpha^3)$。对 Klein 瓶 $N_2$，习题 10.1 给出 $H_*(K;{\mathbb{Z}})=({\mathbb{Z}},{\mathbb{Z}}\oplus{\mathbb{Z}}/2,0)$，故实系数 Betti 数为 $(1,1,0)$，而在 $\mathbb{F}_2$ 下 $H_1$ 挠部分经 UCT 在 $H_1$ 与 $H_2$ 各贡献一维，变成 $(1,2,1)$，且两侧均满足 $\chi=9-27+18=0$。

## 第 11 章\quad高阶同伦群、纤维化、谱序列与有理同伦论

**11.1.** (a) 商投影 $p:S^n\to{\mathbb{RP}}^n$ 是 $2$-叶覆叠映射，由定理 11.2(2) 直接得 $p_*:\pi_k(S^n)\xrightarrow{\sim}\pi_k({\mathbb{RP}}^n)$ 对一切 $k\ge 2$ 为群同构。对复射影空间，考虑 Hopf 型主 $S^1$-丛 $S^1\hookrightarrow S^{2n+1}\to{\mathbb{CP}}^n$，由定理 11.4 得同伦长正合列片段：

$$
\pi_k(S^1)\to\pi_k(S^{2n+1})\to\pi_k({\mathbb{CP}}^n)\to\pi_{k-1}(S^1).
$$

当 $k\ge 3$ 时，$\pi_k(S^1)=\pi_{k-1}(S^1)=0$，故 $\pi_k(S^{2n+1})\xrightarrow{\sim}\pi_k({\mathbb{CP}}^n)$ 为同构。当 $k=2$ 时，因 $n\ge 2$（实则对 $n\ge 1$ 皆成立，因 $2n+1\ge 3$），有 $\pi_2(S^{2n+1})=\pi_1(S^{2n+1})=0$，于是正合列化为

$$
0=\pi_2(S^{2n+1})\to\pi_2({\mathbb{CP}}^n)\xrightarrow{\;\partial\;}\pi_1(S^1)\to\pi_1(S^{2n+1})=0,
$$

从而 $\pi_2({\mathbb{CP}}^n)\cong\pi_1(S^1)\cong{\mathbb{Z}}$。

(b) 环面 $T^2={\mathbb{R}}^2/{\mathbb{Z}}^2$ 的万有覆叠为欧氏平面 ${\mathbb{R}}^2$（可缩空间）。由定理 11.2(2)，有 $\pi_2(T^2,y_0)\cong\pi_2({\mathbb{R}}^2,0)=0$。设 $f:S^2\to T^2$ 为任意连续映射，令 $y_0=f(s_0)$，则 $[f]\in\pi_2(T^2,y_0)=0$，故 $f$ 相对基点同伦于常值映射 $y_0$（亦可直接将 $f$ 提升为 $\tilde f:S^2\to{\mathbb{R}}^2$，在 ${\mathbb{R}}^2$ 中沿直线同伦缩至一点再投影回 $T^2$）。

**11.2.** 对四元数 Hopf 纤维化 $S^3\hookrightarrow S^7\xrightarrow{p} S^4$ 应用定理 11.4，得同伦长正合列：

$$
\cdots\to\pi_k(S^3)\to\pi_k(S^7)\xrightarrow{p_*}\pi_k(S^4)\xrightarrow{\partial}\pi_{k-1}(S^3)\to\pi_{k-1}(S^7)\to\cdots.
$$

(a) 当 $1\le k\le 6$ 时，$k<7$ 且 $k-1<7$，由胞腔逼近（或 Hurewicz 定理）知 $\pi_k(S^7)=\pi_{k-1}(S^7)=0$。长正合列退化为

$$
0=\pi_k(S^7)\to\pi_k(S^4)\xrightarrow{\;\partial\;}\pi_{k-1}(S^3)\to\pi_{k-1}(S^7)=0,
$$

故边界映射 $\partial:\pi_k(S^4)\xrightarrow{\sim}\pi_{k-1}(S^3)$ 对一切 $1\le k\le 6$ 均为同构（$k=1$ 时为双射）。特别地，$\pi_4(S^4)\cong\pi_3(S^3)\cong{\mathbb{Z}}$，且由例 11.5 及 $\pi_4(S^3)\cong{\mathbb{Z}}/2$ 得 $\pi_5(S^4)\cong\pi_4(S^3)\cong{\mathbb{Z}}/2$。

(b) 在 $k=7$ 处截取长正合列：

$$
\pi_7(S^3)\xrightarrow{\;i_*\;}\pi_7(S^7)\xrightarrow{\;p_*\;}\pi_7(S^4).
$$

由 Hurewicz 定理，$\pi_7(S^7)\cong H_7(S^7;{\mathbb{Z}})\cong{\mathbb{Z}}$ 为无挠无限循环群；而 $\pi_7(S^3)\cong{\mathbb{Z}}/2$ 是 $2$ 阶有限群。从有限群到无挠阿贝尔群 ${\mathbb{Z}}$ 的任意群同态必为零同态，故 $i_*=0$。由正合性得 $\operatorname{ker} p_*=\operatorname{im} i_*=0$，即 $p_*:{\mathbb{Z}}\cong\pi_7(S^7)\hookrightarrow\pi_7(S^4)$ 为单射。因此 $p_*(\pi_7(S^7))\cong{\mathbb{Z}}$ 是 $\pi_7(S^4)$ 的无限循环子群（由四元数 Hopf 映射 $[p]$ 生成）。

**11.3.** (a) 四元数 Hopf 纤维化 $S^3\hookrightarrow S^7\to S^4$ 的底空间 $S^4$ 单连通，满足推论 11.16(1) 条件（$k=3$）。写出整系数 Gysin 序列在 $n=4$ 处的片段：

$$
H^3(S^7;{\mathbb{Z}})\to H^0(S^4;{\mathbb{Z}})\xrightarrow{\;\smile e\;} H^4(S^4;{\mathbb{Z}})\to H^4(S^7;{\mathbb{Z}}).
$$

因 $H^3(S^7;{\mathbb{Z}})=H^4(S^7;{\mathbb{Z}})=0$，杯积映射 $-\smile e:{\mathbb{Z}}=H^0(S^4;{\mathbb{Z}})\to H^4(S^4;{\mathbb{Z}})\cong{\mathbb{Z}}$ 必为同构。它将单位元 $1\in H^0(S^4;{\mathbb{Z}})$ 映至 $e$，故 $e$ 必为 $H^4(S^4;{\mathbb{Z}})\cong{\mathbb{Z}}$ 的生成元 $\pm 1$。

(b) 对纤维化 $S^2\hookrightarrow E\to S^2$，底空间 $S^2$ 单连通且 $H^*(S^2;{\mathbb{Z}})$ 自由有限生成，由定理 11.13，

$$
E_2^{p,q}\cong H^p(S^2;{\mathbb{Z}})\otimes_{\mathbb{Z}} H^q(S^2;{\mathbb{Z}})
$$

仅在四个双次数格点 $(0,0),(2,0),(0,2),(2,2)$ 处为 ${\mathbb{Z}}$，其余全部为零。考察一切可能微分 $\mathrm{d}_r:E_r^{p,q}\to E_r^{p+r,q-r+1}$（$r\ge 2$）：

- $r=2$ 时，唯一可能落入非零格点的出发点需满足 $p+2\in\{0,2\}$ 且 $q-1\in\{0,2\}$，即 $(p,q)=(0,1)$ 或 $(0,3)$，但 $E_2^{0,1}=E_2^{0,3}=0$，故 $\mathrm{d}_2=0$；
- $r=3$ 时，微分双次数为 $(3,-2)$，使 $p+3\ge 3>2$，全部落出非零区域，故 $\mathrm{d}_3=0$；对所有 $r\ge 3$ 亦然。

因此谱序列在 $E_2$ 页完全坍塌：$E_2=E_\infty$。沿每条反斜对角线 $p+q=k$ 读出：
$k=0,4$ 各仅有一项 ${\mathbb{Z}}$；$k=1,3$ 全零；$k=2$ 的滤过短正合列为

$$
0\to E_\infty^{2,0}\to H^2(E;{\mathbb{Z}})\to E_\infty^{0,2}\to 0,
$$

即 $0\to{\mathbb{Z}}\to H^2(E;{\mathbb{Z}})\to{\mathbb{Z}}\to 0$。因右端 ${\mathbb{Z}}$ 为自由阿贝尔群，短正合列必分裂，故 $H^2(E;{\mathbb{Z}})\cong{\mathbb{Z}}\oplus{\mathbb{Z}}$。由此 $H^k(E;{\mathbb{Z}})\cong H^k(S^2\times S^2;{\mathbb{Z}})$ 对一切 $k$ 成立（注意乘法环结构仍可不同，例如 ${\mathbb{CP}}^2\#\overline{{\mathbb{CP}}^2}$ 是非平凡 $S^2$-丛，其相交型不同于 $S^2\times S^2$）。

**11.4.** 对纤维化 $S^3\hookrightarrow\mathrm{SU}(3)\to S^5$（$S^5$ 单连通，$H^*(S^3;{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}(x_3)$，$H^*(S^5;{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}(x_5)$），由定理 11.13，

$$
E_2^{p,q}\cong H^p(S^5;{\mathbb{Z}})\otimes_{\mathbb{Z}} H^q(S^3;{\mathbb{Z}})
$$

仅在四个格点 $(0,0),(0,3),(5,0),(5,3)$ 处为 ${\mathbb{Z}}$（生成元分别记作 $1,x_3,x_5,x_5\otimes x_3$），其余全零。检查全部微分 $\mathrm{d}_r$（$r\ge 2$）：要使两非零格点相连，必有 $(p+r,q-r+1)-(p,q)=(r,1-r)$ 等于两格点差 $(5,-3)$，但这要求 $r=5$ 同时 $1-r=-3$（即 $r=4$），矛盾。故所有 $\mathrm{d}_r=0$，谱序列在 $E_2$ 页坍塌：$E_\infty=E_2$。

因每条反斜对角线 $p+q=k$ 上至多有一个非零格点，滤过全平凡，立得 $H^k(\mathrm{SU}(3);{\mathbb{Z}})\cong{\mathbb{Z}}$（$k=0,3,5,8$），其余为零。选定提升类 $x_5=p^*(u_5)\in H^5(\mathrm{SU}(3);{\mathbb{Z}})$ 与 $x_3\in H^3(\mathrm{SU}(3);{\mathbb{Z}})$（在 $i^*$ 下映至 $H^3(S^3;{\mathbb{Z}})$ 生成元）。因 $x_3,x_5$ 均为奇次类且整上同调无 $2$-挠，分次交换性给出 $x_3^2=x_5^2=0$；又在 $E_\infty$ 页上乘积 $x_5\cdot x_3$ 生成 $E_\infty^{5,3}\cong H^8(\mathrm{SU}(3);{\mathbb{Z}})\cong{\mathbb{Z}}$，故上同调环精确为外代数

$$
H^*(\mathrm{SU}(3);{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}(x_3,x_5).
$$

在 ${\mathbb{Q}}$ 系数下，$H^*(\mathrm{SU}(3);{\mathbb{Q}})\cong\Lambda_{\mathbb{Q}}(x_3,x_5)$ 本身即为自由分次交换代数。取闭形式 $\omega_3\in A_{\mathrm{PL}}^3(\mathrm{SU}(3))$、$\omega_5\in A_{\mathrm{PL}}^5(\mathrm{SU}(3))$ 分别代表 $x_3,x_5$，令 $\varphi:(\Lambda(x_3,x_5),0)\to A_{\mathrm{PL}}(\mathrm{SU}(3))$ 满足 $\varphi(x_3)=\omega_3,\varphi(x_5)=\omega_5$，则 $\varphi^*$ 在各维上同调同构，且零微分满足极小性条件 (11.9)。因此 $(\Lambda(x_3,x_5),0)$ 是 $\mathrm{SU}(3)$ 的 Sullivan 极小模型。由式 (11.10) 立刻读出：

$$
\pi_i(\mathrm{SU}(3))\otimes_{\mathbb{Z}}{\mathbb{Q}}\cong
  \begin{cases}
    {\mathbb{Q}}, & i=3\;\text{或}\; i=5,\\
    0, & \text{其他}.
  \end{cases}
$$

**11.5.** 空间 $X=S^2\vee S^2$ 单连通，其有理上同调环为 $H^0(X;{\mathbb{Q}})={\mathbb{Q}}$，$H^2(X;{\mathbb{Q}})={\mathbb{Q}}\alpha\oplus{\mathbb{Q}}\beta$，且一切正维杯积为零（$\alpha^2=\alpha\beta=\beta^2=0$），$H^k(X;{\mathbb{Q}})=0$（$k\ge 3$）。按次数递增构造极小模型 $\varphi:(\Lambda V,\mathrm{d})\xrightarrow{\sim} A_{\mathrm{PL}}(X)$：

1. **$2$ 次**：取 $V^2=\langle a,b\rangle$（$|a|=|b|=2$），置 $\mathrm{d} a=\mathrm{d} b=0$，令 $\varphi(a),\varphi(b)$ 代表 $\alpha,\beta$。则 $\dim_{\mathbb{Q}} V^2=2$，模型在 $\le 3$ 次上同调已同构。
2. **$3$ 次**：考察 $\Lambda(V^2)$ 的 $4$ 次齐次部分 $\operatorname{Sym}^2(V^2)=\langle a^2,ab,b^2\rangle$（维数 $3$）。这三项皆为闭元，而 $H^4(X;{\mathbb{Q}})=0$，故须全部消去为上边缘。引入 $V^3=\langle x,y,z\rangle$（$|x|=|y|=|z|=3$），定义
  
$$
\mathrm{d} x=a^2,\qquad \mathrm{d} y=ab,\qquad \mathrm{d} z=b^2.
$$

  因 $\varphi(a)^2,\varphi(a)\varphi(b),\varphi(b)^2$ 在 $A_{\mathrm{PL}}^4(X)$ 中皆为上边缘，可相应延拓 $\varphi$ 至 $V^3$。此时 $H^3=H^4=0$，且 $\mathrm{d} V^3\subseteq\Lambda^2 V$ 满足极小性，得 $\dim_{\mathbb{Q}} V^3=3$。
3. **$4$ 次**：考察 $\Lambda(V^2\oplus V^3)$ 的 $5$ 次部分 $V^2\otimes V^3$（维数 $2\times 3=6$，基为 $ax,ay,az,bx,by,bz$），微分 $\mathrm{d}$ 将其映至 $6$ 次空间中由 $a,b$ 生成的子空间 $\operatorname{Sym}^3(V^2)=\langle a^3,a^2b,ab^2,b^3\rangle$（维数 $4$）：
  
$$
\begin{aligned}
\mathrm{d}(ax)&=a^3, & \mathrm{d}(ay)&=a^2b, & \mathrm{d}(az)&=ab^2,\\
    \mathrm{d}(bx)&=a^2b, & \mathrm{d}(by)&=ab^2, & \mathrm{d}(bz)&=b^3.
\end{aligned}
$$

  像空间张成全部 $\operatorname{Sym}^3(V^2)$（秩 $4$），故 $5$ 次闭元空间 $\operatorname{ker}\mathrm{d}_5$ 维数为 $6-4=2$，显式基为
  
$$
\zeta_1=ay-bx,\qquad \zeta_2=az-by.
$$

  又因 $4$ 次空间 $\operatorname{Sym}^2(V^2)$ 上微分全为零，不存在 $5$ 次上边缘，故 $[\zeta_1],[\zeta_2]$ 构成 $H^5(\Lambda(V^{\le 3}))\cong{\mathbb{Q}}^2$ 的基。由于 $H^5(X;{\mathbb{Q}})=0$，须引入 $V^4=\langle w_1,w_2\rangle$（$|w_1|=|w_2|=4$）并定义
  
$$
\mathrm{d} w_1=ay-bx,\qquad \mathrm{d} w_2=az-by,
$$

  且按 $\varphi(\zeta_1),\varphi(\zeta_2)$ 在 $A_{\mathrm{PL}}^5(X)$ 中恰正合的性质延拓 $\varphi$。显然 $\mathrm{d} V^4\subseteq\Lambda^2 V$，此时 $H^k(\Lambda(V^{\le 4}))\cong H^k(X;{\mathbb{Q}})$ 对一切 $k\le 5$ 成立，从而 $\dim_{\mathbb{Q}} V^4=2$（后续 $\ge 5$ 次生成元不改变 $V^{\le 4}$）。

由定理 11.20 的读出公式 (11.10)，最终得到：

$$
\dim_{\mathbb{Q}}\bigl(\pi_2(X)\otimes{\mathbb{Q}}\bigr)=2,\quad
  \dim_{\mathbb{Q}}\bigl(\pi_3(X)\otimes{\mathbb{Q}}\bigr)=3,\quad
  \dim_{\mathbb{Q}}\bigl(\pi_4(X)\otimes{\mathbb{Q}}\bigr)=2.
$$

（几何上，$\pi_3(S^2\vee S^2)\otimes{\mathbb{Q}}$ 的 $3$ 个基元分别对应两球面各自的 Hopf 映射及二者的 Whitehead 积 $[i_1,i_2]$。）

**11.6.** 纯 NumPy 实现及运行结果如下：

```python
import numpy as np

def qmul(a, b):
    # 四元数乘法
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return np.array([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0])

def qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])

def hopf_quat(q1, q2):
    # 四元数 Hopf 映射 S7 到 S4
    w = 2.0 * qmul(q1, qconj(q2))
    z = float(np.dot(q1, q1) - np.dot(q2, q2))
    return np.append(w, z)

rng = np.random.default_rng(7)
norm_err, inv_err = 0.0, 0.0
for _ in range(100):
    v = rng.normal(size=8)
    v /= np.linalg.norm(v)
    u = rng.normal(size=4)
    u /= np.linalg.norm(u)
    p0 = hopf_quat(v[:4], v[4:])
    p1 = hopf_quat(qmul(v[:4], u), qmul(v[4:], u))
    norm_err = max(norm_err, abs(np.linalg.norm(p0) - 1.0))
    inv_err = max(inv_err, float(np.linalg.norm(p0 - p1)))
print(f"S7->S4: norm={norm_err:.2e}, inv={inv_err:.2e}")

def cpn_betti(n, max_d):
    # 计算 CPn 极小模型微分矩阵并求各维 Betti 数
    basis = {}
    for d in range(max_d + 2):
        b = [("u", d // 2)] if d % 2 == 0 else []
        if d >= 2 * n + 1 and (d - 2 * n - 1) % 2 == 0:
            b.append(("ux", (d - 2 * n - 1) // 2))
        basis[d] = b
    rk = {}
    for d in range(max_d + 1):
        m, r = len(basis[d + 1]), len(basis[d])
        mat = np.zeros((m, r))
        for j, (kind, k) in enumerate(basis[d]):
            tgt = ("u", k + n + 1)
            if kind == "ux" and tgt in basis[d + 1]:
                mat[basis[d + 1].index(tgt), j] = 1.0
        rk[d] = int(np.linalg.matrix_rank(mat)) if m * r else 0
    return [len(basis[d]) - rk[d] - (rk[d - 1] if d else 0)
            for d in range(max_d + 1)]

for n in (1, 2, 3):
    print(f"CP^{n} Betti: {cpn_betti(n, 2 * n + 2)}")
```

**实测数值输出**：

```text
S7->S4: norm=3.33e-16, inv=4.48e-16
CP^1 Betti: [1, 0, 1, 0, 0]
CP^2 Betti: [1, 0, 1, 0, 1, 0, 0]
CP^3 Betti: [1, 0, 1, 0, 1, 0, 1, 0, 0]
```

**解读**：(a) $100$ 组随机测试点的像范数误差与右 $S^3$ 不变性误差均在浮点机器精度 $10^{-16}$ 量级，数值验证了 $\pi_{{\mathbb{H}}}(q_1u,q_2u)=(2q_1u\bar u\bar q_2,|q_1u|^2-|q_2u|^2)=\pi_{{\mathbb{H}}}(q_1,q_2)$ 的纤维结构；(b) 对 ${\mathbb{CP}}^1,{\mathbb{CP}}^2,{\mathbb{CP}}^3$，极小模型微分矩阵的数值秩准确给出 $b_{2k}=1$（$0\le k\le n$）其余全为零，完整印证命题 11.21(3) 的拟同构计算。

## 第 12 章\quad广义上同调、Steenrod 运算、$K$-理论与配边理论

**12.1.** (a) 将指数写成二进制：$5=(101)_2$，$7=(111)_2$。由式 (12.2) 与 Lucas 定理（$\binom{m}{k}_2=1$ 当且仅当 $k$ 的二进制 $1$-位全包含于 $m$ 中）：

- $m=5=(101)_2$ 允许的 $k$ 为 $(000)_2=0,(001)_2=1,(100)_2=4,(101)_2=5$，故
  
$$
\begin{aligned}
\operatorname{Sq}^0(\alpha^5)&=\alpha^5, & \operatorname{Sq}^1(\alpha^5)&=\alpha^6, & \operatorname{Sq}^2(\alpha^5)&=0,\\
    \operatorname{Sq}^3(\alpha^5)&=0, & \operatorname{Sq}^4(\alpha^5)&=\alpha^9, & \operatorname{Sq}^5(\alpha^5)&=\alpha^{10}.
\end{aligned}
$$
- $m=7=(111)_2$ 允许一切 $0\le k\le 7$，故
  
$$
\operatorname{Sq}(\alpha^7)=\alpha^7(1+\alpha)^7=\alpha^7+\alpha^8+\alpha^9+\alpha^{10}+\alpha^{11}+\alpha^{12}+\alpha^{13}+\alpha^{14}.
$$

(b) 验证 $\operatorname{Sq}^1\operatorname{Sq}^1=0$：对 $\alpha^3$，$\operatorname{Sq}^1(\alpha^3)=\binom{3}{1}_2\alpha^4=\alpha^4$，再作用得 $\operatorname{Sq}^1(\alpha^4)=\binom{4}{1}_2\alpha^5=0$；对 $\alpha^5$，$\operatorname{Sq}^1(\alpha^5)=\alpha^6$，$\operatorname{Sq}^1(\alpha^6)=\binom{6}{1}_2\alpha^7=0$。

验证 $\operatorname{Sq}^2\operatorname{Sq}^2=\operatorname{Sq}^3\operatorname{Sq}^1$：

- 作用在 $\alpha^3$ 上：$\operatorname{Sq}^2(\alpha^3)=\binom{3}{2}_2\alpha^5=\alpha^5$，继而 $\operatorname{Sq}^2\operatorname{Sq}^2(\alpha^3)=\operatorname{Sq}^2(\alpha^5)=\binom{5}{2}_2\alpha^7=0$；另一侧 $\operatorname{Sq}^1(\alpha^3)=\alpha^4$，$\operatorname{Sq}^3(\alpha^4)=\binom{4}{3}_2\alpha^7=0$，两侧皆为 $0$。
- 作用在 $\alpha^5$ 上：由 (a) 知 $\operatorname{Sq}^2(\alpha^5)=0$，故 $\operatorname{Sq}^2\operatorname{Sq}^2(\alpha^5)=0$；另一侧 $\operatorname{Sq}^1(\alpha^5)=\alpha^6$，而 $\binom{6}{3}_2=\binom{(110)_2}{(011)_2}_2=0$（最低位 $0<1$），故 $\operatorname{Sq}^3\operatorname{Sq}^1(\alpha^5)=\operatorname{Sq}^3(\alpha^6)=0$，两侧亦相等。（进一步，在单变量 $\mathbb{F}_2[\alpha]$ 上 $\operatorname{Sq}^2\operatorname{Sq}^2=\operatorname{Sq}^3\operatorname{Sq}^1$ 恒为零，但在双变量 $\mathbb{F}_2[x,y]$ 中作用在 $x^3y^3$ 上两侧同等于非零项 $x^6y^4+x^4y^6$。）

**12.2.** (a) 由定理 12.9(1)–(2) 及反复应用基本乘积公式 (12.4)，有环同构 $K(S^{2k})\cong{\mathbb{Z}}[a_k]/(a_k^2)$（$a_k$ 为 $\widetilde{K}(S^{2k})\cong{\mathbb{Z}}$ 生成元），且外积给出环同构 $K(X)\otimes_{\mathbb{Z}} K(S^{2k})\xrightarrow{\sim} K(X\times S^{2k})$。取 $X=S^2,k=2$ 立得

$$
K(S^2\times S^4)\cong K(S^2)\otimes_{\mathbb{Z}} K(S^4)\cong{\mathbb{Z}}[\alpha,\beta]/(\alpha^2,\beta^2),
$$

加法基为 $\{1,\alpha,\beta,\alpha\beta\}$，其中 $\alpha=p_1^*(a_1),\beta=p_2^*(a_2)$。对楔和 $S^2\vee S^4$，由空间对 $(S^2\vee S^4,S^2)$ 的分裂短正合列（两单连通分量的投射回缩分裂）得

$$
\widetilde{K}(S^2\vee S^4)\cong\widetilde{K}(S^2)\oplus\widetilde{K}(S^4)\cong{\mathbb{Z}}\cdot a_1\oplus{\mathbb{Z}}\cdot a_2,
$$

且其上乘法全为零（因乘积限制到每个球面都是两个约化类之积，故为零，或直接因 $S^2\vee S^4=\Sigma(S^1\vee S^3)$ 是悬置空间，由两可缩锥覆盖给出所有正维乘积为零）。

(b) 反设 $S^{2k}$（$k\ge 1$）存在 $H$-空间乘法 $\mu:S^{2k}\times S^{2k}\to S^{2k}$，双侧单位元记作 $e\in S^{2k}$。令 $i_1(x)=(x,e)$ 与 $i_2(x)=(e,x)$ 为两个轴包含，则 $\mu\circ i_1=\mu\circ i_2=\mathrm{id}_{S^{2k}}$。如 (a) 所示，$K(S^{2k})\cong{\mathbb{Z}}[\gamma]/(\gamma^2)$ 且 $K(S^{2k}\times S^{2k})\cong{\mathbb{Z}}[\alpha,\beta]/(\alpha^2,\beta^2)$，其中 $i_1^*(\alpha)=\gamma,i_1^*(\beta)=0$，$i_2^*(\alpha)=0,i_2^*(\beta)=\gamma$。因 $\mu^*$ 保持增广理想 $\widetilde{K}$，可写

$$
\mu^*(\gamma)=r\alpha+s\beta+m\alpha\beta\qquad (r,s,m\in{\mathbb{Z}}).
$$

应用 $i_1^*$ 得 $\gamma=i_1^*\mu^*(\gamma)=r\gamma$，故 $r=1$；应用 $i_2^*$ 得 $\gamma=i_2^*\mu^*(\gamma)=s\gamma$，故 $s=1$。即 $\mu^*(\gamma)=\alpha+\beta+m\alpha\beta$。利用 $\mu^*$ 为环同态并平方：

$$
0=\mu^*(\gamma^2)=(\alpha+\beta+m\alpha\beta)^2=\alpha^2+\beta^2+2\alpha\beta=2\alpha\beta,
$$

然而 $\alpha\beta$ 是自由阿贝尔群 $K(S^{2k}\times S^{2k})\cong{\mathbb{Z}}^4$ 的基元，$2\alpha\beta\ne 0$，矛盾。因此 $S^{2k}$ 不是 $H$-空间。

**12.3.** (a) 在 $K({\mathbb{CP}}^n)\cong{\mathbb{Z}}[H]/((H-1)^{n+1})$ 中，$H$ 为复线丛，故由定理 12.10(1)(i) 有 $\psi^k(H)=H^k$。代入 $H=1+u$ 与关系 $u^{n+1}=0$，由二项式定理直接展开得

$$
\psi^k(u)=\psi^k(H-1)=H^k-1=(1+u)^k-1=\sum_{j=1}^n\binom{k}{j}u^j.
$$

(b) 在 $K({\mathbb{CP}}^2)\cong{\mathbb{Z}}[u]/(u^3)$ 中，由 (a) 知 $\psi^2(u)=2u+u^2$，且因 $\psi^2$ 为环同态，有

$$
\psi^2(u^2)=\bigl(\psi^2(u)\bigr)^2=(2u+u^2)^2=4u^2\pmod{u^3}.
$$

设 $f:{\mathbb{CP}}^2\to{\mathbb{CP}}^2$ 连续，则诱导环同态 $f^*$ 保持约化群 $\widetilde{K}({\mathbb{CP}}^2)={\mathbb{Z}} u\oplus{\mathbb{Z}} u^2$，故可写 $f^*(u)=du+cu^2$（$d,c\in{\mathbb{Z}}$），且 $f^*(u^2)=(du+cu^2)^2=d^2u^2$。由 Adams 运算的自然性 $\psi^2\circ f^*=f^*\circ\psi^2$，分别计算两侧作用于 $u$：

$$
\begin{aligned}
\psi^2\bigl(f^*(u)\bigr)&=\psi^2(du+cu^2)=d(2u+u^2)+c(4u^2)\\
  &=2du+(d+4c)u^2,\\
  f^*\bigl(\psi^2(u)\bigr)&=f^*(2u+u^2)=2(du+cu^2)+d^2u^2\\
  &=2du+(2c+d^2)u^2.
\end{aligned}
$$

比较自由基元 $u^2$ 的系数得 $d+4c=2c+d^2$，即 $2c=d^2-d=d(d-1)$，从而

$$
c=\frac{d(d-1)}{2}=\binom{d}{2}.
$$

现考察代数映射 $\Phi:{\mathbb{Z}}[u]/(u^3)\to{\mathbb{Z}}[u]/(u^3)$，定义为 $\Phi(1)=1,\Phi(u)=u+u^2,\Phi(u^2)=u^2$。易验证 $\Phi(u)^3=(u+u^2)^3\equiv 0\pmod{u^3}$ 且逆映射为 $u\mapsto u-u^2$，故 $\Phi$ 是 ${\mathbb{Z}}[u]/(u^3)$ 的良定义环自同构。然而 $\Phi$ 对应 $d=1,c=1$，不满足约束 $c=\frac{1\cdot 0}{2}=0$。因此 $\Phi$ 不能由任何连续自映射 $f:{\mathbb{CP}}^2\to{\mathbb{CP}}^2$ 诱导。

**12.4.** (a) 设闭光滑偶维流形 $M^{2m}$ 为紧光滑 $(2m+1)$-流形 $W$ 的边界，即 $\partial W=M$。取两份相同的 $W$，利用边界领口邻域沿共同边界 $M$ 粘合得到闭光滑 $(2m+1)$-流形——**双倍流形** $D=W\cup_M W$。考察 $D$ 的 Mayer–Vietoris 覆盖（取两个略微拓宽领口的开集 $U_1,U_2\simeq W$，其交 $U_1\cap U_2\simeq M\times(-1,1)\simeq M$），在 $\mathbb{F}_2$ 系数同调长正合列中取维数交错和（或直接由 CW 胞腔计数容斥性），得 Euler 示性数满足

$$
\chi(D)=\chi(W)+\chi(W)-\chi(M)=2\chi(W)-\chi(M).
$$

另一方面，$D$ 是奇数维闭流形，由第 10 章 Poincaré 对偶推论，一切闭奇数维流形（无论可定向与否）的 Euler 示性数恒为零：$\chi(D)=0$。代入上式立得

$$
\chi(M)=2\chi(W)\equiv 0\pmod 2,
$$

即 $\chi(M)$ 必为偶数。

(b) 实射影空间 ${\mathbb{RP}}^{2m}$ 具有每个维数 $0,1,\dots,2m$ 各恰 $1$ 个胞腔的标准 CW 分解，故其 Euler 示性数为

$$
\chi({\mathbb{RP}}^{2m})=\sum_{k=0}^{2m}(-1)^k=1,
$$

是奇数。由 (a) 立知对一切 $m\ge 1$，${\mathbb{RP}}^{2m}$ 不能成为任何紧致 $(2m+1)$-流形的边界，故 $[{\mathbb{RP}}^{2m}]\ne 0\in\Omega_{2m}^{\mathrm{O}}$。

**12.5.** (a) 记 $C_f=S^n\cup_f e^{2n}$，$x\in\tilde H^n(C_f;{\mathbb{Z}}/2)$、$y\in\tilde H^{2n}(C_f;{\mathbb{Z}}/2)$ 为生成元。由假设 $H_2(f)=1$，根据定理 12.3(3) 有 $\operatorname{Sq}^n(x)=x^2=y\ne 0$。对任意 $k\ge 1$，约化悬置保持映射锥关系：$C_{\Sigma^k f}\simeq\Sigma^k C_f$。反复应用 $k$ 次稳定悬置交换公理定理 12.3(4)（记 $k$ 重悬置同构为 $\sigma^k$），得

$$
\operatorname{Sq}^n(\sigma^k x)=\sigma^k\bigl(\operatorname{Sq}^n(x)\bigr)=\sigma^k(y)\ne 0\in\tilde H^{2n+k}(\Sigma^k C_f;{\mathbb{Z}}/2).
$$

反设 $\Sigma^k f:S^{2n+k-1}\to S^{n+k}$ 零伦，则胞腔贴附同伦等价于楔和 $\Sigma^k C_f\simeq S^{n+k}\vee S^{2n+k}$。设 $i:S^{n+k}\hookrightarrow\Sigma^k C_f$ 为底球面包含，$r:\Sigma^k C_f\to S^{n+k}$ 为压扁 $S^{2n+k}$ 的收缩映射（满足 $r\circ i=\mathrm{id}_{S^{n+k}}$）。在 $(n+k)$ 维上同调上，$i^*$ 是同构，故存在生成元 $u\in\tilde H^{n+k}(S^{n+k};{\mathbb{Z}}/2)$ 使 $r^*(u)=\sigma^k x$。由自然性定理 12.3(1)：

$$
\sigma^k y=\operatorname{Sq}^n(\sigma^k x)=\operatorname{Sq}^n\bigl(r^*(u)\bigr)=r^*\bigl(\operatorname{Sq}^n(u)\bigr).
$$

但 $\operatorname{Sq}^n(u)\in\tilde H^{2n+k}(S^{n+k};{\mathbb{Z}}/2)=0$（因 $n\ge 1$），故右端为零，与 $\sigma^k y\ne 0$ 矛盾。于是 $\Sigma^k f$ 对一切 $k\ge 1$ 皆不可零伦。

(b) 套用式 (12.3) 对 $n=6$ 与 $n=10$ 展开：

- **$n=6$**：取 $2^r=4$、$a=2$（$0<2<8$）。由式 (12.1)，
  
$$
\operatorname{Sq}^2\operatorname{Sq}^4=\binom{3}{2}_{\!2}\operatorname{Sq}^6+\binom{2}{0}_{\!2}\operatorname{Sq}^5\operatorname{Sq}^1=\operatorname{Sq}^6+\operatorname{Sq}^5\operatorname{Sq}^1.
$$

  故 $\operatorname{Sq}^6=\operatorname{Sq}^2\operatorname{Sq}^4+\operatorname{Sq}^5\operatorname{Sq}^1$。作用在 $x\in H^6(C_f;{\mathbb{Z}}/2)$ 上，因 $\operatorname{Sq}^4(x)\in H^{10}(C_f;{\mathbb{Z}}/2)=0$ 且 $\operatorname{Sq}^1(x)\in H^7(C_f;{\mathbb{Z}}/2)=0$，立得 $x^2=\operatorname{Sq}^6(x)=0$。
- **$n=10$**：取 $2^r=8$、$a=2$（$0<2<16$）。由式 (12.1)，
  
$$
\operatorname{Sq}^2\operatorname{Sq}^8=\binom{7}{2}_{\!2}\operatorname{Sq}^{10}+\binom{6}{0}_{\!2}\operatorname{Sq}^9\operatorname{Sq}^1=\operatorname{Sq}^{10}+\operatorname{Sq}^9\operatorname{Sq}^1
$$

  （因 $\binom{7}{2}=21\equiv 1\pmod 2$）。故 $\operatorname{Sq}^{10}=\operatorname{Sq}^2\operatorname{Sq}^8+\operatorname{Sq}^9\operatorname{Sq}^1$。作用在 $x\in H^{10}(C_f;{\mathbb{Z}}/2)$ 上，因 $H^{18}(C_f;{\mathbb{Z}}/2)=H^{11}(C_f;{\mathbb{Z}}/2)=0$，立得 $x^2=\operatorname{Sq}^{10}(x)=0$。

故 $n=6,10$ 时均必有 $H_2(f)=0$。

**12.6.** 自包含纯标准库 Python 实现及运行结果如下：

```python
def binom2(n, k):
    if k < 0 or n < 0 or k > n:
        return 0
    return 1 if (k & n) == k else 0

def sq_2d(i, poly):
    out = {}
    for (a, b), c in poly.items():
        if c & 1:
            for j in range(i + 1):
                if binom2(a, j) and binom2(b, i - j):
                    key = (a + j, b + i - j)
                    out[key] = out.get(key, 0) ^ 1
    return {k: v for k, v in out.items() if v}

def comp_sq(ops, poly):
    res = dict(poly)
    for i in reversed(ops):
        res = sq_2d(i, res)
    return res

def adem_rhs(a, b):
    # 生成一般 Adem 公式右侧各项索引
    terms = []
    for j in range(a // 2 + 1):
        top, bot = b - j - 1, a - 2 * j
        c = 1 if bot == 0 else binom2(top, bot)
        if c:
            terms.append((a + b - j, j) if j else (a + b - j,))
    return terms

rel_cnt, err_cnt = 0, 0
for b in range(1, 7):
    for a in range(1, 2 * b):
        rel_cnt += 1
        rhs_ops = adem_rhs(a, b)
        for d in range(11):
            for p in range(d + 1):
                m = {(p, d - p): 1}
                lv = comp_sq((a, b), m)
                rv = {}
                for op in rhs_ops:
                    for k in comp_sq(op, m):
                        rv[k] = rv.get(k, 0) ^ 1
                rv = {k: v for k, v in rv.items() if v}
                err_cnt += int(lv != rv)
print(f"Adem check: {rel_cnt} rels, errs={err_cnt}")

def v2(m):
    c = 0
    while m % 2 == 0:
        m //= 2
        c += 1
    return c

ok_n = []
for n in range(1, 17):
    val = v2(3**n - 1)
    pred = 1 if n % 2 else v2(n) + 2
    assert val == pred
    if val >= n:
        ok_n.append(n)
print(f"v2(3^n-1) ok (1..16); 2^n|(3^n-1) iff n in {ok_n}")
```

**实测数值输出**：

```text
Adem check: 36 rels, errs=0
v2(3^n-1) ok (1..16); 2^n|(3^n-1) iff n in [1, 2, 4]
```

**解读**：(a) 在 $1\le a<2b\le 12$ 范围内共计 $1+3+5+7+9+11=36$ 条 Adem 关系，全部 $36$ 条关系在 $\mathbb{F}_2[x,y]$ 的 $66$ 个总次 $\le 10$ 的基单项式上均零误差成立；(b) 对 $n=1,\dots,16$，计算得到的 $2$-进赋值序列 $v_2(3^n-1)$ 精确吻合定理 12.10 证明中的数论引理，且满足 $v_2(3^n-1)\ge n$ 的仅有 $n\in\{1,2,4\}$，对应偶维实除法代数 ${\mathbb{C}}({\mathbb{R}}^2),{\mathbb{H}}({\mathbb{R}}^4),\mathbb{O}({\mathbb{R}}^8)$。

## 第 13 章\quad低维拓扑：双曲几何、纽结不变量与三/四维流形

**13.1.** (a) 设代表矩阵 $A = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{SL}_2({\mathbb{R}})$（$ad - bc = 1$）。不动点方程 $\frac{az+b}{cz+d} = z$ 化为

$$
c z^2 + (d - a)z - b = 0.
$$

若 $c = 0$，则 $ad = 1$ 且 $\infty$ 必为不动点；此时若 $a = d = \pm 1$（即 $|\operatorname{tr} A| = 2$），因 $g \neq \mathrm{id}$ 有 $b \neq 0$，故仅余 $\infty$ 一个不动点（抛物型）；若 $a \neq d$，则 $(a+d)^2 = (a-d)^2 + 4ad > 4$ 即 $|\operatorname{tr} A| > 2$，且有限实不动点 $z_0 = \frac{b}{d-a} \in {\mathbb{R}}$ 与 $\infty$ 构成恰两个边界不动点。

若 $c \neq 0$，上述二次方程的判别式为

$$
\Delta = (d - a)^2 + 4bc = (a + d)^2 - 4(ad - bc) = (\operatorname{tr} A)^2 - 4.
$$

方程恰有两个相异实根（即 $\partial\mathcal{U}^2$ 上两个相异不动点）当且仅当 $\Delta > 0$，即 $|\operatorname{tr} g| = |a+d| > 2$。（当 $\Delta = 0$ 时恰有一个实不动点；当 $\Delta < 0$ 时有一对共轭复根，恰有一个落在 $\mathcal{U}^2$ 内部。）

(b) 设 $|\operatorname{tr} A| > 2$，其两个相异实不动点为 $x_-, x_+ \in {\mathbb{R}}\cup\{\infty\}$。因 $\mathrm{PSL}_2({\mathbb{R}})$ 在 $\partial\mathcal{U}^2$ 的相异两点组成的有序对上传递，可取 $h \in \mathrm{PSL}_2({\mathbb{R}})$ 将 $x_-, x_+$ 分别映至 $0, \infty$。共轭变换 $hgh^{-1}$ 保持共轭不变量 $|\operatorname{tr} g|$ 与平移长度 $\ell(g)$，且固定 $0$ 与 $\infty$，必形如伸缩变换 $w \mapsto \lambda^2 w$（$\lambda > 0, \lambda \neq 1$），对应矩阵

$$
h A h^{-1} = \pm \begin{pmatrix} \lambda & 0 \\ 0 & \lambda^{-1} \end{pmatrix}.
$$

其不变测地轴为正虚轴 $i{\mathbb{R}}_{>0}$。取轴上点 $i$ 及其像 $\lambda^2 i$，由上半平面度量 $\frac{|\mathrm{d} w|}{\operatorname{Im} w}$ 直接积分得平移长度

$$
\ell(g) = \left|\int_1^{\lambda^2} \frac{\mathrm{d} t}{t}\right| = |2\ln\lambda|.
$$

从而 $e^{\ell(g)/2} + e^{-\ell(g)/2} = \lambda + \lambda^{-1} = |\operatorname{tr}(hAh^{-1})| = |\operatorname{tr} g|$，即 $|\operatorname{tr} g| = 2\cosh(\ell(g)/2)$。

**13.2.** 在 $G = \langle x, y \mid xyx = yxy \rangle$ 中令 $a = xyx$、$b = xy$。首先验证 $a, b$ 生成 $G$：由 $b^{-1} = y^{-1}x^{-1}$ 直接计算得

$$
b^{-1} a = (y^{-1}x^{-1})(xyx) = y^{-1}(x^{-1}x)yx = x,
$$

再由 $b = xy$ 与 $x^{-1} = a^{-1}b$ 解出 $y = x^{-1}b = a^{-1}b^2$。反过来验证关系式：由 $xyx = yxy$ 得

$$
a^2 = (xyx)(yxy) = (xy)(xy)(xy) = b^3.
$$

反之，在 $H = \langle a, b \mid a^2 = b^3 \rangle$ 中令 $x' = b^{-1}a$、$y' = a^{-1}b^2$，则

$$
\begin{aligned}
x' y' x' &= (b^{-1}a)(a^{-1}b^2)(b^{-1}a) = a, \\
  y' x' y' &= (a^{-1}b^2)(b^{-1}a)(a^{-1}b^2) = a^{-1}b^3 = a^{-1}a^2 = a.
\end{aligned}
$$

故映射 $x \mapsto b^{-1}a,\; y \mapsto a^{-1}b^2$ 与 $a \mapsto xyx,\; b \mapsto xy$ 互为群同态逆，证得 $G \cong \langle a, b \mid a^2 = b^3 \rangle$。

中心元检验：令 $z = a^2 = b^3$，则 $z a = a^3 = a z$ 且 $z b = b^4 = b z$，故 $z \in Z(G)$。由 $a \mapsto 3, b \mapsto 2$ 定义的同态 $G\to{\mathbb{Z}}$ 可知 $z \mapsto 6 \neq 0$，故 $z \neq 1$，中心非平凡。

交换化计算：在阿贝尔群中 $a^2 = b^3$ 记为 $2a = 3b$。引入新基 $u = a - b$、$v = 3b - 2a = 0$，反解 $a = 3u$、$b = 2u$，故 $G/[G,G] \cong \langle u \rangle \cong {\mathbb{Z}}$（等价地由 $xyx = yxy$ 交换化即得 $x = y$，同构于 ${\mathbb{Z}}$）。

**13.3.** 首先确定 $2$-分支无链环 $\bigcirc\sqcup\bigcirc$ 的两项多项式。取平凡结带一个自交叉的图作为 $L_+ = L_- = 0_1$，其定向平滑 $L_0 = \bigcirc\sqcup\bigcirc$。代入 Alexander 绞纱关系得 $0 = \Delta_{0_1}-\Delta_{0_1} = (t^{1/2}-t^{-1/2})\Delta_{\bigcirc\sqcup\bigcirc}$，故 $\Delta_{\bigcirc\sqcup\bigcirc}(t) = 0$。对 Jones 多项式，由定义 13.9 与定理 13.10(2) 直接得 $V_{\bigcirc\sqcup\bigcirc}(t) = \bigl[(-A^2-A^{-2})\bigr]_{A=t^{-1/4}} = -t^{-1/2} - t^{1/2}$。

接着计算负 Hopf 链环 $\mathrm{Hopf}_- = \widehat{\sigma_1^{-2}}$。取其中一个负交叉作为 $L_- = \mathrm{Hopf}_-$，翻转得 $L_+ = \widehat{\sigma_1\sigma_1^{-1}} = \bigcirc\sqcup\bigcirc$，平滑得 $L_0 = \widehat{\sigma_1^{-1}} = 0_1$。代入两个绞纱关系：

$$
\begin{aligned}
0 - \Delta_{\mathrm{Hopf}_-}(t) &= (t^{1/2} - t^{-1/2})\cdot 1
    \implies \Delta_{\mathrm{Hopf}_-}(t) = t^{-1/2} - t^{1/2}, \\
  t^{-1}(-t^{-1/2} - t^{1/2}) - t V_{\mathrm{Hopf}_-}(t) &= t^{1/2} - t^{-1/2} \\
    \implies t V_{\mathrm{Hopf}_-}(t) &= -t^{-3/2} - t^{1/2} \\
    \implies V_{\mathrm{Hopf}_-}(t) &= -t^{-1/2} - t^{-5/2}.
\end{aligned}
$$

现考虑 $4_1 = \widehat{\sigma_1 \sigma_2^{-1} \sigma_1 \sigma_2^{-1}}$，选取首个正交叉 $\sigma_1$ 作绞纱三元组（$L_+ = 4_1$）：

- 翻转 $\sigma_1 \mapsto \sigma_1^{-1}$ 得 $L_- = \widehat{\sigma_1^{-1}\sigma_2^{-1}\sigma_1\sigma_2^{-1}}$。由辫关系 $\sigma_1\sigma_2\sigma_1 = \sigma_2\sigma_1\sigma_2$ 变形得 $\sigma_1^{-1}\sigma_2^{-1}\sigma_1 = \sigma_2\sigma_1^{-1}\sigma_2^{-1}$，故 $\sigma_1^{-1}\sigma_2^{-1}\sigma_1\sigma_2^{-1} = \sigma_2\sigma_1^{-1}\sigma_2^{-2}$，在 $B_3$ 中共轭于 $\sigma_1^{-1}\sigma_2^{-1}$；其闭链经两次负 Markov 消去即平凡结 $L_- = 0_1$。
- 平滑 $\sigma_1 \mapsto 1$ 得 $L_0 = \widehat{\sigma_2^{-1}\sigma_1\sigma_2^{-1}} = \widehat{\sigma_1\sigma_2^{-2}}$。第一股仅出现一次 $\sigma_1$，做一次 Markov 消去化为 $2$-股辫闭链 $\widehat{\sigma_2^{-2}} = \mathrm{Hopf}_-$。

将 $L_+ = 4_1, L_- = 0_1, L_0 = \mathrm{Hopf}_-$ 代入 Alexander 绞纱关系：

$$
\Delta_{4_1}(t) - 1 = (t^{1/2}-t^{-1/2})(t^{-1/2}-t^{1/2}) = -(t - 2 + t^{-1}),
$$

解得 $\Delta_{4_1}(t) = -t + 3 - t^{-1}$。再代入 Jones 绞纱关系 (13.3)：

$$
\begin{aligned}
t^{-1}V_{4_1}(t) - t\cdot 1 &= (t^{1/2} - t^{-1/2})(-t^{-1/2} - t^{-5/2}) \\
  &= -1 - t^{-2} + t^{-1} + t^{-3}.
\end{aligned}
$$

移项并同乘 $t$ 即得 $V_{4_1}(t) = t^2 - t + 1 - t^{-1} + t^{-2}$，显见 $V_{4_1}(t^{-1}) = V_{4_1}(t)$。

**13.4.** 由 Heegaard 图 $(T^2, \alpha, \beta)$ 的 $2$-柄粘贴构造，$H_1(L(p,q);{\mathbb{Z}})$ 以 $1\times 1$ 代数交截矩阵 $M = (\alpha\cdot\beta)$ 为展示矩阵。在正定向基 $(\mu, \lambda)$（$\mu\cdot\lambda = +1$）下计算：

$$
\alpha \cdot \beta = \mu \cdot (p\lambda + q\mu) = p(\mu\cdot\lambda) + q(\mu\cdot\mu) = p.
$$

因此 $H_1(L(p,q);{\mathbb{Z}}) \cong {\mathbb{Z}} / p{\mathbb{Z}}$（亦可用 Mayer–Vietoris 或 Seifert–van Kampen 定理：$\pi_1(H_1) = \langle \lambda \rangle$，沿 $\beta = p\lambda + q\mu$ 粘贴 $H_2$ 施加唯一关系 $\lambda^p = 1$，故 $\pi_1(L(p,q)) \cong {\mathbb{Z}}/p{\mathbb{Z}}$）。

再证 Dehn 手术等价性：将 $S^3$ 写成标准亏格 $1$ Heegaard 分裂 $S^3 = V_1 \cup_{T^2} V_2$，其中 $V_1 = N(0_1)$ 为平凡结的闭管状邻域，其经圈为 $\mu_1$、零标架纬圈为 $\lambda_1$；其补集 $V_2 = \overline{S^3\setminus N(0_1)}$ 亦为实心环面，但经纬互换：$\mu_2 = \lambda_1$ 且 $\lambda_2 = \mu_1$（因 $\lambda_1$ 在 $S^3\setminus N(0_1)$ 中界定圆盘）。对 $0_1$ 施行斜率 $p/q$ 的 Dehn 手术，即挖去 $V_1$ 并粘入新实心环面 $V_1'$，将其经圈 $\mu'_1$ 粘至曲线

$$
p\mu_1 + q\lambda_1 = p\lambda_2 + q\mu_2 \subset \partial V_2.
$$

在以 $V_2$ 为首柄体（经圈 $\alpha = \mu_2$、纬圈 $\lambda_2$）的 Heegaard 图下，第二柄体 $V_1'$ 的经圈恰为 $\beta = p\lambda_2 + q\mu_2$，这正是透镜空间 $L(p,q)$ 的定义。

**13.5.** 取 ${\mathbb{H}}^2$ 中一条测地线 $l$，在其上选取相距 $d = d(A,B) > 0$ 的两点 $A, B$，并在 $l$ 的同一侧分别作过 $A, B$ 垂直于 $l$ 的射线，沿两射线截取长度为 $a/2$ 与 $b/2$ 的线段 $AA'$ 与 $BB'$。再分别过 $A'$、$B'$ 作垂直于 $AA'$、$BB'$ 的测地线 $r$ 与 $s$；因 $r, s$ 与 $l$ 分别有公垂线段 $AA', BB'$，二者皆位于 $l$ 的同一侧。

考察 $r$ 与 $s$ 的相对位置：记 $P, Q \in \partial{\mathbb{H}}^2$ 分别为 $r$ 朝向 $B$ 侧、$s$ 朝向 $A$ 侧的无穷远端点，过 $P$、$Q$ 分别作垂直于 $l$ 的唯一测地线，交 $l$ 于点 $T, U$。由双曲直角理想三角形的平行角公式，$d_{AT} \coloneqq d(A,T)$ 与 $d_{BU} \coloneqq d(B,U)$ 仅分别依赖于 $a/2$ 与 $b/2$，满足 $\sinh d_{AT}\sinh(a/2) = 1$ 与 $\sinh d_{BU}\sinh(b/2) = 1$。在上半平面模型中置 $l = i{\mathbb{R}}_{>0}$、$A = i$、$B = ie^d$ 且取 $l$ 右侧半平面，则 $r$ 与 $s$ 在 ${\mathbb{R}}_{>0}$ 上的无穷远端点对分别为 $(e^{-d_{AT}}, e^{d_{AT}})$ 与 $(e^{d-d_{BU}}, e^{d+d_{BU}})$。令 $x \coloneqq d - d_{AT} - d_{BU}$，按两对端点的相对位置分情形如下：

- 当 $x > 0$ 即 $d > d_{AT} + d_{BU}$ 时，两段区间互不相交且 $e^{d_{AT}} < e^{d-d_{BU}}$，故 $r$ 与 $s$ 超平行，存在唯一的公垂线段位于 $r, s$ 之间，记其长度为 $f(x) > 0$；
- 当 $x = 0$ 即 $d = d_{AT} + d_{BU}$ 时，$P = Q$，$r$ 与 $s$ 在 $\partial{\mathbb{H}}^2$ 上渐近平行；
- 当 $-2\min(d_{AT}, d_{BU}) < x < 0$ 即 $|d_{AT} - d_{BU}| < d < d_{AT} + d_{BU}$ 时，两对端点严格交错，故 $r$ 与 $s$ 在 ${\mathbb{H}}^2$ 内唯一相交；
- 当 $x = -2\min(d_{AT}, d_{BU})$ 时两测地线在另一侧渐近平行，而当 $x < -2\min(d_{AT}, d_{BU})$ 即 $0 < d < |d_{AT} - d_{BU}|$ 时一测地线的端点区间严格嵌套于另一测地线之内，两线再度超平行而不相交，且其公垂线段无法与 $AA', AB, BB'$ 围成所需凸直角六边形。

在 $x > 0$ 区间上，由双曲直角六边形余弦律（在双曲面模型中对相邻边法向量作 Lorentz 内积可得）：

$$
\cosh f(x) = \sinh(a/2)\sinh(b/2)\cosh d - \cosh(a/2)\cosh(b/2).
$$

当 $d$ 从临界值 $d_{AT}+d_{BU}$（对应 $\cosh f(0) = 1$ 即 $f(0^+) = 0$）严格单调递增至 $+\infty$ 时，$\cosh f(x)$ 从 $1$ 连续严格递增至 $+\infty$。由介值定理，对任意 $c/2 > 0$，存在唯一的 $x > 0$ 使 $f(x) = c/2$。此公垂线段与 $AA', BB', AB$ 及 $r,s$ 上对应段围成所求直角六边形，且由 $d$ 的唯一性及 $\operatorname{Isom}({\mathbb{H}}^2)$ 在标架上的传递性知该六边形在等距下唯一。

将两份全等直角六边形沿非 $(a/2,b/2,c/2)$ 的三条边对应粘合，即得三条测地边界长为 $(a,b,c)$ 的唯一双曲裤子 $\Sigma_{0,3}$。对闭曲面 $\Sigma_g$（$g\ge 2$），设其裤子分解含 $P$ 条裤子与 $C$ 条内部缝合闭曲线。因每条裤子 $\chi(\Sigma_{0,3})=-1$ 而缝合圈 $\chi(S^1)=0$，由 Euler 示性数可加性得

$$
2 - 2g = \chi(\Sigma_g) = P \cdot (-1) \implies P = 2g - 2.
$$

又每条裤子有 $3$ 个边界圈，每条内部缝合圈被两条边界共享，故 $2C = 3P = 6g - 6 \implies C = 3g - 3$。每条缝合圈贡献 $1$ 个长度参数 $\ell_i \in {\mathbb{R}}_{>0}$ 与 $1$ 个扭转参数 $\tau_i \in {\mathbb{R}}$，故 Fenchel–Nielsen 坐标总维数为 $2C = 6g - 6$。

**13.6.** 利用 $2$-股辫 $\sigma_1^m$ 的统一 PD 编码：将第 $k$ 个交叉底部的左/右股标为 $k$ 与 $m+k$，则每个正交叉逆时针四元组为 $(m+k,\; m+(k+1)\bmod m,\; (k+1)\bmod m,\; k)$。Hurwitz 双曲三角形内角 $(A,B,C) = (\frac{\pi}{2}, \frac{\pi}{3}, \frac{\pi}{7})$ 满足双曲第二余弦定理 $\cosh l_a = \frac{\cos A + \cos B\cos C}{\sin B\sin C}$。将直角顶点置于原点 $0 \in \mathbb{D}^2$，另两顶点沿实轴与虚轴置于 $\tanh(l_c/2)$ 与 $i\tanh(l_b/2)$ 即可直接比对对边双曲距离。实现代码如下：

```python
import numpy as np
from collections import defaultdict

def pmul(p, q):
    r = defaultdict(int)
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            r[e1 + e2] += c1 * c2
    return {e: c for e, c in r.items() if c}

def padd(p, q):
    r = defaultdict(int, p)
    for e, c in q.items():
        r[e] += c
    return {e: c for e, c in r.items() if c}

def nloops(pairs):
    adj = defaultdict(list)
    for u, v in pairs:
        adj[u].append(v); adj[v].append(u)
    seen, k = set(), 0
    for node in adj:
        if node not in seen:
            k += 1; st = [node]
            while st:
                x = st.pop()
                if x not in seen:
                    seen.add(x); st.extend(adj[x])
    return k

def jones_half(pd, signs):
    n, d, br = len(pd), {2: -1, -2: -1}, {}
    for m in range(1 << n):
        pairs, ae = [], 0
        for i, (a, b, c, dd) in enumerate(pd):
            if (m >> i) & 1:
                pairs += [(a, dd), (b, c)]; ae -= 1
            else:
                pairs += [(a, b), (c, dd)]; ae += 1
        t = {ae: 1}
        for _ in range(nloops(pairs) - 1):
            t = pmul(t, d)
        br = padd(br, t)
    w = sum(signs)
    f = pmul(br, {-3 * w: -1 if w % 2 else 1})
    return {(-e // 4 if e % 4 == 0 else -e / 4): c
            for e, c in sorted(f.items(), reverse=True)}

def torus_2m(m):
    pd = [(m + k, m + (k + 1) % m, (k + 1) % m, k)
          for k in range(m)]
    return pd, [1] * m

V51 = jones_half(*torus_2m(5))
Vhp = jones_half(*torus_2m(2))
print("V(5_1)   =", V51, "chiral:",
      V51 != {-k: v for k, v in V51.items()})
print("V(Hopf+) =", Vhp)

# Hurwitz (2,3,7) 双曲三角形边长与圆盘距离校验
a, b, g = np.pi / 2, np.pi / 3, np.pi / 7
slen = lambda A, B, C: np.arccosh(
    (np.cos(A) + np.cos(B) * np.cos(C))
    / (np.sin(B) * np.sin(C)))
la, lb, lc = slen(a, b, g), slen(b, g, a), slen(g, a, b)
zB, zC = np.tanh(lc / 2.0), 1j * np.tanh(lb / 2.0)
dBC = 2 * np.arctanh(abs((zB - zC) / (1 - zB.conjugate() * zC)))
print(f"la={la:.6f}, dBC={dBC:.6f}, err={abs(la-dBC):.2e}")
print(f"lb={lb:.6f}, lc={lc:.6f}, area={np.pi-a-b-g:.6f}")
```

实测运行输出：

```text
V(5_1)   = {2: 1, 4: 1, 5: -1, 6: 1, 7: -1} chiral: True
V(Hopf+) = {0.5: -1, 2.5: -1}
la=0.620672, dBC=0.620672, err=3.33e-16
lb=0.545275, lc=0.283128, area=0.074800
```

结果证实：$V_{5_1}(t) = t^2 + t^4 - t^5 + t^6 - t^7$ 非对称故五叶结具手性；正 Hopf 链环给出半整数幂 $V_{\mathrm{Hopf}_+}(t) = -t^{1/2} - t^{5/2}$，与题 13.3 镜像公式 $V_{\mathrm{Hopf}_-}(t) = V_{\mathrm{Hopf}_+}(t^{-1})$ 精确吻合。对 $(2,3,7)$ 双曲三角形，斜边长 $l_a = 0.620672$ 与圆盘距离公式吻合至 $3.33\times 10^{-16}$，面积为 $0.074800 = \frac{\pi}{42}$（这也是双曲曲面自同构群阶数上界 $84(g-1)$ 的几何根源）。

## 第 14 章\quad向量丛、主 $G$-丛与分类空间

**14.1.** (a) 线丛的张量积由纤维张量积给出，其过渡函数为标量乘积 $g_{\alpha\beta} g'_{\alpha\beta}$。由于 $\mathrm{GL}_1({\mathbb{R}}) = {\mathbb{R}}^\times$ 乘法结合、交换且以 $1$ 为单位元，故 $\otimes$ 在 $\operatorname{Vect}^1_{\mathbb{R}}(B)$ 上结合、交换且以平凡丛 $\underline{{\mathbb{R}}}$ 为单位元；对任一实线丛 $L$，其对偶丛 $L^*$ 的过渡函数为 $g_{\alpha\beta}^{-1}$，故 $L\otimes L^*$ 过渡函数恒为 $1$，即 $L\otimes L^* \cong \underline{{\mathbb{R}}}$，从而 $\operatorname{Vect}^1_{\mathbb{R}}(B)$ 构成阿贝尔群。

因 $B$ 仿紧，由定理 14.5(1) 可给 $L$ 配备黎曼纤维度规 $\langle\cdot,\cdot\rangle$。在每个局部平凡化片 $U_\alpha$ 上任取无零局部截面 $e_\alpha$，将其归一化为 $\hat e_\alpha(x) = e_\alpha(x) / \sqrt{\langle e_\alpha(x), e_\alpha(x)\rangle}$；所得新局部平凡化将纤维度规变为 ${\mathbb{R}}$ 的标准欧氏内积，故在任意交叠 $U_{\alpha\beta}$ 上必有 $\langle \hat e_\beta, \hat e_\beta\rangle = |g_{\alpha\beta}|^2 \langle \hat e_\alpha, \hat e_\alpha\rangle$，从而 $g_{\alpha\beta}(x) \in \mathrm{O}(1) = \{\pm 1\}$。此时 $L \otimes L$ 的过渡函数为

$$
g_{\alpha\beta}^{L\otimes L}(x) = g_{\alpha\beta}(x) \cdot g_{\alpha\beta}(x) = (\pm 1)^2 \equiv +1,
$$

故 $L \otimes L \cong \underline{{\mathbb{R}}}$。

(b) 对复线丛 $L \in \operatorname{Vect}^1_{\mathbb{C}}(B)$，同样用定理 14.5(1) 赋予 Hermite 纤维度规 $\langle\cdot,\cdot\rangle$（约定关于第一变元线性、关于第二变元共轭线性）。将局部标架单位化后，过渡函数满足 $|g_{\alpha\beta}(x)| = 1$，即取值于 $\mathrm{U}(1) = \{z\in{\mathbb{C}} \mid |z|=1\}$。于是共轭线丛 $\overline{L}$ 的过渡函数为 $\overline{g_{\alpha\beta}} = g_{\alpha\beta}^{-1}$。由此立得：一方面 $L\otimes \overline{L}$ 的过渡函数为

$$
g_{\alpha\beta}(x)\,\overline{g_{\alpha\beta}(x)} = |g_{\alpha\beta}(x)|^2 \equiv 1,
$$

即 $L\otimes\overline{L} \cong \underline{{\mathbb{C}}}$；另一方面 $\overline{L}$ 与对偶丛 $L^*$ 具有完全相同的过渡函数 $g_{\alpha\beta}^{-1}$，故 $L^* \cong \overline{L}$。亦可无坐标地直接写出逐纤维同构 $\Phi: \overline{L} \xrightarrow{\sim} L^*$ 为 $\Phi(v)(u) = \langle u, v\rangle$：对任意 $\lambda\in{\mathbb{C}}$，因 $\langle u, \bar\lambda v\rangle = \lambda\langle u, v\rangle$，故 $\Phi(\lambda\cdot_{\overline{L}} v) = \lambda \Phi(v)$，确为 ${\mathbb{C}}$-线性同构。

**14.2.** 将 $S^n \times {\mathbb{R}}^{n+1} \cong TS^n \oplus NS^n$（其中 $(x, v) \in TS^n \iff x\perp v$，$(x, tx) \in NS^n$）两边同时模去对径等价关系

$$
(x, w) \sim (-x, -w) \qquad (x \in S^n,\; w \in {\mathbb{R}}^{n+1}).
$$

分别辨认商空间的三项：

1. 在切丛 $TS^n$ 上，对径映射 $a(x) = -x$ 的切映射恰为 $\mathrm{d} a_x(v) = -v$，因此 $TS^n / \{(x,v)\sim(-x,-v)\}$ 正是商流形 ${\mathbb{RP}}^n = S^n/\{\pm 1\}$ 的切丛 $T{\mathbb{RP}}^n$。
2. 在法线丛 $NS^n$ 上，关系 $(x, tx) \sim (-x, -tx) = (-x, t(-x))$ 表明法方向标量 $t$ 不变号，映射 $[x, tx] \mapsto ([x], t)$ 给出丛同构 $NS^n / \sim \;\cong\; {\mathbb{RP}}^n \times {\mathbb{R}} = \underline{{\mathbb{R}}}$。
3. 在乘积丛 $S^n \times {\mathbb{R}}^{n+1}$ 上，关系 $(x, w_1,\dots,w_{n+1}) \sim (-x, -w_1,\dots,-w_{n+1})$ 按分量分解为 $n+1$ 份一维线丛 $E = (S^n \times {\mathbb{R}})/\{(x,t)\sim(-x,-t)\}$ 的直和。验证 $E \cong \gamma^1_{\mathbb{R}}$：定义映射 $\Phi: E \to \gamma^1_{\mathbb{R}}$ 为 $\Phi([x, t]) = ({\mathbb{R}} x,\, tx)$。因 $\Phi([-x, -t]) = ({\mathbb{R}}(-x), (-t)(-x)) = ({\mathbb{R}} x, tx)$，$\Phi$ 良定义且逐纤维为线性同构，故 $E \cong \gamma^1_{\mathbb{R}}$。

综合三项商结果即得丛同构 $T{\mathbb{RP}}^n \oplus \underline{{\mathbb{R}}} \cong (\gamma^1_{\mathbb{R}})^{\oplus (n+1)}$。

当 $n=3$ 时，将 ${\mathbb{R}}^4$ 认同为四元数体 ${\mathbb{H}}$，对任意 $x \in S^3 \subset {\mathbb{H}}$，左乘虚单位给出三个处处正交于 $x$ 且互正交的单位切向量场 $v_1(x) = \mathbf{i}x,\; v_2(x) = \mathbf{j}x,\; v_3(x) = \mathbf{k}x$。显然 $v_r(-x) = -v_r(x)$（$r=1,2,3$），因此它们与对径等价 $(x,v)\sim(-x,-v)$ 完全兼容，直接下降为 $T{\mathbb{RP}}^3$ 的三个处处线性无关的全局切向量场，故 $T{\mathbb{RP}}^3 \cong \underline{{\mathbb{R}}}^3$ 平凡。代入上述稳定分解即得 $(\gamma^1_{\mathbb{R}})^{\oplus 4} \cong T{\mathbb{RP}}^3 \oplus \underline{{\mathbb{R}}} \cong \underline{{\mathbb{R}}}^4$ 平凡。

**14.3.** (a) 回忆重言复线丛 $\gamma^1_{\mathbb{C}} = \{(\ell, v) \in {\mathbb{CP}}^1 \times {\mathbb{C}}^2 \mid v \in \ell\}$，故拉回丛全空间为

$$
f^*\gamma^1_{\mathbb{C}} = \bigl\{(z, (\ell, v)) \in S^3 \times \gamma^1_{\mathbb{C}} \mid \ell = {\mathbb{C}} z,\; v \in {\mathbb{C}} z\bigr\}.
$$

定义全局截面 $s: S^3 \to f^*\gamma^1_{\mathbb{C}}$ 为

$$
s(z) = \bigl(z,\, ({\mathbb{C}} z,\, z)\bigr), \qquad z = (z_0, z_1) \in S^3.
$$

由于 $z \in S^3$ 满足 $|z_0|^2 + |z_1|^2 = 1$，故 $z \neq 0$ 且显然 $z \in {\mathbb{C}} z = f(z)$。因此 $s$ 是光滑且处处非零的全局截面。由秩 $1$ 向量丛存在全局无零截面即平凡（$(z, \lambda) \mapsto \lambda s(z)$ 逐纤维同构），得 $f^*\gamma^1_{\mathbb{C}} \cong \underline{{\mathbb{C}}}$。

(b) 在 $S^3 \subset {\mathbb{C}}^2$ 上定义右 $\mathrm{U}(1)$-作用 $z \cdot u = (z_0 u, z_1 u)$（$u \in \mathrm{U}(1)$）。若 $z\cdot u = z$，因 $(z_0,z_1)\neq (0,0)$ 必有 $u = 1$，故作用自由；且两点同轨道当且仅当它们张成同一条复直线，故商空间 $S^3/\mathrm{U}(1) \cong {\mathbb{CP}}^1 \cong S^2$。在标准仿射开覆盖 $U_0 = \{[z_0:z_1]\mid z_0\neq 0\}$ 与 $U_1 = \{[z_0:z_1]\mid z_1\neq 0\}$ 上，分别构造光滑局部截面

$$
s_0([1:w]) = \frac{(1, w)}{\sqrt{1+|w|^2}}, \qquad
  s_1([w':1]) = \frac{(w', 1)}{\sqrt{1+|w'|^2}}.
$$

在交集 $U_0 \cap U_1$（$w' = w^{-1}$）上，$s_1([1:w]) = s_0([1:w]) \cdot \frac{|w|}{w}$，给出过渡函数 $g_{01}(w) = |w|/w \in \mathrm{U}(1)$（沿单位圆 $|w|=1$ 绕数为 $-1$），故 $f: S^3 \to {\mathbb{CP}}^1$ 确为主 $\mathrm{U}(1)$-丛。若其平凡，则 $S^3 \cong S^2 \times S^1$，与 $\pi_1(S^3) = 0 \neq {\mathbb{Z}} = \pi_1(S^2 \times S^1)$ 矛盾（等价地，无全局截面 $\sigma: {\mathbb{CP}}^1 \to S^3$，否则 $f_*\circ\sigma_* = \mathrm{id}_{\pi_2(S^2)}$ 与 $\pi_2(S^3)=0$ 矛盾），故主 $\mathrm{U}(1)$-丛 $S^3 \to {\mathbb{CP}}^1$ 非平凡。

然而拉回主 $\mathrm{U}(1)$-丛 $f^*S^3 = \{(z, w) \in S^3\times S^3 \mid f(z) = f(w)\} \to S^3$ 具有显式对角全局截面 $\Delta(z) = (z, z)$（显然满足 $\mathrm{pr}_1\circ\Delta = \mathrm{id}_{S^3}$ 且光滑）。由第 14.2 节“主丛平凡当且仅当存在全局截面”的判据，映射 $(z, u) \mapsto (z, z\cdot u)$ 给出主 $\mathrm{U}(1)$-丛同构 $S^3 \times \mathrm{U}(1) \xrightarrow{\sim} f^*S^3$。

**14.4.** (a) 设 $\{U_\alpha\}$ 为 $\mathrm{O}(E)$ 的局部平凡化覆盖，过渡函数 $g_{\alpha\beta}: U_{\alpha\beta} \to \mathrm{O}(n)$。令 $f_{\alpha\beta}(x) = \det g_{\alpha\beta}(x) \in \{\pm 1\} = {\mathbb{Z}}/2$。因 $\det$ 为群同态，$\{f_{\alpha\beta}\}$ 自动满足 1-上循环条件，定义类 $w_1(E) = [\{f_{\alpha\beta}\}] \in \check{H}^1(M;{\mathbb{Z}}/2)$。

若 $\mathrm{O}(E)$ 可约化至 $\mathrm{SO}(n)$，则在某加细覆盖上存在 $0$-上链 $h_\alpha: U_\alpha \to \mathrm{O}(n)$ 使 $g'_{\alpha\beta} = h_\alpha g_{\alpha\beta} h_\beta^{-1} \in \mathrm{SO}(n)$。两边取行列式得 $1 = (\det h_\alpha) f_{\alpha\beta} (\det h_\beta)^{-1}$，即 $f_{\alpha\beta} = (\det h_\alpha)^{-1}(\det h_\beta)$，故 $\{f_{\alpha\beta}\}$ 为上边缘，在 $\check{H}^1(M;{\mathbb{Z}}/2)$ 中平凡。

反之，若 $\{f_{\alpha\beta}\}$ 在某加细覆盖上平凡，即存在局部常值函数 $c_\alpha: U_\alpha \to \{\pm 1\}$ 使 $f_{\alpha\beta} = c_\alpha c_\beta^{-1}$。任取固定反射矩阵 $R \in \mathrm{O}(n)$（$\det R = -1$），定义 $h_\alpha: U_\alpha \to \mathrm{O}(n)$ 在 $c_\alpha = +1$ 处取 $I_n$、在 $c_\alpha = -1$ 处取 $R$，于是 $\det h_\alpha = c_\alpha$。令 $g'_{\alpha\beta} \coloneqq h_\alpha^{-1} g_{\alpha\beta} h_\beta$，则

$$
\det g'_{\alpha\beta} = c_\alpha^{-1} f_{\alpha\beta} c_\beta = c_\alpha^{-1}(c_\alpha c_\beta^{-1})c_\beta = +1,
$$

即 $g'_{\alpha\beta}$ 全部取值于 $\mathrm{SO}(n)$，实现 $\mathrm{SO}(n)$ 约化。（注：从定理 14.9 视角看，$\mathrm{O}(E)\times_{\mathrm{O}(n)}(\mathrm{O}(n)/\mathrm{SO}(n))$ 恰是以 $f_{\alpha\beta}$ 为过渡函数的定向双覆盖主 ${\mathbb{Z}}/2$-丛，有全局截面等价于该双覆盖平凡。）

(b) 由于离散群 ${\mathbb{Z}}/2$ 的分类空间为 $B({\mathbb{Z}}/2) = {\mathbb{RP}}^\infty = K({\mathbb{Z}}/2, 1)$，由万有分类定理 14.13（及第 9 章覆叠空间分类）可得自然双射

$$
\check{H}^1(M;{\mathbb{Z}}/2) \cong \operatorname{Prin}_{{\mathbb{Z}}/2}(M) \cong [M, K({\mathbb{Z}}/2,1)] \cong \operatorname{Hom}\bigl(\pi_1(M), {\mathbb{Z}}/2\bigr).
$$

当 $M$ 单连通时 $\pi_1(M) = 1$，群同态集合 $\operatorname{Hom}(1, {\mathbb{Z}}/2)$ 仅含平凡元，故 $\check{H}^1(M;{\mathbb{Z}}/2) = 0$。从而任意实向量丛 $E \to M$ 必满足 $w_1(E) = 0$，由 (a) 立得其结构群可约化至 $\mathrm{SO}(n)$，即单连通流形上的所有实向量丛均可定向。

**14.5.** (a) 首先 $\Phi$ 良定义：若 $f_0 \simeq f_1: S^{k-1} \to \mathrm{GL}_n({\mathbb{C}})$ 由同伦 $F: S^{k-1}\times I \to \mathrm{GL}_n({\mathbb{C}})$ 连接，用 $F$ 在 $(D^k_+\times I) \cup (D^k_-\times I)$ 上做贴合即得 $S^k \times I$ 上的向量丛 $E_F$，其两端限制为 $E_{f_0}$ 与 $E_{f_1}$，由定理 14.10 即得 $E_{f_0} \cong E_{f_1}$。

构造逆映射 $\Psi: \operatorname{Vect}^n_{\mathbb{C}}(S^k) \to [S^{k-1}, \mathrm{GL}_n({\mathbb{C}})]$：任给复向量丛 $E \to S^k$，因 $D^k_\pm$ 可缩，由定理 14.10 存在平凡化 $h_\pm: E|_{D^k_\pm} \xrightarrow{\sim} D^k_\pm \times {\mathbb{C}}^n$，在赤道 $S^{k-1}$ 上得过渡函数 $f = h_+ \circ h_-^{-1}: S^{k-1} \to \mathrm{GL}_n({\mathbb{C}})$，置 $\Psi([E]) = [f]$。验证 $\Psi$ 与 $h_\pm$ 选择无关：另一组平凡化满足 $h'_\pm = \lambda_\pm \circ h_\pm$，其中 $\lambda_\pm: D^k_\pm \to \mathrm{GL}_n({\mathbb{C}})$。因 $D^k_\pm$ 可缩，$\lambda_\pm$ 均同伦于常值矩阵 $A_\pm \in \mathrm{GL}_n({\mathbb{C}})$；又因 $\mathrm{GL}_n({\mathbb{C}})$ 道路连通（任何复可逆阵经带参数 $t$ 的初等行变换道路可化为对角阵，而 $({\mathbb{C}}^\times)^n$ 道路连通），故 $A_\pm$ 进一步可连至单位阵 $I_n$。于是 $\lambda_+ f \lambda_-^{-1} \simeq I_n f I_n^{-1} = f$，证得 $\Psi$ 良定义。显然 $\Phi\circ\Psi = \mathrm{id}$ 且 $\Psi\circ\Phi = \mathrm{id}$，故 $\Phi$ 为双射。当 $k=1$ 时，$S^0 = \{\pm 1\}$ 仅两点，由 $\mathrm{GL}_n({\mathbb{C}})$ 道路连通知 $[S^0, \mathrm{GL}_n({\mathbb{C}})]$ 仅有单元素，故 $S^1$ 上任意复向量丛皆平凡。

(b) 设 $R(t) = \begin{pmatrix} \cos(\frac{\pi}{2}t) I_n & -\sin(\frac{\pi}{2}t) I_n \\ \sin(\frac{\pi}{2}t) I_n & \cos(\frac{\pi}{2}t) I_n \end{pmatrix} \in \mathrm{SO}(2n) \subset \mathrm{GL}_{2n}({\mathbb{C}})$（$t\in[0,1]$），则 $R(0) = I_{2n}$ 且 $R(1) = S = \begin{pmatrix} 0 & -I_n \\ I_n & 0 \end{pmatrix}$，$R(t)^{-1} = R(t)^\top$。在 $S^{k-1} \times I$ 上定义连续映射

$$
H_t(x) = (f(x) \oplus I_n)\, R(t)\, (I_n \oplus g(x))\, R(t)^{-1} \in \mathrm{GL}_{2n}({\mathbb{C}}).
$$

验算两端点：$t=0$ 时 $H_0(x) = (f(x)\oplus I_n)(I_n\oplus g(x)) = f(x) \oplus g(x)$，恰为 $E_f \oplus E_g$ 的贴合函数；$t=1$ 时直接分块相乘：

$$
S \begin{pmatrix} I_n & 0 \\ 0 & g \end{pmatrix} S^\top
  = \begin{pmatrix} 0 & -g \\ I_n & 0 \end{pmatrix} \begin{pmatrix} 0 & I_n \\ -I_n & 0 \end{pmatrix}
  = \begin{pmatrix} g & 0 \\ 0 & I_n \end{pmatrix} = g \oplus I_n,
$$

故 $H_1(x) = (f(x)\oplus I_n)(g(x)\oplus I_n) = f(x)g(x) \oplus I_n$，恰为 $E_{fg} \oplus \underline{{\mathbb{C}}}^n$ 的贴合函数。由 (a) 的双射性立得 $E_f \oplus E_g \cong E_{fg} \oplus \underline{{\mathbb{C}}}^n$。特别地，在 ${\mathbb{CP}}^1 \cong S^2$ 上取 $n=1$、$f(z) = g(z) = z^{-1}$（$\gamma^1_{\mathbb{C}}$ 的贴合函数），则 $fg(z) = z^{-2}$ 为 $(\gamma^1_{\mathbb{C}})^{\otimes 2}$ 的贴合函数，遂得 $\gamma^1_{\mathbb{C}} \oplus \gamma^1_{\mathbb{C}} \cong (\gamma^1_{\mathbb{C}})^{\otimes 2} \oplus \underline{{\mathbb{C}}}$。

**14.6.** 按题设编写自包含 `numpy` 验证代码：

```python
import numpy as np

# 验证 CP1 上贴合函数 diag(z,z) 到 diag(z*z,1) 的同伦
ths = np.linspace(0.0, 2.0 * np.pi, 96)
ts = np.linspace(0.0, 1.0, 41)
dmin, dmax, e0, e1 = 1e9, 0.0, 0.0, 0.0
for t in ts:
    ang = 0.5 * np.pi * t
    R = np.array([[np.cos(ang), -np.sin(ang)],
                  [np.sin(ang),  np.cos(ang)]])
    for th in ths:
        z = np.exp(1j * th)
        H = np.diag([z, 1.0]) @ R @ np.diag([1.0, z]) @ R.T
        d = abs(np.linalg.det(H))
        dmin, dmax = min(dmin, d), max(dmax, d)
        if t == 0.0:
            e0 = max(e0, np.linalg.norm(H - np.diag([z, z])))
        if t == 1.0:
            target = np.diag([z * z, 1.0])
            e1 = max(e1, np.linalg.norm(H - target))
print(f"|det H| in [{dmin:.6f}, {dmax:.6f}], "
      f"e0={e0:.2e}, e1={e1:.2e}")

# Gr2(R4) 正交投影与 Stiefel V2(R12) 移位同伦满秩校验
rng = np.random.default_rng(7)
Q, _ = np.linalg.qr(rng.normal(size=(4, 2)))
P = Q @ Q.T
print(f"Gr2(R4) idem={np.linalg.norm(P@P-P):.2e}, "
      f"sym={np.linalg.norm(P.T-P):.2e}, tr={np.trace(P):.6f}")

V0, _ = np.linalg.qr(rng.normal(size=(6, 2)))
V_pad = np.vstack([V0, np.zeros((6, 2))])
V_ev = np.zeros((12, 2)); V_ev[1::2, :] = V0
E_od = np.zeros((12, 2)); E_od[0, 0] = 1.0; E_od[2, 1] = 1.0
sv = lambda M: np.linalg.svd(M, compute_uv=False)[-1]
def gs(M):
    Q, R = np.linalg.qr(M)
    return Q * np.sign(np.diag(R))
ts = np.linspace(0, 1, 101)
s1 = min(sv((1 - t) * V_pad + t * V_ev) for t in ts)
s2 = min(sv((1 - t) * V_ev + t * E_od) for t in ts)
q1 = min(sv(gs((1 - t) * V_pad + t * V_ev)) for t in ts)
q2 = min(sv(gs((1 - t) * V_ev + t * E_od)) for t in ts)
print(f"pre-GS min sv: L={s1:.6f}, U={s2:.6f}")
print(f"post-GS min sv: H1={q1:.6f}, H2={q2:.6f}")
```

实测运行输出：

```text
|det H| in [1.000000, 1.000000], e0=0.00e+00, e1=1.73e-16
Gr2(R4) idem=3.87e-16, sym=0.00e+00, tr=2.000000
pre-GS min sv: L=0.589135, U=0.707107
post-GS min sv: H1=1.000000, H2=1.000000
```

解读：在 $41 \times 96$ 网格上，$|\det H(t,\theta)|$ 严格锁定在 $1.000000$，两端误差不超 $1.73\times 10^{-16}$，精确实现题 14.5(b) 的贴合同伦。对 $\operatorname{Gr}_2({\mathbb{R}}^4)$ 中随机 2 维子空间，正交投影 $P = QQ^\top$ 在 $10^{-16}$ 精度内满足幂等性、对称性与 $\operatorname{tr} P = 2$（这正是 $\operatorname{Gr}_k({\mathbb{R}}^N)$ 嵌入对称矩阵空间的显式矩阵模型）。在截断空间 ${\mathbb{R}}^{12}$ 中，Gram–Schmidt 正交化之前的两段线性插值标架 $L_t(V_0) = (1-t)V_{\mathrm{pad}} + tV_{\mathrm{ev}}$ 与 $U_t(V_0) = (1-t)V_{\mathrm{ev}} + tE_{\mathrm{od}}$ 的最小奇异值在网格上的最小值分别为 $0.589135 > 0$ 与 $0.707107 > 0$，而定理 14.12 中的单射性与正交性保证两段插值在整个区间内永不降秩，从而 Gram–Schmidt 正交化算子 $\mathrm{GS}$ 在整个同伦区间上良定义且连续；特别地，因 $V_{\mathrm{ev}}$ 与 $E_{\mathrm{od}}$ 的列空间分居偶、奇坐标而严格正交，对任意单位向量 $u \in {\mathbb{R}}^2$ 有 $\|U_t(V_0)u\| = \sqrt{(1-t)^2 + t^2}$，在 $t = \frac{1}{2}$ 处取精确极小值 $1/\sqrt{2} \approx 0.707107$，与数值结果完全吻合。施加正交化之后，所得标准正交标架 $H_1 = \mathrm{GS}(L_t(V_0))$ 与 $H_2 = \mathrm{GS}(U_t(V_0)) \in V_2({\mathbb{R}}^{12})$ 满足 $Q^\top Q = I_2$，其全部奇异值自然恒等于 $1.000000$。

## 第 15 章\quad主丛联络、曲率与 Yang–Mills 规范理论

**15.1.** 在平凡主丛 $P = M\times G$ 上，右作用为 $R_h(x,g) = (x, gh)$，故基本向量场为 $X^\#_{(x,g)} = (0,\, (L_g)_* X)$。其中 $\theta_L = g^{-1}\mathrm{d} g$ 为左不变 Maurer–Cartan 形式，满足 $\theta_L((L_g)_*X) = X$ 及 $R_h^*\theta_L = \operatorname{Ad}_{h^{-1}}\theta_L$。

(1) 公理 (15.2)：因 $\mathrm{d}\pi(X^\#)=0$，故 $(\pi^*A)(X^\#)=0$，从而

$$
\omega_{(x,g)}(X^\#_{(x,g)}) = \operatorname{Ad}_{g^{-1}}(0) + \theta_L((L_g)_*X) = X.
$$

(2) 公理 (15.3)：利用 $\pi\circ R_h = \pi$ 与 $R_h^*\theta_L = \operatorname{Ad}_{h^{-1}}\theta_L$，在点 $(x,g)$ 处有

$$
\begin{aligned}
(R_h^*\omega)_{(x,g)}
  &= \operatorname{Ad}_{(gh)^{-1}}(\pi^*A) + R_h^*\theta_L \\
  &= \operatorname{Ad}_{h^{-1}}\operatorname{Ad}_{g^{-1}}(\pi^*A) + \operatorname{Ad}_{h^{-1}}\theta_L
   = \operatorname{Ad}_{h^{-1}}\omega_{(x,g)}.
\end{aligned}
$$

(3) 计算曲率 $\Omega = \mathrm{d}\omega + \frac{1}{2}[\omega\wedge\omega]$：在矩阵群记号下写作 $\omega = g^{-1}(\pi^*A)g + \theta_L$，因 $\mathrm{d}(g^{-1}) = -g^{-1}(\mathrm{d} g)g^{-1} = -\theta_L g^{-1}$ 且 $\mathrm{d}\theta_L + \theta_L\wedge\theta_L = 0$，展开得

$$
\begin{aligned}
\mathrm{d}\omega &= -\theta_L\wedge(g^{-1}\pi^*A\,g) + g^{-1}(\pi^*\mathrm{d} A)g \\
  &\quad - (g^{-1}\pi^*A\,g)\wedge\theta_L - \theta_L\wedge\theta_L, \\
  \omega\wedge\omega &= g^{-1}\pi^*(A\wedge A)g + \theta_L\wedge(g^{-1}\pi^*A\,g) \\
  &\quad + (g^{-1}\pi^*A\,g)\wedge\theta_L + \theta_L\wedge\theta_L.
\end{aligned}
$$

两式相加，含 $\theta_L$ 的全部项抵消，余下

$$
\Omega = g^{-1}\,\pi^*(\mathrm{d} A + A\wedge A)\,g = \operatorname{Ad}_{g^{-1}}\bigl(\pi^* F_A\bigr).
$$

（对一般李群，在每个 $g\in G$ 用切空间拉回同样得到 $\Omega = \operatorname{Ad}_{g^{-1}}\pi^*F_A$。）

**15.2.** 在 $S^3\subset{\mathbb{C}}^2$ 上，由 $|z_1|^2 + |z_2|^2 = 1$ 微分得 $\bar z_1\mathrm{d} z_1 + z_1\mathrm{d}\bar z_1 + \bar z_2\mathrm{d} z_2 + z_2\mathrm{d}\bar z_2 = 0$，即 $\omega + \bar\omega = 0$，故 $\omega$ 取纯虚值（属于 ${\mathfrak{u}}(1) = i{\mathbb{R}}$）。

记 $\mathrm{U}(1)$ 的李代数生成元为 $i\in{\mathfrak{u}}(1)$。对 $p=(z_1,z_2)\in S^3$，轨道曲线 $p\cdot e^{it} = (e^{it}z_1, e^{it}z_2)$ 的速度向量为 $i^\#_p = (iz_1, iz_2)$，故

$$
\omega(i^\#) = \bar z_1(iz_1) + \bar z_2(iz_2) = i(|z_1|^2 + |z_2|^2) = i,
$$

满足公理 (15.2)。又对 $g = e^{i\theta}\in\mathrm{U}(1)$，$R_g^*\omega = \overline{e^{i\theta}z_1}\,\mathrm{d}(e^{i\theta}z_1) + \overline{e^{i\theta}z_2}\,\mathrm{d}(e^{i\theta}z_2) = \omega = \operatorname{Ad}_{g^{-1}}\omega$（因 $\mathrm{U}(1)$ 阿贝尔），满足公理 (15.3)。

在 $U_0 = \{[1:w] \mid w\in{\mathbb{C}}\}$ 与 $U_1 = \{[u:1] \mid u\in{\mathbb{C}}\}$（交叠上 $u = w^{-1}$）上分别取局部截面

$$
s_0(w) = \frac{(1, w)}{\sqrt{1+|w|^2}}, \qquad
  s_1(u) = \frac{(u, 1)}{\sqrt{1+|u|^2}}.
$$

拉回 $\omega$ 得（注意到 $\frac{1}{\sqrt{1+|w|^2}}\mathrm{d}\frac{1}{\sqrt{1+|w|^2}} + \frac{|w|^2}{\sqrt{1+|w|^2}}\mathrm{d}\frac{1}{\sqrt{1+|w|^2}} = -\frac{1}{2}\mathrm{d}\ln(1+|w|^2)$ 恰好与 $\frac{\bar w\,\mathrm{d} w}{1+|w|^2}$ 的实部抵消）：

$$
\begin{aligned}
A_0 &= s_0^*\omega = \frac{\bar w\,\mathrm{d} w - w\,\mathrm{d}\bar w}{2(1+|w|^2)}, \\
  A_1 &= s_1^*\omega = \frac{\bar u\,\mathrm{d} u - u\,\mathrm{d}\bar u}{2(1+|u|^2)}.
\end{aligned}
$$

在 $U_0\cap U_1$ 上，$s_1(w^{-1}) = \frac{(w^{-1},1)}{\sqrt{1+|w|^{-2}}} = \frac{|w|}{w}s_0(w) = s_0(w)\cdot g_{01}(w)$，其中 $g_{01}(w) = \frac{|w|}{w} = e^{-i\arg w}\in\mathrm{U}(1)$。直接计算得

$$
g_{01}^{-1}\mathrm{d} g_{01} = \frac{w}{|w|}\mathrm{d}\left(\frac{|w|}{w}\right) = \frac{1}{2}\left(\frac{\mathrm{d}\bar w}{\bar w} - \frac{\mathrm{d} w}{w}\right).
$$

把 $u = w^{-1}$、$\mathrm{d} u = -w^{-2}\mathrm{d} w$ 代入 $A_1$，有

$$
\begin{aligned}
A_1 &= \frac{-\bar w^{-1}w^{-2}\mathrm{d} w + w^{-1}\bar w^{-2}\mathrm{d}\bar w}{2(1+|w|^{-2})}
       = \frac{-\mathrm{d} w/w + \mathrm{d}\bar w/\bar w}{2(1+|w|^2)} \\
      &= \frac{\bar w\,\mathrm{d} w - w\,\mathrm{d}\bar w}{2(1+|w|^2)} + \frac{1}{2}\left(\frac{\mathrm{d}\bar w}{\bar w} - \frac{\mathrm{d} w}{w}\right) = A_0 + g_{01}^{-1}\mathrm{d} g_{01},
\end{aligned}
$$

验证了 (15.5)。最后求 $U_0$ 上曲率（阿贝尔群下 $F = \mathrm{d} A_0$）：

$$
F = \mathrm{d}\left(\frac{\bar w\,\mathrm{d} w - w\,\mathrm{d}\bar w}{2(1+|w|^2)}\right) = \frac{\mathrm{d}\bar w\wedge\mathrm{d} w}{(1+|w|^2)^2}.
$$

置 $w = r e^{i\theta}$，则 $\mathrm{d}\bar w\wedge\mathrm{d} w = 2ir\,\mathrm{d} r\wedge\mathrm{d}\theta$，故

$$
\frac{i}{2\pi}\int_{S^2} F
  = \frac{i}{2\pi}\int_0^{2\pi}\mathrm{d}\theta\int_0^\infty \frac{2ir\,\mathrm{d} r}{(1+r^2)^2}
  = -\int_0^\infty \frac{2r\,\mathrm{d} r}{(1+r^2)^2} = -1.
$$

（负号表明 $S^3\to{\mathbb{CP}}^1$ 对应重言线丛 ${\mathcal{O}}(-1)$ 的单位圆丛，其第一 Chern 数为 $-1$。）

**15.3.** 在任意局部平凡化开集 $U_\alpha$ 上，$\mathrm{d}_A\eta = \mathrm{d}\eta + [A\wedge\eta]$，故

$$
\begin{aligned}
\mathrm{d}_A^2\eta
  &= \mathrm{d}(\mathrm{d}\eta + [A\wedge\eta]) + [A\wedge (\mathrm{d}\eta + [A\wedge\eta])] \\
  &= [\mathrm{d} A\wedge\eta] - [A\wedge\mathrm{d}\eta] + [A\wedge\mathrm{d}\eta] + [A\wedge [A\wedge\eta]] \\
  &= [\mathrm{d} A\wedge\eta] + [A\wedge [A\wedge\eta]],
\end{aligned}
$$

其中利用了 $\mathrm{d}^2\eta = 0$ 及 $\deg A = 1$ 所致的符号 $\mathrm{d}[A\wedge\eta] = [\mathrm{d} A\wedge\eta] - [A\wedge\mathrm{d}\eta]$。

对分次李代数 $\Omega^\bullet(U_\alpha;{\mathfrak{g}})$，由分次 Jacobi 恒等式对 $X=Y=A$（均为 1-形式）与 $\eta$（$k$-形式）有

$$
[A\wedge [A\wedge\eta]] = [[A\wedge A]\wedge\eta] + (-1)^{1\cdot 1}[A\wedge [A\wedge\eta]],
$$

移项得 $2[A\wedge [A\wedge\eta]] = [[A\wedge A]\wedge\eta]$，即 $[A\wedge [A\wedge\eta]] = \frac{1}{2}[[A\wedge A]\wedge\eta]$。代回上式并运用结构方程 (15.10)，立得

$$
\mathrm{d}_A^2\eta = \left[\left(\mathrm{d} A + \frac{1}{2}[A\wedge A]\right)\wedge\eta\right] = [F_A\wedge\eta].
$$

当 $F_A = 0$ 时，$\mathrm{d}_A^2 = 0$，从而 $(\Omega^\bullet(M;\operatorname{Ad} P),\mathrm{d}_A)$ 是上链复形；反之若 $\mathrm{d}_A^2 = 0$ 且 ${\mathfrak{g}}$ 的中心平凡（如半单李群 $\mathrm{SU}(n)$），则对一切 $\eta\in\Omega^0(M;\operatorname{Ad} P)$ 有 $[F_A,\eta]=0$ 推出 $F_A = 0$。

**15.4.** 设 $\{e^1, e^2, e^3, e^4\}$ 为 $(M^4, g)$ 在某点的定向标准正交余标架。对于共形度量 $\tilde g = e^{2f} g$，向量长度放大 $e^f$ 倍，从而余向量范数缩小 $e^{-f}$ 倍，故 $\tilde e^i \coloneqq e^f e^i$（$i=1,2,3,4$）构成 $\tilde g$ 的定向标准正交余标架，体积形式为 $\mathrm{d}\widetilde{\operatorname{Vol}} = \tilde e^1\wedge\tilde e^2\wedge\tilde e^3\wedge\tilde e^4 = e^{4f}\,\mathrm{d}\operatorname{Vol}$。

对任意 $k$-形式基底 $e^{i_1}\wedge\cdots\wedge e^{i_k}$，按 Hodge 星算子定义：

$$
\begin{aligned}
\tilde *(e^{i_1}\wedge\cdots\wedge e^{i_k})
  &= e^{-kf}\,\tilde *(\tilde e^{i_1}\wedge\cdots\wedge \tilde e^{i_k}) \\
  &= e^{-kf}\operatorname{sgn}(\sigma)\,\tilde e^{j_1}\wedge\cdots\wedge\tilde e^{j_{4-k}} \\
  &= e^{(4-2k)f}\, *(e^{i_1}\wedge\cdots\wedge e^{i_k}).
\end{aligned}
$$

当 $k = 2$ 时，$4 - 2k = 0$，故 $\tilde * = *$ 在 $\Lambda^2 T^*M$ 上恒成立。由此立即得出两项结论：

1. $\mathcal{YM}_{\tilde g}(A) = -\frac{1}{2}\int_M \operatorname{tr}(F_A\wedge \tilde *F_A) = -\frac{1}{2}\int_M \operatorname{tr}(F_A\wedge *F_A) = \mathcal{YM}_g(A)$；
2. 方程 $F_A = \pm\tilde *F_A$ 与 $F_A = \pm *F_A$ 完全等价。

球极投影 $\pi_N\colon S^4\setminus\{N\}\xrightarrow{\sim}{\mathbb{R}}^4$ 是共形微分同胚：圆球面度量拉回后为 $g_{S^4} = \frac{4}{(1+|x|^2)^2}g_{{\mathbb{R}}^4}$。因此例 15.19 的 BPST 1-瞬子在 $S^4\setminus\{N\}$ 上关于 $g_{S^4}$ 仍满足 $*_{S^4}F = +F$ 且能量有限（$4\pi^2$）。在北极 $N$（即 $\infty$ 处）换用反演坐标 $y = x^{-1} = \bar x/|x|^2$ 并施以规范变换 $g(x) = \bar x/|x|$：由 $\bar x = |x|^2 y$，在 $y$ 坐标下经直接计算得新势为

$$
\tilde A(y) = g A g^{-1} - (\mathrm{d} g)g^{-1} = \Im\left(\frac{\lambda^2 y\,\mathrm{d}\bar y}{1 + \lambda^2|y|^2}\right),
$$

它在 $y = 0$（北极 $N$）处解析光滑，从而在整张标准圆球面 $S^4$ 上构成光滑自对偶瞬子。

**15.5.** (a) 设 $A_t = A + ta$（$a\in\Omega^1(M;\operatorname{Ad} P)$），曲率展开为 $F_{A_t} = F_A + t\,\mathrm{d}_A a + \frac{t^2}{2}[a\wedge a]$。由于自对偶投影 $P_+ = \frac{1}{2}(1+*)$ 是与 $t$ 无关的线性算子且 $F_A^+ = P_+(F_A) = 0$，对 $F_{A_t}^+ = P_+(F_{A_t})$ 在 $t=0$ 处求导得

$$
\left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} F_{A+ta}^+ = P_+(\mathrm{d}_A a) = \mathrm{d}_A^+ a.
$$

因此 $\mathrm{d}_A^+ a = 0$ 正是 ASD 方程 $F_A^+ = 0$ 在 $A$ 处的一阶线性化。

(b) 对任意无穷小规范变换 $\xi\in\Omega^0(M;\operatorname{Ad} P)$，由习题 15.3 证明的恒等式 $\mathrm{d}_A^2\xi = [F_A,\xi]$ 以及 $F_A^+ = 0$（即 $F_A = F_A^-$ 且 $*$ 与伴随代数作用交换）得

$$
(\mathrm{d}_A^+\circ \mathrm{d}_A)\xi = P_+(\mathrm{d}_A^2\xi) = P_+([F_A, \xi]) = [P_+(F_A), \xi] = [F_A^+, \xi] = 0.
$$

这就得到一个上链复形。为证椭圆性，固定 $0\neq\zeta\in T_x^*M$，略去公共的伴随丛因子和符号约定中的 $i$。主符号序列为

$$
0\to{\mathbb{R}}\xrightarrow{\;c\mapsto c\zeta\;} T_x^*M
  \xrightarrow{\;a\mapsto P_+(\zeta\wedge a)\;} \Lambda^2_+T_x^*M\to 0.
$$

取定向标准正交余标架使 $\zeta=|\zeta|e^1$。第一箭头单射，第二箭头将 $e^1$ 映为零，将 $e^2,e^3,e^4$ 映为自对偶二形式空间的一组基。故符号序列正合，所得椭圆复形称为 ASD 瞬子变形复形。

几何上，单参数规范变换 $u_t = \exp(t\xi)$ 在 $A$ 处诱导出切向量 $\left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0}(u_t^*A) = \mathrm{d}\xi + [A,\xi] = \mathrm{d}_A\xi$，故 $\operatorname{im}\mathrm{d}_A$ 正是规范轨道 ${\mathcal{G}}(P)\cdot A$ 在 $A$ 处的切空间；而 $\ker\mathrm{d}_A^+$ 是所有保持一阶 ASD 条件的联络切向量。要使商空间 $H^1_A = \ker\mathrm{d}_A^+ / \operatorname{im}\mathrm{d}_A$ 精确成为瞬子模空间 $\mathcal{M}_{\mathrm{ASD}} = \{F_A^+=0\}/{\mathcal{G}}(P)$ 在 $[A]$ 处的切空间，须满足两项正则性条件：第一，$A$ 不可约，即 $H^0_A = \ker\mathrm{d}_A = 0$，保证规范群稳定子离散（在 $\mathrm{SU}(n)$ 情形，由不可约性及 Schur 引理知稳定子恰为群中心），从而规范商在 $[A]$ 附近不出现可约奇点；第二，$A$ 无障碍，即 $H^2_A = \operatorname{coker}\mathrm{d}_A^+ = 0$，保证线性化算子 $\mathrm{d}_A^+$ 满射而消去 Kuranishi 障碍，在 Coulomb 规范切片上应用 Banach 隐函数定理即知任意一阶 ASD 变形均可积分为真实 ASD 联络族。在这两项条件下，$\mathcal{M}_{\mathrm{ASD}}$ 在 $[A]$ 邻域内光滑且 $T_{[A]}\mathcal{M}_{\mathrm{ASD}} \cong H^1_A$。

**15.6.** 取四元数基矩阵 $q_0 = I_2$，$q_k = -i\sigma_k$（$k=1,2,3$），按例 15.19 写出 $A_\mu(x) = \frac{1}{2}(M_\mu - M_\mu^\dagger)/(|x|^2+\lambda^2)$，其中 $M_\mu = x\cdot \partial_\mu\bar x$。因 $|F(x)|^2$ 与 $\operatorname{tr}(F\wedge F)$ 均关于 $\mathrm{SO}(4)$ 球对称，在四维球坐标下体积元为 $2\pi^2 r^3\,\mathrm{d} r$，沿径向 $(r,0,0,0)$ 积分即可高效计算总能量与拓扑荷。

```python
import numpy as np
from scipy.integrate import quad

s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)
qb = [I2, -1j*s1, -1j*s2, -1j*s3]
pairs = [(0, 1, 2, 3, 1), (0, 2, 1, 3, -1), (0, 3, 1, 2, 1)]

def A_bpst(x, mu, lam=1.0):
    # 计算 BPST 1 瞬子规范势 A
    qx = sum(x[m]*qb[m] for m in range(4))
    dxbar = qb[0] if mu == 0 else -qb[mu]
    M = qx @ dxbar
    return 0.5*(M - M.conj().T) / (np.dot(x, x) + lam**2)

def F_bpst(x, h=1e-6):
    # 中心有限差分求完整曲率与阿贝尔截断
    F = np.zeros((4, 4, 2, 2), dtype=complex)
    Fab = np.zeros_like(F)
    A0 = [A_bpst(x, m) for m in range(4)]
    for m in range(4):
        for n in range(m+1, 4):
            em = np.zeros(4); em[m] = h
            en = np.zeros(4); en[n] = h
            ab = ((A_bpst(x+em, n) - A_bpst(x-em, n))
                - (A_bpst(x+en, m) - A_bpst(x-en, m))) / (2*h)
            F[m, n] = ab + (A0[m]@A0[n] - A0[n]@A0[m])
            F[n, m] = -F[m, n]
            Fab[m, n], Fab[n, m] = ab, -ab
    return F, Fab

for p in [np.array([0.3, -0.5, 0.7, 0.2]),
          np.array([1.2, 0.4, -0.8, 0.9])]:
    F, Fab = F_bpst(p)
    sd = max(np.linalg.norm(F[a, b] - s*F[c, d])
             for a, b, c, d, s in pairs)
    sd_ab = max(np.linalg.norm(Fab[a, b] - s*Fab[c, d])
                for a, b, c, d, s in pairs)
    f2 = sum(-np.trace(F[a, b]@F[a, b]).real
             for a in range(4) for b in range(a+1, 4))
    f2_ex = 48.0 / (np.dot(p, p) + 1.0)**4
    print(f"sd={sd:.3e} sd_ab={sd_ab:.3e} "
          f"df2={abs(f2 - f2_ex):.3e}")

def f2_r(r):
    F, _ = F_bpst(np.array([r, 0.0, 0.0, 0.0]))
    return sum(-np.trace(F[a, b]@F[a, b]).real
               for a in range(4) for b in range(a+1, 4))

def ff_r(r):
    F, _ = F_bpst(np.array([r, 0.0, 0.0, 0.0]))
    return sum(2*s*np.trace(F[a, b]@F[c, d]).real
               for a, b, c, d, s in pairs)

ym, _ = quad(lambda r: np.pi**2 * r**3 * f2_r(r), 0, np.inf)
k, _ = quad(lambda r: -0.25 * r**3 * ff_r(r), 0, np.inf)
print(f"YM={ym:.10f} err={abs(ym - 4*np.pi**2):.3e}")
print(f"k ={k:.10f} err={abs(k - 1.0):.3e}")
```

**实测输出与解读**：

- 在采样点 $(0.3,-0.5,0.7,0.2)$ 与 $(1.2,0.4,-0.8,0.9)$ 处，完整非阿贝尔曲率的自对偶残差分别为 $8.682\times 10^{-11}$ 与 $7.963\times 10^{-11}$，与解析模方 $48/(r^2+1)^4$ 的偏差为 $1.571\times 10^{-10}$ 与 $2.644\times 10^{-11}$（误差同时受中心差分截断与浮点舍入影响）；若删去交换子 $[A_\mu, A_\nu]$，自对偶残差立刻增大至 $7.037\times 10^{-1}$ 与 $5.259\times 10^{-1}$，证实 BPST 瞬子是本质非阿贝尔解。
- 径向数值积分给出 $\mathcal{YM}(A) = 39.4784176033$（与 $4\pi^2 = 39.4784176044$ 偏差 $1.017\times 10^{-9}$），拓扑荷 $k = 1.0000000000$（与整数 $1$ 偏差 $2.575\times 10^{-11}$），精确饱和了 BPS 拓扑能量下界。

## 第 16 章\quad示性类、Spin 旋量丛与 Dirac 算子

**16.1.** 由分裂原理（定理 16.10），拉回至旗丛后只需在 $E = L_1\oplus\cdots\oplus L_r$（形式 Chern 根 $x_j = c_1(L_j)$）上验证等式。展开指数幂级数：

$$
\begin{aligned}
\operatorname{ch}(E) &= \sum_{j=1}^r e^{x_j}
          = \sum_{j=1}^r \left(1 + x_j + \frac{1}{2}x_j^2 + \frac{1}{6}x_j^3 + \cdots\right) \\
         &= r + \sum_{j=1}^r x_j + \frac{1}{2}\sum_{j=1}^r x_j^2 + \cdots.
\end{aligned}
$$

由初等对称多项式恒等式 $\sum x_j = c_1(E)$ 与 $\sum x_j^2 = (\sum x_j)^2 - 2\sum_{i<j}x_i x_j = c_1(E)^2 - 2c_2(E)$，即得 $\operatorname{ch}(E) = r + c_1(E) + \frac{1}{2}(c_1(E)^2 - 2c_2(E)) + \cdots$。

再证环同态性质：对两个复向量丛 $E_1, E_2\to M$，相继拉回至旗丛使 $E_1\cong\bigoplus_{i=1}^r L_i$（根 $x_i$）且 $E_2\cong\bigoplus_{j=1}^s L'_j$（根 $y_j$）。

1. 直和 $E_1\oplus E_2 = \bigoplus_i L_i \oplus \bigoplus_j L'_j$ 的 Chern 根为 $\{x_i\}\cup\{y_j\}$，故
  
$$
\operatorname{ch}(E_1\oplus E_2) = \sum_{i=1}^r e^{x_i} + \sum_{j=1}^s e^{y_j} = \operatorname{ch}(E_1) + \operatorname{ch}(E_2).
$$
2. 张量积 $E_1\otimes E_2 \cong \bigoplus_{i,j} (L_i\otimes L'_j)$，而线丛张量积满足 $c_1(L_i\otimes L'_j) = c_1(L_i) + c_1(L'_j) = x_i + y_j$，故
  
$$
\operatorname{ch}(E_1\otimes E_2) = \sum_{i=1}^r\sum_{j=1}^s e^{x_i+y_j}
    = \left(\sum_{i=1}^r e^{x_i}\right)\left(\sum_{j=1}^s e^{y_j}\right) = \operatorname{ch}(E_1)\smile\operatorname{ch}(E_2).
$$

因旗丛拉回单射，两等式在 $H^{2\bullet}(M;{\mathbb{Q}})$ 中成立。

**16.2.** 在 $H^\bullet({\mathbb{CP}}^2;{\mathbb{Z}}) = {\mathbb{Z}}[h]/(h^3)$ 中，由命题 16.6 得

$$
c(T{\mathbb{CP}}^2) = (1+h)^3 = 1 + 3h + 3h^2,
$$

即 $c_1 = 3h$、$c_2 = 3h^2$。

对实化切丛 $E = (T{\mathbb{CP}}^2)_{{\mathbb{R}}}$，其复化满足 $E\otimes_{{\mathbb{R}}}{\mathbb{C}} \cong T{\mathbb{CP}}^2 \oplus \overline{T{\mathbb{CP}}^2}$。因 $c(\overline{T{\mathbb{CP}}^2}) = 1 - c_1 + c_2 = 1 - 3h + 3h^2$，由 Whitney 和公式得

$$
\begin{aligned}
c(E\otimes{\mathbb{C}})
  &= (1 + 3h + 3h^2)(1 - 3h + 3h^2) \\
  &= 1 + (3 + 3 - 9)h^2 = 1 - 3h^2 \pmod{h^3}.
\end{aligned}
$$

按定义式 (16.7)，$p_1(T{\mathbb{CP}}^2) = -c_2(E\otimes{\mathbb{C}}) = +3h^2$（亦可直接用一般公式 $p_1 = c_1^2 - 2c_2 = 9h^2 - 6h^2 = 3h^2$）。

代入第 16.2 节末尾的级数展开（四维流形只保留至 $h^2$ 项）：

$$
\begin{aligned}
\mathrm{L}(T{\mathbb{CP}}^2) &= 1 + \frac{1}{3}p_1(T{\mathbb{CP}}^2) = 1 + \frac{1}{3}(3h^2) = 1 + h^2, \\
  \operatorname{td}(T{\mathbb{CP}}^2) &= 1 + \frac{1}{2}c_1 + \frac{1}{12}(c_1^2 + c_2) = 1 + \frac{3}{2}h + \frac{9+3}{12}h^2 = 1 + \frac{3}{2}h + h^2.
\end{aligned}
$$

因 $\langle h^2, [{\mathbb{CP}}^2]\rangle = 1$，故 $\langle \mathrm{L}(T{\mathbb{CP}}^2), [{\mathbb{CP}}^2]\rangle = 1$（吻合 ${\mathbb{CP}}^2$ 的符号差 $\sigma({\mathbb{CP}}^2)=1$）且 $\langle \operatorname{td}(T{\mathbb{CP}}^2), [{\mathbb{CP}}^2]\rangle = 1$（吻合全纯 Euler 示性数 $\chi({\mathbb{CP}}^2,{\mathcal{O}})=1$）。

**16.3.** 令 $A_0 = 0$、$A_1 = A$，则 $C = A_1 - A_0 = A$，同伦联络为 $A_t = tA$，其曲率为

$$
F_t = \mathrm{d}(tA) + (tA)\wedge(tA) = t\,\mathrm{d} A + t^2 A\wedge A.
$$

代入超越公式 (16.3)（此处 $k=2$，$\varphi(X,Y) = -\frac{1}{8\pi^2}\operatorname{tr}(XY)$）：

$$
\begin{aligned}
\mathrm{CS}(A)
  &= T_\varphi(A, 0) = 2\int_0^1 \varphi(A, F_t)\,\mathrm{d} t \\
  &= -\frac{2}{8\pi^2}\int_0^1 \operatorname{tr}\bigl(A\wedge(t\,\mathrm{d} A + t^2 A\wedge A)\bigr)\,\mathrm{d} t \\
  &= -\frac{1}{4\pi^2}\left(\frac{1}{2}\operatorname{tr}(A\wedge\mathrm{d} A) + \frac{1}{3}\operatorname{tr}(A\wedge A\wedge A)\right) \\
  &= -\frac{1}{8\pi^2}\operatorname{tr}\left(A\wedge\mathrm{d} A + \frac{2}{3}A\wedge A\wedge A\right).
\end{aligned}
$$

下面直接微分验证：因 $A$ 为 1-形式、$\mathrm{d} A$ 为 2-形式，由 Leibniz 律得 $\mathrm{d}(A\wedge\mathrm{d} A) = \mathrm{d} A\wedge\mathrm{d} A$，且

$$
\mathrm{d}(A\wedge A\wedge A) = (\mathrm{d} A)\wedge A\wedge A - A\wedge(\mathrm{d} A)\wedge A + A\wedge A\wedge\mathrm{d} A.
$$

利用矩阵迹的循环对称性（对 1-形式跨过 3-形式需附因子 $(-1)^{1\cdot 3} = -1$）：

$$
\begin{aligned}
\operatorname{tr}\bigl(A\wedge(\mathrm{d} A)\wedge A\bigr) &= -\operatorname{tr}\bigl((\mathrm{d} A)\wedge A\wedge A\bigr), \\
  \operatorname{tr}\bigl(A\wedge A\wedge\mathrm{d} A\bigr) &= \operatorname{tr}\bigl((\mathrm{d} A)\wedge A\wedge A\bigr),
\end{aligned}
$$

故 $\operatorname{tr}\bigl(\mathrm{d}(A\wedge A\wedge A)\bigr) = 3\operatorname{tr}\bigl((\mathrm{d} A)\wedge A\wedge A\bigr)$。由此得

$$
\mathrm{d}\left(\operatorname{tr}\bigl(A\wedge\mathrm{d} A + \frac{2}{3}A\wedge A\wedge A\bigr)\right)
  = \operatorname{tr}\bigl(\mathrm{d} A\wedge\mathrm{d} A + 2(\mathrm{d} A)\wedge A\wedge A\bigr).
$$

另一方面，$F_A\wedge F_A = (\mathrm{d} A + A\wedge A)\wedge(\mathrm{d} A + A\wedge A) = \mathrm{d} A\wedge\mathrm{d} A + \mathrm{d} A\wedge A\wedge A + A\wedge A\wedge\mathrm{d} A + A\wedge A\wedge A\wedge A$。再由循环对称性，$\operatorname{tr}(A\wedge A\wedge\mathrm{d} A) = \operatorname{tr}(\mathrm{d} A\wedge A\wedge A)$，且 $\operatorname{tr}(A^{\wedge 4}) = (-1)^{1\cdot 3}\operatorname{tr}(A^{\wedge 4}) = -\operatorname{tr}(A^{\wedge 4}) = 0$。于是 $\operatorname{tr}(F_A\wedge F_A) = \operatorname{tr}(\mathrm{d} A\wedge\mathrm{d} A + 2\mathrm{d} A\wedge A\wedge A)$，乘以 $-\frac{1}{8\pi^2}$ 即证 $\mathrm{d}\,\mathrm{CS}(A) = -\frac{1}{8\pi^2}\operatorname{tr}(F_A\wedge F_A) = -c_2(A)$。

**16.4.** (a) 任一复流形 $M$ 均典范可定向（$w_1(TM)=0$），且其 Stiefel–Whitney 类与 Chern 类满足基本关系：对任意复向量丛 $E$，其底层实丛 $E_{{\mathbb{R}}}$ 的偶 Stiefel–Whitney 类恰为 Chern 类的模 2 约化，$w_{2k}(E_{{\mathbb{R}}}) \equiv c_k(E) \pmod 2$（由分裂原理与复线丛情形 $w_2(L_{{\mathbb{R}}}) \equiv e(L_{{\mathbb{R}}}) = c_1(L)\pmod 2$ 即得）。对 $M = {\mathbb{CP}}^n$，由命题 16.6 有 $c_1(T{\mathbb{CP}}^n) = (n+1)h \in H^2({\mathbb{CP}}^n;{\mathbb{Z}})$，模 2 约化得

$$
w_2(T{\mathbb{CP}}^n) = (n+1)\bar h \in H^2({\mathbb{CP}}^n;{\mathbb{Z}}/2),
$$

其中 $\bar h \neq 0$ 为 $H^2({\mathbb{CP}}^n;{\mathbb{Z}}/2)\cong{\mathbb{Z}}/2$ 的生成元。因此

$$
{\mathbb{CP}}^n\text{ 允许 }\mathrm{Spin}\text{ 结构}
  \iff w_2(T{\mathbb{CP}}^n) = 0
  \iff n+1\text{ 为偶数}
  \iff n\text{ 为奇数}.
$$

另一方面，$\mathrm{Spin}^c$ 结构的充要条件是 $w_2(T{\mathbb{CP}}^n)$ 存在整系数提升 $c\in H^2({\mathbb{CP}}^n;{\mathbb{Z}})$；既然 $w_2(T{\mathbb{CP}}^n)$ 正是整类 $c_1(T{\mathbb{CP}}^n)=(n+1)h$ 的模 2 约化，故对一切 $n\ge 1$，${\mathbb{CP}}^n$ 恒允许 $\mathrm{Spin}^c$ 结构。

(b) 由例 16.9，在 $({\mathbb{Z}}/2)[\alpha]/(\alpha^{n+1})$ 中 $w(T{\mathbb{RP}}^n) = (1+\alpha)^{n+1}$：

- $n=2$：$w(T{\mathbb{RP}}^2) = (1+\alpha)^3 = 1 + \alpha + \alpha^2$。$w_1 = \alpha \neq 0$，不可定向，故亦非 $\mathrm{Spin}$。
- $n=3$：$w(T{\mathbb{RP}}^3) = (1+\alpha)^4 = 1$（因 $\alpha^4=0$）。$w_1 = 0$ 且 $w_2 = 0$，可定向且允许 $\mathrm{Spin}$ 结构（事实上 ${\mathbb{RP}}^3\cong\mathrm{SO}(3)$ 可平行化）。
- $n=4$：$w(T{\mathbb{RP}}^4) = (1+\alpha)^5 = 1 + \alpha + \alpha^4$。$w_1 = \alpha \neq 0$，不可定向，故非 $\mathrm{Spin}$。
- $n=5$：$w(T{\mathbb{RP}}^5) = (1+\alpha)^6 = 1 + \alpha^2 + \alpha^4$。$w_1 = 0$ 但 $w_2 = \alpha^2 \neq 0$，故可定向但不允许 $\mathrm{Spin}$ 结构。

**16.5.** 设非零旋量 $\psi\in\Gamma(M,\mathbb{S})$ 满足 $D\psi = \lambda\psi$（因 $D$ 自伴，故 $\lambda\in{\mathbb{R}}$）。取实常数 $a = \frac{\lambda}{n}$，定义修正联络 $\tilde\nabla_X\psi \coloneqq \nabla^{\mathbb{S}}_X\psi + a\, X\cdot\psi$。在任意点的标准正交标架 $\{e_1,\dots,e_n\}$ 下逐点计算 $\|\tilde\nabla\psi\|^2$：

$$
\|\tilde\nabla\psi\|^2
  = \sum_{i=1}^n \bigl\|\nabla^{\mathbb{S}}_{e_i}\psi + a\,e_i\cdot\psi\bigr\|^2
  = \|\nabla^{\mathbb{S}}\psi\|^2 + 2a\,\Re\sum_{i=1}^n \langle \nabla^{\mathbb{S}}_{e_i}\psi, e_i\cdot\psi\rangle + a^2\sum_{i=1}^n \|e_i\cdot\psi\|^2.
$$

利用 Clifford 乘法的反自伴性 $\langle u, e_i\cdot v\rangle = -\langle e_i\cdot u, v\rangle$ 与 $e_i^2 = -1$：

$$
\begin{aligned}
\sum_{i=1}^n \langle \nabla^{\mathbb{S}}_{e_i}\psi, e_i\cdot\psi\rangle
  &= -\sum_{i=1}^n \langle e_i\cdot\nabla^{\mathbb{S}}_{e_i}\psi, \psi\rangle = -\langle D\psi, \psi\rangle = -\lambda\|\psi\|^2, \\
  \sum_{i=1}^n \|e_i\cdot\psi\|^2
  &= -\sum_{i=1}^n \langle e_i^2\cdot\psi, \psi\rangle = n\|\psi\|^2.
\end{aligned}
$$

代回并置 $a = \frac{\lambda}{n}$ 得

$$
0 \le \|\tilde\nabla\psi\|^2
    = \|\nabla^{\mathbb{S}}\psi\|^2 - 2\frac{\lambda^2}{n}\|\psi\|^2 + n\frac{\lambda^2}{n^2}\|\psi\|^2
    = \|\nabla^{\mathbb{S}}\psi\|^2 - \frac{\lambda^2}{n}\|\psi\|^2,
$$

即 $\|\nabla^{\mathbb{S}}\psi\|^2 \ge \frac{\lambda^2}{n}\|\psi\|^2$。结合 Lichnerowicz–Weitzenböck 公式（定理 16.18）的积分形式与 $\operatorname{Scal}\ge\kappa_0$：

$$
\begin{aligned}
\lambda^2\int_M\|\psi\|^2\,\mathrm{d}\operatorname{Vol}
  &= \int_M\|D\psi\|^2\,\mathrm{d}\operatorname{Vol} \\
  &= \int_M\left(\|\nabla^{\mathbb{S}}\psi\|^2
     + \frac{1}{4}\operatorname{Scal}\,\|\psi\|^2\right)\mathrm{d}\operatorname{Vol} \\
  &\ge \left(\frac{\lambda^2}{n} + \frac{\kappa_0}{4}\right)
       \int_M\|\psi\|^2\,\mathrm{d}\operatorname{Vol}.
\end{aligned}
$$

因 $\psi\not\equiv 0$，消去正积分 $\int_M\|\psi\|^2\,\mathrm{d}\operatorname{Vol}$ 并移项得 $\frac{n-1}{n}\lambda^2 \ge \frac{\kappa_0}{4}$，即

$$
\lambda^2 \ge \frac{n}{4(n-1)}\kappa_0.
$$

对单位圆球面 $S^n$，截面曲率恒为 $+1$，故标量曲率 $\operatorname{Scal} = \kappa_0 = n(n-1)$，代入立得 $\lambda^2 \ge \frac{n}{4(n-1)}\cdot n(n-1) = \frac{n^2}{4}$，即 $|\lambda|\ge \frac{n}{2}$（等号由满足 $\tilde\nabla\psi = 0$ 的 Killing 旋量精确取到）。

**16.6.** 在四维复 Weyl 表示中，取分块矩阵 $\gamma_k = \begin{pmatrix} 0 & i\sigma_k \\ i\sigma_k & 0 \end{pmatrix}$（$k=1,2,3$）与 $\gamma_4 = \begin{pmatrix} 0 & I_2 \\ -I_2 & 0 \end{pmatrix}$，手征算子 $\Gamma = -\gamma_1\gamma_2\gamma_3\gamma_4 = \mathrm{diag}(1,1,-1,-1)$。在二维平坦环面 $T^2=({\mathbb{R}}/2\pi{\mathbb{Z}})^2$ 上，周期 $(0,0)$ 与反周期 $(\frac{1}{2},\frac{1}{2})$ 旋量场按 Fourier 基 $e^{i(k_1 x + k_2 y)}$（$k_j = n_j + a_j$，$n_j\in{\mathbb{Z}}$）展开，Dirac 算子 $D = i\sigma_1\partial_x + i\sigma_2\partial_y$ 化为分块对角化的 $2\times 2$ 矩阵 $D_{\mathbf{k}} = -k_1\sigma_1 - k_2\sigma_2$。

```python
import numpy as np

s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
I4 = np.eye(4, dtype=complex)

# (a) 构造四维欧氏 Cl4 的手征矩阵表示与手征算子
gam = [
    np.block([[Z2, 1j*s1], [1j*s1, Z2]]),
    np.block([[Z2, 1j*s2], [1j*s2, Z2]]),
    np.block([[Z2, 1j*s3], [1j*s3, Z2]]),
    np.block([[Z2, I2],    [-I2,   Z2]]),
]
ac_err = max(
    np.linalg.norm(gam[i]@gam[j] + gam[j]@gam[i] + 2*(i==j)*I4)
    for i in range(4) for j in range(4)
)
Gamma = -(gam[0] @ gam[1] @ gam[2] @ gam[3])
g2_err = np.linalg.norm(Gamma @ Gamma - I4)
print(f"Cl4 err={ac_err:.2e}, Gamma diag={np.diag(Gamma).real}")
print(f"||Gamma^2 - I4||={g2_err:.2e}")

# (b) 验证 Spin(4) -> SO(4) 二重覆叠与 4pi 周期
def spin_rot12(th):
    return np.cos(0.5*th)*I4 + np.sin(0.5*th)*(gam[0] @ gam[1])

def lam_so4(s):
    R = np.zeros((4, 4))
    for j in range(4):
        sv = s @ gam[j] @ s.conj().T
        for i in range(4):
            R[i, j] = (np.trace(gam[i].conj().T @ sv)/4.0).real
    return R

s2pi = spin_rot12(2.0 * np.pi)
lam_err = np.linalg.norm(lam_so4(s2pi) - np.eye(4))
print(f"||s(2pi)+I4||={np.linalg.norm(s2pi + I4):.2e}")
print(f"||lam(2pi)-I4||={lam_err:.2e}")

# (c) 平坦环面两种 Spin 结构下的 Dirac 谱与平方恒等式
specs = [("periodic", (0.0, 0.0)), ("anti-per", (0.5, 0.5))]
for tag, sh in specs:
    eigs, d2_err = [], 0.0
    for n1 in range(-4, 5):
        for n2 in range(-4, 5):
            k1, k2 = n1 + sh[0], n2 + sh[1]
            Dk = -k1*s1 - k2*s2
            eigs.extend(np.linalg.eigvalsh(Dk).tolist())
            diff = np.linalg.norm(Dk@Dk - (k1**2 + k2**2)*I2)
            d2_err = max(d2_err, diff)
    eigs.sort(key=lambda x: (abs(x), x))
    n0 = sum(abs(x) < 1e-12 for x in eigs)
    sm6 = [round(x, 4) + 0.0 for x in eigs[:6]]
    print(f"T2 {tag}: ker={n0} sm6={sm6} err={d2_err:.2e}")
```

**实测输出与解读**：

- 四维 $\operatorname{C\ell}_4$ 反对易关系最大误差为 $0.00\times 10^0$，手征算子 $\Gamma = \mathrm{diag}(+1,+1,-1,-1)$ 将 ${\mathbb{C}}^4$ 分解为正负手征旋量 $\Delta_4^+\oplus\Delta_4^-$，满足 $\|\Gamma^2 - I_4\| = 0.00\times 10^0$。
- 在 $(e_1,e_2)$ 平面旋转 $2\pi$ 后，Spin 群元满足 $\|s(2\pi)+I_4\| = 2.45\times 10^{-16}$（即 $s(2\pi)=-I_4$，需旋转 $4\pi$ 才复原），但它在 $\mathrm{SO}(4)$ 中的投影满足 $\|\lambda(s(2\pi))-I_4\| = 3.46\times 10^{-16}$（复原为单位旋转），且 $\lambda(s(\frac{\pi}{2}))$ 的前 $2\times 2$ 块为标准 $90^\circ$ 旋转矩阵 $\begin{pmatrix}0&-1\\1&0\end{pmatrix}$。
- 在平坦 $T^2$ 上标量曲率恒为零，全部模态精确满足 $D_{\mathbf{k}}^2 = (k_1^2+k_2^2)I_2$，误差为 $0.00\times 10^0$，直接验证了 $D^2 = -\Delta$。由于 Dirac 算子的谱 $\lambda = \pm\sqrt{k_1^2+k_2^2}$ 关于零点对称且向正负无穷双向无界，并不存在代数值意义上的最低特征值，因此程序按 $(|\lambda|,\lambda)$ 升序提取绝对值最小的 6 个特征值。周期 $\mathrm{Spin}$ 结构 $(0,0)$ 在 $\mathbf{k}=(0,0)$ 处具有 2 维零空间，由正负手征常值旋量张成，输出 `sm6=[0.0, 0.0, -1.0, -1.0, -1.0, -1.0]`，其中 4 个 $-1$ 来自 $|\mathbf{k}|=1$ 处 8 个模态中的负特征值；反周期 $\mathrm{Spin}$ 结构 $(\frac{1}{2},\frac{1}{2})$ 的零模维数为 $0$，最小模长特征值为 $\pm\frac{\sqrt{2}}{2}\approx\pm 0.7071$ 且正负各四重，输出 `sm6=[-0.7071, -0.7071, -0.7071, -0.7071, 0.7071, 0.7071]`。这一对比直观展示了同一黎曼流形的不同 $\mathrm{Spin}$ 结构会诱导出截然不同的 Dirac 谱。

## 第 17 章\quadHodge 理论与 Morse 理论

**17.1.** (1) 当 $n=3$ 时，由命题 17.2(1) 查偶置换 $(1,2,3)$ 得：

$$
\begin{aligned}
*1 &= e^1\wedge e^2\wedge e^3, &
  *(e^1\wedge e^2\wedge e^3) &= 1, \\
  *e^1 &= e^2\wedge e^3, &
  *e^2 &= e^3\wedge e^1, &
  *e^3 &= e^1\wedge e^2, \\
  *(e^2\wedge e^3) &= e^1, &
  *(e^3\wedge e^1) &= e^2, &
  *(e^1\wedge e^2) &= e^3.
\end{aligned}
$$

对一般定向 $n$ 维流形上的 $1$-形式 $\alpha$ 与向量场 $X=\alpha^\sharp$，有 $\iota_X(\mathrm{d}\operatorname{Vol}) = *\alpha$（在正交标架 $\{e_i\}$ 及对偶 $\{e^i\}$ 下，$\alpha=\sum \alpha_i e^i$，$X=\sum \alpha_i e_i$，验证 $\iota_{e_i}(e^1\wedge\cdots\wedge e^n)=(-1)^{i-1}e^1\wedge\cdots\widehat{e^i}\cdots\wedge e^n = *e^i$ 即得）。按散度的 Cartan 定义 $\mathrm{d}(\iota_X\mathrm{d}\operatorname{Vol}) = (\operatorname{div} X)\,\mathrm{d}\operatorname{Vol}$，代入式 (17.2)（$k=1$ 时符号 $(-1)^{2n+1}=-1$）：

$$
\mathrm{d}^*\alpha = -*\mathrm{d} *\alpha = -*\mathrm{d}(\iota_X\mathrm{d}\operatorname{Vol}) = -*((\operatorname{div} X)\,\mathrm{d}\operatorname{Vol}) = -\operatorname{div}(X).
$$

特别取 $\alpha = \mathrm{d} f$（其对偶向量场为 $\operatorname{grad} f$），因 $\mathrm{d}^*|_{\Omega^0}=0$，立得 $\Delta f = \mathrm{d}^*\mathrm{d} f = -\operatorname{div}(\operatorname{grad} f)$。

(2) 设 $f\in\mathcal{H}^0(M)$。因 $M$ 闭定向，由引理 17.5(1) 得 $\Delta f = 0 \iff \mathrm{d} f = 0$。因 $M$ 连通，微分为零的光滑函数必为常数，故 $\mathcal{H}^0(M)={\mathbb{R}}\cdot 1$，维数 $b_0(M)=1$。再由推论 17.7(2) 的分析 Poincaré 对偶，$b_n(M)=b_0(M)=1$（对应 $\mathcal{H}^n(M)={\mathbb{R}}\cdot\mathrm{d}\operatorname{Vol}$）。

**17.2.** 求偏导得 $\partial_\theta f = -\sin\theta$，$\partial_\phi f = -\sin\phi$。在 $({\mathbb{R}}/2\pi{\mathbb{Z}})^2$ 上令 $\mathrm{d} f=0$，得 $\theta,\phi\in\{0,\pi\}$，共有 $4$ 个临界点：

$$
p_1=(\pi,\pi),\quad p_2=(\pi,0),\quad p_3=(0,\pi),\quad p_4=(0,0).
$$

在任意点处 Hessian 矩阵为对角阵 $H(\theta,\phi)=\mathrm{diag}(-\cos\theta,-\cos\phi)$。逐点计算：

- $p_1=(\pi,\pi)$：$f=-2$，$H=\mathrm{diag}(+1,+1)$，非退化，$\lambda(p_1)=0$；
- $p_2=(\pi,0)$：$f=0$，$H=\mathrm{diag}(+1,-1)$，非退化，$\lambda(p_2)=1$；
- $p_3=(0,\pi)$：$f=0$，$H=\mathrm{diag}(-1,+1)$，非退化，$\lambda(p_3)=1$；
- $p_4=(0,0)$：$f=+2$，$H=\mathrm{diag}(-1,-1)$，非退化，$\lambda(p_4)=2$。

所有临界点均非退化，故 $f$ 是 Morse 函数，临界点计数 $(c_0,c_1,c_2)=(1,2,1)$。由例 17.8 知 $T^2$ 的 Betti 数为 $(b_0,b_1,b_2)=(1,2,1)$。检验强 Morse 不等式：

$$
\begin{aligned}
k=0:\quad & c_0 = 1 \ge 1 = b_0; \\
  k=1:\quad & c_1 - c_0 = 2 - 1 = 1 \ge 1 = b_1 - b_0; \\
  k=2:\quad & c_2 - c_1 + c_0 = 1 - 2 + 1 = 0 = b_2 - b_1 + b_0 = \chi(T^2).
\end{aligned}
$$

每项均取等号，故 $f$ 是 $T^2$ 上的完美 Morse 函数。

**17.3.** (1) 设 $\alpha = h + \mathrm{d}\mu + \mathrm{d}^*\nu$ 为定理 17.6 给出的正交分解（$h=H\alpha$）。若 $\mathrm{d}\alpha=0$，则因 $\mathrm{d} h=0$ 且 $\mathrm{d}^2\mu=0$，有 $\mathrm{d}(\mathrm{d}^*\nu)=0$，从而

$$
\|\mathrm{d}^*\nu\|_{L^2}^2 = \langle\mathrm{d}^*\nu,\mathrm{d}^*\nu\rangle_{L^2}
  = \langle\mathrm{d}\mathrm{d}^*\nu,\nu\rangle_{L^2} = 0
  \implies \mathrm{d}^*\nu = 0,
$$

故 $\alpha = H\alpha + \mathrm{d}\mu$。对偶地，若 $\mathrm{d}^*\alpha=0$，则由 $\mathrm{d}^*h=0$ 与 $(\mathrm{d}^*)^2\nu=0$ 得 $\mathrm{d}^*(\mathrm{d}\mu)=0$，于是 $\|\mathrm{d}\mu\|_{L^2}^2 = \langle\mathrm{d}^*\mathrm{d}\mu,\mu\rangle_{L^2}=0 \implies \mathrm{d}\mu=0$，故 $\alpha = H\alpha + \mathrm{d}^*\nu$。

(2) 上同调类 $[\alpha]$ 中的任意闭形式皆形如 $\omega = H\alpha + \mathrm{d}\eta$（$\eta\in\Omega^{k-1}(M)$）。因 $H\alpha\in\mathcal{H}^k(M)$ 与 $\mathrm{d}\eta\in\mathrm{d}\Omega^{k-1}(M)$ 在 $L^2$ 中正交，由勾股定理得

$$
E(\omega) = \|H\alpha + \mathrm{d}\eta\|_{L^2}^2
  = \|H\alpha\|_{L^2}^2 + \|\mathrm{d}\eta\|_{L^2}^2
  \ge \|H\alpha\|_{L^2}^2 = E(H\alpha).
$$

等号成立当且仅当 $\|\mathrm{d}\eta\|_{L^2}=0$，即 $\mathrm{d}\eta=0$、$\omega = H\alpha$。因此 $H\alpha$ 是 $E$ 在 $[\alpha]$ 上的严格唯一全局极小值点。

**17.4.** 记全部临界点的指标集合为 $\Lambda \coloneqq \{\lambda(p)\mid p\in\operatorname{Crit}(f)\}\subset{\mathbb{Z}}$。空隙条件等价于：若 $k\in\Lambda$，则 $k-1\notin\Lambda$ 且 $k+1\notin\Lambda$。按定理 17.20 证明中的记号，取分离临界值的过滤 $\emptyset=M_0\subset M_1\subset\cdots\subset M_\nu=M$。因 $H_k(M_i,M_{i-1};\mathbb{F}) \cong \bigoplus_{p\in\operatorname{Crit}_i} H_k(D^{\lambda(p)},\partial D^{\lambda(p)};\mathbb{F})$，故每当 $k\notin\Lambda$ 时必有 $H_k(M_i,M_{i-1};\mathbb{F})=0$。

对 $i=0,1,\dots,\nu$ 归纳证明两条命题：

1. $(A_i)$：对所有 $k\notin\Lambda$，有 $H_k(M_i;\mathbb{F})=0$；
2. $(B_i)$：对所有 $k\ge 0$，连接同态 $\partial\colon H_k(M_i,M_{i-1};\mathbb{F})\to H_{k-1}(M_{i-1};\mathbb{F})$ 为零映射（$i\ge 1$）。

当 $i=0$ 时 $M_0=\emptyset$，$(A_0)$ 平凡成立。设 $i\ge 1$ 且 $(A_{i-1})$ 成立。先证 $(B_i)$：若 $k\notin\Lambda$，则定义域 $H_k(M_i,M_{i-1};\mathbb{F})=0$，故 $\partial=0$；若 $k\in\Lambda$，由空隙条件知 $k-1\notin\Lambda$，再由归纳假设 $(A_{i-1})$ 知值域 $H_{k-1}(M_{i-1};\mathbb{F})=0$，故 $\partial$ 仍为零。这就证明了 $(B_i)$。

既然所有连接同态均为零，偶 $(M_i,M_{i-1})$ 的长正合列断裂为短正合列：

$$
0 \longrightarrow H_k(M_{i-1};\mathbb{F})
    \longrightarrow H_k(M_i;\mathbb{F})
    \longrightarrow H_k(M_i,M_{i-1};\mathbb{F})
    \longrightarrow 0.
$$

当 $k\notin\Lambda$ 时右端为零，结合 $(A_{i-1})$ 得 $H_k(M_i;\mathbb{F})\cong H_k(M_{i-1};\mathbb{F})=0$，即证 $(A_i)$，完成归纳。同时上述短正合列给出精确的维数可加性

$$
P_{M_i,\mathbb{F}}(t) = P_{M_{i-1},\mathbb{F}}(t) + P_{M_i,M_{i-1},\mathbb{F}}(t).
$$

对 $i=1,\dots,\nu$ 求和即得 $P_{M,\mathbb{F}}(t) = \sum_{i=1}^\nu P_{M_i,M_{i-1},\mathbb{F}}(t) = P_f(t)$，故 $f$ 是 $\mathbb{F}$-完美 Morse 函数。

**17.5.** (1) 用仿射坐标图卡 $U_k = \{[x_0:\cdots:x_n]\in{\mathbb{RP}}^n \mid x_k\neq 0\}$（$k=0,\dots,n$）覆盖 ${\mathbb{RP}}^n$，取局部坐标 $u_j = x_j/x_k$（$j\neq k$）。在 $U_k$ 上，

$$
f|_{U_k}(u) = \frac{\lambda_k + \sum_{j\neq k}\lambda_j u_j^2}{1 + \sum_{j\neq k} u_j^2}.
$$

对 $u_m$（$m\neq k$）求偏导：

$$
\frac{\partial f}{\partial u_m}
  = \frac{2u_m\bigl(\lambda_m - f(u)\bigr)}{1+\sum_{j\neq k} u_j^2}.
$$

故临界点条件为对所有 $m\neq k$ 有 $u_m=0$ 或 $\lambda_m=f(u)$。若存在两个不同指标 $m_1\neq m_2$ 使 $u_{m_1},u_{m_2}\neq 0$，则得 $\lambda_{m_1}=f(u)=\lambda_{m_2}$，与 $\lambda_j$ 互异矛盾；若恰有一个 $u_m\neq 0$，则 $f(u)=\frac{\lambda_k+\lambda_m u_m^2}{1+u_m^2}$ 严格介于 $\lambda_k$ 与 $\lambda_m$ 之间，不可能等于 $\lambda_m$，仍矛盾。因此 $f$ 在 $U_k$ 中仅有唯一临界点 $p_k$（对应 $u=0$，即第 $k$ 个标准基向量张成的直线 $[e_k]$）。

在 $p_k$ 附近作 Taylor 展开：

$$
f|_{U_k}(u) = \lambda_k + \sum_{j\neq k}(\lambda_j - \lambda_k)u_j^2 + O(|u|^4).
$$

由此读出 Hessian 为对角阵 $\mathrm{diag}\bigl(2(\lambda_j-\lambda_k)\bigr)_{j\neq k}$。因 $\lambda_0<\lambda_1<\cdots<\lambda_n$，该阵非退化，且恰当 $j<k$ 时 $\lambda_j-\lambda_k<0$，故 $\lambda(p_k)=k$（$k=0,1,\dots,n$）。因此 $f$ 是 Morse 函数，且 $P_f(t) = \sum_{k=0}^n t^k$。

(2) 回顾第 10 章实射影空间的同调群：

$$
P_{{\mathbb{RP}}^n,\mathbb{F}_2}(t) = 1 + t + t^2 + \cdots + t^n,
  \qquad
  P_{{\mathbb{RP}}^n,{\mathbb{Q}}}(t) = \begin{cases}
    1, & n\text{ 为偶数}, \\
    1 + t^n, & n\text{ 为奇数}.
  \end{cases}
$$

可见在 $\mathbb{F}_2$ 系数下 $P_f(t) = P_{{\mathbb{RP}}^n,\mathbb{F}_2}(t)$，故 $f$ 是 $\mathbb{F}_2$-完美 Morse 函数。然而在 ${\mathbb{Q}}$ 系数下，当 $n\ge 2$ 时 $P_f(t) > P_{{\mathbb{RP}}^n,{\mathbb{Q}}}(t)$，故不完美；精确差值为：

- 当 $n=2m$ 为偶数时：
  
$$
P_f(t) - P_{{\mathbb{RP}}^{2m},{\mathbb{Q}}}(t) = t + t^2 + \cdots + t^{2m}
    = (1+t)\bigl(t + t^3 + \cdots + t^{2m-1}\bigr),
$$

  即 $Q(t) = \sum_{r=0}^{m-1} t^{2r+1}$。
- 当 $n=2m+1$ 为奇数时：
  
$$
P_f(t) - P_{{\mathbb{RP}}^{2m+1},{\mathbb{Q}}}(t) = t + t^2 + \cdots + t^{2m}
    = (1+t)\bigl(t + t^3 + \cdots + t^{2m-1}\bigr),
$$

  仍有 $Q(t) = \sum_{r=0}^{m-1} t^{2r+1}$。

所有 $Q(t)$ 均具有非负整系数，清晰印证了定理 17.20 的多项式形式，也直观展示了为何 Morse 复形中 ${\mathbb{Z}}$-系数附着度为 $\pm 2$ 的胞腔边界在 $\mathbb{F}_2$ 上归零而在 ${\mathbb{Q}}$ 上两两抵消。

**17.6.** 将 $K\times K$ 周期网格上的 $K^2$ 个顶点编为 $v=iK+j$，$2K^2$ 条有向边分为水平边 $e_h(i,j)=v$（由 $(i,j)$ 至 $(i,j+1)$）与竖直边 $e_v(i,j)=K^2+v$（由 $(i,j)$ 至 $(i+1,j)$），$K^2$ 个方格面取逆时针边界。完整自包含 Python 代码如下：

```python
import numpy as np

K = 12
nV, nE, nF = K*K, 2*K*K, K*K
D0 = np.zeros((nE, nV))
D1 = np.zeros((nF, nE))
for i in range(K):
    for j in range(K):
        v = i*K + j
        eh, ev = v, K*K + v
        vr = i*K + (j+1)%K
        vu = ((i+1)%K)*K + j
        D0[eh, vr], D0[eh, v] = 1.0, -1.0
        D0[ev, vu], D0[ev, v] = 1.0, -1.0
        eh_u = ((i+1)%K)*K + j
        ev_r = K*K + i*K + (j+1)%K
        D1[v, eh], D1[v, ev_r] = 1.0, 1.0
        D1[v, eh_u], D1[v, ev] = -1.0, -1.0

L1 = D0 @ D0.T + D1.T @ D1
evals = np.linalg.eigvalsh(L1)
b1 = int(np.sum(evals < 1e-10))
rng = np.random.default_rng(42)
om = rng.standard_normal(nE)
f, _, _, _ = np.linalg.lstsq(D0, om, rcond=None)
b, _, _, _ = np.linalg.lstsq(D1.T, om, rcond=None)
ex, co = D0 @ f, D1.T @ b
ha = om - ex - co
print(f'||D1 D0||={np.linalg.norm(D1 @ D0):.1e}, b1={b1}')
print(f'||L1 h||={np.linalg.norm(L1 @ ha):.2e}')
print(f'<h,df>={np.dot(ha,ex):.2e}')
print(f'<h,d*b>={np.dot(ha,co):.2e}')
print(f'<df,d*b>={np.dot(ex,co):.2e}')
p_err = abs(np.dot(om, om) - np.dot(ha, ha)
            - np.dot(ex, ex) - np.dot(co, co))
print(f'Pythagoras err={p_err:.2e}')
```

实测运行输出：

- 计算得到 $\|D_1D_0\|=0$。最小的五个特征值中有两个为零，其余三个均约为 $0.267949$，故 $b_1=2$，与环面上调和 $1$-形式空间的维数一致。
- 调和性与三项正交检验：`||L1 h|| = 2.37e-13`，三对内积分别为 $\langle h,\mathrm{d} f\rangle = 3.44\times 10^{-14}$、$\langle h,\mathrm{d}^*\beta\rangle = -3.28\times 10^{-15}$、$\langle\mathrm{d} f,\mathrm{d}^*\beta\rangle = 3.77\times 10^{-15}$，且勾股能量误差为 $9.95\times 10^{-14}$（三分量范数分别为 $\|h\|=0.6016$、$\|\mathrm{d} f\|=11.2786$、$\|\mathrm{d}^*\beta\|=10.9203$）。这在离散组合层面上完整实现了定理 17.6 的三项正交直和。

## 第 18 章\quad复流形、Kähler 几何与 Calabi–Yau 流形

**18.1.** (1) 在 ${\mathbb{C}}^{2n}$ 上构造可逆分块矩阵 $P \coloneqq \begin{pmatrix}I_n & I_n\\ -iI_n & iI_n\end{pmatrix}$，其逆为 $P^{-1} = \frac{1}{2}\begin{pmatrix}I_n & iI_n\\ I_n & -iI_n\end{pmatrix}$。直接作分块矩阵乘法：

$$
\begin{aligned}
P^{-1}\begin{pmatrix}A & -B\\ B & A\end{pmatrix}P
  &= \frac{1}{2}\begin{pmatrix}A+iB & -B+iA\\ A-iB & -B-iA\end{pmatrix}
     \begin{pmatrix}I_n & I_n\\ -iI_n & iI_n\end{pmatrix} \\
  &= \begin{pmatrix}A+iB & 0\\ 0 & A-iB\end{pmatrix}.
\end{aligned}
$$

两边取行列式得

$$
\det\begin{pmatrix}A & -B\\ B & A\end{pmatrix}
  = \det(A+iB)\det(A-iB)
  = \det(A+iB)\overline{\det(A+iB)}
  = |\det(A+iB)|^2 > 0.
$$

对任意殆复流形 $(M^{2n},J)$，局部可选取实标架 $\{e_1,Je_1,\dots,e_n,Je_n\}$。把两组标架都依次重排为先列 $e_j$、再列 $Je_j$，过渡矩阵的行列式不变，而矩阵必形如 $\begin{pmatrix}A&-B\\ B&A\end{pmatrix}$（因与 $J_0$ 交换），行列式恒正。由此在全流形上拼出一致定向，故殆复流形典范可定向。

(2) 设 $\dim_{\mathbb{C}} M = 1$（实维数 $2$）。基本 $(1,1)$-形式 $\omega\in\Omega^2(M)$ 是一个实 $2$-形式，其外微分 $\mathrm{d}\omega\in\Omega^3(M)$。因 $\dim_{\mathbb{R}} M=2$，一切 $3$-形式恒为零（$\Omega^3(M)=0$），故 $\mathrm{d}\omega\equiv 0$ 自动成立，任意 Hermite 度规皆为 Kähler 度规。

**18.2.** (a) **复射影空间 ${\mathbb{CP}}^n$**：由第 17.3 节 ${\mathbb{CP}}^n$ 上的完美 Morse 函数知其 Betti 数为 $b_{2k}=1$（$0\le k\le n$），$b_{2k+1}=0$。在紧 Kähler 流形上 $h^{p,p}\ge 1$ 且 $b_{2k}=\sum_{p+q=2k}h^{p,q}=1$，故必有

$$
h^{p,q}({\mathbb{CP}}^n) = \begin{cases}
    1, & p=q\in\{0,1,\dots,n\}, \\
    0, & p\neq q.
  \end{cases}
$$

对称性 $h^{p,q}=h^{q,p}=h^{n-p,n-q}$ 与 $\sum_{p+q=k}h^{p,q}=b_k$ 显然全满足。

(b) **复 $n$-环面 $T_{\mathbb{C}}^n = {\mathbb{C}}^n/\Lambda$**：赋标准平坦 Kähler 度规后，同第 17.1 节环面上的 Fourier 分析知，全体调和 $(p,q)$-形式恰由常系数基底 $\mathrm{d} z^{i_1}\wedge\cdots\wedge\mathrm{d} z^{i_p}\wedge\mathrm{d}\bar z^{j_1}\wedge\cdots\wedge\mathrm{d}\bar z^{j_q}$ 张成，因此

$$
h^{p,q}({\mathbb{C}}^n/\Lambda) = \binom{n}{p}\binom{n}{q},
  \qquad 0\le p,q\le n.
$$

检验：$h^{p,q}=h^{q,p}$ 与 $\binom{n}{n-p}\binom{n}{n-q}=\binom{n}{p}\binom{n}{q}$ 均成立，且由 Vandermonde 恒等式 $\sum_{p+q=k}\binom{n}{p}\binom{n}{q} = \binom{2n}{k} = b_k(T^{2n})$。

(c) **乘积曲面 ${\mathbb{CP}}^1\times{\mathbb{CP}}^1$**：由 Künneth 公式与 ${\mathbb{CP}}^1$ 的 $(h^{0,0},h^{1,1})=(1,1)$，逐项配对得 $h^{p,q}({\mathbb{CP}}^1\times{\mathbb{CP}}^1) = \sum_{p_1+p_2=p,\,q_1+q_2=q} h^{p_1,q_1}({\mathbb{CP}}^1)h^{p_2,q_2}({\mathbb{CP}}^1)$：

$$
h^{0,0}=1,\quad h^{1,0}=h^{0,1}=0,\quad
  h^{2,0}=h^{0,2}=0,\quad h^{1,1}=2,\quad
  h^{2,1}=h^{1,2}=0,\quad h^{2,2}=1.
$$

Hodge 菱形由上至下为 $1$；$0,0$；$0,2,0$；$0,0$；$1$，关于水平与竖直中轴均严格对称，且各行和给出 $(b_0,b_1,b_2,b_3,b_4)=(1,0,2,0,1)$。

**18.3.** 因 $X$ 是 Killing 场，其流 $\phi_t$ 为定向保持等距同胚（$\phi_t^* g=g$ 且 $\phi_t^*\mathrm{d}\operatorname{Vol}=\mathrm{d}\operatorname{Vol}$），故 $\phi_t^*$ 与外微分 $\mathrm{d}$ 及 Hodge 星算子 $*$ 均交换。对 $t$ 求导即得 Lie 导数算子满足

$$
\mathcal{L}_X\circ\mathrm{d} = \mathrm{d}\circ\mathcal{L}_X, \qquad
  \mathcal{L}_X\circ * = *\circ\mathcal{L}_X,
$$

从而 $\mathcal{L}_X$ 亦与余微分 $\mathrm{d}^* = \pm *\mathrm{d}*$ 交换：$\mathcal{L}_X\circ\mathrm{d}^* = \mathrm{d}^*\circ\mathcal{L}_X$。

现考察基本 $(1,1)$-形式 $\omega$：

1. **恰当性**：因 $(M,J,g)$ 是 Kähler 流形，$\mathrm{d}\omega=0$。由 Cartan 魔术公式，
  
$$
\mathcal{L}_X\omega = \mathrm{d}(\iota_X\omega) + \iota_X(\mathrm{d}\omega) = \mathrm{d}(\iota_X\omega) \in \mathrm{d}\Omega^1(M).
$$
2. **调和性**：由定理 18.7 知 $\nabla\omega=0$，而任意平行形式必既闭又余闭（在任意局部标准正交标架下均有 $\mathrm{d}=\sum e^i\wedge\nabla_{e_i}$ 与 $\mathrm{d}^*=-\sum \iota_{e_i}\nabla_{e_i}$，故立即得 $\mathrm{d}\omega=0, \mathrm{d}^*\omega=0$）。利用交换性：
  
$$
\mathrm{d}(\mathcal{L}_X\omega) = \mathcal{L}_X(\mathrm{d}\omega) = 0,
    \qquad
    \mathrm{d}^*(\mathcal{L}_X\omega) = \mathcal{L}_X(\mathrm{d}^*\omega) = 0,
$$

  故 $\mathcal{L}_X\omega\in\mathcal{H}^2(M)$ 为调和 $2$-形式。

在紧流形上，由第 17 章 Hodge 分解定理知 $\mathcal{H}^2(M)\cap\mathrm{d}\Omega^1(M)=\{0\}$，因此 $\mathcal{L}_X\omega = 0$。最后对恒等式 $\omega(Y,Z)=g(JY,Z)$ 取 Lie 导数并代入 $\mathcal{L}_X\omega=0, \mathcal{L}_X g=0$：

$$
0 = (\mathcal{L}_X\omega)(Y,Z) = (\mathcal{L}_X g)(JY,Z) + g\bigl((\mathcal{L}_X J)Y, Z\bigr) = g\bigl((\mathcal{L}_X J)Y, Z\bigr).
$$

由度规非退化性得 $\mathcal{L}_X J = 0$，即 $X$ 的流同时保持 $g$ 与 $J$，故 $X$ 是实全纯 Killing 场。

**18.4.** (1) 设 $\phi\in\Omega^{1,1}(M)$ 为实 $\mathrm{d}$-恰当 $(1,1)$-形式（故 $\bar\phi=\phi$ 且 $\mathrm{d}\phi=0$）。由定理 18.10(3) 的全局 $\partial\bar{\partial}$-引理，存在光滑复值函数 $\gamma\in C^\infty(M,{\mathbb{C}})$ 使 $\phi = \partial\bar{\partial}\gamma$。令复函数 $\psi \coloneqq -i\gamma$，则 $\phi = i\partial\bar{\partial}\psi$。对两边取复共轭，利用 $\bar\phi=\phi$ 及 $\bar{\partial}\partial=-\partial\bar{\partial}$：

$$
\phi = \bar\phi = \overline{i\partial\bar{\partial}\psi} = -i\bar{\partial}\partial\bar\psi = i\partial\bar{\partial}\bar\psi.
$$

两式取平均即得 $\phi = i\partial\bar{\partial}\Bigl(\frac{\psi+\bar\psi}{2}\Bigr) = i\partial\bar{\partial} u$，其中 $u \coloneqq \operatorname{Re}\psi \in C^\infty(M,{\mathbb{R}})$ 为实值光滑函数。

若另有实函数 $u_1$ 满足 $i\partial\bar{\partial} u_1 = i\partial\bar{\partial} u$，令 $v \coloneqq u_1-u$，则 $i\partial\bar{\partial} v = 0$。应用 $\Lambda$ 算子并借 Kähler 恒等式 $[\Lambda,\partial]=i\bar{\partial}^*$（及 $\Lambda|_{\Omega^0}=0$）：

$$
0 = \Lambda(i\partial\bar{\partial} v) = i[\Lambda,\partial](\bar{\partial} v)
    = i(i\bar{\partial}^*)(\bar{\partial} v) = -\bar{\partial}^*\bar{\partial} v = -\Delta_{\bar{\partial}} v = -\frac{1}{2}\Delta_{\mathrm{d}} v.
$$

因 $M$ 紧致连通，调和函数必为常数，故 $u$ 在差常数意义下唯一。

(2) 反设在复维数 $n\ge 1$ 的紧致 Kähler 流形 $(M,\omega)$ 上存在全局光滑函数 $\Phi$ 使 $\omega = i\partial\bar{\partial}\Phi$。由于 $\omega = \mathrm{d}(i\bar{\partial}\Phi)$ 是 $\mathrm{d}$-恰当 $2$-形式，且 $\mathrm{d}\omega=0$，故其最高次外幂亦为 $\mathrm{d}$-恰当形式：

$$
\omega^n = \mathrm{d}(i\bar{\partial}\Phi)\wedge\omega^{n-1} = \mathrm{d}\bigl(i\bar{\partial}\Phi\wedge\omega^{n-1}\bigr).
$$

由 Stokes 定理得 $\int_M \omega^n = 0$；然而 $\frac{1}{n!}\omega^n = \mathrm{d}\operatorname{Vol}$ 是严格正体积形式，必有 $\int_M \omega^n = n!\operatorname{Vol}(M) > 0$，矛盾。故紧致 Kähler 流形上不存在全局 Kähler 势。

**18.5.** (1) 记 $h \coloneqq H|_X \in H^2(X;{\mathbb{Z}})$。由切丛短正合列 $0\to TX\to T{\mathbb{CP}}^N|_X\to N_{X/{\mathbb{CP}}^N}\to 0$ 及 Chern 类的 Whitney 乘积公式，有

$$
c(TX) = \frac{c(T{\mathbb{CP}}^N|_X)}{c(N_{X/{\mathbb{CP}}^N})} = \frac{(1+h)^{N+1}}{1+dh}.
$$

- **$K3$ 曲面 $X_4\subset{\mathbb{CP}}^3$**（$N=3,d=4,\dim_{\mathbb{C}} X_4=2$，故 $h^3=0$）：
  
$$
\begin{aligned}
c(TX_4) &= (1+4h+6h^2)(1-4h+16h^2) \pmod{h^3} \\
            &= 1 + (4-4)h + (6-16+16)h^2 = 1 + 6h^2.
\end{aligned}
$$

  故 $c_1(TX_4)=0$，$c_2(TX_4)=6h^2$。由次数 $\int_{X_4} h^2 = 4$，得
  
$$
\chi(X_4) = \int_{X_4} c_2(TX_4) = 6 \times 4 = 24.
$$
- **五次 Calabi–Yau 三折 $X_5\subset{\mathbb{CP}}^4$**（$N=4,d=5,\dim_{\mathbb{C}} X_5=3$，故 $h^4=0$）：
  
$$
\begin{aligned}
c(TX_5) &= (1+5h+10h^2+10h^3)(1-5h+25h^2-125h^3) \pmod{h^4} \\
            &= 1 + (5-5)h + (10-25+25)h^2 + (10-50+125-125)h^3 \\
            &= 1 + 10h^2 - 40h^3.
\end{aligned}
$$

  故 $c_1(TX_5)=0$，$c_2(TX_5)=10h^2$，$c_3(TX_5)=-40h^3$。由次数 $\int_{X_5} h^3 = 5$，得
  
$$
\chi(X_5) = \int_{X_5} c_3(TX_5) = (-40) \times 5 = -200.
$$

(2) 设 $M$ 是复维数 $n\ge 3$ 的严格 Calabi–Yau 流形，固定一个 Kähler 类，赋予该类中唯一的 Ricci 平坦 Kähler 度规（$\operatorname{Hol}(M)=\mathrm{SU}(n)$）。在 Ricci 平坦 Kähler 流形上，对任意全纯 $(p,0)$-形式 $\alpha\in\mathcal{H}^{p,0}_{\bar{\partial}}(M)$，由 Bochner 恒等式（因 $\operatorname{Ric}=0$）有 $\int_M |\nabla\alpha|^2\,\mathrm{d}\operatorname{Vol} = \int_M \langle\Delta_{\mathrm{d}}\alpha,\alpha\rangle\,\mathrm{d}\operatorname{Vol} = 0$，故每个全纯 $(2,0)$-形式必全局平行，从而其在基点的值在 $\operatorname{Hol}(M)=\mathrm{SU}(n)$ 作用下不变。

现检验 $\mathrm{SU}(n)$（$n\ge 3$）在 $\Lambda^{2,0}{\mathbb{C}}^n$ 上无非零不动点。考虑极大环面中的对角元 $D=\mathrm{diag}(e^{i\theta_1},\dots,e^{i\theta_n})$（$\sum_\ell\theta_\ell\in 2\pi{\mathbb{Z}}$），它在基元 $\mathrm{d} z^j\wedge\mathrm{d} z^k$（$j<k$）上作用为乘以 $e^{-i(\theta_j+\theta_k)}$，故这些基元是 $D$ 的公共特征向量，一个 $(2,0)$-余向量 $\sum_{j<k}a_{jk}\mathrm{d} z^j\wedge\mathrm{d} z^k$ 在全体 $D$ 下不变当且仅当对每个 $a_{jk}\neq 0$ 的指标对，$e^{-i(\theta_j+\theta_k)}=1$ 对全体 $D$ 成立。但对任意 $j<k$，因 $n\ge 3$ 可另取 $\ell\notin\{j,k\}$，令 $\theta_j=\theta_k=\pi/3$、$\theta_\ell=-2\pi/3$、其余为 $0$，则 $D\in\mathrm{SU}(n)$ 且 $e^{-i(\theta_j+\theta_k)}=e^{-2\pi i/3}\neq 1$。故所有 $a_{jk}=0$，不存在非零平行 $(2,0)$-形式，即 $h^{2,0}(M) = h^{0,2}(M) = 0$。（$n=2$ 时 $\theta_1+\theta_2\equiv 0$，$\mathrm{d} z^1\wedge\mathrm{d} z^2$ 不变，与 $K3$ 曲面 $h^{2,0}=1$ 相符。）

由此得 $H^2(M;{\mathbb{R}}) = H^{1,1}(M,{\mathbb{R}})$。因有理上同调 $H^2(M;{\mathbb{Q}})$ 在实空间 $H^2(M;{\mathbb{R}})$ 中稠密，而正定 $(1,1)$-调和形式构成 $H^{1,1}(M,{\mathbb{R}})$ 中的非空开锥（包含 $[\omega]$），故可在 $[\omega]$ 充分小邻域内取到一个严格正定调和 $(1,1)$-形式 $\tilde\omega$ 使 $[\tilde\omega]\in H^2(M;{\mathbb{Q}})$。乘以正整数公分母 $m$ 后，$[m\tilde\omega]\in H^2(M;{\mathbb{Z}})$ 是一个整 Kähler 类。由指数层正合列 $H^1(M,{\mathcal{O}}^*)\xrightarrow{c_1} H^2(M;{\mathbb{Z}})\to H^2(M,{\mathcal{O}})=0$（因 $h^{0,2}=0$），存在全纯线丛 $L$ 使 $c_1(L)=[m\tilde\omega]$；任取 $L$ 上 Hermite 度规 $h_0$，则 $\frac{i}{2\pi}\Theta_{h_0}-m\tilde\omega$ 为实 $\mathrm{d}$-恰当 $(1,1)$-形式，由习题 18.4(1) 可写为 $i\partial\bar{\partial} u$，于是 $h\coloneqq h_0e^{2\pi u}$ 满足 $\frac{i}{2\pi}\Theta_h = m\tilde\omega>0$，故 $L>0$；按 Kodaira 嵌入定理（定理 18.16），$M$ 必为射影代数流形。

**18.6.** 在 $M\times M$（$M=16$）均匀周期网格上，用二维 FFT 精确计算二阶谱偏导 $\varphi_{xx},\varphi_{xy},\varphi_{yy}$；引入单个标量 Lagrange 乘子 $c$ 处理零均值约束 $\operatorname{mean}(\varphi)=0$，组装增广残差系统 $\det(I_2+\frac{1}{2}\operatorname{Hess}\varphi)-e^F+c=0$ 并用 `scipy.optimize.root` 求解。完整自包含 Python 代码如下：

```python
import numpy as np
from scipy.optimize import root

M = 16
xs = np.linspace(0, 1, M, endpoint=False)
X, Y = np.meshgrid(xs, xs, indexing='ij')
raw = (0.25*np.cos(2*np.pi*X) + 0.20*np.sin(2*np.pi*Y)
       + 0.10*np.cos(2*np.pi*(X + Y)))
F = raw - np.log(np.mean(np.exp(raw)))
rhs = np.exp(F)
k1 = 2*np.pi*np.fft.fftfreq(M, d=1.0/M)
KX, KY = np.meshgrid(k1, k1, indexing='ij')

def spec_hess(phi):
    ph = np.fft.fft2(phi)
    pxx = np.fft.ifft2(-(KX**2)*ph).real
    pyy = np.fft.ifft2(-(KY**2)*ph).real
    pxy = np.fft.ifft2(-(KX*KY)*ph).real
    return pxx, pxy, pyy

def res_aug(z):
    p, c = z[:-1].reshape((M, M)), z[-1]
    pxx, pxy, pyy = spec_hess(p)
    det = (1.0 + 0.5*pxx)*(1.0 + 0.5*pyy) - (0.5*pxy)**2
    return np.append((det - rhs + c).ravel(), np.mean(p))

sol = root(res_aug, np.zeros(M*M+1), method='hybr', tol=1e-13)
phi, c = sol.x[:-1].reshape((M, M)), sol.x[-1]
pxx, pxy, pyy = spec_hess(phi)
det_g = (1.0 + 0.5*pxx)*(1.0 + 0.5*pyy) - (0.5*pxy)**2
tr_g = (1.0 + 0.5*pxx) + (1.0 + 0.5*pyy)
min_ev = np.min(0.5*(tr_g - np.sqrt(
    np.maximum(0.0, tr_g**2 - 4*det_g))))
print(f'ok={sol.success}, c={c:.2e}')
print(f'max|det-e^F|={np.max(np.abs(det_g-rhs)):.2e}')
print(f'min_eig={min_ev:.4f}, mean(phi)={np.mean(phi):.2e}')
```

实测运行输出：

- 收敛性与残差：`ok = True`，标量乘子 `c = 8.51e-17` 与归一化相容条件 $\int_{T^2} e^F = \int_{T^2}\det(I_2+\frac{1}{2}\operatorname{Hess}\varphi) = 1$ 相符，全部 $16\times 16$ 采样节点上的最大点态残差为 $\max|\det(I_2+\frac{1}{2}\operatorname{Hess}\varphi)-e^F| = 4.77\times 10^{-14} \ll 10^{-12}$。
- 离散正定性与规范化：全部网格节点上的最小特征值为 `min_eig = 0.7148 > 0`，离散均值 `mean(phi) = -1.08e-19`。这表明所求离散谱解在全部采样节点上满足正定性与零均值规范；若要严格导出连续解在全环面上处处正定，仍须补充 Fourier 截断误差与网格点间振荡界估计，且单初值 Newton 迭代本身并不检验解的唯一性——连续解的存在唯一性与全局 Kähler 保锥性质仍由定理 18.18 的解析证明保证。

## 第 19 章\quad整体几何的统一：Atiyah–Singer 指标定理

**19.1.** 对 $f\in C^\infty(S^1)$ 及 $u\in C^\infty(S^1,{\mathbb{C}})$，直接计算换位子：

$$
\begin{aligned}
(\operatorname{ad}(f)L)u &= L(fu) - fLu \\
  &= -\bigl(f''u + 2f'u' + fu''\bigr) + a(f'u + fu') + bfu - fLu \\
  &= -2f'u' + (af' - f'')u.
\end{aligned}
$$

再作一次换位子 $\operatorname{ad}(f)^2 L = [\operatorname{ad}(f)L, f]$，由于零阶项 $(af'-f'')$ 与 $f$ 交换，故

$$
(\operatorname{ad}(f)^2 L)u = -2f'\bigl((fu)' - fu'\bigr) = -2(f')^2 u.
$$

记 $\xi = \mathrm{d} f(\theta) = f'(\theta)\,\mathrm{d}\theta$，按定义 19.1 与命题 19.2，得

$$
\sigma_2(L)(\theta,\xi) = \frac{1}{2!}\bigl(\operatorname{ad}(f)^2 L\bigr)\big|_\theta = -\xi^2.
$$

当 $\xi\neq 0$ 时 $-\xi^2 \neq 0$，故 $L$ 是二阶椭圆微分算子。

为求 $L^2$ 形式伴随 $L^*$（对内积 $\langle u,v\rangle = \int_0^{2\pi} u\bar{v}\,\mathrm{d}\theta$），利用周期边界条件逐次分部积分：

$$
\begin{aligned}
\langle Lu, v\rangle
  &= \int_0^{2\pi} \bigl(-u'' + au' + bu\bigr)\bar{v}\,\mathrm{d}\theta \\
  &= \int_0^{2\pi} u\bigl(-\bar{v}'' - (a\bar{v})' + b\bar{v}\bigr)\,\mathrm{d}\theta
   = \langle u, L^*v\rangle,
\end{aligned}
$$

故

$$
L^* v = -v'' - \bar{a}v' + \bigl(\bar{b} - \bar{a}'\bigr)v.
$$

由于 $L$ 与自伴算子 $L_0 = -\partial_\theta^2$ 具有完全相同的主符号 $-\xi^2$，二者之差 $B = L - L_0 = a\partial_\theta + b$ 为一阶低阶微分算子。由定理 19.5 的低阶不变性及自伴算子指标恒为零，立得

$$
\operatorname{ind}(L) = \operatorname{ind}(L_0 + B) = \operatorname{ind}(L_0) = 0.
$$

**19.2.** 在定向 $4$-维黎曼流形 $M^4$ 上，$k=1$，公式 (19.6) 化为对 $p$-形式 $\alpha\in\Omega_{\mathbb{C}}^p(M)$ 有 $\tau(\alpha) = i^{p(p-1)+2}*\alpha = -i^{p(p-1)}*\alpha$。逐次检验各阶 $p\in\{0,1,2,3,4\}$（注意在 $4$ 维上 $*^2 = (-1)^{p(4-p)} = (-1)^p$）：

- $p=0,4$：$\tau = -*$，因 $*^2=+1$，故 $\tau^2 = (-1)^2(+1) = +1$；
- $p=1,3$：$p=1$ 时 $p(p-1)=0$，故 $\tau|_{p=1} = -*$；$p=3$ 时 $p(p-1)=6$，$i^6=-1$，故 $\tau|_{p=3} = +*$。从而对 $\alpha\in\Omega^1$ 有 $\tau^2\alpha = \tau(-*\alpha) = (+*)(-*\alpha) = -*^2\alpha = -(-1)\alpha = \alpha$，对 $p=3$ 同理；
- $p=2$：$p(p-1)=2$，$i^2=-1$，故 $\tau = +*$，因 $*^2=+1$，得 $\tau^2 = +1$。

其次验证 $\tau(\mathrm{d}+\mathrm{d}^*) = -(\mathrm{d}+\mathrm{d}^*)\tau$。在偶数维 $4$-流形上 $\mathrm{d}^* = -*\mathrm{d}*$。对 $\alpha\in\Omega^p$，记 $\epsilon_p \coloneqq i^{p(p-1)+2}$，易见 $\epsilon_p \in \{+1,-1\}$ 且 $\epsilon_{4-p} = (-1)^p \epsilon_p$，同时直接核对各 $p$ 知 $\epsilon_{p+1} = (-1)^p \epsilon_p$（因为 $(p+1)p - p(p-1) = 2p$，$i^{2p} = (-1)^p$）。于是

$$
\begin{aligned}
(\tau\mathrm{d})\alpha &= \epsilon_{p+1}*\mathrm{d}\alpha, \\
  (\mathrm{d}^*\tau)\alpha &= -*\mathrm{d}*\bigl(\epsilon_p *\alpha\bigr)
  = -\epsilon_p (-1)^p *\mathrm{d}\alpha = -\epsilon_{p+1}*\mathrm{d}\alpha = -(\tau\mathrm{d})\alpha.
\end{aligned}
$$

在等式 $\tau\mathrm{d} = -\mathrm{d}^*\tau$ 两端左乘与右乘 $\tau$（利用 $\tau^2=\mathrm{id}$），即得 $\mathrm{d}\tau = -\tau\mathrm{d}^*$，合并即证 $\tau(\mathrm{d}+\mathrm{d}^*) = -(\mathrm{d}+\mathrm{d}^*)\tau$。

对具体 $4$-流形的符号差计算：

- $S^2\times S^2$：由 Künneth 公式及切丛直和分解 $T(S^2\times S^2) = \pi_1^*TS^2 \oplus \pi_2^*TS^2$，由于 $p_1(TS^2)\in H^4(S^2;{\mathbb{Z}})=0$，故 $p_1(T(S^2\times S^2)) = \pi_1^*p_1(TS^2) + \pi_2^*p_1(TS^2) = 0$，由推论 19.8 得 $\sigma(S^2\times S^2) = 0$（与双曲交截矩阵 $\bigl(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\bigr)$ 符号差为零吻合）。
- $\overline{{\mathbb{CP}}^2}$：反转定向使基本类变号 $[\overline{{\mathbb{CP}}^2}] = -[{\mathbb{CP}}^2]$，而 $p_1$ 与定向无关，故 $\sigma(\overline{{\mathbb{CP}}^2}) = -\sigma({\mathbb{CP}}^2) = -1$。
- ${\mathbb{CP}}^2\#\overline{{\mathbb{CP}}^2}$：连通和的交截形式为直和 $(+1)\oplus(-1)$（且由配边可加性），故 $\sigma({\mathbb{CP}}^2\#\overline{{\mathbb{CP}}^2}) = \sigma({\mathbb{CP}}^2) + \sigma(\overline{{\mathbb{CP}}^2}) = 1 + (-1) = 0$。

**19.3.** 在 ${\mathbb{CP}}^n$ 上有 Euler 短正合列 $0 \to \underline{{\mathbb{C}}} \to {\mathcal{O}}(1)^{\oplus(n+1)} \to T{\mathbb{CP}}^n \to 0$。由 Chern 类 Whitney 乘积公式得 $c(T{\mathbb{CP}}^n) = (1+h)^{n+1}$，其中 $h = c_1({\mathcal{O}}(1)) \in H^2({\mathbb{CP}}^n;{\mathbb{Z}})$ 满足 $\int_{{\mathbb{CP}}^n} h^n = 1$。对复向量丛 $E$，其复化实丛满足 $E_{\mathbb{R}}\otimes{\mathbb{C}} \cong E\oplus \overline{E}$，故总 Pontrjagin 类由关系

$$
\sum_{k\ge 0} (-1)^k p_k(E_{\mathbb{R}}) = c(E)\,c(\overline{E})
$$

给出。令 $E = T{\mathbb{CP}}^n$，因 $c(\overline{T{\mathbb{CP}}^n}) = (1-h)^{n+1}$，立得

$$
\sum_{k\ge 0} (-1)^k p_k(T{\mathbb{CP}}^n) = (1+h)^{n+1}(1-h)^{n+1} = (1-h^2)^{n+1}.
$$

对比 $h^{2k}$ 项系数（替换 $-h^2$ 为 $+h^2$），即得 $p(T{\mathbb{CP}}^n) = (1+h^2)^{n+1}$。

取 $n=4$，展开 $(1+h^2)^5 = 1 + 5h^2 + 10h^4 + \cdots$，故 $p_1(T{\mathbb{CP}}^4) = 5h^2$、$p_2(T{\mathbb{CP}}^4) = 10h^4$。代入 8 维 Hirzebruch 符号差公式：

$$
\sigma({\mathbb{CP}}^4) = \int_{{\mathbb{CP}}^4} \frac{7p_2 - p_1^2}{45}
  = \frac{7\cdot 10 - 5^2}{45}\int_{{\mathbb{CP}}^4} h^4 = \frac{70 - 25}{45} = 1.
$$

对乘积流形 $M = {\mathbb{CP}}^2\times{\mathbb{CP}}^2$，记 $h_1 = \pi_1^*h$、$h_2 = \pi_2^*h$（满足 $h_1^3=h_2^3=0$ 且 $\int_M h_1^2 h_2^2 = 1$）。由 $TM = \pi_1^*T{\mathbb{CP}}^2 \oplus \pi_2^*T{\mathbb{CP}}^2$ 及有理 Pontrjagin 类的乘性得

$$
p(TM) = (1+3h_1^2)(1+3h_2^2) = 1 + 3(h_1^2 + h_2^2) + 9h_1^2 h_2^2,
$$

故 $p_1(TM) = 3(h_1^2+h_2^2)$、$p_2(TM) = 9h_1^2 h_2^2$。注意到 $p_1(TM)^2 = 9(h_1^4 + 2h_1^2 h_2^2 + h_2^4) = 18 h_1^2 h_2^2$，代入 $L_2$ 公式得

$$
\sigma({\mathbb{CP}}^2\times{\mathbb{CP}}^2) = \int_M \frac{7\cdot 9 - 18}{45} h_1^2 h_2^2
  = \frac{45}{45} = 1 = \sigma({\mathbb{CP}}^2)^2,
$$

严格验证了乘性。

**19.4.** 由 $c(T{\mathbb{CP}}^2) = (1+h)^3 = 1 + 3h + 3h^2$，得 $c_1 = 3h$、$c_2 = 3h^2$。代入 Todd 类展开式：

$$
\operatorname{td}(T{\mathbb{CP}}^2) = 1 + \frac{1}{2}c_1 + \frac{c_1^2 + c_2}{12}
  = 1 + \frac{3}{2}h + \frac{9h^2 + 3h^2}{12} = 1 + \frac{3}{2}h + h^2.
$$

另一方面，全纯线丛 ${\mathcal{O}}(d)$ 的第一 Chern 类为 $dh$，其 Chern 特征截断至 $h^2$ 项为

$$
\operatorname{ch}({\mathcal{O}}(d)) = e^{dh} = 1 + dh + \frac{d^2}{2}h^2.
$$

应用推论 19.10，取出乘积 $\operatorname{ch}({\mathcal{O}}(d))\,\operatorname{td}(T{\mathbb{CP}}^2)$ 的 $h^2$ 项系数并积分（$\int_{{\mathbb{CP}}^2} h^2 = 1$）：

$$
\begin{aligned}
\chi({\mathbb{CP}}^2, {\mathcal{O}}(d))
  &= \int_{{\mathbb{CP}}^2}\!\left(1 + dh + \frac{d^2}{2}h^2\right)
     \left(1 + \frac{3}{2}h + h^2\right) \\
  &= 1 + \frac{3}{2}d + \frac{1}{2}d^2
   = \frac{(d+2)(d+1)}{2}.
\end{aligned}
$$

核对如下：

- 当 $d\ge 0$ 时，由 Kodaira/Bott 消失定理知 $H^1({\mathbb{CP}}^2,{\mathcal{O}}(d))=H^2({\mathbb{CP}}^2,{\mathcal{O}}(d))=0$，而 $H^0({\mathbb{CP}}^2,{\mathcal{O}}(d))$ 为三元 $d$ 次齐次多项式空间，维数恰为 $\binom{d+2}{2} = \frac{(d+2)(d+1)}{2}$。
- 当 $d=-1,-2$ 时，公式给出 $\chi=0$，与 $H^q({\mathbb{CP}}^2,{\mathcal{O}}(d))=0$（$\forall q$）吻合。
- 当 $d\le -3$ 时，因典范线丛 $K_{{\mathbb{CP}}^2} = {\mathcal{O}}(-3)$，Serre 对偶给出 $H^2({\mathbb{CP}}^2,{\mathcal{O}}(d)) \cong H^0({\mathbb{CP}}^2,{\mathcal{O}}(-3-d))^*$，而 $H^0=H^1=0$，故 $\chi = \dim H^2({\mathbb{CP}}^2,{\mathcal{O}}(d)) = \binom{(-3-d)+2}{2} = \frac{(-d-1)(-d-2)}{2} = \frac{(d+2)(d+1)}{2}$，与 HRR 公式精确一致。

**19.5.** (1) 记 $h\in H^2({\mathbb{CP}}^3;{\mathbb{Z}})$ 为超平面类，$i: X_d \hookrightarrow {\mathbb{CP}}^3$ 为嵌入，$h_X = i^*h$ 满足 $\int_{X_d} h_X^2 = d$。由法丛正合列 $0\to TX_d \to T{\mathbb{CP}}^3|_{X_d} \to {\mathcal{O}}(d)|_{X_d} \to 0$ 及 $c(T{\mathbb{CP}}^3)=(1+h)^4$，在 $H^*(X_d;{\mathbb{Z}})$ 中截断至 $h_X^2$ 项计算：

$$
\begin{aligned}
c(TX_d) &= (1+h_X)^4 (1+dh_X)^{-1} \\
  &= \bigl(1 + 4h_X + 6h_X^2\bigr)\bigl(1 - dh_X + d^2 h_X^2\bigr) \\
  &= 1 + (4-d)h_X + \bigl(d^2 - 4d + 6\bigr)h_X^2.
\end{aligned}
$$

因此 $c_1(TX_d) = (4-d)h_X$，$c_2(TX_d) = (d^2-4d+6)h_X^2$。进而

$$
p_1(TX_d) = c_1^2 - 2c_2
  = \bigl((4-d)^2 - 2(d^2-4d+6)\bigr)h_X^2
  = (4 - d^2)h_X^2,
$$

故第一 Pontrjagin 数为

$$
\int_{X_d} p_1(TX_d) = d(4 - d^2).
$$

(2) 由 Lefschetz 超平面定理知 $X_d$ 单连通，故 $H^2(X_d;{\mathbb{Z}})$ 无挠，且 $w_2(TX_d) \equiv c_1(TX_d) = (4-d)h_X \pmod 2$。由于 $h_X$ 是 $H^2(X_d;{\mathbb{Z}})$ 中不可被 $2$ 整除的元素（由 Lefschetz 超平面定理，$H_2(X_d;{\mathbb{Z}})\to H_2({\mathbb{CP}}^3;{\mathbb{Z}})\cong{\mathbb{Z}}$ 满射；取 $S\in H_2(X_d;{\mathbb{Z}})$ 映到直线类 $[{\mathbb{CP}}^1]$，则 $\langle h_X, S\rangle = \langle h, [{\mathbb{CP}}^1]\rangle = 1$，再结合 $H^3(X_d;{\mathbb{Z}})$ 无挠与万有系数定理知 $h_X$ 的模 $2$ 约化非零），$w_2(TX_d)=0$ 当且仅当 $4-d \equiv 0 \pmod 2$，即 $d$ 为**偶数**。对偶数 $d = 2m$（$m\ge 1$），$X_d$ 是闭单连通 Spin 4-流形，由公式得

$$
\begin{aligned}
\widehat{A}(X_d) &= -\frac{1}{24}\int_{X_d} p_1(TX_d)
  = \frac{d(d^2 - 4)}{24} = \frac{m(m^2 - 1)}{3}, \\
  \sigma(X_d) &= \frac{1}{3}\int_{X_d} p_1(TX_d)
  = \frac{d(4 - d^2)}{3} = -8\widehat{A}(X_d).
\end{aligned}
$$

核对：$m=1$（二次曲面 $X_2 \cong S^2\times S^2$）时 $\widehat{A}(X_2)=0,\ \sigma(X_2)=0$；$m=2$（$K3$ 曲面 $X_4$）时 $\widehat{A}(X_4)=2,\ \sigma(X_4)=-16$。

(3) 当 $d=2m \ge 4$（即 $m \ge 2$）时，显然 $\widehat{A}(X_d) = \frac{m(m^2-1)}{3} \ge 2 > 0$。因 $X_d$ 为紧连通 Spin 流形且 $\widehat{A}(X_d)\neq 0$，直接应用推论 19.11 即证 $X_d$ 不允许任何正标量曲率黎曼度规。

**19.6.** 利用纯 `numpy` 实现截断幂级数乘法与求逆，自动生成 Todd、Hirzebruch $L$ 与 $\widehat{A}$ 特征幂级数并验证各流形示性数整性：

```python
import numpy as np

# 截断幂级数乘法与求逆 (截断至 x 阶次 deg)
def poly_mul(a, b, deg):
    out = np.zeros(deg + 1)
    for i in range(deg + 1):
        for j in range(deg + 1 - i):
            out[i + j] += a[i] * b[j]
    return out

def poly_inv(a, deg):
    out = np.zeros(deg + 1)
    out[0] = 1.0 / a[0]
    for k in range(1, deg + 1):
        s = sum(a[j] * out[k - j] for j in range(1, k + 1))
        out[k] = -s / a[0]
    return out

deg = 8
fact = np.ones(deg + 2)
for k in range(2, deg + 2):
    fact[k] = fact[k - 1] * k

# Todd, Hirzebruch L, 与 A-hat 特征幂级数
td_den = np.array([(-1)**k / fact[k+1] for k in range(deg+1)])
td_s = poly_inv(td_den, deg)
sh_x = np.array([1.0/fact[k+1] if k % 2 == 0 else 0.0
                 for k in range(deg + 1)])
ch_x = np.array([1.0/fact[k] if k % 2 == 0 else 0.0
                 for k in range(deg + 1)])
L_s = poly_mul(ch_x, poly_inv(sh_x, deg), deg)
sh_h = np.array([0.5**k / fact[k+1] if k % 2 == 0 else 0.0
                 for k in range(deg + 1)])
Ahat_s = poly_inv(sh_h, deg)

print('td[:5]  =', np.round(td_s[:5], 6))
print('L[::2]  =', np.round(L_s[:7:2], 6))
print('A[::2]  =', np.round(Ahat_s[:7:2], 6))

# 验证 CP2n 符号差: 提取 L(h) 的 2n+1 次幂中 2n 阶系数 = 1
for n in [1, 2, 3]:
    p = np.zeros(2 * n + 1); p[0] = 1.0
    for _ in range(2 * n + 1):
        p = poly_mul(p, L_s[:2*n+1], 2 * n)
    print(f'sigma(CP^{2*n}) = {p[2*n]:.10f}')

# 验证 CP2 上 O(d) 的 Hirzebruch-Riemann-Roch
td_cp2 = np.array([1.0, 1.5, 1.0])
for d in [-2, -1, 0, 1, 2, 3]:
    ch_od = np.array([1.0, float(d), 0.5 * d**2])
    chi_hrr = float(np.sum(ch_od * td_cp2[::-1]))
    chi_ex = (d + 2) * (d + 1) / 2.0
    print(f'O({d:2d}): HRR={chi_hrr:4.1f}, exact={chi_ex:4.1f}')

# K3 曲面示性数检验 (c1=0, c2=24, p1=-48)
p1_k3 = -48.0
print(f'K3: sig={L_s[2]*p1_k3:.1f}, '
      f'Ahat={Ahat_s[2]*p1_k3:.1f}, chi(O)={24.0/12.0:.1f}')
```

**实际运行输出与解读**：

- 级数前若干系数输出为 `td[:5] = [1, 0.5, 0.083333, 0, -0.001389]`（即 $1, \frac{1}{2}, \frac{1}{12}, 0, -\frac{1}{720}$）、`L[::2] = [1, 0.333333, -0.022222, 0.002116]`（即 $1, \frac{1}{3}, -\frac{1}{45}, \frac{2}{945}$）、`A[::2] = [1, -0.041667, 0.001215, -0.000032]`（即 $1, -\frac{1}{24}, \frac{7}{5760}, -\frac{31}{967680}$），与 Bernoulli 数解析值完全一致。
- 射影空间符号差输出 `sigma(CP\^{}2) = 1.0000000000`、`sigma(CP\^{}4) = 1.0000000000`、`sigma(CP\^{}6) = 1.0000000000`，说明尽管 $L$-级数分母随维数急剧增大（$3, 45, 945$），在流形切丛上的组合积分总自动归整为精确整数 $1$。
- ${\mathbb{CP}}^2$ 上 ${\mathcal{O}}(d)$（$d=-2,\dots,3$）的 HRR 积分依次输出 $0.0, 0.0, 1.0, 3.0, 6.0, 10.0$，与 $\frac{(d+2)(d+1)}{2}$ 严密吻合；$K3$ 曲面输出 `sig=-16.0, Ahat=2.0, chi(O)=2.0`，印证了 Rokhlin 整除性与正标量曲率障碍。

## 第 20 章\quad离散微分几何、计算几何与拓扑数据分析

**20.1.** 当 $\varepsilon = 0$ 时，四点 $p_1(0,0),\, p_2(2,0),\, p_3(2,1),\, p_4(0,1)$ 构成矩形，四点共圆于以 $(1,\frac{1}{2})$ 为圆心、半径 $\frac{\sqrt{5}}{2}$ 的外接圆。Voronoi 图由垂直平分线 $x=1$ 与 $y=\frac{1}{2}$ 将平面分成四个象限（在中心 $(1,\frac{1}{2})$ 处退化交于一点）。两种剖分（对角线 $p_1 p_3$ 或 $p_2 p_4$）完全对称，各包含两个直角边为 $1$ 和 $2$ 的直角三角形，最小角皆为 $\arctan(\frac{1}{2}) \approx 26.565^\circ$。

当 $\varepsilon = 0.2$ 时，$p_4=(0, 1.2)$。考察 $\triangle p_1 p_2 p_3$ 的外接圆 $C$：圆心仍为 $(1, 0.5)$，半径平方 $R^2 = 1^2 + 0.5^2 = 1.25$。计算 $p_4$ 到圆心距离平方：

$$
\|p_4 - (1, 0.5)\|^2 = (-1)^2 + (0.7)^2 = 1.49 > 1.25 = R^2,
$$

故 $p_4$ 严格位于 $\triangle p_1 p_2 p_3$ 外接圆外部，对角线 $p_1 p_3$ 满足空外接圆准则，是唯一 Delaunay 三角剖分。（反观剖分 $p_2 p_4$，其两对角之和 $\angle p_2 p_1 p_4 + \angle p_2 p_3 p_4 = 90^\circ + \angle p_2 p_3 p_4 > 180^\circ$，因向量 $p_2-p_3=(0,-1)$、$p_4-p_3=(-2, 0.2)$ 的夹角为钝角 $\arccos(-\frac{0.2}{\sqrt{4.04}}) \approx 95.71^\circ$，故边 $p_2 p_4$ 为非法边。）

计算两种剖分的最小角：

- 非法剖分 $p_2 p_4$：$\triangle p_2 p_3 p_4$ 边长为 $1,\, \sqrt{4.04},\, \sqrt{5.44}$，最小角为 $\angle p_3 p_4 p_2$，由正弦定理 $\sin(\angle p_3 p_4 p_2) = \frac{1\cdot\sin 95.71^\circ}{\sqrt{5.44}} \approx 0.4266 \implies \angle p_3 p_4 p_2 \approx 25.25^\circ$。
- 翻转后的 Delaunay 剖分 $p_1 p_3$：$\triangle p_1 p_2 p_3$ 最小角为 $\arctan(0.5) \approx 26.57^\circ$；$\triangle p_1 p_3 p_4$ 边长为 $1.2,\, \sqrt{4.04},\, \sqrt{5}$，最小角正对边长 $1.2$，由余弦定理 $\cos\theta = \frac{4.04 + 5 - 1.44}{2\sqrt{4.04\cdot 5}} \approx 0.8455 \implies \theta \approx 32.27^\circ$。

因此边翻转使最小内角从 $25.25^\circ$ 严格增大至 $26.57^\circ$，验证了定理 20.3。

**20.2.** 设三角形 $T=(p_1,p_2,p_3)$ 按逆时针排列，边向量 $e_{23}=p_3-p_2$、$e_{31}=p_1-p_3$、$e_{12}=p_2-p_1$ 满足 $e_{23}+e_{31}+e_{12}=0$。记 $v^\perp$ 表示将平面向量 $v=(v_x,v_y)$ 逆时针旋转 $\frac{\pi}{2}$ 所得向量 $(-v_y,v_x)$，它指向逆时针三角形内部。

对任意点 $p\in T$，其重心坐标 $\varphi_1(p)$ 等于子三角形 $(p,p_2,p_3)$ 与 $T$ 的有向面积之比：

$$
\varphi_1(p) = \frac{\det(p_2-p,\, p_3-p)}{2A}
  = \frac{\langle p - p_2,\, e_{23}^\perp\rangle}{2A}.
$$

（检验：$p=p_2$ 或 $p_3$ 时分子为 $0$；$p=p_1$ 时 $\langle p_1-p_2, e_{23}^\perp\rangle = \det(e_{23}, p_1-p_2) = 2A$，故 $\varphi_1(p_1)=1$。）对 $p$ 取梯度立即得常向量

$$
\nabla\varphi_1 = \frac{1}{2A} e_{23}^\perp,
  \quad
  \nabla\varphi_2 = \frac{1}{2A} e_{31}^\perp,
  \quad
  \nabla\varphi_3 = \frac{1}{2A} e_{12}^\perp.
$$

由于逆时针旋转 $\frac{\pi}{2}$ 保持欧氏内积，计算 $\nabla\varphi_1$ 与 $\nabla\varphi_2$ 的积分：

$$
\int_T \langle\nabla\varphi_1, \nabla\varphi_2\rangle\,\mathrm{d} A
  = A\cdot\frac{\langle e_{23}^\perp, e_{31}^\perp\rangle}{4A^2}
  = \frac{\langle p_3-p_2,\, p_1-p_3\rangle}{4A}.
$$

注意到顶点 $p_3$ 处的两条出射边为 $p_2-p_3 = -e_{23}$ 与 $p_1-p_3 = e_{31}$，夹角为内角 $\theta_3$，且 $2A = |e_{23}|\,|e_{31}|\sin\theta_3$，故

$$
\int_T \langle\nabla\varphi_1, \nabla\varphi_2\rangle\,\mathrm{d} A
  = -\frac{|e_{23}|\,|e_{31}|\cos\theta_3}{2|e_{23}|\,|e_{31}|\sin\theta_3}
  = -\frac{1}{2}\cot\theta_3.
$$

最后，由于三个帽函数恒满足 $\varphi_1 + \varphi_2 + \varphi_3 \equiv 1$，故 $\nabla\varphi_1 = -(\nabla\varphi_2 + \nabla\varphi_3)$，由此立得

$$
\begin{aligned}
\int_T |\nabla\varphi_1|^2\,\mathrm{d} A
  &= -\int_T \langle\nabla\varphi_1, \nabla\varphi_2\rangle\,\mathrm{d} A
     -\int_T \langle\nabla\varphi_1, \nabla\varphi_3\rangle\,\mathrm{d} A \\
  &= \frac{1}{2}\bigl(\cot\theta_3 + \cot\theta_2\bigr).
\end{aligned}
$$

**20.3.** 记内部顶点数、边界顶点数、内部边数、边界边数分别为 $|V_{\mathrm{int}}|,\,|V_\partial|,\,|E_{\mathrm{int}}|,\,|E_\partial|$，则 $|V| = |V_{\mathrm{int}}| + |V_\partial|$，$|E| = |E_{\mathrm{int}}| + |E_\partial|$。

因边界 $\partial K$ 是若干条互不相交的闭多边形环，每条环上顶点数等于边数，故有

$$
|V_\partial| = |E_\partial|.
$$

另一方面，对三角形与边做关联双计数：每个三角形有 $3$ 条边，每条内部边恰好邻接 $2$ 个三角形，每条边界边恰好邻接 $1$ 个三角形，因此

$$
3|F| = 2|E_{\mathrm{int}}| + |E_\partial| = 2|E| - |E_\partial|.
$$

现在直接将内部角亏与边界测地曲率相加，并利用所有三角形内角之和等于 $\pi|F|$：

$$
\begin{aligned}
\sum_{v\in\mathrm{int}(K)} K_v + \sum_{v\in\partial K} k_g(v)
  &= \sum_{v\in\mathrm{int}(K)}\!\left(2\pi - \sum_{f\ni v}\theta_{v,f}\right)
   + \sum_{v\in\partial K}\!\left(\pi - \sum_{f\ni v}\theta_{v,f}\right) \\
  &= 2\pi|V_{\mathrm{int}}| + \pi|V_\partial| - \sum_{f\in F}\sum_{v\in f}\theta_{v,f} \\
  &= 2\pi|V| - \pi|V_\partial| - \pi|F|.
\end{aligned}
$$

联立上述 $|V_\partial|=|E_\partial|$ 与 $3|F|=2|E|-|E_\partial|$，得 $|V_\partial|+|F|=|E_\partial|+|F|=2|E|-2|F|$，代入上式，立得

$$
\sum_{v\in\mathrm{int}(K)} K_v + \sum_{v\in\partial K} k_g(v)
  = 2\pi|V| - \pi(2|E| - 2|F|)
  = 2\pi(|V| - |E| + |F|) = 2\pi\chi(K),
$$

证毕。

**20.4.** 对边长为 $1$ 的正三角形三顶点 $P=\{p_1,p_2,p_3\}\subset{\mathbb{R}}^2$：

- **Čech 复形 $\check{C}_\varepsilon(P)$**：两球相交当且仅当 $2\varepsilon \ge 1$，即 $\varepsilon \ge \frac{1}{2}$；三球公共交非空当且仅当半径不小于正三角形的外接圆半径 $R = \frac{1}{\sqrt{3}}$。故
  
$$
\check{C}_\varepsilon(P) =
    \begin{cases}
      \{\{p_1\},\{p_2\},\{p_3\}\} \text{（仅 3 顶点）}, & 0 \le \varepsilon < \frac{1}{2}, \\
      \text{空心三角形（3 顶点 + 3 边）}, & \frac{1}{2} \le \varepsilon < \frac{1}{\sqrt{3}}, \\
      \text{实心 2-单纯形 } \Delta^2, & \varepsilon \ge \frac{1}{\sqrt{3}}.
    \end{cases}
$$
- **Vietoris–Rips 复形 $\operatorname{VR}_\delta(P)$**：任两顶点距离皆为 $1$，一旦 $\delta \ge 1$ 所有三条边同时出现，作为团复形立刻添入 $2$-单纯形：
  
$$
\operatorname{VR}_\delta(P) =
    \begin{cases}
      \{\{p_1\},\{p_2\},\{p_3\}\}, & 0 \le \delta < 1, \\
      \text{实心 2-单纯形 } \Delta^2, & \delta \ge 1.
    \end{cases}
$$

检验夹逼关系 $\check{C}_\varepsilon(P) \subseteq \operatorname{VR}_{2\varepsilon}(P) \subseteq \check{C}_{2\varepsilon}(P)$：取 $\varepsilon = \frac{1}{2}$，则 $\check{C}_{1/2}(P)$ 为空心三角形，$\operatorname{VR}_1(P) = \Delta^2$，$\check{C}_1(P) = \Delta^2$，严格满足 $\check{C}_{1/2} \subsetneq \operatorname{VR}_1 = \check{C}_1$；而当 $\varepsilon \in [\frac{1}{2}, \frac{1}{\sqrt{3}})$ 时，$\operatorname{VR}_{2\varepsilon}(P) = \Delta^2$ 已经包含 $2$-单纯形，故需要右侧 Čech 半径至少达到 $\frac{1}{\sqrt{3}} = \frac{2}{\sqrt{3}}\cdot\frac{1}{2}$，这正是欧氏平面 Jung 定理给出的精确最小外接圆半径系数 $\frac{2}{\sqrt{3}}$（一般 ${\mathbb{R}}^d$ 中为 $\sqrt{\frac{2d}{d+1}}$）。但在一般抽象度量空间中，若取三点空间 $(P,d)$ 自身为环境度量空间（无额外中心点），只要两两距离为 $1$，任何半径 $r < 1$ 的三球交皆为空（因每球仅含单点），直到 $r = 1 = 2\cdot\frac{1}{2}$ 才首次三球相交，故系数 $2$ 对一般度量空间不可进一步收紧。

**20.5.** (1) 按 $(f(\sigma),\dim\sigma)$ 将 $11$ 个单纯形排序编号：

$$
\begin{aligned}
&0:v_0(0),\ 1:v_1(0),\ 2:v_2(0),\ 3:v_3(0), \\
  &4:e_{01}(1),\ 5:e_{12}(1),\ 6:e_{23}(2),\ 7:e_{30}(2),\ 8:e_{02}(3), \\
  &9:t_{012}(4),\ 10:t_{023}(5).
\end{aligned}
$$

在 $\mathbb{F}_2$ 上写出 1-链边缘矩阵 $\partial_1$（行 $0\text{--}3$，列 $4\text{--}8$）与 2-链边缘矩阵 $\partial_2$（行 $4\text{--}8$，列 $9\text{--}10$）：

$$
\partial_1 =
  \begin{pmatrix}
    1 & 0 & 0 & 1 & 1 \\
    1 & 1 & 0 & 0 & 0 \\
    0 & 1 & 1 & 0 & 1 \\
    0 & 0 & 1 & 1 & 0
  \end{pmatrix},
  \qquad
  \partial_2 =
  \begin{pmatrix}
    1 & 0 \\
    1 & 0 \\
    0 & 1 \\
    0 & 1 \\
    1 & 1
  \end{pmatrix}.
$$

对 $\partial_1$ 从左向右执行标准列约简：

- 列 4 ($e_{01}$)：$\{0,1\}$，$\mathrm{low}(4)=1$，配对 $(v_1,e_{01}) \mapsto (0,1)\in\mathrm{Dgm}_0$；
- 列 5 ($e_{12}$)：$\{1,2\}$，$\mathrm{low}(5)=2$，配对 $(v_2,e_{12}) \mapsto (0,1)\in\mathrm{Dgm}_0$；
- 列 6 ($e_{23}$)：$\{2,3\}$，$\mathrm{low}(6)=3$，配对 $(v_3,e_{23}) \mapsto (0,2)\in\mathrm{Dgm}_0$；
- 列 7 ($e_{30}$)：初为 $\{0,3\}$，$\mathrm{low}=3=\mathrm{low}(6)$，加列 6 得 $\{0,2\}$；$\mathrm{low}=2=\mathrm{low}(5)$，加列 5 得 $\{0,1\}$；$\mathrm{low}=1=\mathrm{low}(4)$，加列 4 得 $\emptyset$（零列，$e_{30}$ 创造 $H_1$ 圈）；
- 列 8 ($e_{02}$)：初为 $\{0,2\}$，加列 5 得 $\{0,1\}$，加列 4 得 $\emptyset$（零列，$e_{02}$ 创造第二个 $H_1$ 圈）。

顶点 $v_0$ 未被配对，故得本质点 $(0,\infty)\in\mathrm{Dgm}_0$。

对 $\partial_2$ 从左向右执行列约简：

- 列 9 ($t_{012}$)：$\{4,5,8\}$，$\mathrm{low}(9)=8$，配对 $(e_{02}, t_{012}) \mapsto (3, 4)\in\mathrm{Dgm}_1$；
- 列 10 ($t_{023}$)：初为 $\{6,7,8\}$，$\mathrm{low}=8=\mathrm{low}(9)$，加列 9 得 $\{4,5,6,7\}$，$\mathrm{low}(10)=7$，配对 $(e_{30}, t_{023}) \mapsto (2, 5)\in\mathrm{Dgm}_1$。

综上所述，完整持续图为：

$$
\mathrm{Dgm}_0(f) = \{(0,1), (0,1), (0,2), (0,\infty)\}, \quad
  \mathrm{Dgm}_1(f) = \{(2,5), (3,4)\}.
$$

(2) 将 $f(e_{02})$ 改为 $3.4$ 后，单纯形排序次序（$e_{30}(2) < e_{02}(3.4) < t_{012}(4) < t_{023}(5)$）完全不变，故列约简配对不变，仅点 $(3,4)$ 移动为 $(3.4, 4)$：

$$
\mathrm{Dgm}_1(g) = \{(2,5),\ (3.4, 4)\}.
$$

考察双射匹配：点 $(2,5)$ 与 $(2,5)$ 配对代价为 $0$；点 $(3,4)$ 若与 $(3.4,4)$ 配对，代价为 $\max(|3-3.4|, |4-4|) = 0.4$；若尝试将 $(3,4)$ 与 $(3.4,4)$ 各自配对至对角线 $\Delta$，代价分别为半寿命 $\frac{4-3}{2}=0.5$ 与 $\frac{4-3.4}{2}=0.3$，极大代价为 $\max(0.5,0.3)=0.5 > 0.4$。因此最优匹配瓶颈距离精确等于

$$
d_{\mathrm{B}}\bigl(\mathrm{Dgm}_1(f), \mathrm{Dgm}_1(g)\bigr) = 0.4 = \|f - g\|_\infty,
$$

恰好取到稳定性定理 20.14 中的等号，说明该上界是紧的。

**20.6.** 基于正八面体多层级细分球面网格实现测地线热方法，全部采用纯 `numpy`/`scipy` 稀疏求解：

```python
import numpy as np
from scipy.sparse import lil_matrix, diags
from scipy.sparse.linalg import spsolve

# 测地线热方法计算单位球面测地距离
def sphere_mesh(levels=3):
    V = np.array([[1,0,0], [-1,0,0], [0,1,0],
                  [0,-1,0], [0,0,1], [0,0,-1]], float)
    F = np.array([[0,2,4], [2,1,4], [1,3,4], [3,0,4],
                  [2,0,5], [1,2,5], [3,1,5], [0,3,5]], int)
    for _ in range(levels):
        em, verts, nF = {}, V.tolist(), []
        def mid(i, j):
            key = (i, j) if i < j else (j, i)
            if key not in em:
                p = 0.5 * (V[i] + V[j])
                p /= np.linalg.norm(p)
                em[key] = len(verts)
                verts.append(p.tolist())
            return em[key]
        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            nF.extend([[a, ab, ca], [b, bc, ab],
                       [c, ca, bc], [ab, bc, ca]])
        V, F = np.array(verts), np.array(nF, int)
    return V, F

def cot_vec(u, v):
    return np.dot(u, v) / np.linalg.norm(np.cross(u, v))

def heat_geodesic(V, F, src=4):
    n = len(V)
    L = lil_matrix((n, n), dtype=float)
    M = np.zeros(n, dtype=float)
    elens = []
    for i, j, k in F:
        pi, pj, pk = V[i], V[j], V[k]
        e0, e1, e2 = pj - pi, pk - pj, pi - pk
        elens.extend([np.linalg.norm(e0), np.linalg.norm(e1),
                      np.linalg.norm(e2)])
        area = 0.5 * np.linalg.norm(np.cross(e0, -e2))
        M[[i, j, k]] += area / 3.0
        for a, b, c in [(i, j, k), (j, k, i), (k, i, j)]:
            w = 0.5 * cot_vec(V[a] - V[c], V[b] - V[c])
            L[a, b] -= w; L[b, a] -= w
            L[a, a] += w; L[b, b] += w
    L = L.tocsc()
    t = float(np.mean(elens))**2
    rhs = np.zeros(n); rhs[src] = 1.0
    u = spsolve(diags(M, format='csc') + t * L, rhs)
    divX = np.zeros(n)
    for i, j, k in F:
        p = [V[i], V[j], V[k]]
        nrm = np.cross(p[1] - p[0], p[2] - p[0])
        a2 = np.linalg.norm(nrm)
        N = nrm / a2
        grad = (u[i] * np.cross(N, p[2] - p[1]) +
                u[j] * np.cross(N, p[0] - p[2]) +
                u[k] * np.cross(N, p[1] - p[0])) / a2
        gn = np.linalg.norm(grad)
        X = -grad / gn if gn > 1e-15 else np.zeros(3)
        idx = [i, j, k]
        for m in range(3):
            a, b, c = idx[m], idx[(m+1)%3], idx[(m+2)%3]
            c1 = cot_vec(V[a] - V[c], V[b] - V[c])
            c2 = cot_vec(V[a] - V[b], V[c] - V[b])
            divX[a] += 0.5 * (c1 * np.dot(V[b] - V[a], X) +
                              c2 * np.dot(V[c] - V[a], X))
    # 固定参考点 0 消去常数零模，得正定约化矩阵
    free = list(range(1, n))
    phi = np.zeros(n)
    phi[free] = spsolve(L[free][:, free], -divX[free])
    return phi - phi[src]

for lv in [2, 3, 4]:
    V, F = sphere_mesh(lv)
    phi = heat_geodesic(V, F, src=4)
    ex = np.arccos(np.clip(V[:, 2], -1.0, 1.0))
    err = np.abs(phi - ex)
    print(f'lv={lv} |V|={len(V):4d} mean={np.mean(err):.5f} '
          f'max={np.max(err):.5f} south={phi[5]:.5f}')
```

**实际运行输出与解读**：

- `lv=2 |V|=  66 mean=0.09739 max=0.20257 south=2.93903`
- `lv=3 |V|= 258 mean=0.04919 max=0.10432 south=3.03728`
- `lv=4 |V|=1026 mean=0.02628 max=0.05595 south=3.08564`

由于闭球面网格上的余切刚度矩阵 $L$ 仅半正定且满足 $L\mathbf{1}=0$，代码固定参考顶点 $0$ 并将求解限制在其余自由顶点上，使约化矩阵 `L[free][:, free]` 成为与源点无关的对称正定可逆矩阵，解出后再整体平移 `phi - phi[src]` 以满足 $\phi(p_0)=0$。球面网格每次细分后，平均边长 $h$ 约减半，全网格平均测地距离误差与最大误差也大致减半，在这三个层级上呈一阶收敛趋势，南极点测地距离由 $2.93903 \to 3.03728 \to 3.08564$ 稳步逼近精确大圆距离 $\pi \approx 3.14159$，表明仅需两次稀疏线性求解即可将热核短时渐近转化为实用的全局测地距离求解器。

## 第 21 章

**21.1.** 记万有覆叠映射为 $\pi : {\mathbb{R}}^2 \to {\mathbb{T}}^2 = {\mathbb{R}}^2/{\mathbb{Z}}^2$。因 $J$ 是平移不变的标准复结构，$\pi$ 是局部全纯覆叠映射，从而任何以单连通曲面 $\Sigma$ 为定义域的 $J$-全纯曲线 $u : \Sigma \to {\mathbb{T}}^2$ 固定基点的提升后均唯一提升为通常全纯函数 $\tilde u : \Sigma \to {\mathbb{C}} \cong {\mathbb{R}}^2$，且每条闭直线 $L_j$ 在 ${\mathbb{R}}^2$ 中的原像是一族彼此平行的等距直线 $\mathcal{L}_j$。

  **(1) 无非常值全纯双角形**。设 $u : \mathbb{D} \to {\mathbb{T}}^2$ 是连接 $x, y \in L_0 \cap L_1$ 的 $J$-全纯双角形，两段边界弧 $\gamma_0, \gamma_1$ 分别映入 $L_0, L_1$。因 $\mathbb{D}$ 单连通，提升 $\tilde u : \mathbb{D} \to {\mathbb{C}}$ 全纯；由 $\gamma_0, \gamma_1$ 连通性，$\tilde u(\gamma_0)$ 必落在 $\mathcal{L}_0$ 中某一条直线 $\ell_0$ 上，而 $\tilde u(\gamma_1)$ 必落在 $\mathcal{L}_1$ 中某一条直线 $\ell_1$ 上。因 $L_0, L_1$ 不平行，欧氏平面中两不平行直线 $\ell_0, \ell_1$ 仅交于唯一一点 $p \in {\mathbb{R}}^2$，迫使两顶点均提升至 $p$（从而 $x = y$），且 $\tilde u(\partial\mathbb{D}) \subseteq \ell_0 \cup \ell_1$。由于 $\tilde\omega = \mathrm{d}(x\,\mathrm{d} y)$ 在 ${\mathbb{R}}^2$ 上恰当，且一维并集 $\ell_0 \cup \ell_1$ 可沿射线收缩至 $p$（从而任何闭 $1$-形式在 $\ell_0 \cup \ell_1$ 上恰当），Stokes 定理给出
  
$$
\int_{\mathbb{D}} u^*\omega = \int_{\partial\mathbb{D}} \tilde u^*(x\,\mathrm{d} y) = 0.
$$

  由命题 21.2，$E(u) = 0$，即 $u$ 必为常值映射。因此 $\mu^1 = 0$。

  **(2) 无非常值全纯圆盘**。若 $u : (\mathbb{D}, \partial\mathbb{D}) \to ({\mathbb{T}}^2, L_0)$ 为 $J$-全纯圆盘，则提升 $\tilde u(\partial\mathbb{D})$ 落入单条直线 $\ell_0 \subset {\mathbb{R}}^2$ 上。直线可缩且 $x\,\mathrm{d} y$ 沿 $\ell_0$ 恰当，同样由 $\int_{\mathbb{D}} u^*\omega = \int_{\partial\mathbb{D}} \tilde u^*(x\,\mathrm{d} y) = 0$ 与命题 21.2 立即推出 $u$ 常值，故 $\mathfrak{m}_0(L_0) = 0$。

**21.2.** 取标准单位球面 $S^2 \subset {\mathbb{R}}^3$，面积形式 $\omega = \sin\theta\,\mathrm{d}\theta \wedge \mathrm{d}\varphi$，总面积为 $\int_0^{2\pi}\int_0^\pi \sin\theta\,\mathrm{d}\theta\,\mathrm{d}\varphi = 4\pi$。对任意纬圆 $L_\theta = \{z = \cos\theta\}$（$0 < \theta < \pi$），其所切分出的北球帽 $D_+$ 与南球帽 $D_-$ 面积分别为
  
$$
A_+(\theta) = 2\pi(1 - \cos\theta), \qquad A_-(\theta) = 2\pi(1 + \cos\theta),
$$

  满足 $A_+ + A_- = 4\pi$。圆盘在两球帽内部的映射次数都非负，Maslov 指标为两次数之和的两倍（每个球帽的指标为 $2$），故指标 $2$ 时必恰好覆盖一个球帽一次。由 Riemann 映射定理，模去重参数化后，过 $L_\theta$ 上任一点恰有 $D_+$ 与 $D_-$ 两个 Maslov-$2$ 全纯圆盘，且二者诱导相反的边界定向 $+L_\theta$ 与 $-L_\theta$；依题设两圆盘同取 $+1$，赋予 holonomy 为 $\zeta \in \mathrm{U}(1)$ 的平坦线丛后给出 Landau–Ginzburg 超势
  
$$
W(\zeta) = \zeta T^{A_+(\theta)} + \zeta^{-1} T^{A_-(\theta)}, \qquad \mathfrak{m}_0(L_\theta, \zeta) = W(\zeta)\cdot \mathbf{1}_{L_\theta}.
$$

  因 $\mathfrak{m}_0$ 为单元的标量倍，自配对满足 $(\mu^1)^2 = (\mathfrak{m}_0 - \mathfrak{m}_0) = 0$。为计算 $HF^*((L_\theta, \zeta), (L_\theta, \zeta))$，取以 $q=\mathbf{1}_{L_\theta}$ 和 $p\in H^1(L_\theta)$（$\int_{L_\theta}p=1$）为基的上同调模型。常值部分的微分为零。给圆盘边界增加一个输入标记并插入 $p$，沿边界积分得到 $\int_{\partial D_\pm}p=\pm1$，所以两项的符号相反，系数正是 $\zeta\,\partial W/\partial\zeta$：
  
$$
\mu^1(p) = \bigl(\zeta T^{A_+(\theta)} - \zeta^{-1} T^{A_-(\theta)}\bigr)\,q, \qquad \mu^1(q) = 0.
$$

  **(a) 赤道（$\theta = \pi/2$）**：$\cos(\pi/2) = 0$，故 $A_+ = A_- = 2\pi$，$W(\zeta) = (\zeta + \zeta^{-1})T^{2\pi}$，而
  
$$
\mu^1(p) = (\zeta - \zeta^{-1})\,T^{2\pi}\,q.
$$

  当且仅当 $\zeta = \zeta^{-1}$，即 $\zeta = \pm 1$（恰对应超势 $W(z) = z + T^{4\pi}/z$ 在 $z = \zeta T^{2\pi}$ 处的两个临界点 $z = \pm T^{2\pi}$）时，$\mu^1 = 0$，从而
  
$$
HF^*\bigl((L_{\pi/2}, \pm 1),\, (L_{\pi/2}, \pm 1)\bigr) \cong H^*(S^1; \Lambda_{\mathrm{Nov}}) \cong \Lambda_{\mathrm{Nov}}^2 \ne 0.
$$

  此时 $\mathfrak{m}_0 = \pm 2T^{2\pi}\mathbf{1}_L \ne 0$（弱无障碍），且非零 Floer 上同调表明赤道不可被任何 Hamiltonian 同痕移离自身。

  **(b) 非赤道纬圆（$\theta = \pi/3$）**：$\cos(\pi/3) = \frac{1}{2}$，故 $A_+ = \pi,\ A_- = 3\pi$，而
  
$$
\mu^1(p) = \bigl(\zeta T^\pi - \zeta^{-1} T^{3\pi}\bigr)\,q = \zeta T^\pi\bigl(1 - \zeta^{-2} T^{2\pi}\bigr)\,q.
$$

  对任意 $\zeta \in \mathrm{U}(1)$，因 $T^{2\pi}$ 具有严格正估值 $2\pi > 0$，级数 $(1 - \zeta^{-2} T^{2\pi})^{-1} = \sum_{k=0}^\infty \zeta^{-2k} T^{2k\pi}$ 在 Novikov 域 $\Lambda_{\mathrm{Nov}}$ 内绝对收敛，故 $\zeta T^\pi - \zeta^{-1} T^{3\pi}$ 恒为可逆元。于是 $\mu^1 : \Lambda_{\mathrm{Nov}}\cdot p \to \Lambda_{\mathrm{Nov}}\cdot q$ 为同构，立得 $HF^*((L_{\pi/3}, \zeta), (L_{\pi/3}, \zeta)) = 0$。

  几何上，绕 $x$-轴旋转 $\pi$ 弧度的 $\mathrm{SO}(3)$-等距 $R_x(\pi)$ 由光滑 Hamiltonian $H(x, y, z) = -\pi x$ 的时间-$1$ 流生成（故属 $\operatorname{Ham}(S^2, \omega)$）；它把北纬圆 $L_{\pi/3} = \{z = \frac{1}{2}\}$ 映为南纬圆 $L_{2\pi/3} = \{z = -\frac{1}{2}\}$，两者完全不相交，直观印证了 $HF^*(L_{\pi/3}, L_{\pi/3}) = 0$。

**21.3.** 按定义 21.9，约定 $\mu^0 = 0$，约化度数 $\|a\| = |a| - 1$，并注意 $\deg(\mu^m) = 2 - m$（即 $|\mu^2(a_3, a_2)| = |a_3| + |a_2|$）。

  **(1) 展开 $k = 1, 2, 3$ 的 $A_\infty$-关系**：
  
- *$k = 1$*（仅 $\ell = 1, j = 0$）：
    
$$
\mu^1(\mu^1(a_1)) = 0.
$$
- *$k = 2$*（$(\ell, j) \in \{(2, 0), (1, 0), (1, 1)\}$）：
    
$$
\mu^1(\mu^2(a_2, a_1)) + \mu^2(a_2, \mu^1(a_1)) + (-1)^{\|a_1\|} \mu^2(\mu^1(a_2), a_1) = 0.
$$
- *$k = 3$*（共 $6$ 项）：
    
$$
\begin{aligned}
        &\mu^1(\mu^3(a_3, a_2, a_1))
        + \mu^2(a_3, \mu^2(a_2, a_1)) + (-1)^{\|a_1\|}\mu^2(\mu^2(a_3, a_2), a_1) \\
        &+ \mu^3(a_3, a_2, \mu^1(a_1)) + (-1)^{\|a_1\|}\mu^3(a_3, \mu^1(a_2), a_1) \\
        &+ (-1)^{\|a_1\| + \|a_2\|}\mu^3(\mu^1(a_3), a_2, a_1) = 0.
      \end{aligned}
$$

  **(2) 上同调乘积良定义性**。在链层定义 $a_2 \cdot a_1 \coloneqq (-1)^{|a_1|} \mu^2(a_2, a_1)$。若 $\mu^1(a_1) = \mu^1(a_2) = 0$，由 $k = 2$ 关系立即得 $\mu^1(\mu^2(a_2, a_1)) = 0$，故闭元乘积仍闭。若 $a_1 = \mu^1(b_1)$ 且 $\mu^1(a_2) = 0$，在 $k = 2$ 中以 $b_1$ 代入得
  
$$
\mu^2(a_2, \mu^1(b_1)) = -\mu^1(\mu^2(a_2, b_1)) \in \operatorname{im}(\mu^1).
$$

  若 $a_2 = \mu^1(b_2)$ 且 $\mu^1(a_1) = 0$，在 $k = 2$ 中以 $b_2$ 代入得
  
$$
\mu^2(\mu^1(b_2), a_1) = -(-1)^{\|a_1\|}\mu^1(\mu^2(b_2, a_1)) \in \operatorname{im}(\mu^1).
$$

  故恰当元在闭元下构成双边理想，$[a_2] \cdot [a_1] \coloneqq (-1)^{|a_1|}[\mu^2(a_2, a_1)]$ 在上同调类上良定义。

  **(3) 严格结合律**。设 $a_1, a_2, a_3$ 皆为闭元（$\mu^1(a_i) = 0$）。此时 $k = 3$ 关系中后三项全为零，得
  
$$
\mu^2(a_3, \mu^2(a_2, a_1)) + (-1)^{\|a_1\|}\mu^2(\mu^2(a_3, a_2), a_1) = -\mu^1(\mu^3(a_3, a_2, a_1)) \in \operatorname{im}(\mu^1).
$$

  利用 $|\mu^2(a_3, a_2)| = |a_3| + |a_2|$ 展开两组乘积符号：
  
$$
\begin{aligned}
      a_3 \cdot (a_2 \cdot a_1) &= (-1)^{|a_1|}(-1)^{|a_1|+|a_2|}\mu^2(a_3, \mu^2(a_2, a_1)) = (-1)^{|a_2|}\mu^2(a_3, \mu^2(a_2, a_1)), \\
      (a_3 \cdot a_2) \cdot a_1 &= (-1)^{|a_2|}(-1)^{|a_1|}\mu^2(\mu^2(a_3, a_2), a_1).
    \end{aligned}
$$

  因 $(-1)^{|a_2|} \cdot (-1)^{\|a_1\|} = (-1)^{|a_1| + |a_2| - 1} = -(-1)^{|a_1| + |a_2|}$，两式相减给出
  
$$
\begin{aligned}
      a_3 \cdot (a_2 \cdot a_1) - (a_3 \cdot a_2) \cdot a_1
      &= (-1)^{|a_2|}\Bigl[\mu^2(a_3, \mu^2(a_2, a_1)) + (-1)^{\|a_1\|}\mu^2(\mu^2(a_3, a_2), a_1)\Bigr] \\
      &= (-1)^{|a_2|+1}\mu^1(\mu^3(a_3, a_2, a_1)) \in \operatorname{im}(\mu^1).
    \end{aligned}
$$

  因此在 $H^*(\mathcal{F}uk(M))$ 中 $[a_3]\cdot([a_2]\cdot[a_1]) = ([a_3]\cdot[a_2])\cdot[a_1]$ 严格成立。

**21.4.** **(a)** 设 $\Sigma$ 为闭 Riemann 面（$\partial\Sigma = \emptyset$），$u : (\Sigma, j) \to M$ 为 $J$-全纯曲线。由命题 21.2，
  
$$
E(u) = \int_\Sigma u^*\omega = \langle [\omega],\, [u]\rangle.
$$

  若 $\omega = \mathrm{d}\lambda$ 为恰当形式，由 Stokes 定理（第 3.2 节）得 $\int_\Sigma u^*\omega = \int_\Sigma \mathrm{d}(u^*\lambda) = \int_{\partial\Sigma} u^*\lambda = 0$。更一般地，只要同调类 $[u] = 0 \in H_2(M; {\mathbb{R}})$（或 $\omega|_{\pi_2(M)} = 0$ 且 $\Sigma = S^2$），就有 $\langle [\omega], [u]\rangle = 0$，从而 $E(u) = 0$。再次由命题 21.2 知 $\mathrm{d} u \equiv 0$，故在 $\Sigma$ 的每个连通分量上 $u$ 必为常值映射。

  **(b)** 考虑余切丛 $M = T^*Q$，其典范 Liouville $1$-形式在局部正则坐标 $(q^1, \dots, q^n, p_1, \dots, p_n)$ 下为 $\theta = \sum_{i=1}^n p_i\,\mathrm{d} q^i$，标准辛形式为 $\omega = -\mathrm{d}\theta$（第 8.1 节）。零截面 $Q = \{p = 0\} \subset T^*Q$ 显然满足 $\theta|_Q \equiv 0$。设 $u : (\mathbb{D}, \partial\mathbb{D}) \to (T^*Q, Q)$ 为任意 $J$-全纯圆盘（其中 $J \in \mathcal{J}(T^*Q, \omega)$）。应用命题 21.2 与 Stokes 定理：
  
$$
E(u) = \int_{\mathbb{D}} u^*\omega = -\int_{\mathbb{D}} \mathrm{d}(u^*\theta) = -\int_{\partial\mathbb{D}} u^*(\theta|_Q) = 0.
$$

  因此 $E(u) = 0$，$u$ 必为常值映射（同样地，任何精确 Lagrangian 子流形 $[\theta|_L] = 0 \in H^1_{\mathrm{dR}}(L)$ 皆满足 $\int_{\mathbb{D}} u^*\omega = -\int_{\partial\mathbb{D}} u^*\theta = 0$，从而 $\mathfrak{m}_0(L) = 0$）。

**21.5.** **(a)** 依次求四条相邻直线在万有覆叠 ${\mathbb{R}}^2$ 中的交点：
  
- $L_0 \cap L_1$：$0 = x \implies p_{01} = (0, 0)$；
- $L_1 \cap L_2$：$x = b \implies p_{12} = (b, b)$；
- $L_2 \cap L_3$：$b = x + c \implies p_{23} = (b - c, b)$；
- $L_3 \cap L_0$：$x + c = 0 \implies p_{30} = (-c, 0)$。

  四边向量依次为 $p_{01} - p_{30} = (c, 0)$（沿 $L_0$）、$p_{12} - p_{01} = (b, b)$（沿 $L_1$）、$p_{23} - p_{12} = (-c, 0)$（沿 $L_2$）与 $p_{30} - p_{23} = (-b, -b)$（沿 $L_3$）。这构成底边水平长 $c$、高为 $b$ 的平行四边形，带符号面积为 $\det\left(\begin{smallmatrix} c & b \\ 0 & b \end{smallmatrix}\right) = bc > 0$，表明 $p_{30} \to p_{01} \to p_{12} \to p_{23} \to p_{30}$ 严格逆时针经过 $L_0, L_1, L_2, L_3$。因 $0 < b < c < \frac{1}{2}$，$L_0 \parallel L_2$ 与 $L_1 \parallel L_3$ 在 ${\mathbb{T}}^2$ 上两两不相交，故 $CF^*(L_0, L_2) = 0$ 且 $CF^*(L_1, L_3) = 0$，所有中间 $\mu^2$ 乘积全部为零，只余下不可约 $4$-边形贡献 $\mu^3(p_{23}, p_{12}, p_{01})$。

  **(b)** 固定 $\tilde p_{01} = (0, 0)$ 以消除 ${\mathbb{Z}}^2$ 甲板平移自由度，从而锁定 $L_0 : y = 0$ 与 $L_1 : y = x$。因 $p_{12} \in L_1 \cap L_2$ 与 $p_{30} \in L_3 \cap L_0$ 的像分别为 $(b, b)$ 与 $(-c, 0)$，提升直线 $L_2, L_3$ 必形如 $L_2 : y = b + k$（$k \in {\mathbb{Z}}$）与 $L_3 : y = x + c + n$（$n \in {\mathbb{Z}}$），其四顶点为
  
$$
\tilde p_{01} = (0, 0),\quad \tilde p_{12} = (b + k,\, b + k),\quad
    \tilde p_{23} = (b + k - c - n,\, b + k),\quad \tilde p_{30} = (-c - n,\, 0).
$$

  相邻两向量 $\tilde p_{12} - \tilde p_{01} = (b + k, b + k)$ 与 $\tilde p_{01} - \tilde p_{30} = (c + n, 0)$ 给出带符号面积
  
$$
\det\begin{pmatrix} c + n & b + k \\ 0 & b + k \end{pmatrix} = (b + k)(c + n).
$$

  为使四边形为保持逆时针边界顺序 $L_0, L_1, L_2, L_3$ 的正定向凸平行四边形（此时其共形交比唯一对应 $1$-维模空间 $\mathcal{M}_{0, 4} \cong (0, 1)$ 中的一点，固定定义域的 Fredholm 指标为 $2-3=-1$，加上这一维共形参数后为 $0$，由 Riemann 映射定理知模去重参数化后刚性唯一），必须且只需 $b + k$ 与 $c + n$ **同号**：
  
- *第一族（$b + k > 0$ 且 $c + n > 0$）*：因 $0 < b < c < \frac{1}{2}$，等价于 $k \ge 0$ 与 $n \ge 0$，面积为 $(b + k)(c + n)$（首项 $k = n = 0$ 为 $bc$）；
- *第二族（$b + k < 0$ 且 $c + n < 0$）*：令 $k' = -k \ge 1,\ n' = -n \ge 1$，则 $k' - b > 0, n' - c > 0$，经中心反演后仍保持逆时针边序 $L_0, L_1, L_2, L_3$ 与正定向，面积为 $(k' - b)(n' - c)$（首项为 $(1-b)(1-c)$）。

  （而异号象限 $k \ge 0, n < 0$ 与 $k < 0, n \ge 0$ 给出负面积，为反全纯定向，不计入 $\mu^3$。）对所有刚性平行四边形按面积求和即得
  
$$
\mu^3(p_{23}, p_{12}, p_{01}) = \Biggl(\sum_{k \ge 0,\, n \ge 0} \pm T^{(b+k)(c+n)} + \sum_{k' \ge 1,\, n' \ge 1} \pm T^{(k'-b)(n'-c)}\Biggr)\,p_{30}.
$$

  在 $H^*(\mathcal{F}uk({\mathbb{T}}^2))$ 中，只有 $k=n=0$ 给出最小面积 $bc$，故首项无法相消。因两个中间态射空间 $CF^*(L_0,L_2)$ 与 $CF^*(L_1,L_3)$ 均为零，三重 Massey 乘积可定义且不定性为零，其值由该非零 $\mu^3$ 给出；经镜像等价，它精确对应椭圆曲线 $E_\tau$ 上两对 $0$-次与 $-1$-次线丛 $\mathrm{Ext}^*$ 序列之间的三重 Massey 乘积。

**21.6.** 下方脚本扩展第 21.4 节的 `mu2_torus` 函数，完成：(a) 对四元组 $(0, 1, 2, 3)$ 在 $10$ 组随机截距下校验 $A_\infty$-结合性误差 $< 10^{-14}$，并在 $\alpha = 1$ 下核验主导最小面积项劈裂等式；(b) 构造 $(0, 2, 5)$ 的 $5 \times 2 \times 3$ 乘积张量并验证四元组 $(0, 1, 2, 5)$ 的结合恒等式。

```python
import numpy as np

def mu2_torus(m0, b0, m1, b1, m2, b2, alpha=1.0, max_r=25):
    T = np.exp(-alpha)
    d01, d12, d02 = m1 - m0, m2 - m1, m2 - m0
    M = np.zeros((d02, d01, d12))
    for i01 in range(d01):
        x01 = -(b0 - b1 - i01) / d01
        for i12 in range(d12):
            for r in range(-max_r, max_r + 1):
                n3 = i01 + i12 + d12 * r
                x12 = -(b1 + i01 - b2 - n3) / d12
                area = 0.5 * (d01 * d12 / d02) * (x12 - x01) ** 2
                M[n3 % d02, i01, i12] += T ** area
    return M

rng = np.random.default_rng(2026)
# (a) Random shifts for (0, 1, 2, 3)
max_err_rand = 0.0
for _ in range(10):
    b0, b1, b2, b3 = rng.uniform(0, 1, size=4)
    M012 = mu2_torus(0, b0, 1, b1, 2, b2)
    M023 = mu2_torus(0, b0, 2, b2, 3, b3)
    M123 = mu2_torus(1, b1, 2, b2, 3, b3)
    M013 = mu2_torus(0, b0, 1, b1, 3, b3)
    lhs = np.einsum("kji,jlm->klm", M023, M012).reshape(3)
    rhs = np.einsum("kil,ljm->kjm", M013, M123).reshape(3)
    max_err_rand = max(max_err_rand, float(np.max(np.abs(lhs - rhs))))
print(f"(a) 10 random shift trials (0,1,2,3): max err = {max_err_rand:.2e}")

# Verify leading minimal area term matches exact splitting for alpha=1, b=(0, 0.1, 0.2, 0.35)
b0, b1, b2, b3 = 0.0, 0.1, 0.2, 0.35
a012 = 0.5 * (1*1/2) * ((b1 - b2) - (b0 - b1))**2
a023 = 0.5 * (2*1/3) * ((b2 - b3) - (b0 - b2)/2)**2
a123 = 0.5 * (1*1/2) * ((b2 - b3) - (b1 - b2))**2
a013 = 0.5 * (1*2/3) * ((b1 - b3)/2 - (b0 - b1))**2
print(f"    area sum LHS = {a012 + a023:.10f}, RHS = {a123 + a013:.10f}")

# (b) (0, 2, 5) tensor (shape 5x2x3) and associativity for (0, 1, 2, 5)
b0, b1, b2, b3 = 0.0, 0.17, 0.31, 0.53
M012 = mu2_torus(0, b0, 1, b1, 2, b2)      # (2, 1, 1)
M025 = mu2_torus(0, b0, 2, b2, 5, b3)      # (5, 2, 3)
M125 = mu2_torus(1, b1, 2, b2, 5, b3)      # (4, 1, 3)
M015 = mu2_torus(0, b0, 1, b1, 5, b3)      # (5, 1, 4)
lhs_b = np.einsum("kjm,jil->kim", M025, M012).reshape(5, 3)
rhs_b = np.einsum("kil,ljm->kim", M015, M125).reshape(5, 3)
print(f"(b) M025 shape = {M025.shape}, (0,1,2,5) max assoc err = {np.max(np.abs(lhs_b - rhs_b)):.2e}")
```

  **说明**：实测全部 $10$ 组随机截距下 $(0, 1, 2, 3)$ 最大误差为 $1.33 \times 10^{-15} < 10^{-14}$，且三角形劈裂两段面积和严格相等（均为 $0.0008333333$，本质上来自四边形面积的两种三角剖分方式）；第 (b) 问输出 $M_{025}$ 形状为 $(5, 2, 3)$，且 $(0, 1, 2, 5)$ 的 $5 \times 3$ 结合矩阵最大误差为 $6.66 \times 10^{-16}$。

## 第 22 章

**22.1.** **(a)** 对任意 $f, \psi \in C^\infty(S^1) \subset L^2(S^1)$，Leibniz 律给出
  
$$
([D, f]\psi)(\theta) = -i\frac{\mathrm{d}}{\mathrm{d}\theta}\bigl(f(\theta)\psi(\theta)\bigr) + i f(\theta)\psi'(\theta) = -i f'(\theta)\psi(\theta).
$$

  因此 $[D, f]$ 是乘以连续函数 $-i f'$ 的有界乘法算子。在 $L^2(S^1)$ 上，乘法算子 $M_h$ 的算子范数恰为 $\|h\|_\infty = \sup_{\theta \in S^1}|h(\theta)|$（显见 $\|h\psi\|_2 \le \|h\|_\infty \|\psi\|_2$；反之取支集收缩于 $|h|$ 最大点附近极小邻域内的 $L^2$-单位函数序列即可逼近上确界），故 $\|[D, f]\|_{\mathrm{op}} = \|f'\|_\infty$。

  **(b)** 记圆周较短弧长距离为 $d_{S^1}(\theta_1, \theta_2) \coloneqq \min_{k \in {\mathbb{Z}}} |\theta_1 - \theta_2 + 2\pi k| \in [0, \pi]$。

  *上界 $d_D \le d_{S^1}$*：任取 $f \in C^\infty(S^1, {\mathbb{C}})$ 满足 $\|f'\|_\infty \le 1$。选取实现 $d_{S^1}(\theta_1, \theta_2)$ 的较短弧（不妨设 $\theta_2 = \theta_1 + \ell$，$\ell = d_{S^1}(\theta_1, \theta_2) \in [0, \pi]$），则
  
$$
|f(\theta_2) - f(\theta_1)| = \left|\int_{\theta_1}^{\theta_1 + \ell} f'(t)\,\mathrm{d} t\right| \le \int_{\theta_1}^{\theta_1 + \ell} |f'(t)|\,\mathrm{d} t \le \ell = d_{S^1}(\theta_1, \theta_2).
$$

  对全部满足 $\|f'\|_\infty \le 1$ 的 $f$ 取上确界即得 $d_D(\operatorname{ev}_{\theta_1}, \operatorname{ev}_{\theta_2}) \le d_{S^1}(\theta_1, \theta_2)$。

  *下界 $d_D \ge d_{S^1}$*：固定 $\theta_1$，考察实值函数 $g(\theta) \coloneqq d_{S^1}(\theta_1, \theta)$（在 $\theta_1$ 与对跖点 $\theta_1 + \pi$ 处有尖角，全局 $1$-Lipschitz，即 $|g(t) - g(s)| \le d_{S^1}(t, s)$）。取非负光滑 $2\pi$-周期卷积核 $\rho_\varepsilon \in C^\infty(S^1)$（$\int_{S^1} \rho_\varepsilon(s)\,\mathrm{d} s = 1$ 且支集含于 $[-\varepsilon, \varepsilon]$），定义 $f_\varepsilon(\theta) \coloneqq (g * \rho_\varepsilon)(\theta) = \int_{S^1} g(\theta - s)\rho_\varepsilon(s)\,\mathrm{d} s \in C^\infty(S^1)$。则对任意 $\theta, h$：
  
$$
|f_\varepsilon(\theta + h) - f_\varepsilon(\theta)| \le \int_{S^1} |g(\theta + h - s) - g(\theta - s)|\,\rho_\varepsilon(s)\,\mathrm{d} s \le |h|,
$$

  除以 $|h|$ 并令 $h \to 0$ 立得 $\|f'_\varepsilon\|_\infty \le 1$（即 $\|[D, f_\varepsilon]\|_{\mathrm{op}} \le 1$）。此外 $|f_\varepsilon(\theta) - g(\theta)| \le \int_{S^1} d_{S^1}(\theta - s, \theta)\rho_\varepsilon(s)\,\mathrm{d} s \le \varepsilon$，故
  
$$
d_D(\operatorname{ev}_{\theta_1}, \operatorname{ev}_{\theta_2}) \ge |f_\varepsilon(\theta_2) - f_\varepsilon(\theta_1)| \ge |g(\theta_2) - g(\theta_1)| - 2\varepsilon = d_{S^1}(\theta_1, \theta_2) - 2\varepsilon.
$$

  令 $\varepsilon \to 0^+$ 得 $d_D(\operatorname{ev}_{\theta_1}, \operatorname{ev}_{\theta_2}) \ge d_{S^1}(\theta_1, \theta_2)$，从而 $d_D = d_{S^1}$。

**22.2.** **(a)** 设 $a = \operatorname{diag}(a_1, a_2) \in {\mathbb{C}} \oplus {\mathbb{C}}$，$D = \left(\begin{smallmatrix} 0 & m \\ \bar m & 0 \end{smallmatrix}\right)$。直接矩阵乘法得
  
$$
[D, a] = Da - aD = \begin{pmatrix} 0 & m a_2 \\ \bar m a_1 & 0 \end{pmatrix} - \begin{pmatrix} 0 & m a_1 \\ \bar m a_2 & 0 \end{pmatrix}
    = \begin{pmatrix} 0 & m(a_2 - a_1) \\ -\bar m(a_2 - a_1) & 0 \end{pmatrix}.
$$

  计算 $[D, a]^*[D, a] = |m|^2 |a_2 - a_1|^2 I_2$，其最大特征值开方即算子范数：
  
$$
\|[D, a]\|_{\mathrm{op}} = \sqrt{\lambda_{\max}\bigl([D, a]^*[D, a]\bigr)} = |m|\,|a_1 - a_2|.
$$

  因此条件 $\|[D, a]\|_{\mathrm{op}} \le 1$ 严格等价于 $|a_1 - a_2| \le \frac{1}{|m|}$。对纯态 $\varphi_1(a) = a_1, \varphi_2(a) = a_2$ 取上确界得
  
$$
d_D(\varphi_1, \varphi_2) = \sup_{|a_1 - a_2| \le 1/|m|} |a_1 - a_2| = \frac{1}{|m|}
$$

  （由 $a = \operatorname{diag}(0, 1/|m|)$ 精确达到）。

  **(b)** 对任意混合态 $\varphi_t = (1 - t)\varphi_1 + t\varphi_2$（$0 \le t \le 1$），有 $\varphi_t(a) = (1 - t)a_1 + t a_2$，故
  
$$
|\varphi_s(a) - \varphi_t(a)| = |s - t|\,|a_1 - a_2|.
$$

  在 $|a_1 - a_2| \le 1/|m|$ 上取上确界立得 $d_D(\varphi_s, \varphi_t) = \frac{|s - t|}{|m|}$。这表明 ${\mathbb{C}} \oplus {\mathbb{C}}$ 的整个状态空间 $\mathcal{S}({\mathbb{C}} \oplus {\mathbb{C}}) = \{\varphi_t \mid t \in [0, 1]\}$ 在 Connes 度量下被精确等距地实现为欧氏直线中长度为 $1/|m|$ 的闭线段。

**22.3.** **(a)** 记 $\varphi \in \overline{C}^n(\mathcal{A})$ 为归一化上链（凡 $j \ge 1$ 且 $a_j = 1$ 时 $\varphi(a_0, \dots, a_n) = 0$）。在低度数下 $b$ 与 $B = Ns(1 - \lambda) = Ns$ 的显式公式为：
  
- $n = 0$：$(b\varphi)(a_0, a_1) = \varphi(a_0 a_1) - \varphi(a_1 a_0)$，$B\varphi = 0$；
- $n = 1$：$(b\varphi)(a_0, a_1, a_2) = \varphi(a_0 a_1, a_2) - \varphi(a_0, a_1 a_2) + \varphi(a_2 a_0, a_1)$，$(B\varphi)(a_0) = \varphi(1, a_0)$；
- $n = 2$：$(b\varphi)(a_0, a_1, a_2, a_3) = \varphi(a_0 a_1, a_2, a_3) - \varphi(a_0, a_1 a_2, a_3) + \varphi(a_0, a_1, a_2 a_3) - \varphi(a_3 a_0, a_1, a_2)$，$(B\varphi)(a_0, a_1) = \varphi(1, a_0, a_1) - \varphi(1, a_1, a_0)$。

  检验 $b^2=0$：记 $d_i$ 将 $(a_0,\dots,a_r)$ 中相邻的 $a_i,a_{i+1}$ 合为其乘积，末项 $d_r$ 则给出 $(a_ra_0,a_1,\dots,a_{r-1})$。当 $i<j$ 时，$d_i d_j=d_{j-1}d_i$，因为互不相交的两次乘法可交换顺序，相交时用结合律（包括首尾相乘的情形）。故 $b^2\varphi$ 中对应两项分别带符号 $(-1)^{i+j}$ 与 $(-1)^{i+j-1}$，恰好相消。对 $n=1,2$，分别是 $4\cdot3=12$ 项与 $5\cdot4=20$ 项全部配对。

  检验 $B^2 = 0$：对 $n = 2 \to 0$，由归一化条件得 $(B^2\varphi)(a_0) = (B\varphi)(1, a_0) = \varphi(1, 1, a_0) - \varphi(1, a_0, 1) = 0$。一般 $n \ge 2$ 时，$B\varphi$ 的每项在第 $0$ 槽均插入了 $1$，再施 $B$ 则该 $1$ 被移至第 $j \ge 1$ 槽而全归零，故 $B^2 = 0$。

  检验 $bB + Bb = 0$：对 $n = 1 \to 1$，
  
$$
\begin{aligned}
      (bB\varphi)(a_0, a_1) &= (B\varphi)(a_0 a_1) - (B\varphi)(a_1 a_0) = \varphi(1, a_0 a_1) - \varphi(1, a_1 a_0), \\
      (Bb\varphi)(a_0, a_1) &= (b\varphi)(1, a_0, a_1) - (b\varphi)(1, a_1, a_0) \\
      &= [\varphi(a_0, a_1) - \varphi(1, a_0 a_1) + \varphi(a_1, a_0)] - [\varphi(a_1, a_0) - \varphi(1, a_1 a_0) + \varphi(a_0, a_1)] \\
      &= -\varphi(1, a_0 a_1) + \varphi(1, a_1 a_0),
    \end{aligned}
$$

  相加为零。对 $n = 2 \to 2$，$(bB\varphi)(a_0, a_1, a_2) = \varphi(1, a_0a_1, a_2) - \varphi(1, a_2, a_0a_1) - \varphi(1, a_0, a_1a_2) + \varphi(1, a_1a_2, a_0) + \varphi(1, a_2a_0, a_1) - \varphi(1, a_1, a_2a_0)$；而
  
$$
(Bb\varphi)(a_0, a_1, a_2) = (b\varphi)(1, a_0, a_1, a_2) + (b\varphi)(1, a_1, a_2, a_0) + (b\varphi)(1, a_2, a_0, a_1),
$$

  其中 $(b\varphi)(1, x, y, z) = \varphi(x, y, z) - \varphi(1, xy, z) + \varphi(1, x, yz) - \varphi(z, x, y)$，对三个循环排列求和时 $\varphi(x, y, z) - \varphi(z, x, y)$ 首尾相消，余下恰好为 $-(bB\varphi)(a_0, a_1, a_2)$。

  **(b)** 对 $\mathcal{A} = {\mathbb{C}}$，任意 $n \ge 1$ 与 $\varphi \in \overline{C}^n({\mathbb{C}})$ 均满足 $\varphi(a_0, \dots, a_n) = a_0\cdots a_n \varphi(1, 1, \dots, 1) = 0$。故 $\overline{C}^0({\mathbb{C}}) = {\mathbb{C}}$，而对一切 $n \ge 1$ 皆有 $\overline{C}^n({\mathbb{C}}) = 0$。

  在第一象限 $(b, B)$-双复形（$(p, q)$ 处放置 $\overline{C}^{q-p}({\mathbb{C}})$，总度数 $n = p + q$）中，非零项仅出现在对角线 $p = q$ 上（总度数 $n = 2p$ 处为 ${\mathbb{C}}$，一切奇度数处为零），全部微分 $b, B$ 皆为零。因此
  
$$
HC^n({\mathbb{C}}) \cong \begin{cases} {\mathbb{C}}, & n \ge 0 \text{ 为偶数}, \\ 0, & n \text{ 为奇数}, \end{cases}
$$

  且周期算子 $S : HC^{2k}({\mathbb{C}}) \to HC^{2k+2}({\mathbb{C}})$ 为恒等映射 $\mathrm{id}_{\mathbb{C}}$，取直极限得
  
$$
HP^{\mathrm{ev}}({\mathbb{C}}) \cong {\mathbb{C}}, \qquad HP^{\mathrm{odd}}({\mathbb{C}}) = 0,
$$

  精确匹配单点空间的 de Rham 上同调 $H^0(\mathrm{pt}) = {\mathbb{C}},\ H^{>0}(\mathrm{pt}) = 0$。

**22.4.** 由关系 $VU = e^{2\pi i\theta} UV$（记 $\lambda = e^{2\pi i\theta}$），对任意周期函数 $h \in C({\mathbb{R}}/{\mathbb{Z}})$ 有 $V h(U) = h(\lambda U) V$（记平移自同构 $\alpha(h)(x) \coloneqq h(x + \theta)$）与 $V^* h(U) = \alpha^{-1}(h)(U) V^*$（平移 $x \mapsto x - \theta$）。

  **(a) 自伴与幂等等价方程**。因 $f, g$ 为实值函数，$f(U)^* = f(U)$、$g(U)^* = g(U)$ 且 $(g(U)V)^* = V^* g(U)$，故
  
$$
e^* = f(U)^* + (g(U)V)^* + (V^* g(U))^* = f(U) + V^* g(U) + g(U) V = e.
$$

  按 $V$ 的幂次分组展开 $e^2 = (f + gV + V^*g)^2$：
  
$$
\begin{aligned}
      e^2 &= \bigl(f^2 + gVV^*g + V^*g^2 V\bigr)
          + \bigl(fgV + gVf\bigr) + \bigl(V^*gf + fV^*g\bigr)
          + gVgV + V^*gV^*g \\
          &= \bigl(f^2 + g^2 + \alpha^{-1}(g)^2\bigr)
          + g\bigl(f + \alpha(f)\bigr) V + V^* g\bigl(f + \alpha(f)\bigr) \\
          &\quad + g\,\alpha(g)\,V^2 + (V^*)^2 g\,\alpha(g).
    \end{aligned}
$$

  对比 $e = f + gV + V^*g$ 中 $V^0, V^{\pm 1}, V^{\pm 2}$ 各分次分量（它们在 $A_\theta$ 中关于 $C(S^1)$ 自由无关），知 $e^2 = e$ 严格等价于三条函数方程：
  
1. $f(x)^2 + g(x)^2 + g(x - \theta)^2 = f(x)$；
2. $g(x)\bigl(f(x) + f(x + \theta) - 1\bigr) = 0$；
3. $g(x) g(x + \theta) = 0$。

  逐一核验定理 22.9(2) 中所取 $(f, g)$（$0 < \varepsilon < \min(\theta, 1 - \theta)$，使 $[0, \varepsilon]$ 与 $[\theta, \theta + \varepsilon]$ 在 ${\mathbb{R}}/{\mathbb{Z}}$ 上两两不交）：
  
- 核验 (iii)：$\operatorname{supp}(g) \subseteq [0, \varepsilon]$，而 $g(x + \theta) \ne 0$ 蕴含 $x \in (1 - \theta, 1 - \theta + \varepsilon)$；因 $\varepsilon < 1 - \theta$ 且 $\theta + \varepsilon < 1$，二区间在 ${\mathbb{R}}/{\mathbb{Z}}$ 上不交，故 $g(x) g(x + \theta) \equiv 0$。
- 核验 (ii)：仅在 $x \in [0, \varepsilon]$ 上 $g(x)$ 可能非零；此时 $x + \theta \in [\theta, \theta + \varepsilon]$，由定义恰有 $f(x + \theta) = 1 - f(x)$，故 $f(x) + f(x + \theta) - 1 = 0$。
- 核验 (i)：在 $[0, \varepsilon]$ 上，$g(x - \theta) = 0$ 且 $g(x)^2 = f(x) - f(x)^2$，左端 $= f^2 + (f - f^2) + 0 = f$；在 $[\varepsilon, \theta]$ 上，$f = 1, g(x) = g(x - \theta) = 0$，左端 $= 1 = f$；在 $[\theta, \theta + \varepsilon]$ 上，$g(x) = 0$ 且 $x - \theta \in [0, \varepsilon]$，故 $g(x - \theta)^2 = f(x - \theta)(1 - f(x - \theta)) = (1 - f(x))f(x) = f(x) - f(x)^2$，左端 $= f^2 + 0 + (f - f^2) = f$；在 $[\theta + \varepsilon, 1]$ 上，$f = g(x) = g(x - \theta) = 0$，左端 $= 0 = f$。全部满足。

  **(b) 典范迹计算**。由 $\tau(h(U)V^k) = 0$（$\forall k \ne 0$）与 $\tau(h(U)) = \int_0^1 h(x)\,\mathrm{d} x$ 得
  
$$
\tau(e) = \tau(f(U)) = \int_0^1 f(x)\,\mathrm{d} x = \int_0^\varepsilon f(x)\,\mathrm{d} x + \int_\varepsilon^\theta 1\,\mathrm{d} x + \int_\theta^{\theta + \varepsilon} \bigl(1 - f(x - \theta)\bigr)\,\mathrm{d} x.
$$

  末项换元 $t = x - \theta$ 化为 $\varepsilon - \int_0^\varepsilon f(t)\,\mathrm{d} t$，与首项精确抵消，故 $\tau(e) = (\theta - \varepsilon) + \varepsilon = \theta$。

**22.5.** 沿用习题 22.4 记号 $\alpha(h)(x) = h(x + \theta)$ 与支集性质（$\operatorname{supp}(g) \subseteq [0, \varepsilon]$，在 $[0, \varepsilon]$ 上 $f(x + \theta) = 1 - f(x)$）。

  **(a) 展开 $\delta_1(e), \delta_2(e)$ 与提取分次项**。由 $\delta_1(h(U)) = h'(U), \delta_1(V) = \delta_1(V^*) = 0$ 与 $\delta_2(h(U)) = 0, \delta_2(V) = 2\pi i V, \delta_2(V^*) = -2\pi i V^*$，立得
  
$$
\delta_1(e) = f' + g' V + V^* g', \qquad
    \delta_2(e) = 2\pi i\bigl(g V - V^* g\bigr).
$$

  因 $e$ 仅含 $V^0, V^{\pm 1}$，只需提取 $\frac{1}{2\pi i}[\delta_1(e), \delta_2(e)] = [\delta_1(e),\, gV - V^* g]$ 中 $V^0, V^{+1}, V^{-1}$ 三个分次分量：
  
- $V^0$ 分量：$g'V(-V^*g) - (-V^*g)g'V + V^*g'(gV) - gV(V^*g') = 2\bigl(\alpha^{-1}(gg') - gg'\bigr)$；
- $V^{+1}$ 分量：$f'gV - gVf' = g\bigl(f' - \alpha(f')\bigr)V$；
- $V^{-1}$ 分量：$-f'V^*g + V^*gf' = V^*g\bigl(f' - \alpha(f')\bigr)$（使用 $f'V^*g = V^*\alpha(f')g$）。

  **(b) 计算典范迹**。将 $e = f + gV + V^*g$ 与上述换位子相乘并取 $V^0$ 分量积分（利用 $\tau(V^* a V) = \tau(a)$ 与 $\tau(a V \cdot V^* b) = \tau(ab)$）：
  
$$
\frac{1}{2\pi i}\,\tau\bigl(e[\delta_1(e), \delta_2(e)]\bigr)
    = \int_0^1 \Bigl[ 2 f \bigl(\alpha^{-1}(gg') - gg'\bigr)
      + g^2\bigl(f' - \alpha(f')\bigr)
      + \alpha^{-1}\!\bigl(g^2(f' - \alpha(f'))\bigr) \Bigr]\,\mathrm{d} x.
$$

  由 $[0, 1]$ 上积分的平移不变性（$\int_0^1 \alpha^{-1}(H)\,\mathrm{d} x = \int_0^1 H\,\mathrm{d} x$）：
  
- 后两项相等，合并为 $2\int_0^1 g^2\bigl(f' - \alpha(f')\bigr)\,\mathrm{d} x$；在 $\operatorname{supp}(g) \subseteq [0, \varepsilon]$ 上有 $f(x + \theta) = 1 - f(x)$，即 $\alpha(f') = -f'$，故合并项等于 $4\int_0^\varepsilon g^2 f'\,\mathrm{d} x$；
- 第一项结合平移不变性与分部积分（$g(0) = g(\varepsilon) = 0$，边界项为零）：
    
$$
2\int_0^1 \bigl(\alpha(f) - f\bigr)\,gg'\,\mathrm{d} x
      = \int_0^\varepsilon (1 - 2f)(g^2)'\,\mathrm{d} x
      = -\int_0^\varepsilon (-2f')g^2\,\mathrm{d} x
      = 2\int_0^\varepsilon g^2 f'\,\mathrm{d} x.
$$

  两项相加即得 $\frac{1}{2\pi i}\,\tau\bigl(e[\delta_1(e), \delta_2(e)]\bigr) = 6\int_0^\varepsilon g(x)^2 f'(x)\,\mathrm{d} x$。

  **(c) 精确求值**。代入 $g(x)^2 = f(x) - f(x)^2$ 并作换元 $u = f(x)$（$x$ 从 $0$ 增至 $\varepsilon$ 时 $u$ 从 $0$ 连续升至 $1$）：
  
$$
6\int_0^\varepsilon \bigl(f(x) - f(x)^2\bigr) f'(x)\,\mathrm{d} x
    = 6\int_0^1 (u - u^2)\,\mathrm{d} u
    = 6\left[\frac{u^2}{2} - \frac{u^3}{3}\right]_0^1 = 1.
$$

  该整数仅依赖端点值 $f(0) = 0,\ f(\varepsilon) = 1$，完全独立于光滑过渡轮廓 $f$ 的细节与参数 $\theta$ 的数值，亦与第 22.4 节 Fibonacci 逼近序列输出 $c_1 \to 0.998754 \to 1$ 吻合。

**22.6.** 下方脚本遍历 $q \in \{3, 5, 7\}$ 与全部互素磁通 $1 \le p < q/2$，计算 Harper 哈密顿量各能带的 Fukui–Hatsugai–Suzuki Chern 整数、总和、每个能隙的 TKNN 解 $(r, c_r, d_r)$ 及最小正带隙宽度。

```python
import math
import numpy as np

def harper_full(p, q, N=30):
    ks = np.linspace(0, 2 * np.pi, N, endpoint=False)
    vecs = np.zeros((N, N, q, q), dtype=complex)
    vals = np.zeros((N, N, q))
    for i, kx in enumerate(ks):
        for j, ky in enumerate(ks):
            H = np.zeros((q, q), dtype=complex)
            for m in range(q):
                H[m, m] = 2.0 * np.cos(ky + 2.0 * np.pi * m * p / q)
                if m < q - 1: H[m, m + 1] = H[m + 1, m] = 1.0
                else: H[q - 1, 0], H[0, q - 1] = np.exp(1j * kx), np.exp(-1j * kx)
            w, v = np.linalg.eigh(H)
            vals[i, j], vecs[i, j] = w, v
    bands = []
    for b in range(q):
        tot = 0.0
        for i in range(N):
            for j in range(N):
                u00, u10 = vecs[i, j, :, b], vecs[(i+1)%N, j, :, b]
                u11, u01 = vecs[(i+1)%N, (j+1)%N, :, b], vecs[i, (j+1)%N, :, b]
                prod = np.vdot(u00, u10) * np.vdot(u10, u11) * np.vdot(u11, u01) * np.vdot(u01, u00)
                tot += np.angle(prod)
        bands.append(-round(tot / (2 * np.pi)))
    assert sum(bands) == 0
    cum = 0
    gaps = []
    for r in range(1, q):
        cum += bands[r - 1]
        d = (r - p * cum) // q
        assert q * d + p * cum == r and abs(cum) < q / 2
        gap_w = float(vals[:, :, r].min() - vals[:, :, r - 1].max())
        gaps.append((r, cum, d, round(gap_w, 4)))
    print(f"p/q={p}/{q}: bands={bands}, sum=0, gaps(r,c,d,width)={gaps}")

for q in (3, 5, 7):
    for p in range(1, (q + 1) // 2):
        if math.gcd(p, q) == 1:
            harper_full(p, q, N=30)
```

  在 $30\times30$ 网格上，六组磁通的能带 Chern 数之和均为零，每个能隙都满足 $q d_r+p c_r=r$ 与 $|c_r|<q/2$。第 $r$ 个能隙的宽度满足 $w_r=w_{q-r}>0$，下表列出 $r<q/2$ 的数值。


| $p/q$ | $w_1$ | $w_2$ | $w_3$ |
| --- | --- | --- | --- |
| $1/3$ | 1.2679 | —— | —— |
| $1/5$ | 1.5537 | 0.5201 | —— |
| $2/5$ | 0.1572 | 1.5391 | —— |
| $1/7$ | 1.3774 | 0.8822 | 0.3015 |
| $2/7$ | 0.0203 | 1.6490 | 0.3941 |
| $3/7$ | 0.2856 | 0.1409 | 1.5337 |
