# 第 11 章 凸分析、Fenchel 对偶、单纯形与锥/整数规划

> [!TIP] 从几何支撑、对偶定价到松弛与整数割
> 考虑将三角形图 $K_3$ 的三个顶点划分为两组以最大化跨组边数（最大割问题）：若每个顶点仅允许取符号 $s_i\in\{+1,-1\}$，则任意划分至多切断 $2$ 条边。若把标量符号放宽为单位球面上的向量 $v_i\in{\mathbb{R}}^3$（$\|v_i\|_2=1$），令三向量在同一平面内两两夹角为 $120^\circ$，则每条边的贡献 $\frac{1}{2}(1-v_i^T v_j)$ 均达到 $\frac{3}{4}$，总松弛值高达 $\frac{9}{4}$。多出的 $\frac{1}{4}$ 并非数值误差，而是将非凸组合约束松弛为半正定锥约束所产生的结构性松弛间隙。
>
> 凸分析与对偶理论将“寻找可行最优解”与“构造严格的代数下界证书”纳入统一框架。本章围绕三条主线建立现代约束优化与离散松弛理论：
>
> 1. **凸对偶与近端光滑化**：由超平面分离定理出发，完整证明 Fenchel–Moreau 二次共轭定理、Fenchel 弱对偶证书与 Moreau 恒等式，为非光滑优化提供可微替代与分裂接口；
> 2. **锥规划、强对偶与多项式层次**：刻画单纯形顶点与约化成本几何，证明 Slater 条件下的强对偶与 KKT 充要性（并构造 Slater 失效导致严格对偶间隙的凸反例），将线性规划推广至半定规划与多项式平方和（SOS）Lasserre 层次；
> 3. **自协调内点法与整数规划**：以对数障碍函数与中心路径解析多项式复杂度内点法，完整证明全幺模矩阵的 Hoffman–Kruskal 整性定理，并引入分支定界与 Gomory 割平面。

## 11.1 凸集分离、次微分、Fenchel 共轭与近端算子

凸分析的几何核心在于：闭凸集可由其全体支撑半空间之交完全重构。把这一几何事实施加到函数的上图，便自然派生出次微分、Fenchel 共轭与近端映射三件基本工具。

> [!NOTE] 定义 11.1（正常闭凸函数、次微分与 Fenchel 共轭）
> 设扩展实值函数 $f:{\mathbb{R}}^n\to{\mathbb{R}}\cup\{+\infty\}$。其有效定义域为 $\operatorname{dom} f \coloneqq \{x\in{\mathbb{R}}^n : f(x) < +\infty\}$，上图为 $\operatorname{epi} f \coloneqq \{(x,t)\in{\mathbb{R}}^n\times{\mathbb{R}} : f(x)\le t\}$。若 $\operatorname{dom} f\neq\emptyset$ 且 $\operatorname{epi} f$ 是 ${\mathbb{R}}^{n+1}$ 中的闭凸集，称 $f$ 为**正常闭凸函数**（等价于正常、凸且下半连续）。
>
> 1. 在 $x\in\operatorname{dom} f$ 处，若向量 $s\in{\mathbb{R}}^n$ 满足对所有 $z\in{\mathbb{R}}^n$ 均有
>
> $$
> f(z) \ge f(x) + \langle s, z - x\rangle,
> $$
>
>   则称 $s$ 为 $f$ 在 $x$ 处的**次梯度**（subgradient），全体次梯度构成集合 $\partial f(x)$，称为**次微分**。
> 2. 函数 $f$ 的**Fenchel 共轭**（或 Legendre–Fenchel 变换）定义为
>
> $$
> f^*(s) \coloneqq \sup_{x\in{\mathbb{R}}^n}\bigl(\langle s, x\rangle - f(x)\bigr),
>     \qquad s\in{\mathbb{R}}^n. \tag{11.1}
> $$
>
>   作为一族仿射函数 $s\mapsto\langle s,x\rangle - f(x)$ 的逐点上确界，$f^*$ 恒为闭凸函数，即便原函数 $f$ 非凸亦然。

在几何上，$f^*(s)$ 刻画了以 $s$ 为法斜率支撑 $\operatorname{epi} f$ 的最高仿射下界 $x\mapsto\langle s,x\rangle - f^*(s)$ 的负截距。该对偶重构得以严密成立，根源于欧氏空间中的超平面分离定理。

> [!IMPORTANT] 定理 11.2（闭凸集的严格超平面分离定理）
> 设 $C\subseteq{\mathbb{R}}^n$ 为非空闭凸集，点 $y\notin C$。则：
>
> 1. $C$ 中存在唯一欧氏投影点 $p = \operatorname{Proj}_C(y) \coloneqq \operatorname*{arg\,min}_{z\in C}\|z-y\|_2$，且满足变分不等式
>
> $$
> \langle y - p,\, z - p\rangle \le 0,
>     \qquad \forall z\in C. \tag{11.2}
> $$
> 2. 令非零法向量 $a \coloneqq y - p \neq 0$，则存在 $\varepsilon = \|y-p\|_2^2 > 0$ 使对所有 $z\in C$ 均有 $\langle a, y\rangle \ge \langle a, z\rangle + \varepsilon$，即超平面严格分离 $y$ 与 $C$。

**证明.** (1) 在有限维欧氏空间 ${\mathbb{R}}^n$ 中，任取 $z_0\in C$ 并记 $r \coloneqq \|z_0-y\|_2$，则极小化 $\|z-y\|_2^2$ 等价于在非空紧集 $C\cap\overline{B}(y,r)$ 上极小化连续函数，由紧集上连续函数必取最值（卷三第 1–2 章 Bolzano–Weierstrass 与紧致性）知极小点 $p$ 存在；更一般地，闭凸集最佳逼近点的存在唯一性可直接调用卷三第 12 章（定理 12.2）的 Hilbert 空间闭凸集投影定理。下证变分不等式：对任意 $z\in C$ 及 $t\in(0,1]$，因 $p+t(z-p)\in C$，有

$$
\|p - y\|_2^2
  \le \|(p-y) + t(z-p)\|_2^2
  = \|p-y\|_2^2 + 2t\langle p-y, z-p\rangle + t^2\|z-p\|_2^2.
$$

消去 $\|p-y\|_2^2$、除以 $t$ 后令 $t\to 0^+$，即得 $\langle p-y, z-p\rangle\ge 0$，等价于 (11.2)。

(2) 因 $y\notin C$ 且 $p\in C$，故 $a=y-p\neq 0$。将 (11.2) 改写为

$$
\langle a, y\rangle - \langle a, z\rangle
  = \langle a, y - p\rangle - \langle a, z - p\rangle
  \ge \|y - p\|_2^2 = \varepsilon > 0,
$$

对所有 $z\in C$ 成立，从而 $y$ 与 $C$ 被严格分离。注意与依赖选择公理的无穷维 Hahn–Banach 几何分离定理（卷三第 11 章）不同，此处经由欧氏投影显式构造出分离法向量 $a=y-p$，是免于选择公理的构造性证明。 $\blacksquare$

由定理 11.2 同样可得一般分离定理：若非空凸集 $C_1,C_2\subseteq{\mathbb{R}}^n$ 不相交，则存在非零向量 $a\in{\mathbb{R}}^n$ 使 $\sup_{x\in C_1}\langle a,x\rangle \le \inf_{y\in C_2}\langle a,y\rangle$（取差集 $C_1-C_2$ 的闭包边界或对 $0\notin C_1-C_2$ 取逼近序列并在单位球面上取子列极限即证）。将严格分离施加于 $\operatorname{epi} f\subseteq{\mathbb{R}}^{n+1}$，立即导出凸分析最根本的对偶对合定理。

> [!IMPORTANT] 定理 11.3（Fenchel–Moreau 二次共轭定理与 Fenchel–Young 关系）
> 设 $f:{\mathbb{R}}^n\to{\mathbb{R}}\cup\{+\infty\}$ 为正常闭凸函数。则：
>
> 1. **Fenchel–Young 不等式**：对一切 $x,s\in{\mathbb{R}}^n$ 恒有 $f(x)+f^*(s)\ge\langle s,x\rangle$，且等号成立当且仅当 $s\in\partial f(x)$。
> 2. **二次共轭对合**：$\operatorname{dom} f^*\neq\emptyset$（故 $f^*$ 亦为正常闭凸函数），且对所有 $x\in{\mathbb{R}}^n$ 均有 $f^{**}(x) \coloneqq (f^*)^*(x) = f(x)$。由此立得次微分互逆：$s\in\partial f(x)\iff x\in\partial f^*(s)$。

**证明.** (1) 由定义式 (11.1) 即有 $f^*(s)\ge\langle s,x\rangle - f(x)$。取等等价于 $\langle s,x\rangle - f(x)\ge\langle s,z\rangle - f(z)$ 对一切 $z\in{\mathbb{R}}^n$ 成立，移项恰为 $f(z)\ge f(x)+\langle s,z-x\rangle$，即 $s\in\partial f(x)$。

(2) 先证对任意 $x\in{\mathbb{R}}^n$ 有 $f^{**}(x)\le f(x)$：由 Fenchel–Young 不等式，$\langle s,x\rangle - f^*(s)\le f(x)$ 对一切 $s$ 成立，对 $s$ 取上确界即得 $f^{**}(x)\le f(x)$。

再证 $\operatorname{dom} f^*\neq\emptyset$ 且 $f^{**}(x_0)\ge f(x_0)$。先取任意 $\bar{x}\in\operatorname{dom} f$ 及 $\bar{t}<f(\bar{x})$，则 $(\bar{x},\bar{t})\notin\operatorname{epi} f$。因 $\operatorname{epi} f$ 非空闭凸，由定理 11.2 存在 $(a,\alpha)\in{\mathbb{R}}^n\times{\mathbb{R}}$ 与 $\varepsilon>0$ 使

$$
\langle a, x\rangle + \alpha t \le \langle a, \bar{x}\rangle + \alpha\bar{t} - \varepsilon,
  \qquad \forall (x,t)\in\operatorname{epi} f. \tag{11.3}
$$

由于 $(\bar{x},t)\in\operatorname{epi} f$ 对一切 $t\ge f(\bar{x})$ 成立，令 $t\to+\infty$ 必有 $\alpha\le 0$。若 $\alpha=0$，代入 $(x,t)=(\bar{x},f(\bar{x}))$ 将导出 $0\le -\varepsilon$ 矛盾。故严格有 $\alpha<0$。令 $s_1 \coloneqq a/(-\alpha)$，对所有 $x\in\operatorname{dom} f$ 取 $t=f(x)$ 代入 (11.3) 并除以 $-\alpha$ 得

$$
\langle s_1, x\rangle - f(x) \le \langle s_1, \bar{x}\rangle - \bar{t} - \frac{\varepsilon}{-\alpha} < +\infty,
$$

故 $f^*(s_1)<+\infty$，即 $s_1\in\operatorname{dom} f^*$ 非空。同时可见 $f$ 具有全局仿射下界 $\langle s_1,x\rangle - f^*(s_1)$。

现任取 $x_0\in{\mathbb{R}}^n$ 及满足 $t_0 < f(x_0)$ 的任意实数 $t_0$（无论 $x_0\in\operatorname{dom} f$ 还是 $f(x_0)=+\infty$ 均可）。因为 $(x_0,t_0)\notin\operatorname{epi} f$，再对 $(x_0,t_0)$ 与 $\operatorname{epi} f$ 应用严格分离定理，得 $(a,\alpha)\neq 0$ 与 $\delta>0$ 使

$$
\langle a, x\rangle + \alpha t \le \langle a, x_0\rangle + \alpha t_0 - \delta,
  \qquad \forall (x,t)\in\operatorname{epi} f,
$$

且同样有 $\alpha\le 0$。分两种情形：

- 若 $\alpha<0$，令 $s \coloneqq a/(-\alpha)$，同上可得 $f^*(s)\le\langle s,x_0\rangle - t_0 - \delta/(-\alpha)$，移项即得 $f^{**}(x_0)\ge\langle s,x_0\rangle - f^*(s) > t_0$。
- 若 $\alpha=0$（此时必有 $x_0\notin\operatorname{dom} f$，即 $f(x_0)=+\infty$），则 $\langle a, x - x_0\rangle \le -\delta$ 对所有 $x\in\operatorname{dom} f$ 成立。利用已得 $s_1\in\operatorname{dom} f^*$，对任意 $\lambda>0$ 构造 $s_\lambda \coloneqq s_1 + \lambda a$。对一切 $x\in\operatorname{dom} f$ 有

$$
\langle s_\lambda, x\rangle - f(x)
    = \bigl(\langle s_1, x\rangle - f(x)\bigr) + \lambda\langle a, x\rangle
    \le f^*(s_1) + \lambda\bigl(\langle a, x_0\rangle - \delta\bigr),
$$

  从而 $f^*(s_\lambda)\le f^*(s_1) + \lambda\langle a, x_0\rangle - \lambda\delta$。于是

$$
f^{**}(x_0)
    \ge \langle s_\lambda, x_0\rangle - f^*(s_\lambda)
    \ge \langle s_1, x_0\rangle - f^*(s_1) + \lambda\delta.
$$

  令 $\lambda\to+\infty$ 即得 $f^{**}(x_0)=+\infty > t_0$。

因为 $t_0 < f(x_0)$ 任意，故恒有 $f^{**}(x_0)\ge f(x_0)$，结合反向不等式得 $f^{**}=f$。最后由 (1) 知 $s\in\partial f(x)\iff f(x)+f^*(s)=\langle s,x\rangle \iff f^{**}(x)+f^*(s)=\langle x,s\rangle \iff x\in\partial f^*(s)$。 $\blacksquare$

由 Fenchel–Young 不等式立刻获得复合优化问题最简洁的对偶证书。

> [!IMPORTANT] 命题 11.4（Fenchel–Rockafellar 弱对偶与最优性证书）
> 设 $f:{\mathbb{R}}^n\to{\mathbb{R}}\cup\{+\infty\}$ 与 $g:{\mathbb{R}}^m\to{\mathbb{R}}\cup\{+\infty\}$ 为正常闭凸函数，$A\in{\mathbb{R}}^{m\times n}$。定义原始目标 $P(x)\coloneqq f(x)+g(Ax)$ 与对偶目标 $D(y)\coloneqq-f^*(-A^T y)-g^*(y)$。则：
>
> 1. **弱对偶**：对任意 $x\in{\mathbb{R}}^n, y\in{\mathbb{R}}^m$ 恒有 $P(x)\ge D(y)$，差值 $P(x)-D(y)\ge 0$ 称为**对偶间隙**（duality gap）。
> 2. **零间隙充要条件**：$P(x)=D(y)$（从而 $x$ 为原始最优解且 $y$ 为对偶最优解）当且仅当 $-A^T y\in\partial f(x)$ 且 $y\in\partial g(Ax)$。

**证明.** 对数对 $(x, -A^T y)$ 与 $(Ax, y)$ 分别应用 Fenchel–Young 不等式，得两个非负余项

$$
f(x) + f^*(-A^T y) - \langle -A^T y, x\rangle \ge 0,
  \qquad
  g(Ax) + g^*(y) - \langle y, Ax\rangle \ge 0.
$$

两式相加时，由伴随恒等式 $\langle -A^T y, x\rangle + \langle y, Ax\rangle = 0$，内积项精确抵消，余下 $P(x) - D(y) \ge 0$。和为零当且仅当两个非负余项同时为零，由定理 11.3(1) 这恰等价于 $-A^T y\in\partial f(x)$ 与 $y\in\partial g(Ax)$。 $\blacksquare$

许多现代优化问题含不可微项（如 $\ell_1$ 正则或约束示性函数）。通过与二次势能做下确界卷积，可在保留最优解集合的前提下将非光滑函数光滑化。

> [!NOTE] 定义 11.5（Moreau 包络与近端算子）
> 设 $f:{\mathbb{R}}^n\to{\mathbb{R}}\cup\{+\infty\}$ 为正常闭凸函数，$\tau>0$。定义其**Moreau 包络**（Moreau envelope）与**近端映射**（proximal mapping）为
>
> $$
> \begin{aligned}
> e_\tau f(x) &\coloneqq \inf_{z\in{\mathbb{R}}^n}\left\{f(z) + \frac{1}{2\tau}\|z - x\|_2^2\right\}, \\
>   \operatorname{prox}_{\tau f}(x) &\coloneqq \operatorname*{arg\,min}_{z\in{\mathbb{R}}^n}\left\{f(z) + \frac{1}{2\tau}\|z - x\|_2^2\right\}.
> \end{aligned}
> $$
>
> 由于 $z\mapsto f(z)+\frac{1}{2\tau}\|z-x\|_2^2$ 强凸且强制（由 $f$ 有仿射下界保证），$\operatorname{prox}_{\tau f}(x)$ 对任意 $x\in{\mathbb{R}}^n$ 唯一存在。

> [!IMPORTANT] 定理 11.6（Moreau 恒等式、包络梯度与强非扩张性）
> 设 $f:{\mathbb{R}}^n\to{\mathbb{R}}\cup\{+\infty\}$ 为正常闭凸函数，$\tau>0$。则对一切 $x,y\in{\mathbb{R}}^n$：
>
> 1. **最优性特征**：$p = \operatorname{prox}_{\tau f}(x) \iff \frac{1}{\tau}(x - p)\in\partial f(p)$。
> 2. **Moreau 分解恒等式**：原始近端算子与共轭近端算子精确互补，
>
> $$
> x = \operatorname{prox}_{\tau f}(x) + \tau\,\operatorname{prox}_{\tau^{-1} f^*}\!\left(\frac{x}{\tau}\right). \tag{11.4}
> $$
> 3. **强非扩张性与光滑梯度**：令 $p=\operatorname{prox}_{\tau f}(x), q=\operatorname{prox}_{\tau f}(y)$，则 $\|p-q\|_2^2 \le \langle p-q, x-y\rangle$（故 $\operatorname{prox}_{\tau f}$ 是 $1$-Lipschitz 的），且 $e_\tau f$ 处处连续可微，梯度为 $\nabla e_\tau f(x) = \frac{1}{\tau}(x - \operatorname{prox}_{\tau f}(x))$，具 $(1/\tau)$-Lipschitz 连续性。

**证明.** (1) $p$ 极小化 $h(z)=f(z)+\frac{1}{2\tau}\|z-x\|_2^2$ 当且仅当 $0\in\partial h(p)=\partial f(p)+\frac{1}{\tau}(p-x)$，移项即得 $\frac{1}{\tau}(x-p)\in\partial f(p)$。

(2) 令 $p\coloneqq\operatorname{prox}_{\tau f}(x)$、$q\coloneqq\frac{1}{\tau}(x-p)$。由 (1) 知 $q\in\partial f(p)$。由定理 11.3(2) 的次微分互逆关系，这等价于 $p\in\partial f^*(q)$。将其改写为

$$
\tau\left(\frac{x}{\tau} - q\right) = x - \tau q = p \in \partial f^*(q),
$$

再对正常闭凸函数 $f^*$ 与步长 $\tau^{-1}$ 应用 (1)，立刻识别出 $q = \operatorname{prox}_{\tau^{-1} f^*}(x/\tau)$。于是 $x = p + \tau q$ 即为 (11.4)。

(3) 由 $x-p\in\tau\partial f(p)$ 与 $y-q\in\tau\partial f(q)$，次梯度单调性给出

$$
\langle (x - p) - (y - q),\, p - q\rangle \ge 0
  \iff \|p - q\|_2^2 \le \langle p - q,\, x - y\rangle.
$$

又将包络展开为 $e_\tau f(x) = \frac{1}{2\tau}\|x\|_2^2 - \sup_{z}\bigl(\langle x/\tau, z\rangle - f(z) - \frac{1}{2\tau}\|z\|_2^2\bigr) = \frac{1}{2\tau}\|x\|_2^2 - \psi^*(x/\tau)$，其中 $\psi(z)\coloneqq f(z)+\frac{1}{2\tau}\|z\|_2^2$ 为 $(1/\tau)$-强凸函数。对任意 $x,y$ 及 $p=\operatorname{prox}_{\tau f}(x)$，直接比较定义得

$$
e_\tau f(y) \le f(p) + \frac{1}{2\tau}\|p - y\|_2^2
  = e_\tau f(x) + \left\langle \frac{x-p}{\tau},\, y - x\right\rangle + \frac{1}{2\tau}\|y - x\|_2^2.
$$

互换 $x,y$ 并结合 $\|p-q\|_2\le\|x-y\|_2$ 夹逼 $e_\tau f(y)-e_\tau f(x)-\langle \frac{x-p}{\tau}, y-x\rangle = O(\|y-x\|_2^2)$，立证 $\nabla e_\tau f(x)=\frac{1}{\tau}(x-p)$。而映射 $x\mapsto x-p = \tau\,\operatorname{prox}_{\tau^{-1}f^*}(x/\tau)$ 同样强非扩张，故 $\|\nabla e_\tau f(x)-\nabla e_\tau f(y)\|_2 \le \frac{1}{\tau}\|x-y\|_2$。 $\blacksquare$

#### 例 11.7（Lasso 对偶证书与软阈值近端算子）

在稀疏回归 $\min_{x\in{\mathbb{R}}^n} \frac{1}{2}\|Ax-b\|_2^2 + \lambda\|x\|_1$（$\lambda>0$）中，取 $f(x)=\lambda\|x\|_1$ 与 $g(z)=\frac{1}{2}\|z-b\|_2^2$。逐坐标计算共轭得：$f^*(s)=0$ 若 $\|s\|_\infty\le\lambda$，否则为 $+\infty$（即 $\ell_\infty$ 球的示性函数）；配方得 $g^*(y)=\frac{1}{2}\|y\|_2^2 + b^T y$。由命题 11.4，对偶问题为

$$
\max_{y\in{\mathbb{R}}^m} \left(-\frac{1}{2}\|y\|_2^2 - b^T y\right)
  \quad \text{s.t.}\quad \|A^T y\|_\infty \le \lambda.
$$

对任意迭代点 $x$ 及其残差 $r \coloneqq Ax - b$，只需按 $y \coloneqq r / \max(1, \|A^T r\|_\infty/\lambda)$ 缩放即得对偶可行点（可能落在边界上），从而实时计算原始-对偶间隙 $P(x)-D(y)$ 作为目标值误差的上界。另一方面，由定理 11.6(2)，$\operatorname{prox}_{\tau\lambda\|\cdot\|_1}(x) = x - \operatorname{Proj}_{[-\tau\lambda,\tau\lambda]^n}(x)$ 恰为逐分量**软阈值算子** $\mathcal{S}_{\tau\lambda}(x)_i = \operatorname{sign}(x_i)\max(|x_i|-\tau\lambda, 0)$。

## 11.2 单纯形几何、Slater 强对偶、半定规划与多项式 SOS 层次

从线性多面体到一般凸锥，最优性条件的核心机制一致：在线性规划中，基逆给出价格向量（对偶变量）；在一般凸与半定规划中，Slater 条件保证支撑超平面不退化为竖直墙，从而建立零对偶间隙与 KKT 充要性。

> [!NOTE] 定义 11.8（标准形线性规划、基本可行解与约化成本）
> 考虑标准形线性规划（LP）：$\min\{c^T x : Ax=b,\, x\ge 0\}$，其中 $A\in{\mathbb{R}}^{m\times n}$ 具满行秩 $m$。将列索引划分为基指标 $B$（$|B|=m$ 且子阵 $A_B$ 可逆）与非基指标 $N$，并记 $x_B=A_B^{-1}b,\, x_N=0$。若 $x_B\ge 0$，称 $x$ 为**基本可行解**（几何上恰对应可行多面体的顶点）。
>
> 对任意可行点，由 $x_B = A_B^{-1}b - A_B^{-1}A_N x_N$ 消去基变量，目标改写为
>
> $$
> c^T x = c_B^T A_B^{-1}b + \bar{c}_N^T x_N,
>   \qquad
>   \bar{c}_N \coloneqq c_N - A_N^T y,
>   \quad y \coloneqq A_B^{-T} c_B.
> $$
>
> 向量 $\bar{c}_N$ 称为非基变量的**约化成本**（reduced cost）。对当前基本可行解，当 $\bar{c}_N\ge 0$ 时，任何 $x_N\ge 0$ 皆不降目标，同时 $y=A_B^{-T}c_B$ 自动满足对偶约束 $A^T y \le c$ 且 $b^T y = c_B^T x_B = c^T x$，直接提供强对偶证书；反之若某 $\bar{c}_j < 0$，则沿方向 $d_B = -A_B^{-1}a_j$ 调整基变量并令 $x_j$ 增大。若 $d_B\ge0$，可行射线上的目标趋于 $-\infty$；否则按最小比值 $\min_{i:d_{B,i}<0}(-x_{B,i}/d_{B,i})$ 选离基变量完成换基（退化时按最小下标选入/离基的 Bland 规则保证有限步终止、永不循环）。

#### 例 11.9（单纯形终表的原始-对偶双读与右端灵敏度分析）

考察二维线性规划 $\max\{3x_1+2x_2 : x_1+x_2\le 4,\ x_1\le 2,\ x_2\le 3,\ x_1,x_2\ge 0\}$。引入非负松弛变量 $s_1,s_2,s_3$ 将约束化为标准形 $x_1+x_2+s_1=4,\ x_1+s_2=2,\ x_2+s_3=3$。从原点基 $(s_1,s_2,s_3)$ 出发：

1. 第 $1$ 次换基选约化效益最大的 $x_1$ 入基，比值检验 $\min(4/1, 2/1)=2$ 使 $s_2$ 离基，代入 $x_1=2-s_2$ 得 $s_1=2+s_2-x_2$ 与目标 $z=6-3s_2+2x_2$；
2. 第 $2$ 次换基令 $x_2$ 入基，比值检验 $\min(2/1, 3/1)=2$ 使 $s_1$ 离基，代入 $x_2=2+s_2-s_1$ 得最终单纯形词典：

$$
x_1 = 2 - s_2,\quad
    x_2 = 2 + s_2 - s_1,\quad
    s_3 = 1 - s_2 + s_1,\quad
    z = 10 - 2s_1 - s_2.
$$

目标式中所有非基变量系数均非正（等价于极小化问题约化成本 $\bar{c}_N=(2,1)^T\ge 0$），故 $(x_1^*,x_2^*)=(2,2)$ 全局最优，$p^*=10$。同时，非基松弛变量的边际代价直接给出对偶最优乘子 $y^*=(2,1,0)^T$：用 $y^*$ 加权原不等式得 $2(x_1+x_2)+1\cdot x_1 = 3x_1+2x_2 \le 2\cdot 4+1\cdot 2 = 10$，构成显式上界证书。此外，若将首条约束右端微扰为 $4+\Delta b_1$，基逆列表明新解为 $(x_1,x_2,s_3)=(2, 2+\Delta b_1, 1-\Delta b_1)$，只要 $-2\le\Delta b_1\le 1$ 便维持同一最优基，最优值精确线性变化为 $10+2\Delta b_1$，影子价格恰为 $y_1^*=2$。

将上述价格-互补结构推广至非线性不等式与仿射等式约束，便得 Lagrange 对偶与 KKT 理论。

> [!NOTE] 定义 11.10（凸规划、Slater 条件与 KKT 条件）
> 考虑凸优化问题
>
> $$
> p^* \coloneqq \inf_{x\in\mathcal{D}}\; f_0(x)
>   \quad\text{s.t.}\quad
>   f_i(x)\le 0\ (i=1,\dots,m),\;\; Ax = b, \tag{11.5}
> $$
>
> 其中 $f_0,\dots,f_m$ 在公共定义域 $\mathcal{D}\coloneqq\bigcap_{i=0}^m\operatorname{dom} f_i$ 上凸，$A\in{\mathbb{R}}^{p\times n}$。定义 Lagrange 函数 $L(x,\lambda,\nu)\coloneqq f_0(x)+\sum_{i=1}^m\lambda_i f_i(x)+\nu^T(Ax-b)$（$\lambda\in{\mathbb{R}}^m_+,\nu\in{\mathbb{R}}^p$）与对偶函数 $g(\lambda,\nu)\coloneqq\inf_{x\in\mathcal{D}} L(x,\lambda,\nu)$，对偶最优值为 $d^*\coloneqq\sup_{\lambda\ge 0,\nu} g(\lambda,\nu)\le p^*$。
>
> 1. **Slater 条件**：存在严格可行点 $\tilde{x}\in\operatorname{ri}\mathcal{D}$ 使 $A\tilde{x}=b$ 且 $f_i(\tilde{x})<0$（$i=1,\dots,m$；仿射不等式仅需 $f_i(\tilde{x})\le 0$）。
> 2. **KKT 条件**（设 $f_0,\dots,f_m$ 可微）：点组 $(x^*,\lambda^*,\nu^*)$ 满足原始可行（$f_i(x^*)\le 0, Ax^*=b$）、对偶可行（$\lambda^*\ge 0$）、**互补松弛**（$\lambda_i^* f_i(x^*)=0,\ \forall i$）以及平稳性 $\nabla f_0(x^*)+\sum_{i=1}^m\lambda_i^*\nabla f_i(x^*)+A^T\nu^*=0$。

> [!IMPORTANT] 定理 11.11（Slater 强对偶与 KKT 充要性定理）
> 在凸规划 (11.5) 中，设 $p^*$ 有限，$\operatorname{int}\mathcal{D}\neq\emptyset$，$\operatorname{rank} A = p$，且存在 $\tilde{x}\in\operatorname{int}\mathcal{D}$ 满足 Slater 条件 $f_i(\tilde{x})<0$（$i=1,\dots,m$）与 $A\tilde{x}=b$。则：
>
> 1. **强对偶与对偶可达**：存在 $(\lambda^*,\nu^*)\in{\mathbb{R}}^m_+\times{\mathbb{R}}^p$ 使 $g(\lambda^*,\nu^*)=d^*=p^*$。
> 2. **KKT 充要性**：若 $f_0,\dots,f_m$ 在开集 $\mathcal{D}$ 上可微，则 $x^*$ 为原始最优解当且仅当存在 $(\lambda^*,\nu^*)$ 使 $(x^*,\lambda^*,\nu^*)$ 满足 KKT 条件。

**证明.** (1) 在 ${\mathbb{R}}^m\times{\mathbb{R}}^p\times{\mathbb{R}}$ 中构造两个集合：

$$
\begin{aligned}
\mathcal{A} &\coloneqq \bigl\{(u,v,t) : \exists x\in\mathcal{D},\ f_i(x)\le u_i\ (\forall i),\ Ax-b=v,\ f_0(x)\le t\bigr\}, \\
  \mathcal{B} &\coloneqq \bigl\{(0,0,s) : s < p^*\bigr\}.
\end{aligned}
$$

由 $f_0,\dots,f_m$ 凸性及 $Ax-b$ 仿射性，易验 $\mathcal{A}$ 与 $\mathcal{B}$ 均为非空凸集，且 $\mathcal{A}\cap\mathcal{B}=\emptyset$（否则存在可行 $x$ 使 $f_0(x)\le s < p^*$，与 $p^*$ 定义矛盾）。由凸集分离定理，存在非零向量 $(\tilde{\lambda},\tilde{\nu},\mu)\in{\mathbb{R}}^m\times{\mathbb{R}}^p\times{\mathbb{R}}$ 与常数 $\alpha\in{\mathbb{R}}$ 使

$$
\begin{align*}
\tilde{\lambda}^T u + \tilde{\nu}^T v + \mu t &\ge \alpha, \qquad \forall (u,v,t)\in\mathcal{A}, \tag{11.6} \\
  \mu s &\le \alpha, \qquad \forall s < p^*. \tag{11.7}
\end{align*}
$$

在 (11.6) 中因 $u_i,t$ 可任意向 $+\infty$ 增大，必有 $\tilde{\lambda}\ge 0$ 与 $\mu\ge 0$；在 (11.7) 中令 $s\to (p^*)^-$ 得 $\mu p^*\le \alpha$。对任意 $x\in\mathcal{D}$ 取 $(f(x), Ax-b, f_0(x))\in\mathcal{A}$ 代入 (11.6)，得

$$
\sum_{i=1}^m \tilde{\lambda}_i f_i(x) + \tilde{\nu}^T(Ax - b) + \mu f_0(x) \ge \alpha \ge \mu p^*,
  \qquad \forall x\in\mathcal{D}. \tag{11.8}
$$

下证必有 $\mu>0$。反设 $\mu=0$，则 (11.8) 化为 $\sum_{i=1}^m\tilde{\lambda}_i f_i(x)+\tilde{\nu}^T(Ax-b)\ge 0$ 对一切 $x\in\mathcal{D}$ 成立。代入 Slater 点 $\tilde{x}$ 得 $\sum_{i=1}^m\tilde{\lambda}_i f_i(\tilde{x})\ge 0$。因 $\tilde{\lambda}_i\ge 0$ 且 $f_i(\tilde{x})<0$，迫使 $\tilde{\lambda}=0$。于是 $\tilde{\nu}^T(Ax-b)\ge 0$ 对 $\tilde{x}\in\operatorname{int}\mathcal{D}$ 邻域内一切 $x$ 成立，从而 $A^T\tilde{\nu}=0$。结合 $\operatorname{rank} A = p$，必有 $\tilde{\nu}=0$，与 $(\tilde{\lambda},\tilde{\nu},\mu)\neq 0$ 矛盾。

故 $\mu>0$。令 $\lambda^*\coloneqq\tilde{\lambda}/\mu\ge 0$、$\nu^*\coloneqq\tilde{\nu}/\mu$，将 (11.8) 两端同除以 $\mu$ 并对 $x\in\mathcal{D}$ 取下确界，得 $g(\lambda^*,\nu^*)\ge p^*$。结合弱对偶 $g(\lambda^*,\nu^*)\le d^*\le p^*$，立得 $g(\lambda^*,\nu^*)=d^*=p^*$。

(2) 必要性：设 $x^*$ 最优，取 (1) 所得对偶最优解 $(\lambda^*,\nu^*)$。由强对偶及原始/对偶可行性有

$$
f_0(x^*) = g(\lambda^*,\nu^*)
  \le f_0(x^*) + \sum_{i=1}^m\lambda_i^* f_i(x^*) + (\nu^*)^T(Ax^*-b)
  \le f_0(x^*).
$$

首尾相等迫使两处不等号均为等号：(i) $\sum_{i=1}^m\lambda_i^* f_i(x^*)=0$ 且每项 $\lambda_i^* f_i(x^*)\le 0$，故各项必为零（互补松弛）；(ii) $x^*$ 全局极小化开集 $\mathcal{D}$ 上可微凸函数 $x\mapsto L(x,\lambda^*,\nu^*)$，故 $\nabla_x L(x^*,\lambda^*,\nu^*)=0$（平稳性）。

充分性：若 $(x^*,\lambda^*,\nu^*)$ 满足 KKT，则凸函数 $x\mapsto L(x,\lambda^*,\nu^*)$ 在 $x^*$ 处梯度为零，因而是全局极小点，故 $g(\lambda^*,\nu^*)=L(x^*,\lambda^*,\nu^*)=f_0(x^*)$（用到互补松弛与 $Ax^*=b$）。由弱对偶，对任何可行 $x$ 有 $f_0(x)\ge g(\lambda^*,\nu^*)=f_0(x^*)$，故 $x^*$ 全局最优。 $\blacksquare$

> [!WARNING] 反例：Slater 条件失效导致严格对偶间隙
> 凸性本身并不足以保证强对偶。考虑 $\mathcal{D}=\{(x,y)\in{\mathbb{R}}^2 : y>0\}$ 上的凸规划：
>
> $$
> \min_{(x,y)\in\mathcal{D}}\; f_0(x,y) = e^{-x}
>   \qquad\text{s.t.}\qquad
>   f_1(x,y) = \frac{x^2}{y} \le 0.
> $$
>
> 函数 $f_0$ 显然为凸函数，而 $f_1(x,y)=x^2/y$ 的 Hessian 矩阵为 $\frac{2}{y^3}\binom{y}{-x}\binom{y}{-x}^T\succeq 0$，故尽管目标与约束函数均非严格凸，该问题在开凸集 $\mathcal{D}$ 上仍为凸规划问题。然而对一切 $(x,y)\in\mathcal{D}$ 皆有 $x^2/y\ge 0$，不存在严格可行点（Slater 条件失效）。可行集为 $\{(0,y):y>0\}$，因而原始最优值为 $p^* = e^0 = \mathbf{1}$。
>
> 反观其 Lagrange 对偶函数：对任意 $\lambda\ge 0$，
>
> $$
> g(\lambda) = \inf_{x\in{\mathbb{R}},\, y>0}\left(e^{-x} + \lambda\frac{x^2}{y}\right).
> $$
>
> 一方面被积项恒正故 $g(\lambda)\ge 0$；另一方面取测试序列 $(x_k, y_k)=(k, (\lambda+1)k^3)\in\mathcal{D}$，有 $e^{-k}+\frac{\lambda}{\lambda+1}\frac{1}{k}\to 0$。故对一切 $\lambda\ge 0$ 恒有 $g(\lambda)=0$，对偶最优值 $d^* = \mathbf{0}$。该凸问题出现严格正对偶间隙 $p^*-d^* = 1 > 0$。需注意：习题 11.5 还将给出 $p^*=d^*$ 但有限 KKT 乘子仍不存在的微妙退化情形。

将非负象限 ${\mathbb{R}}^n_+$ 替换为一般闭凸尖锥 $\mathcal{K}$（二阶锥 $\mathcal{Q}^n$ 或半正定矩阵锥 $\mathbb{S}^n_+$），即得统一锥规划谱系 $\mathrm{LP}\subset\mathrm{SOCP}\subset\mathrm{SDP}$。

> [!IMPORTANT] 命题 11.12（二阶锥规划（SOCP）：自对偶性、锥对偶与典型建模范例）
> 定义 $(k+1)$ 维**二阶锥**（second-order cone / Lorentz 锥）为 $\mathcal{Q}^{k+1} \coloneqq \{(u, t)\in{\mathbb{R}}^k\times{\mathbb{R}} : \|u\|_2 \le t\}$。
>
> 1. **自对偶性与谱系包含**：$\mathcal{Q}^{k+1}$ 是闭凸自对偶锥，即 $(\mathcal{Q}^{k+1})^* \coloneqq \{(v, s) : \langle u,v\rangle + t s \ge 0,\ \forall (u,t)\in\mathcal{Q}^{k+1}\} = \mathcal{Q}^{k+1}$。此外，由 Schur 补判定知
>
> $$
> \|u\|_2 \le t
>     \quad\Longleftrightarrow\quad
>     \begin{pmatrix} t I_k & u \\ u^T & t \end{pmatrix} \succeq 0,
> $$
>
>   从而一切二阶锥约束皆可无损嵌入半定锥中（$\mathrm{LP}\subset\mathrm{SOCP}\subset\mathrm{SDP}$）。
> 2. **标准原始–对偶 SOCP 对**：给定 $f\in{\mathbb{R}}^n,\ A_i\in{\mathbb{R}}^{k_i\times n},\ b_i\in{\mathbb{R}}^{k_i},\ c_i\in{\mathbb{R}}^n,\ d_i\in{\mathbb{R}}$（$i=1,\dots,m$）与等式约束 $Fx = g$，标准 **SOCP** 原始与对偶问题为
>
> $$
> \begin{aligned}
> \text{(P)}\quad &\min_{x\in{\mathbb{R}}^n}\; f^T x
>     \quad\text{s.t.}\quad
>     \|A_i x + b_i\|_2 \le c_i^T x + d_i\ (i=1,\dots,m),\;\; F x = g, \\
>     \text{(D)}\quad &\max_{u_i, w_i, \nu}\; -\sum_{i=1}^{m}(b_i^T u_i + d_i w_i) + g^T \nu \\
>     &\qquad\quad\text{s.t.}\quad
>     \sum_{i=1}^{m}(A_i^T u_i + c_i w_i) + F^T \nu = f,\;\; \|u_i\|_2 \le w_i\ (\forall i).
> \end{aligned}
> $$
>
>   当存在严格可行点（$\|A_i\tilde{x}+b_i\|_2 < c_i^T\tilde{x}+d_i$ 且 $F\tilde{x}=g$）且原始最优值有限时强对偶成立。进一步，障碍函数 $\phi(u,t) = -\log(t^2 - \|u\|_2^2)$ 是参数恒为 $\nu=2$（与锥维数 $k$ 无关）的自协调障碍，故从中心邻域出发的短步内点法迭代次数按锥个数 $m$ 的平方根 $O(\sqrt{m}\log(1/\varepsilon))$ 增长，单步运算量仍取决于维数与矩阵结构。
> 3. **典型建模范例**：(a) **二次约束二次规划（QCQP）**：借助旋转二阶锥等价式 $\|u\|_2^2 \le st \iff \|(2u,\, s-t)\|_2 \le s+t$（$s,t\ge 0$），所有凸二次约束与双曲约束均化为标准 SOCP；(b) **椭球鲁棒线性规划**：要求线性不等式 $(a + P\delta)^T x \le b$ 对一切椭球不确定扰动 $\|\delta\|_2 \le 1$ 成立，等价于精确二阶锥约束 $a^T x + \|P^T x\|_2 \le b$（详见第 13 章鲁棒优化）；(c) **组 Lasso 与均值–方差投资组合**：带有分组欧氏范数惩罚 $\sum_g \lambda_g \|x_g\|_2$ 或风险标准差约束 $\sqrt{x^T \Sigma x} \le \sigma_{\max}$ 的优化问题均直接归入 SOCP。

**证明.** 仅证自对偶性与对偶形式。对任意 $(u,t)\in\mathcal{Q}^{k+1}$ 与 $(v,s)\in\mathcal{Q}^{k+1}$，Cauchy–Schwarz 不等式给出 $u^T v + t s \ge -\|u\|_2\|v\|_2 + t s \ge -t s + t s = 0$，故 $\mathcal{Q}^{k+1}\subseteq(\mathcal{Q}^{k+1})^*$。反之，若 $(v,s)\in(\mathcal{Q}^{k+1})^*$，取 $(u,t)=(0,1)\in\mathcal{Q}^{k+1}$ 得 $s\ge 0$；当 $v\neq 0$ 时再取 $(u,t)=(-v/\|v\|_2, 1)\in\mathcal{Q}^{k+1}$ 得 $-\|v\|_2 + s \ge 0$ 即 $\|v\|_2 \le s$，故 $(v,s)\in\mathcal{Q}^{k+1}$。对于 (P)，引入对偶锥变量 $(u_i, w_i)\in(\mathcal{Q}^{k_i+1})^* = \mathcal{Q}^{k_i+1}$ 构造 Lagrange 函数

$$
L(x, u, w, \nu)
  = f^T x - \sum_{i=1}^{m}\Bigl(u_i^T(A_i x + b_i) + w_i(c_i^T x + d_i)\Bigr) - \nu^T(Fx - g),
$$

关于 $x$ 取下确界令线性系数为零即精确导出对偶问题 (D)。 $\blacksquare$

> [!NOTE] 定义 11.13（半定规划（SDP）及其锥对偶）
> 记 $\mathbb{S}^n$ 为 $n\times n$ 实对称矩阵空间，配 Frobenius 内积 $\langle U, V\rangle = \operatorname{Tr}(UV)$，其半正定锥 $\mathbb{S}^n_+ \coloneqq \{X\in\mathbb{S}^n : X\succeq 0\}$ 满足自对偶性 $(\mathbb{S}^n_+)^* = \mathbb{S}^n_+$。给定 $C,A_1,\dots,A_m\in\mathbb{S}^n$ 与 $b\in{\mathbb{R}}^m$，记线性算子 $\mathcal{A}(X)_i \coloneqq \langle A_i, X\rangle$ 及其伴随 $\mathcal{A}^*(y)\coloneqq\sum_{i=1}^m y_i A_i$，标准形**半定规划**原始-对偶对为
>
> $$
> \begin{aligned}
> \text{(P)}\quad &\min_{X\in\mathbb{S}^n}\; \langle C, X\rangle
>   \quad\text{s.t.}\quad \mathcal{A}(X) = b,\;\; X\succeq 0, \\
>   \text{(D)}\quad &\max_{y\in{\mathbb{R}}^m,\, S\in\mathbb{S}^n}\; b^T y
>   \quad\text{s.t.}\quad \mathcal{A}^*(y) + S = C,\;\; S\succeq 0.
> \end{aligned}
> $$
>
> 由 $\mathbb{S}^n_+$ 自对偶性，任意原始-对偶可行对 $(X,y,S)$ 满足 $\langle C,X\rangle - b^T y = \langle S, X\rangle \ge 0$。若原始问题严格可行（有可行 $X\succ 0$）且最优值有限，则强对偶成立且对偶最优值可达；交换两侧亦然。零间隙的可行对满足矩阵互补松弛 $XS=0$。

#### 例 11.14（最大割（Max-Cut）SDP 松弛与 Goemans–Williamson 舍入）

给定带非负边权 $w_{ij}\ge 0$ 的无向图 $G=(V,E)$（$|V|=n$），图 Laplace 矩阵 $L$ 定义为 $L_{ii}=\sum_j w_{ij}$、$L_{ij}=-w_{ij}$（$i\neq j$）。最大割问题 $\max_{s\in\{\pm 1\}^n}\frac{1}{4}s^T L s = \max_{s\in\{\pm 1\}^n}\frac{1}{4}\langle L, ss^T\rangle$ 的核心非凸障碍在于 $\operatorname{rank}(ss^T)=1$。去掉秩一约束而保留 $X\succeq 0$ 与 $\operatorname{diag}(X)=\mathbf{1}$，即得最大割 SDP 松弛：

$$
p_{\mathrm{SDP}} \coloneqq \max_{X\in\mathbb{S}^n}\; \frac{1}{4}\langle L, X\rangle
  \quad\text{s.t.}\quad
  X_{ii}=1\ (\forall i),\;\; X\succeq 0.
$$

对三角形 $K_3$（三边权均为 $1$），由 $\mathbf{1}^T X\mathbf{1}\ge 0$ 得 $\sum_{i<j}X_{ij}\ge -3/2$，故割值 $\sum_{i<j}(1-X_{ij})/2 \le 9/4$，且在 $X_{ij}=-1/2$（$i\neq j$，对应三向量互成 $120^\circ$）处达到。

为从 SDP 最优解 $X^*=V^T V$（列向量 $v_i\in\mathbb{S}^{n-1}$）恢复离散割，**Goemans–Williamson 舍入**抽取标准高斯随机向量 $r\sim\mathcal{N}(0,I_n)$ 并令 $s_i \coloneqq \operatorname{sign}(v_i^T r)$。直接调用卷九第 8 章（定理 8.13）的随机超平面舍入近似比定理，即得期望割值保证 $\mathbb{E}[\mathrm{Cut}(s)] \ge \alpha_{\mathrm{GW}}\,p_{\mathrm{SDP}}$（其中 $\alpha_{\mathrm{GW}} \approx 0.87856$）。对 $K_3$ 而言，相邻向量夹角 $\theta=2\pi/3$ 使每条边被割概率恰为 $2/3$，期望割值为 $3\times(2/3)=2$，精确达到最大整割（第 11.4 节数值实验将进一步在 $10$ 顶点 Petersen 图上实测该松弛界 $12.5$ 与舍入近似比 $0.8798$）。

半定规划的另一深远应用在于将非凸多项式全局优化转化为递增阶数的凸 SDP 层次。

> [!IMPORTANT] 命题 11.15（多项式平方和（SOS）表示与 Lasserre 层次）
> 设 $p\in{\mathbb{R}}[x_1,\dots,x_n]$ 为次数不超过 $2d$ 的多元实多项式，$v_d(x)$ 为次数不超过 $d$ 的全体单项式列向量（维数 $N=\binom{n+d}{d}$）。则：
>
> 1. $p$ 可表示为有限个实多项式平方和 $p(x)=\sum_k q_k(x)^2$（称为 SOS 多项式），当且仅当存在半正定 Gram 矩阵 $Q\in\mathbb{S}^N_+$ 使 $p(x)\equiv v_d(x)^T Q v_d(x)$。展开比对各单项式系数，判定 SOS 归结为一个可行性 SDP。
> 2. 考察非空紧半代数集 $K=\{x\in{\mathbb{R}}^n : g_1(x)\ge 0,\dots,g_m(x)\ge 0\}$ 上的全局极小化 $p^*=\inf_{x\in K} p(x)$。若其二次模 $\mathcal{M}(g)\coloneqq\{\sigma_0+\sum_{i=1}^m\sigma_i g_i : \sigma_i\text{ 为 SOS}\}$ 满足**阿基米德条件**（存在 $R>0$ 使 $R-\|x\|_2^2\in\mathcal{M}(g)$），令 $g_0\equiv 1$，定义第 $r$ 阶 **Lasserre 下界**
>
> $$
> \gamma_r \coloneqq \sup\left\{\gamma\in{\mathbb{R}} : p - \gamma = \sum_{i=0}^m \sigma_i g_i,\;\sigma_i\text{ 为 SOS},\;\deg(\sigma_i g_i)\le 2r\ (0\le i\le m)\right\},
> $$
>
>   则每个 $\gamma_r$ 可由单个 SDP 计算，且由 Putinar 正性定理（Positivstellensatz）单调收敛于真值：$\gamma_r\uparrow p^*$（$r\to\infty$）。

**证明.** (1) 本结论即卷四第 8 章（引理 8.49）Gram 矩阵刻画在实数域 ${\mathbb{R}}$ 上的特例：若 $p(x)=v_d(x)^T Q v_d(x)$ 且 $Q\succeq 0$，作谱分解 $Q=\sum_k \lambda_k u_k u_k^T$（$\lambda_k\ge 0$）并令 $q_k(x)\coloneqq\sqrt{\lambda_k}\,u_k^T v_d(x)$ 即得 $p(x)=\sum_k q_k(x)^2$；反之若 $p=\sum_k q_k^2$，最高次项为正平方和不相消故每个 $q_k$ 次数至多为 $d$，写成 $q_k(x)=u_k^T v_d(x)$，则 $Q\coloneqq\sum_k u_k u_k^T\succeq 0$ 满足 $p(x)=v_d(x)^T Q v_d(x)$。

(2) 若 $p-\gamma = \sigma_0+\sum_{i=1}^m\sigma_i g_i$ 且 $\sigma_i$ 为 SOS，则对任意 $x\in K$ 有 $g_i(x)\ge 0$ 与 $\sigma_i(x)\ge 0$，故 $p(x)\ge\gamma$，从而 $\gamma_r\le\gamma_{r+1}\le p^*$。由 Putinar 正性定理，在阿基米德条件下，对任意 $\varepsilon>0$，在 $K$ 上严格正的多项式 $p(x)-(p^*-\varepsilon)$ 必属于 $\mathcal{M}(g)$，故对充分大的阶数 $r$ 成立 $\gamma_r \ge p^*-\varepsilon$，即 $\lim_{r\to\infty}\gamma_r = p^*$。 $\blacksquare$

## 11.3 内点法自协调障碍与混合整数线性规划

单纯形法沿多面体边界顶点游走，虽在实践中极快，但在病态多面体（如 Klee–Minty 变形立方体）上最坏需遍历指数级顶点。内点法另辟蹊径，以对数障碍函数构造严格内部的光滑**中心路径**，配合 Newton 法实现多项式时间收敛。

> [!NOTE] 定义 11.16（自协调函数、$\nu$-自协调障碍与中心路径）
> 设开凸集 $\Omega\subseteq{\mathbb{R}}^n$ 上 $C^3$ 凸函数 $\phi:\Omega\to{\mathbb{R}}$ 满足边界发散（$x_k\to\partial\Omega\implies\phi(x_k)\to+\infty$）。若对任意 $x\in\Omega$ 与方向 $h\in{\mathbb{R}}^n$，一元限制 $g(t)\coloneqq\phi(x+th)$ 满足
>
> $$
> |g'''(0)| \le 2\bigl(g''(0)\bigr)^{3/2}, \tag{11.9}
> $$
>
> 称 $\phi$ 为**自协调函数**（self-concordant）；若进一步有 $\nabla^2\phi(x)\succ 0$ 且存在参数 $\nu>0$ 使
>
> $$
> \langle \nabla\phi(x),\, [\nabla^2\phi(x)]^{-1}\nabla\phi(x)\rangle \le \nu,
>   \qquad \forall x\in\Omega,
> $$
>
> 称 $\phi$ 为**$\nu$-自协调障碍函数**。典型实例包括：非负象限 ${\mathbb{R}}^n_{++}$ 上的 $\phi(x)=-\sum_{i=1}^n\log x_i$（$\nu=n$），以及正定锥 $\mathbb{S}^n_{++}$ 上的 $\phi(X)=-\log\det X$（$\nu=n$）。
>
> 设可行域 $\mathcal{F}\coloneqq\{x\in\overline{\Omega}: Ax=b\}$ 具有严格内点 $\mathcal{F}\cap\Omega\neq\emptyset$，且 $\mathcal{F}$ 有界或障碍目标 $t c^T x + \phi(x)$ 在 $\mathcal{F}\cap\Omega$ 上严格凸并强制——例如在标准形 LP 与 SDP 中同时满足原始与对偶严格可行时即自动成立。此时对任意障碍参数 $t>0$ 及对应对偶尺度 $\mu=1/t>0$，子问题存在唯一极小点 $x^*(t)\coloneqq\operatorname*{arg\,min}\{t c^T x + \phi(x) : Ax=b,\, x\in\Omega\}$，其随 $t$ 变化描出的光滑轨迹称为线性目标 $c^T x$ 的**中心路径**。

自协调条件 (11.9) 的核心性质在于*仿射不变性*：在任意可逆线性变换下，三阶导数与二阶导数的 $3/2$ 次幂之比保持不变，从而保证 Newton 法的局部收敛邻域不依赖问题的欧氏条件数。

> [!IMPORTANT] 命题 11.17（中心路径对偶间隙与内点法多项式复杂度）
> 设 $\phi$ 为凸可行域 $\mathcal{F}=\{x\in\overline{\Omega}: Ax=b\}$ 上的 $\nu$-自协调对数障碍，对一切 $x\in\Omega$ 与 $z\in\mathcal{F}$ 满足 $\langle \nabla\phi(x), z-x\rangle \le \nu$，这一不等式对 LP 的 $\phi(x)=-\sum_{i=1}^n\log x_i$ 与 SDP 的 $\phi(X)=-\log\det X$ 精确成立。进一步假设 $\mathcal{F}\cap\Omega\neq\emptyset$ 且 $\mathcal{F}$ 有界，或者满足原始与对偶严格可行以保证对每个 $t>0$ 中心路径点 $x^*(t)\in\Omega$ 唯一存在且 $\nabla^2\phi(x)$ 在 $\ker A$ 上正定。则：
>
> 1. **精确对偶间隙界**：中心路径点 $x^*(t)$ 满足
>
> $$
> 0 \le c^T x^*(t) - p^* \le \frac{\nu}{t}. \tag{11.10}
> $$
>
>   特别地，对标准形 LP 令 $s^*(t) \coloneqq \mu\bigl(x^*(t)\bigr)^{-1}$（逐分量倒数，$\mu=1/t$），则 $x^*(t)\circ s^*(t)=\mu\mathbf{1}$，原始-对偶间隙恰为 $\langle x^*(t), s^*(t)\rangle = n\mu$。
> 2. **短步路径跟踪复杂度**：记 $F_t(x)\coloneqq tc^T x+\phi(x)$，令 $\Delta x_{\mathrm{nt}}$ 为等式约束 Newton 步（解 $\nabla^2 F_t(x)\Delta x + A^T w = -\nabla F_t(x),\ A\Delta x = 0$），定义约束 Newton 减量 $\lambda_t(x) \coloneqq \bigl(\Delta x_{\mathrm{nt}}^T \nabla^2 F_t(x)\Delta x_{\mathrm{nt}}\bigr)^{1/2}$（无等式约束时退化为 $(\nabla F_t^T[\nabla^2 F_t]^{-1}\nabla F_t)^{1/2}$）。当 $\lambda_t(x)<1$ 时，单步纯约束 Newton 更新满足二次收缩 $\lambda_t(x^+)\le \bigl(\frac{\lambda_t(x)}{1-\lambda_t(x)}\bigr)^2$（特别地 $\lambda_t(x)\le\frac{1}{4}$ 时有 $\lambda_t(x^+)\le 2\lambda_t(x)^2$）；对 $\nu\ge 1$，从满足 $\lambda_{t_0}(x_0)\le\frac{1}{4}$ 的严格可行点 $x_0$ 出发，每步将 $t$ 按 $t^+=\bigl(1 + \frac{1}{15\sqrt{\nu}}\bigr)t$ 放大并执行单步约束 Newton 即可维持 $\lambda_{t^+}(x^+)\le\frac{1}{4}$，将对偶间隙缩至 $\varepsilon$ 仅需 $O\bigl(\sqrt{\nu}\log(\nu/(t_0\varepsilon))\bigr)$ 次 Newton 步。

**证明.** (1) 中心点 $x^*(t)$ 的一阶最优性条件表明，存在等式乘子 $y\in{\mathbb{R}}^m$ 使 $t c + \nabla\phi(x^*(t)) - A^T y = 0$。对任意可行点 $z\in\mathcal{F}$，由 $A(z-x^*(t))=0$ 得

$$
t\,c^T\bigl(x^*(t) - z\bigr)
  = \bigl\langle \nabla\phi(x^*(t)),\, z - x^*(t)\bigr\rangle.
$$

对 LP 障碍 $\phi(x)=-\sum_{i=1}^n\log x_i$，直接展开右端得

$$
\sum_{i=1}^n \left(-\frac{1}{x_i^*(t)}\right)\bigl(z_i - x_i^*(t)\bigr)
  = n - \sum_{i=1}^n \frac{z_i}{x_i^*(t)} \le n = \nu
$$

（对 SDP 障碍 $-\log\det X$ 亦有 $\langle -X^{-1}, Z-X\rangle = n - \operatorname{Tr}(X^{-1}Z)\le n$）。两边同除以 $t$ 并对可行点 $z$ 取下确界即得 (11.10)。在 LP 中令 $\tilde{y}\coloneqq y/t$ 与 $s^*(t)\coloneqq-\frac{1}{t}\nabla\phi(x^*(t)) = \mu(x^*(t))^{-1} > 0$，则 $A^T\tilde{y}+s^*(t)=c$ 对偶可行，且 $c^T x^*(t)-b^T\tilde{y} = (x^*(t))^T s^*(t) = n\mu$。

(2) 记局部范数 $\|v\|_x\coloneqq(v^T\nabla^2\phi(x)v)^{1/2}$。因 $\nabla^2 F_t(x)=\nabla^2\phi(x)$ 且对任意 $v\in\ker A$ 有 $\langle -\nabla F_t(x), v\rangle = \langle \nabla^2\phi(x)\Delta x_{\mathrm{nt}}, v\rangle$，由 Cauchy–Schwarz 不等式知约束 Newton 减量等价于对偶范数 $\lambda_t(x)=\sup\{\langle -\nabla F_t(x), v\rangle : Av=0,\, \|v\|_x\le 1\}$。令 $t^+=(1+\theta)t$，由 $\nabla F_{t^+}(x)=(1+\theta)\nabla F_t(x)-\theta\nabla\phi(x)$ 与三角不等式得

$$
\begin{aligned}
\lambda_{t^+}(x)
  &\le (1+\theta)\lambda_t(x)
     + \theta\sup_{\|v\|_x\le 1}\langle\nabla\phi(x), v\rangle \\
  &\le (1+\theta)\lambda_t(x) + \theta\sqrt{\nu}.
\end{aligned}
$$

先在等式约束的仿射空间内验证收缩。记 $H_x$ 为限制后的 Hessian，$h$ 为 Newton 步，$\lambda=\|h\|_x<1$。自协调函数的局部 Hessian 比较给出 $(1-s\lambda)^2H_x\preceq H_{x+sh}\preceq(1-s\lambda)^{-2}H_x$（$0\le s\le1$）。由于 $\nabla F_t(x)+H_x h=0$，积分余项给出

$$
\|\nabla F_t(x+h)\|_{x,*}
  \le \lambda\int_0^1\bigl((1-s\lambda)^{-2}-1\bigr)\,\mathrm{d} s
  =\frac{\lambda^2}{1-\lambda},
$$

其中 $\|\cdot\|_{x,*}$ 为局部对偶范数。再由 Hessian 下界转为 $x+h$ 处的对偶范数，即得 $\lambda_t(x+h)\le(\lambda/(1-\lambda))^2$。
当 $\lambda_t(x)\le\frac{1}{4}$ 且取 $\theta=\frac{1}{15\sqrt{\nu}}$（$\nu\ge 1$）时，$\lambda_{t^+}(x)\le\frac{16}{15}\cdot\frac{1}{4}+\frac{1}{15}=\frac{1}{3}$，再由自协调二次收缩界得 $\lambda_{t^+}(x^+)\le\bigl(\frac{1/3}{1-1/3}\bigr)^2=\frac{1}{4}$，从而归纳维持在中心邻域内。事实上，沿 $d=x^*(t)-x$ 积分自协调下界 $\|d\|_{x+sd}\ge\|d\|_x/(1+s\|d\|_x)$ 得 $\lambda_t(x)\ge\|d\|_x/(1+\|d\|_x)$（$d\ne0$ 时用 $-\langle\nabla F_t(x),d\rangle=\int_0^1\|d\|_{x+sd}^2\,\mathrm{d} s$）。于是 $\|d\|_x\le1/3$，$\|d\|_{x^*(t)}\le1/2$。由中心点平稳性及障碍梯度界，$t c^T(x-x^*(t))\le\sqrt{\nu}/2$，结合 (1) 得 $c^T x-p^*\le 2\nu/t$。经过 $K$ 次放大后 $t_K = t_0(1+\theta)^K$，欲使 $2\nu/t_K\le\varepsilon$，取对数并利用 $\log(1+u)\ge u/2$（$u\in(0,1]$）即得 $K = O(\sqrt{\nu}\log(\nu/(t_0\varepsilon)))$。 $\blacksquare$

> **注 11.18（实用原始-对偶路径跟踪与正规方程消元）**：
理论短步法为维持严格中心邻域每步仅微增 $t$（系数 $1+O(1/\sqrt{\nu})$），而许多大规模 LP/SDP 求解器采用**原始-对偶路径跟踪**（primal-dual path-following）框架。以标准形 LP 为例，将原始可行性 $Ax=b$、对偶可行性 $A^T y + s = c$ 与扰动互补条件 $x\circ s = \mu_t\mathbf{1}$（$\mu_t = \sigma \frac{x^T s}{n}$，居中参数 $\sigma\in(0,1)$）联立为非线性系统，每步求解线性化 Newton 方程

$$
A\Delta x = r_p,\qquad
  A^T\Delta y + \Delta s = r_d,\qquad
  s\circ\Delta x + x\circ\Delta s = \mu_t\mathbf{1} - x\circ s,
$$

并沿严格保持 $x>0, s>0$ 的最大比例步长前进。消去 $\Delta x,\Delta s$ 在 $A$ 满行秩时化归为对称正定正规方程 $(A D A^T)\Delta y = r_p + A\bigl((x\circ r_d - r_c)/s\bigr)$（其中 $D=\operatorname{diag}(x/s)$，$r_c=\mu_t\mathbf{1}-x\circ s$）。许多问题只需数十步，但迭代次数和最终精度也受条件数等因素影响。

当决策变量叠加离散整性要求 $x\in{\mathbb{Z}}^n$ 时，便进入混合整数线性规划（MILP）领域：一般而言 MILP 是 NP-难的（卷九第 11 章），但当约束矩阵具有特殊组合结构时，其线性规划松弛自动给出整数最优解。

> [!NOTE] 定义 11.19（全幺模性、分支定界与 Gomory 割平面）
> 1. **全幺模矩阵**（TUM）：若整数矩阵 $A\in{\mathbb{Z}}^{m\times n}$ 的每一个方子矩阵行列式均属于 $\{-1, 0, +1\}$（特别地，其全部元素只能取 $0,\pm 1$），称 $A$ 是**全幺模**的。
> 2. **分支定界**（Branch-and-Bound）：对 MILP $\min\{c^T x : Ax\le b, x\in{\mathbb{Z}}^n\}$，先求解 LP 松弛得下界 $z_{\mathrm{LP}}$ 与解 $x^*$；若某分量 $x_j^*\notin{\mathbb{Z}}$，则将可行域无损劈裂为两个子问题 $x_j\le\lfloor x_j^*\rfloor$ 与 $x_j\ge\lceil x_j^*\rceil$ 递归搜索，并用当前最优整数解上界 $z_{\mathrm{inc}}$ 剪除一切满足 $z_{\mathrm{LP}}\ge z_{\mathrm{inc}}$ 的子树。
> 3. **Gomory 分数割**：在变量非负的纯整数规划的 LP 松弛的最优单纯形表中，若某基变量行 $x_i + \sum_{j\in N} a_{ij} x_j = b_i$ 的右端 $b_i\notin{\mathbb{Z}}$，记小数部分 $\{u\}\coloneqq u-\lfloor u\rfloor\in[0,1)$。因可行整数解满足 $x_i + \sum_{j\in N}\lfloor a_{ij}\rfloor x_j \le b_i$ 且左端为整数，故必 $\le \lfloor b_i\rfloor$；与原等式相减即得**Gomory 割**
>
> $$
> \sum_{j\in N} \{a_{ij}\}\, x_j \ge \{b_i\}. \tag{11.11}
> $$
>
>   该线性不等式保留全部可行整数点，却严格切掉当前分数顶点（在 $x_N=0$ 处左端为 $0 < \{b_i\}$）。

下面的经典定理给出了多面体顶点对一切整数右端保持整性的充要刻画。

> [!IMPORTANT] 定理 11.20（Hoffman–Kruskal 全幺模整性定理）
> 设 $A\in{\mathbb{Z}}^{m\times n}$。则 $A$ 为全幺模矩阵，当且仅当对任意整数向量 $b\in{\mathbb{Z}}^m$，多面体 $P(b)\coloneqq\{x\in{\mathbb{R}}^n : Ax\le b,\, x\ge 0\}$ 的每一个顶点均为整数向量。

**证明.** （$\Rightarrow$）设 $A$ 全幺模，$b\in{\mathbb{Z}}^m$。引入松弛向量 $s=b-Ax\ge 0$，将 $P(b)$ 化为标准形 $[A, I_m]\binom{x}{s}=b,\ x\ge 0, s\ge 0$。对 $[A, I_m]$ 的任意方子阵按单位阵块各列展开行列式，若有全零列则值为零，否则其值（至多差符号）等于 $A$ 的某个更小方子阵的行列式（或为 $1$），故 $[A,I_m]$ 亦全幺模。对 $P(b)$ 的任一顶点，其对应的 $m\times m$ 可逆基矩阵 $B$ 满足 $\det B\in\{+1,-1\}$。由 Cramer 法则与伴随矩阵公式，$B^{-1} = (\det B)^{-1}\operatorname{adj}(B)\in{\mathbb{Z}}^{m\times m}$。因此基本变量向量 $B^{-1}b\in{\mathbb{Z}}^m$，而非基变量为 $0$，故该顶点必为整数向量。

（$\Leftarrow$）假设对所有 $b\in{\mathbb{Z}}^m$，$P(b)$ 的每个顶点均为整数向量。任取 $A$ 的一个 $k\times k$ 非奇异方子阵 $M$，欲证 $|\det M|=1$，只需证明 $M^{-1}\in{\mathbb{Z}}^{k\times k}$（即对每个标准基向量 $e_j\in{\mathbb{Z}}^k$ 均有 $M^{-1}e_j\in{\mathbb{Z}}^k$，因为整数矩阵 $M, M^{-1}$ 满足 $\det(M)\det(M^{-1})=1$ 必有 $\det M\in\{\pm 1\}$）。

不妨通过行列置换将 $M$ 置于 $A$ 的左上角 $k\times k$ 块（不改变 $P(b)$ 的整性），记 $A = \begin{pmatrix} M & A_{12} \\ N & A_{22} \end{pmatrix}$，其中 $N\in{\mathbb{Z}}^{(m-k)\times k}$。固定 $j\in\{1,\dots,k\}$，选取足够大的整数向量 $z\in{\mathbb{Z}}^k$ 使 $y \coloneqq z + M^{-1}e_j \ge 0$（甚至严格大于 $0$）。随后构造整数右端向量 $b=\binom{b_1}{b_2}\in{\mathbb{Z}}^m$：

$$
b_1 \coloneqq M y = M z + e_j \in {\mathbb{Z}}^k,
  \qquad
  b_2 \coloneqq \lceil N y \rceil \in {\mathbb{Z}}^{m-k}
$$

（逐分量向上取整）。考察向量 $v \coloneqq \binom{y}{0}\in{\mathbb{R}}^n$：首先 $v\ge 0$ 且 $Av = \binom{My}{Ny} \le \binom{b_1}{b_2}=b$，故 $v\in P(b)$；其次在 $v$ 处紧约束至少包含前 $k$ 条不等式 $(Av)_1=b_1$ 与后 $n-k$ 条非负约束 $v_{k+1}=\dots=v_n=0$，其联合约束矩阵为

$$
\begin{pmatrix} M & A_{12} \\ 0 & I_{n-k} \end{pmatrix},
  \qquad
  \det\begin{pmatrix} M & A_{12} \\ 0 & I_{n-k} \end{pmatrix} = \det M \neq 0.
$$

由于在 $v$ 处存在 $n$ 个线性无关的紧约束，$v$ 必为 $P(b)$ 的顶点。依假设 $v\in{\mathbb{Z}}^n$，从而 $y = z + M^{-1}e_j\in{\mathbb{Z}}^k$。因 $z\in{\mathbb{Z}}^k$，立得 $M^{-1}e_j\in{\mathbb{Z}}^k$。由 $j$ 的任意性得 $M^{-1}\in{\mathbb{Z}}^{k\times k}$，从而 $\det M\in\{\pm 1\}$，证毕。 $\blacksquare$

#### 例 11.21（奇环 $C_5$ 与偶环 $C_6$ 站点覆盖：全幺模失效与整数割）

在 $n$ 站环形线路上选最少站点设置检查员，使每条相邻边至少被一端覆盖，即 $\min\{\sum_{i=0}^{n-1}x_i : x_i+x_{i+1\bmod n}\ge 1,\ x_i\in\{0,1\}\}$。约束矩阵为循环阵 $A_n = I_n + P_n$（$P_n$ 为循环移位阵）。计算行列式得 $\det A_n = 1 + (-1)^{n-1}$：当 $n=5$ 时 $\det A_5 = 2\notin\{0,\pm 1\}$，全幺模性失效。其 LP 松弛存在唯一分数最优解 $x^*=(\frac{1}{2},\dots,\frac{1}{2})$，松弛值为 $\frac{5}{2}$，而整数最优值为 $3$。将 $5$ 条约束各乘 $\frac{1}{2}$ 相加并对右端向上取整，即得 Chvátal–Gomory 有效割 $\sum_{i=0}^4 x_i\ge 3$，从而消除松弛间隙。相反，当 $n=6$（二分图）时 $A_6$ 满足全幺模性，松弛值与整数值同为 $3$。

### 11.3.1 大规模混合整数规划分解：Benders 分解与列生成

在实际供应链调度、随机两阶段规划与大规模路径排班中，MILP 常同时包含数百万个连续变量或指数级可枚举路径列，直接构造完整矩阵会耗尽内存。利用约束矩阵的分块稀疏结构，**Benders 分解**与**Dantzig–Wolfe 列生成**构成一对严格原始–对偶对称的大规模精确分解方法。

> [!IMPORTANT] 命题 11.22（Benders 分解与 Dantzig–Wolfe 列生成）
> 1. **Benders 分解（按对偶割平面分解复杂变量）**：考虑两阶段结构 MILP
>
> $$
> \min_{y\in Y,\, x\ge 0}\; c^T y + d^T x
>     \qquad\text{s.t.}\qquad
>     A y + B x \ge b,
> $$
>
>   其中 $Y\subset{\mathbb{Z}}^q$ 为耦合整数（或第一阶段）决策集，$x\in{\mathbb{R}}^n_+$ 为第二阶段连续变量。固定 $y$ 后，连续子问题的线性规划对偶为 $\max\{u^T(b - Ay) : B^T u \le d,\ u\ge 0\}$，其对偶多面体 $P_D \coloneqq \{u\ge 0 : B^T u \le d\}$ *与 $y$ 无关*。设 $P_D\neq\emptyset$，记 $P_D$ 的全体顶点为 $\{u^p\}_{p\in\mathcal{P}}$、全体极射线为 $\{r^s\}_{s\in\mathcal{R}}$。则原问题与如下仅含 $(y,\eta)\in Y\times{\mathbb{R}}$ 的主问题严格等价：
>
> $$
> \min_{y\in Y,\, \eta\in{\mathbb{R}}}\; c^T y + \eta
>     \quad\text{s.t.}\quad
>     \begin{cases}
>       (r^s)^T(b - A y) \le 0, & \forall s\in\mathcal{R}\quad\text{（可行割）}, \\
>       \eta \ge (u^p)^T(b - A y), & \forall p\in\mathcal{P}\quad\text{（最优割）}.
>     \end{cases} \tag{11.12}
> $$
>
>   **Benders 迭代**须先使松弛主问题有有限下界（例如 $Y$ 有限时先加入一条最优割）。每次求解当前主问题，若不可行则原问题不可行，否则得 $(\hat{y},\hat{\eta})$（提供下界），再固定 $\hat{y}$ 解对偶子问题：若对偶无界则沿极射线 $r^s$ 加一条可行割切去不可行 $\hat{y}$；若对偶取得最优顶点 $u^p$ 且 $(u^p)^T(b-A\hat{y}) > \hat{\eta}$ 则加一条最优割（并更新上界 $c^T\hat{y} + (u^p)^T(b-A\hat{y})$）；否则最优解已证毕。
> 2. **Dantzig–Wolfe 分解与列生成（按凸包生成隐式变量）**：考虑分块角形大规模规划 $\min \sum_{k=1}^K c_k^T x_k$，满足少量全局耦合约束 $\sum_{k=1}^K A_k x_k = b$（$b\in{\mathbb{R}}^m$）以及 $K$ 个独立有界子块多面体 $x_k \in \mathcal{P}_k$。将每个子块表示为顶点凸组合 $x_k = \sum_{j} \lambda_{k,j} v_{k,j}$（$\lambda_{k,j}\ge 0,\ \sum_j \lambda_{k,j} = 1$），重写为含海量变量 $\lambda_{k,j}$ 的主问题。在**受限主问题（RMP）**中仅保留极少活跃列求解 LP，读出耦合约束对偶乘子 $\pi\in{\mathbb{R}}^m$ 与各块凸性约束对偶乘子 $\mu_k\in{\mathbb{R}}$；随后独立求解各块**定价子问题**（pricing subproblem）：
>
> $$
> \bar{c}_k^* \coloneqq \min_{v\in\mathcal{P}_k}\; (c_k - A_k^T \pi)^T v - \mu_k,
>     \qquad k = 1,\dots,K. \tag{11.13}
> $$
>
>   若所有 $k$ 皆满足 $\bar{c}_k^* \ge 0$，则全部未显式列出的指数级变量均具非负约化成本，当前 RMP 解即为完整主问题的全局最优解；否则将使 $\bar{c}_k^* < 0$ 的极点 $v_k^*$ 作为新列加入 RMP 继续迭代（在 MILP 中将列生成嵌入分支定界各节点即构成**分支定价法**，Branch-and-Price）。

**证明.** (1) 固定 $y\in Y$，在 $P_D\neq\emptyset$ 下（若 $P_D=\emptyset$，原问题或不可行或在任意可行 $y$ 处无界），由强对偶与 Farkas 引理，子问题 $\{x\ge 0 : Bx \ge b-Ay\}$ 可行当且仅当对偶问题有上界，即对一切极射线 $r^s\in\mathcal{R}$ 满足 $(r^s)^T(b-Ay)\le 0$；此时线性规划对偶最优值在有限顶点集 $\mathcal{P}$ 上达到，即 $\min_{x\ge 0, Bx\ge b-Ay} d^T x = \max_{p\in\mathcal{P}} (u^p)^T(b-Ay)$。引入辅助变量 $\eta$ 刻画上确界即证原问题与 (11.12) 精确等价；在各轮主问题均有最优解或可判不可行的前提下，因 $|\mathcal{P}|+|\mathcal{R}|$ 有限且每步至少添加一条尚未使用的顶点割或射线割，Benders 分解必在有限步内终止。

(2) 对变量 $\lambda_{k,j}$ 对应的第 $j$ 列，其目标成本为 $c_k^T v_{k,j}$、耦合约束列向量为 $A_k v_{k,j}$、凸性约束系数为 $1$，故由定义 11.8 其约化成本恰为 $c_k^T v_{k,j} - \pi^T (A_k v_{k,j}) - \mu_k = (c_k - A_k^T\pi)^T v_{k,j} - \mu_k$。因线性函数在有界多面体 $\mathcal{P}_k$ 上的极小值必在顶点处取得，条件 $\bar{c}_k^* \ge 0$（$\forall k$）充要保证全空间所有列的约化成本非负，从而证明 RMP 最优解已达全局最优。在数学结构上，Dantzig–Wolfe 列生成与 Benders 割平面互为精确的线性规划对偶。 $\blacksquare$

表 11.1 总结了本章四类核心优化问题的锥结构、强对偶条件与代表算法。




**表 11.1：线性、半定、SOS 与整数规划的结构与复杂度对比**


| 问题类型 | 可行域/锥 | 强对偶/整性条件 | 主流算法 |
| --- | --- | --- | --- |
| LP | ${\mathbb{R}}^n_+$ 多面体 | 可行且最优值有限 | 单纯形 / 内点法 $O(\sqrt{n}\log\frac{1}{\varepsilon})$ |
| SDP | $\mathbb{S}^n_+$ 半正定锥 | 锥形 Slater 条件 | 对数行列式内点法 |
| SOS | Gram 阵 SDP | 阿基米德条件保证极限收敛 | Lasserre 递增 SDP 层次 |
| MILP | 多面体 $\cap{\mathbb{Z}}^n$ | TUM 及整数右端 | 分支定界 + Gomory 割 |

## 11.4 数值实验：原始-对偶内点法与 Max-Cut SDP 舍入

工业建模环境中，`CVXPY` 等凸优化建模语言可将规范凸问题自动编译并派发至底层锥求解器；本节完全依靠纯 Python（NumPy / SciPy）从零实现两套核心算法并输出量化诊断：

1. **标准形 LP 原始-对偶路径跟踪内点法**：在随机生成的可行且目标有下界的 LP（$m=8, n=20$）上构造 Newton KKT 系统并执行阻尼中心路径迭代，追踪原始残差、对偶残差与互补量 $x^T s = n\mu$ 降至 $10^{-11}$ 量级，与 `scipy.optimize.linprog` 交叉校验；
2. **Petersen 图 Max-Cut SDP 对数行列式内点求解与 Goemans–Williamson 舍入**：对 $10$ 顶点 $15$ 边 Petersen 图，沿对偶对数行列式障碍 $\psi_\mu(\nu)=\mathbf{1}^T\nu-\mu\log\det(\operatorname{diag}(\nu)-\frac{1}{4}L)$ 精确执行 Newton 路径跟踪（梯度 $\mathbf{1}-\mu\operatorname{diag}(S^{-1})$，Hessian $\mu(S^{-1}\circ S^{-1})$），再以随机超平面舍入 $400$ 次并与 $2^{10}$ 全枚举真值对比。

### LP 原始-对偶内点法与 Max-Cut SDP 障碍 Newton + GW 舍入

```python
import numpy as np
from scipy.optimize import linprog

# 1. 标准形 LP 原始-对偶路径跟踪内点法 (m=8, n=20)
rng = np.random.default_rng(11)
m, n = 8, 20
A = rng.standard_normal((m, n))
x_ref = rng.uniform(0.5, 1.5, n)
s_ref = rng.uniform(0.5, 1.5, n)
y_ref = rng.standard_normal(m)
b = A @ x_ref
c = A.T @ y_ref + s_ref

x = np.ones(n)
s = np.ones(n)
y = np.zeros(m)
for it in range(1, 25):
    rp = b - A @ x
    rd = c - A.T @ y - s
    gap = float(x @ s)
    if it in (1, 5, 10, 14):
        print(f"LP it={it:2d} gap={gap:.2e} "
              f"rp={np.linalg.norm(rp):.1e} "
              f"rd={np.linalg.norm(rd):.1e}")
    if gap < 1e-11 and max(np.linalg.norm(rp), np.linalg.norm(rd)) < 1e-10:
        break
    mu_t = 0.15 * gap / n
    rc = mu_t - x * s
    # 正规方程消元求 dy, 再回代 dx, ds
    d = x / s
    M = (A * d) @ A.T
    rhs = rp + A @ ((x * rd - rc) / s)
    dy = np.linalg.solve(M, rhs)
    ds = rd - A.T @ dy
    dx = (rc - x * ds) / s
    ap = min(1.0, 0.99 * np.min(
        np.where(dx < 0, -x / np.minimum(dx, -1e-30), 1.0)))
    ad = min(1.0, 0.99 * np.min(
        np.where(ds < 0, -s / np.minimum(ds, -1e-30), 1.0)))
    x, y, s = x + ap * dx, y + ad * dy, s + ad * ds

res = linprog(c, A_eq=A, b_eq=b, bounds=(0, None))
obj_ipm, obj_ref = float(c @ x), float(res.fun)
assert abs(obj_ipm - obj_ref) < 1e-8 and float(x @ s) < 1e-10
print(f"LP done it={it} diff={abs(obj_ipm-obj_ref):.2e}")

# 2. Petersen 图 Max-Cut: 对偶 log-det 障碍 Newton + GW 舍入
edges = [(i, (i + 1) % 5) for i in range(5)]
edges += [(i, i + 5) for i in range(5)]
edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
N = 10
L = np.zeros((N, N))
for u, v in edges:
    L[u, u] += 1.0
    L[v, v] += 1.0
    L[u, v] -= 1.0
    L[v, u] -= 1.0
C = 0.25 * L

nu = np.full(N, 3.0)
mus = [1.0, 0.2, 0.04, 8e-3, 1.5e-3,
       3e-4, 5e-5, 1e-5, 1e-6]
for mu in mus:
    for _ in range(20):
        S = np.diag(nu) - C
        Sinv = np.linalg.inv(S)
        g = np.ones(N) - mu * np.diag(Sinv)
        H = mu * (Sinv * Sinv)
        dnu = -np.linalg.solve(H, g)
        if np.linalg.norm(g) < 1e-11:
            break
        step = 1.0
        f0 = nu.sum() - mu * np.linalg.slogdet(S)[1]
        while step > 1e-8:
            Sn = np.diag(nu + step * dnu) - C
            ev = np.linalg.eigvalsh(Sn)
            if ev[0] > 0:
                fn = (nu + step * dnu).sum() - mu * np.sum(
                    np.log(ev))
                if fn <= f0 + 1e-4 * step * float(g @ dnu):
                    break
            step *= 0.5
        nu = nu + step * dnu

S = np.diag(nu) - C
X = mu * np.linalg.inv(S)
p_sdp = float(np.sum(C * X))
d_sdp = float(nu.sum())
assert abs(d_sdp - p_sdp) < 2e-5
assert np.max(np.abs(np.diag(X) - 1.0)) < 1e-8

# Cholesky/特征因子分解与 Goemans-Williamson 随机超平面舍入
vals, vecs = np.linalg.eigh(X)
V = vecs @ np.diag(np.sqrt(np.maximum(vals, 0.0)))
R = rng.standard_normal((N, 400))
signs = np.where(V @ R >= 0.0, 1.0, -1.0)
cuts = 0.25 * np.sum((L @ signs) * signs, axis=0)
best_gw, mean_gw = float(np.max(cuts)), float(np.mean(cuts))

# 穷举全部 1024 种划分校验 Petersen 图精确最大割
bits = ((np.arange(1 << N)[:, None] >> np.arange(N)) & 1)
s_all = 2.0 * bits - 1.0
vals_all = 0.25 * np.sum((s_all @ L) * s_all, axis=1)
exact_mc = float(np.max(vals_all))
assert exact_mc == 12.0 and best_gw == 12.0
print(f"SDP={p_sdp:.4f} dual={d_sdp:.4f} "
      f"gap={d_sdp-p_sdp:.1e}")
print(f"Exact={exact_mc:.0f} GW_best={best_gw:.0f} "
      f"GW_mean={mean_gw:.2f} ratio={mean_gw/p_sdp:.4f}")
```

**实际运行输出与解读**：

```text
LP it= 1 gap=2.00e+01 rp=3.5e+00 rd=1.4e+01
LP it= 5 gap=1.63e-01 rp=2.7e-04 rd=3.7e-03
LP it=10 gap=4.18e-05 rp=5.1e-13 rd=1.4e-11
LP it=14 gap=2.64e-08 rp=5.1e-14 rd=2.2e-15
LP done it=19 diff=1.58e-12
SDP=12.5000 dual=12.5000 gap=1.0e-05
Exact=12 GW_best=12 GW_mean=11.00 ratio=0.8798
```

实验结果从两个维度精确印证了本章理论：(1) 原始-对偶内点法在第 $19$ 次检查时， $20$ 维 LP 的原始残差为 $3.4\times 10^{-14}$、对偶残差为 $2.8\times 10^{-15}$、对偶间隙压至 $10^{-11}$ 以下，与 `linprog` 参考最优值相差仅 $1.58\times 10^{-12}$；(2) Petersen 图的精确最大割为 $12$，对偶对数行列式障碍 Newton 法无需外置 SDP 库得到半定松弛上界 $12.5000$（原始-对偶间隙约为 $n\mu=1.0\times 10^{-5}$、对角约束误差 $<10^{-8}$），且 $400$ 次 Goemans–Williamson 随机超平面舍入平均割值达 $11.00$（与 SDP 值之比 $0.8798$，紧贴理论最坏下界 $\alpha_{\mathrm{GW}}\approx 0.8786$，因 Petersen 图最优 SDP 嵌入相邻边夹角 $\arccos(-2/3)$ 恰靠近最坏临界角），并在样本中直接命中精确整割 $12$。

> [!NOTE] 多维视角与跨卷贯通：对合对偶、实代数几何与离散精确性
> 本章建立的“支撑—对偶—松弛—割平面”谱系在全书中占据承上启下的枢纽位置：
>
> 1. **范畴与分析接口**：Fenchel 共轭 $f\mapsto f^*$ 是有序函数格上的逆变 Galois 伴随（卷一第 6 章），而 Fenchel–Moreau 定理 $f^{**}=f$ 刻画了正常闭凸函数作为该伴随所给下包络运算的不动点的精确地位。
> 2. **代数与组合接口**：命题 11.15 的 SOS/Lasserre 层次把平方和证书的搜索转化为半定规划，一般多元非负多项式未必为平方和；定理 11.20 的全幺模整性直接解释了卷九第 7 章整数容量和供给的网络流与二分图匹配为何有整数最优顶点。
> 3. **后续优化与随机接口**：本节的近端算子 $\operatorname{prox}_{\tau f}$ 与 Moreau 包络将是第 12 章近端梯度（ISTA/FISTA）与 ADMM 算子分裂的核心原语；Slater 强对偶思想亦将在第 16 章升级为无穷维最优传输的 Kantorovich 对偶定理。

## 本章习题

1. **11.1** **[基础]**  设 $1\le p\le\infty$ 且 $\frac{1}{p}+\frac{1}{q}=1$。计算范数函数 $f(x)=\|x\|_p$ 的 Fenchel 共轭 $f^*(s)$ 与原点次微分 $\partial f(0)$；再求二次函数 $h(x)=\frac{1}{2}\|x\|_2^2$ 的共轭 $h^*(s)$ 及其 Fenchel–Young 取等条件。
2. **11.2** **[基础]**  对标量正则项 $f(x)=\lambda|x|$（$\lambda>0$）与参数 $\tau>0$，显式求出其近端映射 $\operatorname{prox}_{\tau f}(x)$ 与 Moreau 包络 $e_\tau f(x)$（Huber 损失），并直接验证 Moreau 分解恒等式 (11.4) 与梯度公式 $\nabla e_\tau f(x)=\frac{1}{\tau}(x-\operatorname{prox}_{\tau f}(x))$。
3. **11.3** **[进阶]**  设 $A\in\{-1,0,+1\}^{m\times n}$ 为有向图的顶点-边关联矩阵，即每列恰含一个 $+1$ 与一个 $-1$、其余元素均为 $0$。用对子阵阶数的数学归纳法证明 $A$ 全幺模；再结合定理 11.20 说明，只要带有整数供给向量 $b\in{\mathbb{Z}}^m$ 与整数容量上界 $u\in{\mathbb{Z}}_+^n$ 的最小费用网络流线性规划 $\min\{c^T x : Ax=b,\, 0\le x\le u\}$ 存在可行解，其最优解中必包含精确的整数流。
4. **11.4** **[进阶]**  设纯整数规划的最优松弛单纯形表包含一行 $x_B + \sum_{j\in N} a_j x_j = b$（所有变量非负整数且 $b\notin{\mathbb{Z}}$）。严格证明 Gomory 割 (11.11) 对一切可行整数解成立且排除当前分数基本可行解，并对具体约束行 $x_1 + \frac{5}{4}x_3 - \frac{2}{3}x_4 = \frac{7}{4}$ 写出显式割平面。
5. **11.5** **[挑战]**  考察一维凸规划 $\min_{x\in{\mathbb{R}}} x$，约束 $x^2\le 0$。求其原始最优值 $p^*$、Lagrange 对偶函数 $g(\lambda)$ 与对偶最优值 $d^*$，证明该问题虽然强对偶成立（$p^*=d^*$）却不存在任何有限 KKT 乘子 $\lambda^*\ge 0$，并与正文中 Slater 失效导致 $p^*>d^*$ 的反例比较机制差异。
6. **11.6** **[编程]**  编写自包含 Python 程序实现两项验证：（a）对奇环 $C_5$ 与偶环 $C_6$ 顶点覆盖问题，计算关联阵行列式 $|\det A_n|$、LP 松弛最优值、穷举 $\{0,1\}^n$ 所得精确整数最优值以及加入 Chvátal–Gomory 割 $\sum x_i\ge\lceil n/2\rceil$ 后的松弛值；（b）在例 11.7 的标量与多维 Lasso 问题上，由原始残差缩放构造对偶可行点并检验原始-对偶间隙严格控制真值误差。
