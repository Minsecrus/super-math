# 第 20 章 格几何算法、后量子密码与全同态加密

> [!TIP] 倾斜长基、最短向量与带噪线性方程：后量子计算的几何长城
> 第 17 与第 19 章建立的 RSA 与离散对数密码依赖整数分解和循环群阶的代数困难性，在量子 Fourier 变换（第 16 章 Shor 算法）面前均失去防线。高维欧氏空间中的离散点阵——格——以全新的几何困难性重建了后量子密码与全同态计算：
>
> 1. **同一格点的好基与坏基**：同一个离散格既可由近乎正交的短向量生成，也可由夹角极小的超长向量生成；两个几乎平行的长向量之差可能异常短小。Minkowski 凸体定理从体积直接给出最短非零向量的存在上界，而 LLL 算法通过不断消去投影并交换失衡邻基，在多项式时间内找到近似因子为 $2^{(n-1)/2}$ 的短基。
> 2. **微小噪声引发的计算相变**：无噪声的模 $q$ 线性方程组 $\langle a_i, s\rangle \equiv b_i\pmod q$ 只需高斯消元即可在多项式时间内瞬间解出秘密 $s$；但只要在每个方程右侧叠加微小的独立随机误差 $e_i$，问题便骤然跃迁为带误差学习（LWE），其平均情形困难性可归约至高维格上的最坏情形最短向量近似问题，目前尚无已知高效量子算法攻破。
> 3. **在噪声预算内直接对密文计算**：把明文比特编码在模 $q$ 圆周的对径中心 $0$ 与 $\lfloor q/2\rfloor$，只要噪声范数不越过 $q/4$ 分界线，解密就能无损舍入。利用小工具矩阵 $G$ 构造的 GSW 矩阵密文更实现了不对称的同态乘法噪声增长，使同态求值深度突破指数瓶颈，最终借自举技术刷新噪声，成就任意深度的全同态加密（FHE）。
>
> 本章系统建立格几何、LLL 约简、LWE 与 GSW 全同态加密的完整证明体系，并在 Python (NumPy) 中实测 LLL 背包破译与 LWE/GSW 同态噪声演化。

## 20.1 欧氏格、基本体积、Minkowski 凸体定理与 Gram–Schmidt 正交化

> [!NOTE] 定义 20.1（欧氏格、基本平行体与最短向量问题）
> 设 $b_1,\dots,b_n\in{\mathbb{R}}^n$ 线性无关，记列矩阵 $B=[b_1,\dots,b_n]\in\mathrm{GL}_n({\mathbb{R}})$。由 $B$ 生成的 $n$ 维**满秩格**（full-rank lattice）定义为整系数线性组合集合
>
> $$
> \Lambda = \mathcal{L}(B) := B{\mathbb{Z}}^n = \Bigl\{\sum_{i=1}^n z_i b_i : z_i\in{\mathbb{Z}}\Bigr\},
> $$
>
> 其元素称为**格向量**。两矩阵 $B, B'\in\mathrm{GL}_n({\mathbb{R}})$ 生成同一格当且仅当存在**幺模矩阵** $U\in\mathrm{GL}_n({\mathbb{Z}})$（即整矩阵且 $\det U = \pm 1$）使 $B'=BU$。定义基 $B$ 对应的半开**基本平行体**为 $\mathcal{P}(B) := B[0,1)^n = \bigl\{\sum_{i=1}^n \alpha_i b_i : \alpha_i\in[0,1)\bigr\}$，其欧氏体积 $\det(\Lambda) := \operatorname{Vol}(\mathcal{P}(B)) = |\det B|$ 不依赖基的选取，称为格的**行列式**或**基本体积**（covolume）。
>
> 对 $1\le i\le n$，定义格的第 $i$ 个**逐次极小值**（successive minimum）$\lambda_i(\Lambda)$ 为使闭球 $\overline{B}_2(0, r)$ 至少包含 $i$ 个线性无关格向量的最小半径 $r>0$；特别地，$\lambda_1(\Lambda) = \min_{v\in\Lambda\setminus\{0\}} \|v\|_2$ 为非零最短格向量的欧氏长度。给定基 $B$ 求达到 $\|v\|_2 = \lambda_1(\Lambda)$（或至多 $\gamma\lambda_1(\Lambda)$）的非零格向量称为**最短向量问题**（$\mathrm{SVP}$ / $\mathrm{SVP}_\gamma$）；另给定目标 $y\in{\mathbb{R}}^n$ 求距 $y$ 最近的格向量称为最近向量问题（$\mathrm{CVP}$）。

一个满秩格到底必然包含多短的非零向量？体积鸽笼原理给出了无条件几何上界。

> [!IMPORTANT] 定理 20.2（Minkowski 凸体定理）
> 设 $\Lambda\subset{\mathbb{R}}^n$ 为满秩格，$K\subset{\mathbb{R}}^n$ 为关于原点中心对称（$x\in K\implies -x\in K$）的有界凸可测体。若 $\operatorname{Vol}(K) > 2^n \det(\Lambda)$，则 $K$ 中必包含至少一个非零格向量 $v\in\Lambda\setminus\{0\}$。（若 $K$ 紧致，条件可放宽至 $\operatorname{Vol}(K)\ge 2^n\det(\Lambda)$。）

**证明.** 考虑半尺度凸体 $S := \frac{1}{2} K = \{x/2 : x\in K\}$，其体积为 $\operatorname{Vol}(S) = 2^{-n}\operatorname{Vol}(K) > \det(\Lambda)$。固定 $\Lambda$ 的任一基 $B$，则所有格平移基本平行体 $\{\mathcal{P}(B)+w\}_{w\in\Lambda}$ 构成 ${\mathbb{R}}^n$ 的两两不相交剖分。由此把 $S$ 切分为不相交片块 $S_w := S\cap (\mathcal{P}(B)+w)$，并将每块平移回原点基本域记为 $T_w := S_w - w \subseteq \mathcal{P}(B)$。由体积的平移不变性与可数可加性，

$$
\sum_{w\in\Lambda} \operatorname{Vol}(T_w) = \sum_{w\in\Lambda} \operatorname{Vol}(S_w) = \operatorname{Vol}(S) > \det(\Lambda) = \operatorname{Vol}(\mathcal{P}(B)).
$$

如果所有 $T_w$ 在 $\mathcal{P}(B)$ 中两两不相交，其总体积必不超过 $\operatorname{Vol}(\mathcal{P}(B))$，矛盾！因此必存在两个不同格点 $w_1\neq w_2\in\Lambda$ 使 $T_{w_1}\cap T_{w_2}\neq\emptyset$。取公共点 $p\in T_{w_1}\cap T_{w_2}$，则 $x_1 := p+w_1\in S$ 且 $x_2 := p+w_2\in S$，二者满足 $x_1 - x_2 = w_1 - w_2 \in \Lambda\setminus\{0\}$。由 $x_1, x_2\in \frac{1}{2}K$ 知 $2x_1, 2x_2\in K$；由中心对称性 $-2x_2\in K$；最后由凸性，其中点

$$
v := x_1 - x_2 = \frac{1}{2}(2x_1) + \frac{1}{2}(-2x_2) \in K \cap (\Lambda\setminus\{0\}),
$$

证毕。 $\blacksquare$

> [!IMPORTANT] 推论 20.3（Minkowski 第一定理）
> 对任意 $n$ 维满秩格 $\Lambda\subset{\mathbb{R}}^n$，最短非零格向量长度满足
>
> $$
>
>   \lambda_1(\Lambda) \le \sqrt{n}\,\det(\Lambda)^{1/n}.
> $$

**证明.** 对任意 $\varepsilon>0$，取原点对称闭超立方体 $K_\varepsilon := [-r, r]^n$，其中 $r := \det(\Lambda)^{1/n} + \varepsilon$。显然 $\operatorname{Vol}(K_\varepsilon) = (2r)^n > 2^n\det(\Lambda)$。由定理 20.2，$K_\varepsilon$ 含非零格向量 $v\in\Lambda\setminus\{0\}$，其满足 $\|v\|_\infty \le r$，从而欧氏范数 $\|v\|_2 \le \sqrt{n}\|v\|_\infty \le \sqrt{n}\bigl(\det(\Lambda)^{1/n}+\varepsilon\bigr)$。因格离散且闭球内仅有有限个格点，令 $\varepsilon\to 0^+$ 即得 (推论 20.3)。（若改取欧氏闭球 $B_2(0, R)$，由球体积公式 $\operatorname{Vol}(B_2(0,R))=\frac{\pi^{n/2}}{\Gamma(n/2+1)}R^n$ 还可将常数收紧至 $\sqrt{\frac{2n}{\pi e}}(1+o(1))\det(\Lambda)^{1/n}$。） $\blacksquare$

在算法层面，刻画一组基 $B=[b_1,\dots,b_n]$ 的“倾斜程度”与格最短向量下界的核心工具是 Gram–Schmidt 正交化。

> [!IMPORTANT] 命题 20.4（Gram–Schmidt 正交残量与最短向量下界）
> 设 $B=[b_1,\dots,b_n]$ 为格 $\Lambda$ 的基。递归定义**Gram–Schmidt 正交残量** $b_1^*,\dots,b_n^*$ 与投影系数 $\mu_{i,j}$：
>
> $$
> b_1^* := b_1,
>   \qquad
>   \mu_{i,j} := \frac{\langle b_i, b_j^*\rangle}{\|b_j^*\|_2^2}\ \ (j<i),
>   \qquad
>   b_i^* := b_i - \sum_{j=1}^{i-1} \mu_{i,j} b_j^*.
> $$
>
> 则：(1) $\det(\Lambda) = \prod_{i=1}^n \|b_i^*\|_2$；(2) 对任意非零格向量 $v\in\Lambda\setminus\{0\}$，必有
>
> $$
>
>   \lambda_1(\Lambda) \ge \min_{1\le i\le n} \|b_i^*\|_2.
> $$

**证明.** (1) 将定义写作矩阵分解 $B = B^* M^\top$，其中 $B^*=[b_1^*,\dots,b_n^*]$ 各列两两正交，$M$ 为对角线全 $1$ 的下三角矩阵（$\det M = 1$）。于是 $\det(\Lambda)^2 = \det(B^\top B) = \det\bigl((B^*)^\top B^*\bigr) = \prod_{i=1}^n \|b_i^*\|_2^2$。

(2) 任取非零格向量 $v = \sum_{i=1}^n z_i b_i$（$z_i\in{\mathbb{Z}}$ 不全为零），设 $k := \max\{i : z_i\neq 0\}$ 为最后一个非零系数下标，故 $|z_k|\ge 1$。考虑 $v$ 在单位向量 $b_k^*/\|b_k^*\|_2$ 方向上的正交投影：由于 $b_k^*$ 正交于前 $k-1$ 个向量张成的空间 $\operatorname{span}(b_1,\dots,b_{k-1})$，且 $\langle b_k, b_k^*\rangle = \|b_k^*\|_2^2$，由 Cauchy–Schwarz 不等式得

$$
\|v\|_2 \ge \frac{|\langle v, b_k^*\rangle|}{\|b_k^*\|_2}
  = \frac{|z_k|\,\|b_k^*\|_2^2}{\|b_k^*\|_2}
  = |z_k|\,\|b_k^*\|_2 \ge \|b_k^*\|_2 \ge \min_{1\le i\le n}\|b_i^*\|_2,
$$

对所有 $v\in\Lambda\setminus\{0\}$ 取最小即证 (命题 20.4)。 $\blacksquare$

#### 例 20.5（Babai 最近平面法与基顺序的几何敏感性）

给定基 $B=[b_1,\dots,b_n]$ 与目标点 $y\in{\mathbb{R}}^n$，**Babai 最近平面法**从 $i=n$ 逆序降至 $1$，令 $c_i := \bigl\lfloor\langle y, b_i^*\rangle / \|b_i^*\|_2^2\bigr\rceil$ 并更新 $y \gets y - c_i b_i$，输出格点 $\sum c_i b_i$（残差满足落在正交砖块 $\sum [-\frac12,\frac12] b_i^*$ 内，误差至多 $\frac12\sqrt{\sum \|b_i^*\|_2^2}$）。考察平面基 $b_1=(2,0), b_2=(1,2)$ 与目标 $y=(0.9, 0.9)$：正交残量 $b_1^*=(2,0), b_2^*=(0,2)$，沿 $b_2^*$ 投影 $0.9/2=0.45\mapsto 0$，沿 $b_1^*$ 投影 $0.45\mapsto 0$，返回原点 $(0,0)$（距离平方 $1.62$）。但格点 $b_2=(1,2)$ 到 $y$ 的距离平方仅为 $0.1^2+1.1^2=1.22 < 1.62$！事实上对整段目标 $(t,t)$（$5/6 < t < 1$），该基序下的最近平面法均会漏掉真正最近点 $(1,2)$；而一旦交换基顺序为 $(b_2, b_1)$，正交残量变为 $(1,2)$ 与 $(8/5,-4/5)$，两步舍入分别得 $0.225\mapsto 0$ 与 $0.54\mapsto 1$，立刻命中精确最近点 $(1,2)$。这说明高效格算法离不开先将基约简至正交残量均衡的良好状态。

## 20.2 LLL 格基约简、近似因子与多项式终止性

从命题 20.4 立即可见：若能让所有正交残量 $\|b_i^*\|_2$ 不随下标剧烈萎缩，首个基向量 $b_1=b_1^*$ 就会自动逼近下界 $\min_i\|b_i^*\|_2\le \lambda_1(\Lambda)$。这正是 Lenstra–Lenstra–Lov\'asz（LLL）约简的核心设计。

> [!NOTE] 定义 20.6（$\delta$-LLL 约简基与 Lov\'asz 条件）
> 固定松弛参数 $\delta\in(1/4, 1)$（经典取 $\delta=3/4$）。称满秩格 $\Lambda$ 的有序基 $B=[b_1,\dots,b_n]$ 为**$\delta$-LLL 约简基**，若其 Gram–Schmidt 分解满足以下两条性质：
>
> 1. **尺寸约简（Size-reduced）**：对一切 $1\le j < i\le n$，均有 $|\mu_{i,j}| \le \frac{1}{2}$。
> 2. **Lov\'asz 条件**：对一切 $2\le i\le n$，在 $\operatorname{span}(b_1,\dots,b_{i-2})^\perp$ 中的二维投影满足
>
> $$
>
>     \delta \|b_{i-1}^*\|_2^2 \le \|\mu_{i,i-1} b_{i-1}^* + b_i^*\|_2^2
>     = \mu_{i,i-1}^2 \|b_{i-1}^*\|_2^2 + \|b_i^*\|_2^2.
> $$

> [!IMPORTANT] 定理 20.7（LLL 约简基的 $2^{(n-1)/2}$ 近似界与 Hermite 因子）
> 设 $B=[b_1,\dots,b_n]$ 为格 $\Lambda$ 的 $\delta$-LLL 约简基，记 $\alpha := (\delta - 1/4)^{-1} > 1$（当 $\delta=3/4$ 时 $\alpha=2$）。则：
>
> 1. 对所有 $2\le i\le n$ 成立 $\|b_i^*\|_2^2 \ge \alpha^{-1}\|b_{i-1}^*\|_2^2$；
> 2. 首向量满足 $\mathrm{SVP}$ 近似界 $\|b_1\|_2 \le \alpha^{(n-1)/2}\lambda_1(\Lambda)$（$\delta=3/4$ 时为 $2^{(n-1)/2}\lambda_1(\Lambda)$）；
> 3. 首向量同时满足 Hermite 体积界 $\|b_1\|_2 \le \alpha^{(n-1)/4}\det(\Lambda)^{1/n}$（$\delta=3/4$ 时为 $2^{(n-1)/4}\det(\Lambda)^{1/n}$）。

**证明.** (1) 结合尺寸约简条件 $|\mu_{i,i-1}|\le 1/2$ 与 Lov\'asz 条件 (定义 20.6)，直接移项得

$$
\|b_i^*\|_2^2 \ge (\delta - \mu_{i,i-1}^2)\|b_{i-1}^*\|_2^2
  \ge \Bigl(\delta - \frac{1}{4}\Bigr)\|b_{i-1}^*\|_2^2
  = \alpha^{-1}\|b_{i-1}^*\|_2^2.
$$

(2) 反复迭代 (1) 并利用 $b_1^*=b_1$，对每个 $i\in\{1,\dots,n\}$ 均有 $\|b_i^*\|_2 \ge \alpha^{-(i-1)/2}\|b_1\|_2 \ge \alpha^{-(n-1)/2}\|b_1\|_2$。对 $i$ 取最小值并代入命题 20.4 的下界 (命题 20.4)，立即得到

$$
\|b_1\|_2 \le \alpha^{(n-1)/2}\min_{1\le i\le n}\|b_i^*\|_2 \le \alpha^{(n-1)/2}\lambda_1(\Lambda).
$$

(3) 将 $\|b_i^*\|_2 \ge \alpha^{-(i-1)/2}\|b_1\|_2$ 对 $i=1,\dots,n$ 连乘，由命题 20.4(1) 得

$$
\det(\Lambda) = \prod_{i=1}^n \|b_i^*\|_2
  \ge \|b_1\|_2^n \prod_{i=1}^n \alpha^{-(i-1)/2}
  = \|b_1\|_2^n\, \alpha^{-n(n-1)/4}.
$$

两边开 $n$ 次方即得 $\|b_1\|_2 \le \alpha^{(n-1)/4}\det(\Lambda)^{1/n}$。（注意 (2) 与 (3) 基准不同：例如对角格 $\mathrm{diag}(1, M)$ 的 $\lambda_1=1$ 恒定，而 $\det^{1/2}=\sqrt{M}$ 可任意大，不能仅凭体积上界替代对 $\lambda_1$ 的控制。） $\blacksquare$

**LLL 算法流程**：输入整基 $B=[b_1,\dots,b_n]\in{\mathbb{Z}}^{n\times n}$，反复执行两步直至停止：(a) **尺寸约简步**：对 $i=2,\dots,n$ 及逆序 $j=i-1,\dots,1$，令 $b_i \gets b_i - \lfloor\mu_{i,j}\rceil b_j$（强制所有 $|\mu_{i,j}|\le 1/2$）；(b) **Lov\'asz 交换步**：若存在下标 $i\in\{2,\dots,n\}$ 违背 (定义 20.6)，即 $\|b_i^* + \mu_{i,i-1} b_{i-1}^*\|_2^2 < \delta\|b_{i-1}^*\|_2^2$，则交换 $b_{i-1}\leftrightarrow b_i$ 并重新更新 Gram–Schmidt 正交化，重复 (a)；否则输出当前基。

> [!IMPORTANT] 定理 20.8（LLL 算法的正确性与势能几何衰减多项式终止性）
> 设输入为满秩整基 $B^{(0)}=[b_1^{(0)},\dots,b_n^{(0)}]\in{\mathbb{Z}}^{n\times n}$，记 $M := \max_{1\le i\le n}\|b_i^{(0)}\|_2$，固定 $\delta\in(1/4, 1)$。则 LLL 算法必在至多
>
> $$
>
>   S \le \frac{n(n+1)}{\log_2(1/\delta)}\log_2 M = O(n^2 \log M)
> $$
>
> 次交换步内终止，输出 $\mathcal{L}(B^{(0)})$ 的一个 $\delta$-LLL 约简基，总位运算时间关于输入位长呈多项式阶。

**证明.** **正确性**：尺寸约简步与邻基交换均等价于右乘幺模矩阵 $U\in\mathrm{GL}_n({\mathbb{Z}})$，故始终保持格 $\Lambda$ 不变。逆序减去 $b_j$（从 $j=i-1$ 降至 $1$）因 $b_j\in\operatorname{span}(b_1,\dots,b_j)$ 不改变任意 $b_k^*$，且修正 $\mu_{i,j}$ 时仅影响更小下标 $j'<j$ 的投影系数，故内循环结束时所有 $|\mu_{i,j}|\le 1/2$；算法停止当且仅当全部 Lov\'asz 条件亦成立，从而输出必为 $\delta$-LLL 约简基。

**势能几何衰减**：对当前基 $B$，记前 $k$ 个基向量生成的子格为 $\Lambda_k := \mathcal{L}(b_1,\dots,b_k)$，其 $k$ 维体积为 $d_k(B) := \det(\Lambda_k) = \prod_{j=1}^k \|b_j^*\|_2$。定义**LLL 势能函数**

$$
D(B) := \prod_{k=1}^{n} d_k(B) = \prod_{i=1}^{n} \|b_i^*\|_2^{n-i+1}.
$$

首先考察尺寸约简步：因所有正交残量 $b_i^*$ 不变，势能 $D(B)$ 严格不变。

其次考察在位置 $(i-1, i)$ 执行的一次 Lov\'asz 交换 $B\mapsto B'$：

- 对任意 $k\neq i-1$，前 $k$ 个向量集合 $\{b_1,\dots,b_k\}$ 完全相同（当 $k < i-1$ 时未触及，当 $k\ge i$ 时仅重排了其中两个元素），故子格 $\Lambda_k$ 与体积 $d_k(B)$ 均严格不变。
- 仅 $k = i-1$ 处，新子格 $\Lambda'_{i-1} = \mathcal{L}(b_1,\dots,b_{i-2}, b_i)$ 改变了最后一根向量。注意到 $b_i$ 相对于 $\operatorname{span}(b_1,\dots,b_{i-2})$ 的正交分量恰为 $b_i^* + \mu_{i,i-1} b_{i-1}^*$，因此

$$
\frac{D(B')}{D(B)} = \frac{d_{i-1}(B')}{d_{i-1}(B)}
    = \frac{\bigl(\prod_{j=1}^{i-2}\|b_j^*\|_2\bigr)\|\mu_{i,i-1}b_{i-1}^* + b_i^*\|_2}{\prod_{j=1}^{i-1}\|b_j^*\|_2}
    = \frac{\|\mu_{i,i-1}b_{i-1}^* + b_i^*\|_2}{\|b_{i-1}^*\|_2}
    < \sqrt{\delta}.
$$

即每执行一次交换，势能 $D(B)$ 至少乘以严格小于 $1$ 的常数 $\sqrt{\delta}$！

最后上下定界：由于每步基 $B$ 均为满秩整矩阵，每个前缀 Gram 矩阵 $G_k := B_k^\top B_k$ 均为正定整矩阵，其行列式 $d_k(B)^2 = \det(G_k)$ 为正整数，故 $d_k(B)\ge 1$，从而始终有 $D(B)\ge 1$。而初始势能满足

$$
D(B^{(0)}) = \prod_{i=1}^n \|b_i^{(0)*}\|_2^{n-i+1}
  \le \prod_{i=1}^n \|b_i^{(0)}\|_2^{n-i+1}
  \le M^{n(n+1)/2}.
$$

设共发生 $S$ 次交换，则 $1 \le D(B^{(S)}) < (\sqrt{\delta})^S D(B^{(0)}) \le \delta^{S/2} M^{n(n+1)/2}$，两边取对数立得 (定理 20.8)。配合整系数 Gram 行列式分数表示（防有理数位长膨胀），每步算术位长亦受输入多项式控制，故 LLL 为严格多项式时间算法。 $\blacksquare$

#### 例 20.9（LLL 击破低密度子集和（背包）密码）

给定公开正整数权重 $a_1,\dots,a_n$ 与目标和 $S = \sum_{i=1}^n a_i x_i$（$x_i\in\{0,1\}$ 为待求秘密比特）。若密度 $d := n/\log_2(\max_i a_i)$ 较低（如 Merkle–Hellman 背包密码），可构造 $(n+1)$ 维整格基矩阵

$$
B = \begin{pmatrix}
    2 I_n & -\mathbf{1}_n \\
    K a^\top & -K S
  \end{pmatrix} \in {\mathbb{Z}}^{(n+1)\times (n+1)},
$$

其中 $K$ 为大罚权重（如 $K > \sqrt{n}$）。令整数系数向量 $z := (x_1,\dots,x_n, 1)^\top$，则目标格向量为 $v := Bz = (2x_1-1,\dots,2x_n-1, 0)^\top$，其欧氏长度仅为 $\|v\|_2 = \sqrt{n}$，在末维为零的短向量中极为突出！当密度足够低（例如 $d < 0.94$）时，$v$ 以极高概率成为格的最短向量之一，运行 LLL 约简后只需扫描约简基中末位为 $0$ 且前 $n$ 位全为 $\pm 1$ 的短列，即可直接读出全部秘密比特 $x_i = (v_i+1)/2$（见第 20.4 节实测）。

## 20.3 LWE、对偶格平滑参数、归约骨架与全同态加密

虽然 LLL 能以 $2^{(n-1)/2}$ 近似因子破解低维或极端结构化格，但在数百维一般格上寻找多项式近似因子 $\gamma=\operatorname{poly}(n)$ 的短向量仍被广泛认为对经典与量子计算机均是指数困难。连接最坏格难题与现代后量子密码的桥梁是对偶格高斯平滑理论与带误差学习问题。

> [!NOTE] 定义 20.10（对偶格与高斯平滑参数）
> 对满秩格 $\Lambda = \mathcal{L}(B)\subset{\mathbb{R}}^n$，定义其**对偶格**（dual lattice）为
>
> $$
> \Lambda^* := \bigl\{y\in{\mathbb{R}}^n : \langle y, x\rangle\in{\mathbb{Z}},\ \forall x\in\Lambda\bigr\} = \mathcal{L}(B^{-\top}),
> $$
>
> 满足 $(\Lambda^*)^*=\Lambda$ 与 $\det(\Lambda^*)=\det(\Lambda)^{-1}$。对尺度 $s>0$，定义高斯函数 $\rho_s(x):=\exp(-\pi\|x\|_2^2/s^2)$ 及可数集合之和 $\rho_s(A):=\sum_{x\in A}\rho_s(x)$。给定容差 $\varepsilon>0$，定义格 $\Lambda$ 的**高斯平滑参数**为
>
> $$
> \eta_\varepsilon(\Lambda) := \min\bigl\{s > 0 : \rho_{1/s}(\Lambda^*\setminus\{0\}) \le \varepsilon\bigr\}.
> $$

平滑参数的深刻几何意义源自 Poisson 求和公式。下面的命题说明：一旦高斯宽度跨越 $\eta_\varepsilon(\Lambda)$，离散格上任意陪集的高斯总质量便几乎与位移 $c$ 无关。

> [!IMPORTANT] 命题 20.11（平滑参数下的陪集高斯平坦性）
> 设 $\Lambda\subset{\mathbb{R}}^n$ 为满秩格，$\varepsilon\in(0,1)$，$s\ge \eta_\varepsilon(\Lambda)$。则对任意平移中心 $c\in{\mathbb{R}}^n$，陪集高斯质量 $\rho_s(c+\Lambda):=\sum_{x\in c+\Lambda}\rho_s(x)$ 满足
>
> $$
>
>   \frac{s^n}{\det(\Lambda)}(1-\varepsilon)
>   \le \rho_s(c+\Lambda)
>   \le \frac{s^n}{\det(\Lambda)}(1+\varepsilon).
> $$
>
> 因而从连续高斯 $D_s$ 采样并模 $\Lambda$ 归约到基本域 $\mathcal{P}(B)$ 时，所得分布与 $\mathcal{P}(B)$ 上均匀分布的统计距离至多为 $\varepsilon/2$。

**证明.** 对平移高斯函数 $f(x):=\rho_s(x+c)=\exp(-\pi\|x+c\|_2^2/s^2)$，其 Fourier 变换为 $\widehat{f}(y)=s^n e^{2\pi i\langle c, y\rangle}\rho_{1/s}(y)$。在满秩格 $\Lambda$ 与对偶格 $\Lambda^*$ 上应用 Poisson 求和公式 $\sum_{x\in\Lambda} f(x) = \det(\Lambda)^{-1}\sum_{y\in\Lambda^*}\widehat{f}(y)$，将 $y=0$ 项（贡献 $1$）分离出来得

$$
\rho_s(c+\Lambda)
  = \frac{s^n}{\det(\Lambda)}\Bigl(1 + \sum_{y\in\Lambda^*\setminus\{0\}} e^{2\pi i\langle c, y\rangle}\rho_{1/s}(y)\Bigr).
$$

由三角不等式与 $s\ge\eta_\varepsilon(\Lambda)$ 的定义，余项绝对值至多为 $\sum_{y\in\Lambda^*\setminus\{0\}}\rho_{1/s}(y)=\rho_{1/s}(\Lambda^*\setminus\{0\})\le \varepsilon$，立得 (命题 20.11)。进一步，模 $\Lambda$ 归约后的概率密度恰为 $p(c)=\rho_s(c+\Lambda)/s^n$，它与均匀密度 $\det(\Lambda)^{-1}$ 的逐点相对偏差不超过 $\varepsilon$，积分即得总变差（统计距离）$\frac12\int_{\mathcal{P}(B)}|p(c)-\det(\Lambda)^{-1}|\,\mathrm{d} c\le \varepsilon/2$。经典几何界同时给出 $\eta_{2^{-n}}(\Lambda)\le \sqrt{n}/\lambda_1(\Lambda^*)$。 $\blacksquare$

> [!NOTE] 定义 20.12（带误差学习（LWE）与 Ring-LWE 问题）
> 固定维度 $n$、模数 $q\ge 2$ 及 ${\mathbb{Z}}$ 上的小误差分布 $\chi$（如离散高斯分布 $D_{{\mathbb{Z}},\alpha q}$）。固定秘密 $s\in{\mathbb{Z}}_q^n$，定义 **LWE 分布** $A_{s,\chi}$：均匀随机抽 $a\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$，独立抽 $e\leftarrow\chi$，输出样本 $(a,\, b := \langle a, s\rangle + e\bmod q)\in{\mathbb{Z}}_q^n\times{\mathbb{Z}}_q$。
>
> 1. **搜索 LWE（Search-LWE）**：给定多项式个来自 $A_{s,\chi}$ 的独立样本，求秘密 $s$。
> 2. **判别 LWE（Decision-LWE）**：这是一个**判别问题**——区分给定的样本流来自 $A_{s,\chi}$（$s\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$）还是来自 ${\mathbb{Z}}_q^n\times{\mathbb{Z}}_q$ 上的真正均匀分布。
> 3. **环 LWE（Ring-LWE）**：在分圆商环 $R_q := {\mathbb{Z}}_q[X]/(X^n+1)$（$n=2^k$）上取 $s\in R_q$，样本为 $(a, a\cdot s + e)\in R_q\times R_q$。借第 17 章负包裹 NTT，单次环乘仅需 $O(n\log n)$ 运算并将公钥尺寸缩小 $n$ 倍，但其等价线性矩阵具有反循环相关性，安全性依托理想格上的结构化难题。

LWE 之所以成为后量子密码标准（如 ML-KEM 与 ML-DSA）的基石，源于其罕见的**最坏情形到平均情形归约**：当高斯误差率 $\alpha q \ge 2\sqrt{n}$ 时，存在从高维格最坏情形问题 $\mathrm{GapSVP}_{\tilde{O}(n/\alpha)}$ 与 $\mathrm{SIVP}_{\tilde{O}(n/\alpha)}$ 到平均情形 $\mathrm{LWE}_{n,q,\chi}$ 的**Regev 量子归约**（通过维护对偶格 $\Lambda$ 上不断缩小的离散高斯样本，每轮把 LWE 求解器转化为对偶格 $\Lambda^*$ 的有界距离译码器，再用量子 Fourier 变换将叠加态样本尺度从 $r$ 压至 $r/2$，借平滑参数保证分布近乎理想）；当模数 $q$ 取较大值时，还存在纯经典的归约消除量子步骤。

基于判别 LWE，构造 IND-CPA 安全公钥加密极其简洁，且解密正确性与语义安全均可完全严格证明。

> [!IMPORTANT] 定理 20.13（Regev LWE 公钥加密的噪声界与 IND-CPA 归约）
> 选定参数 $(n, q, m, \chi)$，满足 $m \ge (n+1)\log_2 q + 2\lambda$。体制如下：
>
> - **密钥生成**：抽取秘密 $s\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$，采样 $m$ 个 LWE 样本拼成公钥矩阵 $A := \binom{\bar{A}}{b^\top}\in{\mathbb{Z}}_q^{(n+1)\times m}$，其中 $b^\top = s^\top\bar{A} + e^\top\pmod q$（记 $t := (-s^\top, 1)^\top\in{\mathbb{Z}}_q^{n+1}$，则 $t^\top A = e^\top\pmod q$）。
> - **加密比特 $\mu\in\{0,1\}$**：均匀抽取二元向量 $x\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^m$，输出密文 $c := A x + \bigl(0,\dots,0,\mu\lfloor q/2\rfloor\bigr)^\top\in{\mathbb{Z}}_q^{n+1}$。
> - **解密**：计算 $v := t^\top c \bmod q$；若 $v$ 到 $0$ 的模 $q$ 圆周距离 $\|v\|_q := \min_{k\in{\mathbb{Z}}}|v-kq| < q/4$ 则输出 $0$，否则输出 $1$。
>
> 则：(1) 只要累积噪声满足 $|\langle e, x\rangle| < \lfloor q/2\rfloor / 2$（偶 $q$ 即 $|\langle e, x\rangle| < q/4$），解密 $100\%$ 正确；(2) 若判别 $\mathrm{LWE}_{n,q,\chi,m}$ 困难，则该方案满足 IND-CPA 安全性。

**证明.** (1) **正确性与噪声界**：直接展开解密内积：

$$
t^\top c \equiv t^\top A x + \mu\lfloor q/2\rfloor
  \equiv \langle e, x\rangle + \mu\lfloor q/2\rfloor \pmod q.
$$

当 $\mu=0$ 时，因 $|\langle e, x\rangle|<q/4$，圆周距离 $\|v\|_q = |\langle e, x\rangle| < q/4$，正确输出 $0$；当 $\mu=1$ 时，由圆周三角不等式 $\|v\|_q \ge \|\lfloor q/2\rfloor\|_q - |\langle e,x\rangle| > \lfloor q/2\rfloor - q/4 \ge q/4$，正确输出 $1$。

(2) **IND-CPA 两步混合归约**：只需证明 $(A, \mathrm{Enc}_A(0))$ 与 $(A, \mathrm{Enc}_A(1))$ 计算不可区分（公钥方案中敌手可自行生成加密，语义安全等价于 IND-CPA）。

- **混合 $H_0 \to H_1$（替换公钥为均匀随机矩阵）**：将真实 LWE 公钥 $A=\binom{\bar{A}}{s^\top\bar{A}+e^\top}$ 替换为均匀随机矩阵 $A^*\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^{(n+1)\times m}$。任何以不可忽略优势区分 $H_0$ 与 $H_1$ 的敌手直接构成判别 $\mathrm{LWE}_{n,q,\chi,m}$ 的区分器。
- **混合 $H_1$ 的统计隐藏（剩余哈希引理）**：在 $H_1$ 中，$A^*$ 均匀随机于 ${\mathbb{Z}}_q^{(n+1)\times m}$，而 $x\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^m$ 具有 $m$ 比特最小熵。映射族 $\{x\mapsto A^* x\bmod q\}$ 是 ${\mathbb{Z}}_q^{n+1}$ 上的通用哈希族；因 $2^m \ge q^{n+1}\cdot 2^{2\lambda}$，由剩余哈希引理（Leftover Hash Lemma），联合分布 $(A^*, A^* x\bmod q)$ 与 ${\mathbb{Z}}_q^{(n+1)\times m}\times{\mathbb{Z}}_q^{n+1}$ 上的真均匀分布 $(A^*, u)$ 的统计距离至多 $\frac{1}{2}\sqrt{q^{n+1}/2^m} \le 2^{-\lambda-1}$。在真均匀向量 $u$ 上加常数偏置 $(0,\dots,\mu\lfloor q/2\rfloor)^\top$ 分布完全不变，故无论 $\mu=0$ 或 $1$，挑战密文均与均匀分布统计不可区分！

联立两步即证方案 IND-CPA 安全。 $\blacksquare$

观察 Regev 密文：$c_1+c_2$ 的噪声仅线性相加 $e_1+e_2$，天然支持**同态加法**。但在 BGV/BFV 等第二代方案中，直接把密文视作关于 $s$ 的一次多项式相乘，既导致噪声呈乘积爆炸（$d$ 层乘法最坏达 $B^{2^d}$），又把秘密向量维度从 $s$ 膨胀至 $s\otimes s$，必须引入密钥切换（重线性化）与模数切换。第三代 **GSW 全同态加密**借助二进制小工具矩阵，把明文编码为密文矩阵的近似特征值，优雅地同时消除了密钥膨胀与对称噪声爆炸。

> [!IMPORTANT] 定理 20.14（GSW 矩阵同态加密与不对称乘法噪声界）
> 令 $\ell := \lceil\log_2 q\rceil$，$N := (n+1)\ell$。定义**二进制小工具矩阵** $G := I_{n+1}\otimes (1, 2, 4, \dots, 2^{\ell-1})\in{\mathbb{Z}}_q^{(n+1)\times N}$，以及确定性比特分解逆算子 $G^{-1}:{\mathbb{Z}}_q^{(n+1)\times N}\to\{0,1\}^{N\times N}$，其将矩阵每个元素展成 $\ell$ 位二进制列向量，恒满足 $G\cdot G^{-1}(M) \equiv M\pmod q$。设秘密向量 $t=(-s^\top, 1)^\top$ 与公钥矩阵 $\bar{A}\in{\mathbb{Z}}_q^{(n+1)\times m}$ 满足 $t^\top\bar{A} = e_0^\top\pmod q$。加密比特 $\mu\in\{0,1\}$ 时，随机抽 $R\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^{m\times N}$，输出密文矩阵
>
> $$
> C := \mu G + \bar{A} R \pmod q \in {\mathbb{Z}}_q^{(n+1)\times N},
> $$
>
> 其满足近似左特征方程 $t^\top C \equiv \mu\, t^\top G + e_C^\top \pmod q$（其中初始噪声 $e_C^\top := e_0^\top R$）。对两份密文 $C_1, C_2$（对应明文 $\mu_1,\mu_2\in\{0,1\}$ 与噪声 $e_1, e_2$），定义同态加法 $C_+ := C_1+C_2\pmod q$、同态乘法 $C_\times := C_1\cdot G^{-1}(C_2)\pmod q$ 及同态 $\mathrm{NAND}$ 门 $C_{\mathrm{NAND}} := G - C_1\cdot G^{-1}(C_2)\pmod q$。则：
>
> 1. $C_+$ 加密 $\mu_1+\mu_2$，噪声 $e_+ = e_1+e_2$；$C_\times$ 加密 $\mu_1\mu_2$，噪声满足
>
> $$
>
>     e_\times^\top = \mu_1 e_2^\top + e_1^\top G^{-1}(C_2),
>     \qquad
>     \|e_\times\|_\infty \le |\mu_1|\,\|e_2\|_\infty + N\,\|e_1\|_\infty.
> $$
> 2. 沿右结合链 $C^{(d)} := C_{\mathrm{fresh},d}\cdot G^{-1}(C^{(d-1)})$ 连续执行 $d$ 次二元比特乘法，噪声增长仅随深度*线性累加*：$\|e^{(d)}\|_\infty \le (d N + 1) B_{\mathrm{fresh}}$（其中 $B_{\mathrm{fresh}}$ 为新鲜密文噪声上界），彻底摆脱 $B^{2^d}$ 双指数爆炸。

**证明.** (1) 加法显然：$t^\top(C_1+C_2) = (\mu_1+\mu_2)t^\top G + (e_1+e_2)^\top$。对乘法，利用 $G\cdot G^{-1}(C_2)\equiv C_2\pmod q$ 精确展开：

$$
\begin{aligned}
t^\top C_\times
  &\equiv (t^\top C_1)\, G^{-1}(C_2)
   = \bigl(\mu_1 t^\top G + e_1^\top\bigr)\, G^{-1}(C_2) \\
  &\equiv \mu_1 t^\top C_2 + e_1^\top G^{-1}(C_2) \\
  &\equiv \mu_1\bigl(\mu_2 t^\top G + e_2^\top\bigr) + e_1^\top G^{-1}(C_2) \\
  &= \mu_1\mu_2\, t^\top G + \bigl(\mu_1 e_2^\top + e_1^\top G^{-1}(C_2)\bigr) \pmod q.
\end{aligned}
$$

由于 $G^{-1}(C_2)\in\{0,1\}^{N\times N}$ 每个矩阵元皆为 $0$ 或 $1$，其任意一列与 $e_1^\top$ 的内积绝对值至多 $N\|e_1\|_\infty$。结合三角不等式立得 (定理 20.14)。对于 $\mathrm{NAND}$ 门，$t^\top(G-C_\times) \equiv (1-\mu_1\mu_2)t^\top G - e_\times^\top\pmod q$，噪声范数界与 $C_\times$ 完全相同。解密时仅取 $C$ 中对应 $t^\top G$ 末位为 $2^{\ell-1}\approx q/2$ 的那一列 $c^*$（因 $t_{n+1}=1$，$(t^\top G)_{N} = 2^{\ell-1}$），计算 $t^\top c^*\bmod q \equiv \mu\cdot 2^{\ell-1} + (e_C)_N$，只要 $\|e_C\|_\infty < q/4$ 即精确读出 $\mu$。

(2) 在右结合乘法链中，每次放在左操作数位置的均为新鲜密文 $C_{\mathrm{fresh},j}$（$\mu_j\in\{0,1\}$ 且 $\|e_{\mathrm{fresh},j}\|_\infty\le B_{\mathrm{fresh}}$），因此由 (定理 20.14) 得递推

$$
\|e^{(j)}\|_\infty \le |\mu_j|\,\|e^{(j-1)}\|_\infty + N B_{\mathrm{fresh}}
  \le \|e^{(j-1)}\|_\infty + N B_{\mathrm{fresh}},
$$

归纳即得 $\|e^{(d)}\|_\infty \le (d N + 1) B_{\mathrm{fresh}}$。 $\blacksquare$

若待求值电路深度超过预设的分层噪声预算，则需借助 Gentry **自举技术**（bootstrapping）：在公钥中额外附上私钥比特的加密副本（循环安全假设），每当密文噪声逼近 $q/4$ 之前，在密文域内同态执行该方案自身的**解密电路**（例如把浅层解密电路由 Barrington 定理译为多项式长度置换矩阵右结合连乘，利用定理 20.14(2) 仅耗多项式噪声！），即可将老密文刷新为保持同一明文、噪声重回初始小界的新鲜密文，实现无界深度全同态计算。



**表：主流格密码与全同态加密范式对照**



| 方案 | 代数载体 | 乘法噪声增长 | 密钥膨胀 |
| --- | --- | --- | --- |
| Regev LWE | ${\mathbb{Z}}_q^{n+1}$ | 仅支持加法 | 无 |
| BGV / BFV | $R_q={\mathbb{Z}}_q[X]/(X^n+1)$ | 乘积（需模切换） | 需重线性化 |
| GSW FHE | ${\mathbb{Z}}_q^{(n+1)\times N}$ 小工具 | 不对称准线性 | 无（特征值） |

#### 例 20.15（噪声越过 $q/4$ 分界线的解密雪崩反例）

1. **圆周舍入越界**：取 $q=64$，两编码中心为 $0$ 与 $32$，安全界为 $q/4=16$。若连续将 $8$ 份均加密 $0$、单份噪声为 $+2$ 的密文相加，总噪声恰达 $16$，落在 $0$ 与 $32$ 的正中分界线上；再加第 $9$ 份（噪声 $18$）时，到 $32$ 的圆周距离仅为 $14 < 18$，解密器立即把明文 $0$ 误判为 $1$。
2. **二次乘积雪崩**：考虑奇模数 $q=257$ 的奇偶编码模型 $c(s)\equiv m+2e\pmod{257}$（取居中代表元于 $[-128,128]$ 内按奇偶读出 $m$）。两密文 $c_1(s)=5=1+2\cdot 2$ 与 $c_2(s)=-3=1+2(-2)$ 均加密 $1$；相乘得 $-15$（奇数，仍正确给出 $1\cdot 1=1$）；若再平方一次，真实整数为 $(-15)^2=225$，越过半模 $128$ 经模 $257$ 居中折回为 $225-257=-32$——减去奇数 $257$ 瞬间翻转奇偶性，解密出错误的 $0$，此后即使刷新噪声也已无法挽回。

> [!WARNING] 格算法与同态加密的三类典型陷阱
> 1. **混淆实可逆与幺模整可逆**：对基矩阵右乘行列式为 $2$ 的整矩阵（如将某列乘 $2$）虽不改变实张成空间 ${\mathbb{R}}^n$，却使基本体积翻倍并丢失原格一半陪集；一切格基变换必须严格限于 $\mathrm{GL}_n({\mathbb{Z}})$。
> 2. **忽视模 $q$ 圆周拓扑与噪声边界**：在模 $q=64$ 下收到 $61$ 时，普通整数距离 $|61-0|=61$ 极大，但圆周距离 $\|61\|_{64}=3$ 极小，解密必须采用圆周距离；此外，自举刷新只能在当前密文尚未越过 $q/4$ 边界前执行，已经雪崩的密文自举后只会忠实保留翻转后的错误比特。
> 3. **将 Ring-LWE 直接等同于标准 LWE**：尽管 Ring-LWE 可借负包裹 NTT 加速，其展开矩阵的行间存在强代数耦合，不能仅由矩阵展开推出其安全性等价于一般 LWE，须明确建立在理想格困难假设之上。

## 20.4 算法镜像：Python LLL 格约简、背包破译与 LWE/GSW 同态噪声追踪

本节用 Python (NumPy，固定随机种子) 完整实现并验证本章两大核心算法引擎：

1. 实现完整 $\delta=3/4$ LLL 格基约简算法，先在强倾斜 $4$ 维整基上验证行列式绝对值守恒、Lov\'asz 条件与首向量长度剧降；再构造例 20.9 的 $8$ 维低密度子集和背包实例，展示 LLL 直接抽出全部 $8$ 个秘密比特。
2. 实现定理 20.13 的玩具级 Regev LWE 同态加法（显式追踪累加噪声直至越过 $q/4$ 触发解密翻转）与定理 20.14 的 GSW 二进制小工具矩阵同态乘法与 $\mathrm{NAND}$ 门，实时打印右结合深链乘法中噪声无穷范数 $\|e\|_\infty$ 的线性受控增长，并断言每次解密均与明文布尔值完全一致。

### Python LLL 格约简背包破译与 LWE/GSW 同态噪声追踪

```python
import numpy as np

def gram_schmidt(B):
    n = B.shape[1]
    B_star = np.zeros_like(B, dtype=float)
    mu = np.eye(n, dtype=float)
    for i in range(n):
        v = B[:, i].astype(float)
        for j in range(i):
            denom = float(np.dot(B_star[:, j], B_star[:, j]))
            dot = float(np.dot(B[:, i], B_star[:, j]))
            mu[i, j] = dot / denom
            v = v - mu[i, j] * B_star[:, j]
        B_star[:, i] = v
    return B_star, mu

def lll_reduce(B_in, delta=0.75):
    B = B_in.astype(np.int64).copy()
    n = B.shape[1]
    B_star, mu = gram_schmidt(B)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k, j]) > 0.5:
                q = int(np.round(mu[k, j]))
                B[:, k] -= q * B[:, j]
                B_star, mu = gram_schmidt(B)
        lhs = float(np.dot(B_star[:, k], B_star[:, k]))
        rhs = (delta - mu[k, k - 1] ** 2) * float(
            np.dot(B_star[:, k - 1], B_star[:, k - 1]))
        if lhs >= rhs:
            k += 1
        else:
            B[:, [k - 1, k]] = B[:, [k, k - 1]]
            B_star, mu = gram_schmidt(B)
            k = max(k - 1, 1)
    return B

rng = np.random.default_rng(2026)

# 1. LLL on skewed 4D lattice + 8-var knapsack attack
B_skew = np.array([
    [1, 1, 1, 1],
    [0, 1, 3, 7],
    [0, 0, 1, 5],
    [101, 102, 105, 114],
], dtype=np.int64)
B_red = lll_reduce(B_skew)
assert abs(round(np.linalg.det(B_skew))
           ) == abs(round(np.linalg.det(B_red)))
n0 = np.linalg.norm(B_skew[:, 0])
n1 = np.linalg.norm(B_red[:, 0])
print(f"LLL 4D ||b1||: {n0:.2f} -> {n1:.2f}")

a_knap = np.array([103, 217, 439, 881,
                   1777, 3559, 7121, 14251])
x_sec = np.array([1, 0, 1, 1, 0, 1, 0, 1])
S_tgt = int(np.dot(a_knap, x_sec))
m_k, K_pen = len(a_knap), 20
L_knap = np.zeros((m_k + 1, m_k + 1), dtype=np.int64)
L_knap[:m_k, :m_k] = 2 * np.eye(m_k, dtype=np.int64)
L_knap[:m_k, m_k] = -1
L_knap[m_k, :m_k] = K_pen * a_knap
L_knap[m_k, m_k] = -K_pen * S_tgt
L_red = lll_reduce(L_knap)
found_x = None
for col in L_red.T:
    if col[-1] == 0 and np.all(np.abs(col[:-1]) == 1):
        for sign in (1, -1):
            cand = (sign * col[:-1] + 1) // 2
            if int(np.dot(a_knap, cand)) == S_tgt:
                found_x = cand
assert found_x is not None and np.array_equal(found_x, x_sec)
print(f"LLL knapsack recovered: {found_x.tolist()}")

# 2. Regev LWE additive homomorphism + q/4 avalanche test
q_lwe, n_lwe, m_lwe = 256, 4, 24
s_lwe = rng.integers(0, q_lwe, size=n_lwe)
A_bar = rng.integers(0, q_lwe, size=(n_lwe, m_lwe))
e_pub = rng.integers(-1, 2, size=m_lwe)
b_pub = (s_lwe @ A_bar + e_pub) % q_lwe
A_lwe = np.vstack([A_bar, b_pub])
t_vec = np.append(-s_lwe, 1) % q_lwe

def lwe_enc(bit):
    x = rng.integers(0, 2, size=m_lwe)
    c = (A_lwe @ x) % q_lwe
    c[-1] = (c[-1] + bit * (q_lwe // 2)) % q_lwe
    return c, int(np.dot(e_pub, x))

def circ_dist(val, q):
    v = int(val) % q
    return min(v, q - v)

def lwe_dec(c):
    v = int(t_vec @ c) % q_lwe
    return 0 if circ_dist(v, q_lwe) < q_lwe // 4 else 1

# Controlled additive chain crossing q/4 = 64
c_fix = (A_lwe @ np.zeros(m_lwe, dtype=int)) % q_lwe
c_step = np.zeros(n_lwe + 1, dtype=int)
c_step[-1] = 10  # fixed noise +10 per copy (encrypts 0)
errs_add, decs_add = [], []
for k in range(1, 8):
    c_fix = (c_fix + c_step) % q_lwe
    errs_add.append(10 * k)
    decs_add.append(lwe_dec(c_fix))
assert decs_add[:6] == [0] * 6 and decs_add[6] == 1
print(f"LWE q=256 add err 60->dec={decs_add[5]}, "
      f"70->dec={decs_add[6]}")

# 3. GSW gadget matrix FHE: right-associative chain + NAND
q_g, n_g, ell_g, m_g = 4096, 3, 12, 16
N_g = (n_g + 1) * ell_g
pows = np.array([1 << j for j in range(ell_g)],
                dtype=np.int64)
G_mat = np.kron(np.eye(n_g + 1, dtype=np.int64), pows) % q_g
s_g = rng.integers(0, q_g, size=n_g)
t_g = np.append(-s_g, 1) % q_g
Ab_g = rng.integers(0, q_g, size=(n_g, m_g))
e0_g = rng.integers(-1, 2, size=m_g)
A_g = np.vstack([Ab_g, (s_g @ Ab_g + e0_g) % q_g])

def g_inv(M):
    # Deterministic bit decomposition: $G \cdot G^{-1}(M) = M$
    M_mod = M % q_g
    sh = np.arange(ell_g)[None, :, None]
    bits = (M_mod[:, None, :] >> sh) & 1
    return bits.reshape(N_g, M.shape[1]).astype(np.int64)

def gsw_enc(mu):
    R = rng.integers(0, 2, size=(m_g, N_g))
    return (mu * G_mat + A_g @ R) % q_g

def gsw_noise_inf(C, mu):
    diff = (t_g @ C - mu * (t_g @ G_mat)) % q_g
    signed = np.where(diff > q_g // 2, diff - q_g, diff)
    return int(np.max(np.abs(signed)))

def gsw_dec(C):
    # Last column has $(t^T G)_{N} = 2^{11} = q/2$
    v = int(t_g @ C[:, -1]) % q_g
    return 0 if circ_dist(v, q_g) < q_g // 4 else 1

# Right-associative product of 4 fresh bits: 1*1*1*1 = 1
acc, acc_bit = gsw_enc(1), 1
norms = [gsw_noise_inf(acc, 1)]
for _ in range(3):
    fresh = gsw_enc(1)
    acc = (fresh @ g_inv(acc)) % q_g
    assert gsw_dec(acc) == 1
    norms.append(gsw_noise_inf(acc, 1))
C_nand = (G_mat - gsw_enc(1) @ g_inv(acc)) % q_g
assert gsw_dec(C_nand) == 0
print(f"GSW chain ||e||_inf (d=0..3): {norms}")
print(f"GSW dec(1^4)={gsw_dec(acc)}, "
      f"NAND(1,1)={gsw_dec(C_nand)}")
```

**实际运行输出与解读**：

```text
LLL 4D ||b1||: 101.00 -> 1.00
LLL knapsack recovered: [1, 0, 1, 1, 0, 1, 0, 1]
LWE q=256 add err 60->dec=0, 70->dec=1
GSW chain ||e||_inf (d=0..3): [5, 47, 81, 104]
GSW dec(1^4)=1, NAND(1,1)=0
```

程序完整复现了本章全部几何与密码现象：LLL 将强倾斜 $4$ 维基的首向量从 $101.00$ 骤压至精确最短向量 $1.00$，并在 $8$ 维子集和背包格上一步精确抽取全部秘密比特 $[1,0,1,1,0,1,0,1]$；在模 $q=256$（分界 $q/4=64$）的 LWE 加法链中，噪声 $60<64$ 仍准确译为 $0$，而跨界至 $70>64$ 立刻翻转成 $1$；在模 $q=4096$（分界 $1024$）的 GSW 矩阵同态右结合深链乘法中，噪声无穷范数依次按 $5\to 47\to 81\to 104$ 近线性稳步增长（远低于 $1024$ 阈值），最终四连乘与 $\mathrm{NAND}$ 门全部零差错解密。

> [!NOTE] 多维视角与跨卷贯通：第五卷计算理论与现代密码的总汇合
> 至此，《超级计算理论》二十章由离散组合、逻辑极限、复杂度层级、量子计算一路抵达代数算法、纠错码、零知识证明与格密码，形成首尾闭环的完整知识网：
>
> 1. **卷内四章协同（第 17–20 章）**：第 17 章的有限域负包裹 NTT 为本章 Ring-LWE 与全同态加密提供 $O(n\log n)$ 环乘法引擎；第 18 章的编码距离与有界译码思想在格中化身为最近向量（CVP）与 LWE 译码；第 19 章的 IND-CPA 混合归约与模拟证明框架则直接护航 Regev 与 GSW 的后量子语义安全。
> 2. **与第三卷、第六卷的跨卷对照**：格的 Gram 矩阵行列式与幺模等价源自卷三·第 1 与第 11 章线性代数和整环模论；Gram–Schmidt 正交化与 QR 分解在卷六·第 2 章中允许任意连续正交变换，而格算法将其严格锁入离散群 $\mathrm{GL}_n({\mathbb{Z}})$，正因“离散整系数约束”，连续空间平凡的正交化骤然升格为计算困难的 SVP/CVP。
> 3. **前沿延展视野**：把本章 LWE/GSW 与第 19 章零知识证明融合，即催生基于格的后量子零知识证明与不可区分混淆（iO）前沿，连接起现代计算复杂性、代数几何与密码工程的最高峰。

## 本章习题

1. **20.1** **[基础]**  设对角基 $B=\mathrm{diag}(2,3)$ 与剪切基 $B'=\begin{pmatrix}2 & 6\\ 0 & 3\end{pmatrix}$。证明二者生成同一二维格 $\Lambda$，求出其基本体积 $\det(\Lambda)$ 与最短非零向量长度 $\lambda_1(\Lambda)$；再证明对任意满秩整数格 $\Lambda\subseteq{\mathbb{Z}}^n$，最短非零向量必然存在（不会出现无限逼近下确界而取不到的情形）。
2. **20.2** **[基础]**  将定理 20.2（Minkowski 凸体定理）应用于二维欧氏闭圆盘 $B_2(0, R)$，证明任意二维满秩格 $\Lambda\subset{\mathbb{R}}^2$ 均满足 $\lambda_1(\Lambda)\le 2\sqrt{\det(\Lambda)/\pi}$；并与二维六角正三角格（基 $b_1=(1,0), b_2=(1/2, \sqrt{3}/2)$）的实际比值 $\lambda_1(\Lambda)/\sqrt{\det(\Lambda)}$ 比较。
3. **20.3** **[进阶]**  设模数 $q=64$，定义模 $q$ 圆周距离 $\|a\|_q := \min_{k\in{\mathbb{Z}}}|a-kq|$。证明圆周距离满足三角不等式 $\|a+b\|_q \le \|a\|_q + \|b\|_q$；进而判断：当两份 LWE 密文各自的绝对噪声满足 $|e_1|, |e_2|\le 7$ 时，其和能否在最近中心译码下保证无误？若放宽至 $|e_1|,|e_2|\le 8$ 会发生什么？
4. **20.4** **[进阶]**  设满秩格 $\Lambda=\mathcal{L}(B)\subset{\mathbb{R}}^n$，证明其对偶格 $\Lambda^* = \mathcal{L}(B^{-\top})$ 且 $\det(\Lambda^*)=\det(\Lambda)^{-1}$；再直接由定义与 Cauchy–Schwarz 不等式证明转移下界 $\lambda_1(\Lambda)\cdot\lambda_n(\Lambda^*) \ge 1$（说明在 ${\mathbb{Z}}^n$ 上取等），并构造二维反例证明若将 $\lambda_n(\Lambda^*)$ 替换为 $\lambda_1(\Lambda^*)$ 则乘积 $\lambda_1(\Lambda)\cdot\lambda_1(\Lambda^*)$ 可任意趋近于 $0$。
5. **20.5** **[挑战]**  设 $B=[b_1,\dots,b_n]$ 为满秩格 $\Lambda$ 的 $\delta$-LLL 约简基（取 $\delta=3/4$）。在定理 20.7 的基础上进一步证明：(1) 对每个 $1\le j\le n$ 均有 $\|b_j\|_2^2 \le 2^{j-1}\|b_j^*\|_2^2$；(2) 正交缺陷满足 $\prod_{i=1}^n \|b_i\|_2 \le 2^{n(n-1)/4}\det(\Lambda)$；(3) 对全部逐次极小值成立 $\|b_j\|_2 \le 2^{(n-1)/2}\lambda_j(\Lambda)$（$1\le j\le n$）。
6. **20.6** **[编程]**  编写自包含 Python（NumPy）程序，在完整 LLL 约简基础上实现例 20.5 的 Babai 最近平面译码算法：构造下三角强倾斜三维整格基 $B=3\begin{pmatrix}1 & 0 & 0\\ 10 & 1 & 0\\ 101 & 10 & 1\end{pmatrix}$（列向量严重失衡，最短向量长仍为 $3$），在 $100$ 次随机实验（固定种子）中向随机格点叠加均方小扰动 $\eta\sim\mathrm{Unif}([-0.8, 0.8]^3)$，对比在原始倾斜基上直接运行 Babai 与先经 LLL 约简再运行 Babai 的精确格点恢复成功率。
