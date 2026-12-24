# 第 6 章 欧氏格、Minkowski 定理与 LLL 约简

> [!TIP] 好基、坏基与多项式时间格基约简
> 本章将第 1 章的 Minkowski 凸体定理推广为计算层面的几何数论与格基约简算法：Gram–Schmidt 正交残量控制最短向量下界，LLL 算法通过尺寸约简与 Lov\'asz 交换在多项式时间内输出 $2^{(n-1)/2}$ 近似短基，并直接攻克低密度背包实例（后续 LWE 与全同态加密应用见卷九·第 19 章）。

## 6.1 欧氏格、基本体积、Minkowski 凸体定理与 Gram–Schmidt 正交化

> [!NOTE] 定义 6.1（欧氏格、基本平行体与最短向量问题）
> 设 $b_1,\dots,b_n\in{\mathbb{R}}^n$ 线性无关，记列矩阵 $B=[b_1,\dots,b_n]\in\mathrm{GL}_n({\mathbb{R}})$。由 $B$ 生成的 $n$ 维**满秩格**（full-rank lattice）定义为整系数线性组合集合
>
> $$
> \Lambda = \mathcal{L}(B) \coloneqq B{\mathbb{Z}}^n = \Bigl\{\sum_{i=1}^n z_i b_i : z_i\in{\mathbb{Z}}\Bigr\},
> $$
>
> 其元素称为**格向量**。两矩阵 $B, B'\in\mathrm{GL}_n({\mathbb{R}})$ 生成同一格当且仅当存在**幺模矩阵** $U\in\mathrm{GL}_n({\mathbb{Z}})$（即整矩阵且 $\det U = \pm 1$）使 $B'=BU$。定义基 $B$ 对应的半开**基本平行体**为 $\mathcal{P}(B) \coloneqq B[0,1)^n = \bigl\{\sum_{i=1}^n \alpha_i b_i : \alpha_i\in[0,1)\bigr\}$，其欧氏体积 $\det(\Lambda) \coloneqq \operatorname{Vol}(\mathcal{P}(B)) = |\det B|$ 不依赖基的选取，称为格的**行列式**或**基本体积**（covolume）。
>
> 对 $1\le i\le n$，定义格的第 $i$ 个**逐次极小值**（successive minimum）$\lambda_i(\Lambda)$ 为使闭球 $\overline{B}_2(0, r)$ 至少包含 $i$ 个线性无关格向量的最小半径 $r>0$；特别地，$\lambda_1(\Lambda) = \min_{v\in\Lambda\setminus\{0\}} \|v\|_2$ 为非零最短格向量的欧氏长度。给定基 $B$ 求达到 $\|v\|_2 = \lambda_1(\Lambda)$（或至多 $\gamma\lambda_1(\Lambda)$）的非零格向量称为**最短向量问题**（$\mathrm{SVP}$ / $\mathrm{SVP}_\gamma$）；另给定目标 $y\in{\mathbb{R}}^n$ 求距 $y$ 最近的格向量称为最近向量问题（$\mathrm{CVP}$）。

一个满秩格到底必然包含多短的非零向量？体积鸽笼原理给出了无条件几何上界。

> [!IMPORTANT] 定理 6.2（Minkowski 凸体定理）
> 设 $\Lambda\subset{\mathbb{R}}^n$ 为满秩格，$K\subset{\mathbb{R}}^n$ 为关于原点中心对称（$x\in K\implies -x\in K$）的凸可测体。若 $\operatorname{Vol}(K) > 2^n \det(\Lambda)$，则 $K$ 中必包含至少一个非零格向量 $v\in\Lambda\setminus\{0\}$。（若 $K$ 紧致，条件可放宽至 $\operatorname{Vol}(K)\ge 2^n\det(\Lambda)$。）

**证明.** 完整证明（以半尺度集 $\frac{1}{2}K$ 在基本域 $\mathcal{P}(B)$ 中的体积鸽笼原理建立严格不等式情形，再对紧致集取缩放族 $(1+\varepsilon)K$ 并利用格的离散有限性取 $\varepsilon\to 0^+$ 得到紧致等号情形）直接调用第 1 章（定理 1.22，含无界开/严格与紧致等号两种情形）。在本章后续的格最短向量与逐次极小值估计中，仅需将定理分别特化于中心对称 $\ell_\infty$ 闭超立方体 $[-r,r]^n$（推论 6.3）与 $\ell_2$ 欧氏闭球 $\overline{B}_2(0,R)$（习题 6.2）。 $\blacksquare$

> [!IMPORTANT] 推论 6.3（Minkowski 第一定理）
> 对任意 $n$ 维满秩格 $\Lambda\subset{\mathbb{R}}^n$，最短非零格向量长度满足
>
> $$
> \lambda_1(\Lambda) \le \sqrt{n}\,\det(\Lambda)^{1/n}. \tag{6.1}
> $$

**证明.** 对任意 $\varepsilon>0$，取原点对称闭超立方体 $K_\varepsilon \coloneqq [-r, r]^n$，其中 $r \coloneqq \det(\Lambda)^{1/n} + \varepsilon$。显然 $\operatorname{Vol}(K_\varepsilon) = (2r)^n > 2^n\det(\Lambda)$。由定理 6.2，$K_\varepsilon$ 含非零格向量 $v\in\Lambda\setminus\{0\}$，其满足 $\|v\|_\infty \le r$，从而欧氏范数 $\|v\|_2 \le \sqrt{n}\|v\|_\infty \le \sqrt{n}\bigl(\det(\Lambda)^{1/n}+\varepsilon\bigr)$。因格离散且闭球内仅有有限个格点，令 $\varepsilon\to 0^+$ 即得 (6.1)。（若改取欧氏闭球 $B_2(0, R)$，由球体积公式 $\operatorname{Vol}(B_2(0,R))=\frac{\pi^{n/2}}{\Gamma(n/2+1)}R^n$ 还可将常数收紧至 $\sqrt{\frac{2n}{\pi e}}(1+o(1))\det(\Lambda)^{1/n}$。） $\blacksquare$

在算法层面，刻画一组基 $B=[b_1,\dots,b_n]$ 的“倾斜程度”与格最短向量下界的核心工具是 Gram–Schmidt 正交化。

> [!IMPORTANT] 命题 6.4（Gram–Schmidt 正交残量与最短向量下界）
> 设 $B=[b_1,\dots,b_n]$ 为格 $\Lambda$ 的基。递归定义**Gram–Schmidt 正交残量** $b_1^*,\dots,b_n^*$ 与投影系数 $\mu_{i,j}$：
>
> $$
> b_1^* \coloneqq b_1,
>   \qquad
>   \mu_{i,j} \coloneqq \frac{\langle b_i, b_j^*\rangle}{\|b_j^*\|_2^2}\ \ (j<i),
>   \qquad
>   b_i^* \coloneqq b_i - \sum_{j=1}^{i-1} \mu_{i,j} b_j^*.
> $$
>
> 则：(1) $\det(\Lambda) = \prod_{i=1}^n \|b_i^*\|_2$；(2) 对任意非零格向量 $v\in\Lambda\setminus\{0\}$，必有
>
> $$
> \lambda_1(\Lambda) \ge \min_{1\le i\le n} \|b_i^*\|_2. \tag{6.2}
> $$

**证明.** (1) 将定义写作矩阵分解 $B = B^* M^\top$，其中 $B^*=[b_1^*,\dots,b_n^*]$ 各列两两正交，$M$ 为对角线全 $1$ 的下三角矩阵（$\det M = 1$）。于是 $\det(\Lambda)^2 = \det(B^\top B) = \det\bigl((B^*)^\top B^*\bigr) = \prod_{i=1}^n \|b_i^*\|_2^2$。

(2) 任取非零格向量 $v = \sum_{i=1}^n z_i b_i$（$z_i\in{\mathbb{Z}}$ 不全为零），设 $k \coloneqq \max\{i : z_i\neq 0\}$ 为最后一个非零系数下标，故 $|z_k|\ge 1$。考虑 $v$ 在单位向量 $b_k^*/\|b_k^*\|_2$ 方向上的正交投影：由于 $b_k^*$ 正交于前 $k-1$ 个向量张成的空间 $\operatorname{span}(b_1,\dots,b_{k-1})$，且 $\langle b_k, b_k^*\rangle = \|b_k^*\|_2^2$，由 Cauchy–Schwarz 不等式得

$$
\|v\|_2 \ge \frac{|\langle v, b_k^*\rangle|}{\|b_k^*\|_2}
  = \frac{|z_k|\,\|b_k^*\|_2^2}{\|b_k^*\|_2}
  = |z_k|\,\|b_k^*\|_2 \ge \|b_k^*\|_2 \ge \min_{1\le i\le n}\|b_i^*\|_2,
$$

对所有 $v\in\Lambda\setminus\{0\}$ 取最小即证 (6.2)。 $\blacksquare$

#### 例 6.5（Babai 最近平面法与基顺序的几何敏感性）

给定基 $B=[b_1,\dots,b_n]$ 与目标点 $y\in{\mathbb{R}}^n$，**Babai 最近平面法**从 $i=n$ 逆序降至 $1$，令 $c_i \coloneqq \bigl\lfloor\langle y, b_i^*\rangle / \|b_i^*\|_2^2\bigr\rceil$ 并更新 $y \gets y - c_i b_i$，输出格点 $\sum c_i b_i$（残差满足落在正交砖块 $\sum [-\frac12,\frac12] b_i^*$ 内，误差至多 $\frac12\sqrt{\sum \|b_i^*\|_2^2}$）。考察平面基 $b_1=(2,0), b_2=(1,2)$ 与目标 $y=(0.9, 0.9)$：正交残量 $b_1^*=(2,0), b_2^*=(0,2)$，沿 $b_2^*$ 投影 $0.9/2=0.45\mapsto 0$，沿 $b_1^*$ 投影 $0.45\mapsto 0$，返回原点 $(0,0)$（距离平方 $1.62$）。但格点 $b_2=(1,2)$ 到 $y$ 的距离平方仅为 $0.1^2+1.1^2=1.22 < 1.62$。事实上对整段目标 $(t,t)$（$5/6 < t < 1$），该基序下的最近平面法均会漏掉真正最近点 $(1,2)$；而一旦交换基顺序为 $(b_2, b_1)$，正交残量变为 $(1,2)$ 与 $(8/5,-4/5)$，两步舍入分别得 $0.225\mapsto 0$ 与 $0.54\mapsto 1$，立刻命中精确最近点 $(1,2)$。这说明高效格算法离不开先将基约简至正交残量均衡的良好状态。

## 6.2 LLL 格基约简、近似因子与多项式终止性

从命题 6.4 立即可见：若能让所有正交残量 $\|b_i^*\|_2$ 不随下标剧烈萎缩，首个基向量 $b_1=b_1^*$ 就会自动逼近下界 $\min_i\|b_i^*\|_2\le \lambda_1(\Lambda)$。这正是 Lenstra–Lenstra–Lov\'asz（LLL）约简的核心设计。

> [!NOTE] 定义 6.6（$\delta$-LLL 约简基与 Lov\'asz 条件）
> 固定松弛参数 $\delta\in(1/4, 1)$（经典取 $\delta=3/4$）。称满秩格 $\Lambda$ 的有序基 $B=[b_1,\dots,b_n]$ 为**$\delta$-LLL 约简基**，若其 Gram–Schmidt 分解满足以下两条性质：
>
> 1. **尺寸约简**（Size-reduced）：对一切 $1\le j < i\le n$，均有 $|\mu_{i,j}| \le \frac{1}{2}$。
> 2. **Lov\'asz 条件**：对一切 $2\le i\le n$，在 $\operatorname{span}(b_1,\dots,b_{i-2})^\perp$ 中的二维投影满足
>
> $$
> \delta \|b_{i-1}^*\|_2^2 \le \|\mu_{i,i-1} b_{i-1}^* + b_i^*\|_2^2
>     = \mu_{i,i-1}^2 \|b_{i-1}^*\|_2^2 + \|b_i^*\|_2^2. \tag{6.3}
> $$

> [!IMPORTANT] 定理 6.7（LLL 约简基的 $2^{(n-1)/2}$ 近似界与 Hermite 因子）
> 设 $B=[b_1,\dots,b_n]$ 为格 $\Lambda$ 的 $\delta$-LLL 约简基，记 $\alpha \coloneqq (\delta - 1/4)^{-1} > 1$（当 $\delta=3/4$ 时 $\alpha=2$）。则：
>
> 1. 对所有 $2\le i\le n$ 成立 $\|b_i^*\|_2^2 \ge \alpha^{-1}\|b_{i-1}^*\|_2^2$；
> 2. 首向量满足 $\mathrm{SVP}$ 近似界 $\|b_1\|_2 \le \alpha^{(n-1)/2}\lambda_1(\Lambda)$（$\delta=3/4$ 时为 $2^{(n-1)/2}\lambda_1(\Lambda)$）；
> 3. 首向量同时满足 Hermite 体积界 $\|b_1\|_2 \le \alpha^{(n-1)/4}\det(\Lambda)^{1/n}$（$\delta=3/4$ 时为 $2^{(n-1)/4}\det(\Lambda)^{1/n}$）。

**证明.** (1) 结合尺寸约简条件 $|\mu_{i,i-1}|\le 1/2$ 与 Lov\'asz 条件 (6.3)，直接移项得

$$
\|b_i^*\|_2^2 \ge (\delta - \mu_{i,i-1}^2)\|b_{i-1}^*\|_2^2
  \ge \Bigl(\delta - \frac{1}{4}\Bigr)\|b_{i-1}^*\|_2^2
  = \alpha^{-1}\|b_{i-1}^*\|_2^2.
$$

(2) 反复迭代 (1) 并利用 $b_1^*=b_1$，对每个 $i\in\{1,\dots,n\}$ 均有 $\|b_i^*\|_2 \ge \alpha^{-(i-1)/2}\|b_1\|_2 \ge \alpha^{-(n-1)/2}\|b_1\|_2$。对 $i$ 取最小值并代入命题 6.4 的下界 (6.2)，立即得到

$$
\|b_1\|_2 \le \alpha^{(n-1)/2}\min_{1\le i\le n}\|b_i^*\|_2 \le \alpha^{(n-1)/2}\lambda_1(\Lambda).
$$

(3) 将 $\|b_i^*\|_2 \ge \alpha^{-(i-1)/2}\|b_1\|_2$ 对 $i=1,\dots,n$ 连乘，由命题 6.4(1) 得

$$
\det(\Lambda) = \prod_{i=1}^n \|b_i^*\|_2
  \ge \|b_1\|_2^n \prod_{i=1}^n \alpha^{-(i-1)/2}
  = \|b_1\|_2^n\, \alpha^{-n(n-1)/4}.
$$

两边开 $n$ 次方即得 $\|b_1\|_2 \le \alpha^{(n-1)/4}\det(\Lambda)^{1/n}$。（注意 (2) 与 (3) 基准不同：例如对角格 $\mathrm{diag}(1, M)$ 的 $\lambda_1=1$ 恒定，而 $\det^{1/2}=\sqrt{M}$ 可任意大，不能仅凭体积上界替代对 $\lambda_1$ 的控制。） $\blacksquare$

**LLL 算法流程**：输入整基 $B=[b_1,\dots,b_n]\in{\mathbb{Z}}^{n\times n}$，反复执行两步直至停止：(a) **尺寸约简步**：对 $i=2,\dots,n$ 及逆序 $j=i-1,\dots,1$，令 $b_i \gets b_i - \lfloor\mu_{i,j}\rceil b_j$（强制所有 $|\mu_{i,j}|\le 1/2$）；(b) **Lov\'asz 交换步**：若存在下标 $i\in\{2,\dots,n\}$ 违背 (6.3)，即 $\|b_i^* + \mu_{i,i-1} b_{i-1}^*\|_2^2 < \delta\|b_{i-1}^*\|_2^2$，则交换 $b_{i-1}\leftrightarrow b_i$ 并重新更新 Gram–Schmidt 正交化，重复 (a)；否则输出当前基。

> [!IMPORTANT] 定理 6.8（LLL 算法的正确性与势能几何衰减多项式终止性）
> 设输入为满秩整基 $B^{(0)}=[b_1^{(0)},\dots,b_n^{(0)}]\in{\mathbb{Z}}^{n\times n}$，记 $M \coloneqq \max_{1\le i\le n}\|b_i^{(0)}\|_2$，固定 $\delta\in(1/4, 1)$。则 LLL 算法必在至多
>
> $$
> S \le \frac{n(n+1)}{\log_2(1/\delta)}\log_2 M = O(n^2 \log M) \tag{6.4}
> $$
>
> 次交换步内终止，输出 $\mathcal{L}(B^{(0)})$ 的一个 $\delta$-LLL 约简基，总位运算时间关于输入位长呈多项式阶。

**证明.** **正确性**：尺寸约简步与邻基交换均等价于右乘幺模矩阵 $U\in\mathrm{GL}_n({\mathbb{Z}})$，故始终保持格 $\Lambda$ 不变。逆序减去 $b_j$（从 $j=i-1$ 降至 $1$）因 $b_j\in\operatorname{span}(b_1,\dots,b_j)$ 不改变任意 $b_k^*$，且修正 $\mu_{i,j}$ 时仅影响更小下标 $j'<j$ 的投影系数，故内循环结束时所有 $|\mu_{i,j}|\le 1/2$；算法停止当且仅当全部 Lov\'asz 条件亦成立，从而输出必为 $\delta$-LLL 约简基。

**势能几何衰减**：对当前基 $B$，记前 $k$ 个基向量生成的子格为 $\Lambda_k \coloneqq \mathcal{L}(b_1,\dots,b_k)$，其 $k$ 维体积为 $d_k(B) \coloneqq \det(\Lambda_k) = \prod_{j=1}^k \|b_j^*\|_2$。定义**LLL 势能函数**

$$
D(B) \coloneqq \prod_{k=1}^{n} d_k(B) = \prod_{i=1}^{n} \|b_i^*\|_2^{n-i+1}.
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

因 $0<\sqrt{\delta}<1$，每执行一次交换，势能 $D(B)$ 均严格缩小至不足原来的 $\sqrt{\delta}$ 倍。

最后上下定界：由于每步基 $B$ 均为满秩整矩阵，每个前缀 Gram 矩阵 $G_k \coloneqq B_k^\top B_k$ 均为正定整矩阵，其行列式 $d_k(B)^2 = \det(G_k)$ 为正整数，故 $d_k(B)\ge 1$，从而始终有 $D(B)\ge 1$。而初始势能满足

$$
D(B^{(0)}) = \prod_{i=1}^n \|b_i^{(0)*}\|_2^{n-i+1}
  \le \prod_{i=1}^n \|b_i^{(0)}\|_2^{n-i+1}
  \le M^{n(n+1)/2}.
$$

设共发生 $S\ge 0$ 次交换，对每次交换累乘上述衰减界即得 $1 \le D(B^{(S)}) \le (\sqrt{\delta})^S D(B^{(0)}) \le \delta^{S/2} M^{n(n+1)/2}$，两边取对数立得 (6.4)。配合整系数 Gram 行列式分数表示（防有理数位长膨胀），每步算术位长亦受输入多项式控制，故 LLL 为严格多项式时间算法。 $\blacksquare$

#### 例 6.9（LLL 求解低密度子集和（背包）密码）

给定公开正整数权重 $a_1,\dots,a_n$ 与目标和 $S = \sum_{i=1}^n a_i x_i$（$x_i\in\{0,1\}$ 为待求秘密比特）。若密度 $d \coloneqq n/\log_2(\max_i a_i)$ 较低（如 Merkle–Hellman 背包密码），可构造 $(n+1)$ 维整格基矩阵

$$
B = \begin{pmatrix}
    2 I_n & -\mathbf{1}_n \\
    K a^\top & -K S
  \end{pmatrix} \in {\mathbb{Z}}^{(n+1)\times (n+1)},
$$

其中 $K$ 为大罚权重（如 $K > \sqrt{n}$）。令整数系数向量 $z \coloneqq (x_1,\dots,x_n, 1)^\top$，则目标格向量为 $v \coloneqq Bz = (2x_1-1,\dots,2x_n-1, 0)^\top$，其欧氏长度仅为 $\|v\|_2 = \sqrt{n}$，在末维为零的短向量中明显短于其他格向量。当密度足够低（例如 $d < 0.94$）时，$v$ 以极高概率成为格的最短向量之一，运行 LLL 约简后只需扫描约简基中末位为 $0$ 且前 $n$ 位全为 $\pm 1$ 的短列，即可直接读出全部秘密比特 $x_i = (v_i+1)/2$（见第 6.3 节实测）。

## 6.3 算法镜像：Python LLL 格约简与低密度背包破译

### Python LLL 格约简与 8 维低密度背包破译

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
            mu[i, j] = float(np.dot(B[:, i], B_star[:, j])) / denom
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
                B[:, k] -= int(np.round(mu[k, j])) * B[:, j]
                B_star, mu = gram_schmidt(B)
        lhs = float(np.dot(B_star[:, k], B_star[:, k]))
        rhs = (delta - mu[k, k - 1] ** 2) * float(np.dot(B_star[:, k - 1], B_star[:, k - 1]))
        if lhs >= rhs:
            k += 1
        else:
            B[:, [k - 1, k]] = B[:, [k, k - 1]]
            B_star, mu = gram_schmidt(B)
            k = max(k - 1, 1)
    return B

B_skew = np.array([[1, 1, 1, 1], [0, 1, 3, 7], [0, 0, 1, 5], [101, 102, 105, 114]], dtype=np.int64)
B_red = lll_reduce(B_skew)
assert abs(round(np.linalg.det(B_skew))) == abs(round(np.linalg.det(B_red)))
print(f"LLL 4D ||b1||: {np.linalg.norm(B_skew[:, 0]):.2f} -> {np.linalg.norm(B_red[:, 0]):.2f}")

a_knap = np.array([103, 217, 439, 881, 1777, 3559, 7121, 14251])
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
```

## 本章习题

1. **6.1** **[基础]**  设对角基 $B=\mathrm{diag}(2,3)$ 与剪切基 $B'=\begin{pmatrix}2 & 6\\ 0 & 3\end{pmatrix}$。证明二者生成同一二维格 $\Lambda$，求出其基本体积 $\det(\Lambda)$ 与最短非零向量长度 $\lambda_1(\Lambda)$；再证明对任意满秩整数格 $\Lambda\subseteq{\mathbb{Z}}^n$，最短非零向量必然存在（不会出现无限逼近下确界而取不到的情形）。
2. **6.2** **[基础]**  将定理 6.2（Minkowski 凸体定理）应用于二维欧氏闭圆盘 $B_2(0, R)$，证明任意二维满秩格 $\Lambda\subset{\mathbb{R}}^2$ 均满足 $\lambda_1(\Lambda)\le 2\sqrt{\det(\Lambda)/\pi}$；并与二维六角正三角格（基 $b_1=(1,0), b_2=(1/2, \sqrt{3}/2)$）的实际比值 $\lambda_1(\Lambda)/\sqrt{\det(\Lambda)}$ 比较。
3. **6.3** **[进阶]**  设满秩格 $\Lambda=\mathcal{L}(B)\subset{\mathbb{R}}^n$，证明其对偶格 $\Lambda^* = \mathcal{L}(B^{-\top})$ 且 $\det(\Lambda^*)=\det(\Lambda)^{-1}$；再直接由定义与 Cauchy–Schwarz 不等式证明转移下界 $\lambda_1(\Lambda)\cdot\lambda_n(\Lambda^*) \ge 1$（说明在 ${\mathbb{Z}}^n$ 上取等），并构造二维反例证明若将 $\lambda_n(\Lambda^*)$ 替换为 $\lambda_1(\Lambda^*)$ 则乘积 $\lambda_1(\Lambda)\cdot\lambda_1(\Lambda^*)$ 可任意趋近于 $0$。
4. **6.4** **[挑战]**  设 $B=[b_1,\dots,b_n]$ 为满秩格 $\Lambda$ 的 $\delta$-LLL 约简基（取 $\delta=3/4$）。在定理 6.7 的基础上进一步证明：(1) 对每个 $1\le j\le n$ 均有 $\|b_j\|_2^2 \le 2^{j-1}\|b_j^*\|_2^2$；(2) 正交缺陷满足 $\prod_{i=1}^n \|b_i\|_2 \le 2^{n(n-1)/4}\det(\Lambda)$；(3) 对全部逐次极小值成立 $\|b_j\|_2 \le 2^{(n-1)/2}\lambda_j(\Lambda)$（$1\le j\le n$）。
5. **6.5** **[编程]**  编写自包含 Python（NumPy）程序，在完整 LLL 约简基础上实现例 6.5 的 Babai 最近平面译码算法：构造下三角强倾斜三维整格基 $B=3\begin{pmatrix}1 & 0 & 0\\ 10 & 1 & 0\\ 101 & 10 & 1\end{pmatrix}$（列向量严重失衡，最短向量长仍为 $3$），在 $100$ 次随机实验（固定种子）中向随机格点叠加均方小扰动 $\eta\sim\mathrm{Unif}([-0.8, 0.8]^3)$，对比在原始倾斜基上直接运行 Babai 与先经 LLL 约简再运行 Babai 的精确格点恢复成功率。
