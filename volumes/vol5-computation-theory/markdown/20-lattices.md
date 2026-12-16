# 第 20 章 格几何算法、后量子密码与全同态加密

> [!TIP] 倾斜长基、最短向量与带噪线性方程：格密码与全同态加密
> 第 17 与第 19 章建立的 RSA 与离散对数密码依赖整数分解和循环群阶的代数困难性，在量子 Fourier 变换（第 16 章 Shor 算法）下均可在多项式时间内求解。高维欧氏空间中的离散点阵——格——以全新的几何困难性重建了后量子密码与全同态计算：
>
> 1. **同一格点的好基与坏基**：同一个离散格既可由近乎正交的短向量生成，也可由夹角极小的超长向量生成；两个几乎平行的长向量之差可能异常短小。Minkowski 凸体定理从体积直接给出最短非零向量的存在上界，而 LLL 算法通过不断消去投影并交换失衡邻基，在多项式时间内找到近似因子为 $2^{(n-1)/2}$ 的短基。
> 2. **微小噪声引发的计算相变**：无噪声的模 $q$ 线性方程组 $\langle a_i, s\rangle \equiv b_i\pmod q$ 只需高斯消元即可在多项式时间内直接解出秘密 $s$；但只要在每个方程右侧叠加微小的独立随机误差 $e_i$，问题便转化为带误差学习（LWE），其平均情形困难性可归约至高维格上的最坏情形最短向量近似问题，目前尚无已知高效量子算法求解。
> 3. **在噪声预算内直接对密文计算**：把明文比特编码在模 $q$ 圆周的对径中心 $0$ 与 $\lfloor q/2\rfloor$，只要噪声范数不越过 $q/4$ 分界线，解密就能无损舍入。利用小工具矩阵 $G$ 构造的 GSW 矩阵密文更实现了不对称的同态乘法噪声增长，使同态求值深度摆脱指数增长限制，最终借自举技术刷新噪声，实现任意深度的全同态加密（FHE）。
>
> 本章系统建立格几何、LLL 约简、LWE 与 GSW 全同态加密的完整证明体系，并在 Python (NumPy) 中实测 LLL 背包破译与 LWE/GSW 同态噪声演化。

## 20.1 欧氏格、基本体积、Minkowski 凸体定理与 Gram–Schmidt 正交化

> [!NOTE] 定义 20.1（欧氏格、基本平行体与最短向量问题）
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

> [!IMPORTANT] 定理 20.2（Minkowski 凸体定理）
> 设 $\Lambda\subset{\mathbb{R}}^n$ 为满秩格，$K\subset{\mathbb{R}}^n$ 为关于原点中心对称（$x\in K\implies -x\in K$）的凸可测体。若 $\operatorname{Vol}(K) > 2^n \det(\Lambda)$，则 $K$ 中必包含至少一个非零格向量 $v\in\Lambda\setminus\{0\}$。（若 $K$ 紧致，条件可放宽至 $\operatorname{Vol}(K)\ge 2^n\det(\Lambda)$。）

**证明.** 完整证明（以半尺度集 $\frac{1}{2}K$ 在基本域 $\mathcal{P}(B)$ 中的体积鸽笼原理建立严格不等式情形，再对紧致集取缩放族 $(1+\varepsilon)K$ 并利用格的离散有限性取 $\varepsilon\to 0^+$ 得到紧致等号情形）直接调用卷三·第 11 章（定理 11.22，含无界开/严格与紧致等号两种情形）。在本章后续的格最短向量与逐次极小值估计中，仅需将定理分别特化于中心对称 $\ell_\infty$ 闭超立方体 $[-r,r]^n$（推论 20.3）与 $\ell_2$ 欧氏闭球 $\overline{B}_2(0,R)$（习题 20.2）。 $\blacksquare$

> [!IMPORTANT] 推论 20.3（Minkowski 第一定理）
> 对任意 $n$ 维满秩格 $\Lambda\subset{\mathbb{R}}^n$，最短非零格向量长度满足
>
> $$
> \lambda_1(\Lambda) \le \sqrt{n}\,\det(\Lambda)^{1/n}. \tag{20.1}
> $$

**证明.** 对任意 $\varepsilon>0$，取原点对称闭超立方体 $K_\varepsilon \coloneqq [-r, r]^n$，其中 $r \coloneqq \det(\Lambda)^{1/n} + \varepsilon$。显然 $\operatorname{Vol}(K_\varepsilon) = (2r)^n > 2^n\det(\Lambda)$。由定理 20.2，$K_\varepsilon$ 含非零格向量 $v\in\Lambda\setminus\{0\}$，其满足 $\|v\|_\infty \le r$，从而欧氏范数 $\|v\|_2 \le \sqrt{n}\|v\|_\infty \le \sqrt{n}\bigl(\det(\Lambda)^{1/n}+\varepsilon\bigr)$。因格离散且闭球内仅有有限个格点，令 $\varepsilon\to 0^+$ 即得 (20.1)。（若改取欧氏闭球 $B_2(0, R)$，由球体积公式 $\operatorname{Vol}(B_2(0,R))=\frac{\pi^{n/2}}{\Gamma(n/2+1)}R^n$ 还可将常数收紧至 $\sqrt{\frac{2n}{\pi e}}(1+o(1))\det(\Lambda)^{1/n}$。） $\blacksquare$

在算法层面，刻画一组基 $B=[b_1,\dots,b_n]$ 的“倾斜程度”与格最短向量下界的核心工具是 Gram–Schmidt 正交化。

> [!IMPORTANT] 命题 20.4（Gram–Schmidt 正交残量与最短向量下界）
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
> \lambda_1(\Lambda) \ge \min_{1\le i\le n} \|b_i^*\|_2. \tag{20.2}
> $$

**证明.** (1) 将定义写作矩阵分解 $B = B^* M^\top$，其中 $B^*=[b_1^*,\dots,b_n^*]$ 各列两两正交，$M$ 为对角线全 $1$ 的下三角矩阵（$\det M = 1$）。于是 $\det(\Lambda)^2 = \det(B^\top B) = \det\bigl((B^*)^\top B^*\bigr) = \prod_{i=1}^n \|b_i^*\|_2^2$。

(2) 任取非零格向量 $v = \sum_{i=1}^n z_i b_i$（$z_i\in{\mathbb{Z}}$ 不全为零），设 $k \coloneqq \max\{i : z_i\neq 0\}$ 为最后一个非零系数下标，故 $|z_k|\ge 1$。考虑 $v$ 在单位向量 $b_k^*/\|b_k^*\|_2$ 方向上的正交投影：由于 $b_k^*$ 正交于前 $k-1$ 个向量张成的空间 $\operatorname{span}(b_1,\dots,b_{k-1})$，且 $\langle b_k, b_k^*\rangle = \|b_k^*\|_2^2$，由 Cauchy–Schwarz 不等式得

$$
\|v\|_2 \ge \frac{|\langle v, b_k^*\rangle|}{\|b_k^*\|_2}
  = \frac{|z_k|\,\|b_k^*\|_2^2}{\|b_k^*\|_2}
  = |z_k|\,\|b_k^*\|_2 \ge \|b_k^*\|_2 \ge \min_{1\le i\le n}\|b_i^*\|_2,
$$

对所有 $v\in\Lambda\setminus\{0\}$ 取最小即证 (20.2)。 $\blacksquare$

#### 例 20.5（Babai 最近平面法与基顺序的几何敏感性）

给定基 $B=[b_1,\dots,b_n]$ 与目标点 $y\in{\mathbb{R}}^n$，**Babai 最近平面法**从 $i=n$ 逆序降至 $1$，令 $c_i \coloneqq \bigl\lfloor\langle y, b_i^*\rangle / \|b_i^*\|_2^2\bigr\rceil$ 并更新 $y \gets y - c_i b_i$，输出格点 $\sum c_i b_i$（残差满足落在正交砖块 $\sum [-\frac12,\frac12] b_i^*$ 内，误差至多 $\frac12\sqrt{\sum \|b_i^*\|_2^2}$）。考察平面基 $b_1=(2,0), b_2=(1,2)$ 与目标 $y=(0.9, 0.9)$：正交残量 $b_1^*=(2,0), b_2^*=(0,2)$，沿 $b_2^*$ 投影 $0.9/2=0.45\mapsto 0$，沿 $b_1^*$ 投影 $0.45\mapsto 0$，返回原点 $(0,0)$（距离平方 $1.62$）。但格点 $b_2=(1,2)$ 到 $y$ 的距离平方仅为 $0.1^2+1.1^2=1.22 < 1.62$。事实上对整段目标 $(t,t)$（$5/6 < t < 1$），该基序下的最近平面法均会漏掉真正最近点 $(1,2)$；而一旦交换基顺序为 $(b_2, b_1)$，正交残量变为 $(1,2)$ 与 $(8/5,-4/5)$，两步舍入分别得 $0.225\mapsto 0$ 与 $0.54\mapsto 1$，立刻命中精确最近点 $(1,2)$。这说明高效格算法离不开先将基约简至正交残量均衡的良好状态。

## 20.2 LLL 格基约简、近似因子与多项式终止性

从命题 20.4 立即可见：若能让所有正交残量 $\|b_i^*\|_2$ 不随下标剧烈萎缩，首个基向量 $b_1=b_1^*$ 就会自动逼近下界 $\min_i\|b_i^*\|_2\le \lambda_1(\Lambda)$。这正是 Lenstra–Lenstra–Lov\'asz（LLL）约简的核心设计。

> [!NOTE] 定义 20.6（$\delta$-LLL 约简基与 Lov\'asz 条件）
> 固定松弛参数 $\delta\in(1/4, 1)$（经典取 $\delta=3/4$）。称满秩格 $\Lambda$ 的有序基 $B=[b_1,\dots,b_n]$ 为**$\delta$-LLL 约简基**，若其 Gram–Schmidt 分解满足以下两条性质：
>
> 1. **尺寸约简**（Size-reduced）：对一切 $1\le j < i\le n$，均有 $|\mu_{i,j}| \le \frac{1}{2}$。
> 2. **Lov\'asz 条件**：对一切 $2\le i\le n$，在 $\operatorname{span}(b_1,\dots,b_{i-2})^\perp$ 中的二维投影满足
>
> $$
> \delta \|b_{i-1}^*\|_2^2 \le \|\mu_{i,i-1} b_{i-1}^* + b_i^*\|_2^2
>     = \mu_{i,i-1}^2 \|b_{i-1}^*\|_2^2 + \|b_i^*\|_2^2. \tag{20.3}
> $$

> [!IMPORTANT] 定理 20.7（LLL 约简基的 $2^{(n-1)/2}$ 近似界与 Hermite 因子）
> 设 $B=[b_1,\dots,b_n]$ 为格 $\Lambda$ 的 $\delta$-LLL 约简基，记 $\alpha \coloneqq (\delta - 1/4)^{-1} > 1$（当 $\delta=3/4$ 时 $\alpha=2$）。则：
>
> 1. 对所有 $2\le i\le n$ 成立 $\|b_i^*\|_2^2 \ge \alpha^{-1}\|b_{i-1}^*\|_2^2$；
> 2. 首向量满足 $\mathrm{SVP}$ 近似界 $\|b_1\|_2 \le \alpha^{(n-1)/2}\lambda_1(\Lambda)$（$\delta=3/4$ 时为 $2^{(n-1)/2}\lambda_1(\Lambda)$）；
> 3. 首向量同时满足 Hermite 体积界 $\|b_1\|_2 \le \alpha^{(n-1)/4}\det(\Lambda)^{1/n}$（$\delta=3/4$ 时为 $2^{(n-1)/4}\det(\Lambda)^{1/n}$）。

**证明.** (1) 结合尺寸约简条件 $|\mu_{i,i-1}|\le 1/2$ 与 Lov\'asz 条件 (20.3)，直接移项得

$$
\|b_i^*\|_2^2 \ge (\delta - \mu_{i,i-1}^2)\|b_{i-1}^*\|_2^2
  \ge \Bigl(\delta - \frac{1}{4}\Bigr)\|b_{i-1}^*\|_2^2
  = \alpha^{-1}\|b_{i-1}^*\|_2^2.
$$

(2) 反复迭代 (1) 并利用 $b_1^*=b_1$，对每个 $i\in\{1,\dots,n\}$ 均有 $\|b_i^*\|_2 \ge \alpha^{-(i-1)/2}\|b_1\|_2 \ge \alpha^{-(n-1)/2}\|b_1\|_2$。对 $i$ 取最小值并代入命题 20.4 的下界 (20.2)，立即得到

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

**LLL 算法流程**：输入整基 $B=[b_1,\dots,b_n]\in{\mathbb{Z}}^{n\times n}$，反复执行两步直至停止：(a) **尺寸约简步**：对 $i=2,\dots,n$ 及逆序 $j=i-1,\dots,1$，令 $b_i \gets b_i - \lfloor\mu_{i,j}\rceil b_j$（强制所有 $|\mu_{i,j}|\le 1/2$）；(b) **Lov\'asz 交换步**：若存在下标 $i\in\{2,\dots,n\}$ 违背 (20.3)，即 $\|b_i^* + \mu_{i,i-1} b_{i-1}^*\|_2^2 < \delta\|b_{i-1}^*\|_2^2$，则交换 $b_{i-1}\leftrightarrow b_i$ 并重新更新 Gram–Schmidt 正交化，重复 (a)；否则输出当前基。

> [!IMPORTANT] 定理 20.8（LLL 算法的正确性与势能几何衰减多项式终止性）
> 设输入为满秩整基 $B^{(0)}=[b_1^{(0)},\dots,b_n^{(0)}]\in{\mathbb{Z}}^{n\times n}$，记 $M \coloneqq \max_{1\le i\le n}\|b_i^{(0)}\|_2$，固定 $\delta\in(1/4, 1)$。则 LLL 算法必在至多
>
> $$
> S \le \frac{n(n+1)}{\log_2(1/\delta)}\log_2 M = O(n^2 \log M) \tag{20.4}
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

设共发生 $S\ge 0$ 次交换，对每次交换累乘上述衰减界即得 $1 \le D(B^{(S)}) \le (\sqrt{\delta})^S D(B^{(0)}) \le \delta^{S/2} M^{n(n+1)/2}$，两边取对数立得 (20.4)。配合整系数 Gram 行列式分数表示（防有理数位长膨胀），每步算术位长亦受输入多项式控制，故 LLL 为严格多项式时间算法。 $\blacksquare$

#### 例 20.9（LLL 求解低密度子集和（背包）密码）

给定公开正整数权重 $a_1,\dots,a_n$ 与目标和 $S = \sum_{i=1}^n a_i x_i$（$x_i\in\{0,1\}$ 为待求秘密比特）。若密度 $d \coloneqq n/\log_2(\max_i a_i)$ 较低（如 Merkle–Hellman 背包密码），可构造 $(n+1)$ 维整格基矩阵

$$
B = \begin{pmatrix}
    2 I_n & -\mathbf{1}_n \\
    K a^\top & -K S
  \end{pmatrix} \in {\mathbb{Z}}^{(n+1)\times (n+1)},
$$

其中 $K$ 为大罚权重（如 $K > \sqrt{n}$）。令整数系数向量 $z \coloneqq (x_1,\dots,x_n, 1)^\top$，则目标格向量为 $v \coloneqq Bz = (2x_1-1,\dots,2x_n-1, 0)^\top$，其欧氏长度仅为 $\|v\|_2 = \sqrt{n}$，在末维为零的短向量中明显短于其他格向量。当密度足够低（例如 $d < 0.94$）时，$v$ 以极高概率成为格的最短向量之一，运行 LLL 约简后只需扫描约简基中末位为 $0$ 且前 $n$ 位全为 $\pm 1$ 的短列，即可直接读出全部秘密比特 $x_i = (v_i+1)/2$（见第 20.4 节实测）。

## 20.3 LWE、全同态加密、多元后量子版图与高级密码原语

虽然 LLL 能以 $2^{(n-1)/2}$ 近似因子破解低维或极端结构化格，但在数百维一般格上寻找多项式近似因子 $\gamma=\operatorname{poly}(n)$ 的短向量仍被广泛认为对经典与量子计算机均是指数困难。连接最坏格难题与现代后量子密码的桥梁是对偶格高斯平滑理论与带误差学习问题。

> [!NOTE] 定义 20.10（对偶格与高斯平滑参数）
> 对满秩格 $\Lambda = \mathcal{L}(B)\subset{\mathbb{R}}^n$，定义其**对偶格**（dual lattice）为
>
> $$
> \Lambda^* \coloneqq \bigl\{y\in{\mathbb{R}}^n : \langle y, x\rangle\in{\mathbb{Z}},\ \forall x\in\Lambda\bigr\} = \mathcal{L}(B^{-\top}),
> $$
>
> 满足 $(\Lambda^*)^*=\Lambda$ 与 $\det(\Lambda^*)=\det(\Lambda)^{-1}$。对尺度 $s>0$，定义高斯函数 $\rho_s(x)\coloneqq\exp(-\pi\|x\|_2^2/s^2)$ 及可数集合之和 $\rho_s(A)\coloneqq\sum_{x\in A}\rho_s(x)$。给定容差 $\varepsilon>0$，定义格 $\Lambda$ 的**高斯平滑参数**为
>
> $$
> \eta_\varepsilon(\Lambda) \coloneqq \min\bigl\{s > 0 : \rho_{1/s}(\Lambda^*\setminus\{0\}) \le \varepsilon\bigr\}.
> $$

平滑参数的深刻几何意义源自 Poisson 求和公式。下面的命题说明：一旦高斯宽度跨越 $\eta_\varepsilon(\Lambda)$，离散格上任意陪集的高斯总质量便几乎与位移 $c$ 无关。

> [!IMPORTANT] 命题 20.11（平滑参数下的陪集高斯平坦性）
> 设 $\Lambda\subset{\mathbb{R}}^n$ 为满秩格，$\varepsilon\in(0,1)$，$s\ge \eta_\varepsilon(\Lambda)$。则对任意平移中心 $c\in{\mathbb{R}}^n$，陪集高斯质量 $\rho_s(c+\Lambda)\coloneqq\sum_{x\in c+\Lambda}\rho_s(x)$ 满足
>
> $$
> \frac{s^n}{\det(\Lambda)}(1-\varepsilon)
>   \le \rho_s(c+\Lambda)
>   \le \frac{s^n}{\det(\Lambda)}(1+\varepsilon). \tag{20.5}
> $$
>
> 因而从连续高斯 $D_s$ 采样并模 $\Lambda$ 归约到基本域 $\mathcal{P}(B)$ 时，所得分布与 $\mathcal{P}(B)$ 上均匀分布的统计距离至多为 $\varepsilon/2$。

**证明.** 对平移高斯函数 $f(x)\coloneqq\rho_s(x+c)=\exp(-\pi\|x+c\|_2^2/s^2)$，其 Fourier 变换为 $\widehat{f}(y)=s^n e^{2\pi i\langle c, y\rangle}\rho_{1/s}(y)$。在满秩格 $\Lambda$ 与对偶格 $\Lambda^*$ 上应用 Poisson 求和公式 $\sum_{x\in\Lambda} f(x) = \det(\Lambda)^{-1}\sum_{y\in\Lambda^*}\widehat{f}(y)$，将 $y=0$ 项（贡献 $1$）分离出来得

$$
\rho_s(c+\Lambda)
  = \frac{s^n}{\det(\Lambda)}\Bigl(1 + \sum_{y\in\Lambda^*\setminus\{0\}} e^{2\pi i\langle c, y\rangle}\rho_{1/s}(y)\Bigr).
$$

由三角不等式与 $s\ge\eta_\varepsilon(\Lambda)$ 的定义，余项绝对值至多为 $\sum_{y\in\Lambda^*\setminus\{0\}}\rho_{1/s}(y)=\rho_{1/s}(\Lambda^*\setminus\{0\})\le \varepsilon$，立得 (20.5)。进一步，模 $\Lambda$ 归约后的概率密度恰为 $p(c)=\rho_s(c+\Lambda)/s^n$，它与均匀密度 $\det(\Lambda)^{-1}$ 的逐点相对偏差不超过 $\varepsilon$，积分即得总变差（统计距离）$\frac12\int_{\mathcal{P}(B)}|p(c)-\det(\Lambda)^{-1}|\,\mathrm{d} c\le \varepsilon/2$。经典几何界同时给出 $\eta_{2^{-n}}(\Lambda)\le \sqrt{n}/\lambda_1(\Lambda^*)$。 $\blacksquare$

> [!NOTE] 定义 20.12（带误差学习（LWE）与 Ring-LWE 问题）
> 固定维度 $n$、模数 $q\ge 2$ 及 ${\mathbb{Z}}$ 上的小误差分布 $\chi$（如离散高斯分布 $D_{{\mathbb{Z}},\alpha q}$）。固定秘密 $s\in{\mathbb{Z}}_q^n$，定义 **LWE 分布** $A_{s,\chi}$：均匀随机抽 $a\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$，独立抽 $e\leftarrow\chi$，输出样本 $(a,\, b \coloneqq \langle a, s\rangle + e\bmod q)\in{\mathbb{Z}}_q^n\times{\mathbb{Z}}_q$。
>
> 1. **搜索 LWE**（Search-LWE）：给定多项式个来自 $A_{s,\chi}$ 的独立样本，求秘密 $s$。
> 2. **判别 LWE**（Decision-LWE）：这是一个**判别问题**——区分给定的样本流来自 $A_{s,\chi}$（$s\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$）还是来自 ${\mathbb{Z}}_q^n\times{\mathbb{Z}}_q$ 上的真正均匀分布。
> 3. **环 LWE**（Ring-LWE）：在分圆商环 $R_q \coloneqq {\mathbb{Z}}_q[X]/(X^n+1)$（$n=2^k$）上取 $s\in R_q$，样本为 $(a, a\cdot s + e)\in R_q\times R_q$。借第 17 章负包裹 NTT，单次环乘仅需 $O(n\log n)$ 运算并将公钥尺寸缩小 $n$ 倍，但其等价线性矩阵具有反循环相关性，安全性依托理想格上的结构化难题。

LWE 之所以成为后量子密码标准（如 ML-KEM 与 ML-DSA）的基石，源于其罕见的**最坏情形到平均情形归约**：当高斯误差率 $\alpha q \ge 2\sqrt{n}$ 时，存在从高维格最坏情形问题 $\mathrm{GapSVP}_{\tilde{O}(n/\alpha)}$ 与 $\mathrm{SIVP}_{\tilde{O}(n/\alpha)}$ 到平均情形 $\mathrm{LWE}_{n,q,\chi}$ 的**Regev 量子归约**（通过维护对偶格 $\Lambda$ 上不断缩小的离散高斯样本，每轮把 LWE 求解器转化为对偶格 $\Lambda^*$ 的有界距离译码器，再用量子 Fourier 变换将叠加态样本尺度从 $r$ 压至 $r/2$，借平滑参数保证分布近乎理想）；当模数 $q$ 取较大值时，还存在纯经典的归约消除量子步骤。

基于判别 LWE，构造 IND-CPA 安全公钥加密极其简洁，且解密正确性与语义安全均可完全严格证明。

> [!IMPORTANT] 定理 20.13（Regev LWE 公钥加密的噪声界与 IND-CPA 归约）
> 选定参数 $(n, q, m, \chi)$，满足 $m \ge (n+1)\log_2 q + 2\lambda$。体制如下：
>
> - **密钥生成**：抽取秘密 $s\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$，采样 $m$ 个 LWE 样本拼成公钥矩阵 $A \coloneqq \binom{\bar{A}}{b^\top}\in{\mathbb{Z}}_q^{(n+1)\times m}$，其中 $b^\top = s^\top\bar{A} + e^\top\pmod q$（记 $t \coloneqq (-s^\top, 1)^\top\in{\mathbb{Z}}_q^{n+1}$，则 $t^\top A = e^\top\pmod q$）。
> - **加密比特 $\mu\in\{0,1\}$**：均匀抽取二元向量 $x\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^m$，输出密文 $c \coloneqq A x + \bigl(0,\dots,0,\mu\lfloor q/2\rfloor\bigr)^\top\in{\mathbb{Z}}_q^{n+1}$。
> - **解密**：计算 $v \coloneqq t^\top c \bmod q$；若 $v$ 到 $0$ 的模 $q$ 圆周距离 $\|v\|_q \coloneqq \min_{k\in{\mathbb{Z}}}|v-kq| < q/4$ 则输出 $0$，否则输出 $1$。
>
> 则：(1) 只要累积噪声满足 $|\langle e, x\rangle| < \lfloor q/2\rfloor / 2$（偶 $q$ 即 $|\langle e, x\rangle| < q/4$），解密 $100\%$ 正确；(2) 若判别 $\mathrm{LWE}_{n,q,\chi,m}$ 困难，则该方案满足 IND-CPA 安全性。

**证明.** (1) **正确性与噪声界**：直接展开解密内积：

$$
t^\top c \equiv t^\top A x + \mu\lfloor q/2\rfloor
  \equiv \langle e, x\rangle + \mu\lfloor q/2\rfloor \pmod q.
$$

当 $\mu=0$ 时，因 $|\langle e, x\rangle|<\lfloor q/2\rfloor/2\le q/4$，圆周距离 $\|v\|_q = |\langle e, x\rangle| < q/4$，正确输出 $0$；当 $\mu=1$ 时，由圆周三角不等式得整数 $\|v\|_q \ge \|\lfloor q/2\rfloor\|_q - |\langle e,x\rangle| = \lfloor q/2\rfloor - |\langle e,x\rangle| > \lfloor q/2\rfloor/2$，从而必有 $\|v\|_q \ge \lfloor\lfloor q/2\rfloor/2\rfloor + 1 = \lfloor q/4\rfloor + 1 > q/4$，正确输出 $1$。

(2) **IND-CPA 两步混合归约**：只需证明 $(A, \mathrm{Enc}_A(0))$ 与 $(A, \mathrm{Enc}_A(1))$ 计算不可区分（公钥方案中敌手可自行生成加密，语义安全等价于 IND-CPA）。

- **混合 $H_0 \to H_1$（替换公钥为均匀随机矩阵）**：将真实 LWE 公钥 $A=\binom{\bar{A}}{s^\top\bar{A}+e^\top}$ 替换为均匀随机矩阵 $A^*\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^{(n+1)\times m}$。任何以不可忽略优势区分 $H_0$ 与 $H_1$ 的敌手直接构成判别 $\mathrm{LWE}_{n,q,\chi,m}$ 的区分器。
- **混合 $H_1$ 的统计隐藏（剩余哈希引理）**：在 $H_1$ 中，$A^*$ 均匀随机于 ${\mathbb{Z}}_q^{(n+1)\times m}$，而 $x\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^m$ 具有 $m$ 比特最小熵。映射族 $\{x\mapsto A^* x\bmod q\}$ 是 ${\mathbb{Z}}_q^{n+1}$ 上的通用哈希族；因 $2^m \ge q^{n+1}\cdot 2^{2\lambda}$，由剩余哈希引理（Leftover Hash Lemma），联合分布 $(A^*, A^* x\bmod q)$ 与 ${\mathbb{Z}}_q^{(n+1)\times m}\times{\mathbb{Z}}_q^{n+1}$ 上的真均匀分布 $(A^*, u)$ 的统计距离至多 $\frac{1}{2}\sqrt{q^{n+1}/2^m} \le 2^{-\lambda-1}$。在真均匀向量 $u$ 上加常数偏置 $(0,\dots,\mu\lfloor q/2\rfloor)^\top$ 分布完全不变，故无论 $\mu=0$ 或 $1$，挑战密文均与均匀分布统计不可区分。

联立两步即证方案 IND-CPA 安全。 $\blacksquare$

观察 Regev 密文：$c_1+c_2$ 的噪声仅线性相加 $e_1+e_2$，天然支持**同态加法**。但在 BGV/BFV 等第二代方案中，直接把密文视作关于 $s$ 的一次多项式相乘，既导致噪声呈乘积级增长（$d$ 层乘法最坏达 $B^{2^d}$），又把秘密向量维度从 $s$ 膨胀至 $s\otimes s$，必须引入密钥切换（重线性化）与模数切换。第三代 **GSW 全同态加密**借助二进制小工具矩阵，把明文编码为密文矩阵的近似特征值，同时消除了密钥膨胀与对称噪声增长。

> [!IMPORTANT] 定理 20.14（GSW 矩阵同态加密与不对称乘法噪声界）
> 令 $\ell \coloneqq \lceil\log_2 q\rceil$，$N \coloneqq (n+1)\ell$。定义**二进制小工具矩阵** $G \coloneqq I_{n+1}\otimes (1, 2, 4, \dots, 2^{\ell-1})\in{\mathbb{Z}}_q^{(n+1)\times N}$，以及确定性比特分解逆算子 $G^{-1}:{\mathbb{Z}}_q^{(n+1)\times N}\to\{0,1\}^{N\times N}$，其将矩阵每个元素展成 $\ell$ 位二进制列向量，恒满足 $G\cdot G^{-1}(M) \equiv M\pmod q$。设秘密向量 $t=(-s^\top, 1)^\top$ 与公钥矩阵 $\bar{A}\in{\mathbb{Z}}_q^{(n+1)\times m}$ 满足 $t^\top\bar{A} = e_0^\top\pmod q$。加密比特 $\mu\in\{0,1\}$ 时，随机抽 $R\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^{m\times N}$，输出密文矩阵
>
> $$
> C \coloneqq \mu G + \bar{A} R \pmod q \in {\mathbb{Z}}_q^{(n+1)\times N},
> $$
>
> 其满足近似左特征方程 $t^\top C \equiv \mu\, t^\top G + e_C^\top \pmod q$（其中初始噪声 $e_C^\top \coloneqq e_0^\top R$）。对两份密文 $C_1, C_2$（对应明文 $\mu_1,\mu_2\in\{0,1\}$ 与噪声 $e_1, e_2$），定义同态加法 $C_+ \coloneqq C_1+C_2\pmod q$、同态乘法 $C_\times \coloneqq C_1\cdot G^{-1}(C_2)\pmod q$ 及同态 $\mathrm{NAND}$ 门 $C_{\mathrm{NAND}} \coloneqq G - C_1\cdot G^{-1}(C_2)\pmod q$。则：
>
> 1. $C_+$ 加密 $\mu_1+\mu_2$，噪声 $e_+ = e_1+e_2$；$C_\times$ 加密 $\mu_1\mu_2$，噪声满足
>
> $$
> e_\times^\top = \mu_1 e_2^\top + e_1^\top G^{-1}(C_2),
>     \qquad
>     \|e_\times\|_\infty \le |\mu_1|\,\|e_2\|_\infty + N\,\|e_1\|_\infty. \tag{20.6}
> $$
> 2. 沿右结合链 $C^{(d)} \coloneqq C_{\mathrm{fresh},d}\cdot G^{-1}(C^{(d-1)})$ 连续执行 $d$ 次二元比特乘法，噪声增长仅随深度*线性累加*：$\|e^{(d)}\|_\infty \le (d N + 1) B_{\mathrm{fresh}}$（其中 $B_{\mathrm{fresh}}$ 为新鲜密文噪声上界），从而避免 $B^{2^d}$ 双指数增长。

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

由于 $G^{-1}(C_2)\in\{0,1\}^{N\times N}$ 每个矩阵元皆为 $0$ 或 $1$，其任意一列与 $e_1^\top$ 的内积绝对值至多 $N\|e_1\|_\infty$。结合三角不等式立得 (20.6)。对于 $\mathrm{NAND}$ 门，$t^\top(G-C_\times) \equiv (1-\mu_1\mu_2)t^\top G - e_\times^\top\pmod q$，噪声范数界与 $C_\times$ 完全相同。解密时取 $C$ 末块中对应 $2^k$（$k\coloneqq\lfloor\log_2 q\rfloor-1$，故 $0\le k\le \ell-1$ 且 $q/4<2^k\le q/2$；当 $q=2^\ell$ 时即末列 $2^{\ell-1}=q/2$）的那一列 $c^*$，因 $t_{n+1}=1$ 有 $t^\top c^*\equiv \mu\cdot 2^k + (e_C)_*\pmod q$，且 $\|2^k\|_q=2^k$；只要 $\|e_C\|_\infty < 2^{k-1}$（当 $q=2^\ell$ 时即 $\|e_C\|_\infty<q/4$），由圆周三角不等式比较圆周距离 $\|t^\top c^*\|_q$ 与 $2^{k-1}$ 即可精确读出 $\mu$。

(2) 在右结合乘法链中，每次放在左操作数位置的均为新鲜密文 $C_{\mathrm{fresh},j}$（$\mu_j\in\{0,1\}$ 且 $\|e_{\mathrm{fresh},j}\|_\infty\le B_{\mathrm{fresh}}$），因此由 (20.6) 得递推

$$
\|e^{(j)}\|_\infty \le |\mu_j|\,\|e^{(j-1)}\|_\infty + N B_{\mathrm{fresh}}
  \le \|e^{(j-1)}\|_\infty + N B_{\mathrm{fresh}},
$$

归纳即得 $\|e^{(d)}\|_\infty \le (d N + 1) B_{\mathrm{fresh}}$。 $\blacksquare$

若待求值电路深度超过预设的分层噪声预算，则需借助 Gentry **自举技术**（bootstrapping）：在公钥中额外附上私钥比特的加密副本（循环安全假设），每当密文噪声逼近 $q/4$ 之前，在密文域内同态执行该方案自身的**解密电路**（例如把浅层解密电路由 Barrington 定理译为多项式长度置换矩阵右结合连乘，利用定理 20.14(2) 仅耗多项式噪声），即可将老密文刷新为保持同一明文、噪声重回初始小界的新鲜密文，实现无界深度全同态计算。



**表 20.1：主流格密码与全同态加密范式对照**



| 方案 | 代数载体 | 乘法噪声增长 | 密钥膨胀 |
| --- | --- | --- | --- |
| Regev LWE | ${\mathbb{Z}}_q^{n+1}$ | 仅支持加法 | 无 |
| BGV / BFV | $R_q={\mathbb{Z}}_q[X]/(X^n+1)$ | 乘积（需模切换） | 需重线性化 |
| GSW FHE | ${\mathbb{Z}}_q^{(n+1)\times N}$ 小工具 | 不对称准线性 | 无（特征值） |

欧氏格（LWE / Module-LWE）虽已成为后量子密钥封装（ML-KEM）与数字签名（ML-DSA）的主力基石，但为防范单一数学结构出现意外算法突破，后量子密码学在格之外同时发展了三条相互独立的数学路线，构筑了多元化抗量子安全版图。

> [!IMPORTANT] 命题 20.15（格之外的后量子密码三大技术路线）
> 1. **基于编码的密码（McEliece 与二元 Goppa 码）**：安全性依托一般随机二元线性码的**伴随式译码问题**（Syndrome Decoding，已知 $\mathsf{NP}$-完全，衔接第 18 章）。Classic McEliece 体制的私钥包含一个可高效纠正 $t$ 个错误的不可约二元 Goppa 码生成矩阵 $G\in\mathbb{F}_2^{k\times n}$、随机可逆矩阵 $S\in\mathrm{GL}_k(\mathbb{F}_2)$ 与随机 $n\times n$ 置换矩阵 $P$；公钥为隐藏代数结构的伪装矩阵 $G_{\mathrm{pub}}\coloneqq SGP$。加密明文 $m\in\mathbb{F}_2^k$ 时，随机采样 Hamming 重量恰为 $t$ 的错误向量 $e\in\mathbb{F}_2^n$，输出密文 $c \coloneqq m G_{\mathrm{pub}} \oplus e$。解密时先右乘 $P^{-1}$ 得
>
> $$
> c P^{-1} = (m S) G \oplus e P^{-1}.
> $$
>
>   因置换保持重量 $\mathrm{wt}(e P^{-1})=t$，调用 Goppa 代数译码器唯一还原 $mS$，再右乘 $S^{-1}$ 恢复 $m$。该体制加解密极快且历经长期密码分析高度稳健，主要代价是公钥矩阵尺寸达数百千字节量级。
> 2. **基于哈希的签名（Lamport、Merkle 树与 SPHINCS+）**：完全不依赖格、编码或数论代数假设，仅建立在抗碰撞/抗原像哈希函数（第 19 章最小对称原语）之上，因而具备极强抗量子保守安全性：
>
> - *Lamport 一次性签名（OTS）*：对 $b$ 位消息摘要，私钥为 $2b$ 个独立随机串 $(x_{i,0}, x_{i,1})$，公钥为哈希像 $(y_{i,0}, y_{i,1})\coloneqq(H(x_{i,0}), H(x_{i,1}))$；签名位串 $m=(m_1,\dots,m_b)$ 时揭露半数原像 $(x_{1,m_1},\dots,x_{b,m_b})$，验证者逐位比对哈希值。单向性直接保证单次使用不可伪造（Winternitz OTS 进一步以长度 $w$ 的哈希链显著缩短签名）。
> - *Merkle 认证树*：把 $2^h$ 个独立 OTS 公钥作为叶节点构建深度 $h$ 的二叉树哈希，以单一根哈希作为长期公钥；每次签名附带所用 OTS 公钥与长 $h$ 的兄弟哈希认证路径，但须严格维护叶索引状态以防重用。
> - *无状态超树（SPHINCS+ / SLH-DSA）*：将多层 Merkle 树嵌套为总叶数逾 $2^{60}$ 的虚拟超树，并在最底层配备少量次签名（FORS）；每次签名由消息与私钥经伪随机函数确定性选出一片随机叶，碰撞概率可忽略，从而彻底摆脱状态同步隐患并成为标准化后量子无状态哈希签名方案。
> 3. **基于同源的密码概览**（Isogeny-based Cryptography）：依托有限域 $\mathbb{F}_{p^2}$ 上**超奇异椭圆曲线**（衔卷三·第 18 章）之间低次有理同态——**同源映射**（isogeny）——所构成的 Ramanujan 扩图（第 6 章）上的寻路困难性。同源体制以极短密钥与密文尺寸著称；早期在协议中公开特定挠点像的密钥交换方案（SIDH / SIKE）已于 2022 年被 Castryck–Decru 等人借助高维阿贝尔簇中的 Kani 定理在经典多项式时间内攻破，当代研究遂转向不泄露挠点辅助信息的无挠点协议（例如利用四元数代数理想与 Deuring 对应构造的极短签名方案 SQIsign）。



**表 20.2：后量子密码四大技术路线核心特征对照**



| 路线 | 核心困难问题 | 尺寸特征 | 代表方案 |
| --- | --- | --- | --- |
| 格密码 | LWE / Module-SVP | 均衡紧凑 | ML-KEM, ML-DSA |
| 编码密码 | 随机线性码译码 | 公钥大/密文极短 | Classic McEliece |
| 哈希签名 | 哈希原像/抗碰撞 | 公钥极短/签名较大 | SPHINCS+ |
| 同源密码 | 超奇异同源寻路 | 密钥与签名极短 | SQIsign |

在全同态加密实现“密文域任意计算”之后，当代密码学进一步向“细粒度访问控制与受控函数求值”拓展，构成了如下三级高级密码原语阶梯。

> [!NOTE] 定义 20.16（高级密码原语前沿：ABE、FE 与不可区分混淆（iO））
> 1. **基于属性的加密**（Attribute-Based Encryption, ABE）：在公钥加密基础上引入属性向量 $x$ 与布尔策略电路 $f$。密文 $c\gets\mathrm{Enc}(x, m)$ 绑定属性 $x$，主密钥持有者为不同用户按策略签发函数私钥 $sk_f$；用户能由 $sk_f$ 解密出明文 $m$ 当且仅当 $f(x)=1$，且满足**抗合谋性**（若干各自满足 $f_i(x)=0$ 的用户即便合并全部私钥也无法获得关于 $m$ 的任何信息）。结合格陷门抽样与类似定理 20.14 的同态矩阵求值，已在标准 LWE 假设下构造出支持任意多项式深度电路的 ABE。
> 2. **函数加密**（Functional Encryption, FE）：进一步泛化 ABE——持有函数私钥 $sk_f$ 的用户对密文 $c\gets\mathrm{Enc}(x)$ 执行解密后，精确且*仅*习得函数值 $f(x)$，而不泄露关于加密输入 $x$ 的其余任何信息（ABE 即条件输出函数 $f_{\mathrm{ABE}}(x,m)=m\cdot\mathbf{1}_{P(x)=1}$ 的特例）。紧致（succinct）多密钥函数加密已足以构造强大的程序混淆原语。
> 3. **不可区分混淆**（Indistinguishability Obfuscation, iO）：称概率多项式时间编译器 $\mathcal{O}$ 为不可区分混淆器，若对任意布尔电路 $C$，输出电路 $\mathcal{O}(C)$ 保持功能等价（$\forall x,\ \mathcal{O}(C)(x)=C(x)$）且规模多项式受控，同时对任意两个规模相同且*在全部输入上功能完全等价*的电路 $C_0, C_1$，混淆分布 $\mathcal{O}(C_0)$ 与 $\mathcal{O}(C_1)$ 计算不可区分。尽管更强的“虚拟黑盒混淆”（VBB）已被证明对一般电路不可能存在，iO 却被证实是功能完备的密码学枢纽原语（可系统导出公钥加密、函数加密、非交互零知识乃至复杂性类 $\mathsf{PPAD}$ 困难性）。Jain–Lin–Sahai 首次基于四项成熟标准假设（含 LWE、双线性配对与低次伪随机生成器）给出了 iO 的可证明构造；如何在纯后量子格假设下（摆脱配对）构造高效 iO 仍是当代密码学的核心前沿问题。

#### 例 20.17（噪声越过 $q/4$ 分界线的解密失败反例）

1. **圆周舍入越界**：取 $q=64$，两编码中心为 $0$ 与 $32$，安全界为 $q/4=16$。若连续将 $8$ 份均加密 $0$、单份噪声为 $+2$ 的密文相加，总噪声恰达 $16$，落在 $0$ 与 $32$ 的正中分界线上；再加第 $9$ 份（噪声 $18$）时，到 $32$ 的圆周距离仅为 $14 < 18$，解密器立即把明文 $0$ 误判为 $1$。
2. **二次乘积越界**：考虑奇模数 $q=257$ 的奇偶编码模型 $c(s)\equiv m+2e\pmod{257}$（取居中代表元于 $[-128,128]$ 内按奇偶读出 $m$）。两密文 $c_1(s)=5=1+2\cdot 2$ 与 $c_2(s)=-3=1+2(-2)$ 均加密 $1$；相乘得 $-15$（奇数，仍正确给出 $1\cdot 1=1$）；若再平方一次，真实整数为 $(-15)^2=225$，越过半模 $128$ 经模 $257$ 居中折回为 $225-257=-32$——减去奇数 $257$ 会直接翻转奇偶性，解密出错误的 $0$，此后即使刷新噪声也已无法挽回。

> [!WARNING] 格算法与同态加密的三类典型陷阱
> 1. **混淆实可逆与幺模整可逆**：对基矩阵右乘行列式为 $2$ 的整矩阵（如将某列乘 $2$）虽不改变实张成空间 ${\mathbb{R}}^n$，却使基本体积翻倍并丢失原格一半陪集；一切格基变换必须严格限于 $\mathrm{GL}_n({\mathbb{Z}})$。
> 2. **忽视模 $q$ 圆周拓扑与噪声边界**：在模 $q=64$ 下收到 $61$ 时，普通整数距离 $|61-0|=61$ 极大，但圆周距离 $\|61\|_{64}=3$ 极小，解密必须采用圆周距离；此外，自举刷新只能在当前密文尚未越过 $q/4$ 边界前执行，已经越界的密文自举后只会保留翻转后的错误比特。
> 3. **将 Ring-LWE 直接等同于标准 LWE**：尽管 Ring-LWE 可借负包裹 NTT 加速，其展开矩阵的行间存在强代数耦合，不能仅由矩阵展开推出其安全性等价于一般 LWE，须明确建立在理想格困难假设之上。

## 20.4 算法镜像：Python LLL 格约简、背包破译与 LWE/GSW 同态噪声追踪

本节用 Python (NumPy，固定随机种子) 完整实现并验证本章两类核心算法：

1. 实现完整 $\delta=3/4$ LLL 格基约简算法，先在强倾斜 $4$ 维整基上验证行列式绝对值守恒、Lov\'asz 条件与首向量长度显著缩短；再构造例 20.9 的 $8$ 维低密度子集和背包实例，展示 LLL 直接抽出全部 $8$ 个秘密比特。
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

程序完整复现了本章全部几何与密码现象：LLL 将强倾斜 $4$ 维基的首向量从 $101.00$ 缩减至精确最短向量 $1.00$，并在 $8$ 维子集和背包格上一步精确抽取全部秘密比特 $[1,0,1,1,0,1,0,1]$；在模 $q=256$（分界 $q/4=64$）的 LWE 加法链中，噪声 $60<64$ 仍准确译为 $0$，而跨界至 $70>64$ 立刻翻转成 $1$；在模 $q=4096$（分界 $1024$）的 GSW 矩阵同态右结合深链乘法中，噪声无穷范数依次按 $5\to 47\to 81\to 104$ 近线性稳步增长（远低于 $1024$ 阈值），最终四连乘与 $\mathrm{NAND}$ 门全部零差错解密。

> [!NOTE] 多维视角与跨卷贯通：第五卷计算理论与现代密码的总汇合
> 至此，《超级计算理论》二十章由离散组合、逻辑极限、复杂度层级、量子计算一路抵达代数算法、纠错码、零知识证明与格密码，形成首尾闭环的完整知识网：
>
> 1. **卷内四章协同（第 17–20 章）**：第 17 章的有限域负包裹 NTT 为本章 Ring-LWE 与全同态加密提供 $O(n\log n)$ 环乘法算法；第 18 章的编码距离与有界译码思想在格中对应于最近向量（CVP）与 LWE 译码；第 19 章的 IND-CPA 混合归约与模拟证明框架则直接用于证明 Regev 与 GSW 的后量子语义安全。
> 2. **与第三卷、第六卷的跨卷对照**：格的 Gram 矩阵行列式与幺模等价源自卷三·第 1 章线性代数与卷三·第 5 章整环模论（并呼应卷三·第 11 章理想格与 Minkowski 界）；Gram–Schmidt 正交化与 QR 分解在卷六·第 2 章中允许任意连续正交变换，而格算法将其严格锁入离散群 $\mathrm{GL}_n({\mathbb{Z}})$，正因“离散整系数约束”，连续空间中平凡的正交化问题转化为计算困难的 SVP/CVP。
> 3. **前沿延展视野**：把本章 LWE/GSW 与第 19 章零知识证明融合，即催生基于格的后量子零知识证明与不可区分混淆（iO）前沿，连接起现代计算复杂性、代数几何与密码工程的前沿方向。

## 本章习题

1. **20.1** **[基础]**  设对角基 $B=\mathrm{diag}(2,3)$ 与剪切基 $B'=\begin{pmatrix}2 & 6\\ 0 & 3\end{pmatrix}$。证明二者生成同一二维格 $\Lambda$，求出其基本体积 $\det(\Lambda)$ 与最短非零向量长度 $\lambda_1(\Lambda)$；再证明对任意满秩整数格 $\Lambda\subseteq{\mathbb{Z}}^n$，最短非零向量必然存在（不会出现无限逼近下确界而取不到的情形）。
2. **20.2** **[基础]**  将定理 20.2（Minkowski 凸体定理）应用于二维欧氏闭圆盘 $B_2(0, R)$，证明任意二维满秩格 $\Lambda\subset{\mathbb{R}}^2$ 均满足 $\lambda_1(\Lambda)\le 2\sqrt{\det(\Lambda)/\pi}$；并与二维六角正三角格（基 $b_1=(1,0), b_2=(1/2, \sqrt{3}/2)$）的实际比值 $\lambda_1(\Lambda)/\sqrt{\det(\Lambda)}$ 比较。
3. **20.3** **[进阶]**  设模数 $q=64$，定义模 $q$ 圆周距离 $\|a\|_q \coloneqq \min_{k\in{\mathbb{Z}}}|a-kq|$。证明圆周距离满足三角不等式 $\|a+b\|_q \le \|a\|_q + \|b\|_q$；进而判断：当两份 LWE 密文各自的绝对噪声满足 $|e_1|, |e_2|\le 7$ 时，其和能否在最近中心译码下保证无误？若放宽至 $|e_1|,|e_2|\le 8$ 会发生什么？
4. **20.4** **[进阶]**  设满秩格 $\Lambda=\mathcal{L}(B)\subset{\mathbb{R}}^n$，证明其对偶格 $\Lambda^* = \mathcal{L}(B^{-\top})$ 且 $\det(\Lambda^*)=\det(\Lambda)^{-1}$；再直接由定义与 Cauchy–Schwarz 不等式证明转移下界 $\lambda_1(\Lambda)\cdot\lambda_n(\Lambda^*) \ge 1$（说明在 ${\mathbb{Z}}^n$ 上取等），并构造二维反例证明若将 $\lambda_n(\Lambda^*)$ 替换为 $\lambda_1(\Lambda^*)$ 则乘积 $\lambda_1(\Lambda)\cdot\lambda_1(\Lambda^*)$ 可任意趋近于 $0$。
5. **20.5** **[挑战]**  设 $B=[b_1,\dots,b_n]$ 为满秩格 $\Lambda$ 的 $\delta$-LLL 约简基（取 $\delta=3/4$）。在定理 20.7 的基础上进一步证明：(1) 对每个 $1\le j\le n$ 均有 $\|b_j\|_2^2 \le 2^{j-1}\|b_j^*\|_2^2$；(2) 正交缺陷满足 $\prod_{i=1}^n \|b_i\|_2 \le 2^{n(n-1)/4}\det(\Lambda)$；(3) 对全部逐次极小值成立 $\|b_j\|_2 \le 2^{(n-1)/2}\lambda_j(\Lambda)$（$1\le j\le n$）。
6. **20.6** **[编程]**  编写自包含 Python（NumPy）程序，在完整 LLL 约简基础上实现例 20.5 的 Babai 最近平面译码算法：构造下三角强倾斜三维整格基 $B=3\begin{pmatrix}1 & 0 & 0\\ 10 & 1 & 0\\ 101 & 10 & 1\end{pmatrix}$（列向量严重失衡，最短向量长仍为 $3$），在 $100$ 次随机实验（固定种子）中向随机格点叠加均方小扰动 $\eta\sim\mathrm{Unif}([-0.8, 0.8]^3)$，对比在原始倾斜基上直接运行 Babai 与先经 LLL 约简再运行 Babai 的精确格点恢复成功率。
