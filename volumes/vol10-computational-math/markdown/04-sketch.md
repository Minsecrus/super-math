# 第 4 章 随机数值线性代数（RandNLA）与张量分解

> [!TIP] 随机投影突破通信瓶颈与张量网络缓解维数灾难
> 当数据矩阵 $A\in{\mathbb{R}}^{m\times n}$ 庞大到只能驻留外存或分布式节点时，第 2 章的经典 Householder QR 与精确 SVD 因需要 $O(n)$ 趟矩阵扫描而受限于内存带宽；而面对 $d$ 维科学计算或量子多体问题，直接离散得到的 $d$ 阶张量拥有 $n^d$ 个条目（$n=10, d=20$ 即达 $10^{20}$），连存储本身都不可能完成。
>
> 这两重瓶颈的现代解法来自两条互补的几何途径：
>
> 1. **随机化数值线性代数**（RandNLA）：只需用极窄的随机测试矩阵 $\Omega$ 对 $A$ 作用 $1\sim 2$ 趟，即可高概率捕获 $A$ 的主导列空间，在极小投影矩阵上执行确定性分解；配合统计杠杆分数采样，连非均匀高相干数据与大规模核矩阵也能在亚线性代价下高精度逼近；
> 2. **低秩张量分解**：将高维张量分解为若干低阶因子或沿一维链条连接的**张量列车（Tensor Train）**核心，将 $O(n^d)$ 的指数存储压降至关于维数 $d$ 线性的 $O(d n r^2)$，并借由逐模态正交 SVD 给出可证明的全局截断误差界。

## 4.1 子空间嵌入、草图最小二乘与随机化 SVD

随机数值线性代数的第一块基石是降维保距映射：将高维子空间压缩至低维空间，同时以高概率几乎保持其中一切向量的欧氏长度。

> [!NOTE] 定义 4.1（随机草图、遗忘子空间嵌入与随机化 SVD）
> 1. **遗忘子空间嵌入**（OSE）：设 $\varepsilon\in(0,1)$。对独立于子空间选取的随机矩阵 $S\in{\mathbb{R}}^{s\times m}$（$s\ll m$），称其为对 $d$ 维子空间 $\mathcal{V}\subseteq{\mathbb{R}}^m$ 的 **$\varepsilon$-子空间嵌入**，若高概率同时对所有 $v\in\mathcal{V}$ 成立
>
> $$
> (1 - \varepsilon)\|v\|_2^2 \le \|S v\|_2^2 \le (1 + \varepsilon)\|v\|_2^2. \tag{4.1}
> $$
>
>   常见构造包括：(a) 独立高斯阵 $S_{ij}\sim\mathcal{N}(0, 1/s)$（$s = O(d/\varepsilon^2)$，乘法代价 $O(mns)=O(mnd/\varepsilon^2)$）；(b) **子采样随机 Hadamard/Fourier 变换（SRHT）** $S = \sqrt{\frac{m}{s}} R H D$（$D$ 为随机 $\pm 1$ 对角阵，$H$ 为正交快速变换，$R$ 为均匀行采样，代价 $O(mn\log s)$）；(c) 稀疏 CountSketch（每列仅 $1$ 个随机 $\pm 1$ 非零元，代价 $O(\operatorname{nnz}(A))$）。
> 2. **两阶段随机化 SVD**：给定 $A\in{\mathbb{R}}^{m\times n}$、目标秩 $k$ 与**过采样参数** $p\ge 2$（令 $\ell \coloneqq k+p \le \min(m,n)$）：
>
> - **阶段 A（随机值域探测）**：抽取测试阵 $\Omega\in{\mathbb{R}}^{n\times\ell}$，计算样本阵 $Y = A\Omega$（或带 $q$ 步**幂迭代**的 $(AA^T)^q A\Omega$），用 QR 求列正交阵 $Q\in{\mathbb{R}}^{m\times\ell}$，使 $\operatorname{range}(Y)\subseteq\operatorname{range}(Q)$（秩不足时补齐正交列）；
> - **阶段 B（小矩阵确定性分解）**：再扫描一遍形成小矩阵 $B \coloneqq Q^T A \in {\mathbb{R}}^{\ell\times n}$，计算 $B$ 的精确精简 SVD $B = \widetilde{U}\Sigma V^T$ 并**截断**至前 $k$ 项 $B_k$，输出秩 $k$ 近似 $\widehat{A}_k \coloneqq (Q\widetilde{U}_k)\Sigma_k V_k^T$。

在超定最小二乘 $\min_{x\in{\mathbb{R}}^n}\|Ax-b\|_2$（$m\gg n$）中，子空间嵌入衍生出两种截然不同的范式：直接求解草图问题（快速低精度）与用草图构造预条件子（机器精度）。

> [!IMPORTANT] 命题 4.2（草图最小二乘的两种范式：直接求解与草图预条件）
> 设 $A\in{\mathbb{R}}^{m\times n}$（$m\gg n$）列满秩，$x^* \coloneqq \operatorname*{arg\,min}_x\|Ax-b\|_2$。
>
> 1. **草图直接求解**（Sketch-and-Solve）：若 $S\in{\mathbb{R}}^{s\times m}$ 对增广子空间 $\mathcal{W} \coloneqq \operatorname{span}\bigl(\operatorname{range}(A)\cup\{b\}\bigr)$ 满足 $\varepsilon$-子空间嵌入 (4.1)，则草图最优解 $\widehat{x} \coloneqq \operatorname*{arg\,min}_{x\in{\mathbb{R}}^n}\|S(Ax-b)\|_2$ 满足
>
> $$
> \|A\widehat{x} - b\|_2 \le \sqrt{\frac{1+\varepsilon}{1-\varepsilon}}\,\|A x^* - b\|_2.
> $$
> 2. **草图预条件**（Sketch-and-Precondition）：仅需 $S$ 对 $\operatorname{range}(A)$ 满足 $\varepsilon$-子空间嵌入（例如 $\varepsilon = \frac{1}{2}$，$s = O(n)$ 与精度无关）。对小矩阵 $SA\in{\mathbb{R}}^{s\times n}$ 做 QR 分解 $SA = Q_s R_s$，则预条件矩阵 $A R_s^{-1}$ 的条件数一致有界：
>
> $$
> \kappa_2(A R_s^{-1}) \le \sqrt{\frac{1 + \varepsilon}{1 - \varepsilon}}. \tag{4.2}
> $$
>
>   因此固定 $\varepsilon$ 后，在精确算术下对 $\min_y \|A R_s^{-1} y - b\|_2$ 运行第 3 章的 LSQR 或对相应正规方程运行 CG 仅需 $O(\log(1/u))$ 步即可将预条件问题的相对能量误差降至 $u$ 量级；实际精度还取决于舍入误差和回代的条件数。

**证明.** (1) 因 $A\widehat{x}-b$ 与 $Ax^*-b$ 均属于 $\mathcal{W}$，依次使用嵌入下界、$\widehat{x}$ 的草图最优性与嵌入上界：

$$
\|A\widehat{x} - b\|_2^2
  \le \frac{1}{1-\varepsilon}\|S(A\widehat{x}-b)\|_2^2
  \le \frac{1}{1-\varepsilon}\|S(Ax^*-b)\|_2^2
  \le \frac{1+\varepsilon}{1-\varepsilon}\|Ax^*-b\|_2^2,
$$

开方即得。

(2) 对任意非零 $y\in{\mathbb{R}}^n$，令 $x \coloneqq R_s^{-1} y$，则 $v \coloneqq A R_s^{-1} y = Ax \in \operatorname{range}(A)$。由 QR 分解 $SA = Q_s R_s$（$Q_s^T Q_s = I_n$）得

$$
\|S v\|_2^2 = \|S A x\|_2^2 = \|Q_s R_s R_s^{-1} y\|_2^2 = \|Q_s y\|_2^2 = \|y\|_2^2.
$$

结合式 (4.1) 对 $v\in\operatorname{range}(A)$ 的双边估计，立即得到

$$
\frac{1}{1+\varepsilon}\|y\|_2^2
  \le \|A R_s^{-1} y\|_2^2
  \le \frac{1}{1-\varepsilon}\|y\|_2^2.
$$

于是 $\sigma_{\max}(A R_s^{-1})\le (1-\varepsilon)^{-1/2}$ 且 $\sigma_{\min}(A R_s^{-1})\ge (1+\varepsilon)^{-1/2}$，相除即证 (4.2)。当 $\varepsilon = \frac{1}{2}$ 时 $\kappa_2(A R_s^{-1})\le \sqrt{3}$，正规方程 CG 的切比雪夫界中几何因子不超过 $\frac{\sqrt{3}-1}{\sqrt{3}+1}\approx 0.27$，故 $29$ 步后相对初始能量误差至多 $2(0.27)^{29}<10^{-16}$。 $\blacksquare$

现在我们给出随机化 SVD 理论中最核心的定量定理——高斯草图值域逼近的期望 Frobenius 误差界，并完整补全其从正交投影到卡方逆矩的每一步证明。

> [!IMPORTANT] 定理 4.3（随机化 SVD 的期望 Frobenius 误差界）
> 设 $A\in{\mathbb{R}}^{m\times n}$ 的奇异值为 $\sigma_1\ge\sigma_2\ge\cdots\ge\sigma_{\min(m,n)}$，目标秩 $k\ge 1$，过采样数 $p\ge 2$，且 $\ell \coloneqq k+p \le \min(m,n)$。设测试矩阵 $\Omega\in{\mathbb{R}}^{n\times\ell}$ 的元素独立同分布于标准正态分布 $\mathcal{N}(0,1)$，$Q\in{\mathbb{R}}^{m\times\ell}$ 为列正交阵，满足 $\operatorname{range}(Y)\subseteq\operatorname{range}(Q)$，其中 $Y=A\Omega$，$P_Q \coloneqq Q Q^T$ 为对应的**正交投影**。则：
>
> 1. 值域逼近误差满足精确期望界
>
> $$
> \mathbb{E}\|A - Q Q^T A\|_F^2
>     \le \left(1 + \frac{k}{p - 1}\right) \sum_{j > k} \sigma_j^2. \tag{4.3}
> $$
> 2. 记阶段 B 对 $B = Q^T A$ 作秩 $k$ 截断所得最终近似为 $\widehat{A}_k = Q B_k$，则成立严格勾股分解
>
> $$
> \|A - \widehat{A}_k\|_F^2 = \|A - Q Q^T A\|_F^2 + \|B - B_k\|_F^2,
> $$
>
>   从而结合 $\|B - B_k\|_F^2 \le \sum_{j>k}\sigma_j^2$ 得 $\mathbb{E}\|A - \widehat{A}_k\|_F^2 \le \bigl(2 + \frac{k}{p-1}\bigr)\sum_{j>k}\sigma_j^2$（取过采样 $p=k+1$ 即可将系数压至常数 $3$）。

**证明.** (1) 设 $A = U\Sigma V^T$ 为完全 SVD，将奇异值与奇异向量按前 $k$ 项与后 $n-k$ 项分块：$U = [U_1, U_2]$、$V = [V_1, V_2]$、$\Sigma = \operatorname{diag}(\Sigma_1, \Sigma_2)$。记 $\Omega_1 \coloneqq V_1^T \Omega \in {\mathbb{R}}^{k\times\ell}$ 与 $\Omega_2 \coloneqq V_2^T \Omega \in {\mathbb{R}}^{(n-k)\times\ell}$。由标准高斯分布的正交旋转不变性，$\Omega_1$ 与 $\Omega_2$ 相互独立，且所有元素独立服从 $\mathcal{N}(0,1)$；又因 $k < \ell$，$\Omega_1$ 几乎必然行满秩，从而右伪逆 $\Omega_1^+ = \Omega_1^T(\Omega_1\Omega_1^T)^{-1}$ 满足 $\Omega_1\Omega_1^+ = I_k$。

构造落于 $\operatorname{range}(Y) \subseteq \operatorname{range}(Q)$ 内的候选逼近矩阵 $W \coloneqq Y \Omega_1^+ V_1^T = A\Omega\Omega_1^+ V_1^T$。因 $(I - P_Q)W = 0$，且正交投影 $I-P_Q$ 不增大任意矩阵的 Frobenius 范数，有

$$
\|(I - P_Q)A\|_F^2 = \|(I - P_Q)(A - W)\|_F^2 \le \|A - W\|_F^2.
$$

在奇异向量正交坐标下计算 $U^T(A - W)V$：由 $U^T A\Omega = \begin{pmatrix}\Sigma_1\Omega_1 \\ \Sigma_2\Omega_2\end{pmatrix}$ 与 $V_1^T V = [I_k, 0]$，得

$$
U^T(A - W)V
  = \begin{pmatrix}\Sigma_1 & 0 \\ 0 & \Sigma_2\end{pmatrix}
    - \begin{pmatrix}\Sigma_1\Omega_1 \\ \Sigma_2\Omega_2\end{pmatrix}\Omega_1^+\begin{pmatrix}I_k & 0\end{pmatrix}
  = \begin{pmatrix}0 & 0 \\ -\Sigma_2\Omega_2\Omega_1^+ & \Sigma_2\end{pmatrix}.
$$

利用 Frobenius 范数的正交不变性，直接对两个非零分块平方求和得确定性结构界：

$$
\|(I - P_Q)A\|_F^2 \le \|A - W\|_F^2 = \|\Sigma_2\|_F^2 + \|\Sigma_2 \Omega_2 \Omega_1^+\|_F^2. \tag{4.4}
$$

接着对随机性求期望。先固定 $\Omega_1$ 对独立的标准高斯阵 $\Omega_2$ 取条件期望：对任意确定性矩阵 $C, D$，按分量展开并利用 $\mathbb{E}[(\Omega_2)_{rs}(\Omega_2)_{r's'}] = \delta_{rr'}\delta_{ss'}$ 得 $\mathbb{E}\|C\Omega_2 D\|_F^2 = \|C\|_F^2 \|D\|_F^2$。因此

$$
\mathbb{E}\bigl[\|\Sigma_2\Omega_2\Omega_1^+\|_F^2 \mid \Omega_1\bigr]
  = \|\Sigma_2\|_F^2\,\|\Omega_1^+\|_F^2
  = \|\Sigma_2\|_F^2\,\operatorname{Tr}\bigl((\Omega_1\Omega_1^T)^{-1}\bigr).
$$

为计算 $\mathbb{E}\operatorname{Tr}\bigl((\Omega_1\Omega_1^T)^{-1}\bigr)$，记 $\Omega_1$ 的第 $i$ 行为 $g_i^T\in{\mathbb{R}}^\ell$（$i=1,\dots,k$）。将第 $i$ 行与其他 $k-1$ 行分块求逆（Schur 补公式）可知，矩阵 $(\Omega_1\Omega_1^T)^{-1}$ 的第 $(i,i)$ 对角元精确等于 $1/d_i^2$，其中 $d_i$ 是向量 $g_i$ 到其余 $k-1$ 个行向量张成子空间 $\mathcal{S}_{-i}$ 的欧氏距离。条件于其余 $k-1$ 行，$\mathcal{S}_{-i}$ 的正交补维数为 $\ell - (k-1) = p + 1$，故由标准高斯的旋转不变性，$d_i^2$ 服从自由度 $\nu = p + 1 \ge 3$ 的**卡方分布** $\chi^2_{p+1}$。对其倒数直接积分：

$$
\mathbb{E}\bigl[d_i^{-2}\bigr]
  = \int_0^{\infty} x^{-1}\cdot\frac{x^{\nu/2 - 1} e^{-x/2}}{2^{\nu/2}\,\Gamma(\nu/2)}\,\mathrm{d} x
  = \frac{\Gamma(\nu/2 - 1)}{2\,\Gamma(\nu/2)}
  = \frac{1}{\nu - 2} = \frac{1}{p - 1}.
$$

对 $i=1,\dots,k$ 求和得 $\mathbb{E}\operatorname{Tr}\bigl((\Omega_1\Omega_1^T)^{-1}\bigr) = \frac{k}{p-1}$，代回 (4.4) 即证 (4.3)。

(2) 拆写 $A - Q B_k = (I - QQ^T)A + Q(B - B_k)$。因第一项每列与 $\operatorname{range}(Q)$ 正交、第二项每列落于 $\operatorname{range}(Q)$ 内，Frobenius 勾股定理与 $Q$ 列正交性立得 $\|A - Q B_k\|_F^2 = \|(I-QQ^T)A\|_F^2 + \|B - B_k\|_F^2$。再由 $B = Q^T A$ 满足 $\sigma_j(B)\le \sigma_j(A)$（因 $\|Q^T\|_2=1$），故 $\|B-B_k\|_F^2 = \sum_{j>k}\sigma_j(B)^2 \le \sum_{j>k}\sigma_j(A)^2$，取期望即毕。 $\blacksquare$

当矩阵奇异值衰减非常缓慢（例如尾部 $\sum_{j>k}\sigma_j^2 \gg \sigma_{k+1}^2$）时，单步草图 $Y=A\Omega$ 的谱范数误差会受庞大尾能量污染。下面证明：$q$ 步子空间幂迭代可将值域逼近的误差放大因子上界降至原来的 $2q+1$ 次方根。

> [!IMPORTANT] 命题 4.4（随机化子空间幂迭代的谱范数误差界）
> 对非负整数 $q\ge 0$，令 $M \coloneqq (A A^T)^q A$，取 $Q$ 为 $Y = M\Omega$ 列空间的标准正交基（数值实现中每次乘 $A$ 或 $A^T$ 后即作 QR 重正交化，以防小奇异值在幂次中下溢于机器精度）。若 $\Omega_1 = V_1^T\Omega$ 行满秩，则
>
> $$
> \|(I - Q Q^T) A\|_2
>   \le \bigl(1 + \|\Omega_2 \Omega_1^+\|_2^2\bigr)^{\frac{1}{2(2q+1)}}\,\sigma_{k+1}. \tag{4.5}
> $$

**证明.** 记正交投影 $P \coloneqq I - Q Q^T$（$P^2=P=P^T$）与半正定阵 $H \coloneqq A A^T \succeq 0$。对任意满足 $Px = x$ 的单位向量 $x\in{\mathbb{R}}^m$，按 $H$ 的正交特征基展开 $x = \sum_i c_i u_i$（$\sum_i c_i^2 = 1$）。因函数 $t\mapsto t^{2q+1}$ 在 $[0,\infty)$ 上凸，Jensen 不等式给出

$$
(x^T H x)^{2q+1}
  = \left(\sum_i c_i^2 \sigma_i^2\right)^{2q+1}
  \le \sum_i c_i^2 \sigma_i^{2(2q+1)}
  = x^T H^{2q+1} x.
$$

对所有 $x\in\operatorname{range}(P),\ \|x\|_2=1$ 取最大值，注意到 $\max_{\|x\|=1,Px=x} x^T H x = \|P H P\|_2 = \|P A\|_2^2$ 且 $\max_{\|x\|=1,Px=x} x^T H^{2q+1} x = \|P H^{2q+1} P\|_2 = \|P M\|_2^2$，开平方即得核心算子不等式：

$$
\|P A\|_2^{2q+1} \le \|P M\|_2.
$$

另一方面，$M = U\Sigma^{2q+1}V^T$ 与 $A$ 共享奇异向量，故将定理 4.3 证明中式 (4.4) 的分块恒等式应用于 $M$ 并改取谱范数（分块行矩阵 $[C_1, C_2]$ 满足 $\|[C_1,C_2]\|_2^2 = \|C_1 C_1^T + C_2 C_2^T\|_2 \le \|C_1\|_2^2 + \|C_2\|_2^2$）：

$$
\|P M\|_2^2
  \le \|\Sigma_2^{2q+1}\|_2^2 + \|\Sigma_2^{2q+1}\Omega_2\Omega_1^+\|_2^2
  \le \sigma_{k+1}^{2(2q+1)}\bigl(1 + \|\Omega_2\Omega_1^+\|_2^2\bigr).
$$

联立两式并取 $\frac{1}{2(2q+1)}$ 次幂，即证式 (4.5)。即使原始草图失真因子 $(1+\|\Omega_2\Omega_1^+\|_2^2)^{1/2}$ 高达 $100$，仅需 $q=2$（$2q+1=5$）即可将其压降至 $100^{1/5}\approx 2.5$。 $\blacksquare$

两阶段随机化 SVD 的数据流与维数压缩过程可概括为如下近似分解图（左-底-右路径复合给出 $\widehat{A}_k = Q(\widetilde{U}_k\widetilde{U}_k^T)B = Q\widetilde{U}_k\Sigma_k V_k^T \approx A$）：

![矢量示意图](./figures/tikz-5f44fc450d.svg)

#### 例 4.5（无矩阵 Hutchinson 迹估计与平滑器有效自由度）

在正则化回归与物理滤波中，大型线性平滑算子 $S\in{\mathbb{R}}^{n\times n}$ 常只支持黑盒矩阵-向量乘 $v\mapsto Sv$，而模型的**有效自由度**定义为迹 $\operatorname{Tr}(S)$。抽取分量独立且等概率取 $\pm 1$ 的 Rademacher 随机向量 $z\in\{\pm 1\}^n$，计算二次型 $Q \coloneqq z^T S z = \sum_i S_{ii} z_i^2 + \sum_{i\neq j} S_{ij} z_i z_j$。因 $z_i^2 \equiv 1$ 且 $i\neq j$ 时 $\mathbb{E}[z_i z_j]=0$，无论 $S$ 是否对称，恒成立无偏性 $\mathbb{E}[Q] = \operatorname{Tr}(S)$。

考虑 $8$ 个环形等距节点上的三点平滑算子（每个节点保留自身权重 $\frac{1}{2}$ 并各取左右邻权重 $\frac{1}{4}$，真迹为 $\operatorname{Tr}(S)=4$）。将下标按模 $8$ 循环，合并对称边项得 $Q = 4 + \frac{1}{2}\sum_{i=1}^8 z_i z_{i+1}$。任意两条不同相邻边至少含一个非共享端点，故边积之间两两不相关（方差均为 $1$），从而精确方差 $\operatorname{Var}(Q) = \frac{1}{4}\cdot 8 = 2$；进一步记相邻异号边数为 $D$（闭环上 $D$ 必为偶数），则 $Q = 8 - D\in\{0,2,4,6,8\}$。独立平均 $s=32$ 次黑盒探针即可把标准差压降至 $\sqrt{2/32} = \frac{1}{4}$，全过程无需读取矩阵任何单个元素。

在例 4.5 的经典 Hutchinson 迹估计中，中心极限定理决定了要将相对误差降至 $\varepsilon$ 需要 $O(1/\varepsilon^2)$ 次矩阵-向量乘探针。若矩阵具有哪怕温和衰减的谱，将随机化低秩缩减（定理 4.3）与剩余空间上的 Hutchinson 估计结合，即可把查询复杂度由 $O(1/\varepsilon^2)$ 显著降为 $O(1/\varepsilon)$。

> [!IMPORTANT] 定理 4.6（Hutch++ 随机迹估计与 $O(1/\varepsilon)$ 矩阵-向量乘复杂度）
> 设 $A\in{\mathbb{R}}^{n\times n}$ 对称半正定（$A\succeq 0$），总矩阵-向量乘预算为 $m = 3s$（$4\le s\le n$）。**Hutch++ 算法**（Hutch++ stochastic trace estimator）独立抽取两个测试阵 $S,G\in{\mathbb{R}}^{n\times s}$，其中 $S$ 为标准高斯阵，$G$ 为标准高斯阵或 Rademacher 阵：先对 $Y = A S$ 作精简 QR 得到标准正交基 $Q\in{\mathbb{R}}^{n\times s}$（秩不足时补齐正交列，$P_Q \coloneqq Q Q^T$），精确计算低秩投影迹 $\operatorname{Tr}(Q^T A Q)$，再在正交补上对余项 $R \coloneqq (I - P_Q) A (I - P_Q)$ 用 $G = [g_1,\dots,g_s]$ 执行 Hutchinson 估计：
>
> $$
> \widehat{T}_{\mathrm{Hutch++}}(A)
>   \coloneqq \operatorname{Tr}(Q^T A Q) + \frac{1}{s}\sum_{j=1}^{s} g_j^T (I - P_Q) A (I - P_Q) g_j. \tag{4.6}
> $$
>
> 总计仅需 $3s$ 次 $Av$ 运算（$AS$、$AQ$ 与 $A((I-P_Q)G)$ 各 $s$ 次），且满足：
>
> 1. **严格无偏性**：$\mathbb{E}\bigl[\widehat{T}_{\mathrm{Hutch++}}(A)\bigr] = \operatorname{Tr}(A)$；
> 2. **二次加速均方误差界**：存在绝对常数 $C > 0$（对标准高斯测试阵可取 $C \le 16$），使得
>
> $$
> \mathbb{E}\Bigl[\bigl(\widehat{T}_{\mathrm{Hutch++}}(A) - \operatorname{Tr}(A)\bigr)^2\Bigr]
>     \le \frac{C}{s^2}\,\bigl(\operatorname{Tr}(A)\bigr)^2. \tag{4.7}
> $$
>
>   由 Chebyshev 不等式，欲以至少 $1-\delta$ 的概率达到 $|\widehat{T}_{\mathrm{Hutch++}}(A) - \operatorname{Tr}(A)| \le \varepsilon\operatorname{Tr}(A)$，仅需 $m = O\bigl(\frac{1}{\varepsilon\sqrt{\delta}}\bigr)$ 次矩阵-向量乘（独立重复取中位数可将 $\delta$ 依赖进一步降为 $O\bigl(\frac{1}{\varepsilon}\log\frac{1}{\delta}\bigr)$），较朴素 Hutchinson 的 $O(1/\varepsilon^2)$ 实现平方级加速。

**证明.** (1) 固定第一阶段随机阵 $S$（从而固定 $Q$ 与 $R = (I-P_Q)A(I-P_Q)$）。由于 $G$ 与 $S$ 独立且每列满足 $\mathbb{E}[g_j g_j^T] = I_n$，条件期望为

$$
\mathbb{E}\bigl[\widehat{T}_{\mathrm{Hutch++}}(A)\mid S\bigr]
  = \operatorname{Tr}(Q^T A Q) + \operatorname{Tr}(R)
  = \operatorname{Tr}(P_Q A) + \operatorname{Tr}\bigl((I-P_Q)A\bigr) = \operatorname{Tr}(A),
$$

其中利用了迹的循环不变性与投影幂等性 $P_Q^2 = P_Q$、$(I-P_Q)^2 = I-P_Q$。再对 $S$ 取全期望即得无偏性。

(2) 由正交分解，条件方差恰等于第二项关于 $G$ 的条件方差。对任意对称矩阵 $R$ 与独立标准高斯向量 $g\sim\mathcal{N}(0,I_n)$，将其正交对角化为 $R = U\Lambda U^T$ 并利用高斯旋转不变性得 $g^T R g \overset{d}{=} \sum_i \lambda_i z_i^2$（$z_i\overset{\mathrm{i.i.d.}}{\sim}\mathcal{N}(0,1)$），因 $\operatorname{Var}(z_i^2) = 2$ 故 $\operatorname{Var}(g^T R g) = 2\sum_i \lambda_i^2 = 2\|R\|_F^2$（Rademacher 向量下亦有 $\operatorname{Var}(g^T R g) = 2\sum_{i\neq j} R_{ij}^2 \le 2\|R\|_F^2$）。于是

$$
\mathbb{E}\Bigl[\bigl(\widehat{T}_{\mathrm{Hutch++}}(A)-\operatorname{Tr}(A)\bigr)^2 \mid S\Bigr]
  = \frac{1}{s}\operatorname{Var}(g_1^T R g_1\mid S)
  \le \frac{2}{s}\,\|R\|_F^2.
$$

接着用半正定谱尾控界与定理 4.3 估计 $\mathbb{E}\|R\|_F^2$。设 $A$ 的特征值为 $\lambda_1\ge\cdots\ge\lambda_n\ge 0$。对任意整数 $1\le k < s-1$，由单调性 $k\lambda_{k+1} \le \sum_{i=1}^k \lambda_i \le \operatorname{Tr}(A)$ 得 $\lambda_{k+1} \le \operatorname{Tr}(A)/k$，从而截断尾 Frobenius 范数平方满足确定性上界

$$
\sum_{j > k} \lambda_j^2
  \le \lambda_{k+1}\sum_{j > k}\lambda_j
  \le \frac{\operatorname{Tr}(A)}{k}\cdot\operatorname{Tr}(A) = \frac{\bigl(\operatorname{Tr}(A)\bigr)^2}{k}.
$$

另一方面，因正交投影不增大 Frobenius 范数，有 $\|R\|_F^2 = \|(I-P_Q)A(I-P_Q)\|_F^2 \le \|(I-P_Q)A\|_F^2$。取 $k \coloneqq \lfloor s/2 \rfloor$ 与过采样 $p \coloneqq s - k \ge s/2$，对标准高斯草图 $S\in{\mathbb{R}}^{n\times(k+p)}$ 应用定理 4.3 式 (4.3)（此处 $s\ge 4$ 保证 $p\ge 2$ 且 $\frac{k}{p-1}\le 2$）：

$$
\mathbb{E}\|R\|_F^2
  \le \mathbb{E}\|(I - P_Q) A\|_F^2
  \le \left(1 + \frac{k}{p-1}\right)\sum_{j > k}\lambda_j^2
  \le 3\cdot\frac{\bigl(\operatorname{Tr}(A)\bigr)^2}{\lfloor s/2\rfloor}
  \le \frac{8}{s}\,\bigl(\operatorname{Tr}(A)\bigr)^2.
$$

代入条件方差并对 $S$ 取期望，立得 $\mathbb{E}\bigl[(\widehat{T}_{\mathrm{Hutch++}}(A)-\operatorname{Tr}(A))^2\bigr] \le \frac{16}{s^2}(\operatorname{Tr}(A))^2$，式 (4.7) 证毕。 $\blacksquare$

## 4.2 Nyström 低秩核逼近与杠杆分数采样

当矩阵来自大规模稀疏数据行或核方法中的对称半正定（PSD）Gram 矩阵 $K\in{\mathbb{R}}^{n\times n}$ 时，往往希望直接抽取原矩阵的少数代表性行/列（保持可解释性与稀疏性），而非形成稠密随机线性组合。然而均匀抽样在面对非均匀重要行时可能严重失真，决定行重要性的内在几何不变量正是**统计杠杆分数**。

> [!NOTE] 定义 4.7（杠杆分数、相干度与重要性行采样）
> 设非零矩阵 $A\in{\mathbb{R}}^{m\times n}$ 的秩为 $r \ge 1$，精简 SVD 为 $A = U\Sigma V^T$，其中 $U\in{\mathbb{R}}^{m\times r}$ 满足 $U^T U = I_r$。
>
> 1. 第 $i$ 行的**统计杠杆分数**定义为 $\ell_i(A) \coloneqq \|U_{i,:}\|_2^2 = (U U^T)_{ii}$（$i=1,\dots,m$），满足 $\sum_{i=1}^m \ell_i(A) = \|U\|_F^2 = r$。记非零行指标集为 $I_+ \coloneqq \{i\in\{1,\dots,m\} : \ell_i(A) > 0\}$。
> 2. $A$ 的列空间**相干度（coherence）**定义为 $\mu(A) \coloneqq \frac{m}{r}\max_{1\le i\le m} \ell_i(A) \in [1,\, m/r]$。当信息均匀分布于所有行时 $\mu(A)\approx 1$；若存在极少数承载独特方向的异常高杠杆行，则 $\mu(A)\gg 1$。
> 3. 给定满足 $p_i \ge 0$、$\sum_{i=1}^m p_i = 1$ 且在全部非零行上严格为正的行采样概率分布 $p=(p_1,\dots,p_m)$，即对所有 $i\in I_+$ 皆有 $p_i > 0$，独立有放回抽取 $s$ 个行标 $i_1,\dots,i_s\sim p$，定义缩放行采样矩阵 $S\in{\mathbb{R}}^{s\times m}$ 为第 $t$ 行等于 $\frac{1}{\sqrt{s p_{i_t}}} e_{i_t}^T$。由于取到零概率行的概率为零，缩放系数几乎必然良定义。

> [!IMPORTANT] 命题 4.8（杠杆分数采样的无偏性与方差最优性）
> 在定义 4.7 下：
>
> 1. 杠杆分数 $\ell_i(A)$ 与 $\operatorname{range}(A)$ 标准正交基的选取无关，且恒满足 $0\le \ell_i(A)\le 1$；进一步地，$\ell_i(A)=0$ 当且仅当 $A$ 的第 $i$ 行为零行。
> 2. 对定义 4.7(3) 中任意容许行采样分布 $p$，采样 Gram 矩阵严格无偏：$\mathbb{E}[(SA)^T(SA)] = A^T A$。
> 3. 在标准化列空间基 $U$ 上，近似正交性均方误差精确等于
>
> $$
> \mathbb{E}\|U^T S^T S U - I_r\|_F^2
>     = \frac{1}{s}\left(\sum_{i\in I_+} \frac{\ell_i^2}{p_i} - r\right), \tag{4.8}
> $$
>
>   该方差在全部容许分布中在且仅在**杠杆分数分布** $p_i^* = \ell_i / r$（$i=1,\dots,m$）处取得全局极小值 $\frac{r^2 - r}{s}$，从而彻底消去对相干度 $\mu(A)$ 的依赖。特别地，当 $A$ 不含零行时 $p_i^*$ 处处严格为正；若 $A$ 含零行且额外限定全体 $p_i > 0$，则该极小值成为严格下确界，仅在分配给零行的概率趋于零时渐近逼近。

**证明.** (1) 若 $\widetilde{U} = U Q$（$Q\in O(r)$）为另一组正交基，则 $\|\widetilde{U}_{i,:}\|_2^2 = \|U_{i,:} Q\|_2^2 = \|U_{i,:}\|_2^2$；且 $\ell_i = e_i^T (U U^T) e_i = \|P_{\operatorname{range}(A)} e_i\|_2^2 \in [0, \|e_i\|_2^2] = [0,1]$。又由 $A = U\Sigma V^T$ 可得第 $i$ 行 $a_i^T = u_i^T \Sigma V^T$（$u_i^T = U_{i,:}$），因 $\Sigma\succ 0$ 且 $V$ 列正交，故 $\|a_i\|_2 = \|u_i^T\Sigma\|_2 = 0 \iff u_i = 0 \iff \ell_i = 0$。

(2) 记 $a_i^T$ 为 $A$ 的第 $i$ 行，则 $(SA)^T(SA) = \frac{1}{s}\sum_{t=1}^s \frac{1}{p_{i_t}} a_{i_t} a_{i_t}^T$。因非零行皆落在 $I_+$ 中且满足 $p_i > 0$，单次采样期望为 $\sum_{i: p_i>0} p_i \frac{1}{p_i} a_i a_i^T = \sum_{i\in I_+} a_i a_i^T = \sum_{i=1}^m a_i a_i^T = A^T A$，平均后仍为 $A^T A$。

(3) 令随机对称矩阵 $X_t \coloneqq \frac{1}{p_{i_t}} u_{i_t} u_{i_t}^T - I_r$，则 $U^T S^T S U - I_r = \frac{1}{s}\sum_{t=1}^s X_t$ 且各 $X_t$ 独立零均值。故

$$
\mathbb{E}\|U^T S^T S U - I_r\|_F^2
  = \frac{1}{s}\mathbb{E}\|X_1\|_F^2
  = \frac{1}{s}\Bigl(\mathbb{E}\Bigl\|\frac{1}{p_{i_1}} u_{i_1} u_{i_1}^T\Bigr\|_F^2 - \|I_r\|_F^2\Bigr).
$$

因对所有 $i\notin I_+$ 皆有 $u_i=0$，而对 $i\in I_+$ 有 $\|u_i u_i^T\|_F^2 = \|u_i\|_2^4 = \ell_i^2$ 且 $\|I_r\|_F^2 = r$，直接求期望得 $\frac{1}{s}\bigl(\sum_{i\in I_+} p_i \frac{\ell_i^2}{p_i^2} - r\bigr) = \frac{1}{s}\bigl(\sum_{i\in I_+} \frac{\ell_i^2}{p_i} - r\bigr)$，即 (4.8)。由 Cauchy–Schwarz 不等式及 $\sum_{i\in I_+} p_i \le 1$，

$$
\sum_{i\in I_+} \frac{\ell_i^2}{p_i}
  \ge \left(\sum_{i\in I_+} \frac{\ell_i^2}{p_i}\right)\left(\sum_{i\in I_+} p_i\right)
  \ge \left(\sum_{i\in I_+} \ell_i\right)^2 = r^2.
$$

两处不等号同时取等当且仅当 $\sum_{i\in I_+} p_i = 1$ 且在 $I_+$ 上 $\frac{\ell_i}{p_i}$ 为常数，即所有零行取 $p_i = 0$ 而非零行取 $p_i = \ell_i / r$，这唯一确定 $p_i^* = \ell_i / r$（$i=1,\dots,m$）。若 $A$ 含零行而强制要求全体 $p_i > 0$，则 $\sum_{i\in I_+} p_i < 1$ 导致第一处不等号严格成立，极小值 $\frac{r^2-r}{s}$ 不可达但可任意逼近。 $\blacksquare$

在核机器、高斯过程（第 10 章，核方法另见第 6 章）与图谱学习中，面对对称半正定核矩阵 $K\succeq 0$，无需对 $K$ 做两遍扫描，单次采样列或高斯草图即可生成保持半正定性的 Nyström 低秩逼近。

> [!NOTE] 定义 4.9（Nyström 低秩核逼近）
> 设 $K\in{\mathbb{R}}^{n\times n}$ 对称半正定，$\Omega\in{\mathbb{R}}^{n\times\ell}$（$\ell\ll n$）为列采样矩阵（按均匀或脊杠杆分数抽取 $\ell$ 列）或随机高斯测试矩阵。构造草图 $C \coloneqq K\Omega\in{\mathbb{R}}^{n\times\ell}$ 与核心小块 $W \coloneqq \Omega^T K\Omega\in{\mathbb{R}}^{\ell\times\ell}$，定义**Nyström 逼近**为
>
> $$
> \widehat{K}_{\mathrm{Nys}} \coloneqq C\, W^+\, C^T = (K\Omega)(\Omega^T K\Omega)^+(K\Omega)^T. \tag{4.9}
> $$
>
> 在数值实现中，当 $W$ 接近奇异时须对 $W$ 做特征值截断或施加微小正则移位 $W_\nu = W + \nu I_\ell$。采用移位时，选取足以保证数值正定的 $\nu>0$，先对 $W_\nu = L L^T$ 做 Cholesky 分解再对 $C L^{-T}$ 求 SVD，可保持逼近半正定并避免显式求逆；移位一般会改变逼近结果。

> [!IMPORTANT] 命题 4.10（Nyström 逼近的几何投影刻画与半正定单调性）
> 设 $K = X X^T \succeq 0$（例如取平方根 $X = K^{1/2}$），$\Omega\in{\mathbb{R}}^{n\times\ell}$。记 $\Pi$ 为到 $\operatorname{range}(X^T\Omega)$ 的正交投影算子。则：
>
> 1. 精确成立 $\widehat{K}_{\mathrm{Nys}} = X\,\Pi\,X^T$，从而残差满足 Loewner 半正定序 $0 \preceq \widehat{K}_{\mathrm{Nys}} \preceq K$。
> 2. 逼近的迹误差精确等于特征根矩阵的随机值域投影 Frobenius 平方误差：
>
> $$
> \operatorname{Tr}\bigl(K - \widehat{K}_{\mathrm{Nys}}\bigr) = \|(I - \Pi) X^T\|_F^2.
> $$
> 3. 若 $\operatorname{rank}(\Omega^T K \Omega) = \operatorname{rank}(K)$，则 $\widehat{K}_{\mathrm{Nys}} = K$ 精确无损恢复。

**证明.** (1) 令 $Z \coloneqq X^T\Omega$，则 $C = X Z$ 且 $W = Z^T Z$。对 $Z$ 取精简 SVD $Z = U_z \Sigma_z V_z^T$（$\Sigma_z \succ 0$，列数等于 $\operatorname{rank}(Z)$），则 $W = V_z \Sigma_z^2 V_z^T$，$W^+ = V_z \Sigma_z^{-2} V_z^T$。代入式 (4.9)：

$$
\widehat{K}_{\mathrm{Nys}}
  = X(U_z \Sigma_z V_z^T)(V_z \Sigma_z^{-2} V_z^T)(V_z \Sigma_z U_z^T) X^T
  = X (U_z U_z^T) X^T = X\,\Pi\,X^T,
$$

其中 $\Pi = U_z U_z^T$ 恰为到 $\operatorname{range}(Z)=\operatorname{range}(X^T\Omega)$ 的正交投影。由此 $K - \widehat{K}_{\mathrm{Nys}} = X(I-\Pi)X^T = X(I-\Pi)^2 X^T \succeq 0$，即 $0\preceq \widehat{K}_{\mathrm{Nys}} \preceq K$。

(2) 由迹的循环不变性与投影幂等性 $\operatorname{Tr}\bigl(X(I-\Pi)X^T\bigr) = \operatorname{Tr}\bigl((I-\Pi)X^T X(I-\Pi)\bigr) = \|(I-\Pi)X^T\|_F^2$。

(3) 当 $\operatorname{rank}(W)=\operatorname{rank}(Z)=\operatorname{rank}(X^T)=\operatorname{rank}(K)$ 时，$\operatorname{range}(Z) = \operatorname{range}(X^T)$，故 $\Pi X^T = X^T$，从而 $\widehat{K}_{\mathrm{Nys}} = X X^T = K$。 $\blacksquare$

#### 例 4.11（高相干矩阵的反例：均匀采样失真与杠杆分数采样的修正）

构造 $m\times 2$ 数据矩阵 $A$（$m=100$）：前 $99$ 行全为 $(1,0)$，唯独第 $100$ 行为 $(0,1)$。归一化列后，标准正交基 $U$ 的前 $99$ 行为 $(\frac{1}{\sqrt{99}}, 0)$，末行为 $(0,1)$，故杠杆分数分别为 $\ell_1=\cdots=\ell_{99}=\frac{1}{99}$ 与 $\ell_{100} = 1$（相干度 $\mu(A) = \frac{100}{2}\cdot 1 = 50$）。独立有放回抽取 $s = 10$ 行：

- **均匀采样**遗漏唯一携带第二维方向的第 $100$ 行的概率达 $(1 - \frac{1}{100})^{10} \approx 90.4\%$，超过九成的随机抽样会丢失第二主轴，导致近似秩退化为 $1$；
- **杠杆分数采样**赋予第 $100$ 行概率 $p_{100} = \frac{\ell_{100}}{2} = \frac{1}{2}$，遗漏该行的概率降至 $2^{-10} < 0.1\%$，同时将缩放方差 (4.8) 从均匀采样的 $\frac{1}{s}\bigl(100(1+\frac{1}{99})-2\bigr)\approx \frac{99}{s}$ 降至最优值 $\frac{2}{s}$。

行重要性采样的思想同样能把经典的逐行投影迭代法转化为不依赖行排列顺序、具备显式指数收敛速率的现代随机线性方程求解器。

> [!IMPORTANT] 定理 4.12（随机 Kaczmarz 算法与 Strohmer–Vershynin 指数收敛定理）
> 设相容线性方程组 $Ax = b$（$A\in{\mathbb{R}}^{m\times n}$ 列满秩，所有行向量 $a_i^T\neq 0$，$x_*$ 为唯一解）。定义按行欧氏范数平方加权的重要性分布 $p_i \coloneqq \frac{\|a_i\|_2^2}{\|A\|_F^2}$（$i=1,\dots,m$）。**随机 Kaczmarz 算法**（randomized Kaczmarz method）从任一初值 $x_0\in{\mathbb{R}}^n$ 出发，每步独立抽取行指标 $i_k\sim p$，并将当前点正交投影至第 $i_k$ 条超平面 $a_{i_k}^T x = b_{i_k}$：
>
> $$
> x_{k+1} = x_k + \frac{b_{i_k} - a_{i_k}^T x_k}{\|a_{i_k}\|_2^2}\,a_{i_k}. \tag{4.10}
> $$
>
> 记缩放 Frobenius 条件数 $\kappa_F(A) \coloneqq \|A\|_F \|A^+\|_2 = \frac{\|A\|_F}{\sigma_{\min}(A)}$（满足 $\sqrt{n}\le \kappa_F(A)\le \sqrt{n}\,\kappa_2(A)$）。则对任意 $k\ge 0$，均方误差严格满足指数收敛界
>
> $$
> \mathbb{E}\|x_k - x_*\|_2^2
>   \le \left(1 - \frac{1}{\kappa_F(A)^2}\right)^k \|x_0 - x_*\|_2^2. \tag{4.11}
> $$

**证明.** 记误差 $e_k \coloneqq x_k - x_*$。因系统相容满足 $b_i = a_i^T x_*$，式 (4.10) 改写为

$$
e_{k+1} = e_k - \frac{a_{i_k}^T e_k}{\|a_{i_k}\|_2^2}\,a_{i_k}
  = \left(I_n - \frac{a_{i_k} a_{i_k}^T}{\|a_{i_k}\|_2^2}\right) e_k.
$$

由于 $\frac{a_{i_k} a_{i_k}^T}{\|a_{i_k}\|_2^2}$ 为正交投影阵，勾股定理给出精确单步收缩恒等式

$$
\|e_{k+1}\|_2^2 = \|e_k\|_2^2 - \frac{(a_{i_k}^T e_k)^2}{\|a_{i_k}\|_2^2}.
$$

条件于 $x_k$ 对随机行指标 $i_k \sim p$ 取期望，采样权重中的 $\|a_i\|_2^2$ 恰好与分母相消：

$$
\mathbb{E}\bigl[\|e_{k+1}\|_2^2 \mid x_k\bigr]
  = \|e_k\|_2^2 - \sum_{i=1}^{m} \frac{\|a_i\|_2^2}{\|A\|_F^2}\cdot\frac{(a_i^T e_k)^2}{\|a_i\|_2^2}
  = \|e_k\|_2^2 - \frac{\|A e_k\|_2^2}{\|A\|_F^2}.
$$

利用列满秩矩阵的最小奇异值下界 $\|A e_k\|_2^2 \ge \sigma_{\min}(A)^2 \|e_k\|_2^2$ 得

$$
\mathbb{E}\bigl[\|e_{k+1}\|_2^2 \mid x_k\bigr]
  \le \left(1 - \frac{\sigma_{\min}(A)^2}{\|A\|_F^2}\right)\|e_k\|_2^2
  = \left(1 - \frac{1}{\kappa_F(A)^2}\right)\|e_k\|_2^2.
$$

两边取全期望并对 $k$ 递推即证式 (4.11)。与循环遍历行的确定性 Kaczmarz 算法可能因相邻行高度共线而严重停滞不同，随机 Kaczmarz 的收敛率与行排列顺序无关；成比例地缩放单条方程不改变该行的投影，但会改变抽样概率和收敛界。预先建立采样表后，单步仅需 $O(\operatorname{nnz}(a_{i_k}))$ 运算，无需扫描整个矩阵；若系统带噪声不相容（$b = Ax_* + r$），同样分析表明均方误差指数收敛至 $\frac{\|r\|_2^2}{\sigma_{\min}(A)^2}$ 邻域（对应欧氏半径 $\frac{\|r\|_2}{\sigma_{\min}(A)}$）。 $\blacksquare$

> [!WARNING] 后验误差诊断陷阱：切忌复用训练草图
> 定理 4.3 给出的是期望误差界，单次随机运行仍需轻量级的**后验误差验证**。令残差 $E \coloneqq A - Q Q^T A$，抽取少量与 $\Omega$ *独立*的标准高斯测试向量 $g_1,\dots,g_r\sim\mathcal{N}(0, I_n)$，则 $\frac{1}{r}\sum_{j=1}^r \|E g_j\|_2^2$ 是 $\|E\|_F^2$ 的无偏估计（详见习题 4.5），且 $\max_j \|E g_j\|_2$ 可高概率圈定 $\|E\|_2$。不可把原训练草图 $\Omega$ 的列当作误差检验向量——因为按定义 $(I - Q Q^T)A\Omega \equiv 0$，复用训练草图会恒给出“零误差”的误导结果。

## 4.3 高阶张量分解：CP、Tucker/HOSVD 与 TT-SVD

当矩阵的二维指标推广至 $d$ 个坐标轴（如多维函数离散、多模态数据或高维量子波函数），线性代数跃升为多重线性代数，核心挑战随之转变为克服 $O(n^d)$ 的维度灾难。

> [!NOTE] 定义 4.13（高阶张量、模态展开与三类主流张量分解）
> 设 $d$ 阶张量 $\mathcal{X}\in{\mathbb{R}}^{n_1\times n_2\times\cdots\times n_d}$，其 Frobenius 范数定义为 $\|\mathcal{X}\|_F \coloneqq \bigl(\sum_{i_1,\dots,i_d}\mathcal{X}(i_1,\dots,i_d)^2\bigr)^{1/2}$。
>
> 1. **展开矩阵与模态积**：**模-$k$ 展开** $X_{(k)}\in{\mathbb{R}}^{n_k\times\prod_{j\neq k} n_j}$ 将第 $k$ 维作为行、其余维按字典序合并为列；**第 $k$ 切口展开** $X^{\langle k\rangle}\in{\mathbb{R}}^{(n_1\cdots n_k)\times(n_{k+1}\cdots n_d)}$ 将前 $k$ 维合并为行、后 $d-k$ 维合并为列。**模-$k$ 矩阵积** $\mathcal{Y} = \mathcal{X}\times_k U$ 等价于 $Y_{(k)} = U X_{(k)}$。
> 2. **规范多项分解**（CP，Canonical Polyadic）：将 $\mathcal{X}$ 写作最少个数的秩一纯张量之和
>
> $$
> \mathcal{X} = \sum_{r=1}^{R} a_r^{(1)} \otimes a_r^{(2)} \otimes \cdots \otimes a_r^{(d)},
> $$
>
>   最小项数 $R$ 称为 **CP 秩**，存储仅 $O(d n R)$。但 $d\ge 3$ 时 CP 秩计算 NP 难，且最佳低秩 CP 逼近集未必闭合（存在“边界秩”退化现象，求解器可能发散）。
> 3. **Tucker 分解与高阶 SVD**（HOSVD）：将 $\mathcal{X}$ 压缩为核心张量与各模正交因子阵之积
>
> $$
> \mathcal{X} = \mathcal{G}\times_1 U_1 \times_2 U_2 \times_3 \cdots \times_d U_d,
>     \qquad \mathcal{G}\in{\mathbb{R}}^{r_1\times\cdots\times r_d},\ U_k\in{\mathbb{R}}^{n_k\times r_k}.
> $$
>
>   多元秩 $(r_1,\dots,r_d)$ 由各模展开秩 $r_k = \operatorname{rank}(X_{(k)})$ 决定。HOSVD 仅需对每个 $X_{(k)}$ 取前 $r_k$ 个左奇异向量作 $U_k$，并令 $\mathcal{G} = \mathcal{X}\times_1 U_1^T\cdots\times_d U_d^T$，算法稳定且满足准最优误差界 $\sqrt{d}$；但核心张量 $\mathcal{G}$ 仍需 $O(r^d)$ 存储，高维下依旧呈指数增长。
> 4. **张量列车格式**（Tensor Train，TT）：将每个元素表示为 $d$ 个参数化矩阵的连乘积
>
> $$
> \mathcal{X}(i_1, i_2, \dots, i_d)
>     = G_1(i_1)\, G_2(i_2)\cdots G_d(i_d), \tag{4.12}
> $$
>
>   其中每个 $G_k(i_k)\in{\mathbb{R}}^{r_{k-1}\times r_k}$ 是三阶核心张量 $\mathcal{G}_k\in{\mathbb{R}}^{r_{k-1}\times n_k\times r_k}$ 的第 $i_k$ 张切片，边界**内部秩**固定为 $r_0 = r_d = 1$。只要内部 TT-秩 $r_k\le r$，总存储仅为 $\sum_{k=1}^d r_{k-1} n_k r_k = O(d n r^2)$，同时具备关于维数的线性扩展性与基于 SVD 的严格代数稳定性。

在深入 TT-SVD 之前，先用简洁的正交伸缩恒等式证明 HOSVD 的 $\sqrt{d}$ 准最优截断误差界，它与随后的 TT-SVD 误差分析形成鲜明呼应。

> [!IMPORTANT] 命题 4.14（高阶 SVD（HOSVD）的 $\sqrt{d}$ 准最优截断误差界）
> 设 $\mathcal{X}\in{\mathbb{R}}^{n_1\times\cdots\times n_d}$，对每个模态 $k=1,\dots,d$ 取模-$k$ 展开 $X_{(k)}$ 的前 $r_k$ 个左奇异向量组成正交因子 $U_k\in{\mathbb{R}}^{n_k\times r_k}$，令正交投影 $P_k \coloneqq U_k U_k^T$。则截断 HOSVD 逼近 $\widehat{\mathcal{X}}_{\mathrm{HO}} \coloneqq \mathcal{X}\times_1 P_1 \times_2 \cdots \times_d P_d$ 满足
>
> $$
> \|\mathcal{X} - \widehat{\mathcal{X}}_{\mathrm{HO}}\|_F^2
>   \le \sum_{k=1}^{d} \sum_{j > r_k} \sigma_j(X_{(k)})^2
>   \le d\,\min_{\operatorname{rank}(B_{(k)})\le r_k,\ \forall k}\,\|\mathcal{X} - \mathcal{B}\|_F^2. \tag{4.13}
> $$

**证明.** 将残差按模态逐个展开为伸缩和：

$$
\mathcal{X} - \widehat{\mathcal{X}}_{\mathrm{HO}}
  = \sum_{k=1}^{d} \mathcal{E}_k,
  \qquad
  \mathcal{E}_k \coloneqq \mathcal{X}\times_1 P_1 \cdots \times_{k-1} P_{k-1} \times_k (I - P_k).
$$

对任意 $1\le j < k\le d$，项 $\mathcal{E}_j$ 在第 $j$ 模上右端因子为 $I - P_j$，而项 $\mathcal{E}_k$ 在第 $j$ 模上含有因子 $P_j$；由 $(I - P_j)^T P_j = (I-P_j)P_j = 0$，两项沿模-$j$ 展开的内积恒为零，故 $\mathcal{E}_1,\dots,\mathcal{E}_d$ 在 Frobenius 内积下两两严格正交。应用勾股定理及正交投影不增范数性质（$\|P_i\|_2 \le 1$）得

$$
\|\mathcal{X} - \widehat{\mathcal{X}}_{\mathrm{HO}}\|_F^2
  = \sum_{k=1}^{d} \|\mathcal{E}_k\|_F^2
  \le \sum_{k=1}^{d} \|\mathcal{X}\times_k(I - P_k)\|_F^2
  = \sum_{k=1}^{d} \|(I - P_k)X_{(k)}\|_F^2
  = \sum_{k=1}^{d} \sum_{j > r_k} \sigma_j(X_{(k)})^2.
$$

最后，对任意满足多元秩不超过 $(r_1,\dots,r_d)$ 的候选张量 $\mathcal{B}$，其模-$k$ 展开秩不超过 $r_k$，由第 2 章 Eckart–Young–Mirsky 定理有 $\sum_{j>r_k}\sigma_j(X_{(k)})^2 \le \|X_{(k)}-B_{(k)}\|_F^2 = \|\mathcal{X}-\mathcal{B}\|_F^2$，对 $k=1,\dots,d$ 求和即证 (4.13)。 $\blacksquare$

下面完整证明 TT-SVD 算法的存在性与逐模态截断误差界——它把高阶张量的非凸逼近问题转化为 $d-1$ 次标准矩阵 SVD，且误差按平方和精确累加。

> [!IMPORTANT] 定理 4.15（TT-SVD 算法与逐模态截断误差界）
> 设 $\mathcal{X}\in{\mathbb{R}}^{n_1\times\cdots\times n_d}$。
>
> 1. **精确存在性**：存在精确 TT 表示 (4.12)，其内部秩满足 $r_k \le \operatorname{rank}(X^{\langle k\rangle})$（$k=1,\dots,d-1$）。
> 2. **TT-SVD 逐模态截断误差界**：执行 **TT-SVD 算法**——置 $C_1 \coloneqq \mathcal{X}, r_0 \coloneqq 1$；对 $k=1,\dots,d-1$，将剩余张量 $C_k$ 重排为矩阵 $M_k\in{\mathbb{R}}^{(r_{k-1} n_k)\times(n_{k+1}\cdots n_d)}$，对其作截断 SVD 分解 $M_k = U_k \Sigma_k V_k^T + E_k$（保留秩 $r_k$，截断误差 $\|E_k\|_F \le \varepsilon_k$），将 $U_k\in{\mathbb{R}}^{(r_{k-1}n_k)\times r_k}$ 重排为第 $k$ 个核心 $\mathcal{G}_k\in{\mathbb{R}}^{r_{k-1}\times n_k\times r_k}$，并传递 $C_{k+1} \coloneqq \Sigma_k V_k^T$；最终置 $\mathcal{G}_d \coloneqq C_d$。则所得 TT 张量 $\widehat{\mathcal{X}}$ 精确满足
>
> $$
> \|\mathcal{X} - \widehat{\mathcal{X}}\|_F
>     = \sqrt{\sum_{k=1}^{d-1} \|E_k\|_F^2}
>     \le \sqrt{\sum_{k=1}^{d-1} \varepsilon_k^2}. \tag{4.14}
> $$
>
>   特别地，若为达到总相对精度 $\delta$，在每个切口取截断阈值 $\varepsilon_k = \frac{\delta}{\sqrt{d-1}}\|\mathcal{X}\|_F$，则必有 $\|\mathcal{X} - \widehat{\mathcal{X}}\|_F \le \delta\|\mathcal{X}\|_F$；且在给定 TT-秩 $(r_1,\dots,r_{d-1})$ 下，TT-SVD 相对最优 TT 逼近 $\mathcal{X}_{\mathrm{best}}$ 满足准最优界 $\|\mathcal{X}-\widehat{\mathcal{X}}\|_F \le \sqrt{d-1}\,\|\mathcal{X}-\mathcal{X}_{\mathrm{best}}\|_F$。

**证明.** 对阶数 $d$ 作数学归纳（取 $\varepsilon_k = 0$ 时 (2) 即蕴含 (1)）。当 $d=2$ 时，TT-SVD 退化为对矩阵 $M_1 = X^{\langle 1\rangle}$ 执行单次截断 SVD，立即有 $\|\mathcal{X} - \widehat{\mathcal{X}}\|_F = \|E_1\|_F \le \varepsilon_1$。

设结论对一切 $d-1$ 阶张量均成立。考察 $d$ 阶张量 $\mathcal{X}$ 的第一步切口分解：$M_1 = X^{\langle 1\rangle} = U_1 C_2 + E_1$，其中 $U_1\in{\mathbb{R}}^{n_1\times r_1}$ 列标准正交（$U_1^T U_1 = I_{r_1}$），$C_2 = \Sigma_1 V_1^T \in {\mathbb{R}}^{r_1\times(n_2\cdots n_d)}$ 视作首维大小为 $r_1 n_2$ 的 $(d-1)$ 阶张量，而截断尾项 $E_1$ 由被丢弃的奇异分量构成，故满足严格列正交条件 $U_1^T E_1 = 0$。

后续第 $2,\dots,d-1$ 步 TT-SVD 仅对 $C_2$ 递归执行，产生对应的 $(d-1)$ 阶 TT 近似 $\widehat{C}_2$，并最终组装出 $\widehat{\mathcal{X}}^{\langle 1\rangle} = U_1 \widehat{C}_2$。按第一切口展开计算总误差平方：

$$
\|\mathcal{X} - \widehat{\mathcal{X}}\|_F^2
  = \|X^{\langle 1\rangle} - \widehat{\mathcal{X}}^{\langle 1\rangle}\|_F^2
  = \|U_1(C_2 - \widehat{C}_2) + E_1\|_F^2.
$$

因为 $U_1^T E_1 = 0$，两项的内积 $\operatorname{Tr}\bigl((C_2 - \widehat{C}_2)^T U_1^T E_1\bigr) = 0$。由 Frobenius 勾股定理与 $U_1$ 保范性立得

$$
\|\mathcal{X} - \widehat{\mathcal{X}}\|_F^2
  = \|U_1(C_2 - \widehat{C}_2)\|_F^2 + \|E_1\|_F^2
  = \|C_2 - \widehat{C}_2\|_F^2 + \|E_1\|_F^2.
$$

对 $(d-1)$ 阶张量 $C_2$ 应用归纳假设得 $\|C_2 - \widehat{C}_2\|_F^2 = \sum_{k=2}^{d-1} \|E_k\|_F^2$，代入上式即证得精确误差恒等式 (4.14)。

最后证明准最优界。注意到 $M_k$ 由 $X^{\langle k\rangle}$ 左乘若干行标准正交矩阵（形如 $(U_{k-1}^T\otimes I_{n_k})\cdots$，谱范数均为 $1$）得到，而左乘谱范数不超过 $1$ 的矩阵永不增大任意奇异值：$\sigma_j(M_k)\le \sigma_j(X^{\langle k\rangle})$。因此第 $k$ 步保留秩 $r_k$ 的截断尾能量满足

$$
\|E_k\|_F^2 = \sum_{j > r_k} \sigma_j(M_k)^2
  \le \sum_{j > r_k} \sigma_j(X^{\langle k\rangle})^2
  \le \|X^{\langle k\rangle} - \mathcal{X}_{\mathrm{best}}^{\langle k\rangle}\|_F^2
  = \|\mathcal{X} - \mathcal{X}_{\mathrm{best}}\|_F^2,
$$

最后一个不等式由第 2 章的 Eckart–Young–Mirsky 定理及 $\operatorname{rank}(\mathcal{X}_{\mathrm{best}}^{\langle k\rangle})\le r_k$ 给出。对 $k=1,\dots,d-1$ 求和并开方即得 $\|\mathcal{X}-\widehat{\mathcal{X}}\|_F \le \sqrt{d-1}\,\|\mathcal{X}-\mathcal{X}_{\mathrm{best}}\|_F$。 $\blacksquare$

#### 例 4.16（精确秩 $2$ 余弦张量列车与指标重排对 TT-秩的影响）

1. **$d$ 维余弦函数的精确秩 $2$ 张量列车**：离散函数 $f(x_1,\dots,x_d) = \cos(x_1 + \cdots + x_d)$ 在每个坐标轴取 $n$ 个网格点，完整张量有 $n^d$ 个条目。引入平面旋转矩阵 $R(\theta) \coloneqq \begin{pmatrix}\cos\theta & -\sin\theta \\ \sin\theta & \cos\theta\end{pmatrix}$，利用群同态 $R(x_1)\cdots R(x_d) = R(x_1+\cdots+x_d)$ 立即写出

$$
\cos(x_1 + \cdots + x_d)
    = e_1^T R(x_1) R(x_2)\cdots R(x_d) e_1.
$$

  取首核心 $G_1(i_1) = e_1^T R(x_{i_1})\in{\mathbb{R}}^{1\times 2}$、中间核心 $G_k(i_k) = R(x_{i_k})\in{\mathbb{R}}^{2\times 2}$、末核心 $G_d(i_d) = R(x_{i_d}) e_1\in{\mathbb{R}}^{2\times 1}$，全部内部秩严格等于 $2$，总存储仅 $4(d-2)n + 4n \le 4dn$ 个实数，即便 $d=100$ 也可高效精确计算。
2. **指标排序决定切口秩**：对 $4$ 阶二元指示张量 $\mathcal{X}_{i,j,k,l} \coloneqq \delta_{ik}\delta_{jl}$（$i,j,k,l\in\{0,1\}$），按 $(i,j,k,l)$ 排列时中间切口 $X^{\langle 2\rangle}$ 恰为 $4\times 4$ 单位阵 $I_4$，内部秩被迫达到 $4$；若重排指标顺序为 $(i,k,j,l)$，将强相关指标紧邻放置，中间切口退化为向量 $(1,0,0,1)^T$ 与自身的外积，中间内部秩降至 $1$。这揭示了张量网络排布中“局部化强相关性”的设计准则。

表 4.1 汇总了三类核心张量分解的存储缩放与数学稳定性。




**表 4.1：三类高阶张量分解（$d$ 阶，各模尺寸 $n$，秩参数 $r$）的结构与稳定性对比**


| 分解格式 | 存储复杂度 | 构造与稳定性 | 维数扩展性与局限 |
| --- | --- | --- | --- |
| CP 分解 | $O(dnr)$ | 交替最小二乘；最佳逼近未必存在 | 线性于 $d$，但数值可能病态发散 |
| Tucker / HOSVD | $O(r^d + dnr)$ | 逐模 SVD，准最优界 $\sqrt{d}$，稳定 | 适合低阶 $d\le 4$，高维仍呈指数增长 |
| Tensor Train | $O(dnr^2)$ | TT-SVD 逐切口正交 SVD，准最优 $\sqrt{d-1}$ | 线性于 $d$ 且数值稳定，秩依赖指标序 |

## 4.4 数值实验：随机化 SVD 幂迭代、杠杆分数 Nyström 与 TT-SVD 压缩

本节用纯 Python（NumPy / SciPy，固定随机种子 `default_rng(42)`）实现三合一高维计算实验：

1. 手写带 QR 重正交化的随机化 SVD（幂次 $q=0,1,2$），在 $300\times 200$ 缓慢衰减谱矩阵（$\sigma_j = j^{-0.7},\ j=1,\dots,200$）上将谱范数和 Frobenius 范数误差与对应的 Eckart–Young 最优值比较；
2. 在$200\times 200$ 半正定核矩阵（前五维主子空间具有高相干度）上比较均匀采样与按该子空间杠杆分数加权的不放回采样所得 Nyström 逼近的相对 Frobenius 误差，对照例 4.11；
3. 从零实现 TT-SVD 算法，将 $5$ 维函数张量 $f(x_1,\dots,x_5) = \frac{1}{1 + x_1 + \cdots + x_5}$（$6^5 = 7776$ 个条目）在相对误差预算 $\delta = 10^{-6}$ 下自动压缩并验证重构精度与压缩率。

### 手写随机化 SVD 幂迭代、杠杆分数 Nyström 与 TT-SVD 压缩验证

```python
import numpy as np

rng = np.random.default_rng(42)

# 1. 手写随机化 SVD (幂迭代 q = 0, 1, 2, 含 QR 重正交化)
def rand_svd(A, k, p=8, q=0, gen=rng):
    Omega = gen.normal(size=(A.shape[1], k + p))
    Y = A @ Omega
    Q, _ = np.linalg.qr(Y, mode="reduced")
    for _ in range(q):
        Z, _ = np.linalg.qr(A.T @ Q, mode="reduced")
        Q, _ = np.linalg.qr(A @ Z, mode="reduced")
    B = Q.T @ A
    Uh, s, Vt = np.linalg.svd(B, full_matrices=False)
    return (Q @ Uh[:, :k]) * s[:k], Vt[:k, :]

U0, _ = np.linalg.qr(rng.normal(size=(300, 200)))
V0, _ = np.linalg.qr(rng.normal(size=(200, 200)))
sig = (np.arange(1, 201, dtype=float)) ** (-0.7)
A = (U0 * sig) @ V0.T
k = 12
opt_2 = sig[k]
opt_f = np.linalg.norm(sig[k:])
print(f"Slow-decay SVD opt: e2={opt_2:.4f} eF={opt_f:.4f}")
prev_e2 = 1e9
for q in (0, 1, 2):
    L, Rt = rand_svd(A, k, p=8, q=q)
    E = A - L @ Rt
    e2 = np.linalg.norm(E, 2)
    ef = np.linalg.norm(E, "fro")
    assert e2 < prev_e2
    prev_e2 = e2
    print(f"  q={q}: e2={e2:.4f}({e2/opt_2:.2f}x) "
          f"eF={ef:.4f}({ef/opt_f:.2f}x)")
assert e2 < 1.05 * opt_2

# 2. 高相干 PSD 核矩阵: 均匀采样 vs 杠杆分数采样 Nystrom
n_pts, r_k = 200, 5
X = np.zeros((n_pts, r_k))
X[:194, 0] = 1.0 / np.sqrt(194.0)
X[194:, 1:] = rng.normal(size=(6, r_k - 1))
K = X @ X.T + 1e-4 * np.eye(n_pts)
Uk, sk, _ = np.linalg.svd(K, full_matrices=False)
lev = np.sum(Uk[:, :r_k] ** 2, axis=1)
prob_lev = lev / lev.sum()

def nystrom_err(K_mat, probs, ell, trials=25):
    errs = []
    nK = np.linalg.norm(K_mat, "fro")
    for _ in range(trials):
        idx = rng.choice(len(K_mat), size=ell,
                         replace=False, p=probs)
        C = K_mat[:, idx]
        W = K_mat[np.ix_(idx, idx)]
        w_val, w_vec = np.linalg.eigh(W)
        keep = w_val > 1e-12 * max(w_val.max(), 1.0)
        Vk = w_vec[:, keep]
        W_pinv = (Vk / w_val[keep]) @ Vk.T
        K_hat = C @ W_pinv @ C.T
        errs.append(np.linalg.norm(K_mat - K_hat, "fro") / nK)
    return float(np.median(errs))

e_uni = nystrom_err(K, np.full(n_pts, 1.0 / n_pts), ell=15)
e_lev = nystrom_err(K, prob_lev, ell=15)
assert e_lev < 0.01 * e_uni
print(f"Nystrom ell=15: unif={e_uni:.3e} lev={e_lev:.3e}")

# 3. 手写 TT-SVD 压缩 5 维函数张量 $f(x)=1/(1+\sum x_k)$
def tt_svd(tensor, rel_tol=1e-6):
    dims = tensor.shape
    d = len(dims)
    nrm = np.linalg.norm(tensor)
    eps_k = (rel_tol / np.sqrt(d - 1)) * nrm
    C = tensor.copy()
    cores, r_prev = [], 1
    for k_idx in range(d - 1):
        nk = dims[k_idx]
        M = C.reshape(r_prev * nk, -1)
        U, s, Vt = np.linalg.svd(M, full_matrices=False)
        tail = np.cumsum(s[::-1] ** 2)[::-1]
        rk = int(np.sum(tail > eps_k * eps_k))
        rk = max(1, min(rk, len(s)))
        cores.append(U[:, :rk].reshape(r_prev, nk, rk))
        C = (s[:rk, None] * Vt[:rk, :])
        r_prev = rk
    cores.append(C.reshape(r_prev, dims[-1], 1))
    return cores

def tt_full(cores):
    out = cores[0]
    for G in cores[1:]:
        out = np.tensordot(out, G, axes=([-1], [0]))
    return out.squeeze(axis=(0, -1))

grid = np.linspace(0.0, 1.0, 6)
mesh = np.meshgrid(*([grid] * 5), indexing="ij")
T5 = 1.0 / (1.0 + sum(mesh))
cores = tt_svd(T5, rel_tol=1e-6)
T5_rec = tt_full(cores)
rel_err = np.linalg.norm(T5 - T5_rec) / np.linalg.norm(T5)
ranks = [G.shape[2] for G in cores[:-1]]
n_params = sum(G.size for G in cores)
assert rel_err <= 1e-6
print(f"TT-SVD 5D (6^5={T5.size}): ranks={ranks}")
print(f"  params={n_params} ({T5.size/n_params:.1f}x) "
      f"rel_err={rel_err:.2e}")
```

**实际运行输出与解读**：

```text
Slow-decay SVD opt: e2=0.1661 eF=0.7811
  q=0: e2=0.3378(2.03x) eF=0.9548(1.22x)
  q=1: e2=0.1736(1.05x) eF=0.7903(1.01x)
  q=2: e2=0.1661(1.00x) eF=0.7817(1.00x)
Nystrom ell=15: unif=9.981e-01 lev=1.555e-04
TT-SVD 5D (6^5=7776): ranks=[5, 5, 5, 5]
  params=510 (15.2x) rel_err=2.34e-07
```

实验结果从三个维度印证了本章的核心定理：(1) 在奇异值按 $j^{-0.7}$ 缓慢衰减的矩阵上，无幂迭代（$q=0$）的随机化 SVD 谱范数误差为 $0.3378$，达到 Eckart–Young 最优值 $\sigma_{13}=0.1661$ 的 $2.03$ 倍；加入 $q=1$ 步幂迭代即压至 $1.05$ 倍（$0.1736$），$q=2$ 步时谱误差与 Frobenius 误差双双逼近 $1.00$ 倍理论最优值（$0.1661$ 与 $0.7817$），展示了幂迭代改善本例低秩逼近的效果；(2) 在主子空间高度相干的核矩阵上，均匀抽取 $15$ 列的中位相对 Frobenius 误差高达 $9.981\times 10^{-1}$（近乎完全失效），而杠杆分数采样降至 $1.555\times 10^{-4}$（精度提升逾 $6400$ 倍）；(3) 手写 TT-SVD 对 $5$ 维倒数和函数张量（$7776$ 个条目）自动检出内部秩 $[5,5,5,5]$，仅用 $510$ 个参数实现 $15.2$ 倍压缩，重构相对误差 $2.34\times 10^{-7}$ 严格落在定理 4.15 的 $10^{-6}$ 预算内。

> [!NOTE] 多维视角与跨卷贯通：随机投影、多重线性代数与高维计算
> 随机数值线性代数与张量网络将传统确定性分解推广至大规模数据与高维物理计算，与全书前后紧密衔接：
>
> 1. **代数与概率接口**：第 4.3 节的张量模态积、CP 与张量列车是卷四第 1 章多重线性空间与张量积的算法化落地；第 4.1 节的遗忘子空间嵌入与随机草图浓度界，将在卷七第 4 章高维概率中由 Johnson–Lindenstrauss 引理与矩阵 Bernstein 不等式给出严格非渐近尾概率证明。
> 2. **数值线代与快速算子接口**：定理 4.3 直接以第 2 章 Eckart–Young–Mirsky 定理为基准，并为第 3 章层次低秩矩阵（$\mathcal{H}$-矩阵）的远场非对角块提供无需解析展开的黑盒低秩压缩算法。
> 3. **统计学习与深度学习接口**：第 4.2 节的 Nyström 逼近与脊杠杆分数采样是第 6 章大规模核岭回归与第 10 章高斯过程加速的核心方法，而低秩投影与张量列车分解广泛用于第 17 章大规模神经网络权重压缩、低秩微调与高维偏微分方程求解。

## 本章习题

1. **4.1** **[基础]**  设目标秩 $k=8$、过采样数 $p=5$。由定理 4.3 计算高斯草图值域逼近的期望*平方* Frobenius 误差因子与均方根误差因子；再说明若矩阵精确满足 $\operatorname{rank}(A)=k$，取零过采样 $p=0$（仅抽 $k$ 列高斯测试向量）为何已能以概率 $1$ 精确恢复 $A$。
2. **4.2** **[基础]**  设 $A\in{\mathbb{R}}^{m\times n}$ 秩为 $r$，证明其第 $i$ 行杠杆分数 $\ell_i(A)$ 与列空间标准正交基的选取无关，满足 $0\le\ell_i(A)\le 1$ 且 $\sum_{i=1}^m \ell_i(A) = r$；再说明在 $A$ 右乘任意可逆方阵 $T\in\mathrm{GL}(n,{\mathbb{R}})$ 后，所有行的杠杆分数保持不变。
3. **4.3** **[进阶]**  构造显式反例说明：若草图矩阵 $S$ 仅在 $\operatorname{range}(A)$ 上满足精确等距（$\|SAx\|_2=\|Ax\|_2$），却未覆盖右端向量 $b$，则草图最小二乘解 $\widehat{x}=\operatorname*{arg\,min}_x\|S(Ax-b)\|_2$ 的真实残差 $\|A\widehat{x}-b\|_2$ 仍可任意大；同时解释为何草图预条件（命题 4.2(2)）却仅需 $S$ 嵌入 $\operatorname{range}(A)$ 即可保证精确收敛。
4. **4.4** **[进阶]**  设三阶张量 $\mathcal{X}\in{\mathbb{R}}^{n_1\times n_2\times n_3}$。证明其 CP 秩不小于任一模展开矩阵的秩，即 $\operatorname{rank}_{\mathrm{CP}}(\mathcal{X}) \ge \max\bigl(\operatorname{rank} X_{(1)},\,\operatorname{rank} X_{(2)},\,\operatorname{rank} X_{(3)}\bigr)$；再对由两张切片 $A = \begin{pmatrix}0&1\\1&0\end{pmatrix}$ 与 $B = \begin{pmatrix}1&0\\0&0\end{pmatrix}$ 构成的 $2\times 2\times 2$ 对称张量，严格证明其三个模展开秩皆为 $2$ 而 CP 秩恰为 $3$。
5. **4.5** **[挑战]**  设固定矩阵 $E\in{\mathbb{R}}^{m\times n}$，随机向量 $g\sim\mathcal{N}(0, I_n)$。利用 $E$ 的奇异值分解与标准正态旋转不变性，严格证明 $\mathbb{E}\|Eg\|_2^2 = \|E\|_F^2$ 以及方差恒等式 $\operatorname{Var}(\|Eg\|_2^2) = 2\|E^T E\|_F^2 \le 2\|E\|_F^4$；由此说明平均 $s$ 次独立随机探针可使相对标准差降至不超过 $\sqrt{2/s}$，并解释为何将原训练草图 $\Omega$ 用作探针会完全失效。
6. **4.6** **[编程]**  编写自包含 Python 程序验证两项高维随机与张量性质：（a）利用例 4.16 的精确秩 $2$ 旋转张量列车计算 $d=100$ 维函数 $\cos(x_1+\cdots+x_{100})$（取等距网格点 $x_j = \frac{j-1}{99},\ j=1,\dots,100$），与精确值 $\cos(50)$ 比对并验证双精度误差 $< 10^{-12}$；（b）对 $8$ 节点环形三点平滑算子 $S$（对角 $1/2$、左右邻各 $1/4$，真迹 $\operatorname{Tr}(S)=4$），先穷举全部 $2^8 = 256$ 个 Rademacher 符号向量核验单次 Hutchinson 估计 $Q = z^T S z$ 的精确均值 $4$、方差 $2$ 与取值集 $\{0,2,4,6,8\}$，再以固定种子蒙特卡罗模拟 $s=32$ 组平均核对标准差 $1/4$。
