# 第 3 章 稀疏系统、Krylov、多重网格与积分方程

> [!TIP] 从矩阵分解到算子黑盒：稀疏填充、子空间投影与多尺度耦合
> 在三维偏微分方程有限差分或有限元离散中，系数矩阵 $A\in{\mathbb{R}}^{N\times N}$ 的规模常达到 $N=10^6\sim 10^8$，但每行仅含十余个非零元。若直接套用第 2 章的稠密 Cholesky 分解，$O(N^3)$ 算术代价与 $O(N^2)$ 存储均远超常规计算与内存上限；即使采用稀疏消元，消去一个网格点也会在原本不相邻的邻点之间制造大量**填充元**（fill-in）。
>
> 突破规模限制的关键转变，是放弃显式求逆或完整因子分解，仅把 $A$ 视作可高效执行矩阵-向量乘 $v\mapsto Av$（代价 $O(N)$）的线性算子，通过反复查询当前**残差** $r_k = b - Ax_k$ 的信息逼近真解。本章构建大规模科学计算的四类核心方法：
>
> 1. **Krylov 子空间投影**：建立共轭梯度法（CG）的三项短递推与 $O(\sqrt{\kappa})$ 切比雪夫收敛界，以及面向非对称系统的 Arnoldi/GMRES 最小残差法；
> 2. **预条件与区域分解**：通过不完全分解与 Schwarz 重叠子域求解压缩谱条件数；
> 3. **几何与代数多重网格**：以光滑子消除高频误差、粗空间投影消除低频误差，证明严格网格无关的二网格收敛恒等式并实现最优 $O(N)$ 复杂度；
> 4. **边界积分方程与无矩阵计算**：利用远场核函数解析可分性构建快速多极子（FMM）与层次低秩矩阵，并以无 Jacobian Newton–Krylov（JFNK）贯通非线性偏微分方程求解。

## 3.1 稀疏填充与 Krylov 子空间方法

当对称正定矩阵 $A$ 的非零结构对应无向图 $G=(V,E)$ 时，消去顶点 $v$ 相当于把 $v$ 的所有未消元邻点两两连成完全图（对应第 2 章 Cholesky 消元中的外积项 $vv^T/\alpha$），新增边即稀疏因子 $L$ 中的填充元。重排未知量顺序 $P A P^T$ 可极大缓解填充。

> [!NOTE] 定义 3.1（嵌套剖分、能量范数与 Krylov 子空间）
> 1. **嵌套剖分**（nested dissection）：对平面或网格图递归选取小规模点分隔集将图拆分为互不相连的子域，先编号各子域内部节点、最后编号分隔集节点。在二维 $n\times n$ 网格（$N=n^2$）上，嵌套剖分将 Cholesky 存储从 $O(N^{3/2})$ 降至 $O(N\log N)$、计算量降至 $O(N^{3/2})$；但在三维 $n\times n\times n$ 网格（$N=n^3$）上因平面分隔集含 $O(n^2)=O(N^{2/3})$ 个点，直接消元代价仍高达 $O(N^2)$，迫使大规模三维问题全面转向迭代法。
> 2. **能量内积与 Krylov 子空间**：对线性系统 $Ax_* = b$（$A\in{\mathbb{R}}^{n\times n}$）与初值 $x_0$，记初始残差 $r_0 \coloneqq b - A x_0$，第 $k$ 阶**Krylov 子空间**定义为
>
> $$
> \mathcal{K}_k(A, r_0)
>     \coloneqq \operatorname{span}\{r_0,\, A r_0,\, \dots,\, A^{k-1} r_0\}.
> $$
>
>   当 $A$ 对称正定时，定义**能量内积** $\langle u,v\rangle_A \coloneqq u^T A v$ 与**能量范数** $\|u\|_A \coloneqq \sqrt{u^T A u}$。极小化二次泛函 $\varphi(x) \coloneqq \frac{1}{2}x^T A x - b^T x$ 与极小化能量误差 $\|x-x_*\|_A^2$ 完全等价，因配方恒有 $\varphi(x) = \frac{1}{2}\|x-x_*\|_A^2 - \frac{1}{2}\|x_*\|_A^2$。

对对称正定系统，在仿射子空间 $x_0 + \mathcal{K}_k(A,r_0)$ 内极小化能量误差即得到共轭梯度法。虽然优化空间维数随 $k$ 线性增长，但对称性使全部正交约束简化为只需常数内存的三项短递推。

> [!IMPORTANT] 定理 3.2（共轭梯度法（CG）的能量最优性与三项递推）
> 设 $A\in{\mathbb{R}}^{n\times n}$ 对称正定，$x_0\in{\mathbb{R}}^n$，$r_0 \coloneqq b - A x_0 \neq 0$，置 $p_0 \coloneqq r_0$。定义**共轭梯度迭代**：只要 $r_k \neq 0$，依次计算
>
> $$
> \begin{align*}
> \alpha_k &= \frac{r_k^T r_k}{p_k^T A p_k},
>   & x_{k+1} &= x_k + \alpha_k p_k,
>   & r_{k+1} &= r_k - \alpha_k A p_k, \tag{3.1}\\
>   \beta_k &= \frac{r_{k+1}^T r_{k+1}}{r_k^T r_k},
>   & p_{k+1} &= r_{k+1} + \beta_k p_k. \tag{3.2}
> \end{align*}
> $$
>
> 则在精确算术下，对每个尚未终止的步数 $k\ge 1$，同时成立：
>
> 1. **张成与正交/共轭性**：$\operatorname{span}\{r_0,\dots,r_{k-1}\} = \operatorname{span}\{p_0,\dots,p_{k-1}\} = \mathcal{K}_k(A,r_0)$，且对所有 $0\le i < j \le k-1$ 有残差正交 $r_i^T r_j = 0$ 与搜索方向 $A$-共轭 $p_i^T A p_j = 0$。
> 2. **Galerkin 正交与能量最优性**：$r_k \perp \mathcal{K}_k(A,r_0)$，且 $x_k$ 是仿射空间 $x_0 + \mathcal{K}_k(A,r_0)$ 上能量误差 $\|x-x_*\|_A$ 的唯一极小解。
> 3. **有限步终止**：若 $A$ 仅有 $m\le n$ 个互异特征值，则 CG 至多在 $m$ 步内求得精确解 $x_*$。

**证明.** 对 $k$ 施以强数学归纳。当 $k=1$ 时，$\operatorname{span}\{r_0\}=\operatorname{span}\{p_0\}=\mathcal{K}_1$。由 $r_1 = r_0 - \alpha_0 A p_0$ 与 $\alpha_0 = \frac{r_0^T r_0}{p_0^T A p_0}$ 得 $r_0^T r_1 = r_0^T r_0 - \alpha_0 r_0^T A r_0 = 0$；若 $r_1\neq 0$，则由 $\beta_0 = \frac{r_1^T r_1}{r_0^T r_0}$ 与 $A p_0 = \frac{1}{\alpha_0}(r_0 - r_1)$ 得

$$
p_1^T A p_0 = (r_1 + \beta_0 p_0)^T A p_0
  = \frac{1}{\alpha_0} r_1^T(r_0 - r_1) + \frac{r_1^T r_1}{r_0^T r_0}\, p_0^T A p_0
  = -\frac{r_1^T r_1}{\alpha_0} + \frac{r_1^T r_1}{\alpha_0} = 0.
$$

假设结论对 $1,\dots,k$ 均成立且 $r_k \neq 0$。因 $r_k \perp \mathcal{K}_k$ 而 $r_k\neq 0$，故 $r_k\notin \mathcal{K}_k$；又 $r_k = r_{k-1} - \alpha_{k-1} A p_{k-1}\in \mathcal{K}_{k+1}$，从而 $\mathcal{K}_{k+1} = \operatorname{span}\{r_0,\dots,r_k\} = \operatorname{span}\{p_0,\dots,p_k\}$。

首先验证 $r_{k+1}\perp \mathcal{K}_{k+1}$。注意到 $r_k^T p_k = r_k^T(r_k + \beta_{k-1}p_{k-1}) = r_k^T r_k$（因 $p_{k-1}\in\mathcal{K}_k$），故

$$
r_k^T r_{k+1} = r_k^T r_k - \alpha_k (r_k^T A p_k).
$$

又因 $p_k - r_k = \beta_{k-1} p_{k-1}$ 与 $p_k$ 呈 $A$-共轭（$p_{k-1}^T A p_k = 0$），有 $r_k^T A p_k = p_k^T A p_k$，从而 $r_k^T r_{k+1} = r_k^T r_k - \alpha_k p_k^T A p_k = 0$。对任意 $0\le j < k$，

$$
r_j^T r_{k+1} = r_j^T r_k - \alpha_k r_j^T A p_k = -\alpha_k (A r_j)^T p_k.
$$

因为 $r_j\in\mathcal{K}_{j+1}$，所以 $A r_j \in \mathcal{K}_{j+2} \subseteq \mathcal{K}_{k+1}$。实际更细地，$A r_j$ 可写成 $A(p_j - \beta_{j-1} p_{j-1})$（约定 $\beta_{-1}=0$），而 $p_k$ 已与所有 $p_0,\dots,p_{k-1}$ 呈 $A$-共轭，故 $(A r_j)^T p_k = p_j^T A p_k - \beta_{j-1} p_{j-1}^T A p_k = 0$。于是 $r_{k+1} \perp \operatorname{span}\{r_0,\dots,r_k\} = \mathcal{K}_{k+1}$。

其次验证 $p_{k+1}$ 与所有 $p_0,\dots,p_k$ 呈 $A$-共轭（设 $r_{k+1}\neq 0$）。对 $j=k$，利用 $A p_k = \frac{1}{\alpha_k}(r_k - r_{k+1})$ 与 $r_{k+1}^T r_k = 0$ 得

$$
p_{k+1}^T A p_k = r_{k+1}^T \frac{r_k - r_{k+1}}{\alpha_k} + \beta_k p_k^T A p_k
  = -\frac{r_{k+1}^T r_{k+1}}{\alpha_k} + \frac{r_{k+1}^T r_{k+1}}{r_k^T r_k}\cdot\frac{r_k^T r_k}{\alpha_k} = 0.
$$

对 $0\le j < k$，$p_{k+1}^T A p_j = r_{k+1}^T (A p_j) + \beta_k p_k^T A p_j$；由归纳假设 $p_k^T A p_j = 0$，且 $A p_j \in \mathcal{K}_{j+2}\subseteq \mathcal{K}_{k+1}$ 而 $r_{k+1}\perp\mathcal{K}_{k+1}$，故 $r_{k+1}^T A p_j = 0$，从而 $p_{k+1}^T A p_j = 0$。归纳证毕 (1)。

对 (2)，任意 $x\in x_0+\mathcal{K}_k$ 可写为 $x = x_k + w$（$w\in\mathcal{K}_k$）。因 $A(x_*-x_k) = r_k \perp w$，能量勾股定理给出

$$
\|x - x_*\|_A^2 = \|x_k - x_* + w\|_A^2
  = \|x_k - x_*\|_A^2 + \|w\|_A^2 - 2 w^T r_k
  = \|x_k - x_*\|_A^2 + \|w\|_A^2,
$$

当且仅当 $w=0$ 即 $x=x_k$ 时取得唯一极小值。对 (3)，若 $A$ 仅有 $m$ 个互异特征值 $\mu_1,\dots,\mu_m$，则最小多项式 $q(t)=\prod_{i=1}^m (1 - t/\mu_i)$ 满足 $q(0)=1$ 且 $q(A)=0$，由下述多项式等价刻画即知 $\|x_m - x_*\|_A \le \|q(A)e_0\|_A = 0$。 $\blacksquare$

由能量最优性，可立即导出共轭梯度法的经典切比雪夫（Chebyshev）收敛速率界——迭代步数仅按 $\sqrt{\kappa_2(A)}$ 而非最速下降法的 $\kappa_2(A)$ 增长。

> [!IMPORTANT] 定理 3.3（共轭梯度法的切比雪夫收敛界）
> 设 $A\in{\mathbb{R}}^{n\times n}$ 对称正定，特征值全部落于区间 $[\lambda_{\min}, \lambda_{\max}]$（$0 < \lambda_{\min} < \lambda_{\max}$），记条件数 $\kappa \coloneqq \lambda_{\max}/\lambda_{\min}$。则 CG 第 $k$ 步的误差 $e_k \coloneqq x_* - x_k$ 满足
>
> $$
> \|e_k\|_A
>   \le 2\left(\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}\right)^k \|e_0\|_A. \tag{3.3}
> $$

**证明.** 任意 $x\in x_0 + \mathcal{K}_k(A,r_0)$ 均形如 $x = x_0 + q_{k-1}(A)r_0$，其中 $\deg q_{k-1}\le k-1$。利用 $r_0 = A e_0$，对应的误差为

$$
x_* - x = e_0 - A q_{k-1}(A) e_0 = p(A) e_0,
  \qquad p(t) \coloneqq 1 - t\,q_{k-1}(t).
$$

因此 $p$ 遍历所有次数不超过 $k$ 且满足归一化条件 $p(0)=1$ 的实多项式集合 $\mathcal{P}_k^1$。设 $A$ 的正交特征基为 $\{u_j\}_{j=1}^n$（特征值 $\lambda_j$），将初误差展开为 $e_0 = \sum_{j=1}^n c_j u_j$，则 $\|e_0\|_A^2 = \sum_{j=1}^n \lambda_j c_j^2$，且对任意 $p\in\mathcal{P}_k^1$ 有

$$
\|p(A) e_0\|_A^2 = \sum_{j=1}^{n} \lambda_j\, p(\lambda_j)^2 c_j^2
  \le \Bigl(\max_{1\le j\le n} |p(\lambda_j)|\Bigr)^2 \|e_0\|_A^2.
$$

结合定理 3.2(2) 的最优性得

$$
\frac{\|e_k\|_A}{\|e_0\|_A}
  \le \min_{p\in\mathcal{P}_k^1} \max_{\lambda\in[\lambda_{\min},\lambda_{\max}]} |p(\lambda)|.
$$

引入第 $k$ 阶第一类切比雪夫多项式 $T_k(s)$，其在 $[-1,1]$ 上满足 $T_k(\cos\theta)=\cos(k\theta)$（故 $|T_k(s)|\le 1$），在 $|s|>1$ 处满足显式 Joukowski 恒等式

$$
T_k\!\left(\frac{z + z^{-1}}{2}\right) = \frac{z^k + z^{-k}}{2}, \qquad z > 0.
$$

作仿射变换 $s(\lambda) \coloneqq \frac{\lambda_{\max} + \lambda_{\min} - 2\lambda}{\lambda_{\max} - \lambda_{\min}}$，将 $[\lambda_{\min},\lambda_{\max}]$ 映至 $[-1,1]$，并将原点 $0$ 映至

$$
s_0 \coloneqq s(0) = \frac{\lambda_{\max} + \lambda_{\min}}{\lambda_{\max} - \lambda_{\min}} = \frac{\kappa + 1}{\kappa - 1} > 1.
$$

构造测试多项式 $p_k^*(\lambda) \coloneqq \frac{T_k(s(\lambda))}{T_k(s_0)} \in \mathcal{P}_k^1$。其在 $[\lambda_{\min},\lambda_{\max}]$ 上的最大值不超过 $\frac{1}{T_k(s_0)}$。令 $z \coloneqq \frac{\sqrt{\kappa}+1}{\sqrt{\kappa}-1} > 1$，直接验算得

$$
\frac{z + z^{-1}}{2}
  = \frac{1}{2}\left(\frac{\sqrt{\kappa}+1}{\sqrt{\kappa}-1} + \frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}\right)
  = \frac{\kappa + 1}{\kappa - 1} = s_0.
$$

于是 $T_k(s_0) = \frac{1}{2}(z^k + z^{-k}) > \frac{1}{2} z^k$，取倒数即得

$$
\frac{\|e_k\|_A}{\|e_0\|_A}
  \le \frac{1}{T_k(s_0)}
  < 2 z^{-k}
  = 2\left(\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}\right)^k.
$$ $\blacksquare$

当 $A$ 非对称或不定时，CG 的能量极小化论证一般不再适用。对称不定系统仍可用 Lanczos 短递推实现 MINRES；一般非对称系统则可用 Arnoldi 过程与广义最小残差法。

> [!NOTE] 定义 3.4（Arnoldi / Lanczos 过程与 GMRES）
> 设 $A\in{\mathbb{R}}^{n\times n}$ 为一般非奇异矩阵，初始残差 $r_0 = b - A x_0 \neq 0$，$\beta \coloneqq \|r_0\|_2$，$v_1 \coloneqq r_0/\beta$。
>
> 1. **Arnoldi 过程**：在第 $j=1,\dots,k$ 步，将 $w = A v_j$ 对已有标准正交基 $v_1,\dots,v_j$ 作修正 Gram–Schmidt 正交化：$h_{ij} = v_i^T w$，$w \leftarrow w - h_{ij} v_i$（$i=1,\dots,j$），置 $h_{j+1,j} = \|w\|_2$ 及 $v_{j+1} = w / h_{j+1,j}$（若 $h_{j+1,j}=0$ 则称为**幸运中断**，当前子空间已为 $A$-不变子空间且含精确校正量 $x_*-x_0$）。整理得 **Arnoldi 关系**
>
> $$
> A V_k = V_{k+1} \overline{H}_k, \tag{3.4}
> $$
>
>   其中 $V_k = [v_1,\dots,v_k]\in{\mathbb{R}}^{n\times k}$ 列标准正交，$\overline{H}_k\in{\mathbb{R}}^{(k+1)\times k}$ 为上 Hessenberg 矩阵。当 $A$ 对称时，$H_k = V_k^T A V_k$ 既对称又上 Hessenberg，故自动退化为三对角阵 $T_k$，此时 Arnoldi 化简为三项递推的 **Lanczos 过程**，$T_k$ 的特征对（Ritz 对）可高效逼近大型稀疏对称矩阵的极端特征值。
> 2. **GMRES（广义最小残差法）**：第 $k$ 步在 $x_0 + \mathcal{K}_k(A,r_0)$ 内极小化欧氏残差范数：
>
> $$
> x_k \coloneqq \operatorname*{arg\,min}_{x\in x_0 + \mathcal{K}_k(A,r_0)} \|b - A x\|_2.
> $$
>
>   因内存与正交化代价随 $k$ 按 $O(kn)$ 与 $O(k^2 n)$ 增长，实用中常每 $m$ 步清空基向量、以 $x_m$ 为新初值重启，称为**重启 GMRES($m$)**。

> [!IMPORTANT] 命题 3.5（GMRES 的最小残差化归与收敛界）
> 在定义 3.4 下，若 Arnoldi 过程前 $k$ 步未发生中断，则：
>
> 1. **Hessenberg 最小二乘化归**：记 $x = x_0 + V_k y$（$y\in{\mathbb{R}}^k$），则 GMRES 解满足 $x_k = x_0 + V_k y_k$，其中
>
> $$
> y_k = \operatorname*{arg\,min}_{y\in{\mathbb{R}}^k} \bigl\|\beta e_1 - \overline{H}_k y\bigr\|_2, \tag{3.5}
> $$
>
>   且最优残差满足单调不增性 $\|r_k\|_2 = \|\beta e_1 - \overline{H}_k y_k\|_2 \le \|r_{k-1}\|_2$。每次递增 $k\to k+1$ 只需新增一个 Givens 旋转即可将 $\overline{H}_k$ 增量约化为上三角阵并实时读出 $\|r_k\|_2$，无须显式回代 $x_k$。
> 2. **多项式收敛上界**：若 $A = W\Lambda W^{-1}$ 可对角化，则
>
> $$
> \frac{\|r_k\|_2}{\|r_0\|_2}
>     \le \kappa_2(W)\,\min_{p\in\mathcal{P}_k^1}\max_{\lambda\in\Lambda(A)} |p(\lambda)|.
> $$

**证明.** (1) 将 $x = x_0 + V_k y$ 代入残差，结合 $r_0 = \beta V_{k+1} e_1$ 与 Arnoldi 关系 (3.4) 得

$$
b - A x = r_0 - A V_k y = V_{k+1}(\beta e_1 - \overline{H}_k y).
$$

因 $V_{k+1}$ 列标准正交（$V_{k+1}^T V_{k+1} = I_{k+1}$），左乘 $V_{k+1}$ 严格保持欧氏范数不变，故 $\|b-Ax\|_2 = \|\beta e_1 - \overline{H}_k y\|_2$，即得 (3.5)。由于 $\mathcal{K}_{k-1}\subseteq \mathcal{K}_k$，极小值单调不增。

(2) 仿照定理 3.3，任意 $x\in x_0 + \mathcal{K}_k$ 的残差形如 $p(A)r_0$（$p\in\mathcal{P}_k^1$），由最小残差性质得

$$
\|r_k\|_2 = \min_{p\in\mathcal{P}_k^1} \|p(A)r_0\|_2
  = \min_{p\in\mathcal{P}_k^1} \|W p(\Lambda) W^{-1} r_0\|_2
  \le \kappa_2(W)\,\min_{p\in\mathcal{P}_k^1}\max_{\lambda\in\Lambda(A)}|p(\lambda)|\,\|r_0\|_2.
$$ $\blacksquare$

当矩阵既对称又不定（如有限元鞍点系统、约束优化 KKT 矩阵），或问题为大规模稀疏超定最小二乘 $\min_x\|Ax-b\|_2$ 时，标准 CG 不再适用，而完整 GMRES 需 $O(kn)$ 存储；借助对称 Lanczos 与 Golub–Kahan 双对角化，可在保持最优投影性质的同时重获常数内存的短递推算法。

> [!IMPORTANT] 定理 3.6（对称不定最小残差法（MINRES）与稀疏最小二乘 LSQR 算法）
> 1. **MINRES（最小残差法）**：设 $A\in{\mathbb{R}}^{n\times n}$ 对称（允许不定），初残差 $r_0 = b - A x_0 \neq 0$，$\beta_1 \coloneqq \|r_0\|_2$，$v_1 \coloneqq r_0/\beta_1$。在递推中断前，由三项 Lanczos 递推生成列标准正交基 $V_{k+1}$ 与 $(k+1)\times k$ 对称三对角扩充阵 $\overline{T}_k$，满足 $A V_k = V_{k+1} \overline{T}_k$。在 $x_0 + \mathcal{K}_k(A,r_0)$ 内极小化欧氏残差 $\|b - A x\|_2$ 等价于
>
> $$
> y_k = \operatorname*{arg\,min}_{y\in{\mathbb{R}}^k} \bigl\|\beta_1 e_1 - \overline{T}_k y\bigr\|_2,
>     \qquad x_k = x_0 + V_k y_k.
> $$
>
>   用逐列 Givens 旋转对 $\overline{T}_k$ 作增量 QR 分解，所得上三角阵 $\overline{R}_k$ 仅有主对角线与两条超对角线非零（带宽为 $3$），因此可定义辅助方向 $W_k \coloneqq V_k R_k^{-1}$ 按三项短递推实时更新 $x_k$，内存严格为 $O(n)$，单步仅需一次 $Av$ 运算；且残差满足单调递减界 $\|r_k\|_2 \le \|r_0\|_2 \min_{p\in\mathcal{P}_k^1}\max_{\lambda\in\Lambda(A)}|p(\lambda)|$。
> 2. **LSQR（基于 Golub–Kahan 双对角化的稀疏最小二乘）**：对大型稀疏最小二乘 $\min_{x\in{\mathbb{R}}^n}\|Ax-b\|_2$（$A\in{\mathbb{R}}^{m\times n}$，$A^Tb\ne 0$，否则 $x=0$ 已最优），置 $\beta_1 u_1 = b$、$\alpha_1 v_1 = A^T u_1$（满足 $\|u_1\|_2 = \|v_1\|_2 = 1$），对 $j=1,\dots,k$ 在递推中断前执行 **Golub–Kahan 双对角化**（Golub–Kahan bidiagonalization）：
>
> $$
> \beta_{j+1} u_{j+1} = A v_j - \alpha_j u_j,
>     \qquad
>     \alpha_{j+1} v_{j+1} = A^T u_{j+1} - \beta_{j+1} v_j, \tag{3.6}
> $$
>
>   其中 $\beta_{j+1},\alpha_{j+1}\ge 0$ 使 $\|u_{j+1}\|_2 = \|v_{j+1}\|_2 = 1$。记 $U_{k+1}=[u_1,\dots,u_{k+1}]$、$V_k=[v_1,\dots,v_k]$ 与 $(k+1)\times k$ 下双对角阵 $B_k$（对角元 $\alpha_1,\dots,\alpha_k$，次对角元 $\beta_2,\dots,\beta_{k+1}$），则精确成立
>
> $$
> A V_k = U_{k+1} B_k,
>     \qquad
>     A^T U_{k+1} = V_k B_k^T + \alpha_{k+1} v_{k+1} e_{k+1}^T. \tag{3.7}
> $$
>
>   令 $x_k = V_k y_k \in \mathcal{K}_k(A^T A, A^T b)$，其中 $y_k \coloneqq \operatorname*{arg\,min}_{y\in{\mathbb{R}}^k}\|B_k y - \beta_1 e_1\|_2$，则 $x_k$ 严格极小化 $x\in\mathcal{K}_k(A^T A, A^T b)$ 上的残差范数 $\|Ax-b\|_2$，且通过对 $B_k$ 施加增量 Givens 旋转可用两项短递推在 $O(m+n)$ 内存内更新 $x_k$。对满列秩的 $A$，在精确算术下 LSQR 与正规方程共轭梯度法（CGNR）产生相同迭代列（误差收敛率由 $\sqrt{\kappa_2(A^T A)} = \kappa_2(A)$ 控制），但在有限精度下完全避免显式构造 $A^T A$ 所致的条件数平方退化。

**证明.** (1) 因 $A$ 对称，Arnoldi 关系退化为 $A V_k = V_{k+1}\overline{T}_k$。仿照命题 3.5，对 $x = x_0 + V_k y$ 有 $\|b-Ax\|_2 = \|V_{k+1}(\beta_1 e_1 - \overline{T}_k y)\|_2 = \|\beta_1 e_1 - \overline{T}_k y\|_2$。由于 $\overline{T}_k$ 只有第一副对角线非零，第 $j$ 步仅需一个平面 Givens 旋转消去 $(j+1,j)$ 元，最多影响第 $j, j+1$ 行的非零列 $j, j+1, j+2$，故上三角阵 $R_k$ 仅含对角与上两条超对角线；令 $W_k = V_k R_k^{-1}$ 满足 $W_k R_k = V_k$，比较第 $k$ 列即得 $w_k = \frac{1}{r_{kk}}(v_k - r_{k-1,k} w_{k-1} - r_{k-2,k} w_{k-2})$，再由 $x_k = x_0 + W_k (R_k y_k)$ 仅需累加末项即可更新 $x_k$，无需存储完整历史基 $V_k$。

(2) 对递推 (3.6) 用数学归纳法易验证 $U_{k+1}^T U_{k+1} = I_{k+1}$ 与 $V_k^T V_k = I_k$（以 $j=1$ 为例：$u_1^T(A v_1 - \alpha_1 u_1) = (A^T u_1)^T v_1 - \alpha_1 = \alpha_1 v_1^T v_1 - \alpha_1 = 0$，一般步由三项正交归纳类似可得），并由 $v_1 \propto A^T b$ 与交替乘 $A, A^T$ 知 $\operatorname{range}(V_k) = \mathcal{K}_k(A^T A, A^T b)$。将递推 (3.6) 写成矩阵形式立得 (3.7)。于是对任意 $x = V_k y \in \mathcal{K}_k(A^T A, A^T b)$，结合 $b = \beta_1 U_{k+1} e_1$ 与 $U_{k+1}$ 列正交性得

$$
\|A x - b\|_2
  = \|A V_k y - \beta_1 U_{k+1} e_1\|_2
  = \|U_{k+1}(B_k y - \beta_1 e_1)\|_2
  = \|B_k y - \beta_1 e_1\|_2.
$$

由于 $B_k$ 为双对角阵，施加相邻行 Givens 旋转即化为上双对角阵 $R_k$，从而 $W_k = V_k R_k^{-1}$ 满足二项短递推，在 $O(m+n)$ 空间完成全部更新。同时 $x_k$ 极小化 $\|Ax-b\|_2^2 = \|x-x^*\|_{A^T A}^2 + \|r^*\|_2^2$，故在精确算术下与在 $A^T A x = A^T b$ 上运行 CG（CGNR）等价，但全程仅直接调用 $Av$ 与 $A^T u$，结合第 4 章的草图预条件 $A R_s^{-1}$ 可在 $O(\log(1/u))$ 步内达双精度解。 $\blacksquare$

### 3.1.1 大型稀疏特征值求解与 Krylov 矩阵函数作用 $f(A)v$

Krylov 子空间不仅能求解线性方程，还构成了大规模稀疏特征值计算（仅求少数极端或内部特征对）以及矩阵函数作用于向量 $f(A)v$（如第 7 章指数积分器中的 $e^{\Delta t A}v$ 与 $\varphi_1(\Delta t A)v$）的核心引擎。

> [!NOTE] 定义 3.7（隐式重启 Arnoldi（IRAM）与预条件块特征值求解器 LOBPCG）
> 1. **隐式重启 Arnoldi 方法**（IRAM，Implicitly Restarted Arnoldi Method）：欲求大型非对称稀疏矩阵 $A\in{\mathbb{R}}^{n\times n}$ 的 $k$ 个目标特征对，固定最大子空间维数 $m = k + p$。构造 $m$ 步 Arnoldi 分解 $A V_m = V_m H_m + f_m e_m^T$ 后，将 $H_m$ 的 $p$ 个*非目标* Ritz 值 $\mu_1,\dots,\mu_p$ 作为位移，置 $H^{(0)}=H_m$，连续执行 $p$ 步隐式位移 QR 迭代：$H^{(j-1)}-\mu_j I=Q_j R_j,\ H^{(j)}=Q_j^* H^{(j-1)} Q_j$，记总酉阵 $Q = Q_1\cdots Q_p$。令截断基 $V_k^+ \coloneqq (V_m Q)_{:,1:k}$、$H_k^+ \coloneqq (H^{(p)})_{1:k,1:k}$，可证 $V_k^+$ 仍严格满足长度 $k$ 的 Arnoldi 关系，且其首列等于经过多项式滤波 $\psi(A) v_1 = \prod_{j=1}^p (A-\mu_j I) v_1$ 后的归一化向量（相差至多一个单位相位），随后从第 $k$ 步继续扩充至 $m$ 步迭代，以 $O(mn)$ 固定内存高效收敛。
> 2. **局部最优块预条件共轭梯度法**（LOBPCG，Locally Optimal Block Preconditioned Conjugate Gradient）：针对大型对称正定广义特征值问题 $Ax = \lambda B x$ 的前 $k$ 个最小特征对，若已有对称正定预条件子 $M\approx A$（如多重网格或 $\mathrm{IC}(0)$），第 $i$ 步由当前特征向量近似块 $X^{(i)}\in{\mathbb{R}}^{n\times k}$、预条件残差块 $W^{(i)} \coloneqq M^{-1}\bigl(A X^{(i)} - B X^{(i)}\Theta^{(i)}\bigr)$ 与上一步搜索方向块 $P^{(i)}$ 构成 $3k$ 维子空间 $\mathcal{S}^{(i)} \coloneqq \operatorname{span}\{X^{(i)}, W^{(i)}, P^{(i)}\}$，通过在其上求解 $3k\times 3k$ 稠密广义特征值问题提取 Rayleigh–Ritz 极小块作为 $X^{(i+1)}$ 并更新 $P^{(i+1)}$。LOBPCG 避免了 Lanczos 中无法直接嵌入变分预条件子的局限，在大规模椭圆谱问题与量子化学计算中应用广泛。

> [!IMPORTANT] 命题 3.8（Krylov 子空间逼近矩阵函数作用 $f(A)v$ 的多项式精确性）
> 设 $A\in{\mathbb{C}}^{n\times n}$，$v\in{\mathbb{C}}^n\setminus\{0\}$，$\beta \coloneqq \|v\|_2$。执行 $k$ 步 Arnoldi 过程得 $A V_k = V_k H_k + h_{k+1,k} v_{k+1} e_k^T$（$v_1 = v/\beta$），定义 **Krylov 矩阵函数逼近**（Krylov approximation of $f(A)v$）为
>
> $$
> f_k \coloneqq \beta\, V_k\, f(H_k)\, e_1, \tag{3.8}
> $$
>
> 其中 $k\times k$ 稠密小矩阵函数 $f(H_k)$ 由第 2 章的缩放-平方 Padé 或 Schur–Parlett 算法求得。则：
>
> 1. **多项式精确性**：对任意次数不超过 $k-1$ 的多项式 $p$，严格成立 $p(A)v = \beta V_k p(H_k) e_1$。
> 2. **对称情形最佳多项式误差界**：若 $A$ 为 Hermitian 矩阵（此时 $H_k = T_k$ 为实对称三对角阵）且谱 $\Lambda(A)\subseteq [a,b]$，$f$ 在 $[a,b]$ 上连续，则逼近误差满足
>
> $$
> \bigl\|f(A)v - \beta V_k f(T_k) e_1\bigr\|_2
>     \le 2\,\|v\|_2\,\min_{\deg p \le k-1}\,\max_{\lambda\in[a,b]} |f(\lambda) - p(\lambda)|. \tag{3.9}
> $$

**证明.** (1) 对幂次 $j=0,1,\dots,k-1$ 归纳证明 $A^j v_1 = V_k H_k^j e_1$。当 $j=0$ 时 $v_1 = V_k e_1$ 平凡成立。设对某 $j\le k-2$ 成立；因 $H_k$ 为上 Hessenberg 矩阵，$H_k^j e_1$ 仅在前 $j+1 \le k-1$ 个分量上非零，故其末分量满足 $e_k^T (H_k^j e_1) = 0$。于是

$$
A^{j+1} v_1 = A V_k H_k^j e_1
  = \bigl(V_k H_k + h_{k+1,k} v_{k+1} e_k^T\bigr) H_k^j e_1
  = V_k H_k^{j+1} e_1.
$$

对线性组合求和并乘以 $\beta$ 即得 $p(A)v = \beta V_k p(H_k) e_1$（$\forall \deg p\le k-1$）。

(2) 因 $T_k = V_k^* A V_k$ 为 Hermitian 压缩，由 Rayleigh 商夹逼性质可知 $\Lambda(T_k)\subseteq [\lambda_{\min}(A),\lambda_{\max}(A)]\subseteq[a,b]$。对任意 $\deg p\le k-1$，结合 (1) 的多项式精确性及 $V_k$ 列酉性得

$$
\begin{aligned}
\bigl\|f(A)v - \beta V_k f(T_k) e_1\bigr\|_2
  &= \bigl\|(f(A)-p(A))v - \beta V_k (f(T_k)-p(T_k)) e_1\bigr\|_2 \\
  &\le \|f(A)-p(A)\|_2 \|v\|_2 + \|f(T_k)-p(T_k)\|_2 \|v\|_2 \\
  &\le 2\,\|v\|_2\,\max_{\lambda\in[a,b]} |f(\lambda)-p(\lambda)|.
\end{aligned}
$$

对所有 $\deg p\le k-1$ 取下确界即证式 (3.9)。特别地，对于 $f(\lambda)=e^{\tau\lambda}$ 等整函数，误差随步数 $k$ 超指数衰减，使大型刚性系统的时间步进无需显式形成 $e^{\tau A}$。 $\blacksquare$

#### 例 3.9（两个典型反例：非对称系统误用 CG 与重启 GMRES(1) 永久停滞）

1. **非对称/不定系统误用 CG**：若对反对称正交矩阵 $J = \begin{pmatrix}0 & -1 \\ 1 & 0\end{pmatrix}$（或对称不定阵 $A=\operatorname{diag}(1,-1)$ 取 $r_0=(1,1)^T$）套用 CG，第一步即出现 $p_0^T A p_0 = 0$，步长 $\alpha_0 = \frac{r_0^T r_0}{p_0^T A p_0}$ 因分母为零而中断。即使对一般非对称正实阵（如强对流扩散离散矩阵），由于 $A\neq A^T$，式 (3.1)–(3.2) 推导中关键的 $p_j^T A p_k = p_k^T A p_j$ 失效，导致残差正交性丧失、误差振荡甚至发散，此时必须改用 GMRES 或 BiCGSTAB。
2. **重启 GMRES(1) 停滞**：在 $Jx = b$（$b=(1,0)^T,\ x_0=0$）上，矩阵条件数为最优值 $\kappa_2(J)=1$，但 $J$ 将任意非零向量旋转 $90^\circ$，故 $r_0^T (J r_0) = 0$。GMRES(1) 仅能搜索 $x_1 = \alpha r_0$，残差平方 $\|r_0 - \alpha J r_0\|_2^2 = (1+\alpha^2)\|r_0\|_2^2$ 唯一极小点为 $\alpha = 0$。重启后迭代点保持不变，GMRES(1) 在精确算术下永久停滞于 $\|r_k\|_2 = 1$；而保留两步的 GMRES(2) 利用 $J^2 = -I$ 构造 $p(t) = 1 + t^2$，在 $2$ 步内精确求得 $x_* = (0,-1)^T$。

> [!WARNING] 残差误判、有限精度失正交与重启周期选择
> 首先，停止判据 $\|r_k\|_2/\|b\|_2 \le \varepsilon$ 只能保证相对解误差满足 $\frac{\|e_k\|_2}{\|x_*\|_2} \le \kappa_2(A)\varepsilon$：对 $\kappa_2(A)=10^8$ 的病态系统，残差降至 $10^{-6}$ 时解误差仍可能高达 $100\%$。其次，采用左预条件 $M^{-1}Ax = M^{-1}b$ 时，算法内部监测的是预条件残差 $\|M^{-1}r_k\|_2$，停机前必须独立回算真实残差 $\|b-Ax_k\|_2$。最后，对非正规矩阵（如强对流系统），命题 3.5(2) 中的 $\kappa_2(W)$ 可能极其巨大，此时特征值分布不再决定 GMRES 收敛，须借助第 2 章的伪谱分析并选取足够大的重启长度 $m$。

## 3.2 预条件、Schwarz 区域分解与几何/代数多重网格

对于二维网格宽为 $h$ 的 Poisson 方程（未知量数 $N\sim h^{-2}$），条件数按 $\kappa_2(A) = O(h^{-2}) = O(N)$ 增长，纯 CG 的步数随之按 $O(\sqrt{\kappa}) = O(h^{-1}) = O(N^{1/2})$ 膨胀。要使求解步数摆脱网格尺寸 $h$ 的束缚，必须构造高质量的预条件子或采用多尺度分层迭代。

> [!NOTE] 定义 3.10（预条件共轭梯度（PCG）、不完全 Cholesky 与 Schwarz 区域分解）
> 设 $A\in{\mathbb{R}}^{n\times n}$ 对称正定。
>
> 1. **预条件与 PCG**：选取易于求逆（即解 $Mz = r$ 代价为 $O(n)$）的对称正定**预条件子** $M\approx A$。将原方程等价改写为对称正定系统 $(M^{-1/2} A M^{-1/2})(M^{1/2} x) = M^{-1/2} b$，代入 CG 算法并消去显式平方根 $M^{1/2}$，即得 **PCG 迭代**：仅把标准 CG 中的 $r_k^T r_k$ 替换为 $r_k^T z_k$（其中 $z_k = M^{-1}r_k$），方向更新为 $p_{k+1} = z_{k+1} + \beta_k p_k$。其收敛速率由对称化条件数 $\kappa_2(M^{-1/2} A M^{-1/2}) = \lambda_{\max}(M^{-1}A)/\lambda_{\min}(M^{-1}A)$ 决定。
> 2. **零填充不完全 Cholesky $\mathrm{IC}(0)$**：在 Cholesky 消元过程中仅保留属于 $A$ 原稀疏图样 $\mathcal{S}(A)$ 内的位置、丢弃其余一切填充元，得到稀疏下三角因子 $\widetilde{L}$ 并取 $M = \widetilde{L}\widetilde{L}^T$（非对称系统对应 $\mathrm{ILU}(0)$）。对 $M$-矩阵（如五点/七点椭圆离散算子），$\mathrm{IC}(0)$ 保证存在且严格正定，可把条件数常数压低一个量级，但渐近阶仍随网格加密增长。
> 3. **加性 Schwarz 区域分解**：将计算域 $\Omega$ 剖分为 $S$ 个带重叠宽度 $\delta$ 的子域 $\Omega_s$，记限制算子 $R_s$ 与局部刚度阵 $A_s = R_s A R_s^T$。单层加性 Schwarz 预条件子定义为 $M_{\mathrm{AS}}^{-1} \coloneqq \sum_{s=1}^S R_s^T A_s^{-1} R_s$，高度适合并行计算。由于信息每步仅跨越一个子域，单层算法条件数随子域直径 $H$ 按 $O(H^{-2})$ 退化；叠加一个全局粗网格求解项 $R_0^T A_0^{-1} R_0$ 构成**两层加性 Schwarz** 后，对称化预条件算子的条件数即满足经典界 $\kappa_2(M_{\mathrm{2L}}^{-1/2} A M_{\mathrm{2L}}^{-1/2}) \le C(1 + H/\delta)$，实现与细网格规模 $h$ 无关的并行可扩展性。

两层 Schwarz 中的全局粗网格提示了一个更一般的思想：既然迭代松弛（光滑子）善于衰减局部高频振荡，而粗网格能低成本捕获全局低频平滑模态，那么将两者在全套网格层次上递归组合，便得到计算复杂度最优（$O(N)$）的多重网格方法。

> [!NOTE] 定义 3.11（多重网格 V-Cycle 与代数多重网格（AMG））
> 设细层系统 $A u = f$（$A\in{\mathbb{R}}^{n\times n}$ SPD）。一个**二网格方法**由三个组件定义：(i) 收敛线性**光滑子** $R$（如加权 Jacobi $R = \omega D^{-1}$ 或对称 Gauss–Seidel），执行单步松弛 $u \leftarrow u + R(f - A u)$；(ii) 满列秩**延拓（插值）矩阵** $P\in{\mathbb{R}}^{n\times n_c}$（$n_c < n$），定义**粗空间** $V_c \coloneqq \operatorname{range}(P)$ 与限制算子 $P^T$；(iii) **Galerkin 粗层算子** $A_c \coloneqq P^T A P\in{\mathbb{R}}^{n_c\times n_c}$。一次对称二网格循环依次执行：前光滑 $\to$ 残差限制 $r_c = P^T(f-Au)$ $\to$ 粗层求解 $A_c e_c = r_c$ 并校正 $u \leftarrow u + P e_c$ $\to$ 后光滑。
>
> 将粗层求解递归替换为下一级更粗网格的同类操作，直至最粗层直接求解，即形成 **V-Cycle 多重网格**。在 $d$ 维网格上粗层未知量按 $2^{-d}$ 几何衰减，若各层的光滑、残差计算和网格间传递等工作量均按同一比例随未知量个数缩放，单次 V-Cycle 总工作量为最细层相应代价的 $\sum_{\ell=0}^L 2^{-d\ell} < \frac{1}{1-2^{-d}}$ 倍（二维下不到 $\frac{4}{3}$ 倍），严格为 $O(N)$。若问题定义在非结构网格或强各向异性介质上，**代数多重网格（AMG）**抛弃几何网格，直接依据矩阵元大小判定强耦合关系 $|A_{ij}| \ge \theta \max_{k\neq i}|A_{ik}|$，自动划分粗/细节点（C/F 分裂）或构造光滑聚合块，并按近零空间平滑模态（如常向量）组装代数插值算子 $P$。

先通过离散 Fourier 模态分析定量阐明光滑子衰减高频误差而保留低频误差的机制。

> [!IMPORTANT] 命题 3.12（加权 Jacobi 的局部 Fourier 光滑性质）
> 考虑一维 $n$ 点 Dirichlet Poisson 矩阵 $T_n = \mathrm{tridiag}(-1,2,-1)$ 及其正交正弦特征基 $u_j^{(k)} = \sin(j\theta_k)$（$\theta_k = \frac{k\pi}{n+1},\ k=1,\dots,n$）。加权 Jacobi 误差传播算子 $S_\omega \coloneqq I - \omega D^{-1} T_n$（$D = 2I$）以 $u^{(k)}$ 为特征向量，其频率放大因子为
>
> $$
> g_\omega(\theta) = 1 - \omega(1 - \cos\theta) = 1 - 2\omega\sin^2\frac{\theta}{2}.
> $$
>
> 对高频区间 $\theta\in[\pi/2, \pi]$，使最坏高频放大率 $\max_{\theta\in[\pi/2,\pi]}|g_\omega(\theta)|$ 极小的唯一最优松弛权重为 $\omega^* = \frac{2}{3}$，此时所有高频模态每步至少衰减至 $\frac{1}{3}$ 倍；而低频模态 $\theta_1 = \frac{\pi}{n+1}$ 满足 $g_{2/3}(\theta_1) = 1 - O(h^2)\to 1$，几乎不衰减。在二维五点 Poisson 算子上，最优权重为 $\omega^* = \frac{4}{5}$，高频（$\max(|\theta_x|,|\theta_y|)\ge \pi/2$）衰减因子不超过 $\frac{3}{5}$。

**证明.** 由三角和差化积，对每个内点 $j$ 有 $u_{j-1}^{(k)} + u_{j+1}^{(k)} = 2\cos\theta_k\, u_j^{(k)}$（边界 $u_0^{(k)}=u_{n+1}^{(k)}=0$ 自动吻合），故 $T_n u^{(k)} = (2 - 2\cos\theta_k)u^{(k)}$，从而 $S_\omega u^{(k)} = \bigl(1 - \omega(1-\cos\theta_k)\bigr) u^{(k)}$。在高频区间 $\theta\in[\pi/2,\pi]$ 上，$\cos\theta\in[-1,0]$，$g_\omega(\theta)$ 单调递减，两端点值分别为 $g_\omega(\pi/2) = 1 - \omega$ 与 $g_\omega(\pi) = 1 - 2\omega$。因此

$$
\max_{\theta\in[\pi/2,\pi]} |g_\omega(\theta)| = \max\bigl(|1-\omega|,\, |1-2\omega|\bigr).
$$

当且仅当两端绝对值平衡 $1 - \omega = -(1 - 2\omega)$ 即 $\omega^* = \frac{2}{3}$ 时达到极小值 $\frac{1}{3}$。对二维五点算子，特征值为 $4 - 2\cos\theta_x - 2\cos\theta_y$，放大因子 $g_\omega(\theta_x,\theta_y) = 1 - \frac{\omega}{2}(2-\cos\theta_x-\cos\theta_y)$；在高频区 $2-\cos\theta_x-\cos\theta_y \in [1,4]$，平衡两端 $1 - \frac{\omega}{2} = -(1 - 2\omega)$ 即得 $\omega^* = \frac{4}{5}$ 及最坏衰减因子 $1 - \frac{2}{5} = \frac{3}{5}$。 $\blacksquare$

结合高频光滑与粗空间投影，下面的定理给出一个适用于几何与代数多重网格的*精确*二网格收敛恒等式。

> [!IMPORTANT] 定理 3.13（二网格光滑与粗网修正的精确收缩恒等式）
> 设 $A\in{\mathbb{R}}^{n\times n}$ 对称正定，光滑子 $R\in{\mathbb{R}}^{n\times n}$ 满足其对称化算子 $\bar{R} \coloneqq R + R^T - R^T A R$ 对称正定（等价于 $\|I - R A\|_A < 1$）。记粗空间 $V_c = \operatorname{range}(P)$ 上的 $A$-正交投影算子为 $\Pi_c \coloneqq P(P^T A P)^{-1} P^T A$。则“先精确粗网校正、后执行一步光滑”的二网格误差传播算子 $E_{\mathrm{TG}} \coloneqq (I - R A)(I - \Pi_c)$ 的精确能量收缩率为
>
> $$
> \|E_{\mathrm{TG}}\|_A^2 = 1 - \frac{1}{K(V_c)},
>   \qquad
>   K(V_c) \coloneqq \max_{v\in{\mathbb{R}}^n\setminus\{0\}} \min_{v_c\in V_c} \frac{\|v - v_c\|_{\bar{R}^{-1}}^2}{\|v\|_A^2}. \tag{3.10}
> $$
>
> 特别地，若粗空间满足与网格宽度 $h$ 无关的逼近性质 $\min_{v_c\in V_c}\|v-v_c\|_{\bar{R}^{-1}}^2 \le c_0\|v\|_A^2$，则 $\|E_{\mathrm{TG}}\|_A \le \sqrt{1 - 1/c_0} < 1$ 一致收缩，收敛步数严格独立于问题规模 $N$。

**证明.** 首先直接展开能量范数平方验证对称化恒等式：对任意 $v\in{\mathbb{R}}^n$，

$$
\|(I - R A)v\|_A^2 = v^T(I - A R^T) A (I - R A)v
  = \|v\|_A^2 - \langle \bar{T} v, v\rangle_A,
$$

其中 $\bar{T} \coloneqq \bar{R} A$ 关于 $\langle\cdot,\cdot\rangle_A$ 自伴正定（因 $\langle \bar{T} u, v\rangle_A = u^T A \bar{R} A v$）。令 $Q_c$ 为关于内积 $\langle u,v\rangle_{\bar{R}^{-1}} \coloneqq u^T \bar{R}^{-1} v$ 到 $V_c$ 的正交投影。

对任意 $w\in{\mathbb{R}}^n\setminus\{0\}$，将其 $A$-正交分解为 $w = v + u$，其中 $v = (I-\Pi_c)w \in V_c^{\perp_A}$、$u = \Pi_c w \in V_c$，满足 $\|w\|_A^2 = \|v\|_A^2 + \|u\|_A^2$。由上述恒等式得

$$
\|E_{\mathrm{TG}}\|_A^2
  = \max_{w\neq 0} \frac{\|(I-RA)v\|_A^2}{\|v\|_A^2 + \|u\|_A^2}
  = \max_{v\in V_c^{\perp_A}\setminus\{0\}} \frac{\|v\|_A^2 - \langle \bar{T} v, v\rangle_A}{\|v\|_A^2}
  = 1 - \min_{v\in V_c^{\perp_A}\setminus\{0\}} \frac{\langle \bar{T} v, v\rangle_A}{\|v\|_A^2},
$$

第二个等号成立因取 $u=0$ 严格增大或保持分子非负的分式值。定义限制算子 $X \coloneqq (I - \Pi_c)\bar{T} : V_c^{\perp_A}\to V_c^{\perp_A}$，显然 $X$ 关于 $\langle\cdot,\cdot\rangle_A$ 自伴正定，且上式最末项恰为 $1 - \lambda_{\min}(X)$。

下证 $X$ 在 $V_c^{\perp_A}$ 上的精确逆算子为 $Z \coloneqq \bar{T}^{-1}(I - Q_c) = A^{-1}\bar{R}^{-1}(I - Q_c)$。一方面，对任意 $u\in{\mathbb{R}}^n$ 与 $v_c\in V_c$，

$$
\langle Z u, v_c\rangle_A = u^T (I-Q_c)^T \bar{R}^{-1} v_c = \langle (I - Q_c)u, v_c\rangle_{\bar{R}^{-1}} = 0,
$$

故 $Z$ 的值域落于 $V_c^{\perp_A}$ 内（即 $\Pi_c Z = 0$）。另一方面，对任意 $v\in V_c^{\perp_A}$，注意到 $Q_c v \in V_c = \ker(I-\Pi_c)$，故

$$
X Z v = (I - \Pi_c)\bar{T}\,\bar{T}^{-1}(I - Q_c)v = (I - \Pi_c)v - (I - \Pi_c)Q_c v = v.
$$

因此 $Z|_{V_c^{\perp_A}} = X^{-1}$，从而

$$
\frac{1}{\lambda_{\min}(X)}
  = \lambda_{\max}\bigl(Z|_{V_c^{\perp_A}}\bigr)
  = \max_{v\in V_c^{\perp_A}\setminus\{0\}} \frac{\langle Z v, v\rangle_A}{\|v\|_A^2}
  = \max_{v\in V_c^{\perp_A}\setminus\{0\}} \frac{\|(I - Q_c)v\|_{\bar{R}^{-1}}^2}{\|v\|_A^2}.
$$

最后，因对任意 $w = v + u$（$u=\Pi_c w\in V_c$）皆有 $(I-Q_c)w = (I-Q_c)v$ 且 $\|w\|_A^2 \ge \|v\|_A^2$，上述最大值与在全空间 ${\mathbb{R}}^n\setminus\{0\}$ 上取最大值完全相等，再由 $Q_c$ 的 $\bar{R}^{-1}$-最佳逼近性质 $\|(I-Q_c)w\|_{\bar{R}^{-1}} = \min_{v_c\in V_c}\|w - v_c\|_{\bar{R}^{-1}}$ 即证得 (3.10)。 $\blacksquare$

#### 例 3.14（三点网格上粗网校正与光滑的互补机制）

考虑三点一维 Poisson 矩阵 $A = \begin{pmatrix}2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2\end{pmatrix}$、右端 $b=(1,0,1)^T$（精确解 $x_*=(1,1,1)^T$）、初值 $x_0 = 0$。取中点为粗节点，线性延拓矩阵 $P = (\frac{1}{2}, 1, \frac{1}{2})^T$。直接算得 $A P = (0,1,0)^T$、$A_c = P^T A P = 1$、$P^T b = 1$，故粗网校正得 $x_1 = P(1) = (\frac{1}{2}, 1, \frac{1}{2})^T$，误差变为 $e_1 = (\frac{1}{2}, 0, \frac{1}{2})^T$：能量误差平方 $\|e\|_A^2$ 由 $2$ 降至 $1$，但欧氏残差 $r_1 = (1,-1,1)^T$ 的范数反而从 $\sqrt{2}$ 增至 $\sqrt{3}$。这是因为粗网投影清除了光滑分量，把剩余误差集中到了高频锯齿模态。紧接着执行一步 $\omega = \frac{2}{3}$ 加权 Jacobi 光滑 $x_2 = x_1 + \frac{1}{3} r_1$，误差降至 $e_2 = (\frac{1}{6}, \frac{1}{3}, \frac{1}{6})^T$，能量平方降至 $\|e_2\|_A^2 = \frac{1}{9}$。这清晰展示了粗网校正与光滑子在能量范数下的互补作用。

表 3.1 总结了二维 Poisson 方程（$N = n^2$ 个未知量，$\kappa_2(A)=O(N)$）上六大类求解器的渐近复杂度对比。




**表 3.1：二维 Poisson 方程（$N=n^2$ 未知量，精度 $\varepsilon$）六类求解器复杂度对比**


| 求解方法 | 迭代步数 | 总计算量 | 关键特征 |
| --- | --- | --- | --- |
| 稠密 Cholesky | 直接法 | $O(N^3)$ | 完全忽视稀疏性，不可扩展 |
| 嵌套剖分 Cholesky | 直接法 | $O(N^{3/2})$ | 2D 极快，3D 升至 $O(N^2)$ |
| 标准 CG | $O(N^{1/2}\log\frac{1}{\varepsilon})$ | $O(N^{3/2}\log\frac{1}{\varepsilon})$ | 无需存因子，受 $\sqrt{\kappa}$ 制约 |
| $\mathrm{IC}(0)$-PCG | $O(N^{1/2}\log\frac{1}{\varepsilon})$ | $O(N^{3/2}\log\frac{1}{\varepsilon})$ | 常数缩减 $3\sim 5$ 倍，仍随 $N$ 增 |
| 两层 Schwarz PCG | $O(\log\frac{1}{\varepsilon})$ | $O(N\log\frac{1}{\varepsilon})$ | 高度并行，粗网破除 $H^{-2}$ 瓶颈 |
| 多重网格 V-Cycle | $O(\log\frac{1}{\varepsilon})$ | $O(N\log\frac{1}{\varepsilon})$ | 网格无关收敛，算术复杂度最优 |

除稀疏网格离散外，平移不变核、平稳时间序列协方差与一维常系数卷积常生成稠密但具有平移对称性的**结构化矩阵**（structured matrices），借助第 6 章的快速 Fourier 变换（FFT）同样可在 $O(n\log n)$ 代价下完成矩阵-向量乘与近最优预条件求解。

> [!IMPORTANT] 命题 3.15（循环阵 FFT 对角化、Toeplitz 嵌入与 Strang/Chan 循环预条件子）
> 1. **循环矩阵的酉 DFT 对角化**：设 $C = \operatorname{circ}(c_0,\dots,c_{n-1})\in{\mathbb{C}}^{n\times n}$ 为**循环矩阵**（circulant matrix），其元素满足 $C_{jk} = c_{(j-k)\bmod n}$（$0\le j,k\le n-1$）。记 $n$ 阶酉离散 Fourier 变换矩阵 $(F_n)_{jk} \coloneqq \frac{1}{\sqrt{n}}\omega^{jk}$（$\omega \coloneqq e^{-2\pi\mathrm{i}/n}$），则
>
> $$
> C = F_n^*\,\operatorname{diag}(\widehat{c})\,F_n,
>     \qquad \widehat{c} \coloneqq \sqrt{n}\, F_n c, \tag{3.11}
> $$
>
>   其中 $c = (c_0,\dots,c_{n-1})^T$ 为 $C$ 的第一列。因此 $Cv$ 与 $C^{-1}v$ 均只需常数次 FFT，算术代价严格为 $O(n\log n)$。
> 2. **Toeplitz 矩阵的循环嵌入**：若 $T_n\in{\mathbb{C}}^{n\times n}$ 为常对角 **Toeplitz 矩阵**（Toeplitz matrix，$(T_n)_{jk} = t_{j-k}$），将其嵌入为 $2n\times 2n$ 循环矩阵 $C_{2n} = \operatorname{circ}(t_0, t_1,\dots,t_{n-1}, 0, t_{-(n-1)},\dots,t_{-1})$ 的左上 $n\times n$ 子块，则 $T_n v$ 恰为 $C_{2n}\binom{v}{0}$ 的前 $n$ 个分量，从而 Toeplitz 矩阵-向量乘同样仅耗 $O(n\log n)$ 运算。
> 3. **Strang 与 Chan 循环预条件子**：求解对称正定 Toeplitz 系统 $T_n x = b$（由连续正生成函数 $f(\theta) = \sum_{k=-\infty}^\infty t_k e^{\mathrm{i}k\theta} > 0$ 的 Wiener 类系数 $\sum_k |t_k| < \infty$ 生成）时，可构造两类经典 $O(n\log n)$ 循环预条件子：
>
> - **Strang 预条件子** $S_n$：直接复制 $T_n$ 中间主对角线附近元素并循环回绕，即 $s_k = t_k$（$0\le k \le \lfloor n/2\rfloor$）、$s_k = t_{k-n}$（$\lfloor n/2\rfloor < k \le n-1$）；
> - **Chan 最优循环预条件子** $C_n \coloneqq \operatorname*{arg\,min}_{C\text{ 循环}}\|C - T_n\|_F$：其第一列元素为对应互补对角线的加权平均
>
> $$
> c_k = \frac{(n-k)\,t_k + k\,t_{k-n}}{n}, \qquad k = 0,1,\dots,n-1.
> $$
>
>   对上述两类预条件子，在 $n$ 充分大时 $S_n, C_n$ 均对称正定，且预条件矩阵 $C_n^{-1} T_n$（及 $S_n^{-1} T_n$）的特征值高度聚集于 $1$ 的任意 $\varepsilon$ 邻域内，落在 $(1-\varepsilon, 1+\varepsilon)$ 之外的孤立异常特征值个数有与 $n$ 无关的常数上界 $N_\varepsilon$，故 PCG 呈现超线性收敛，总求解代价仅为 $O(n\log n)$。

**证明.** (1) 记循环移位阵 $P\in{\mathbb{R}}^{n\times n}$ 为 $(Pv)_j = v_{(j-1)\bmod n}$，则 $C = \sum_{r=0}^{n-1} c_r P^r$。检验 $F_n^*$ 的第 $m$ 列 $u^{(m)}$（分量为 $u_j^{(m)} = \frac{1}{\sqrt{n}}\omega^{-jm}$）：$(P u^{(m)})_j = \frac{1}{\sqrt{n}}\omega^{-(j-1)m} = \omega^m u_j^{(m)}$，故 $P = F_n^*\operatorname{diag}(1,\omega,\dots,\omega^{n-1}) F_n$。代回多项式即得 $C u^{(m)} = \bigl(\sum_{r=0}^{n-1} c_r \omega^{rm}\bigr) u^{(m)} = \widehat{c}_m u^{(m)}$，证得 (3.11)。

(2) 直接验证 $C_{2n}$ 左上 $n\times n$ 块：当 $0\le j,k < n$ 时，若 $j\ge k$ 则 $(j-k)\bmod 2n = j-k$ 对应 $t_{j-k}$；若 $j<k$ 则 $(j-k)\bmod 2n = 2n + (j-k) \in \{n+1,\dots,2n-1\}$ 恰对应倒置存放的 $t_{j-k}$。

(3) 对 Chan 预条件子，因循环阵第 $k$ 条循环对角线含 $n-k$ 个位置落在 $T_n$ 的下三角 $t_k$ 处、$k$ 个位置落在上三角 $t_{k-n}$ 处，按 Frobenius 范数平方分解：

$$
\|C - T_n\|_F^2 = \sum_{k=0}^{n-1} \Bigl((n-k)|c_k - t_k|^2 + k|c_k - t_{k-n}|^2\Bigr),
$$

对每个 $c_k$ 求导置零立得唯一极小解 $c_k = \frac{(n-k)t_k + k t_{k-n}}{n}$。又因生成函数属于 Wiener 类，对任意 $\varepsilon>0$ 可将 $T_n - C_n$ 拆分为低秩边界修补项（秩仅取决于 $\sum_{|k|>M}|t_k|<\varepsilon$ 的截断阶 $M$，与 $n$ 无关）加上谱范数小于 $\varepsilon$ 的小余项；$C_n$ 的特征值是 $T_n$ 在 Fourier 基向量上的 Rayleigh 商，故有生成函数的正下界。取余项范数小于该下界的 $\varepsilon$ 倍，对 $C_n^{-1/2}(T_n-C_n)C_n^{-1/2}$ 应用 Hermitian 矩阵的扰动与秩交错不等式，即知 $C_n^{-1} T_n - I$ 仅有与 $n$ 无关的有限个异常特征值位于 $(-\varepsilon,\varepsilon)$ 之外，PCG 从而超线性收敛。 $\blacksquare$

## 3.3 边界积分方程、FMM 层次低秩与无 Jacobian Newton–Krylov

除了稀疏体积离散，另有一大类大规模线性与非线性算子表面上是完全稠密（或根本未显式组装）的，却依然能借助层次低秩压缩与 Krylov 投影在近线性时间求解。

> [!NOTE] 定义 3.16（边界积分方程、层次低秩矩阵与快速多极子法（FMM））
> 1. **边界积分方程与边界元法**（BEM）：以光滑连通边界围成的有界区域 $\Omega\subseteq{\mathbb{R}}^d$ 上的内 Dirichlet 问题 $\Delta u=0$、$u|_{\partial\Omega}=f$ 为例。利用 $-\Delta$ 的基本解 $G(x,y)$（二维为 $-\frac{1}{2\pi}\log\|x-y\|_2$，三维为 $\frac{1}{4\pi\|x-y\|_2}$）构造双层势，取 $\nu_y$ 为指向域内的单位法向量。由双层势的内侧跳跃公式，可将原问题等价改写为边界 $\partial\Omega$ 上的**第二类 Fredholm 积分方程**
>
> $$
> \Bigl(\frac{1}{2}I + \mathcal{K}\Bigr)\sigma(x)
>     \coloneqq \frac{1}{2}\sigma(x) + \int_{\partial\Omega} \frac{\partial G(x,y)}{\partial\nu_y}\,\sigma(y)\,\mathrm{d} S_y = f(x).
> $$
>
>   相比体积有限元，边界元将未知量维数降低 $1$ 维（并天然处理无界外域问题），且因紧算子 $\mathcal{K}$ 使 $\frac{1}{2}I+\mathcal{K}$ 的谱聚集于 $\frac{1}{2}$，GMRES 迭代步数与网格加密几乎无关。其代价是离散矩阵 $A\in{\mathbb{R}}^{N\times N}$ 完全稠密，直接矩阵-向量乘需 $O(N^2)$ 代价。
> 2. **层次低秩矩阵（$\mathcal{H}$-矩阵）与容许条件**：将源点与目标点集按几何位置递归划分为四叉树/八叉树点簇。若两个点簇 $X,Y$ 满足**强容许分离条件**
>
> $$
> \max\bigl(\operatorname{diam}(X),\, \operatorname{diam}(Y)\bigr) \le \eta\,\operatorname{dist}(X, Y), \qquad \eta\in(0,1),
> $$
>
>   则二维 Laplace 核在 $X\times Y$ 上可用 $O(\log(1/\varepsilon))$ 个分离项逼近，三维 Laplace 核的球谐展开需 $O(\log^2(1/\varepsilon))$ 项，两者在固定分离比和相应的核精度下均与 $N$ 无关，可用低秩分解 $U_b V_b^T$ 压缩存储；仅对近邻不可分块保留稠密存储。
> 3. **快速多极子法**（FMM）：无需显式构造矩阵，直接在空间树上分五步完成 $N$ 体相互作用 $u_i = \sum_{j\neq i} G(x_i,x_j) q_j$ 的精确近似：(a) 叶节点源电荷转为多极展开（P2M）；(b) 自底向上合并父节点多极矩（M2M）；(c) 在同层良分离簇间将多极展开平移为局部展开（M2L）；(d) 自顶向下传递局部展开至子节点（L2L）；(e) 叶节点求值局部展开（L2P）并叠加近邻直接作用（P2P）。整趟矩阵-向量乘严格仅耗 $O(N\log^p(1/\varepsilon))$ 运算。

下面对二维 Laplace 核给出严谨的解析分离证明，揭示远场低秩压缩何以具备指数级精度衰减。

> [!IMPORTANT] 命题 3.17（二维 Laplace 核的多极分离与指数低秩误差界）
> 在复平面 ${\mathbb{C}}$ 中，设源点 $z_0$ 位于以 $c$ 为圆心、半径为 $r$ 的闭圆盘内（$|z_0 - c| \le r$），目标点 $z$ 位于分离圆外 $|z - c| \ge R > r$，记分离比 $\rho \coloneqq r/R \in (0,1)$。对每个固定的 $z$，在源点圆盘内从 $z_0=c$ 处的 $\log(z-c)$ 解析延拓来选取对数分支；其实部与分支无关。对任意截断阶数 $P\ge 1$，有复秩至多为 $P+1$ 的可分逼近
>
> $$
> \log(z - z_0)
>   = \log(z - c) - \sum_{p=1}^{P} \frac{(z_0 - c)^p}{p\,(z - c)^p} + E_P(z, z_0), \tag{3.12}
> $$
>
> 其截断误差满足一致指数衰减界
>
> $$
> |E_P(z, z_0)| \le \frac{1}{P+1}\cdot\frac{\rho^{P+1}}{1 - \rho}.
> $$
>
> 因此，欲使 $N_s$ 个总电荷绝对值和为 $Q \coloneqq \sum_j |q_j|$ 的远场源点势能达到精度 $\varepsilon Q$，截断阶数只需 $P = O(\log(1/\varepsilon))$，与点簇规模 $N_s$ 完全无关。

**证明.** 利用复对数恒等式写出

$$
\log(z - z_0) = \log\bigl((z - c) - (z_0 - c)\bigr)
  = \log(z - c) + \log\!\left(1 - \frac{z_0 - c}{z - c}\right).
$$

记 $w \coloneqq \frac{z_0 - c}{z - c}$，由假设 $|w| = \frac{|z_0 - c|}{|z - c|} \le \frac{r}{R} = \rho < 1$。在单位开圆盘内复对数具有绝对收敛幂级数 $\log(1 - w) = -\sum_{p=1}^\infty \frac{w^p}{p}$，由此立得展开式 (3.12)。对余项取绝对值并放缩分母 $p\ge P+1$：

$$
|E_P(z, z_0)|
  = \left|\sum_{p=P+1}^{\infty} \frac{w^p}{p}\right|
  \le \frac{1}{P+1}\sum_{p=P+1}^{\infty} \rho^p
  = \frac{1}{P+1}\cdot\frac{\rho^{P+1}}{1 - \rho}.
$$

注意式 (3.12) 的截断主体写成 $\log(z-c) - \sum_{p=1}^P \bigl((z_0-c)^p\bigr)\cdot\bigl(\frac{1}{p(z-c)^p}\bigr)$，关于源点 $z_0$ 与目标点 $z$ 完全变量分离，构成秩不超过 $P+1$ 的外积和，对多源点求和即得系数为多极矩 $M_p \coloneqq \sum_j q_j (z_j - c)^p$ 的统一远场展开，总误差不超过 $\frac{Q\rho^{P+1}}{(P+1)(1-\rho)}$。 $\blacksquare$

> **注 3.18（$\mathcal{H}$-矩阵近似代数算术与 $\mathcal{H}$-LU 预条件）**：
快速多极子法（FMM）专精于矩阵-向量乘 $Av$，而**层次低秩矩阵（$\mathcal{H}$-矩阵）**的独特优势在于支持全套近似代数运算：在相同块簇树结构上，利用低秩块的外积截断与 SVD/QR 重压缩（将秩 $r_1+r_2$ 压回目标秩 $r$），可递归定义层次加法 $A\oplus_{\mathcal{H}} B$、层次乘法 $A\odot_{\mathcal{H}} B$、层次三角回代以及分块递归 **$\mathcal{H}$-LU 分解**（对 $2\times 2$ 顶层分块依次递归求 $A_{11}=L_{11}U_{11}$、解 $L_{11}U_{12}=A_{12}$ 与 $L_{21}U_{11}=A_{21}$，并以层次低秩减法更新 Schur 补 $S = A_{22} \ominus_{\mathcal{H}} L_{21}\odot_{\mathcal{H}} U_{12}$）。对椭圆偏微分方程离散算子及其逆（Green 函数矩阵）或稠密边界元矩阵，全套 $\mathcal{H}$-LU 算术的存储复杂度仅 $O(r N\log N)$、时间复杂度仅 $O(r^2 N\log^2 N)$：以宽松容差构造的粗糙 $\mathcal{H}$-LU 分解即可作为 GMRES 的黑盒近最优预条件子，以高精度容差则可直接充当近线性时间直接求解器。

当大规模稀疏或积分方程进一步包含非线性项 $F(x)=0$（如 Navier–Stokes、非线性热辐射或磁流体方程）时，显式构造与存储庞大的 Jacobian 矩阵 $J(x)$ 同样极为昂贵。把第 2 章的非精确 Newton 迭代与本章 Krylov 求解器结合，便构成大规模非线性偏微分方程求解的常用方法。

> [!NOTE] 定义 3.19（无 Jacobian Newton–Krylov（JFNK）与 Eisenstat–Walker 强迫项）
> 求解大型非线性系统 $F(x)=0$（$x\in{\mathbb{R}}^N$）的 **JFNK 方法**采用内外两层嵌套架构：
>
> 1. **外层非精确 Newton**：第 $k$ 步不精确求解 $J(x_k)s_k = -F(x_k)$，仅要求内层线性残差满足
>
> $$
> \|F(x_k) + J(x_k) s_k\|_2 \le \eta_k \|F(x_k)\|_2,
> $$
>
>   其中 $\eta_k\in(0,1)$ 称为**强迫项**（forcing term）。设根处 Jacobian 可逆且在其邻域 Lipschitz 连续。取 $\eta_k\le\bar\eta<1$ 可保局部至少线性收敛。按 Eisenstat–Walker 策略可自适应取 $\eta_k=\min\bigl(\eta_{\max},\,\gamma\|F(x_k)\|_2^2/\|F(x_{k-1})\|_2^2\bigr)$，减少远离根时的过度求解。若再以 $C\|F(x_k)\|_2$ 为上限，则线性残差与 Taylor 余项均为 $O(\|F(x_k)\|_2^2)$，从而保证局部二次收敛。
> 2. **内层无矩阵 Krylov 算子**：内层预条件 GMRES 只需提供方向导数 $J(x_k)v$，可由第 1 章的前向自动微分 JVP 精确给出，或在无 AD 遗留代码中用有限差分近似
>
> $$
> J(x_k)v \approx \frac{F(x_k + \epsilon v) - F(x_k)}{\epsilon},
>     \qquad \epsilon \approx \frac{\sqrt{u}\,(1 + \|x_k\|_2)}{\|v\|_2}.
> $$
>
>   由于无矩阵结构下仍须加速 Krylov 收敛，工业级 JFNK 通常基于简化物理算子（如低阶迎风格式或冻结黏度矩阵）单独组装稀疏近似预条件子 $M_k$，施加右预条件 $J(x_k)M_k^{-1} y = -F(x_k)$。

## 3.4 数值实验：2D 稀疏 Poisson 的 CG、预条件 PCG 与几何 V-Cycle 同台对比

本节用纯 Python（NumPy 与 `scipy.sparse`）构建二维齐次 Dirichlet 边界 Poisson 方程 $-\Delta u = f$ 在加密网格 $n=15, 31, 63$（对应网格步长 $h = 1/16, 1/32, 1/64$，未知量规模 $N = 225, 961, 3969$）上的全套自包含数值实验，同台验证：

1. 手写标准共轭梯度法（CG）、手写精确五点模板零填充不完全 Cholesky $\mathrm{IC}(0)$-PCG（以 $O(N)$ 三对角型 $LDL^T$ 递推无矩阵构造预条件子）与手写二维几何 V-Cycle 多重网格（双线性延拓 + $\omega=4/5$ 加权 Jacobi 前后各 $2$ 步光滑）在统一相对残差容差 $10^{-8}$ 下的步数缩放规律；
2. 验证反例：在非对称对流扩散系统上误用 CG 导致残差发散，而手写 Arnoldi-GMRES 稳健收敛至机器精度。

### 2D 稀疏 Poisson 方程的 CG、IC(0)-PCG 与几何 V-Cycle 对比及非对称反例

```python
import numpy as np
from scipy.sparse import diags, eye, kron, csr_matrix
from scipy.sparse.linalg import spsolve

def poisson_2d(n):
    T = diags([-1.0, 2.0, -1.0], [-1, 0, 1], (n, n))
    return (kron(T, eye(n)) + kron(eye(n), T)).tocsr()

# 1. 手写标准 CG 与五点精确 IC(0)-PCG
def pcg_solve(A, b, precond=None, tol=1e-8, max_it=800):
    x = np.zeros_like(b)
    r = b.copy()
    bn = np.linalg.norm(b)
    z = r.copy() if precond is None else precond(r)
    p = z.copy()
    rz = float(np.dot(r, z))
    for k in range(1, max_it + 1):
        Ap = A @ p
        alpha = rz / float(np.dot(p, Ap))
        x += alpha * p
        r -= alpha * Ap
        rel = np.linalg.norm(r) / bn
        if rel <= tol:
            return x, k, rel
        z = r.copy() if precond is None else precond(r)
        rz_new = float(np.dot(r, z))
        p = z + (rz_new / rz) * p
        rz = rz_new
    return x, max_it, np.linalg.norm(r) / bn

def build_ic0_5pt(n):
    # 五点 Poisson 模板精确 $LDL^T$ 零填充分解: $d > 2$ 恒正定
    d = np.empty((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            val = 4.0
            if i > 0:
                val -= 1.0 / d[i - 1, j]
            if j > 0:
                val -= 1.0 / d[i, j - 1]
            d[i, j] = val
    def apply_ic0(r_vec):
        R = r_vec.reshape(n, n)
        Y = np.empty_like(R)
        for i in range(n):
            for j in range(n):
                s = R[i, j]
                if i > 0:
                    s += Y[i - 1, j] / d[i - 1, j]
                if j > 0:
                    s += Y[i, j - 1] / d[i, j - 1]
                Y[i, j] = s
        Z = Y / d
        for i in range(n - 1, -1, -1):
            for j in range(n - 1, -1, -1):
                s = Z[i, j]
                if i + 1 < n:
                    s += Z[i + 1, j] / d[i, j]
                if j + 1 < n:
                    s += Z[i, j + 1] / d[i, j]
                Z[i, j] = s
        return Z.ravel()
    return apply_ic0

# 2. 手写 2D 几何 V-Cycle 多重网格 (双线性延拓 + 4/5 加权 Jacobi)
def build_mg_hierarchy(n):
    levels = []
    A = poisson_2d(n)
    while n > 3:
        m = n // 2
        idx = np.arange(n)[:, None]
        jc = 2 * np.arange(m) + 1
        W = np.maximum(1.0 - np.abs(idx - jc) / 2.0, 0.0)
        P = kron(csr_matrix(W), csr_matrix(W), format="csr")
        levels.append((A, P, 0.8 / A.diagonal()))
        A = (P.T @ A @ P).tocsr()
        n = m
    levels.append((A, None, None))
    return levels

def vcycle(levels, b, x, lv=0):
    A, P, w = levels[lv]
    if P is None:
        return spsolve(A, b)
    for _ in range(2):
        x = x + w * (b - A @ x)
    rc = P.T @ (b - A @ x)
    ec = vcycle(levels, rc, np.zeros_like(rc), lv + 1)
    x = x + P @ ec
    for _ in range(2):
        x = x + w * (b - A @ x)
    return x

print("2D Poisson (tol=1e-8): N, CG, IC0-PCG, V-Cycle")
for n in (15, 31, 63):
    A = poisson_2d(n)
    b = np.ones(n * n)
    x_cg, k_cg, r_cg = pcg_solve(A, b)
    x_ic, k_ic, r_ic = pcg_solve(A, b, build_ic0_5pt(n))
    lvls = build_mg_hierarchy(n)
    x_mg = np.zeros_like(b)
    bn = np.linalg.norm(b)
    for k_mg in range(1, 40):
        x_mg = vcycle(lvls, b, x_mg)
        r_mg = np.linalg.norm(b - A @ x_mg) / bn
        if r_mg <= 1e-8:
            break
    assert r_cg <= 1e-8 and r_ic <= 1e-8 and r_mg <= 1e-8
    diff = np.linalg.norm(x_mg - x_cg) / np.linalg.norm(x_cg)
    assert diff < 1e-6
    print(f"n={n:2d}(N={n*n:4d}): CG={k_cg:3d} "
          f"IC0={k_ic:2d} MG={k_mg:2d} r={r_mg:.1e}")

# 3. 反例: 非对称对流扩散系统上误用 CG vs 手写 GMRES
def gmres_basic(A, b, max_it=80, tol=1e-10):
    n = len(b)
    beta = np.linalg.norm(b)
    V = np.zeros((n, max_it + 1))
    H = np.zeros((max_it + 1, max_it))
    V[:, 0] = b / beta
    for k in range(max_it):
        w = A @ V[:, k]
        for i in range(k + 1):
            H[i, k] = np.dot(V[:, i], w)
            w = w - H[i, k] * V[:, i]
        H[k + 1, k] = np.linalg.norm(w)
        if H[k + 1, k] > 0.0:
            V[:, k + 1] = w / H[k + 1, k]
        e1 = np.zeros(k + 2)
        e1[0] = beta
        Hk = H[:k + 2, :k + 1]
        y, _, _, _ = np.linalg.lstsq(Hk, e1, rcond=None)
        res = np.linalg.norm(e1 - Hk @ y) / beta
        if res <= tol:
            return V[:, :k + 1] @ y, k + 1, res
    return V[:, :max_it] @ y, max_it, res

m = 20
A_ns = diags([-3.0, 2.0, 1.0], [-1, 0, 1], (m, m)).tocsr()
b_ns = np.ones(m)
_, k_bad, r_bad = pcg_solve(A_ns, b_ns, tol=1e-10, max_it=40)
_, k_gm, r_gm = gmres_basic(A_ns, b_ns, max_it=40, tol=1e-10)
assert r_bad > 1.0 and r_gm < 1e-10
print(f"Non-sym m=20: CG_40={r_bad:.2e} "
      f"GMRES({k_gm})={r_gm:.2e}")
```

**实际运行输出与解读**：

```text
2D Poisson (tol=1e-8): N, CG, IC0-PCG, V-Cycle
n=15(N= 225): CG= 27 IC0=16 MG= 9 r=1.6e-09
n=31(N= 961): CG= 58 IC0=29 MG= 9 r=1.9e-09
n=63(N=3969): CG=118 IC0=51 MG= 9 r=1.6e-09
Non-sym m=20: CG_40=1.35e+02 GMRES(20)=2.79e-15
```

上述实测数据定量验证了本章的渐近理论：(1) 随着网格步长逐次减半（$N=225\to 961\to 3969$），标准 CG 步数从 $27\to 58\to 118$ 严格按 $O(\sqrt{N}) = O(h^{-1})$ 翻倍增长；精确五点 $\mathrm{IC}(0)$-PCG 将步数压缩至 $16\to 29\to 51$（约为标准 CG 的一半），但仍随网格加密增长；唯有二维几何 V-Cycle 多重网格在规模扩大近 $18$ 倍的全过程中恒定保持 $9$ 步（残差均低于 $2\times 10^{-9}$），以 $O(N)$ 复杂度显著优于单层 Krylov 方法；(2) 在强对流项破坏对称性的 $20$ 阶三对角系统上，误用 CG 经 $40$ 步后相对残差发散至 $135$，而手写 Arnoldi-GMRES 仅用 $20$ 步即精确收敛至 $2.79\times 10^{-15}$。

> [!NOTE] 多维视角与跨卷贯通：谱、图论与多尺度分析的交汇
> 大规模线性算子求解将离散图论、泛函分析与逼近论融为一体，承上启下贯穿全系列：
>
> 1. **图论与代数接口**：稀疏消元填充图与嵌套剖分直接呼应卷九第 6 章的图 Laplacian 谱性质与 Cheeger 割界（及卷九第 3 章的平面图与树宽结构）；Krylov 子空间最优性本质上是 $A$ 的谱测度上的最优极小极大逼近问题（第 5 章切比雪夫逼近）。
> 2. **随机化与 PDE 接口**：第 3.3 节 $\mathcal{H}$-矩阵中良分离远场块的低秩压缩，将在第 4 章借助随机化 SVD 实现黑盒无解析公式的自动压缩；而本章的 PCG 与 V-Cycle 多重网格则是第 8–9 章有限差分与有限元偏微分方程离散的标配线性求解器。
> 3. **优化与可微编程接口**：第 1 章隐式层伴随微分中的大型伴随线性方程 $A^T\lambda=-\nabla_z L$ 正由本章的 GMRES/CG 无矩阵求解；共轭梯度与预处理思想也将直接延伸至第 12 章 L-BFGS 拟 Newton 与加速一阶大规模无约束优化。

## 本章习题

1. **3.1** **[基础]**  设对称正定矩阵 $A\in{\mathbb{R}}^{n\times n}$ 恰好只有 $m$ 个互不相同的特征值 $\mu_1,\dots,\mu_m$（例如 $A = I + U V^T$ 为单位阵加低秩扰动）。利用定理 3.2 与多项式极小化刻画，证明精确算术下 CG 至多 $m$ 步即得到精确解；特别地，当 $m=2$ 时写出精确消零多项式。
2. **3.2** **[基础]**  对一维加权 Jacobi 放大因子 $g_\omega(\theta) = 1 - \omega(1-\cos\theta)$，计算 $\omega=\frac{2}{3}$ 时 $\theta=\frac{\pi}{2}$ 与 $\theta=\pi$ 处的具体取值；再验证为何取 $\omega=1$（经典非阻尼 Jacobi）时虽然光滑子仍满足谱半径 $<1$，却完全丧失对最高频 $\theta=\pi$ 误差的阻尼能力。
3. **3.3** **[进阶]**  设 $A\in{\mathbb{R}}^{n\times n}$ 对称正定，$P\in{\mathbb{R}}^{n\times n_c}$ 列满秩，记 $A_c \coloneqq P^T A P$ 与粗网校正算子 $\Pi_c \coloneqq P A_c^{-1} P^T A$。证明：(a) $\Pi_c^2 = \Pi_c$ 且 $\Pi_c$ 关于能量内积 $\langle\cdot,\cdot\rangle_A$ 自伴；(b) 粗网校正量 $\Pi_c e$ 是误差 $e$ 在粗空间 $V_c = \operatorname{range}(P)$ 中关于能量范数的唯一最佳逼近，故剩余误差满足 $\|(I-\Pi_c)e\|_A = \min_{v_c\in V_c}\|e - v_c\|_A$。
4. **3.4** **[进阶]**  分别对条件数 $\kappa = 100$ 与 $\kappa = 10^4$ 的对称正定系统，依据定理 3.3 的切比雪夫上界 (3.3) 计算使能量误差降至初值 $10^{-6}$ 倍所需的最少保证步数 $k$，并与最速下降法上界 $\bigl(\frac{\kappa-1}{\kappa+1}\bigr)^k \le 10^{-6}$ 的步数定量对比，说明 $\sqrt{\kappa}$ 与 $\kappa$ 的鸿沟。
5. **3.5** **[挑战]**  设一维 $n$ 阶 Dirichlet Poisson 三对角矩阵 $T_n = \mathrm{tridiag}(-1,2,-1)$，步长 $h = \frac{1}{n+1}$。完整证明：(a) $T_n$ 的全部特征值为 $\lambda_\ell = 4\sin^2\bigl(\frac{\ell\pi h}{2}\bigr)$（$\ell=1,\dots,n$）；(b) 谱条件数精确等于 $\kappa_2(T_n) = \cot^2\bigl(\frac{\pi h}{2}\bigr)$；(c) 对一切 $n\ge 1$ 严格成立双边不等式 $\frac{2}{\pi^2 h^2} \le \kappa_2(T_n) \le \frac{1}{h^2}$ 及渐近极限 $\lim_{h\to 0} h^2\kappa_2(T_n) = \frac{4}{\pi^2}$。
6. **3.6** **[编程]**  编写自包含 Python 程序求解二维变系数椭圆方程 $-\nabla\cdot\bigl(a(x,y)\nabla u\bigr) = 1$（$a(x,y) = 1 + 50 x^2$，$n=31$ 网格）与二维非对称对流扩散方程（$n=16$ 网格），分别比较：（a）变系数 SPD 系统上无预条件 CG、Jacobi-PCG 与对称 Gauss–Seidel（SSOR）预条件 PCG 的收敛步数；（b）非对称系统在 $120$ 次矩阵-向量乘预算内，重启 $\mathrm{GMRES}(m)$ 于 $m=3, 15, 40$ 下的残差衰减与停滞差异，输出逐项定量指标并解释。
