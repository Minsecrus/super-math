# 第 6 章 小波多分辨、再生核与压缩感知

> [!TIP] 从局部稀疏表示、核技巧到欠定线性系统的精确恢复
> 考虑一条在光滑曲线上叠加局部跃变的信号：在时域坐标下几乎处处非零，在全局 Fourier 基下又因跃变引发缓慢的 $O(k^{-1})$ 系数衰减与 Gibbs 振铃。若改用同时具备时域紧支性与频域局部化的小波多分辨基，光滑段可被高阶消失矩消去，能量集中到跃变附近的少数细节系数上。
>
> 结构化表示不仅适用于信号压缩。进入高维函数逼近与统计学习，再生核 Hilbert 空间（RKHS）把无穷维非线性模型约化为样本数 $n$ 维的有限 Gram 矩阵；而允许特征自适应选取的 Barron 空间以 $O(m^{-1/2})$ 的维数无关逼近率缓解网格维数灾难。此外，当信号在某正交基下仅具 $s\ll n$ 个非零系数时，压缩感知理论证明无须按 Nyquist 率逐点采样，仅需 $m\asymp s\log(n/s)$ 次不相干线性测量，便可借凸 $\ell_1$ 优化以零误差精确重构原始信号。本章沿着三条线索贯通现代信号与函数表示论：
>
> 1. **多分辨小波**：建立多分辨分析（MRA）公理、Haar 与 Daubechies 紧支正交小波的消失矩衰减律及 $O(N)$ 快速小波变换；
> 2. **核空间与 Barron 空间**：完整证明 Moore–Aronszajn 构造定理、RKHS 表示定理以及 Barron 空间 $O(m^{-1/2})$ 无维数灾难逼近界；
> 3. **快速变换与压缩感知**：阐明 FFT/NUFFT 机理，给出零空间性质（NSP）充要定理与 $\delta_{2s}<\sqrt{2}-1$ 限制等距性质（RIP）保证 $\ell_1$ 基追踪精确恢复的完整证明，并以相干字典反例揭示理论边界。

## 6.1 多分辨分析（MRA）、Haar/Daubechies 小波与 FWT

Fourier 基函数 $e^{i\omega x}$ 在全实轴上等幅振荡，任何局部奇点都会污染全部频域系数。小波分析通过尺度伸缩与整数平移生成同时在时空与频域局部化的正交基，其代数骨架正是多分辨分析。

> [!NOTE] 定义 6.1（多分辨分析（MRA）与母小波）
> $L^2({\mathbb{R}})$ 中的一列闭子空间 $\{V_j\}_{j\in{\mathbb{Z}}}$ 称为一个**多分辨分析**（MRA），若满足：
>
> 1. **嵌套单调性**：$\cdots \subset V_{-1} \subset V_0 \subset V_1 \subset \cdots$；
> 2. **稠密与平凡交**：$\overline{\bigcup_{j\in{\mathbb{Z}}} V_j} = L^2({\mathbb{R}})$ 且 $\bigcap_{j\in{\mathbb{Z}}} V_j = \{0\}$；
> 3. **二进伸缩不变性**：$f(x)\in V_j \iff f(2x)\in V_{j+1}$；
> 4. **尺度函数正交基**：存在**尺度函数** $\phi\in V_0$，使整平移族 $\{\phi(x-k)\}_{k\in{\mathbb{Z}}}$ 构成 $V_0$ 的标准正交基。
>
> 记 $W_j \coloneqq V_{j+1}\ominus V_j$ 为 $V_j$ 在 $V_{j+1}$ 中的正交补（**细节空间**），于是 $L^2({\mathbb{R}}) = \bigoplus_{j\in{\mathbb{Z}}} W_j$。若函数 $\psi\in W_0$ 的整平移族 $\{\psi(x-k)\}_{k\in{\mathbb{Z}}}$ 构成 $W_0$ 的标准正交基，称 $\psi$ 为**母小波**；相应的二进伸缩平移族 $\psi_{j,k}(x) \coloneqq 2^{j/2}\psi(2^j x - k)$（$j,k\in{\mathbb{Z}}$）即构成 $L^2({\mathbb{R}})$ 的标准正交小波基。

因 $\phi,\psi\in V_1$ 且 $\{\sqrt{2}\,\phi(2x-k)\}_{k\in{\mathbb{Z}}}$ 为 $V_1$ 的标准正交基，尺度函数与母小波必满足**双尺度细化方程**：

$$
\phi(x) = \sqrt{2}\sum_{k\in{\mathbb{Z}}} h_k\,\phi(2x - k),
  \qquad
  \psi(x) = \sqrt{2}\sum_{k\in{\mathbb{Z}}} g_k\,\phi(2x - k), \tag{6.1}
$$

其中低通滤波器 $h=\{h_k\}$ 与高通滤波器 $g=\{g_k\}$ 具有有限长 $L$（偶整数）时，构成紧支正交小波的离散核心。

> [!IMPORTANT] 命题 6.2（正交镜像滤波器与快速小波变换（FWT））
> 设有限长实滤波器 $h=(h_0,\dots,h_{L-1})$ 满足偶平移正交条件 $\sum_k h_k h_{k-2m}=\delta_{0m}$ 与归一化 $\sum_k h_k=\sqrt{2}$，并取正交镜像高通滤波器 $g_k \coloneqq (-1)^k h_{L-1-k}$。记第 $j+1$ 层尺度系数 $a_{j+1,n}\coloneqq\langle f, \phi_{j+1,n}\rangle$，则**快速小波变换**（Mallat 金字塔分解与重构）由下式精确给出：
>
> $$
> \begin{aligned}
> a_{j,m} &= \sum_{k=0}^{L-1} h_k\,a_{j+1,2m+k},
>   & d_{j,m} &= \sum_{k=0}^{L-1} g_k\,a_{j+1,2m+k}, \\
>   a_{j+1,n} &= \sum_{m\in{\mathbb{Z}}} \bigl(h_{n-2m}\,a_{j,m} + g_{n-2m}\,d_{j,m}\bigr).
> \end{aligned} \tag{6.2}
> $$
>
> 单层分解与重构为正交变换（保持 $\ell_2$ 能量 $\sum_m (a_{j,m}^2+d_{j,m}^2)=\sum_n a_{j+1,n}^2$）；对长度为 $N=2^J$ 的周期离散信号，执行 $J$ 层完整分解的总算术复杂度为 $O(LN)=O(N)$。

**证明.** 对双尺度方程 (6.1) 作伸缩平移即得 $\phi_{j,m}(x)=\sum_k h_k \phi_{j+1,2m+k}(x)$ 与 $\psi_{j,m}(x)=\sum_k g_k \phi_{j+1,2m+k}(x)$，与 $f$ 取内积立得分解式 (6.2)。核验高通正交性：对任意 $m\in{\mathbb{Z}}$，令 $r=L-1-k$，因 $L$ 为偶数，$(-1)^k(-1)^{k-2m}=1$，故

$$
\sum_k g_k g_{k-2m} = \sum_r h_r h_{r+2m} = \delta_{0m};
$$

对交叉项，代换 $r=L-1-k+2m$ 得

$$
\sum_k h_k g_{k-2m}
  = \sum_k (-1)^{k-2m} h_k h_{L-1-k+2m}
  = \sum_r (-1)^{L-1-r} h_{L-1-r+2m} h_r.
$$

由于 $L-1$ 为奇数，$(-1)^{L-1-r}=-(-1)^r$，该和等于自身的相反数，故恒为零。由此矩阵算子 $U: a_{j+1}\mapsto (a_j,d_j)$ 满足 $U U^T = I$；在有限维周期空间中方阵满足 $U^T U = I$，故伴随算子 $U^T$ 精确给出重构公式并保持 $\ell_2$ 能量。每层输入长度减半，总运算次数不超过 $2L(N + N/2 + N/4 + \cdots) < 4LN = O(N)$。 $\blacksquare$

小波之所以能对光滑函数实现高稀疏度表示，关键在于母小波具备高阶消失矩。

> [!NOTE] 定义 6.3（消失矩与 Daubechies 紧支正交小波）
> 称母小波 $\psi$ 具有 $p\ge 1$ 阶**消失矩**（vanishing moments），若对所有 $r=0,1,\dots,p-1$ 均满足
>
> $$
> \int_{\mathbb{R}} x^r \psi(x)\,\mathrm{d} x = 0
>   \quad\Bigl(\text{等价于离散矩条件 } \sum_{k=0}^{L-1} k^r g_k = 0\Bigr).
> $$
>
> 在全部具备 $p$ 阶消失矩的紧支正交小波中，**Daubechies 小波**（记作 $\mathrm{D}_{2p}$）达到理论最小滤波器长度 $L=2p$ 与最小支集长度 $2p-1$：
>
> - $p=1$ 即 **Haar 小波**：$h = \bigl(\frac{1}{\sqrt{2}},\frac{1}{\sqrt{2}}\bigr)$，$g = \bigl(\frac{1}{\sqrt{2}},-\frac{1}{\sqrt{2}}\bigr)$，仅消去常值多项式；
> - $p=2$ 即 **Daubechies-4（D4）小波**：滤波器系数为
>
> $$
> h = \frac{1}{4\sqrt{2}}\bigl(1+\sqrt{3},\; 3+\sqrt{3},\; 3-\sqrt{3},\; 1-\sqrt{3}\bigr), \tag{6.3}
> $$
>
>   $g=(h_3,-h_2,h_1,-h_0)$，精确同时满足 $\sum g_k = 0$ 与 $\sum k g_k = 0$。

> [!IMPORTANT] 命题 6.4（局部光滑函数的细节系数指数衰减律）
> 设母小波 $\psi$ 的支集包含于 $[0,S]$ 且具有 $p$ 阶消失矩。若函数 $f$ 在二进支集区间 $I_{j,k} \coloneqq [2^{-j}k,\, 2^{-j}(k+S)]$ 上属于 $C^p$，则细节系数满足
>
> $$
> |d_{j,k}| = |\langle f, \psi_{j,k}\rangle|
>   \le \frac{S^p\,\|\psi\|_{L^1}}{p!}\,\|f^{(p)}\|_{L^\infty(I_{j,k})}\,2^{-j(p+1/2)}. \tag{6.4}
> $$

**证明.** 在 $x_0 \coloneqq 2^{-j}k$ 处对 $f$ 作 $p-1$ 阶带 Lagrange 余项的 Taylor 展开：$f(x) = P_{p-1}(x) + R_p(x)$，其中 $P_{p-1}\in\mathcal{P}_{p-1}$，且对一切 $x\in I_{j,k}$ 有 $|R_p(x)|\le \frac{\|f^{(p)}\|_{L^\infty(I_{j,k})}}{p!}|x-x_0|^p \le \frac{\|f^{(p)}\|_{L^\infty(I_{j,k})}}{p!}(S\,2^{-j})^p$。由于 $\psi$ 具有 $p$ 阶消失矩，任意次数不超过 $p-1$ 的多项式经伸缩平移后仍与 $\psi_{j,k}$ 正交，故 $\langle P_{p-1},\psi_{j,k}\rangle = 0$。于是

$$
|d_{j,k}|
  = \Bigl|\int_{I_{j,k}} R_p(x)\,2^{j/2}\psi(2^j x - k)\,\mathrm{d} x\Bigr|
  \le \|R_p\|_{L^\infty(I_{j,k})}\,2^{-j/2}\int_0^S |\psi(u)|\,\mathrm{d} u,
$$

其中作代换 $u=2^j x - k$（$\mathrm{d} x = 2^{-j}\mathrm{d} u$）。代入余项上界立得 (6.4)。 $\blacksquare$

#### 例 6.5（Haar 与 D4 在分段线性信号上的稀疏度对比）

考察包含常值跃变的四点信号 $x=(2,2,5,5)^T$：经第一层 Haar 分解得平均 $a_1=(2\sqrt{2}, 5\sqrt{2})^T$、细节 $d_1=(0,0)^T$；第二层得总平均 $a_0=7$、细节 $d_0=-3$，能量 $7^2+(-3)^2=58=2^2+2^2+5^2+5^2$ 严格守恒。但若信号为离散线性斜坡 $x_n = n$（$n=0,1,\dots,7$），Haar 细节系数为 $d^{\mathrm{Haar}}_m = \frac{2m-(2m+1)}{\sqrt{2}}=-\frac{1}{\sqrt{2}}\neq 0$，全部细节皆非零；而套用式 (6.3) 的 D4 高通滤波器，在内部点处

$$
d^{\mathrm{D4}}_m = \sum_{k=0}^3 g_k (2m+k)
  = 2m\sum_{k=0}^3 g_k + \sum_{k=0}^3 k g_k = 0 + 0 = 0.
$$

两阶消失矩将线性趋势完全消去，仅在跨周期边界或真实跃变处留下极少数大系数，这正是小波阈值去噪（Donoho–Johnstone 软阈值）能将高斯白噪声与光滑结构干净分离的根本机制。

### 6.1.1 双正交小波、提升格式与框架理论

尽管 Daubechies 紧支正交小波兼具紧支性与高阶消失矩，但经典结果指出：除不连续的 Haar 小波外，不存在任何实值、紧支、正交且*对称*（线性相位）的小波基。在图像编码（如 JPEG2000）与几何信号处理中，非对称滤波器会在边缘附近引入相位畸变。突破这一限制的两条经典推广路径是放宽单基正交性的**双正交小波**（及空间域**提升格式**）以及放宽线性无关性的**框架理论**。

> [!NOTE] 定义 6.6（双正交小波与提升格式（Lifting Scheme））
> 1. **双正交小波**（biorthogonal wavelets）：构造一对对偶多分辨分析 $\{V_j\},\{\widetilde{V}_j\}$ 与两套紧支滤波器——分析（分解）滤波器 $(\widetilde{h},\widetilde{g})$ 与合成（重构）滤波器 $(h,g)$，放弃自正交而仅要求跨基**双正交条件**：
>
> $$
> \langle \phi_{0,0},\, \widetilde{\phi}_{0,m}\rangle = \delta_{0m},
>     \qquad
>     \langle \psi_{j,k},\, \widetilde{\psi}_{j',k'}\rangle = \delta_{jj'}\delta_{kk'}
> $$
>
>   （离散滤波器须满足双正交必要条件 $\sum_k h_k \widetilde{h}_{k-2m}=\delta_{0m}$，并常取典范高通配对 $g_k = (-1)^k\widetilde{h}_{1-k},\ \widetilde{g}_k=(-1)^k h_{1-k}$，可差偶数平移或互逆缩放；由滤波器反推 $L^2$ 双正交还需满足 Cohen 谱条件）。双正交性允许分析与合成小波独立分配消失矩与光滑度，并同时实现紧支性与精确对称（如双正交 CDF 5/3 与 9/7 样条小波）。
> 2. **提升格式**（lifting scheme）：在时域或空间域将信号分裂，交替执行若干次预测和更新，必要时再作缩放。下面给出一轮提升：
>
> - **分裂**（Split）：将信号按偶奇下标拆分为 $s_k^{(0)} = x_{2k}$ 与 $d_k^{(0)} = x_{2k+1}$；
> - **预测**（Predict，对偶提升）：用偶分量局部多项式预测奇分量并记录残差 $d_k \leftarrow d_k^{(0)} - P(s^{(0)})_k$，直接注入所需阶数的消失矩（例如线性预测 $d_k = x_{2k+1} - \frac{1}{2}(x_{2k}+x_{2k+2})$ 使任意线性斜坡细节归零）；
> - **更新**（Update，原始提升）：用细节修正偶分量 $s_k \leftarrow s_k^{(0)} + U(d)_k$ 以保持粗尺度均值等低阶矩（例如 $s_k = x_{2k} + \frac{1}{4}(d_{k-1}+d_k)$ 与上述预测组合恰为 CDF 5/3 双正交小波）。
>
>   精确逆变换只需按相反顺序反转加减号：$s^{(0)} \leftarrow s - U(d)$、$d^{(0)} \leftarrow d + P(s^{(0)})$ 再交错合并。若正反变换对预测值与更新值采用相同的整数舍入规则，就可实现整数到整数的无损可逆变换。提升格式不依赖 Fourier 变换，可直接推广至有界区间、曲网格与图信号。

另一条放松正交基约束的途径是允许表示原子集具有**冗余性**（overcompleteness）：放弃线性无关而保持能量等价，由此诞生 Hilbert 空间中的**框架理论**（frame theory），它统一了短时 Fourier 变换（Gabor 框架）、连续小波离散化与冗余字典抗噪重构。

> [!IMPORTANT] 定理 6.7（框架算子、紧框架、典范对偶框架与冗余抗噪稳定性）
> 设 $\mathcal{H}$ 为可分 Hilbert 空间。称可数族 $\{\varphi_i\}_{i\in I}\subset\mathcal{H}$ 是 $\mathcal{H}$ 的一个**框架**（frame），若存在**框架界** $0 < A \le B < \infty$ 使对一切 $f\in\mathcal{H}$ 成立
>
> $$
> A\|f\|_{\mathcal{H}}^2 \le \sum_{i\in I} |\langle f, \varphi_i\rangle|^2 \le B\|f\|_{\mathcal{H}}^2. \tag{6.5}
> $$
>
> 当 $A=B$ 时称为**$A$-紧框架**（$A$-tight frame）；当 $A=B=1$ 时称为 **Parseval 框架**。定义分析算子 $T:\mathcal{H}\to\ell^2(I)$ 为 $(Tf)_i \coloneqq \langle f, \varphi_i\rangle$，合成算子 $T^* c = \sum_{i\in I} c_i\varphi_i$，以及**框架算子**（frame operator）$S \coloneqq T^* T : \mathcal{H}\to\mathcal{H}$（即 $Sf = \sum_{i\in I}\langle f,\varphi_i\rangle\varphi_i$）。则：
>
> 1. **可逆性与典范对偶框架**：$S$ 有界自伴严格正定，满足算子序 $A I \preceq S \preceq B I$ 且 $B^{-1} I \preceq S^{-1} \preceq A^{-1} I$。令**典范对偶框架**（canonical dual frame）为 $\widetilde{\varphi}_i \coloneqq S^{-1}\varphi_i$，则 $\{\widetilde{\varphi}_i\}$ 是框架界为 $B^{-1}, A^{-1}$ 的框架，且对所有 $f\in\mathcal{H}$ 精确成立无损重构公式
>
> $$
> f = \sum_{i\in I} \langle f, \varphi_i\rangle\,\widetilde{\varphi}_i
>       = \sum_{i\in I} \langle f, \widetilde{\varphi}_i\rangle\,\varphi_i.
> $$
>
>   特别地，对 $A$-紧框架有 $S = A I$，无需算子求逆即得 $f = \frac{1}{A}\sum_{i\in I}\langle f,\varphi_i\rangle\varphi_i$。
> 2. **冗余抗噪稳定性**：在有限维空间 $\mathcal{H}={\mathbb{R}}^d$ 中，设 $\{\varphi_i\}_{i=1}^N$（$N\ge d$）为 $N$ 个单位向量（$\|\varphi_i\|_2=1$）构成的 $A$-紧框架（此时冗余度必为 $A = N/d$）。若测量系数受独立同分布零均值白噪声污染：$y_i = \langle f,\varphi_i\rangle + \eta_i$（$\mathbb{E}[\eta_i\eta_j]=\sigma^2\delta_{ij}$），则典范线性重构 $\widehat{f} \coloneqq \frac{1}{A}T^* y = \frac{1}{A}\sum_{i=1}^N y_i \varphi_i$ 的均方误差满足
>
> $$
> \mathbb{E}\bigl[\|\widehat{f} - f\|_2^2\bigr]
>     = \frac{d}{A}\,\sigma^2 = \frac{d^2}{N}\,\sigma^2, \tag{6.6}
> $$
>
>   相较标准正交基（$N=d, A=1$，误差 $d\sigma^2$），噪声均方误差按冗余倍数 $A=N/d$ 成反比衰减。

**证明.** (1) 由 $\langle Sf, f\rangle = \langle T^* T f, f\rangle = \|Tf\|_{\ell^2}^2 = \sum_{i\in I}|\langle f,\varphi_i\rangle|^2$，式 (6.5) 等价于 $A I \preceq S \preceq B I$。故自伴算子 $S$ 的谱落于 $[A,B]\subset(0,\infty)$，从而 $S$ 可逆且 $B^{-1}I \preceq S^{-1}\preceq A^{-1}I$。由 $f = S^{-1}Sf = \sum_i \langle f,\varphi_i\rangle S^{-1}\varphi_i = \sum_i \langle f,\varphi_i\rangle\widetilde{\varphi}_i$ 及 $f = S(S^{-1}f) = \sum_i \langle S^{-1}f,\varphi_i\rangle\varphi_i = \sum_i \langle f,\widetilde{\varphi}_i\rangle\varphi_i$（利用 $S^{-1}$ 自伴性）即证双重构公式。同时 $\sum_i |\langle f,\widetilde{\varphi}_i\rangle|^2 = \|T S^{-1} f\|_{\ell^2}^2 = \langle S^{-1}f, f\rangle \in [B^{-1}\|f\|^2, A^{-1}\|f\|^2]$。

(2) 在 ${\mathbb{R}}^d$ 中，$S = \sum_{i=1}^N \varphi_i \varphi_i^T = A I_d$，两边取迹得 $A d = \operatorname{Tr}(S) = \sum_{i=1}^N \|\varphi_i\|_2^2 = N$，故 $A = N/d$。由于 $\frac{1}{A} T^* T f = f$，重构误差仅来自噪声投影：$\widehat{f} - f = \frac{1}{A} T^* \eta$。利用迹循环性质与 $\mathbb{E}[\eta\eta^T] = \sigma^2 I_N$：

$$
\mathbb{E}\bigl[\|\widehat{f} - f\|_2^2\bigr]
  = \frac{1}{A^2}\mathbb{E}\bigl[\eta^T T T^* \eta\bigr]
  = \frac{\sigma^2}{A^2}\operatorname{Tr}(T T^*)
  = \frac{\sigma^2}{A^2}\operatorname{Tr}(T^* T)
  = \frac{\sigma^2}{A^2}(A d)
  = \frac{d}{A}\sigma^2.
$$

代入 $A = N/d$ 即证 (6.6)。这源于噪声落于 $\operatorname{range}(T)^\perp$（维数 $N-d$）中的分量被合成算子 $T^*$ 自动正交滤除，同时冗余表示对部分系数丢包（erasure）亦具备天然容错能力。 $\blacksquare$

## 6.2 再生核 Hilbert 空间、表示定理与 Barron 空间

当输入空间 $\mathcal{X}$ 维度升高或结构非欧（如图、序列、分布）时，预设规则网格基不再可行。核方法与浅层神经表示提供了两条重要的函数空间路径：前者基于固定正定核的 Hilbert 空间几何，后者基于可变原子的 Banach 变分范数。

> [!NOTE] 定义 6.8（再生核 Hilbert 空间（RKHS）与正定核）
> 设 $\mathcal{X}$ 为非空集合。
>
> 1. 由实值函数构成的 Hilbert 空间 $(\mathcal{H}, \langle\cdot,\cdot\rangle_{\mathcal{H}})$ 称为**再生核 Hilbert 空间**（RKHS），若对每一点 $x\in\mathcal{X}$，点求值泛函 $\operatorname{ev}_x: f\mapsto f(x)$ 均为 $\mathcal{H}$ 上的连续线性泛函。
> 2. 由 Riesz 表示定理（卷三第 12 章），对每个 $x\in\mathcal{X}$ 存在唯一元素 $K_x\in\mathcal{H}$ 满足**再生性质** $f(x)=\langle f, K_x\rangle_{\mathcal{H}}$（$\forall f\in\mathcal{H}$）。二元函数 $k(x,y) \coloneqq K_y(x) = \langle K_y, K_x\rangle_{\mathcal{H}}$ 称为 $\mathcal{H}$ 的**再生核**。
> 3. 对称函数 $k:\mathcal{X}\times\mathcal{X}\to{\mathbb{R}}$ 称为**正定核**（positive definite / Mercer 核），若对任意有限点集 $x_1,\dots,x_n\in\mathcal{X}$ 对应的 Gram 矩阵 $K = [k(x_i,x_j)]_{i,j=1}^n$ 均对称半正定，即 $\sum_{i,j=1}^n c_i c_j k(x_i,x_j)\ge 0$（$\forall c\in{\mathbb{R}}^n$）。

再生核显然是对称正定核（因为 $\sum_{i,j} c_i c_j k(x_i,x_j) = \|\sum_i c_i K_{x_i}\|_{\mathcal{H}}^2\ge 0$）。反过来，任意对称正定核都唯一对应一个 RKHS。

> [!IMPORTANT] 定理 6.9（Moore–Aronszajn 定理）
> 对任意对称正定核 $k:\mathcal{X}\times\mathcal{X}\to{\mathbb{R}}$，存在唯一的以 $k$ 为再生核的 RKHS $\mathcal{H}_k$。

**证明.** 对每个 $y\in\mathcal{X}$ 定义截面函数 $K_y(\cdot)\coloneqq k(\cdot,y)$，令有限线性张成空间为 $\mathcal{H}_0 \coloneqq \operatorname{span}\{K_y : y\in\mathcal{X}\}$。对 $f=\sum_{i=1}^m a_i K_{x_i}$ 与 $g=\sum_{j=1}^r b_j K_{y_j}$，定义双线性型

$$
\langle f, g\rangle_{\mathcal{H}_0}
  \coloneqq \sum_{i=1}^m \sum_{j=1}^r a_i b_j k(x_i, y_j)
  = \sum_{i=1}^m a_i g(x_i) = \sum_{j=1}^r b_j f(y_j).
$$

后两个等式表明 $\langle f,g\rangle_{\mathcal{H}_0}$ 仅依赖函数 $f,g$ 本身而与展开表示无关，故良定义，且满足对称性、双线性、半正定性（由核正定性）及再生性 $\langle f, K_x\rangle_{\mathcal{H}_0} = f(x)$。对半正定内积应用 Cauchy–Schwarz 不等式得

$$
|f(x)|^2 = |\langle f, K_x\rangle_{\mathcal{H}_0}|^2
  \le \langle f, f\rangle_{\mathcal{H}_0}\,k(x,x).
$$

由此若 $\langle f,f\rangle_{\mathcal{H}_0}=0$，则对一切 $x\in\mathcal{X}$ 有 $f(x)=0$，即 $f\equiv 0$，故 $\langle\cdot,\cdot\rangle_{\mathcal{H}_0}$ 严格正定，使 $\mathcal{H}_0$ 成为内积空间。

取 $\mathcal{H}_0$ 的抽象 Hilbert 完备化 $\mathcal{H}_k$。对任意 Cauchy 列 $\{f_n\}\subset\mathcal{H}_0$，上述不等式给出 $|f_n(x)-f_m(x)|\le \sqrt{k(x,x)}\,\|f_n-f_m\|_{\mathcal{H}_0}$，故 $\{f_n(x)\}$ 对每一点 $x$ 均逐点收敛到实值函数 $f(x)$。将完备化元素等同于其逐点极限函数，验证 $\mathcal{H}_0$ 中与 $f\equiv 0$ 对应的极限唯一为零元素（若 $f_n\to 0$ 逐点且在 $\mathcal{H}_0$ 中 Cauchy，则对任意 $g=\sum b_j K_{y_j}\in\mathcal{H}_0$ 有 $\lim_n\langle f_n, g\rangle = \lim_n\sum b_j f_n(y_j)=0$，由稠密性知 $\|f_n\|\to 0$），且再生性质连续延拓至全空间 $\mathcal{H}_k$。唯一性源于：任何以 $k$ 为再生核的 RKHS 必包含 $\mathcal{H}_0$ 作为等距子空间，且 $\mathcal{H}_0^\perp = \{f : f(x)=\langle f,K_x\rangle=0\ \forall x\} = \{0\}$，故 $\mathcal{H}_0$ 必在其中稠密。 $\blacksquare$

即使 $\mathcal{H}_k$ 是无穷维函数空间（例如高斯径向基核 $k(x,y)=\exp(-\|x-y\|_2^2/(2\sigma^2))$），在有限样本上求解正则化经验风险极小化时，最优解始终落入由样本核截面张成的有限维子空间。

> [!IMPORTANT] 定理 6.10（RKHS 表示定理与核岭回归）
> 设 $\mathcal{H}$ 是具有再生核 $k$ 的 RKHS，给定样本 $(x_1,y_1),\dots,(x_n,y_n)\in\mathcal{X}\times{\mathbb{R}}$、任意仅依赖样本点预测值的损失函数 $\mathcal{L}:{\mathbb{R}}^n\to{\mathbb{R}}\cup\{+\infty\}$，以及严格单调递增的正则化惩罚 $\Omega:[0,\infty)\to{\mathbb{R}}$。若泛函
>
> $$
> \mathcal{J}(f) \coloneqq \mathcal{L}\bigl(f(x_1),\dots,f(x_n)\bigr) + \Omega(\|f\|_{\mathcal{H}}) \tag{6.7}
> $$
>
> 在 $\mathcal{H}$ 上存在有限值极小值点 $f^*$（即 $\mathcal{J}(f^*)<\infty$），则 $f^*$ 必属于有限维子空间 $\mathcal{H}_D \coloneqq \operatorname{span}\{k(\cdot,x_1),\dots,k(\cdot,x_n)\}$，即存在 $\alpha\in{\mathbb{R}}^n$ 使
>
> $$
> f^*(x) = \sum_{i=1}^n \alpha_i\,k(x, x_i).
> $$
>
> 特别地，对**核岭回归** $\min_{f\in\mathcal{H}}\bigl\{\sum_{i=1}^n(f(x_i)-y_i)^2 + \lambda\|f\|_{\mathcal{H}}^2\bigr\}$（$\lambda>0$），记 Gram 矩阵 $K_{ij}=k(x_i,x_j)$，其唯一最优解可由线性方程组
>
> $$
> (K + \lambda I_n)\,\alpha = y \tag{6.8}
> $$
>
> 的唯一解 $\alpha$ 给出。

**证明.** 由于 $\mathcal{H}_D$ 是 Hilbert 空间 $\mathcal{H}$ 的有限维（故闭）子空间，任意 $f\in\mathcal{H}$ 均可唯一正交分解为 $f = f_D + f_\perp$，其中 $f_D\in\mathcal{H}_D$、$f_\perp\in\mathcal{H}_D^\perp$。对每个训练样本 $x_i$，由再生性质及 $k(\cdot,x_i)\in\mathcal{H}_D$ 得

$$
f(x_i) = \langle f_D + f_\perp,\, k(\cdot,x_i)\rangle_{\mathcal{H}}
  = \langle f_D,\, k(\cdot,x_i)\rangle_{\mathcal{H}} + 0 = f_D(x_i).
$$

因此经验损失项 $\mathcal{L}(f(x_1),\dots,f(x_n)) = \mathcal{L}(f_D(x_1),\dots,f_D(x_n))$ 完全不受 $f_\perp$ 影响。另一方面，由勾股定理 $\|f\|_{\mathcal{H}}^2 = \|f_D\|_{\mathcal{H}}^2 + \|f_\perp\|_{\mathcal{H}}^2$ 及 $\Omega$ 的严格递增性，

$$
\mathcal{J}(f)
  = \mathcal{L}(f_D(x_1),\dots,f_D(x_n)) + \Omega\Bigl(\sqrt{\|f_D\|_{\mathcal{H}}^2+\|f_\perp\|_{\mathcal{H}}^2}\Bigr)
  \ge \mathcal{J}(f_D),
$$

且当 $\mathcal{J}(f)<\infty$ 时等号当且仅当 $\|f_\perp\|_{\mathcal{H}}=0$（即 $f_\perp = 0$）时成立。故任何有限值全局极小值点 $f^*$ 必满足 $f^*=f_D\in\mathcal{H}_D$。

代入 $f=\sum_{i=1}^n\alpha_i k(\cdot,x_i)$ 至核岭回归目标：样本预测向量为 $K\alpha$，RKHS 范数平方为 $\|f\|_{\mathcal{H}}^2 = \alpha^T K\alpha$，故目标化为二次函数 $\Phi(\alpha) \coloneqq \|K\alpha - y\|_2^2 + \lambda \alpha^T K\alpha$。对其求梯度并置零得

$$
\frac{1}{2}\nabla\Phi(\alpha) = K(K\alpha - y + \lambda\alpha) = K\bigl((K+\lambda I_n)\alpha - y\bigr) = 0.
$$

由于 $K\succeq 0$ 且 $\lambda>0$，$K+\lambda I_n \succ 0$ 必可逆，取 $\alpha = (K+\lambda I_n)^{-1}y$ 即满足一阶最优性条件；又原泛函在 $\mathcal{H}$ 上关于 $f$ 严格凸（$\lambda\|f\|_{\mathcal{H}}^2$ 严格凸），故该 $\alpha$ 给出全空间唯一全局极小解 $f^*$。 $\blacksquare$

#### 例 6.11（两点核岭回归的谱收缩几何）

设两点 Gram 矩阵 $K=\begin{pmatrix}1 & 0.9 \\ 0.9 & 1\end{pmatrix}$、正则参数 $\lambda=0.1$、观测值 $y=(2,0)^T$。对 $K$ 作谱分解，特征向量 $u_1=\frac{1}{\sqrt{2}}(1,1)^T$（和方向）与 $u_2=\frac{1}{\sqrt{2}}(1,-1)^T$（差方向）对应特征值 $\mu_1=1.9$ 与 $\mu_2=0.1$。拟合值 $\widehat{y}=K(K+\lambda I)^{-1}y$ 在特征基上独立执行谱滤子收缩 $\mu_i\mapsto\frac{\mu_i}{\mu_i+\lambda}$：和方向乘以 $\frac{1.9}{2.0}=0.95$，高频差方向乘以 $\frac{0.1}{0.2}=0.5$。将 $y=(1,1)^T+(1,-1)^T$ 代入立得 $\widehat{y}=0.95(1,1)^T+0.5(1,-1)^T=(1.45,0.45)^T$。可见核岭回归通过保留大特征值平滑模态、压制小特征值高频振荡来权衡偏差与方差。

在固定核 RKHS 中，若目标函数光滑度不随维度 $d$ 增长，经典 Sobolev 逼近仍会遭遇 $O(m^{-s/d})$ 的维数灾难。若允许从连续参数族 $\Theta$ 中自适应挑选特征原子（对应两层无限宽神经网络的积分极限），就进入了 **Barron 空间**。

> [!NOTE] 定义 6.12（Barron 空间与变分范数）
> 设 $\mathcal{X}\subset{\mathbb{R}}^d$ 为输入域，$\mu$ 为 $\mathcal{X}$ 上的概率测度，$\{\phi_\theta:\mathcal{X}\to{\mathbb{R}}\}_{\theta\in\Theta}$ 为关于参数和输入联合可测且满足一致二阶矩界 $R \coloneqq \sup_{\theta\in\Theta}\|\phi_\theta\|_{L^2(\mu)} < \infty$ 的有界特征原子族（例如单隐层神经单元 $\sigma(w^T x+b)$ 或归一化 Fourier 原子 $\cos(\omega^T x + \varphi)$）。定义 **Barron 空间** $\mathcal{B}$ 为一切可表为有限全变差符号测度积分
>
> $$
> f(x) = \int_\Theta \phi_\theta(x)\,\mathrm{d}\nu(\theta)
> $$
>
> 的 $L^2(\mu)$ 函数全体（按几乎处处相等识别），并赋予**变分范数**（Barron 范数）
>
> $$
> \|f\|_{\mathcal{B}} \coloneqq \inf\left\{ \int_\Theta |\mathrm{d}\nu(\theta)| : f(x)=\int_\Theta \phi_\theta(x)\,\mathrm{d}\nu(\theta)\right\}.
> $$

> [!IMPORTANT] 定理 6.13（Barron 空间 $O(m^{-1/2})$ 维数无关逼近定理）
> 设 $f\in\mathcal{B}$ 满足 $\|f\|_{\mathcal{B}}<\infty$。则对任意正整数 $m\ge 1$，存在 $m$ 个原子参数 $\theta_1,\dots,\theta_m\in\Theta$ 与权重 $c_1,\dots,c_m\in{\mathbb{R}}$（满足 $\sum_{j=1}^m |c_j|\le \|f\|_{\mathcal{B}}$），使得有限宽逼近 $f_m(x)\coloneqq\sum_{j=1}^m c_j \phi_{\theta_j}(x)$ 达到与环境维度 $d$ 无关的 $L^2(\mu)$ 逼近误差：
>
> $$
> \|f - f_m\|_{L^2(\mu)} \le \frac{R\,\|f\|_{\mathcal{B}}}{\sqrt{m}}. \tag{6.9}
> $$

**证明.** 若 $\|f\|_{L^2(\mu)}=0$，取 $c_1=\cdots=c_m=0$ 结论平凡。下设 $\|f\|_{L^2(\mu)}>0$，由 Minkowski 积分不等式知 $\|f\|_{L^2(\mu)}\le R\|f\|_{\mathcal{B}}$，故 $\|f\|_{\mathcal{B}}>0$。由下确界定义，存在符号测度 $\nu$ 表出 $f$ 且全变差满足 $B \coloneqq \int_\Theta |\mathrm{d}\nu(\theta)| \le (1 + m^{-1/2})\|f\|_{\mathcal{B}}$。利用 Jordan–Radon–Nikodym 分解写出 $\mathrm{d}\nu(\theta) = B\,s(\theta)\,\mathrm{d}\pi(\theta)$，其中 $s(\theta)\in\{+1,-1\}$ 为密度符号，$\pi \coloneqq |\nu|/B$ 为 $\Theta$ 上的概率测度，于是 $f(x) = \mathbb{E}_{\theta\sim\pi}\bigl[B\,s(\theta)\,\phi_\theta(x)\bigr]$。

令缩放因子 $\lambda \coloneqq \|f\|_{\mathcal{B}}/B \in (0,1]$，由 $B\le (1+m^{-1/2})\|f\|_{\mathcal{B}}$ 得 $1-\lambda = \frac{B-\|f\|_{\mathcal{B}}}{B} \le \frac{\lambda}{\sqrt{m}}$，即 $(1-\lambda)^2 - \frac{\lambda^2}{m} \le 0$。独立同分布抽取 $\theta_1,\dots,\theta_m\sim\pi$，记 $Z_j(x)\coloneqq B\,s(\theta_j)\phi_{\theta_j}(x)$，并构造缩放随机逼近 $\widetilde{F}_m(x) \coloneqq \frac{\lambda}{m}\sum_{j=1}^m Z_j(x) = \sum_{j=1}^m c_j\phi_{\theta_j}(x)$，其中 $c_j \coloneqq \frac{\|f\|_{\mathcal{B}}s(\theta_j)}{m}$ 恒满足 $\sum_{j=1}^m |c_j| = \|f\|_{\mathcal{B}}$ 且 $\mathbb{E}[\widetilde{F}_m(x)] = \lambda f(x)$。由偏差–方差分解、Fubini 定理与 $\operatorname{Var}(Z_1(x)) = \mathbb{E}[Z_1(x)^2] - f(x)^2$ 得

$$
\begin{aligned}
\mathbb{E}\bigl[\|\widetilde{F}_m - f\|_{L^2(\mu)}^2\bigr]
  &= \int_{\mathcal{X}} \Bigl((1-\lambda)^2 f(x)^2
     + \frac{\lambda^2}{m}\operatorname{Var}\bigl(Z_1(x)\bigr)\Bigr)\mathrm{d}\mu(x) \\
  &= \Bigl((1-\lambda)^2 - \frac{\lambda^2}{m}\Bigr)\|f\|_{L^2(\mu)}^2 \\
  &\quad + \frac{\lambda^2 B^2}{m}\,\mathbb{E}_{\theta\sim\pi}\bigl[\|\phi_\theta\|_{L^2(\mu)}^2\bigr]
   \le \frac{R^2\|f\|_{\mathcal{B}}^2}{m}.
\end{aligned}
$$

既然非负随机量 $\|\widetilde{F}_m-f\|_{L^2(\mu)}^2$ 的期望不超过 $\frac{R^2\|f\|_{\mathcal{B}}^2}{m}$，必存在确定性样本实现 $(\theta_1,\dots,\theta_m)\in\Theta^m$ 使 $f_m$ 同时满足 $\sum_{j=1}^m |c_j| = \|f\|_{\mathcal{B}}$ 与 (6.9)。 $\blacksquare$

定理 6.13 清晰地解释了自适应特征选取的优势：速率 $O(m^{-1/2})$ 的指数完全独立于维数 $d$；维数复杂性并未凭空消失，而是被严格封装在常数 $R$ 与 $\|f\|_{\mathcal{B}}$ 之中。例如取带相位的余弦原子时，对具有可积 Fourier 变换的实函数，Fourier 反演直接给出有限全变差的表示。

## 6.3 FFT、NUFFT 与压缩感知的精确恢复理论

从频域采样到欠定线性逆问题，快速 Fourier 变换提供了高效算法，而压缩感知则建立了信息论意义下的最优测量与重构准则。

> [!IMPORTANT] 命题 6.14（Cooley–Tukey 快速 Fourier 变换与非均匀 FFT）
> 设长度 $N=2M$ 为偶数，向量 $x=(x_0,\dots,x_{N-1})^T\in{\mathbb{C}}^N$ 的离散 Fourier 变换（DFT）为 $\widehat{x}_k \coloneqq \sum_{n=0}^{N-1} x_n \omega_N^{-kn}$（$\omega_N \coloneqq e^{2\pi i/N}$）。将求和按偶数下标 $n=2r$ 与奇数下标 $n=2r+1$ 拆分，并记偶、奇半长序列的 $M$ 点 DFT 为 $E_k, O_k$，则成立**蝶形恒等式**：
>
> $$
> \widehat{x}_k = E_k + \omega_N^{-k} O_k,
>   \qquad
>   \widehat{x}_{k+M} = E_k - \omega_N^{-k} O_k,
>   \qquad k=0,\dots,M-1.
> $$
>
> 当 $N=2^J$ 时，递归拆分使复杂度递推满足 $T(N)=2T(N/2)+O(N)$，从而总计算量从朴素矩阵乘的 $O(N^2)$ 降至 $O(N\log N)$。

**证明.** 利用 $\omega_N^{-2rk} = \omega_M^{-rk}$ 与 $\omega_N^{-M}=-1$ 直接展开：

$$
\begin{aligned}
\widehat{x}_k
  &= \sum_{r=0}^{M-1} x_{2r}\omega_M^{-rk}
     + \omega_N^{-k}\sum_{r=0}^{M-1} x_{2r+1}\omega_M^{-rk}
   = E_k + \omega_N^{-k} O_k, \\
  \widehat{x}_{k+M}
  &= \sum_{r=0}^{M-1} x_{2r}\omega_M^{-rk}
     + \omega_N^{-k}\omega_N^{-M}\sum_{r=0}^{M-1} x_{2r+1}\omega_M^{-rk}
   = E_k - \omega_N^{-k} O_k.
\end{aligned}
$$

对 $N=2^J$ 将递推 $T(N)=2T(N/2)+cN$ 展开 $J=\log_2 N$ 层递归树，每层 $2^r$ 个规模为 $N/2^r$ 的子问题合计耗费 $cN$ 次运算，故总代价 $T(N)=N T(1)+cN\log_2 N = O(N\log N)$。上述奇偶分治蝶形结构与卷九第 16 章有限域上的 Cooley–Tukey 数论变换（NTT）完全同构，仅须留意本节复数 DFT 按分析惯例取负指数 $\omega_N^{-kn}$，与卷九多项式求值 NTT 所取正指数 $\omega^{+jk}$ 符号相反。 $\blacksquare$

当采样点 $t_j\in[0,1)$ 非均匀分布时，直接计算非均匀 DFT 仍需 $O(NM)$；**非均匀快速 Fourier 变换（NUFFT）**通过三步将其降回 $O(N\log N + M)$：(i) 选取频谱在混叠频带内足够小的局部核窗 $\psi$（如截断高斯窗或 Kaiser–Bessel 窗），将每个非均匀样本卷积涂抹（spreading）至过采样率为 $\sigma\approx 2$ 的均匀密网格的近邻点上；(ii) 在该过采样均匀网格上执行标准 FFT；(iii) 在频域逐点除以窗函数的精确 Fourier 变换 $\widehat{\psi}_k$（去窗校正）。

> **注 6.15（NUFFT 的 Kaiser–Bessel 窗与定量涂抹误差界）**：
在 NUFFT 工程实现中，**Kaiser–Bessel 窗函数**因逼近时频能量最集中的扁长椭球波函数而成为常用的高精度窗。在尺寸为 $M_{\mathrm{os}} = \sigma N$（过采样率 $\sigma > 1$，常取 $\sigma=2$）的过采样均匀网格上，取跨度为 $W$ 个网格点（物理半宽 $a = \frac{W}{2\sigma N}$）的 Kaiser–Bessel 窗及其解析 Fourier 变换：

$$
\psi_{\mathrm{KB}}(x)
  = \frac{I_0\!\left(\beta\sqrt{1 - (x/a)^2}\right)}{I_0(\beta)}\,\mathbf{1}_{|x|\le a},
  \qquad
  \widehat{\psi}_{\mathrm{KB}}(\omega)
  = \frac{2a\,\sinh\sqrt{\beta^2 - (a\omega)^2}}{I_0(\beta)\sqrt{\beta^2 - (a\omega)^2}},
$$

其中 $I_0$ 为零阶修正第一类 Bessel 函数。令形状参数匹配最近混叠频带边缘 $\beta \coloneqq \pi W\bigl(1 - \frac{1}{2\sigma}\bigr)$，并记 $t=\pi W\sqrt{1-1/\sigma}$。在通带边缘 $\omega=\pi N$，最近混叠频率的绝对值为 $(2\sigma-1)\pi N$，此处 $|a\omega_{\mathrm{alias}}|=\beta$。由上式取极限可得这一项与主项的幅值比：

$$
\frac{|\widehat{\psi}_{\mathrm{KB}}((2\sigma-1)\pi N)|}{|\widehat{\psi}_{\mathrm{KB}}(\pi N)|}
  = \frac{t}{\sinh t}\sim 2t e^{-t}\qquad (W\to\infty).
$$

因此在固定过采样率下，将这一项压至 $\varepsilon$ 只需 $W=O(\log(1/\varepsilon))$。以 $\sigma=2$、$W=16$ 为例，上式约为 $2.60\times10^{-14}$。估计全部混叠误差还要考虑其余频带。给定窗宽时总算术代价为 $O(\sigma N\log(\sigma N)+MW)$。

接下来进入欠定线性测量问题：若目标信号本身或其正交基变换系数是稀疏的，如何从远少于维数 $n$ 的 $m$ 次线性测量中实现精确重构？

> [!NOTE] 定义 6.16（稀疏恢复、基追踪、NSP 与 RIP）
> 设欠定**测量算子** $A\in{\mathbb{R}}^{m\times n}$（$m<n$；若物理信号 $u=\Psi x$ 在正交基 $\Psi$ 下稀疏且物理观测为 $y=Mu$，则有效测量算子为 $A=M\Psi$）。记向量 $x\in{\mathbb{R}}^n$ 的**支集** $\operatorname{supp}(x)\coloneqq\{i: x_i\neq 0\}$，非零元个数 $\|x\|_0 \coloneqq |\operatorname{supp}(x)|$；若 $\|x\|_0 \le s$，称 $x$ 为 **$s$-稀疏向量**，记其集合为 $\Sigma_s$。对任意指标集 $S\subseteq\{1,\dots,n\}$，记 $h_S\in{\mathbb{R}}^n$ 为仅保留 $S$ 上分量、其余置零的截断向量。与列子矩阵 $A_S$ 配合使用时，$x_S$ 表示只列出 $S$ 中坐标的短向量。
>
> 1. **基追踪**（Basis Pursuit）：用 $\ell_1$ 范数替代非凸 NP-难的 $\ell_0$ 计数，由测量 $y=Ax$ 求解凸优化问题
>
> $$
> \min_{z\in{\mathbb{R}}^n} \|z\|_1 \qquad \text{s.t.}\quad Az = y. \tag{6.10}
> $$
> 2. **零空间性质**（NSP）：称 $A$ 满足 $s$ 阶**零空间性质**，若对一切非零 $h\in\ker(A)\setminus\{0\}$ 及任意满足 $|S|\le s$ 的指标集 $S$，均成立
>
> $$
> \|h_S\|_1 < \|h_{S^c}\|_1. \tag{6.11}
> $$
> 3. **限制等距性质**（RIP）：记 $\delta_k$ 为使下式对一切 $v\in\Sigma_k$ 成立的最小非负常数。若 $\delta_k<1$，称 $A$ 满足 $k$ 阶**限制等距性质**。
>
> $$
> (1-\delta_k)\|v\|_2^2 \le \|Av\|_2^2 \le (1+\delta_k)\|v\|_2^2. \tag{6.12}
> $$

NSP 是刻画基追踪能否*一致*精确恢复全部 $s$-稀疏信号的精确代数充要条件。

> [!IMPORTANT] 定理 6.17（零空间性质充要定理）
> 基追踪 (6.10) 对每一个 $s$-稀疏向量 $x\in\Sigma_s$ 均以 $x$ 为唯一全局最优解，当且仅当矩阵 $A$ 满足 $s$ 阶零空间性质 (6.11)。

**证明.** （充分性）设 $A$ 满足 $s$ 阶 NSP。任取 $x\in\Sigma_s$（记 $S\coloneqq\operatorname{supp}(x)$，故 $|S|\le s$）及任意与 $x$ 不同的可行解 $z\neq x$（满足 $Az=Ax$）。令 $h \coloneqq z - x \in \ker(A)\setminus\{0\}$。由于 $x_{S^c}=0$，按支集拆分并应用反三角不等式得

$$
\begin{aligned}
\|z\|_1 = \|x + h\|_1
  &= \|x_S + h_S\|_1 + \|h_{S^c}\|_1 \\
  &\ge \|x_S\|_1 - \|h_S\|_1 + \|h_{S^c}\|_1
   = \|x\|_1 + \bigl(\|h_{S^c}\|_1 - \|h_S\|_1\bigr) > \|x\|_1,
\end{aligned}
$$

其中最后一步严格大于由 NSP (6.11) 给出，故 $x$ 是唯一最优解。

（必要性）设每个 $s$-稀疏向量均被 (6.10) 唯一恢复。任取非零 $h\in\ker(A)\setminus\{0\}$ 及任意 $|S|\le s$。令 $x \coloneqq h_S\in\Sigma_s$，并取候选向量 $z \coloneqq -h_{S^c}$。因 $x - z = h_S + h_{S^c} = h\in\ker(A)$，有 $Az = Ax$；又 $h\neq 0$ 迫使 $z\neq x$（若 $z=x$ 则 $h_S=-h_{S^c}$ 在不相交支集上只能全零）。由 $x$ 的唯一最优性必有 $\|h_S\|_1 = \|x\|_1 < \|z\|_1 = \|h_{S^c}\|_1$，即 NSP 成立。 $\blacksquare$

若只需针对某一个给定信号 $x$（支集为 $S$ 且子矩阵 $A_S$ 列满秩）检验唯一最优性，无需验证全局 NSP，只需构造一个**对偶唯一性证书** $w\in{\mathbb{R}}^m$ 满足 $A_S^T w = \operatorname{sgn}(x_S)$ 且 $\|A_{S^c}^T w\|_\infty < 1$（见习题 6.4）。然而验证确定性矩阵的 NSP 通常不可行；RIP 提供了可被高维随机矩阵概率验证的强几何充分条件。先证明支集不相交的向量在 RIP 算子下保持近似正交。

> [!IMPORTANT] 引理 6.18（RIP 极化近正交引理）
> 设 $A$ 满足 $s+t$ 阶 RIP 且常数为 $\delta_{s+t}$。对任意支集不相交的向量 $u\in\Sigma_s$ 与 $v\in\Sigma_t$（$\operatorname{supp}(u)\cap\operatorname{supp}(v)=\emptyset$），必有
>
> $$
> |\langle Au, Av\rangle| \le \delta_{s+t}\,\|u\|_2\|v\|_2.
> $$

**证明.** 若 $u=0$ 或 $v=0$ 结论显然。否则归一化令 $\tilde{u}\coloneqq u/\|u\|_2$、$\tilde{v}\coloneqq v/\|v\|_2$。因支集不相交，$\tilde{u}\pm\tilde{v}\in\Sigma_{s+t}$ 且 $\|\tilde{u}\pm\tilde{v}\|_2^2 = \|\tilde{u}\|_2^2 + \|\tilde{v}\|_2^2 = 2$。应用极化恒等式与式 (6.12) 得

$$
|\langle A\tilde{u}, A\tilde{v}\rangle|
  = \frac{1}{4}\bigl|\|A(\tilde{u}+\tilde{v})\|_2^2 - \|A(\tilde{u}-\tilde{v})\|_2^2\bigr|
  \le \frac{1}{4}\bigl[2(1+\delta_{s+t}) - 2(1-\delta_{s+t})\bigr]
  = \delta_{s+t},
$$

两端乘以 $\|u\|_2\|v\|_2$ 即证。 $\blacksquare$

> [!IMPORTANT] 定理 6.19（RIP 保证基追踪精确恢复定理）
> 若测量矩阵 $A\in{\mathbb{R}}^{m\times n}$ 满足 $2s$ 阶限制等距性质且常数满足
>
> $$
> \delta_{2s} < \sqrt{2} - 1 \approx 0.4142, \tag{6.13}
> $$
>
> 则 $A$ 满足 $s$ 阶零空间性质，从而基追踪 (6.10) 对所有 $s$-稀疏向量 $x\in\Sigma_s$ 均实现唯一精确恢复。

**证明.** 任取非零 $h\in\ker(A)\setminus\{0\}$ 及任意满足 $|S|=s$ 的指标集（$|S|<s$ 情形由增大至 $s$ 自动包含）。将补集 $S^c$ 中的指标按 $|h_i|$ 降序排列，依次划分为每块大小为 $s$ 的不交块 $S_1, S_2, \dots$（末块大小不超过 $s$），并记 $T \coloneqq S\cup S_1$（$|T|\le 2s$）。

**第一步（尾部块 $\ell_2$ 由 $\ell_1$ 控制）**：对每个 $j\ge 1$，因 $S_{j+1}$ 中每一项的绝对值都不超过前一块 $S_j$ 的最小绝对值，故不超过 $S_j$ 的平均绝对值 $\frac{1}{s}\|h_{S_j}\|_1$。于是

$$
\|h_{S_{j+1}}\|_2
  \le \sqrt{s}\,\|h_{S_{j+1}}\|_\infty
  \le \sqrt{s}\cdot\frac{\|h_{S_j}\|_1}{s}
  = \frac{1}{\sqrt{s}}\|h_{S_j}\|_1.
$$

对 $j\ge 1$ 求和得核心尾部界：

$$
\sum_{j\ge 2}\|h_{S_j}\|_2
  \le \frac{1}{\sqrt{s}}\sum_{j\ge 1}\|h_{S_j}\|_1
  = \frac{1}{\sqrt{s}}\|h_{S^c}\|_1. \tag{6.14}
$$

**第二步（利用 $Ah=0$ 与 RIP 估计 $\|h_T\|_2$）**：因 $h_T\in\Sigma_{2s}$ 且 $Ah_T = -\sum_{j\ge 2}Ah_{S_j}$，由 $2s$ 阶 RIP 下界及 $T=S\cup S_1$（不交）分解并应用引理 6.18（注意 $S$ 与 $S_j$、$S_1$ 与 $S_j$ 支集均不相交且大小和不超过 $2s$）：

$$
\begin{aligned}
(1-\delta_{2s})\|h_T\|_2^2
  &\le \|Ah_T\|_2^2
   = -\sum_{j\ge 2}\bigl(\langle Ah_S, Ah_{S_j}\rangle + \langle Ah_{S_1}, Ah_{S_j}\rangle\bigr) \\
  &\le \delta_{2s}\bigl(\|h_S\|_2 + \|h_{S_1}\|_2\bigr)\sum_{j\ge 2}\|h_{S_j}\|_2 \\
  &\le \sqrt{2}\,\delta_{2s}\,\|h_T\|_2 \sum_{j\ge 2}\|h_{S_j}\|_2,
\end{aligned}
$$

其中最后一步用到均值不等式 $\|h_S\|_2+\|h_{S_1}\|_2 \le \sqrt{2}\sqrt{\|h_S\|_2^2+\|h_{S_1}\|_2^2}=\sqrt{2}\,\|h_T\|_2$。若 $\|h_T\|_2=0$ 则 $\|h_S\|_1=0 < \|h_{S^c}\|_1$ 直接成立；否则消去 $\|h_T\|_2>0$ 并代入 (6.14) 得

$$
\|h_S\|_1
  \le \sqrt{s}\,\|h_S\|_2
  \le \sqrt{s}\,\|h_T\|_2
  \le \frac{\sqrt{2}\,\delta_{2s}}{1 - \delta_{2s}}\,\|h_{S^c}\|_1.
$$

当 $\delta_{2s} < \sqrt{2}-1$ 时，严格有 $\frac{\sqrt{2}\,\delta_{2s}}{1-\delta_{2s}} < 1$，故 $\|h_S\|_1 < \|h_{S^c}\|_1$。由定理 6.17，基追踪唯一精确恢复所有 $s$-稀疏向量。 $\blacksquare$

由高维概率集中不等式（详见卷七第 4 章），元素独立同分布的亚高斯随机矩阵 $A\in{\mathbb{R}}^{m\times n}$（元素均值为零、方差为 $1/m$，标准化后的亚高斯范数一致有界）只要测量数满足 $m \ge C\,s\log(en/s)$，即以高概率满足 $\delta_{2s}<\sqrt{2}-1$；对高斯测量，在 $(m/n,\, s/m)$ 平面上，基追踪成功概率随维数增大呈现出从 $1$ 陡降至 $0$ 的锐利 **Donoho–Tanner 相变**曲线。相反，字典列之间高度相干时，RIP 充分条件可能失效，某些信号的 $\ell_1$ 恢复也可能失败。

#### 例 6.20（反例：相干字典上的 $\ell_1$ 基追踪失效）

构造 $3\times 4$ 单位列范数相干字典

$$
A = \begin{pmatrix}
    1 & 4/5 & 4/5 & 0 \\
    0 & 3/5 & -3/5 & 0 \\
    0 & 0 & 0 & 1
  \end{pmatrix}.
$$

四列均为单位向量且任意两列线性无关，但列 $a_1$ 与 $a_2,a_3$ 的互相关性高达 $\mu = \max_{i\neq j}|\langle a_i,a_j\rangle| = 0.8$。考虑 $2$-稀疏信号 $x^*=(0,1,1,0)^T$（$\|x^*\|_1=2$），其测量值为 $y=Ax^*=(1.6,0,0)^T$。然而向量 $z=(1.6,0,0,0)^T$ 满足 $Az=y$，且 $\|z\|_1 = 1.6 < 2 = \|x^*\|_1$。零空间向量 $h = z - x^* = (1.6,-1,-1,0)^T\in\ker(A)$ 在支集 $S=\{2,3\}$ 上满足 $\|h_S\|_1 = 2 > 1.6 = \|h_{S^c}\|_1$，直接违背 $2$ 阶 NSP，导致基追踪错误输出伪解 $z$ 而无法恢复真实信号。

> [!WARNING] 采样混叠、噪声放宽与基不匹配陷阱
> 压缩感知与频谱分析的实际部署常触碰三类隐患：
>
> 1. **等距混叠与脆弱扰动**：等距欠采样下频率 $f_1=2$ 与 $f_2=10$（采样率 $8$）对应的列完全重合，无论信号多稀疏都不可分辨；若仅施加极小非均匀抖动 $\delta=10^{-5}$，虽然精确重合消失，但最小奇异值仍小至 $O(\delta)$，微弱观测噪声会被放大上千倍。
> 2. **含噪测量禁强行套用等式约束**：当观测为 $y=Ax+\eta$（$\|\eta\|_2\le\varepsilon$）时，强行求解精确等式约束 $Az=y$ 会将噪声过拟合为稠密伪支集；应改解基追踪去噪（BPDN）$\min \|z\|_1 \text{ s.t. } \|Az-y\|_2\le\varepsilon$ 或 LASSO $\min \frac{1}{2}\|Az-y\|_2^2 + \lambda\|z\|_1$。
> 3. **字典不相干要求**：检验 RIP 的对象是复合算子 $A=M\Psi$ 而非单独的测量矩阵 $M$；若测量基与稀疏基高度相干（例如对时域稀疏脉冲直接做局部时域采样），即便采样能量充足也会把未测坐标整个落入 $\ker(A)$。

## 6.4 数值实验：Daubechies-4 去噪、核岭回归与 ADMM 相变

本节以纯 NumPy 构建三合一自包含实验（固定随机种子 `42`），逐一实证本章三类核心方法：

1. **手写 Daubechies-4 正交 FWT 与软阈值去噪**：严格实现式 (6.2)–(6.3) 的 $4$ 层正逆变换，检验机器精度完全重构、Parseval 能量守恒，并对含噪分段光滑信号施加通用软阈值去噪；
2. **核岭回归验证表示定理**：在三次多项式核 $k(x,y)=(1+x^T y)^3$ 上，对照原始 $10$ 维显式特征空间岭回归与对偶 $n\times n$ Gram 矩阵方程 (6.8)，检验预测值精确吻合至机器精度；
3. **手写 ADMM 求解 $\ell_1$ 基追踪并扫描 Donoho–Tanner 相变**：用预分解 Cholesky 投影与软阈值迭代实现基追踪求解器（算法细节详见第 12 章），在 $n=64$ 的高斯随机矩阵上扫描测量数 $m\in\{16,24,32,44\}$ 与稀疏度 $s\in\{2,6,10,14,18\}$ 的精确恢复概率矩阵。

### 手写 D4 小波去噪、核岭回归表示定理验证与 ADMM 基追踪相变扫描

```python
import numpy as np

rng = np.random.default_rng(42)

# 1. 手写 Daubechies-4 正交小波 FWT 与软阈值去噪
s3 = np.sqrt(3.0)
h4 = np.array([1 + s3, 3 + s3, 3 - s3, 1 - s3]) / (
    4.0 * np.sqrt(2.0)
)
g4 = np.array([h4[3], -h4[2], h4[1], -h4[0]])

def d4_fwd(a):
    n = len(a)
    ap = np.concatenate([a, a[:2]])
    c = (h4[0] * ap[0:n:2] + h4[1] * ap[1:n + 1:2]
         + h4[2] * ap[2:n + 2:2] + h4[3] * ap[3:n + 3:2])
    d = (g4[0] * ap[0:n:2] + g4[1] * ap[1:n + 1:2]
         + g4[2] * ap[2:n + 2:2] + g4[3] * ap[3:n + 3:2])
    return c, d

def d4_inv(c, d):
    cm = np.concatenate([c[-1:], c])
    dm = np.concatenate([d[-1:], d])
    out = np.empty(2 * len(c))
    out[0::2] = (h4[2] * cm[:-1] + g4[2] * dm[:-1]
                 + h4[0] * cm[1:] + g4[0] * dm[1:])
    out[1::2] = (h4[3] * cm[:-1] + g4[3] * dm[:-1]
                 + h4[1] * cm[1:] + g4[1] * dm[1:])
    return out

def fwt_d4(x, levels=4):
    a, dets = x.copy(), []
    for _ in range(levels):
        a, d = d4_fwd(a)
        dets.append(d)
    return a, dets

def ifwt_d4(a, dets):
    x = a.copy()
    for d in reversed(dets):
        x = d4_inv(x, d)
    return x

N = 512
t = np.linspace(0.0, 1.0, N, endpoint=False)
clean = (np.sin(2.0 * np.pi * t)
         + 1.5 * (t >= 0.4) - 0.8 * (t >= 0.75))
a0, det0 = fwt_d4(clean, levels=4)
rec_err = np.max(np.abs(ifwt_d4(a0, det0) - clean))
e_in = np.sum(clean ** 2)
e_wt = np.sum(a0 ** 2) + sum(np.sum(d ** 2) for d in det0)
assert rec_err < 1e-14 and abs(e_in - e_wt) < 1e-11

sig = 0.20
noisy = clean + rng.normal(0.0, sig, size=N)
an, detn = fwt_d4(noisy, levels=4)
tau = sig * np.sqrt(2.0 * np.log(N))
det_th = [
    np.sign(d) * np.maximum(np.abs(d) - tau, 0.0)
    for d in detn
]
den = ifwt_d4(an, det_th)
r_in = np.sqrt(np.mean((noisy - clean) ** 2))
r_out = np.sqrt(np.mean((den - clean) ** 2))
print(f"D4 rec={rec_err:.2e} Parseval={abs(e_in - e_wt):.2e}")
print(f"D4 denoise RMSE: {r_in:.3f} -> {r_out:.3f}")
assert r_out < 0.6 * r_in

# 2. 核岭回归验证表示定理 (原始特征 vs 对偶 Gram 矩阵)
X = rng.normal(size=(40, 2))
Xt = rng.normal(size=(15, 2))
y = (np.sin(X[:, 0]) + 0.5 * X[:, 1]**2
     + 0.1 * rng.normal(size=40))

def poly3_feat(Z):
    x1, x2 = Z[:, 0], Z[:, 1]
    s3_, s6_ = np.sqrt(3.0), np.sqrt(6.0)
    return np.column_stack([
        np.ones(len(Z)), s3_ * x1, s3_ * x2,
        s3_ * x1**2, s6_ * x1 * x2, s3_ * x2**2,
        x1**3, s3_ * x1**2 * x2, s3_ * x1 * x2**2, x2**3,
    ])

lam = 0.5
Phi, Phit = poly3_feat(X), poly3_feat(Xt)
w_p = np.linalg.solve(
    Phi.T @ Phi + lam * np.eye(10), Phi.T @ y
)
K = (1.0 + X @ X.T) ** 3
Kt = (1.0 + Xt @ X.T) ** 3
alp = np.linalg.solve(K + lam * np.eye(len(X)), y)
gap = np.max(np.abs(Phit @ w_p - Kt @ alp))
print(f"KRR primal-vs-dual gap={gap:.2e}")
assert gap < 1e-13

# 3. ADMM 实现 $\ell_1$ 基追踪并扫描 Donoho-Tanner 相变
def bp_admm(A, y_obs, rho=2.0, iters=500):
    L = np.linalg.cholesky(A @ A.T)
    def solve_aat(rhs):
        return np.linalg.solve(L.T, np.linalg.solve(L, rhs))
    x0 = A.T @ solve_aat(y_obs)
    z = np.zeros(A.shape[1])
    u = np.zeros_like(z)
    for _ in range(iters):
        v = z - u
        x = v - A.T @ solve_aat(A @ v) + x0
        w = x + u
        z = (np.sign(w)
             * np.maximum(np.abs(w) - 1.0 / rho, 0.0))
        u = u + x - z
    return z

n_cs = 64
print("ADMM BP phase transition (n=64, 15 trials):")
print("  m\\s   2     6    10    14    18")
grid = {}
for m_cs in (16, 24, 32, 44):
    rates = []
    for s_cs in (2, 6, 10, 14, 18):
        ok = 0
        for _ in range(15):
            A = rng.normal(size=(m_cs, n_cs)) / np.sqrt(m_cs)
            xt = np.zeros(n_cs)
            idx = rng.choice(n_cs, size=s_cs, replace=False)
            xt[idx] = rng.normal(size=s_cs)
            xh = bp_admm(A, A @ xt)
            rel = (np.linalg.norm(xh - xt)
                   / np.linalg.norm(xt))
            if rel < 1e-3:
                ok += 1
        rates.append(ok / 15.0)
    grid[m_cs] = rates
    row = " ".join(f"{r:5.2f}" for r in rates)
    print(f"  {m_cs:2d}: {row}")
assert grid[44][0] == 1.0 and grid[16][-1] == 0.0
```

**实际运行输出与解读**：

```text
D4 rec=3.33e-15 Parseval=3.98e-13
D4 denoise RMSE: 0.194 -> 0.098
KRR primal-vs-dual gap=5.77e-14
ADMM BP phase transition (n=64, 15 trials):
  m\s   2     6    10    14    18
  16:  1.00  0.20  0.00  0.00  0.00
  24:  1.00  1.00  0.27  0.00  0.00
  32:  1.00  1.00  0.93  0.40  0.00
  44:  1.00  1.00  1.00  1.00  0.93
```

三项实验结果定量验证了上述理论：(1) 手写 $4$ 层 Daubechies-4 小波变换的重构误差仅为 $3.33\times 10^{-15}$，能量守恒偏差为 $3.98\times 10^{-13}$；仅凭软阈值截断，含噪分段跳变信号的均方根误差即从 $0.194$ 压低近半至 $0.098$；(2) 三次多项式核的原始特征解与对偶 Gram 矩阵解在测试点上的最大偏差为 $5.77\times 10^{-14}$，在双精度下精确验证定理 6.10；(3) ADMM 基追踪扫描出清晰的对角相变边界——例如当测量数仅占维数一半（$m=32, n=64$）时，以相对误差小于 $10^{-3}$ 为成功标准，$s=2,6$ 的各 $15$ 次试验均成功，$s=10$ 成功率达 $93\%$，而在 $s=14$ 时降至 $40\%$ 并于 $s=18$ 归零，清晰再现了 Donoho–Tanner 相变。

> [!NOTE] 多维视角与跨卷贯通：正交分解、Riesz 再生与高维随机几何
> 本章将谐波分析、泛函学习与稀疏几何统一于现代数据表示框架之中：
>
> 1. **分析与代数接口**：多分辨分析是卷三第 12 章 Hilbert 空间正交直和分解在二进伸缩群作用下的实现；而 Cooley–Tukey FFT 则与卷九第 16 章有限域上的数论变换（NTT）共享完全相同的奇偶分治蝶形结构。
> 2. **与第 5 章及第 12 章接口**：第 5 章的自然三次样条本质上是 极小化 $H^2$ 半范数 $\|f''\|_{L^2}$ 的插值。把端点值平方和加到该半范数平方上，就得到等价 Hilbert 范数的平方，且不改变插值问题的最优解；而本节手写的 ADMM 投影-软阈值分裂算法将在第 11–12 章升格为一般非光滑复合凸优化与近端算子理论。
> 3. **高维概率与深度学习接口**：卷七第 4 章将证明亚高斯随机矩阵以高概率满足定理 6.19 的 RIP 条件；而定理 6.13 的 Barron 空间与核方法则有助于理解第 17 章的神经网络特征学习与神经切线核（NTK）。

## 本章习题

1. **6.1** **[基础]**  对四点信号 $x=(2,2,5,5)^T$ 手工执行两层标准正交 Haar 变换，并验证总 $\ell_2$ 能量守恒；再用式 (6.3) 显式检验 Daubechies-4 高通滤波器满足零阶与一阶离散消失矩 $\sum_{k=0}^3 g_k=0$ 及 $\sum_{k=0}^3 k g_k=0$。
2. **6.2** **[基础]**  证明基追踪问题 (6.10) 等价于标准线性规划 $\min_{u,v\ge 0}\mathbf{1}^T(u+v)$ 满足 $A(u-v)=y$，并证明任意最优解必满足互补条件 $u_i v_i = 0$（$i=1,\dots,n$）。
3. **6.3** **[进阶]**  证明若 $A\in{\mathbb{R}}^{m\times n}$ 满足 $2s$ 阶 RIP 且 $\delta_{2s}<1$，则任意两个不同的 $s$-稀疏向量必产生不同测量值（即 $\ell_0$ 唯一性）；再以三列矩阵 $a_1=(\frac{1}{5},\frac{1}{5})^T,\ a_2=(\frac{1}{2},0)^T,\ a_3=(0,\frac{1}{2})^T$ 构造反例，证明即便满足 $\delta_2<1$，基追踪仍可能无法恢复 $1$-稀疏向量 $e_1$。
4. **6.4** **[进阶]**  证明**对偶唯一性证书**判据：设 $x\in{\mathbb{R}}^n$ 的支集为 $S$ 且子矩阵 $A_S$ 列满秩。若存在对偶向量 $w\in{\mathbb{R}}^m$ 满足 $A_S^T w = \operatorname{sgn}(x_S)$ 且 $\|A_{S^c}^T w\|_\infty < 1$，则 $x$ 是基追踪 (6.10) 的唯一全局最优解；并用该判据直接验证 $A=\begin{pmatrix}1 & 0 & 1/3 \\ 0 & 1 & 1/3\end{pmatrix}$ 下 $x=(2,-1,0)^T$ 的唯一恢复性。
5. **6.5** **[挑战]**  (1) 设 $A\in{\mathbb{R}}^{m\times n}$ 满足 $\ker(A)=\operatorname{span}\{\mathbf{1}_n\}$，用定理 6.17 求出基追踪能一致精确恢复的最大稀疏度 $s_{\max}$；(2) 设 $A\in{\mathbb{R}}^{m\times n}$ 各列为单位向量且互相关性 $\mu(A)\coloneqq\max_{i\neq j}|\langle a_i,a_j\rangle|$，利用 Gershgorin 圆盘定理证明 $\delta_k \le (k-1)\mu(A)$，并结合定理 6.19 给出基于互相关性的 $\ell_1$ 精确恢复充分条件。
6. **6.6** **[编程]**  编写自包含 Python 程序（固定随机种子）：(1) 在 $d=20$ 维空间中，对具有单位 Barron 范数的目标函数 $f(x)=\exp(-\|x\|_2^2/(2d))=\mathbb{E}_{w\sim\mathcal{N}(0,I_d/d)}[\cos(w^T x)]$，用 $m=16,64,256,1024$ 个随机 Fourier 特征构造经验逼近，测量 $L^2$ 均方根误差并拟合对数斜率以验证维数无关的 $O(m^{-1/2})$ 收敛率；(2) 对双频率非均匀采样模型 $y_j = a e^{4\pi i t_j}+b e^{20\pi i t_j}$（$t_j = \frac{j}{8}+(-1)^j\delta,\ j=0,\dots,7$），对比 $\delta=10^{-5}$ 与 $\delta=\frac{1}{32}$ 时的最小奇异值与最坏方向噪声放大误差。
