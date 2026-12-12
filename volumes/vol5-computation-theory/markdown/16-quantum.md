# 第 16 章 量子计算、量子信息论与量子纠错

> [!TIP] 复振幅干涉、非局域纠缠与稳定子纠错
> 经典随机计算以非负概率描述系统演化，不同路径的权重只能相加而无法抵消。量子计算将概率替换为复振幅，引入酉演化、张量积纠缠与投影测量，从而改写计算复杂度与信息传输的根本法则：
>
> 1. **纠缠与量子信息界**：两个量子比特形成的 Bell 纠缠态整体为纯态，任一单方约化态却是最大混合态。利用这种非局域关联，CHSH 博弈胜率超过经典上界 $3/4$ 并达到 Tsirelson 界 $\cos^2(\pi/8)\approx 0.8536$；但 Holevo 界同时给出了信息上界——尽管 $n$ 个量子比特的状态空间为 $2^n$ 维复空间，单次测量可提取的经典信息仍不超过 $n$ 比特。
> 2. **指数加速与平方根最优界**：借助量子 Fourier 变换（QFT）与相位估计，Shor 算法把整数分解归约为模乘周期查找，在多项式门规模内超越经典亚指数算法；对无结构黑盒搜索，Grover 旋转将查询次数从 $\Theta(N)$ 压至 $\Theta(\sqrt{N})$，而 BBBV 混合论证下界证明平方根加速已是量子查询的理论极限。
> 3. **从不可克隆到稳定子纠错**：不可克隆定理禁止像经典重复码那样复制未知量子态，而连续噪声与相位翻转也超出经典编码的处理范围。Knill–Laflamme 充要条件与 Pauli 稳定子形式化将连续噪声离散为可诊断的错误症状，在不窥探逻辑态的前提下实现容错修复（Steane $[[7,1,3]]$ 码与拓扑表面码）。

## 16.1 量子态、量子信道、纠缠与 Holevo 界

量子力学在有限维复 Hilbert 空间上公理化地统一了态演化、复合系统、开放噪声信道与测量统计。

> [!NOTE] 定义 16.1（量子比特、密度矩阵、约化态与 Kraus 信道）
> 1. **纯态与量子比特**：单个量子比特的**纯态**是 ${\mathbb{C}}^2$ 中的单位向量 $\ket{\psi}=\alpha\ket{0}+\beta\ket{1}$（$|\alpha|^2+|\beta|^2=1$，相差全局相位 $e^{i\phi}$ 的向量等价）；$n$ 量子比特复合系统由张量积空间 $\mathcal{H}=({\mathbb{C}}^2)^{\otimes n}\cong{\mathbb{C}}^{2^n}$ 承载，封闭演化由酉算子 $U$（$U^\dagger U=I$）给出。（注：本章采用物理 Dirac bra-ket 约定，复内积 $\braket{\phi}{\psi}$ 对第一变元共轭线性、对第二变元线性，与卷二·第 12 章 Hilbert 空间约定一致，而与第 5 章第二变元共轭线性约定互换槽位。）
> 2. **密度矩阵与混态**：一般量子态（**混态**）由 $\mathcal{H}$ 上半正定、迹为 $1$ 的 Hermitian 算子 $\rho$（$\rho\succeq 0,\ \operatorname{Tr}(\rho)=1$）描述。若系综以概率 $p_k$ 处于纯态 $\ket{\psi_k}$，则 $\rho=\sum_k p_k\ket{\psi_k}\bra{\psi_k}$。$\rho$ 为纯态当且仅当 $\operatorname{Tr}(\rho^2)=1$（等价于 $\mathrm{rank}(\rho)=1$）。
> 3. **测量与偏迹**：广义测量（POVM）由满足 $\sum_k M_k^\dagger M_k=I$ 的算子族 $\{M_k\}$ 定义，结果 $k$ 的概率为 $p_k=\operatorname{Tr}(M_k\rho M_k^\dagger)$（投影测量满足 $P_k^2=P_k=P_k^\dagger$，$p_k=\operatorname{Tr}(\rho P_k)$）。对二分系统 $\mathcal{H}_A\otimes\mathcal{H}_B$ 上的联合态 $\rho_{AB}$，子系统 $A$ 的**约化态**定义为**偏迹** $\rho_A\coloneqq\operatorname{Tr}_B(\rho_{AB})$，其唯一确定一切局域可观测量期望 $\operatorname{Tr}((O_A\otimes I_B)\rho_{AB})=\operatorname{Tr}(O_A\rho_A)$。
> 4. **量子信道**（CPTP 映射）：开放量子系统的物理演化由完全正定保迹映射 $\mathcal{E}$ 描述，等价于存在**Kraus 表示**
>
> $$
> \mathcal{E}(\rho) = \sum_{j=1}^{r} K_j \rho K_j^\dagger,
>     \qquad
>     \sum_{j=1}^{r} K_j^\dagger K_j = I.
> $$
>
>   （等价地，由 Stinespring 扩张定理，任何信道皆可实现为附加环境初态 $\ket{0}_E$ 经联合酉演化后对环境求偏迹：$\mathcal{E}(\rho)=\operatorname{Tr}_E\bigl[U(\rho\otimes\ket{0}\bra{0}_E)U^\dagger\bigr]$。）

二分纯态 $\ket{\psi}_{AB}\in\mathcal{H}_A\otimes\mathcal{H}_B$ 若不能写成直积 $\ket{u}_A\otimes\ket{v}_B$，称为**纠缠态**。以最大纠缠 Bell 态 $\ket{\Phi^+}\coloneqq\frac{1}{\sqrt{2}}(\ket{00}+\ket{11})$ 为例，联合态纯度 $\operatorname{Tr}(\rho_{AB}^2)=1$，而单方约化态 $\rho_A=\operatorname{Tr}_B(\ket{\Phi^+}\bra{\Phi^+})=\tfrac12 I_2$ 却是最大混态。纠缠带来的非局域关联可在 CHSH 博弈中得到精确量化。

> [!IMPORTANT] 定理 16.2（CHSH 博弈与 Tsirelson $2\sqrt{2}$ 上界）
> 两名无法通信的玩家（Alice 与 Bob）分别独立接收均匀随机比特 $x,y\in\{0,1\}$，各自输出 $a,b\in\{0,1\}$，当且仅当 $a\oplus b = xy$ 时获胜。将输出 $0,1$ 记作 $\pm 1$ 变量，对应 CHSH 关联算子
>
> $$
> \mathcal{B} \coloneqq A_0\otimes B_0 + A_0\otimes B_1 + A_1\otimes B_0 - A_1\otimes B_1,
> $$
>
> 其中 $A_x, B_y$ 为任意特征值在 $\{\pm 1\}$ 的 Hermitian 可观测量（即 $A_x^2=I, B_y^2=I$），此时获胜概率等于 $\frac{1}{2}+\frac{1}{8}\bra{\psi}\mathcal{B}\ket{\psi}$。则：
>
> 1. **经典 Bell–CHSH 界**：任意经典确定性或共享随机策略均满足 $|\mathbb{E}[\mathcal{B}]|\le 2$，获胜概率至多 $\tfrac34=0.75$；
> 2. **量子 Tsirelson 界**：任意有限维共享量子态 $\ket{\psi}$ 与局域测量均满足
>
> $$
> \bigl|\bra{\psi}\mathcal{B}\ket{\psi}\bigr| \le 2\sqrt{2}, \tag{16.1}
> $$
>
>   对应最大量子获胜概率 $\frac{1}{2}+\frac{\sqrt{2}}{4}=\cos^2(\pi/8)\approx 0.8536$，且等号在共享 Bell 态 $\ket{\Phi^+}$ 与测量 $A_0=Z, A_1=X, B_0=\frac{Z+X}{\sqrt{2}}, B_1=\frac{Z-X}{\sqrt{2}}$ 处严格达到。

**证明.** (1) 对任意经典确定性答法 $a_0,a_1,b_0,b_1\in\{\pm 1\}$，将关联值改写为 $a_0(b_0+b_1)+a_1(b_0-b_1)$。因 $b_0,b_1\in\{\pm 1\}$，数对 $(b_0+b_1, b_0-b_1)$ 必有一项为 $\pm 2$ 而另一项为 $0$，故绝对值恒为 $2$；共享随机性只是确定性策略的凸组合，期望仍不超 $2$，胜率至多 $\tfrac12+\tfrac{2}{8}=\tfrac34$（全答 $0$ 即达 $\tfrac34$）。

(2) 直接计算 Hermitian 算子 $\mathcal{B}$ 的平方。利用 $A_x^2=I, B_y^2=I$ 以及局域算子可交换性 $(A_x\otimes I)(I\otimes B_y)=A_x\otimes B_y$，展开 $\mathcal{B}^2$：四项平方之和为 $4I$；同侧交叉项 $(A_0\otimes B_0)(A_0\otimes B_1)$ 与 $-(A_1\otimes B_0)(A_1\otimes B_1)$ 等成对精确抵消；仅余四个异侧交叉项合并为对易子张量积：

$$
\mathcal{B}^2 = 4I - [A_0, A_1]\otimes [B_0, B_1], \tag{16.2}
$$

其中 $[U,V]\coloneqq UV-VU$。因 $A_x, B_y$ 谱范数均为 $1$，由三角不等式与次乘性得 $\|[A_0,A_1]\|\le \|A_0 A_1\|+\|A_1 A_0\|\le 2$，同理 $\|[B_0,B_1]\|\le 2$。由此

$$
\|\mathcal{B}^2\| \le 4\|I\| + \|[A_0,A_1]\|\cdot\|[B_0,B_1]\| \le 4 + 2\times 2 = 8.
$$

由于 $\mathcal{B}$ 为 Hermitian 算子，其谱范数满足 $\|\mathcal{B}\|=\sqrt{\|\mathcal{B}^2\|}\le 2\sqrt{2}$，立得 (16.1)。

最后验证紧性：对 Pauli 矩阵 $Z=\mathrm{diag}(1,-1)$ 与 $X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$，因 $XZ=-ZX$，知 $B_0,B_1=\frac{Z\pm X}{\sqrt{2}}$ 均满足 $B_y^2=I$。在 $\ket{\Phi^+}$ 上易算 $(Z\otimes Z)\ket{\Phi^+}=\ket{\Phi^+}$、$(X\otimes X)\ket{\Phi^+}=\ket{\Phi^+}$，而 $(Z\otimes X)\ket{\Phi^+}$ 与 $(X\otimes Z)\ket{\Phi^+}$ 均与 $\ket{\Phi^+}$ 正交，于是 $\bra{\Phi^+}A_0\otimes B_0\ket{\Phi^+}=\bra{\Phi^+}A_0\otimes B_1\ket{\Phi^+}=\bra{\Phi^+}A_1\otimes B_0\ket{\Phi^+}=\frac{1}{\sqrt{2}}$，且 $\bra{\Phi^+}A_1\otimes B_1\ket{\Phi^+}=-\frac{1}{\sqrt{2}}$，总和恰为 $4/\sqrt{2}=2\sqrt{2}$。 $\blacksquare$

量化量子态不确定度与通信容量的核心工具是 von Neumann 熵。

> [!NOTE] 定义 16.3（von Neumann 熵与 Holevo $\chi$ 量）
> 密度矩阵 $\rho$（特征值为 $\lambda_k\ge 0$）的**von Neumann 熵**定义为
>
> $$
> S(\rho) \coloneqq -\operatorname{Tr}(\rho\log_2\rho) = -\sum_{k} \lambda_k\log_2\lambda_k \qquad (0\log_2 0 \coloneqq 0).
> $$
>
> 纯态熵恒为 $0$，$d$ 维最大混态 $I_d/d$ 达到极大熵 $\log_2 d$。对二分态 $\rho_{AB}$，量子互信息定义为 $I(A:B)_\rho \coloneqq S(\rho_A)+S(\rho_B)-S(\rho_{AB})$。对带先验分布 $\{p_x\}$ 的量子态系综 $\{p_x,\rho_x\}$，定义**Holevo 信息量**为
>
> $$
> \chi(\{p_x,\rho_x\}) \coloneqq S\!\Bigl(\sum_x p_x\rho_x\Bigr) - \sum_x p_x S(\rho_x).
> $$

> [!IMPORTANT] 定理 16.4（Holevo 界）
> 设发送方按分布 $p_x$ 制备态 $\rho_x$ 传输至接收方，接收方对收到的量子系统施加任意 POVM 测量 $\{M_y\}$ 获得经典输出随机变量 $Y$。则经典互信息 $I(X:Y)$ 必满足
>
> $$
> I(X:Y) \le \chi(\{p_x,\rho_x\}) \le \log_2 d, \tag{16.3}
> $$
>
> 其中 $d=\dim\mathcal{H}$ 为载体维度。特别地，$n$ 个量子比特（$d=2^n$）单次传递至多可提取 $n$ 比特经典信息。

**证明.** 构造经典-量子联合态 $\rho_{XQ}\coloneqq\sum_x p_x \ket{x}\bra{x}_X\otimes \rho_x$，其中 $\{\ket{x}_X\}$ 为经典寄存器正交基。因各分块正交，直接由特征值分解算得 $S(\rho_{XQ}) = H(X) + \sum_x p_x S(\rho_x)$，从而量子互信息恰等于 Holevo 量：

$$
I(X:Q)_{\rho} = S(\rho_X) + S(\rho_Q) - S(\rho_{XQ})
  = S\!\Bigl(\sum_x p_x\rho_x\Bigr) - \sum_x p_x S(\rho_x)
  = \chi(\{p_x,\rho_x\}).
$$

令接收方引入初态 $\ket{0}_M$ 并以联合酉算子 $U_{QM}$ 实现 POVM $\{M_y\}$ 的 Stinespring 扩张，再把寄存器 $M$ 退相干至经典结果基 $\{\ket{y}_M\}$，得三方态 $\sigma_{XQM}$。因为酉演化保持熵不变，而量子信息论中的*强次可加性*（$S(\sigma_{XQM})+S(\sigma_M)\le S(\sigma_{XM})+S(\sigma_{QM})$）等价于丢弃子系统 $Q$ 不增加互信息（量子数据处理不等式），故

$$
I(X:Y) = I(X:M)_\sigma \le I(X:QM)_\sigma = I(X:Q)_\rho = \chi(\{p_x,\rho_x\}).
$$

再由 $S(\rho_x)\ge 0$ 与 $S(\sum_x p_x\rho_x)\le \log_2 d$ 即得 (16.3)。 $\blacksquare$

#### 例 16.5（Werner 含噪纠缠态的 CHSH 退相干阈值）

将 Bell 态混入比例 $1-v$ 的白噪声，得双比特**Werner 态** $\rho_v \coloneqq v\ket{\Phi^+}\bra{\Phi^+} + (1-v)\frac{I_4}{4}$（$v\in[0,1]$）。由于 Pauli 算子张量积均无迹（$\operatorname{Tr}(A_x\otimes B_y)=0$），白噪声项对 CHSH 关联期望贡献为 $0$，于是 $\operatorname{Tr}(\rho_v\mathcal{B}) = 2\sqrt{2}\,v$，对应量子胜率为 $\frac{1}{2}+\frac{v}{2\sqrt{2}}$。超越经典界 $\tfrac34$ 的精确可见度阈值为 $v > \frac{1}{\sqrt{2}}\approx 0.7071$。

## 16.2 量子 Fourier 变换、Shor 分解、Grover 搜索与查询下界

量子算法之所以能取得指数或平方根级加速，根源于以多项式门深度操作 $2^m$ 维振幅向量并利用相位干涉将概率质量汇聚于隐含结构。

> [!NOTE] 定义 16.6（量子 Fourier 变换（QFT））
> 设 $Q=2^m$，记 $Q$ 次本原单位根 $\omega_Q \coloneqq e^{2\pi i/Q}$。$m$ 量子比特上的**量子 Fourier 变换**定义为酉算子
>
> $$
> \mathrm{QFT}_Q\ket{x} \coloneqq \frac{1}{\sqrt{Q}}\sum_{y=0}^{Q-1} \omega_Q^{xy}\ket{y},
>   \qquad x\in\{0,1,\dots,Q-1\}.
> $$

虽然 $\mathrm{QFT}_Q$ 是 $2^m\times 2^m$ 阶稠密酉阵，其作用在计算基态上的像却完全退化为无纠缠的单比特张量积，因而可用二次多项式门电路精确实现。

> [!IMPORTANT] 命题 16.7（QFT 乘积展开与 $O(m^2)$ 门线路分解）
> 将 $x\in\{0,\dots,2^m-1\}$ 写成二进制 $x=\sum_{j=1}^m x_j 2^{m-j}$，并记二进制小数 $0.x_j\cdots x_m \coloneqq \sum_{k=j}^m x_k 2^{j-k-1}$。则
>
> $$
> \mathrm{QFT}_{2^m}\ket{x_1\cdots x_m}
>   = \bigotimes_{\ell=1}^{m} \frac{\ket{0} + e^{2\pi i\, 0.x_{m-\ell+1}\cdots x_m}\ket{1}}{\sqrt{2}}. \tag{16.4}
> $$
>
> 由此，$\mathrm{QFT}_{2^m}$ 可由 $m$ 个 Hadamard 门、$\binom{m}{2}$ 个受控相移门 $R_k=\mathrm{diag}(1, e^{2\pi i/2^k})$（$2\le k\le m$）及 $\lfloor m/2\rfloor$ 个比特反转交换门（总门数 $O(m^2)$）精确实现。

**证明.** 将求和指标写为 $y=\sum_{\ell=1}^m y_\ell 2^{m-\ell}$（$y_\ell\in\{0,1\}$），代入指数：

$$
\frac{xy}{2^m} = \sum_{\ell=1}^{m} y_\ell \frac{x}{2^\ell}
  \equiv \sum_{\ell=1}^{m} y_\ell \bigl(0.x_{m-\ell+1}\cdots x_m\bigr) \pmod{1},
$$

因为 $x/2^\ell$ 的整数部分在 $e^{2\pi i(\cdot)}$ 中恒贡献因子 $1$。由此指数拆分为各比特因子的乘积：

$$
\mathrm{QFT}_{2^m}\ket{x}
  = \frac{1}{2^{m/2}}\sum_{y_1,\dots,y_m\in\{0,1\}}
    \prod_{\ell=1}^{m} e^{2\pi i\, y_\ell (0.x_{m-\ell+1}\cdots x_m)}\ket{y_\ell},
$$

交换求和与乘积即得 (16.4)。按线路从第 $1$ 比特依次到第 $m$ 比特执行：对第 $j$ 比特施加 Hadamard 门生成 $\frac{1}{\sqrt{2}}(\ket{0}+e^{2\pi i\,0.x_j}\ket{1})$，再以第 $j+1,\dots,m$ 比特为控制位依次施以 $R_2,\dots,R_{m-j+1}$ 将相位累积为 $0.x_j x_{j+1}\cdots x_m$；全部完成后反转 $m$ 个比特次序即精确得到 (16.4)，总门数为 $\frac{m(m+1)}{2}+\lfloor m/2\rfloor=O(m^2)$。 $\blacksquare$

将 QFT 的逆变换与受控幂运算结合，便得到量子算法的核心子程序——相位估计与 Shor 周期分解。

> [!IMPORTANT] 定理 16.8（量子相位估计（QPE）与 Shor 阶查找分解算法）
> 1. **相位估计精度与峰宽**：设酉算子 $U$ 满足 $U\ket{u}=e^{2\pi i\phi}\ket{u}$（$\phi\in[0,1)$）。引入 $m$ 量子比特**辅助寄存器**（$Q=2^m$）初始化为 $\ket{0}^{\otimes m}\ket{u}$，依次施加 $H^{\otimes m}$、受控算子 $\sum_{x=0}^{Q-1}\ket{x}\bra{x}\otimes U^x$（拆为 $m$ 次受控 $U^{2^j}$）与逆变换 $\mathrm{QFT}_Q^\dagger$，然后测量辅助寄存器得 $y\in\{0,\dots,Q-1\}$。若 $Q\phi\in{\mathbb{Z}}$，则以概率 $1$ 精确读出 $y=Q\phi$；一般情形下，距 $Q\phi$ 最近的整数 $y^*$（按模 $Q$ 计）被测得的概率至少为 $\frac{4}{\pi^2}\approx 0.4053$。
> 2. **Shor 整数分解**：给定 $L$-比特奇合数 $N$（含至少两个互异素因子），随机选取 $\gcd(a,N)=1$ 的底数 $a\in\{2,\dots,N-1\}$，令模乘酉算子 $U_a\ket{z}=\ket{az\bmod N}$。取 $Q=2^m > N^2$，在初态 $\ket{1}$ 上运行 QPE 并对测得有理数 $y/Q$ 作连分数展开，可在 $O(L^3)$ 门复杂度内以常数概率恢复 $a$ 模 $N$ 的乘法阶 $r$；当 $r$ 为偶数且 $a^{r/2}\not\equiv -1\pmod N$（随机 $a$ 满足此条件的概率 $\ge\tfrac12$）时，$\gcd(a^{r/2}\pm 1, N)$ 给出 $N$ 的非平凡因子。

**证明.** (1) 受控 $U^x$ 将初态映为 $\frac{1}{\sqrt{Q}}\sum_{x=0}^{Q-1} e^{2\pi i\phi x}\ket{x}\ket{u}$；再对辅助寄存器施加 $\mathrm{QFT}_Q^\dagger$，结果态中 $\ket{y}\ket{u}$ 的振幅精确为几何级数

$$
\alpha_y = \frac{1}{Q}\sum_{x=0}^{Q-1} e^{2\pi i x(\phi - y/Q)}.
$$

若 $Q\phi\in{\mathbb{Z}}$ 且 $y=Q\phi$，则每项皆为 $1$，故 $|\alpha_y|^2=1$。否则记偏差 $\delta\coloneqq Q\phi - y^*\in\bigl[-\tfrac12, \tfrac12\bigr]\setminus\{0\}$，几何求和得

$$
|\alpha_{y^*}|^2
  = \frac{1}{Q^2}\left|\frac{1 - e^{2\pi i\delta}}{1 - e^{2\pi i\delta/Q}}\right|^2
  = \frac{\sin^2(\pi\delta)}{Q^2\sin^2(\pi\delta/Q)}.
$$

对 $|\delta|\le\tfrac12$ 利用凹性下界 $|\sin(\pi\delta)|\ge 2|\delta|$ 以及上界 $|\sin(\pi\delta/Q)|\le \pi|\delta|/Q$，立得

$$
|\alpha_{y^*}|^2 \ge \frac{(2\delta)^2}{Q^2(\pi\delta/Q)^2} = \frac{4}{\pi^2}.
$$

(2) 设 $a$ 模 $N$ 的阶为 $r$，构造 $r$ 个正交本征态 $\ket{u_s}\coloneqq\frac{1}{\sqrt{r}}\sum_{k=0}^{r-1} e^{-2\pi i s k/r}\ket{a^k\bmod N}$（$s=0,\dots,r-1$），直接验证 $U_a\ket{u_s}=e^{2\pi i s/r}\ket{u_s}$ 且 $\ket{1}=\frac{1}{\sqrt{r}}\sum_{s=0}^{r-1}\ket{u_s}$。由于线性叠加在测量辅助寄存器时等价于以均匀概率 $1/r$ 选定某个 $s\in\{0,\dots,r-1\}$ 执行相位估计，由 (1) 知以至少 $\frac{4}{\pi^2}$ 的概率测得 $y$ 满足

$$
\left|\frac{y}{Q} - \frac{s}{r}\right| \le \frac{1}{2Q} < \frac{1}{2N^2} < \frac{1}{2r^2}.
$$

由经典数论 Legendre 连分数定理，满足 $\bigl|\frac{y}{Q}-\frac{s}{r}\bigr|<\frac{1}{2r^2}$ 的既约分数 $s/r$ 必出现在 $y/Q$ 的连分数渐近分数序列中。只要 $\gcd(s,r)=1$（发生概率 $\varphi(r)/r=\Omega(1/\log\log N)$），即可直接从渐近分数分母读出真阶 $r$ 并经经典快速模幂验证 $a^r\equiv 1\pmod N$。 $\blacksquare$

#### 例 16.9（Shor 算法分解 $N=15$ 的相位峰与连分数提取）

取 $N=15$ 与互素底数 $a=7$。模乘轨道为 $7^0\equiv 1,\ 7^1\equiv 7,\ 7^2\equiv 4,\ 7^3\equiv 13,\ 7^4\equiv 1\pmod{15}$，真阶 $r=4$。选 $m=4$ 位计数寄存器（$Q=16$，本例恰满足 $r\mid Q$），受控模乘在四个本征相位 $\phi_s = s/4$（$s=0,1,2,3$）上各赋予精确权重 $\tfrac14$。逆 $\mathrm{QFT}_{16}^\dagger$ 干涉后，概率质量全部集中到四个峰位 $y\in\{0,4,8,12\}$（每个峰概率精确为 $0.25$）。当测得 $y=4$ 或 $12$ 时，既约分数 $4/16=1/4$ 与 $12/16=3/4$ 直接给出分母 $r=4$；于是算得 $\gcd(7^2-1, 15)=\gcd(48,15)=3$ 与 $\gcd(7^2+1, 15)=\gcd(50,15)=5$，完成分解 $15=3\times 5$。若不幸测得 $y=8$（$8/16=1/2$）则仅得真因子 $r'=2$，验算 $7^2\equiv 4\not\equiv 1\pmod{15}$ 即察觉失败并重抽。

不同于 Shor 算法依赖群周期结构，Grover 算法针对完全无结构的布尔搜索实现了普适平方根加速。

> [!IMPORTANT] 定理 16.10（Grover 振幅放大旋转定理）
> 设 $f:\{0,\dots,N-1\}\to\{0,1\}$ 恰有 $M$ 个标记目标（$1\le M<N$），相位预言机定义为 $O_f\ket{x}\coloneqq(-1)^{f(x)}\ket{x}$。令均匀叠加态 $\ket{s}\coloneqq\frac{1}{\sqrt{N}}\sum_{x=0}^{N-1}\ket{x}$，**扩散算子** $D\coloneqq2\ket{s}\bra{s}-I$，记角度 $\theta\coloneqq\arcsin\sqrt{M/N}\in(0,\pi/2)$。从 $\ket{s}$ 出发重复施加 $k$ 次 Grover 迭代 $G\coloneqq D O_f$ 后，测量命中目标的概率精确为
>
> $$
> p_k = \sin^2\bigl((2k+1)\theta\bigr). \tag{16.5}
> $$
>
> 特别取 $k^*=\bigl\lfloor\frac{\pi}{4\theta}\bigr\rfloor = O(\sqrt{N/M})$，成功概率至少为 $1-M/N$。

**证明.** 记标记集 $W\coloneqq f^{-1}(1)$ 与非标记集 $W^\perp$ 上的归一化均匀态

$$
\ket{w} \coloneqq \frac{1}{\sqrt{M}}\sum_{x\in W}\ket{x},
  \qquad
  \ket{w^\perp} \coloneqq \frac{1}{\sqrt{N-M}}\sum_{x\notin W}\ket{x},
$$

二者正交张成二维实平面 $\mathcal{P}=\mathrm{span}\{\ket{w^\perp}, \ket{w}\}$。初态落于此平面内：$\ket{s}=\cos\theta\ket{w^\perp}+\sin\theta\ket{w}$。

- $O_f$ 保持 $\ket{w^\perp}$ 不变而翻转 $\ket{w}$ 的符号，故在 $\mathcal{P}$ 上是关于轴 $\ket{w^\perp}$ 的镜面反射；
- $D=2\ket{s}\bra{s}-I$ 保持 $\ket{s}$ 不变而翻转 $\mathcal{P}$ 中与 $\ket{s}$ 正交的方向，故在 $\mathcal{P}$ 上是关于轴 $\ket{s}$ 的镜面反射。

平面上相继关于夹角为 $\theta$ 的两条直线反射，等价于逆时针旋转 $2\theta$。因此 $G\bigl(\cos\alpha\ket{w^\perp}+\sin\alpha\ket{w}\bigr)=\cos(\alpha+2\theta)\ket{w^\perp}+\sin(\alpha+2\theta)\ket{w}$。由初角 $\alpha_0=\theta$ 归纳即得 $G^k\ket{s}=\cos((2k+1)\theta)\ket{w^\perp}+\sin((2k+1)\theta)\ket{w}$，测量落入 $W$ 的概率即为 (16.5)。令 $(2k+1)\theta$ 最接近 $\pi/2$ 时，相位偏离至多 $\theta$，故 $p_{k^*}\ge \cos^2\theta = 1 - M/N$。 $\blacksquare$

能否把无结构搜索进一步从 $\Theta(\sqrt{N})$ 加速至 $O(\operatorname{polylog} N)$？BBBV 混合论证下界给出了否定结论。

> [!IMPORTANT] 定理 16.11（BBBV 量子查询下界）
> 任意使用 $T$ 次量子相位预言机查询的算法，若能以至多 $\tfrac13$ 的错误率区分全零输入 $0^N$ 与每个单标记输入 $e_w$（$w\in\{1,\dots,N\}$），则必满足
>
> $$
> T \ge \frac{\sqrt{N}}{6} = \Omega(\sqrt{N}).
> $$

**证明.** 不失一般性，将算法写成固定酉门与相位查询的交替序列 $U_T O_x U_{T-1}\cdots U_1 O_x U_0\ket{0}$。记在全零预言机 $O_0=I$ 下第 $t$ 次查询之前的运行态为 $\ket{\psi_t}$（$0\le t\le T-1$），末态为 $\ket{\psi_T}$；在单标记预言机 $O_{e_w}$ 下的末态记为 $\ket{\psi_T^{(w)}}$。令 $\Pi_w$ 为索引寄存器处于 $\ket{w}$ 的投影算子，定义第 $t$ 步在全零轨迹上落于位置 $w$ 的**查询权** $p_{t,w}\coloneqq\|\Pi_w\ket{\psi_t}\|^2$，显然对每个 $t$ 有 $\sum_{w=1}^N p_{t,w}\le 1$。

对每个固定 $w\in[N]$ 构造 $T+1$ 个混合轨迹末态 $\ket{\phi_t^{(w)}}$（$0\le t\le T$）：前 $t$ 次查询使用 $O_0$，后 $T-t$ 次查询使用 $O_{e_w}$（故 $\ket{\phi_0^{(w)}}=\ket{\psi_T^{(w)}}$ 且 $\ket{\phi_T^{(w)}}=\ket{\psi_T}$）。相邻两混合态仅在第 $t$ 次查询处所用预言机不同，由酉变换保范数与 $(O_0-O_{e_w})=2\Pi_w$ 得

$$
\bigl\|\ket{\phi_t^{(w)}} - \ket{\phi_{t-1}^{(w)}}\bigr\|
  = \bigl\|(O_0 - O_{e_w})\ket{\psi_{t-1}}\bigr\|
  = 2\|\Pi_w\ket{\psi_{t-1}}\|
  = 2\sqrt{p_{t-1,w}}.
$$

沿 $t=1,\dots,T$ 应用三角不等式，得 $\|\ket{\psi_T}-\ket{\psi_T^{(w)}}\|\le 2\sum_{t=0}^{T-1}\sqrt{p_{t,w}}$。

另一方面，因算法在末态测量时对 $0^N$ 接受概率 $\le\tfrac13$ 而对 $e_w$ 接受概率 $\ge\tfrac23$，两末态测量分布的全变差距离至少 $\tfrac13$，而两纯态测量全变差距离不超过其迹距离 $\sqrt{1-|\braket{\psi_T}{\psi_T^{(w)}}|^2}\le \|\ket{\psi_T}-\ket{\psi_T^{(w)}}\|$，故对所有 $w\in[N]$ 均有 $\|\ket{\psi_T}-\ket{\psi_T^{(w)}}\|\ge \tfrac13$。对全部 $w=1,\dots,N$ 取算术平均并应用 Cauchy–Schwarz 不等式：

$$
\frac{1}{3}
  \le \frac{1}{N}\sum_{w=1}^{N} 2\sum_{t=0}^{T-1}\sqrt{p_{t,w}}
  = \frac{2}{N}\sum_{t=0}^{T-1}\sum_{w=1}^{N}\sqrt{p_{t,w}}
  \le \frac{2}{N}\sum_{t=0}^{T-1}\sqrt{N\sum_{w=1}^{N} p_{t,w}}
  \le \frac{2T}{\sqrt{N}}.
$$

解出 $T\ge \sqrt{N}/6$，证毕。 $\blacksquare$

由查询模型过渡到一致线路模型，便定义了量子复杂度理论的两大基石类。

> [!NOTE] 定义 16.12（量子复杂度类 $\mathsf{BQP}$ 与 $\mathsf{QMA}$）
> 1. **$\mathsf{BQP}$**（有界误差量子多项式时间）：语言 $L\in\mathsf{BQP}$ 当且仅当存在多项式时间可生成的统一量子线路族 $\{C_n\}$（由通用有限门集如 $\{H, T, \mathrm{CNOT}\}$ 构成，门数 $\operatorname{poly}(n)$），在初态 $\ket{x}\ket{0\cdots 0}$ 上运行后测量首比特，满足 $x\in L\Rightarrow \mathbb{P}[1]\ge\tfrac23$ 且 $x\notin L\Rightarrow \mathbb{P}[1]\le\tfrac13$。
> 2. **$\mathsf{QMA}$**（量子 Merlin–Arthur）：语言 $L\in\mathsf{QMA}$ 当且仅当存在一致多项式规模量子验证线路族 $\{V_n\}$，接收输入 $x$ 与 $m=\operatorname{poly}(n)$ 量子比特的*量子见证态* $\ket{\xi}\in({\mathbb{C}}^2)^{\otimes m}$，满足：若 $x\in L$，存在见证态 $\ket{\xi}$ 使 $V_n$ 接受概率 $\ge\tfrac23$；若 $x\notin L$，对*所有*量子态 $\ket{\xi}$ 接受概率皆 $\le\tfrac13$。

已知基本包含链为 $\mathsf{P}\subseteq\mathsf{BPP}\subseteq\mathsf{BQP}\subseteq\mathsf{P}^{\sharpP}\subseteq\mathsf{PSPACE}$（而 Kitaev 定理证明了计算局域哈密顿量基态能量的 $k$-局域哈密顿问题构成 $\mathsf{QMA}$-完全问题，是 Cook–Levin 定理的量子对应）。下面给出 $\mathsf{BQP}$ 经典上界的 Feynman 路径求和证明。

> [!IMPORTANT] 命题 16.13（Feynman 路径求和与 $\mathsf{BQP}\subseteq\mathsf{P}^{\sharpP}\subseteq\mathsf{PSPACE}$）
> 任意多项式规模量子线路的接受概率均可归约为多项式项有理路径振幅之和，从而 $\mathsf{BQP}\subseteq\mathsf{P}^{\sharpP}\subseteq\mathsf{PSPACE}$。

**证明.** 不失一般性选用实通用门集 $\{H, \mathrm{Toffoli}\}$（将复数振幅拆为实部与虚部仅增 $1$ 比特，所有基本门矩阵元乘以 $\sqrt{2}$ 后均落入 $\{-1,0,1\}$）。设 $m$-比特量子线路含 $T=\operatorname{poly}(n)$ 个基本门 $U_1,\dots,U_T$，由矩阵乘法展开末态在计算基 $\ket{z}$ 上的振幅：

$$
\bra{z}U_T\cdots U_1\ket{x,0\cdots 0}
  = \sum_{y_1,\dots,y_{T-1}\in\{0,1\}^m}
    \prod_{t=1}^{T} \bra{y_t} U_t \ket{y_{t-1}},
$$

其中 $y_0=(x,0\cdots 0), y_T=z$。每条路径 $(y_1,\dots,y_{T-1})$ 的乘积项可由确定性多项式时间算出，化去公共因子 $2^{-h/2}$（$h$ 为 Hadamard 门数）后取值为 $+1,-1$ 或 $0$。接受概率 $\sum_{z_1=1}|\bra{z}U_T\cdots U_1\ket{y_0}|^2$ 展开为成对路径 $(y, y')$ 的符号乘积和，正项数与负项数皆为 $\sharpP$ 函数，故两次查询 $\sharpP$ 预言机（或深度优先枚举成对路径累加，仅耗 $O(Tm)=\operatorname{poly}(n)$ 工作空间）即可精确判定接受概率是否 $\ge\tfrac23$。 $\blacksquare$

## 16.3 不可克隆、Knill–Laflamme 条件与稳定子量子纠错

经典纠错的起点是冗余复制 $0\mapsto 000, 1\mapsto 111$。在量子世界，量子力学的线性性首先排除了通用复制操作。

> [!IMPORTANT] 定理 16.14（量子不可克隆定理）
> 不存在酉算子 $U$（即使允许附带辅助空白态 $\ket{0}$ 与随输入变化的环境末态 $\ket{e_\psi}$）能同时克隆两个既不正交也不共线的纯态 $\ket{\psi},\ket{\phi}$（即 $0<|\braket{\psi}{\phi}|<1$），使
>
> $$
> U\ket{\psi}\ket{0}\ket{0}_E = \ket{\psi}\ket{\psi}\ket{e_\psi}_E,
>   \qquad
>   U\ket{\phi}\ket{0}\ket{0}_E = \ket{\phi}\ket{\phi}\ket{e_\phi}_E.
> $$

**证明.** 对上述两式取内积。因酉算子 $U$ 保持内积不变且 $\braket{0}{0}=1$，左端内积为 $\braket{\psi}{\phi}$；右端张量积内积为 $\braket{\psi}{\phi}^2\braket{e_\psi}{e_\phi}$。两边取模并利用 Cauchy–Schwarz 界 $|\braket{e_\psi}{e_\phi}|\le 1$，得

$$
|\braket{\psi}{\phi}| = |\braket{\psi}{\phi}|^2 \cdot |\braket{e_\psi}{e_\phi}| \le |\braket{\psi}{\phi}|^2.
$$

对于满足 $0<|\braket{\psi}{\phi}|<1$ 的两态，必有 $|\braket{\psi}{\phi}|^2 < |\braket{\psi}{\phi}|$，矛盾。 $\blacksquare$

> [!WARNING] 反例：经典线性重复码为何无法抵御量子相位翻转
> 绕过不可克隆定理的方法是将逻辑叠加态编码为*纠缠态*而非直积克隆，例如 $3$ 比特重复码 $\alpha\ket{0}+\beta\ket{1}\mapsto \alpha\ket{000}+\beta\ket{111}$。测量相邻位奇偶算子 $Z_1 Z_2, Z_2 Z_3$ 可无损定位任意单个比特翻转 $X_j$（因 $X_j$ 仅与包含 $j$ 的 $Z$ 检查反对易，测量并不读出 $\alpha,\beta$）。然而，一旦发生单个**相位翻转** $Z_1$，编码态变为 $\alpha\ket{000}-\beta\ket{111}$；由于 $Z_1$ 与 $Z_1 Z_2, Z_2 Z_3$ 全部对易，两项奇偶症状均保持 $+1,+1$，无法被检测到，从而直接导致逻辑错误。由此可见，一般量子纠错码必须同时侦测并纠正 $X$（比特）与 $Z$（相位）两类共轭误差；而一旦能纠正 Pauli 基 $\{I,X,Y,Z\}$，线性性自动保证可纠正任意连续单比特旋转与退相干信道。

量子纠错的核心刻画由 Knill–Laflamme 充要条件精确给出：错误必须把码空间等距映入相互正交（或可对角化重整）的误差子空间，且误差测量绝不泄露任何逻辑态信息。

> [!IMPORTANT] 定理 16.15（Knill–Laflamme 量子纠错充要条件）
> 设码空间 $\mathcal{C}\subseteq\mathcal{H}$ 的正交投影算子为 $P_{\mathcal{C}}$，噪声信道的 Kraus 误差算子集合为 $\mathcal{E}=\{E_a\}$。则存在 CPTP 修复信道 $\mathcal{R}$ 使对一切支集在 $\mathcal{C}$ 上的态 $\rho$ 均有 $(\mathcal{R}\circ\mathcal{E})(\rho)\propto\rho$，当且仅当存在与逻辑态无关的 Hermitian 矩阵 $(c_{ab})$，满足
>
> $$
> P_{\mathcal{C}} E_a^\dagger E_b P_{\mathcal{C}} = c_{ab}\, P_{\mathcal{C}},
>   \qquad \forall a,b. \tag{16.6}
> $$

**证明.** *充分性（$\Leftarrow$）*：对 Hermitian 矩阵 $c=(c_{ab})$ 作谱分解 $u c u^\dagger = \mathrm{diag}(d_k)$（$u$ 为酉阵，$d_k\in{\mathbb{R}}$），定义线性重组误差算子 $F_k \coloneqq \sum_a u_{ka}^* E_a$。代入 (16.6) 得

$$
P_{\mathcal{C}} F_k^\dagger F_\ell P_{\mathcal{C}}
  = \sum_{a,b} u_{ka} c_{ab} u_{\ell b}^* P_{\mathcal{C}}
  = d_k \delta_{k\ell}\, P_{\mathcal{C}},
$$

且因 $P_{\mathcal{C}} F_k^\dagger F_k P_{\mathcal{C}}\succeq 0$ 必有 $d_k\ge 0$。对每个 $d_k>0$ 的指标，对算子 $F_k P_{\mathcal{C}}$ 作极分解得 $F_k P_{\mathcal{C}} = U_k \sqrt{P_{\mathcal{C}} F_k^\dagger F_k P_{\mathcal{C}}} = \sqrt{d_k}\, U_k P_{\mathcal{C}}$（$U_k$ 为酉算子）。记误差子空间投影 $P_k \coloneqq U_k P_{\mathcal{C}} U_k^\dagger$，则当 $k\neq\ell$ 且 $d_k,d_\ell>0$ 时有

$$
P_k P_\ell
  = \frac{1}{\sqrt{d_k d_\ell}} U_k P_{\mathcal{C}} F_k^\dagger F_\ell P_{\mathcal{C}} U_\ell^\dagger = 0,
$$

即不同 $F_k$ 将 $\mathcal{C}$ 映入两两正交的子空间。令 $R_k \coloneqq U_k^\dagger P_k$（对 $d_k>0$），并补充残余投影 $R_0 \coloneqq I - \sum_{d_k>0} P_k$，易验 $\sum R_k^\dagger R_k = I$ 构成合法 CPTP 修复信道 $\mathcal{R}$。因为 $R_k F_\ell P_{\mathcal{C}} = \delta_{k\ell}\sqrt{d_k}\, P_{\mathcal{C}}$ 且 $R_0 F_\ell P_{\mathcal{C}} = 0$，对任意 $\rho=P_{\mathcal{C}}\rho P_{\mathcal{C}}$ 及 $\mathcal{E}(\rho)=\sum_k F_k\rho F_k^\dagger$，立得 $\mathcal{R}(\mathcal{E}(\rho))=\bigl(\sum_k d_k\bigr)\rho$，无损还原一切逻辑态。

*必要性（$\Rightarrow$）*：设存在 CPTP 修复信道 $\mathcal{R}(\sigma)=\sum_r R_r\sigma R_r^\dagger$ 使 $\sum_{r,a} R_r E_a\rho E_a^\dagger R_r^\dagger = \kappa\rho$（$\kappa>0$）对所有支集在 $\mathcal{C}$ 上的态成立。特别地，任取纯态 $\ket{\psi}\in\mathcal{C}$，每个 Kraus 分支 $R_r E_a\ket{\psi}$ 必与 $\ket{\psi}$ 共线（否则正半定和的秩将 $>1$），即存在复标量 $\alpha_{ra}$ 使 $R_r E_a P_{\mathcal{C}} = \alpha_{ra} P_{\mathcal{C}}$（线性性保证 $\alpha_{ra}$ 与 $\ket{\psi}$ 无关）。利用完备性 $\sum_r R_r^\dagger R_r = I$，得

$$
P_{\mathcal{C}} E_a^\dagger E_b P_{\mathcal{C}}
  = \sum_r P_{\mathcal{C}} E_a^\dagger R_r^\dagger R_r E_b P_{\mathcal{C}}
  = \Bigl(\sum_r \alpha_{ra}^* \alpha_{rb}\Bigr) P_{\mathcal{C}}
  \eqqcolon c_{ab}\, P_{\mathcal{C}},
$$

显然矩阵 $c_{ab}=\sum_r \alpha_{ra}^*\alpha_{rb}$ Hermitian 且与逻辑态无关。 $\blacksquare$

将 Knill–Laflamme 条件群论化，便得到量子纠错最具系统性的代数架构——稳定子形式化。

> [!NOTE] 定义 16.16（Pauli 群与稳定子码）
> $n$ 量子比特**Pauli 群** $\mathcal{P}_n$ 由所有形如 $i^c P_1\otimes\cdots\otimes P_n$（$c\in\{0,1,2,3\}, P_j\in\{I,X,Y,Z\}$）的算子构成，任意两元要么对易要么反对易。取不包含 $-I$ 的阿贝尔子群 $\mathcal{S}=\langle g_1,\dots,g_r\rangle\le\mathcal{P}_n$（$r$ 个独立生成元），定义**稳定子码空间**为它们的共同 $+1$ 本征空间：
>
> $$
> \mathcal{C}(\mathcal{S}) \coloneqq \bigl\{\ket{\psi}\in({\mathbb{C}}^2)^{\otimes n} : g\ket{\psi}=\ket{\psi},\ \forall g\in\mathcal{S}\bigr\}.
> $$
>
> 码空间投影算子为 $P_{\mathcal{C}}=\frac{1}{2^r}\prod_{j=1}^r(I+g_j)$；因非单位 Pauli 算子迹皆为 $0$，展开取迹立得 $\dim\mathcal{C}(\mathcal{S})=\operatorname{Tr}(P_{\mathcal{C}})=2^{n-r}$，可编码 $k\coloneqq n-r$ 个逻辑量子比特。记 $\mathcal{S}$ 在 $\mathcal{P}_n$ 中的中心化子为 $N(\mathcal{S})$，码距定义为 $d\coloneqq\min\{\mathrm{wt}(E) : E\in N(\mathcal{S})\setminus\mathcal{S}\}$（记作 $[[n,k,d]]$ 码）。若 Pauli 误差 $E$ 与某个生成元 $g_j$ 反对易，则 $g_j(E\ket{\psi})=-E\ket{\psi}$，测量症状向量 $(s_1,\dots,s_r)\in\mathbb{F}_2^r$ 直接标定误差而不坍缩逻辑态。

> [!IMPORTANT] 命题 16.17（稳定子码的 Knill–Laflamme 纠错判准）
> 设 $\mathcal{C}(\mathcal{S})$ 为稳定子码，$\mathcal{E}\subseteq\mathcal{P}_n$ 为一组 Pauli 误差。若对一切 $E_a, E_b\in\mathcal{E}$ 均满足
>
> $$
> E_a^\dagger E_b \notin N(\mathcal{S})\setminus\mathcal{S}
>   \quad\text{（即 } E_a^\dagger E_b\in\mathcal{S}\text{，或与某个 } g\in\mathcal{S}\text{ 反对易）},
> $$
>
> 则 $\mathcal{C}(\mathcal{S})$ 可精确纠正 $\mathrm{span}(\mathcal{E})$ 中的任意误差信道。特别地，$[[n,k,d]]$ 码可纠正任意权重不超过 $t=\lfloor(d-1)/2\rfloor$ 的量子错误。

**证明.** 任取 $E_a, E_b\in\mathcal{E}$ 并记 $F\coloneqq E_a^\dagger E_b\in\mathcal{P}_n$，检验定理 16.15 的条件 (16.6)：

- 若 $F\in\mathcal{S}$（允许相差相位 $\pm 1,\pm i$），则在码空间 $\mathcal{C}(\mathcal{S})$ 上 $F$ 恒作用为标量 $c_{ab}I$，故 $P_{\mathcal{C}} F P_{\mathcal{C}} = c_{ab} P_{\mathcal{C}}$；
- 若存在 $g\in\mathcal{S}$ 与 $F$ 反对易（$Fg=-gF$），利用 $g P_{\mathcal{C}} = P_{\mathcal{C}} g = P_{\mathcal{C}}$ 得

$$
P_{\mathcal{C}} F P_{\mathcal{C}}
    = P_{\mathcal{C}} F g P_{\mathcal{C}}
    = - P_{\mathcal{C}} g F P_{\mathcal{C}}
    = - P_{\mathcal{C}} F P_{\mathcal{C}},
$$

  迫使 $P_{\mathcal{C}} F P_{\mathcal{C}} = 0$（即 $c_{ab}=0$）。

两种情形皆满足 Knill–Laflamme 条件，且对任意权重 $\le t$ 的 $E_a,E_b$ 有 $\mathrm{wt}(E_a^\dagger E_b)\le 2t < d$，由码距定义绝不落入 $N(\mathcal{S})\setminus\mathcal{S}$。 $\blacksquare$

稳定子量子纠错的完整信息流可概括为如下交换图：

```mermaid
flowchart LR
    n0_0["H_L"]
    n0_1["C(S)"]
    n0_2["\bigoplus_s E_s(C)"]
    n1_1["C(S)"]
    n1_2["C(S)"]
    n0_0 -->|"编码 U"| n0_1
    n0_0 -->|"恒等保持"| n1_1
    n0_1 -->|"噪声 E"| n0_2
    n0_2 -->|"症状测量+逆 Pauli"| n1_2
    n1_2 --- n1_1
```

#### 例 16.18（Steane {$[[7,1,3）

]$} 码与拓扑表面码]

1. **Steane $[[7,1,3]]$ CSS 码**：取经典 $[7,4,3]$ 二元 Hamming 码的 $3\times 7$ 校验矩阵 $H$（第 $j$ 列恰为编号 $j\in\{1,\dots,7\}$ 的 $3$ 位二进制展开，三行支集依次为 $\{1,3,5,7\}$、$\{2,3,6,7\}$、$\{4,5,6,7\}$）。每行分别导出一个 $X$-稳定子与一个 $Z$-稳定子，共 $r=6$ 个独立生成元：

$$
\begin{aligned}
g_1^X &= X_1 X_3 X_5 X_7, & g_2^X &= X_2 X_3 X_6 X_7, & g_3^X &= X_4 X_5 X_6 X_7, \\
    g_1^Z &= Z_1 Z_3 Z_5 Z_7, & g_2^Z &= Z_2 Z_3 Z_6 Z_7, & g_3^Z &= Z_4 Z_5 Z_6 Z_7.
\end{aligned}
$$

  由于 $H$ 满足自正交条件 $HH^\top=0\pmod 2$（同行重合 $4$ 位、异行重合 $2$ 位），任意 $g_a^X$ 与 $g_b^Z$ 均对易，编码 $k=7-6=1$ 个逻辑比特（逻辑算子 $\overline{X}=X^{\otimes 7},\ \overline{Z}=Z^{\otimes 7}$ 亦等价于权 $3$ 算子 $X_1 X_2 X_3, Z_1 Z_2 Z_3$，故码距 $d=3$）。单个比特翻转 $X_j$ 在三项 $Z$-稳定子中读出的症状恰是编号 $j$ 的二进制表示；单个相位翻转 $Z_j$ 在三项 $X$-稳定子中读出 $j$；而 $Y_j=i X_j Z_j$ 在两组症状中同时读出 $j$。全部 $1+21=22$ 种无错与单比特 Pauli 误差症状两两互异，可精确纠正任意单比特错误。
2. **环面码与平面表面码**：在 $L\times L$ 环面方格网的 $2L^2$ 条边上放置物理量子比特，对每个顶点 $v$ 定义星形稳定子 $A_v\coloneqq\prod_{e\ni v} X_e$（权 $4$），对每个面 $p$ 定义面片稳定子 $B_p\coloneqq\prod_{e\in\partial p} Z_e$（权 $4$）。任意星形与面片共享 $0$ 条或 $2$ 条边，故全体稳定子两两对易且*严格几何局域*。恒等约束 $\prod_v A_v = \prod_p B_p = I$ 使独立生成元数为 $r=2L^2-2$，编码 $k=2$ 个逻辑比特；逻辑算子对应环面两条非平凡同调圈（卷四·第 10 章），最小权即码距 $d=L$，构成参数 $[[2L^2, 2, L]]$ 的拓扑稳定子码（剪开边界即得平面 $[[L^2+(L-1)^2, 1, L]]$ 表面码）。

## 16.4 算法镜像：Python 量子模拟器——Shor、Grover 与 Steane 纠错

本节以自包含 Python（NumPy）态矢量与密度矩阵模拟器同屏跑通本章四大核心验证：

1. **密度矩阵约化态与熵**：构造 Bell 态 $\ket{\Phi^+}$ 的密度矩阵，经偏迹求单方约化态 $\rho_A=I_2/2$，验证整体纯态熵 $S(\rho_{AB})=0$ 而约化态熵 $S(\rho_A)=1$ 比特；
2. **QFT 门分解 + 相位估计分解 $N=15$**：在 $4$ 比特计数寄存器（$Q=16$）与 $4$ 比特工作寄存器（总计 $8$ 量子比特，$256$ 维态矢量）上，对 $a=7\bmod 15$ 逐门实现受控模乘与命题 16.7 的逆 $\mathrm{QFT}_{16}^\dagger$ 线路，通过连分数精确提取阶 $r=4$ 并输出因子 $\gcd(7^2\pm 1, 15)=(3,5)$；
3. **Grover 振幅放大**：在 $N=64$（$6$ 比特）空间单目标 $w=42$ 上追踪 $k=1,\dots,6$ 次迭代，核对实测概率与解析公式 $\sin^2((2k+1)\theta)$ 吻合至机器精度；
4. **Steane $[[7,1,3]]$ 稳定子纠错**：在完整 $2^7=128$ 维 Hilbert 空间构造逻辑态 $\ket{0_L},\ket{1_L}$，对任意复叠加逻辑态注入全部 $21$ 种单比特 Pauli 误差（$X_j,Y_j,Z_j$），经 $6$ 位症状测量与二进制解码修复，检验保真度恒为 $1.000000$。

### Python (NumPy) 量子模拟器：密度矩阵、Shor、Grover 与 Steane 纠错

```python
from fractions import Fraction
import math
import numpy as np

# 0. Bell 态密度矩阵、偏迹约化态与 von Neumann 熵
phi_p = np.array([1, 0, 0, 1], dtype=complex) / math.sqrt(2)
rho_ab = np.outer(phi_p, phi_p.conj())
rho_a = np.trace(rho_ab.reshape(2, 2, 2, 2), axis1=1, axis2=3)
def vn_entropy(rho):
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-12]
    return float(-np.sum(ev * np.log2(ev)))
s_ab, s_a = vn_entropy(rho_ab), vn_entropy(rho_a)
assert abs(s_ab) < 1e-12 and abs(s_a - 1.0) < 1e-12
print(f"Bell entropy: S(AB)={s_ab:.1f} S(A)={s_a:.1f} bit")

# 1. QFT 门分解 + 相位估计分解 N=15 (a=7, 真阶 r=4)
def apply_inv_qft_on_top(psi, m, w_bits):
    # 在高 m 比特辅助寄存器上执行逆 QFT 线路(命题 16.7)
    st = psi.reshape([2] * (m + w_bits))
    for i in range(m // 2):
        st = np.swapaxes(st, i, m - 1 - i)
    h = np.array([[1, 1], [1, -1]], dtype=complex)
    h /= np.sqrt(2)
    for j in range(m - 1, -1, -1):
        for k in range(m - 1, j, -1):
            phase = np.exp(-2j * np.pi / (1 << (k - j + 1)))
            idx = [slice(None)] * (m + w_bits)
            idx[j], idx[k] = 1, 1
            st[tuple(idx)] *= phase
        st = np.tensordot(h, st, axes=([1], [j]))
        st = np.moveaxis(st, 0, j)
    return st.reshape(-1)

N_fac, a_base, m_cnt, w_bits = 15, 7, 4, 4
Q = 1 << m_cnt
psi = np.zeros(Q * (1 << w_bits), dtype=complex)
for x in range(Q):
    y_work = pow(a_base, x, N_fac)
    psi[x * (1 << w_bits) + y_work] = 1.0 / np.sqrt(Q)
psi = apply_inv_qft_on_top(psi, m_cnt, w_bits)
probs = np.sum(np.abs(psi.reshape(Q, 1 << w_bits))**2, axis=1)
peaks = [y for y in range(Q) if probs[y] > 0.1]
assert peaks == [0, 4, 8, 12]
frac = Fraction(peaks[1], Q).limit_denominator(N_fac)
r_est = frac.denominator
f1 = math.gcd(pow(a_base, r_est // 2) - 1, N_fac)
f2 = math.gcd(pow(a_base, r_est // 2) + 1, N_fac)
assert r_est == 4 and {f1, f2} == {3, 5}
print(f"Shor N=15 a=7: peaks={peaks} p={probs[4]:.2f}")
print(f"CF order r={r_est} -> factors ({f1}, {f2})")

# 2. Grover 搜索 N=64 单目标 w=42
N_g, target = 64, 42
theta = math.asin(1.0 / math.sqrt(N_g))
amp = np.full(N_g, 1.0 / math.sqrt(N_g))
g_trace = []
for k in range(1, 7):
    amp[target] *= -1.0
    amp = 2.0 * np.mean(amp) - amp
    p_sim = float(amp[target] ** 2)
    p_th = math.sin((2 * k + 1) * theta) ** 2
    assert abs(p_sim - p_th) < 1e-12
    g_trace.append((k, round(p_sim, 4)))
print("Grover N=64:", g_trace[0], g_trace[2], g_trace[5])

# 3. Steane 7 比特稳定子码全空间单比特 X/Y/Z 纠错
H_rows = [
    [0, 2, 4, 6],  # bit 1: 位置 1,3,5,7
    [1, 2, 5, 6],  # bit 2: 位置 2,3,6,7
    [3, 4, 5, 6],  # bit 4: 位置 4,5,6,7
]
H_masks = [sum(1 << (6 - p) for p in row) for row in H_rows]
# 逻辑态 $|0_L\rangle$ 为 $C^\perp$ 的 8 个偶权码字均匀叠加
c_perp = [0]
for mask in H_masks:
    c_perp += [c ^ mask for c in c_perp]
ket0L = np.zeros(128, dtype=complex)
ket1L = np.zeros(128, dtype=complex)
for c in c_perp:
    ket0L[c] = 1.0 / math.sqrt(8)
    ket1L[c ^ 0x7F] = 1.0 / math.sqrt(8)
psi_L = (
    math.cos(0.6) * ket0L
    + np.exp(0.7j) * math.sin(0.6) * ket1L
)

def apply_pauli(vec, q, op):
    bit = 1 << (6 - q)
    out = np.zeros_like(vec)
    for idx, val in enumerate(vec):
        if val == 0:
            continue
        b = (idx & bit) != 0
        if op == 'X':
            out[idx ^ bit] += val
        elif op == 'Z':
            out[idx] += (-val if b else val)
        elif op == 'Y':
            out[idx ^ bit] += (-1j * val if b else 1j * val)
    return out

def measure_syndrome(vec):
    # 对纯 Pauli 误差态提取 3 位 Z 症状与 3 位 X 症状
    sx, sz = 0, 0
    for k, mask in enumerate(H_masks):
        z_exp = 0.0
        for i, v in enumerate(vec):
            if v != 0:
                par = bin(i & mask).count('1') & 1
                z_exp += (abs(v) ** 2) * (-1 if par else 1)
        if z_exp.real < 0:
            sz |= (1 << k)
        x_vec = np.zeros_like(vec)
        for i, v in enumerate(vec):
            if v != 0:
                x_vec[i ^ mask] = v
        if np.vdot(vec, x_vec).real < 0:
            sx |= (1 << k)
    return sz, sx

min_fid = 1.0
for q in range(7):
    for op in ('X', 'Y', 'Z'):
        err = apply_pauli(psi_L, q, op)
        sz, sx = measure_syndrome(err)
        rec = err.copy()
        if sz > 0:
            rec = apply_pauli(rec, sz - 1, 'X')
        if sx > 0:
            rec = apply_pauli(rec, sx - 1, 'Z')
        fid = abs(np.vdot(psi_L, rec)) ** 2
        min_fid = min(min_fid, fid)
assert min_fid > 1.0 - 1e-12
print(f"Steane [[7,1,3]]: 21 Paulis min_fid={min_fid:.6f}")
```

**实际运行输出与解读**：

```text
Bell entropy: S(AB)=0.0 S(A)=1.0 bit
Shor N=15 a=7: peaks=[0, 4, 8, 12] p=0.25
CF order r=4 -> factors (3, 5)
Grover N=64: (1, 0.1348) (3, 0.5914) (6, 0.9966)
Steane [[7,1,3]]: 21 Paulis min_fid=1.000000
```

四组全态矢量与密度矩阵结果与本章解析定理完全一致：(1)Bell 态联合熵精确为 $0$ 而单方约化熵高达 $1$ 比特，量化体现了纯态纠缠与局域混态并存的反直觉现象；(2) 对 $N=15, a=7$，逆 $\mathrm{QFT}_{16}^\dagger$ 门线路将全部概率均匀汇聚在周期峰 $y\in\{0,4,8,12\}$（各占精确概率 $0.25$），对 $4/16=1/4$ 取连分数立得真阶 $r=4$ 与因子 $(3,5)$；(3) $N=64$ 的 Grover 旋转在 $k=1,3,6$ 步分别将命中率推升至 $0.1348, 0.5914, 0.9966$，与公式 $\sin^2((2k+1)\arcsin(1/8))$ 吻合至 $10^{-12}$ 量级；(4) 在 $128$ 维 Steane $[[7,1,3]]$ 稳定子码空间中，任意复叠加逻辑态遭受全部 $21$ 种单比特 $X/Y/Z$ 错误后，经二进制症状解码修复的保真度均精确回到 $1.000000$，印证了 Knill–Laflamme 正交误差子空间修复机制。

> [!NOTE] 多维视角与跨卷贯通：张量积、同调与复杂度版图
> 1. **与范畴、代数、拓扑的跨卷共鸣**：量子复合系统与偏迹是卷一·第 12 章张量积与对偶在物理中的体现；QFT 的 $O(m^2)$ 线路分解与第 17 章的经典快速 Fourier 变换（FFT/NTT）同源；Steane 码根植于第 18 章的对偶经典线性编码，而环面码与表面码则把卷四·第 10 章的 ${\mathbb{Z}}_2$-同调群与非平凡闭圈直接转化为容错量子存储器。
> 2. **与经典复杂度类的边界关系**：本章确立了 $\mathsf{BPP}\subseteq\mathsf{BQP}\subseteq\mathsf{P}^{\sharpP}\subseteq\mathsf{PSPACE}$ 的宏观坐标，将第 14 章的积和式计数与第 15 章的概率交互验证纳入同一张计算能力光谱；而 Shor 算法对大整数分解与离散对数的多项式时间求解，直接推动了第 20 章的抗量子格密码体系的发展。

## 本章习题

1. **16.1** **[基础]**  证明 Grover 扩散算子 $D=2\ket{s}\bra{s}-I$ 既是 Hermitian 算子又是自逆酉算子（$D^\dagger=D$ 且 $D^2=I$）；进而对 $N=4, M=1$ 算出 $k=1$ 与 $k=2$ 次 Grover 迭代后的成功概率，说明过度旋转为何使成功率回落。
2. **16.2** **[基础]**  计算两量子比特纯态 $\ket{\psi_p}=\sqrt{p}\ket{00}+\sqrt{1-p}\ket{11}$（$p\in[0,1]$）的单方约化密度矩阵 $\rho_A=\operatorname{Tr}_B(\ket{\psi_p}\bra{\psi_p})$ 及其 von Neumann 熵 $S(\rho_A)$，验证 $S(\rho_A)$ 在 $p\in\{0,1\}$（可分直积态）处为 $0$ 而在 $p=\tfrac12$（Bell 态）处达到极大值 $1$ 比特。
3. **16.3** **[进阶]**  证明 $3$ 量子比特相位翻转码 $\ket{0_L}=\ket{+++},\ \ket{1_L}=\ket{---}$（稳定子生成元 $X_1 X_2, X_2 X_3$）可定位并纠正任意单比特 $Z_j$ 误差；由此说明将 $3$ 比特相位码与 $3$ 比特比特翻转码级联如何得到 Shor $[[9,1,3]]$ 码，写出其全部 $8$ 个独立稳定子生成元并验证它们两两对易。
4. **16.4** **[进阶]**  结合定理 16.8 中的连分数恢复机制，证明若两有理数 $y/Q$ 与既约分数 $s/r$ 满足 $|y/Q-s/r|<\frac{1}{2r^2}$，则 $s/r$ 必为 $y/Q$ 连分数展开的某个渐近分数（可提示用反证法考察连续两渐近分数之间的夹逼界）；并结合 $s/r=2/6$ 说明为何单次抽样可能仅输出 $r$ 的真因子，以及如何通过多次独立运行取最小公倍数恢复真阶 $r$。
5. **16.5** **[挑战]**  证明非退化 $[[n,k,2t+1]]$ 量子纠错码（所有权 $\le t$ 的 Pauli 误差映入两两正交子空间）必满足**量子 Hamming 界**

$$
\sum_{j=0}^{t} 3^j \binom{n}{j} \le 2^{n-k},
$$

  并由此验证：若要编码 $k=1$ 个逻辑比特且纠正任意单比特错误（$t=1$），物理量子比特数的绝对下界是 $n\ge 5$（即著名的 Laflamme $[[5,1,3]]$ 完美量子码达到紧界）。
6. **16.6** **[编程]**  编写自包含 Python（NumPy）程序完成两项数值验证：(a) 在例 16.5 的含噪 Werner 态 $\rho_v$ 上，先穷举全部 $16$ 种经典确定性 CHSH 策略验证最大经典胜率为 $0.75$，再用密度矩阵迹公式计算 $v\in\{0, 0.7, 1/\sqrt{2}, 0.8, 1\}$ 的量子胜率，确认其在 $v=1/\sqrt{2}$ 处精确跨过经典界；(b) 在 $N=4$ 维空间上模拟含 $M=2$ 个标记目标的 Grover 迭代，核对 $k=1$ 步后总命中概率仍保持 $0.5$，并从旋转角 $\theta=\pi/4$ 给出几何解释。
