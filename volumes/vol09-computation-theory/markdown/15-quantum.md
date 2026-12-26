# 第 15 章 量子计算、量子信息论与量子纠错

> [!TIP] 复振幅干涉、非局域纠缠与稳定子纠错
> 经典随机计算以非负概率描述系统演化，不同路径的权重只能相加而无法抵消。量子计算将概率替换为复振幅，引入酉演化、张量积纠缠与投影测量，从而改写计算复杂度与信息传输的根本法则：
>
> 1. **纠缠与量子信息界**：两个量子比特形成的 Bell 纠缠态整体为纯态，任一单方约化态却是最大混合态。利用这种非局域关联，CHSH 博弈胜率超过经典上界 $3/4$ 并达到 Tsirelson 界 $\cos^2(\pi/8)\approx 0.8536$；但 Holevo 界同时给出了信息上界——尽管 $n$ 个量子比特的状态空间为 $2^n$ 维复空间，单次测量可提取的经典信息仍不超过 $n$ 比特。
> 2. **指数加速与平方根最优界**：借助量子 Fourier 变换（QFT）与相位估计，Shor 算法把整数分解归约为模乘周期查找，在多项式门规模内超越经典亚指数算法；对无结构黑盒搜索，Grover 旋转将查询次数从 $\Theta(N)$ 压至 $\Theta(\sqrt{N})$，而 BBBV 混合论证下界证明平方根加速已是量子查询的理论极限。
> 3. **从不可克隆到稳定子纠错**：不可克隆定理禁止像经典重复码那样复制未知量子态，而连续噪声与相位翻转也超出经典编码的处理范围。Knill–Laflamme 充要条件与 Pauli 稳定子形式化将连续噪声离散为可诊断的错误症状，在不窥探逻辑态的前提下实现容错修复（Steane $[[7,1,3]]$ 码与拓扑表面码）。

## 15.1 量子态、量子信道、纠缠与 Holevo 界

量子力学在有限维复 Hilbert 空间上公理化地统一了态演化、复合系统、开放噪声信道与测量统计。

> [!NOTE] 定义 15.1（量子比特、密度矩阵、约化态与 Kraus 信道）
> 1. **纯态与量子比特**：单个量子比特的**纯态**是 ${\mathbb{C}}^2$ 中的单位向量 $\ket{\psi}=\alpha\ket{0}+\beta\ket{1}$（$|\alpha|^2+|\beta|^2=1$，相差全局相位 $e^{i\phi}$ 的向量等价）；$n$ 量子比特复合系统由张量积空间 $\mathcal{H}=({\mathbb{C}}^2)^{\otimes n}\cong{\mathbb{C}}^{2^n}$ 承载，封闭演化由酉算子 $U$（$U^\dagger U=I$）给出。（注：本章采用物理 Dirac bra-ket 约定，复内积 $\braket{\phi}{\psi}$ 对第一变元共轭线性、对第二变元线性，与卷三第 12 章 Hilbert 空间约定一致，而与第 5 章第二变元共轭线性约定互换槽位。）
> 2. **密度矩阵与混态**：一般量子态由 $\mathcal{H}$ 上半正定、迹为 $1$ 的 Hermitian 算子 $\rho$（$\rho\succeq 0,\ \operatorname{Tr}(\rho)=1$）描述。若系综以概率 $p_k$ 处于纯态 $\ket{\psi_k}$，则 $\rho=\sum_k p_k\ket{\psi_k}\bra{\psi_k}$。$\rho$ 为纯态当且仅当 $\operatorname{Tr}(\rho^2)=1$（等价于 $\mathrm{rank}(\rho)=1$），否则称为**混态**。
> 3. **测量与偏迹**：广义测量由满足 $\sum_k M_k^\dagger M_k=I$ 的测量算子族 $\{M_k\}$ 定义，结果 $k$ 的概率为 $p_k=\operatorname{Tr}(M_k\rho M_k^\dagger)=\operatorname{Tr}(E_k\rho)$，其中半正定算子族 $E_k\coloneqq M_k^\dagger M_k\succeq 0$ 满足 $\sum_k E_k=I$，称为**正算子值测度**（POVM；投影测量为其特例，满足 $P_k^2=P_k=P_k^\dagger$，$p_k=\operatorname{Tr}(\rho P_k)$）。对二分系统 $\mathcal{H}_A\otimes\mathcal{H}_B$ 上的联合态 $\rho_{AB}$，子系统 $A$ 的**约化态**定义为**偏迹** $\rho_A\coloneqq\operatorname{Tr}_B(\rho_{AB})$，其唯一确定一切局域可观测量期望 $\operatorname{Tr}((O_A\otimes I_B)\rho_{AB})=\operatorname{Tr}(O_A\rho_A)$。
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

> [!IMPORTANT] 定理 15.2（CHSH 博弈与 Tsirelson $2\sqrt{2}$ 上界）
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
> \bigl|\bra{\psi}\mathcal{B}\ket{\psi}\bigr| \le 2\sqrt{2}, \tag{15.1}
> $$
>
>   对应最大量子获胜概率 $\frac{1}{2}+\frac{\sqrt{2}}{4}=\cos^2(\pi/8)\approx 0.8536$，且等号在共享 Bell 态 $\ket{\Phi^+}$ 与测量 $A_0=Z, A_1=X, B_0=\frac{Z+X}{\sqrt{2}}, B_1=\frac{Z-X}{\sqrt{2}}$ 处严格达到。

**证明.** (1) 对任意经典确定性答法 $a_0,a_1,b_0,b_1\in\{\pm 1\}$，将关联值改写为 $a_0(b_0+b_1)+a_1(b_0-b_1)$。因 $b_0,b_1\in\{\pm 1\}$，数对 $(b_0+b_1, b_0-b_1)$ 必有一项为 $\pm 2$ 而另一项为 $0$，故绝对值恒为 $2$；共享随机性只是确定性策略的凸组合，期望仍不超 $2$，胜率至多 $\tfrac12+\tfrac{2}{8}=\tfrac34$（全答 $0$ 即达 $\tfrac34$）。

(2) 直接计算 Hermitian 算子 $\mathcal{B}$ 的平方。利用 $A_x^2=I, B_y^2=I$ 以及局域算子可交换性 $(A_x\otimes I)(I\otimes B_y)=A_x\otimes B_y$，展开 $\mathcal{B}^2$：四项平方之和为 $4I$；同侧交叉项 $(A_0\otimes B_0)(A_0\otimes B_1)$ 与 $-(A_1\otimes B_0)(A_1\otimes B_1)$ 等成对精确抵消；仅余四个异侧交叉项合并为对易子张量积：

$$
\mathcal{B}^2 = 4I - [A_0, A_1]\otimes [B_0, B_1], \tag{15.2}
$$

其中 $[U,V]\coloneqq UV-VU$。因 $A_x, B_y$ 谱范数均为 $1$，由三角不等式与次乘性得 $\|[A_0,A_1]\|\le \|A_0 A_1\|+\|A_1 A_0\|\le 2$，同理 $\|[B_0,B_1]\|\le 2$。由此

$$
\|\mathcal{B}^2\| \le 4\|I\| + \|[A_0,A_1]\|\cdot\|[B_0,B_1]\| \le 4 + 2\times 2 = 8.
$$

由于 $\mathcal{B}$ 为 Hermitian 算子，其谱范数满足 $\|\mathcal{B}\|=\sqrt{\|\mathcal{B}^2\|}\le 2\sqrt{2}$，立得 (15.1)。

最后验证紧性：对 Pauli 矩阵 $Z=\mathrm{diag}(1,-1)$ 与 $X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$，因 $XZ=-ZX$，知 $B_0,B_1=\frac{Z\pm X}{\sqrt{2}}$ 均满足 $B_y^2=I$。在 $\ket{\Phi^+}$ 上易算 $(Z\otimes Z)\ket{\Phi^+}=\ket{\Phi^+}$、$(X\otimes X)\ket{\Phi^+}=\ket{\Phi^+}$，而 $(Z\otimes X)\ket{\Phi^+}$ 与 $(X\otimes Z)\ket{\Phi^+}$ 均与 $\ket{\Phi^+}$ 正交，于是 $\bra{\Phi^+}A_0\otimes B_0\ket{\Phi^+}=\bra{\Phi^+}A_0\otimes B_1\ket{\Phi^+}=\bra{\Phi^+}A_1\otimes B_0\ket{\Phi^+}=\frac{1}{\sqrt{2}}$，且 $\bra{\Phi^+}A_1\otimes B_1\ket{\Phi^+}=-\frac{1}{\sqrt{2}}$，总和恰为 $4/\sqrt{2}=2\sqrt{2}$。 $\blacksquare$

量化量子态不确定度与通信容量的核心工具是 von Neumann 熵。

> [!NOTE] 定义 15.3（von Neumann 熵与 Holevo $\chi$ 量）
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

> [!IMPORTANT] 定理 15.4（Holevo 界）
> 设发送方按分布 $p_x$ 制备态 $\rho_x$ 传输至接收方，接收方对收到的量子系统施加任意有限 POVM $\{E_y\}$ 获得经典输出随机变量 $Y$。则经典互信息 $I(X:Y)$ 必满足
>
> $$
> I(X:Y) \le \chi(\{p_x,\rho_x\}) \le \log_2 d, \tag{15.3}
> $$
>
> 其中 $d=\dim\mathcal{H}$ 为载体维度。特别地，在无预共享纠缠的情形，$n$ 个量子比特（$d=2^n$）单次传递至多可提取 $n$ 比特经典信息。

**证明.** 构造经典-量子联合态 $\rho_{XQ}\coloneqq\sum_x p_x \ket{x}\bra{x}_X\otimes \rho_x$，其中 $\{\ket{x}_X\}$ 为经典寄存器正交基。因各分块正交，直接由特征值分解算得 $S(\rho_{XQ}) = H(X) + \sum_x p_x S(\rho_x)$，从而量子互信息恰等于 Holevo 量：

$$
I(X:Q)_{\rho} = S(\rho_X) + S(\rho_Q) - S(\rho_{XQ})
  = S\!\Bigl(\sum_x p_x\rho_x\Bigr) - \sum_x p_x S(\rho_x)
  = \chi(\{p_x,\rho_x\}).
$$

令测量算子 $M_y\coloneqq\sqrt{E_y}$（满足 $\sum_y M_y^\dagger M_y=\sum_y E_y=I$）。接收方引入初态 $\ket{0}_M\ket{0}_E$，先以联合酉算子 $U_{QM}$ 实现测量 $\{M_y\}$ 的 Stinespring 扩张（$\ket{\psi}_Q\ket{0}_M\mapsto\sum_y (M_y\ket{\psi})_Q\ket{y}_M$），再对 $M,E$ 施加酉相干复制 $V_{ME}:\ket{y}_M\ket{z}_E\mapsto\ket{y}_M\ket{(z+y)\bmod m}_E$（$m$ 为结果数）得四方态 $\tau_{XQME}$。对 $Q,E$ 求偏迹后，由 $\operatorname{Tr}(\ket{y}\bra{y'}_E)=\delta_{yy'}$ 得边缘态 $\tau_{XM}=\sum_{x,y} p_x\operatorname{Tr}(E_y\rho_x)\ket{x}\bra{x}_X\otimes\ket{y}\bra{y}_M$，恰编码 $(X,Y)$ 的经典联合分布，故 $I(X:M)_\tau=I(X:Y)$。因为添加纯态辅助与酉演化均保持熵不变，有 $I(X:QME)_\tau=I(X:Q)_\rho$；而量子信息论中的*强次可加性*（$S(\tau_{ABC})+S(\tau_B)\le S(\tau_{AB})+S(\tau_{BC})$，取 $A=X, B=M, C=QE$）等价于丢弃子系统不增加互信息（量子数据处理不等式），故

$$
I(X:Y) = I(X:M)_\tau \le I(X:QME)_\tau = I(X:Q)_\rho = \chi(\{p_x,\rho_x\}).
$$

再由 $S(\rho_x)\ge 0$ 与 $S(\sum_x p_x\rho_x)\le \log_2 d$ 即得 (15.3)。 $\blacksquare$

#### 例 15.5（Werner 含噪纠缠态的 CHSH 退相干阈值）

将 Bell 态混入比例 $1-v$ 的白噪声，得双比特**Werner 态** $\rho_v \coloneqq v\ket{\Phi^+}\bra{\Phi^+} + (1-v)\frac{I_4}{4}$（$v\in[0,1]$）。对上述达到量子界的测量，由于各局域算子均无迹（$\operatorname{Tr}(A_x\otimes B_y)=0$），白噪声项对 CHSH 关联期望贡献为 $0$，于是 $\operatorname{Tr}(\rho_v\mathcal{B}) = 2\sqrt{2}\,v$，对应量子胜率为 $\frac{1}{2}+\frac{v}{2\sqrt{2}}$。超越经典界 $\tfrac34$ 的精确可见度阈值为 $v > \frac{1}{\sqrt{2}}\approx 0.7071$。

纠缠不仅是检验非局域性的理论工具，更是量子通信协议的核心消耗资源。在卷一第 12 章匕首紧闭范畴的图形推导之上，下面给出量子隐形传态与超密编码的 Hilbert 空间显式协议，随后建立量子信源压缩、量子信道容量与量子密钥分发的信息论边界。

> [!IMPORTANT] 命题 15.6（量子隐形传态与超密编码的资源对偶）
> 记四个两比特正交 Bell 基态为 $\ket{\Phi^\pm}\coloneqq\frac{1}{\sqrt{2}}(\ket{00}\pm\ket{11})$ 与 $\ket{\Psi^\pm}\coloneqq\frac{1}{\sqrt{2}}(\ket{01}\pm\ket{10})$。设 Alice 与 Bob 预先共享一对最大纠缠 Bell 态 $\ket{\Phi^+}_{AB}$：
>
> 1. **量子隐形传态**（Quantum Teleportation）：Alice 持有未知量子比特纯态 $\ket{\psi}_C = \alpha\ket{0}+\beta\ket{1}$。Alice 对 $(C,A)$ 实施 Bell 基测量（依次施加 $\mathrm{CNOT}_{C\to A}$ 与 $H_C$ 后在计算基测量）并将 $2$ 比特经典结果 $(m_1, m_2)\in\{0,1\}^2$ 发给 Bob；Bob 对己方比特 $B$ 施加局域 Pauli 修正门 $Z^{m_1} X^{m_2}$，即可将比特 $B$ 精确复原为 $\ket{\psi}$。
> 2. **超密编码**（Superdense Coding）：Alice 欲发送 $2$ 比特经典消息 $(m_1, m_2)\in\{0,1\}^2$，只需对己方纠缠比特 $A$ 施加对应 Pauli 门 $Z^{m_1} X^{m_2}\in\{I, X, Z, ZX\}$，再将单个物理量子比特 $A$ 经无噪量子信道发给 Bob；Bob 对联合系统 $(A,B)$ 作 Bell 基测量，即可零误差读出全部 $2$ 比特经典信息。

**证明.** (1) 将三比特联合态按 $(C,A)$ 的 Bell 基作纯代数重排：

$$
\begin{aligned}
\ket{\psi}_C\ket{\Phi^+}_{AB}
  &= \frac{1}{\sqrt{2}}\bigl(\alpha\ket{000}+\alpha\ket{011}+\beta\ket{100}+\beta\ket{111}\bigr) \\
  &= \frac{1}{2}\Bigl[\ket{\Phi^+}_{CA}(\alpha\ket{0}+\beta\ket{1})_B
     + \ket{\Phi^-}_{CA}(\alpha\ket{0}-\beta\ket{1})_B \\
  &\quad + \ket{\Psi^+}_{CA}(\beta\ket{0}+\alpha\ket{1})_B
     + \ket{\Psi^-}_{CA}(\alpha\ket{1}-\beta\ket{0})_B\Bigr].
\end{aligned}
$$

四个分支分别对应 $(m_1,m_2)=(0,0),(1,0),(0,1),(1,1)$，且各自残留在 $B$ 上的态恰为 $I\ket{\psi}, Z\ket{\psi}, X\ket{\psi}, XZ\ket{\psi}$。由于 $Z^{m_1}X^{m_2}$ 恰好精确抵消对应 Pauli 算子（例如 $ZX(XZ\ket{\psi})=\ket{\psi}$），Bob 恒精确复原 $\ket{\psi}$。在收到经典比特前，四个测量结果各占概率 $\tfrac14$，Bob 端约化态恒为 $\tfrac14\sum_P P\ket{\psi}\bra{\psi}P^\dagger = \tfrac12 I_2$，不传递任何超光速信号，且原态 $\ket{\psi}_C$ 已被测量坍缩，严格遵守不可克隆定理。

(2) 直接作用单比特 Pauli 门得 $(I\otimes I)\ket{\Phi^+}=\ket{\Phi^+}$、$(X\otimes I)\ket{\Phi^+}=\ket{\Psi^+}$、$(Z\otimes I)\ket{\Phi^+}=\ket{\Phi^-}$、$(ZX\otimes I)\ket{\Phi^+}=\ket{\Psi^-}$，四态两两正交，故 Bob 的 Bell 基投影测量以概率 $1$ 区分全部 $4$ 条消息。两协议构成资源不等式对偶：$1\text{ ebit}+2\text{ cbit}\ge 1\text{ qubit}$（传态）与 $1\text{ ebit}+1\text{ qubit}\ge 2\text{ cbit}$（超密编码，借预共享纠缠突破单比特无辅助时的 Holevo $1$-比特上限）。 $\blacksquare$

进一步将第 17 章的经典 Shannon 信源与信道编码推广至量子载体，核心信息量由 von Neumann 熵、Holevo 量与相干信息主导。

> [!IMPORTANT] 定理 15.7（Schumacher 量子压缩与量子信道容量（HSW / LSD 定理））
> 1. **Schumacher 量子无损压缩定理**：设无记忆量子信源以概率 $p_x$ 独立输出纯态 $\ket{\psi_x}$，平均密度矩阵为 $\rho\coloneqq\sum_x p_x\ket{\psi_x}\bra{\psi_x}$。对任意压缩率 $R > S(\rho)$，存在将 $n$ 份信源态压缩至 $\lfloor Rn\rfloor$ 量子比特的编码/译码信道族使各输入纯态与相应译码态的平均保真度随 $n\to\infty$ 趋于 $1$；反之若 $R < S(\rho)$，任何压缩方案的平均保真度必趋于 $0$。
> 2. **HSW 经典容量定理**：对量子信道 $\mathcal{E}:\mathcal{L}(\mathcal{H}_A)\to\mathcal{L}(\mathcal{H}_B)$，定义单次 Holevo 容量 $\chi(\mathcal{E})\coloneqq\max_{\{p_x,\rho_x\}}\chi\bigl(\{p_x,\mathcal{E}(\rho_x)\}\bigr)$。则经由 $\mathcal{E}$ 可靠传输经典信息的经典容量（允许跨次纠缠输入态）为正则化极限
>
> $$
> C(\mathcal{E}) = \lim_{n\to\infty}\frac{1}{n}\,\chi(\mathcal{E}^{\otimes n})
> $$
>
>   （一般不可略去正则化极限，因存在使 $\chi(\mathcal{E}\otimes\mathcal{E}')>\chi(\mathcal{E})+\chi(\mathcal{E}')$ 严格超可加的信道）。
> 3. **LSD 量子容量定理**：对输入态 $\rho_A$ 取参考纯化 $\ket{\phi}_{RA}$ 并令 $\sigma_{RB}\coloneqq(\mathrm{id}_R\otimes\mathcal{E})(\ket{\phi}\bra{\phi}_{RA})$，定义**相干信息**（coherent information）
>
> $$
> I_c(\rho_A,\mathcal{E}) \coloneqq S(\sigma_B) - S(\sigma_{RB}).
> $$
>
>   则信道 $\mathcal{E}$ 可靠传输任意量子态的**量子容量**（quantum capacity）精确等于正则化最大相干信息：
>
> $$
> Q(\mathcal{E}) = \lim_{n\to\infty}\frac{1}{n}\max_{\rho^{(n)}} I_c\bigl(\rho^{(n)},\mathcal{E}^{\otimes n}\bigr).
> $$

**证明.** 仅给出 (1) 的完整证明骨架（(2)(3) 分别通过随机码本联合典型投影测量与随机子空间解耦定理证明）。将平均态作谱分解 $\rho=\sum_i \lambda_i\ket{e_i}\bra{e_i}$，则 $\rho^{\otimes n}$ 的特征值为乘积 $\lambda_{i^n}=\prod_{k=1}^n \lambda_{i_k}$，对应正交基 $\ket{e_{i^n}}$。仿照第 17 章渐近均分性（引理 17.5），对 $\varepsilon>0$ 定义**$\varepsilon$-典型子空间**

$$
\mathcal{T}_\varepsilon^{(n)} \coloneqq \operatorname{span}\Bigl\{\ket{e_{i^n}} : 2^{-n(S(\rho)+\varepsilon)} \le \lambda_{i^n} \le 2^{-n(S(\rho)-\varepsilon)}\Bigr\},
$$

记其正交投影为 $\Pi_\varepsilon$。由弱大数定律，当 $n\to\infty$ 时有 $\operatorname{Tr}(\Pi_\varepsilon\rho^{\otimes n})\ge 1-\delta_n\to 1$，且维数满足 $\dim\mathcal{T}_\varepsilon^{(n)}=\operatorname{Tr}(\Pi_\varepsilon)\le 2^{n(S(\rho)+\varepsilon)}$。当 $R > S(\rho)$ 时取 $\varepsilon < R-S(\rho)$，编码器对输入态 $\ket{\psi_{x^n}}$ 执行二元投影测量 $\{\Pi_\varepsilon, I-\Pi_\varepsilon\}$：若落入典型子空间则通过等距映射压缩进 $\lfloor Rn\rfloor$ 量子比特，否则输出固定哑态 $\ket{0}^{\otimes \lfloor Rn\rfloor}$。直接由平均保真度界算得 $\bar{F}_n \ge \sum_{x^n} p_{x^n}\bra{\psi_{x^n}}\Pi_\varepsilon\ket{\psi_{x^n}}^2 \ge \bigl(\operatorname{Tr}(\Pi_\varepsilon\rho^{\otimes n})\bigr)^2 \ge (1-\delta_n)^2\to 1$。

反之，设压缩空间维数 $K\le 2^{nR}$，译码信道为 $\mathcal D$。任一译码态 $\sigma_{x^n}$ 都满足 $\sigma_{x^n}\preceq A=\mathcal D(I_K)$ 且 $\operatorname{Tr} A=K$。将输入向量按 $\Pi_\varepsilon$ 和 $I-\Pi_\varepsilon$ 分解，对两部分施加 $\sqrt{\sigma_{x^n}}$，再用 $\|u+v\|^2\le2\|u\|^2+2\|v\|^2$。典型部分用 $\sigma_{x^n}\preceq A$，其余部分用 $\sigma_{x^n}\preceq I$，平均得

$$
\bar F_n\le 2\operatorname{Tr}(A\Pi_\varepsilon\rho^{\otimes n}\Pi_\varepsilon)+2\delta_n
 \le 2K\,2^{-n(S(\rho)-\varepsilon)}+2\delta_n .
$$

取 $0<\varepsilon<S(\rho)-R$ 即得 $\bar F_n\to0$。 $\blacksquare$

量子态的不可克隆性与非正交测量扰动亦催生了信息论安全的密钥协商协议。

> [!IMPORTANT] 命题 15.8（BB84 量子密钥分发协议与物理安全原理）
> 在 BB84 量子密钥分发（QKD）协议中：(1) Alice 随机抽取比特 $b_i\in\{0,1\}$ 与测量基 $\theta_i\in\{Z,X\}$，制备相应单量子比特态（$Z$ 基取 $\ket{0},\ket{1}$；$X$ 基取 $\ket{\pm}=\frac{\ket{0}\pm\ket{1}}{\sqrt{2}}$）经量子信道发往 Bob；(2) Bob 独立随机选基 $\theta'_i\in\{Z,X\}$ 测量并记录结果；(3) 双方在认证经典信道公开基序列 $(\theta_i,\theta'_i)$，仅保留 $\theta_i=\theta'_i$ 的筛选位，并公开抽样部分比特估计量子比特误码率（QBER）；若误码率低于安全阈值，再执行经典纠错与隐私放大输出最终共享密钥。该协议满足：
>
> 1. 若窃听者 Eve 实施截获—重发攻击（随机选 $Z$ 或 $X$ 基测量再重发），其在筛选位上必然引入恰好 $25\%$ 的期望误码率；
> 2. 在一般量子窃听攻击下，安全性由不可克隆定理与**纠缠单配性**（monogamy of entanglement）共同保证，无需任何计算困难性假设。

**证明.** (1) 在已筛选事件 $\theta_i=\theta'_i$ 下，Eve 猜中正确基的概率为 $\tfrac12$（此时不引入误差）；Eve 选错共轭基的概率为 $\tfrac12$，此时原态在共轭基下坍缩为等概率的 $\ket{0}/\ket{1}$ 或 $\ket{+}/\ket{-}$，随后 Bob 用原基测量时有 $\tfrac12$ 概率出错，故总期望误码率为 $\tfrac12\cdot 0 + \tfrac12\cdot\tfrac12 = \tfrac14 = 25\%$。
(2) 由不可克隆定理（定理 15.18），Eve 无法在不知基 $\theta_i$ 的情形下无损复制非正交态 $\{\ket{0},\ket{1},\ket{+},\ket{-}\}$；在等价的纠缠纯化视角（Shor–Preskill 归约）中，Alice 制备 Bell 态 $\ket{\Phi^+}$ 并将半数发给 Bob，只要抽检证实 $Z$ 基与 $X$ 基误码率均满足 Shor–Preskill 界（如对称噪声下 $Q < 11\%$，即 $1-2h_2(Q)>0$），借助第 15.3 节的 CSS 量子纠错码即可在虚拟层把双方共享态纯化为近乎完美的纯纠缠态 $\ket{\Phi^+}^{\otimes m}$。因为纯态与外界环境（Eve）的联合态必分解为直积 $\ket{\Phi^+}\bra{\Phi^+}_{AB}^{\otimes m}\otimes\rho_E$（纠缠单配性：最大纠缠的两方不可能与第三方共享任何量子或经典关联），从而确保最终密钥与 Eve 的互信息指数级趋零。 $\blacksquare$

## 15.2 量子 Fourier 变换、Shor 分解、Grover 搜索与查询下界

量子算法之所以能取得指数或平方根级加速，根源于以多项式门深度操作 $2^m$ 维振幅向量并利用相位干涉将概率质量汇聚于隐含结构。

> [!NOTE] 定义 15.9（量子 Fourier 变换（QFT））
> 设 $Q=2^m$，记 $Q$ 次本原单位根 $\omega_Q \coloneqq e^{2\pi i/Q}$。$m$ 量子比特上的**量子 Fourier 变换**定义为酉算子
>
> $$
> \mathrm{QFT}_Q\ket{x} \coloneqq \frac{1}{\sqrt{Q}}\sum_{y=0}^{Q-1} \omega_Q^{xy}\ket{y},
>   \qquad x\in\{0,1,\dots,Q-1\}.
> $$

虽然 $\mathrm{QFT}_Q$ 是 $2^m\times 2^m$ 阶稠密酉阵，其作用在计算基态上的像却完全退化为无纠缠的单比特张量积，因而可用二次多项式门电路精确实现。

> [!IMPORTANT] 命题 15.10（QFT 乘积展开与 $O(m^2)$ 门线路分解）
> 将 $x\in\{0,\dots,2^m-1\}$ 写成二进制 $x=\sum_{j=1}^m x_j 2^{m-j}$，并记二进制小数 $0.x_j\cdots x_m \coloneqq \sum_{k=j}^m x_k 2^{j-k-1}$。则
>
> $$
> \mathrm{QFT}_{2^m}\ket{x_1\cdots x_m}
>   = \bigotimes_{\ell=1}^{m} \frac{\ket{0} + e^{2\pi i\, 0.x_{m-\ell+1}\cdots x_m}\ket{1}}{\sqrt{2}}. \tag{15.4}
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

交换求和与乘积即得 (15.4)。按线路从第 $1$ 比特依次到第 $m$ 比特执行：对第 $j$ 比特施加 Hadamard 门生成 $\frac{1}{\sqrt{2}}(\ket{0}+e^{2\pi i\,0.x_j}\ket{1})$，再以第 $j+1,\dots,m$ 比特为控制位依次施以 $R_2,\dots,R_{m-j+1}$ 将相位累积为 $0.x_j x_{j+1}\cdots x_m$；全部完成后反转 $m$ 个比特次序即精确得到 (15.4)，总门数为 $\frac{m(m+1)}{2}+\lfloor m/2\rfloor=O(m^2)$。 $\blacksquare$

将 QFT 的逆变换与受控幂运算结合，便得到量子算法的核心子程序——相位估计与 Shor 周期分解。

> [!IMPORTANT] 定理 15.11（量子相位估计（QPE）与 Shor 阶查找分解算法）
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

由经典数论 Legendre 连分数定理，既约分数 $s'/r'=s/r$（其中 $r'=r/\gcd(s,r)\le r$，故仍有 $\bigl|\frac{y}{Q}-\frac{s'}{r'}\bigr|<\frac{1}{2(r')^2}$）必出现在 $y/Q$ 的连分数渐近分数序列中。若单次运行恰满足 $\gcd(s,r)=1$（概率 $\varphi(r)/r=\Omega(1/\log\log N)$），即可直接读出真阶 $r$；进一步，独立运行两次 QPE 分别读出既约分母 $r_1,r_2$ 并取 $\mathrm{lcm}(r_1,r_2)$，因 $\mathrm{lcm}(r_1,r_2)=r$ 当且仅当 $\gcd(s_1,s_2,r)=1$，其概率为 $\prod_{p\mid r}(1-p^{-2})>6/\pi^2$（见习题 15.4），从而在同样 $O(L^3)$ 门复杂度内以常数概率至少 $(4/\pi^2)^2(6/\pi^2)$ 恢复真阶 $r$，再经经典快速模幂验证 $a^r\equiv 1\pmod N$。 $\blacksquare$

#### 例 15.12（Shor 算法分解 $N=15$ 的相位峰与连分数提取）

取 $N=15$ 与互素底数 $a=7$。模乘轨道为 $7^0\equiv 1,\ 7^1\equiv 7,\ 7^2\equiv 4,\ 7^3\equiv 13,\ 7^4\equiv 1\pmod{15}$，真阶 $r=4$。选 $m=4$ 位计数寄存器（$Q=16$，本例恰满足 $r\mid Q$），受控模乘在四个本征相位 $\phi_s = s/4$（$s=0,1,2,3$）上各赋予精确权重 $\tfrac14$。逆 $\mathrm{QFT}_{16}^\dagger$ 干涉后，概率质量全部集中到四个峰位 $y\in\{0,4,8,12\}$（每个峰概率精确为 $0.25$）。当测得 $y=4$ 或 $12$ 时，既约分数 $4/16=1/4$ 与 $12/16=3/4$ 直接给出分母 $r=4$；于是算得 $\gcd(7^2-1, 15)=\gcd(48,15)=3$ 与 $\gcd(7^2+1, 15)=\gcd(50,15)=5$，完成分解 $15=3\times 5$。若不幸测得 $y=8$（$8/16=1/2$）则仅得真因子 $r'=2$，验算 $7^2\equiv 4\not\equiv 1\pmod{15}$ 即察觉失败并重抽。

不同于 Shor 算法依赖群周期结构，Grover 算法针对完全无结构的布尔搜索实现了普适平方根加速。

> [!IMPORTANT] 定理 15.13（Grover 振幅放大旋转定理）
> 设 $f:\{0,\dots,N-1\}\to\{0,1\}$ 恰有 $M$ 个标记目标（$1\le M<N$），相位预言机定义为 $O_f\ket{x}\coloneqq(-1)^{f(x)}\ket{x}$。令均匀叠加态 $\ket{s}\coloneqq\frac{1}{\sqrt{N}}\sum_{x=0}^{N-1}\ket{x}$，**扩散算子** $D\coloneqq2\ket{s}\bra{s}-I$，记角度 $\theta\coloneqq\arcsin\sqrt{M/N}\in(0,\pi/2)$。从 $\ket{s}$ 出发重复施加 $k$ 次 Grover 迭代 $G\coloneqq D O_f$ 后，测量命中目标的概率精确为
>
> $$
> p_k = \sin^2\bigl((2k+1)\theta\bigr). \tag{15.5}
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

平面上相继关于夹角为 $\theta$ 的两条直线反射，等价于逆时针旋转 $2\theta$。因此 $G\bigl(\cos\alpha\ket{w^\perp}+\sin\alpha\ket{w}\bigr)=\cos(\alpha+2\theta)\ket{w^\perp}+\sin(\alpha+2\theta)\ket{w}$。由初角 $\alpha_0=\theta$ 归纳即得 $G^k\ket{s}=\cos((2k+1)\theta)\ket{w^\perp}+\sin((2k+1)\theta)\ket{w}$，测量落入 $W$ 的概率即为 (15.5)。令 $(2k+1)\theta$ 最接近 $\pi/2$ 时，相位偏离至多 $\theta$，故 $p_{k^*}\ge \cos^2\theta = 1 - M/N$。 $\blacksquare$

能否把无结构搜索进一步从 $\Theta(\sqrt{N})$ 加速至 $O(\operatorname{polylog} N)$？BBBV 混合论证下界给出了否定结论。

> [!IMPORTANT] 定理 15.14（BBBV 量子查询下界）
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

> [!NOTE] 定义 15.15（量子复杂度类 $\mathsf{BQP}$ 与 $\mathsf{QMA}$）
> 1. **$\mathsf{BQP}$**（有界误差量子多项式时间）：语言 $L\in\mathsf{BQP}$ 当且仅当存在多项式时间可生成的统一量子线路族 $\{C_n\}$（由通用有限门集如 $\{H, T, \mathrm{CNOT}\}$ 构成，门数 $\operatorname{poly}(n)$），在初态 $\ket{x}\ket{0\cdots 0}$ 上运行后测量首比特，满足 $x\in L\Rightarrow \mathbb{P}[1]\ge\tfrac23$ 且 $x\notin L\Rightarrow \mathbb{P}[1]\le\tfrac13$。
> 2. **$\mathsf{QMA}$**（量子 Merlin–Arthur）：语言 $L\in\mathsf{QMA}$ 当且仅当存在一致多项式规模量子验证线路族 $\{V_n\}$，接收输入 $x$ 与 $m=\operatorname{poly}(n)$ 量子比特的*量子见证态* $\ket{\xi}\in({\mathbb{C}}^2)^{\otimes m}$，满足：若 $x\in L$，存在见证态 $\ket{\xi}$ 使 $V_n$ 接受概率 $\ge\tfrac23$；若 $x\notin L$，对*所有*量子态 $\ket{\xi}$ 接受概率皆 $\le\tfrac13$。

已知基本包含链为 $\mathsf{P}\subseteq\mathsf{BPP}\subseteq\mathsf{BQP}\subseteq\mathsf{P}^{\sharpP}\subseteq\mathsf{PSPACE}$，而在量子见证验证层面，$k$-局域哈密顿量问题扮演着量子版 $\mathrm{SAT}$ 的核心完全问题角色（定理 15.17）。下面先给出 $\mathsf{BQP}$ 经典上界的 Feynman 路径求和证明，再给出 Kitaev 时钟构造的 $\mathsf{QMA}$-完全性证明。

> [!IMPORTANT] 命题 15.16（Feynman 路径求和与 $\mathsf{BQP}\subseteq\mathsf{P}^{\sharpP}\subseteq\mathsf{PSPACE}$）
> 在实通用门集 $\{H,\mathrm{Toffoli}\}$ 下，多项式规模量子线路的接受概率可展开为具有相同末态的路径对的振幅乘积之和。每对路径的贡献都是可在确定性多项式时间内精确算出的有理数，从而 $\mathsf{BQP}\subseteq\mathsf{P}^{\sharpP}\subseteq\mathsf{PSPACE}$。

**证明.** 先放大接受概率间隙，再用实通用门集 $\{H, \mathrm{Toffoli}\}$ 作足够精确的多项式规模模拟，保留 $2/3$ 与 $1/3$ 的判别阈值（将复数振幅拆为实部与虚部仅增 $1$ 比特，其中 $H$ 门矩阵元乘以 $\sqrt{2}$ 后与 $\mathrm{Toffoli}$ 门矩阵元均落入 $\{-1,0,1\}$）。设 $m$-比特量子线路含 $T=\operatorname{poly}(n)$ 个基本门 $U_1,\dots,U_T$，由矩阵乘法展开末态在计算基 $\ket{z}$ 上的振幅：

$$
\bra{z}U_T\cdots U_1\ket{x,0\cdots 0}
  = \sum_{y_1,\dots,y_{T-1}\in\{0,1\}^m}
    \prod_{t=1}^{T} \bra{y_t} U_t \ket{y_{t-1}},
$$

其中 $y_0=(x,0\cdots 0), y_T=z$。每条路径 $(y_1,\dots,y_{T-1})$ 的乘积项可由确定性多项式时间算出，化去公共因子 $2^{-h/2}$（$h$ 为 Hadamard 门数）后取值为 $+1,-1$ 或 $0$。接受概率 $\sum_{z_1=1}|\bra{z}U_T\cdots U_1\ket{y_0}|^2$ 展开为成对路径 $(y, y')$ 的符号乘积和，正项数与负项数皆为 $\sharpP$ 函数，故两次查询 $\sharpP$ 预言机（或深度优先枚举成对路径累加，仅耗 $O(Tm)=\operatorname{poly}(n)$ 工作空间）即可精确判定接受概率是否 $\ge\tfrac23$。 $\blacksquare$

> [!IMPORTANT] 定理 15.17（Kitaev 定理：$5$-局域哈密顿量问题的 $\mathsf{QMA}$-完全性）
> 定义**$k$-局域哈密顿量承诺问题**（$k$-LH）：输入为 $N$ 量子比特系统上的局域哈密顿量 $H=\sum_{j=1}^M H_j$（每项 Hermitian 算子 $H_j$ 满足 $0\preceq H_j\preceq I$ 且仅非平凡作用于至多 $k$ 个量子比特，$M=\operatorname{poly}(N)$）以及满足 $b-a \ge 1/\operatorname{poly}(N)$ 的实阈值 $a<b$，承诺 $H$ 的最小特征值（基态能量）$\lambda_{\min}(H)$ 满足 $\lambda_{\min}(H)\le a$（是例）或 $\lambda_{\min}(H)\ge b$（否例），判定其所属情形。则对 $k=5$，$k$-LH 是 $\mathsf{QMA}$-完全问题（经微扰小工具可进一步降至 $k=2$）。

**证明.** **成员性（$k$-LH $\in\mathsf{QMA}$）**：给定见证态 $\ket{\psi}$，验证者均匀随机抽取下标 $j\in\{1,\dots,M\}$，利用仅涉及 $k$ 比特的小电路实现二元 POVM $\{H_j, I-H_j\}$ 并作用于 $\ket{\psi}$——测得 $H_j$ 时拒绝，测得 $I-H_j$ 时接受。验证者拒绝总概率精确等于 $\frac{1}{M}\sum_{j=1}^M \bra{\psi}H_j\ket{\psi} = \frac{1}{M}\bra{\psi}H\ket{\psi}$。于是是例存在基态 $\ket{\psi_0}$ 使接受率 $\ge 1-a/M$；否例对一切态接受率皆 $\le 1-b/M$。二者存在多项式倒数间隙 $(b-a)/M = 1/\operatorname{poly}(N)$。在有限门集下可将测量模拟误差控制在间隙的四分之一以内，再用 $\mathsf{QMA}$ 放大定理得到 $(\tfrac23, \tfrac13)$ 的判别阈值。

**困难性（Kitaev 一元时钟与历史态构造）**：任取 $L\in\mathsf{QMA}$，设其验证线路对输入 $x$（$|x|=n$）由 $T=\operatorname{poly}(n)$ 个二比特门 $U_1,\dots,U_T$ 构成，作用于工作寄存器（含输入 $x$、见证态 $\ket{\xi}$ 及 $q$ 个辅助零比特 $\ket{0}^{\otimes q}$），末态测量输出比特 $\ket{1}_{\mathrm{out}}$ 接受；借预放大设是例接受率 $\ge 1-\varepsilon$、否例接受率 $\le \varepsilon$（其中 $\varepsilon \ll 1/T^2$）。引入 $T$ 比特**一元时钟寄存器** $C=(c_1,\dots,c_T)$，定义 $T+1$ 个合法时钟基态 $\ket{\hat{t}} \coloneqq \ket{1^t 0^{T-t}}_C$（$t=0,1,\dots,T$）。对任意见证 $\ket{\xi}$，令其第 $t$ 步演化态为 $\ket{\psi_t(\xi)}\coloneqq U_t\cdots U_1\ket{x,\xi,0^{\otimes q}}$，定义**Feynman–Kitaev 历史态**（history state）：

$$
\ket{\eta_\xi} \coloneqq \frac{1}{\sqrt{T+1}}\sum_{t=0}^{T} \ket{\psi_t(\xi)}\otimes\ket{\hat{t}}_C.
$$

构造总哈密顿量 $H \coloneqq H_{\mathrm{clock}} + H_{\mathrm{in}} + H_{\mathrm{prop}} + H_{\mathrm{out}}$（每一子项均为正半定且至多 $5$-局域）：

1. **时钟合法性惩罚**：$H_{\mathrm{clock}}\coloneqq\sum_{t=1}^{T-1}\ket{01}\bra{01}_{c_t, c_{t+1}}$（$2$-局域；仅当钟态不含 $01$ 子串、即恰为合法一元态 $\ket{\hat{t}}$ 时能量为 $0$）。
2. **初态惩罚**：$H_{\mathrm{in}}\coloneqq\bigl(\sum_{j\in\mathrm{anc}}\ket{1}\bra{1}_j + \sum_{i=1}^n \ket{1-x_i}\bra{1-x_i}_{w_i}\bigr)\otimes\ket{0}\bra{0}_{c_1}$（$2$-局域；强制 $t=0$ 时输入恰为 $x$ 且全部辅助比特为 $\ket{0}$）。
3. **单步演化传播惩罚**：$H_{\mathrm{prop}}\coloneqq\frac{1}{2}\sum_{t=1}^T H_{\mathrm{prop},t}$，它在合法时钟空间上的表达式为

$$
\begin{aligned}
H_{\mathrm{prop},t} &\coloneqq I\otimes\ket{\hat{t}}\bra{\hat{t}} + I\otimes\ket{\widehat{t-1}}\bra{\widehat{t-1}} \\
    &\quad - U_t\otimes\ket{\hat{t}}\bra{\widehat{t-1}} - U_t^\dagger\otimes\ket{\widehat{t-1}}\bra{\hat{t}}.
\end{aligned}
$$

  关键局域性技巧在于：在合法时钟空间 $\operatorname{ker}(H_{\mathrm{clock}})$ 内，只需检测三个相邻时钟位 $(c_{t-1}, c_t, c_{t+1})$ 处于 $\ket{100}$ 或 $\ket{110}$ 即可唯一标定 $\ket{\widehat{t-1}}\leftrightarrow\ket{\hat{t}}$ 跳变（端点 $t=1,T$ 仅需两位），全空间上将式中的两个时钟串分别换成这两个局部模式，对其余位取恒等。这样合法时钟空间保持不变，连同二比特门 $U_t$ 每项至多为 $5$-局域。
4. **输出接受惩罚**：$H_{\mathrm{out}}\coloneqq \ket{0}\bra{0}_{\mathrm{out}}\otimes\ket{1}\bra{1}_{c_T}$（$2$-局域；仅在 $t=T$ 时惩罚输出比特为 $0$）。

**完备性与可靠性分析**：

- **是例**：取使验证者以概率 $\ge 1-\varepsilon$ 接受的见证态 $\ket{\xi}$，直接验算历史态 $\ket{\eta_\xi}$ 同时落入 $H_{\mathrm{clock}}, H_{\mathrm{in}}, H_{\mathrm{prop}}$ 的零能核空间，仅 $H_{\mathrm{out}}$ 在 $t=T$ 项贡献能量：

$$
\lambda_{\min}(H) \le \bra{\eta_\xi}H\ket{\eta_\xi}
    = \frac{1}{T+1}\bra{\psi_T(\xi)}\ket{0}\bra{0}_{\mathrm{out}}\ket{\psi_T(\xi)}
    \le \frac{\varepsilon}{T+1}.
$$
- **否例**：因各子项与合法时钟空间 $\mathcal{S}_{\mathrm{clk}}=\operatorname{ker}(H_{\mathrm{clock}})$ 块对角化（非合法时钟态能量至少 $1$），仅需在 $\mathcal{S}_{\mathrm{clk}}$ 上界定 $\lambda_{\min}(H)$。施加酉基变换 $W\coloneqq\sum_{t=0}^T (U_t\cdots U_1)\otimes\ket{\hat{t}}\bra{\hat{t}}$ 把动态演化拉直：变换后 $W^\dagger H_{\mathrm{prop}} W = I_{\mathrm{work}}\otimes \frac{1}{2}L_{P_{T+1}}$，其中 $L_{P_{T+1}}$ 是 $(T+1)$-顶点路径图的 Laplacian 矩阵（第 6 章），其零能核为均匀时钟叠加态，最小非零特征值为 $\gamma_{\mathrm{prop}} = 1 - \cos\!\bigl(\frac{\pi}{T+1}\bigr) = \Omega(1/T^2)$。另一方面，将 $A\coloneqq W^\dagger H_{\mathrm{prop}} W$ 与 $B\coloneqq W^\dagger(H_{\mathrm{in}}+H_{\mathrm{out}})W$ 配对：若 $x\notin L$（对一切见证接受概率 $\le\varepsilon$），则任何满足 $A\ket{\phi}=0$ 的单位态（即某个完整历史态的拉直像）在 $t=0$ 与 $t=T$ 两端不可能同时使初态合法且终态高概率接受。记初态合法子空间及拉直后接受子空间的投影为 $P,Q$，则 $\|QP\|\le\sqrt{\varepsilon}$，故 $\|P+Q\|\le1+\sqrt{\varepsilon}$。在均匀时钟态上，初末两端投到各自允许子空间之外的总概率至少为 $(2-\|P+Q\|)/(T+1)$，故 $\operatorname{ker}(A)$ 与 $\operatorname{ker}(B)$ 之间有角度下界 $\sin^2\theta \ge \frac{1-\sqrt{\varepsilon}}{T+1}$。应用 **Kitaev 几何引理**（对两正半定算子 $A,B\succeq 0$，若其非零特征值均 $\ge\gamma$ 且核空间夹角为 $\theta$，则 $\lambda_{\min}(A+B)\ge 2\gamma\sin^2(\theta/2)$），立得

$$
\lambda_{\min}(H) \ge \Omega\!\left(\frac{1}{T^3}\right).
$$

取放大误差 $\varepsilon \ll 1/T^2$，设 $a\coloneqq \frac{\varepsilon}{T+1}$、$b\coloneqq c_0/T^3$，即得多项式倒数级谱间隙 $b-a = \Omega(1/T^3)$，完成 $5$-LH 的 $\mathsf{QMA}$-完全性归约。 $\blacksquare$

## 15.3 不可克隆、Knill–Laflamme 条件与稳定子量子纠错

经典纠错的起点是冗余复制 $0\mapsto 000, 1\mapsto 111$。在量子世界，量子力学的线性性首先排除了通用复制操作。

> [!IMPORTANT] 定理 15.18（量子不可克隆定理）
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
> 绕过不可克隆定理的方法是将逻辑叠加态编码为*纠缠态*而非直积克隆，例如 $3$ 比特重复码 $\alpha\ket{0}+\beta\ket{1}\mapsto \alpha\ket{000}+\beta\ket{111}$。测量相邻位奇偶算子 $Z_1 Z_2, Z_2 Z_3$ 可无损定位任意单个比特翻转 $X_j$（因 $X_j$ 仅与包含 $j$ 的 $Z$ 检查反对易，测量并不读出 $\alpha,\beta$）。然而一旦发生单个**相位翻转** $Z_1$，编码态变为 $\alpha\ket{000}-\beta\ket{111}$；由于 $Z_1$ 与 $Z_1 Z_2, Z_2 Z_3$ 全部对易，两项奇偶症状均保持 $+1,+1$，无法被检测到，从而直接导致逻辑错误。由此可见，一般量子纠错码必须同时侦测并纠正 $X$（比特）与 $Z$（相位）两类共轭误差；而一旦能纠正 Pauli 基 $\{I,X,Y,Z\}$，线性性自动保证可纠正任意连续单比特旋转与退相干信道。

量子纠错的核心刻画由 Knill–Laflamme 充要条件精确给出：错误必须把码空间等距映入相互正交（或可对角化重整）的误差子空间，且误差测量绝不泄露任何逻辑态信息。

> [!IMPORTANT] 定理 15.19（Knill–Laflamme 量子纠错充要条件）
> 设码空间 $\mathcal{C}\subseteq\mathcal{H}$ 的正交投影算子为 $P_{\mathcal{C}}$，噪声信道的 Kraus 误差算子集合为 $\mathcal{E}=\{E_a\}$。则存在 CPTP 修复信道 $\mathcal{R}$ 使对一切支集在 $\mathcal{C}$ 上的态 $\rho$ 均有 $(\mathcal{R}\circ\mathcal{E})(\rho)=\rho$，当且仅当存在与逻辑态无关的 Hermitian 矩阵 $(c_{ab})$，满足
>
> $$
> P_{\mathcal{C}} E_a^\dagger E_b P_{\mathcal{C}} = c_{ab}\, P_{\mathcal{C}},
>   \qquad \forall a,b. \tag{15.6}
> $$

**证明.** *充分性（$\Leftarrow$）*：对 Hermitian 矩阵 $c=(c_{ab})$ 作谱分解 $u c u^\dagger = \mathrm{diag}(d_k)$（$u$ 为酉阵，$d_k\in{\mathbb{R}}$），定义线性重组误差算子 $F_k \coloneqq \sum_a u_{ka}^* E_a$。代入 (15.6) 得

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

即不同 $F_k$ 将 $\mathcal{C}$ 映入两两正交的子空间。令 $R_k \coloneqq U_k^\dagger P_k$（对 $d_k>0$），并补充残余投影 $R_0 \coloneqq I - \sum_{d_k>0} P_k$，易验 $\sum R_k^\dagger R_k = I$ 构成合法 CPTP 修复信道 $\mathcal{R}$。因为 $R_k F_\ell P_{\mathcal{C}} = \delta_{k\ell}\sqrt{d_k}\, P_{\mathcal{C}}$ 且 $R_0 F_\ell P_{\mathcal{C}} = 0$，对任意 $\rho=P_{\mathcal{C}}\rho P_{\mathcal{C}}$ 及 $\mathcal{E}(\rho)=\sum_k F_k\rho F_k^\dagger$，立得 $\mathcal{R}(\mathcal{E}(\rho))=\bigl(\sum_k d_k\bigr)\rho=\rho$（由保迹性），无损还原一切逻辑态。

*必要性（$\Rightarrow$）*：设存在 CPTP 修复信道 $\mathcal{R}(\sigma)=\sum_r R_r\sigma R_r^\dagger$ 使 $\sum_{r,a} R_r E_a\rho E_a^\dagger R_r^\dagger = \kappa\rho$（保迹性给出 $\kappa=1$）对所有支集在 $\mathcal{C}$ 上的态成立。特别地，任取纯态 $\ket{\psi}\in\mathcal{C}$，每个 Kraus 分支 $R_r E_a\ket{\psi}$ 必与 $\ket{\psi}$ 共线（否则正半定和的秩将 $>1$），即存在复标量 $\alpha_{ra}$ 使 $R_r E_a P_{\mathcal{C}} = \alpha_{ra} P_{\mathcal{C}}$（线性性保证 $\alpha_{ra}$ 与 $\ket{\psi}$ 无关）。利用完备性 $\sum_r R_r^\dagger R_r = I$，得

$$
P_{\mathcal{C}} E_a^\dagger E_b P_{\mathcal{C}}
  = \sum_r P_{\mathcal{C}} E_a^\dagger R_r^\dagger R_r E_b P_{\mathcal{C}}
  = \Bigl(\sum_r \alpha_{ra}^* \alpha_{rb}\Bigr) P_{\mathcal{C}}
  \eqqcolon c_{ab}\, P_{\mathcal{C}},
$$

显然矩阵 $c_{ab}=\sum_r \alpha_{ra}^*\alpha_{rb}$ Hermitian 且与逻辑态无关。 $\blacksquare$

将 Knill–Laflamme 条件群论化，便得到量子纠错最具系统性的代数架构——稳定子形式化。

> [!NOTE] 定义 15.20（Pauli 群与稳定子码）
> $n$ 量子比特**Pauli 群** $\mathcal{P}_n$ 由所有形如 $i^c P_1\otimes\cdots\otimes P_n$（$c\in\{0,1,2,3\}, P_j\in\{I,X,Y,Z\}$）的算子构成，任意两元要么对易要么反对易。取不包含 $-I$ 的阿贝尔子群 $\mathcal{S}=\langle g_1,\dots,g_r\rangle\le\mathcal{P}_n$（$r$ 个独立生成元），定义**稳定子码空间**为它们的共同 $+1$ 本征空间：
>
> $$
> \mathcal{C}(\mathcal{S}) \coloneqq \bigl\{\ket{\psi}\in({\mathbb{C}}^2)^{\otimes n} : g\ket{\psi}=\ket{\psi},\ \forall g\in\mathcal{S}\bigr\}.
> $$
>
> 码空间投影算子可写为 $P_{\mathcal{C}}=\frac{1}{2^r}\prod_{j=1}^r(I+g_j)=\frac{1}{2^r}\sum_{g\in\mathcal{S}} g$。由于 $-I\notin\mathcal{S}$ 且 $(\pm iI)^2=-I$，稳定子群 $\mathcal{S}$ 不含任何非平凡标量阵 $-I,\pm iI$，因此除单位元 $I$ 外，$\mathcal{S}$ 中每个元素都至少含有一个取自 $\{X,Y,Z\}$ 的无迹张量因子，其迹必为 $0$；对 $P_{\mathcal{C}}$ 取迹立得 $\dim\mathcal{C}(\mathcal{S})=\operatorname{Tr}(P_{\mathcal{C}})=2^{n-r}$，可编码 $k\coloneqq n-r$ 个逻辑量子比特。记 $\mathcal{S}$ 在 $\mathcal{P}_n$ 中的中心化子为 $N(\mathcal{S})$，令 $\langle iI\rangle\mathcal{S}\coloneqq\{\pm 1,\pm i\}\mathcal{S}$；当 $k\ge 1$ 时码距定义为 $d\coloneqq\min\{\mathrm{wt}(E) : E\in N(\mathcal{S})\setminus\langle iI\rangle\mathcal{S}\}$（记作 $[[n,k,d]]$ 码）。若 Pauli 误差 $E$ 与某个生成元 $g_j$ 反对易，则 $g_j(E\ket{\psi})=-E\ket{\psi}$；测量全部生成元所得症状向量 $(s_1,\dots,s_r)\in\mathbb{F}_2^r$ 不坍缩逻辑态，并唯一确定误差在 $\mathcal{P}_n/N(\mathcal{S})$ 中的陪集。在非退化可纠误差集内，不同误差对应互异症状；在退化码中，相差稳定子因子的不同误差共享同一症状且对码空间作用等价，在可纠误差集内选取相同症状的任一代表元，施加其逆即可修复，但若误差权重越界，则可能与相差非平凡逻辑算子的另一误差产生相同症状而引发误纠。

> [!IMPORTANT] 命题 15.21（稳定子码的 Knill–Laflamme 纠错判准）
> 设 $\mathcal{C}(\mathcal{S})$ 为稳定子码，$\mathcal{E}\subseteq\mathcal{P}_n$ 为一组 Pauli 误差。若对一切 $E_a, E_b\in\mathcal{E}$ 均满足
>
> $$
> E_a^\dagger E_b \notin N(\mathcal{S})\setminus\langle iI\rangle\mathcal{S}
> $$
>
> （即 $E_a^\dagger E_b\in\langle iI\rangle\mathcal{S}$，或与某个 $g\in\mathcal{S}$ 反对易），则 $\mathcal{C}(\mathcal{S})$ 可精确纠正 $\mathrm{span}(\mathcal{E})$ 中的任意误差信道。特别地，$[[n,k,d]]$ 码可纠正任意权重不超过 $t=\lfloor(d-1)/2\rfloor$ 的量子错误。

**证明.** 任取 $E_a, E_b\in\mathcal{E}$ 并记 $F\coloneqq E_a^\dagger E_b\in\mathcal{P}_n$，检验定理 15.19 的条件 (15.6)：

- 若 $F\in\langle iI\rangle\mathcal{S}$，则在码空间 $\mathcal{C}(\mathcal{S})$ 上 $F$ 恒作用为标量 $c_{ab}I$（$c_{ab}\in\{\pm 1,\pm i\}$），故 $P_{\mathcal{C}} F P_{\mathcal{C}} = c_{ab} P_{\mathcal{C}}$；
- 若存在 $g\in\mathcal{S}$ 与 $F$ 反对易（$Fg=-gF$），利用 $g P_{\mathcal{C}} = P_{\mathcal{C}} g = P_{\mathcal{C}}$ 得

$$
P_{\mathcal{C}} F P_{\mathcal{C}}
    = P_{\mathcal{C}} F g P_{\mathcal{C}}
    = - P_{\mathcal{C}} g F P_{\mathcal{C}}
    = - P_{\mathcal{C}} F P_{\mathcal{C}},
$$

  迫使 $P_{\mathcal{C}} F P_{\mathcal{C}} = 0$（即 $c_{ab}=0$）。

两种情形皆满足 Knill–Laflamme 条件，且对任意权重 $\le t$ 的 $E_a,E_b$ 有 $\mathrm{wt}(E_a^\dagger E_b)\le 2t < d$，由码距定义绝不落入 $N(\mathcal{S})\setminus\langle iI\rangle\mathcal{S}$。 $\blacksquare$

稳定子量子纠错的完整信息流可概括为如下交换图：

![矢量示意图](./figures/tikz-c79b269a6c.svg)

#### 例 15.22（Steane {$[[7,1,3）

]$} 码与拓扑表面码]

1. **Steane $[[7,1,3]]$ CSS 码**：取经典 $[7,4,3]$ 二元 Hamming 码的 $3\times 7$ 校验矩阵 $H$（第 $j$ 列恰为编号 $j\in\{1,\dots,7\}$ 的 $3$ 位二进制展开，三行支集依次为 $\{1,3,5,7\}$、$\{2,3,6,7\}$、$\{4,5,6,7\}$）。每行分别导出一个 $X$-稳定子与一个 $Z$-稳定子，共 $r=6$ 个独立生成元：

$$
\begin{aligned}
g_1^X &= X_1 X_3 X_5 X_7, & g_2^X &= X_2 X_3 X_6 X_7, & g_3^X &= X_4 X_5 X_6 X_7, \\
    g_1^Z &= Z_1 Z_3 Z_5 Z_7, & g_2^Z &= Z_2 Z_3 Z_6 Z_7, & g_3^Z &= Z_4 Z_5 Z_6 Z_7.
\end{aligned}
$$

  由于 $H$ 满足自正交条件 $HH^\top=0\pmod 2$（同行重合 $4$ 位、异行重合 $2$ 位），任意 $g_a^X$ 与 $g_b^Z$ 均对易，编码 $k=7-6=1$ 个逻辑比特（逻辑算子 $\overline{X}=X^{\otimes 7},\ \overline{Z}=Z^{\otimes 7}$ 亦等价于权 $3$ 算子 $X_1 X_2 X_3, Z_1 Z_2 Z_3$，故码距 $d=3$）。单个比特翻转 $X_j$ 在三项 $Z$-稳定子中读出的症状恰是编号 $j$ 的二进制表示；单个相位翻转 $Z_j$ 在三项 $X$-稳定子中读出 $j$；而 $Y_j=i X_j Z_j$ 在两组症状中同时读出 $j$。全部 $1+21=22$ 种无错与单比特 Pauli 误差症状两两互异，可精确纠正任意单比特错误。
2. **环面码与平面表面码**：在 $L\times L$ 环面方格网的 $2L^2$ 条边上放置物理量子比特，对每个顶点 $v$ 定义星形稳定子 $A_v\coloneqq\prod_{e\ni v} X_e$（权 $4$），对每个面 $p$ 定义面片稳定子 $B_p\coloneqq\prod_{e\in\partial p} Z_e$（权 $4$）。任意星形与面片共享 $0$ 条或 $2$ 条边，故全体稳定子两两对易且*严格几何局域*。恒等约束 $\prod_v A_v = \prod_p B_p = I$ 使独立生成元数为 $r=2L^2-2$，编码 $k=2$ 个逻辑比特；逻辑算子对应环面两条非平凡同调圈（卷五第 10 章），最小权即码距 $d=L$，构成参数 $[[2L^2, 2, L]]$ 的拓扑稳定子码（剪开边界即得平面 $[[L^2+(L-1)^2, 1, L]]$ 表面码）。

稳定子形式化不仅支撑了量子纠错码构造，还从反面给出了一类能被经典计算机高效模拟的量子线路，进而指明容错通用量子计算必须跨越的代数与物理门槛。

> [!IMPORTANT] 定理 15.23（Gottesman–Knill 定理）
> 定义 $n$ 比特**Clifford 群**（Clifford group）$\mathcal{C}_n \coloneqq \{U\in\mathrm{U}(2^n) : U\mathcal{P}_n U^\dagger = \mathcal{P}_n\}$ 为 Pauli 群在酉群中的正规化子；在模去不可观测的整体相位中心 $\mathrm{U}(1)\cdot I = \{e^{i\theta}I : \theta\in{\mathbb{R}}\}$ 之后，商群 $\mathcal{C}_n/\mathrm{U}(1)$ 恰由有限基本门集 $\{H, S=\mathrm{diag}(1,i), \mathrm{CNOT}\}$ 生成。则任何仅由计算基初态 $\ket{0}^{\otimes n}$、基本 Clifford 门、计算基测量以及依赖测量结果的经典条件控制（操作总数为 $T\ge 1$）构成的量子线路，均可在经典计算机上以 $O(n^2 T)$ 多项式时间精确模拟（精确按量子分布采样全部测量输出）。

**证明.** 采用海森堡绘景下的**稳定子表**（stabilizer tableau）追踪。纯态 $\ket{\psi}$ 若唯一由 $n$ 个对易独立 Pauli 生成元 $\mathcal{S}=\langle g_1,\dots,g_n\rangle$ 稳定，则无需记录 $2^n$ 个复振幅，只需把每个生成元 $g_j = (-1)^{r_j} i^{\alpha}\bigotimes_{q=1}^n X_q^{x_{j,q}} Z_q^{z_{j,q}}$（其中 $\alpha=\sum_{q=1}^n x_{j,q} z_{j,q}\bmod 2$ 由 $g_j^2=I$ 唯一确定）存为 $2n+1$ 比特行向量 $(x_{j,1},\dots,x_{j,n},\, z_{j,1},\dots,z_{j,n},\, r_j)\in\mathbb{F}_2^{2n+1}$，全表仅占 $n(2n+1)=O(n^2)$ 比特。

1. **初始化**：$\ket{0}^{\otimes n}$ 唯一由 $g_j = Z_j$（$j=1,\dots,n$）稳定，建表耗时 $O(n^2)$。
2. **Clifford 门更新**：态演化 $\ket{\psi}\mapsto U\ket{\psi}$ 等价于将稳定子生成元共轭更新为 $g_j\mapsto U g_j U^\dagger$。因 $U\in\mathcal{C}_n$，每个基本门将单/双比特 Pauli 算子映为单个 Pauli 串：$H: X\leftrightarrow Z$；$S: X\mapsto Y,\ Z\mapsto Z$；$\mathrm{CNOT}_{a\to b}: X_a\mapsto X_a X_b,\ Z_b\mapsto Z_a Z_b$（其余 $Z_a, X_b$ 不变）。对全部 $n$ 行逐行作常数次 $\mathbb{F}_2$ 异或与相位位更新，单门耗时仅 $O(n)$。
3. **测量第 $q$ 位算子 $Z_q$**：扫描全部 $n$ 行检查 $g_j$ 是否与 $Z_q$ 反对易（即 $x_{j,q}=1$ 否）。

- *情形 A（存在反对易生成元）*：取首个满足 $x_{p,q}=1$ 的行 $g_p$，对所有其余满足 $x_{j,q}=1$ 的行令 $g_j\gets g_p g_j$（消去其他行的反对易性，不改变群 $\mathcal{S}$）。因 $g_p Z_q = -Z_q g_p$，算子 $g_p$ 将 $Z_q$ 的 $+1$ 与 $-1$ 本征空间等距互换，迫使 $\bra{\psi}Z_q\ket{\psi} = \bra{\psi}g_p^\dagger Z_q g_p\ket{\psi} = -\bra{\psi}Z_q\ket{\psi} = 0$，故测量结果严格以 $(\tfrac12, \tfrac12)$ 均匀随机产生。经典掷币采样结果 $s\in\{+1,-1\}$ 后，将第 $p$ 行替换为 $s Z_q$ 即可精确描述坍缩后新稳定子群，耗时 $O(n^2)$。
- *情形 B（全部生成元与 $Z_q$ 对易）*：此时 $Z_q$ 或 $-Z_q$ 必属于 $\mathcal{S}$，测量结果为确定性。在 $\mathbb{F}_2$ 表格上求线性组合使乘积等于 $\pm Z_q$（借助对偶去稳定子表可在 $O(n^2)$ 内算出符号），直接输出确定结果而不改表。

综上，总经典模拟时间为 $O(n^2 T)$。该定理揭示出：即使线路高度纠缠（如制备 Bell 态、GHZ 态与 Steane 编码），仅靠 Clifford 门也绝不可能产生超越 $\mathsf{BPP}$ 的量子计算优势，必须引入非 Clifford 门（如 $T=\mathrm{diag}(1, e^{i\pi/4})$）方能达到量子通用性。 $\blacksquare$

将编码态上的纠错与逻辑门操作同时置于含噪物理器件下执行，构成**容错量子计算**（fault-tolerant quantum computation）的核心挑战，其理论基石概括为以下三条原则。

> [!IMPORTANT] 命题 15.24（横截逻辑门、Eastin–Knill 不可行定理与容错阈值定理）
> 1. **横截门与错误隔离**：若作用于 $m$ 个物理码块的逻辑门 $\overline{U}$ 可分解为仅跨码块对应位置并行执行的张量积 $\bigotimes_{j=1}^n U_j$（同码块内部无跨比特耦合），称 $\overline{U}$ 为**横截门**（transversal gate）。横截门保证了单次物理门故障至多在每个码块内引入 $1$ 个物理错误，从而杜绝错误雪崩扩散（例如 Steane $[[7,1,3]]$ 码天然支持全部 Clifford 门 $\{H, S, \mathrm{CNOT}\}$ 的横截实现）。
> 2. **Eastin–Knill 不可行定理**：不存在任何能够检测任意单比特局域错误的量子纠错码，能仅凭横截逻辑门实现一个*通用*量子门集（本质在于保持码空间的局域横截酉群构成有限维紧李群，其单位连通分支的生成元均为单比特局域 Hermitian 算子之和，由纠错检测条件在码空间上恒退化为标量，故模去整体相位的有效逻辑横截群必为有限群，无法在 $\mathrm{SU}(2^k)$ 中稠密）。
> 3. **魔术态蒸馏与容错阈值定理**（Threshold Theorem）：为在容错架构下补全非 Clifford 门 $T$，标准方法是借助横截 Clifford 门将预先制备的辅助**魔术态**（magic state）$\ket{A}\coloneqq T\ket{+}=\frac{\ket{0}+e^{i\pi/4}\ket{1}}{\sqrt{2}}$ 经态注入线路转化为逻辑 $T$ 门；而含噪魔术态可通过 Bravyi–Kitaev 魔术态蒸馏协议（基于 $[[15,1,3]]$ Reed–Muller 量子码）将 $15$ 份错误率 $p$ 的输入态提纯为 $1$ 份错误率 $O(p^3)$ 的高纯魔术态。在独立局域随机故障模型下，对每一级能容忍一次低层故障的级联构造，若 $p_{\ell+1}\le c p_\ell^2$ 且 $p_0=p$，则 $p_{\mathrm{th}}=1/c$ 给出一个充分的**容错阈值**。当 $p<p_{\mathrm{th}}$ 时，迭代得
>
> $$
> p_L \le \frac{1}{c}(c p)^{2^L} \qquad (c \coloneqq p_{\mathrm{th}}^{-1}), \tag{15.7}
> $$
>
>   于是仅需 $L=O(\log\log(T/\varepsilon))$ 阶级联（或增大表面码码距 $d=O(\log(T/\varepsilon))$），即可以多对数时空开销 $O(\operatorname{polylog}(T/\varepsilon))$、总误差至多 $\varepsilon$ 容错运行任意规模 $T$ 的量子算法。

## 15.4 算法实现：Python 量子模拟器——Shor、Grover 与 Steane 纠错

本节以自包含 Python（NumPy）态矢量与密度矩阵模拟器同屏跑通本章四大核心验证：

1. **密度矩阵约化态与熵**：构造 Bell 态 $\ket{\Phi^+}$ 的密度矩阵，经偏迹求单方约化态 $\rho_A=I_2/2$，验证整体纯态熵 $S(\rho_{AB})=0$ 而约化态熵 $S(\rho_A)=1$ 比特；
2. **QFT 门分解 + 相位估计分解 $N=15$**：在 $4$ 比特计数寄存器（$Q=16$）与 $4$ 比特工作寄存器（总计 $8$ 量子比特，$256$ 维态矢量）上，对 $a=7\bmod 15$ 逐门实现受控模乘与命题 15.10 的逆 $\mathrm{QFT}_{16}^\dagger$ 线路，通过连分数精确提取阶 $r=4$ 并输出因子 $\gcd(7^2\pm 1, 15)=(3,5)$；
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
    # 在高 m 比特辅助寄存器上执行逆 QFT 线路(命题 16.10)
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
> 1. **与范畴、代数、拓扑的跨卷共鸣**：量子复合系统与偏迹是卷一第 12 章张量积与对偶在物理中的体现；QFT 的 $O(m^2)$ 线路分解与第 16 章的经典快速 Fourier 变换（FFT/NTT）同源；Steane 码根植于第 17 章的对偶经典线性编码，而环面码与表面码则把卷五第 10 章的 ${\mathbb{Z}}_2$-同调群与非平凡闭圈直接转化为容错量子存储器。
> 2. **与经典复杂度类的边界关系**：本章确立了 $\mathsf{BPP}\subseteq\mathsf{BQP}\subseteq\mathsf{P}^{\sharpP}\subseteq\mathsf{PSPACE}$ 的宏观坐标，将第 13 章的积和式计数与第 14 章的概率交互验证纳入同一张计算能力光谱；而 Shor 算法对大整数分解与离散对数的多项式时间求解，直接推动了第 19 章的抗量子格密码体系的发展。

## 本章习题

1. **15.1** **[基础]**  证明 Grover 扩散算子 $D=2\ket{s}\bra{s}-I$ 既是 Hermitian 算子又是自逆酉算子（$D^\dagger=D$ 且 $D^2=I$）；进而对 $N=4, M=1$ 算出 $k=1$ 与 $k=2$ 次 Grover 迭代后的成功概率，说明过度旋转为何使成功率回落。
2. **15.2** **[基础]**  计算两量子比特纯态 $\ket{\psi_p}=\sqrt{p}\ket{00}+\sqrt{1-p}\ket{11}$（$p\in[0,1]$）的单方约化密度矩阵 $\rho_A=\operatorname{Tr}_B(\ket{\psi_p}\bra{\psi_p})$ 及其 von Neumann 熵 $S(\rho_A)$，验证 $S(\rho_A)$ 在 $p\in\{0,1\}$（可分直积态）处为 $0$ 而在 $p=\tfrac12$（Bell 态）处达到极大值 $1$ 比特。
3. **15.3** **[进阶]**  证明 $3$ 量子比特相位翻转码 $\ket{0_L}=\ket{+++},\ \ket{1_L}=\ket{---}$（稳定子生成元 $X_1 X_2, X_2 X_3$）可定位并纠正任意单比特 $Z_j$ 误差；由此说明将 $3$ 比特相位码与 $3$ 比特比特翻转码级联如何得到 Shor $[[9,1,3]]$ 码，写出其全部 $8$ 个独立稳定子生成元并验证它们两两对易。
4. **15.4** **[进阶]**  结合定理 15.11 中的连分数恢复机制，证明若两有理数 $y/Q$ 与既约分数 $s/r$ 满足 $|y/Q-s/r|<\frac{1}{2r^2}$，则 $s/r$ 必为 $y/Q$ 连分数展开的某个渐近分数（可提示用反证法考察连续两渐近分数之间的夹逼界）；并结合 $s/r=2/6$ 说明为何单次抽样可能仅输出 $r$ 的真因子，以及如何通过多次独立运行取最小公倍数恢复真阶 $r$。
5. **15.5** **[挑战]**  证明非退化 $[[n,k,2t+1]]$ 量子纠错码（所有权 $\le t$ 的 Pauli 误差映入两两正交子空间）必满足**量子 Hamming 界**

$$
\sum_{j=0}^{t} 3^j \binom{n}{j} \le 2^{n-k},
$$

  由此验证非退化 $[[n,1,3]]$ 码必满足 $n\ge 5$；再结合定理 15.18（不可克隆定理）与定理 15.19 证明：即便允许退化码，编码 $k=1$ 个逻辑比特且纠正任意单比特错误（$t=1$）时物理量子比特数的绝对下界仍是 $n\ge 5$，即 Laflamme $[[5,1,3]]$ 完美量子码达到紧界。
6. **15.6** **[编程]**  编写自包含 Python（NumPy）程序完成两项数值验证：(a) 在例 15.5 的含噪 Werner 态 $\rho_v$ 上，先穷举全部 $16$ 种经典确定性 CHSH 策略验证最大经典胜率为 $0.75$，再用密度矩阵迹公式计算 $v\in\{0, 0.7, 1/\sqrt{2}, 0.8, 1\}$ 的量子胜率，确认其在 $v=1/\sqrt{2}$ 处精确跨过经典界；(b) 在 $N=4$ 维空间上模拟含 $M=2$ 个标记目标的 Grover 迭代，核对 $k=1$ 步后总命中概率仍保持 $0.5$，并从旋转角 $\theta=\pi/4$ 给出几何解释。
