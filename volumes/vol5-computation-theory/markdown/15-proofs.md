# 第 15 章 随机复杂度、交互证明与 PCP 定理

> [!TIP] 从掷币算法到交互盘问与局部可检验证明
> 经典证明是静态且确定性的：验证者逐行核查整篇证明，拒绝任何失误。一旦向计算与证明引入**随机性**与**交互性**，复杂度理论的格局随之在三个方向上发生重要拓展：
>
> 1. **随机计算与去随机化**：允许算法掷硬币并容忍有界错误，催生了 $\mathsf{BPP},\mathsf{RP},\mathsf{ZPP},\mathsf{RL}$。借助独立重复或扩图随机游走，错误率可被指数压低；反过来，Adleman、Sipser–G\'acs–Lautemann 与 Nisan–Wigderson 证明了随机性并不像直觉那样凌驾于非一致性电路、多项式层级或计算困难性之上。
> 2. **交互式证明与代数压缩**：若允许验证者向计算无界的证明者提出随机挑战，验证者无需遍历指数空间即可核查全局断言。核心工具是有限域上的**和校验（Sum-Check）协议**；辅以线性化降次算子控制多项式次数增长，Shamir 定理证明了交互证明类 $\mathsf{IP}$ 恰好等于整个多项式空间类 $\mathsf{PSPACE}$。
> 3. **局部抽查与不可近似性**：PCP 定理将交互式盘问固化回静态证明——只需对数个随机比特并抽读证明中常数个比特，便可对所有 $\mathsf{NP}$ 命题实现常数可靠性间隙。借助长码与布尔 Fourier 分析，Hå{}stad 的 3-比特线性测试将这一视角推至极限，证明对 $\mathsf{Max\text{-}3SAT}$ 实现优于 $7/8+\varepsilon$ 的近似已是 $\mathsf{NP}$-困难。

## 15.1 $\mathsf{BPP},\mathsf{RP},\mathsf{ZPP},\mathsf{RL}$、误差放大与去随机化

将随机比特显式视作确定性机器的第二输入带 $r\in\{0,1\}^{p(|x|)}$，可精确界定各类概率复杂度类。

> [!NOTE] 定义 15.1（概率时间与概率空间复杂度类）
> 设 $M(x,r)$ 为最坏情形多项式时间确定性图灵机，对长 $n=|x|$ 的输入使用 $m=p(n)$ 个均匀独立随机比特 $r\in\{0,1\}^m$：
>
> 1. **双侧有界误差 $\mathsf{BPP}$**：$L\in\mathsf{BPP}$ 当且仅当对一切 $x$，若 $x\in L$ 则 $\mathbb{P}_r[M(x,r)=1]\ge \tfrac23$，若 $x\notin L$ 则 $\mathbb{P}_r[M(x,r)=1]\le \tfrac13$。
> 2. **单侧误差 $\mathsf{RP}$ 与 $\mathsf{coRP}$**：$L\in\mathsf{RP}$ 当且仅当 $x\in L\Rightarrow \mathbb{P}_r[M(x,r)=1]\ge \tfrac12$ 且 $x\notin L\Rightarrow \mathbb{P}_r[M(x,r)=1]=0$；定义 $\mathsf{coRP}\coloneqq\{L : \overline{L}\in\mathsf{RP}\}$。
> 3. **零误差期望多项式时间 $\mathsf{ZPP}$**：$L\in\mathsf{ZPP}$ 当且仅当存在输出值在 $\{0,1,\bot\}$ 中的多项式时间机器，永不输出错误答案且输出 $\bot$ 的概率至多 $\tfrac12$（等价于 $\mathsf{ZPP}=\mathsf{RP}\cap\mathsf{coRP}$）。
> 4. **随机对数空间 $\mathsf{RL}$**：工作带限长 $O(\log n)$、运行时间 $\operatorname{poly}(n)$ 且随机带*单向只读一次*的 $\mathsf{RP}$ 型机器所判定的语言类（显然 $\mathsf{L}\subseteq\mathsf{RL}\subseteq\mathsf{NL}$）。

常数阈值 $\tfrac23$ 与 $\tfrac13$ 在 $\mathsf{BPP}$ 定义中并无特殊性：只要是例与否例的接受概率存在多项式倒数级间隙，独立重复取多数即可将误判率指数压缩。

> [!IMPORTANT] 命题 15.2（Chernoff 多数决放大与扩图游走省币放大）
> 设语言 $L$ 由多项式时间随机算法 $M$ 以双侧错误率至多 $\tfrac13$（或一般地 $\tfrac12-\delta$，$\delta=1/\operatorname{poly}(n)$）判定，单次耗费 $r$ 个随机比特。
>
> 1. **独立多数决**：独立运行 $M$ 共 $k$ 次（消耗 $kr$ 个随机比特）并输出多数结果，则误判概率不超过 $e^{-2k\delta^2}$（当 $\delta=\tfrac16$ 时至多 $e^{-k/18}$）。
> 2. **扩图随机游走省币放大**：对常数错误率情形，先经 $O(1)$ 次独立重复将单次坏集密度压至 $\mu\le\tfrac{1}{100}$（单次耗费 $r'=O(r)$ 比特），再取 $\{0,1\}^{r'}$ 上可显式构造的常数度 $d$-正则谱扩图 $G$（归一化第二特征值 $\lambda\le\tfrac{1}{10}$，见第 6 章）。均匀选起点 $v_1\in\{0,1\}^{r'}$ 后在 $G$ 上走 $k-1$ 步随机游走得 $v_1,\dots,v_k$ 并取多数决，则总消耗仅 $r'+(k-1)\log_2 d = O(r+k)$ 个随机比特，而误判率仍指数衰减为 $2^{-\Omega(k)}$（具体至多 $(4/5)^{k/2}$；注：若改用扩图 Chernoff 界，甚至无需预放大即可直接以 $r+(k-1)\log_2 d$ 比特达成 $e^{-\Omega((1-\lambda)\delta^2 k)}$）。

**证明.** (1) 令示性随机变量 $X_i\in\{0,1\}$ 表示第 $i$ 次独立运行是否答错，则 $\mathbb{E}[X_i]\le \tfrac12-\delta$。多数决出错蕴含 $\frac1k\sum_{i=1}^k X_i \ge \tfrac12 \ge \mathbb{E}[\bar{X}]+\delta$。由卷六·第 15 章的 Hoeffding 界（另见卷二·第 20 章鞅差版）直接得 $\mathbb{P}[\bar{X}-\mathbb{E}[\bar{X}]\ge \delta]\le e^{-2k\delta^2}$；取 $\delta=\tfrac16$ 即得 $e^{-k/18}$。
(2) 对预放大后的随机算法（耗费 $r'=O(r)$ 比特），记坏顶点集 $B\subseteq\{0,1\}^{r'}$，令 $\mu\coloneqq|B|/2^{r'}\le\tfrac{1}{100}$，设 $P_B$ 为落在 $B$ 上的坐标正交投影。由第 6 章，扩图归一化转移矩阵分解为 $\widehat{A}=\mathbf{1}\mathbf{1}^\top/2^{r'}+E$（$\|E\|_2\le\lambda\le\tfrac{1}{10}$），得 $\|P_B\widehat{A}P_B\|_2\le \mu+\lambda$，且由 $\|P_B(\mathbf{1}\mathbf{1}^\top/2^{r'})\|_2=\sqrt{\mu}$ 得 $\|P_B\widehat{A}\|_2\le \sqrt{\mu}+\lambda\le\tfrac15$。对给定子集 $S\subseteq[k]$（$|S|\ge k/2$），令 $M_t=P_B$（$t\in S$）或 $I$（$t\notin S$），从均匀分布 $u=2^{-r'}\mathbf{1}$ 出发在 $S$ 各步皆命中 $B$ 的概率为 $\mathbf{1}^\top M_k\widehat{A}\cdots\widehat{A}M_1 u$，由 $\|\widehat{A}\|_2=1$、$\|P_B u\|_2=\sqrt{\mu}\cdot 2^{-r'/2}$ 与 Cauchy–Schwarz 递推即得上界 $(\sqrt{\mu}+\lambda)^{|S|}\le 5^{-|S|}$；对全部至多 $2^k$ 个满足 $|S|\ge k/2$ 的子集求和，立得误判率至多 $2^k(1/5)^{k/2}=(4/5)^{k/2}=2^{-\Omega(k)}$，且总随机比特仅从 $kr$ 降为 $O(r+k)$。 $\blacksquare$

利用误差放大将误判率压至输入总数 $2^n$ 的倒数以下，只需概率法的一次并集界便可消除随机性，代价是退化为非一致多项式规模电路。

> [!IMPORTANT] 定理 15.3（Adleman 定理）
> 任何双侧有界误差随机多项式时间语言皆拥有多项式规模非一致布尔电路：
>
> $$
> \mathsf{BPP} \subseteq \mathsf{P}/\mathsf{poly}.
> $$

**证明.** 设 $L\in\mathsf{BPP}$。由命题 15.2(1)，对输入长度 $n$ 取 $k=\lceil 18(n+1)\ln 2\rceil = O(n)$ 次独立重复，可得多项式时间机器 $M'(x,r)$（使用 $m=\operatorname{poly}(n)$ 个随机比特），使对每个 $x\in\{0,1\}^n$ 均有

$$
\mathbb{P}_{r\sim U_m}\bigl[M'(x,r) \neq L(x)\bigr] < 2^{-(n+1)}.
$$

称随机串 $r\in\{0,1\}^m$ 对输入 $x$ 是*坏的*，若 $M'(x,r)\neq L(x)$。对每个固定 $x$，坏随机串个数严格少于 $2^m\cdot 2^{-(n+1)}$。由并集界，对*至少一个* $x\in\{0,1\}^n$ 变坏的随机串总数至多为

$$
\sum_{x\in\{0,1\}^n} \bigl|\{r : M'(x,r)\neq L(x)\}\bigr|
  < 2^n \cdot 2^{m-n-1} = \frac{2^m}{2} < 2^m.
$$

因此必然存在至少一个通用好随机串 $r_0\in\{0,1\}^m$，使得对*所有* $x\in\{0,1\}^n$ 均成立 $M'(x,r_0)=L(x)$。将 $r_0$ 作为长 $\operatorname{poly}(n)$ 的非一致建议串硬编码进模拟 $M'$ 的多项式规模布尔电路 $C_n$，即得 $C_n(x)=L(x)$ 对一切 $x\in\{0,1\}^n$ 成立。 $\blacksquare$

更进一步，无需非一致建议串，仅借助多项式层级的两层交替量词即可确定性捕获 $\mathsf{BPP}$。其几何直觉直观清晰：接受随机串集合在是例时几乎填满超立方体 $\{0,1\}^m$（只需少量平移即可完全覆盖全空间），而在否例时极其稀疏（任何少量平移的并都不可能填满全空间）。

> [!IMPORTANT] 定理 15.4（Sipser–G\'acs–Lautemann 定理）
> 双侧有界误差类完全落入多项式层级第二层：
>
> $$
> \mathsf{BPP} \subseteq \Sigma_2^p \cap \Pi_2^p.
> $$

**证明.** 因 $\mathsf{BPP}$ 对补运算封闭，只需证明 $\mathsf{BPP}\subseteq\Sigma_2^p$（取补立得 $\mathsf{BPP}\subseteq\Pi_2^p$）。设 $L\in\mathsf{BPP}$，经命题 15.2(1) 放大后得到多项式时间确定性机器 $M(x,r)$，对长 $n$ 输入耗费 $m=\operatorname{poly}(n)$ 随机比特且满足：

$$
x\in L \implies |S_x| \ge (1 - 2^{-n})2^m,
  \qquad
  x\notin L \implies |S_x| \le 2^{-n} 2^m,
$$

其中 $S_x\coloneqq\{r\in\{0,1\}^m : M(x,r)=1\}$（不失一般性设 $n$ 充分大，使 $k\coloneqq\lfloor m/n\rfloor + 1$ 满足 $k < 2^n$，因 $m=\operatorname{poly}(n)$ 必对一切大 $n$ 成立，有限个小输入可查表处理）。

下面断言，对所有此类输入 $x\in\{0,1\}^n$，均成立如下 $\Sigma_2^p$ 等价刻画（$\oplus$ 为按位异或）：

$$
x\in L
  \iff
  \exists u_1,\dots,u_k\in\{0,1\}^m\ \forall r\in\{0,1\}^m,\
  \bigvee_{i=1}^{k} \bigl(M(x, r\oplus u_i) = 1\bigr). \tag{15.1}
$$

- **可靠性（$x\notin L$）**：此时 $|S_x|\le 2^{m-n}$。任取 $k$ 个平移向量 $u_1,\dots,u_k\in\{0,1\}^m$，每个平移集 $S_x\oplus u_i$ 的基数仍等于 $|S_x|$，故其并集满足

$$
\Bigl|\bigcup_{i=1}^{k} (S_x\oplus u_i)\Bigr|
    \le k|S_x| \le k\cdot 2^{m-n} < 2^n\cdot 2^{m-n} = 2^m.
$$

  由此总存在至少一个未被覆盖的 $r\in\{0,1\}^m$，使对全部 $i\in[k]$ 均有 $r\oplus u_i\notin S_x$，故 (15.1) 右端为假。
- **完备性（$x\in L$）**：此时 $|S_x|\ge (1-2^{-n})2^m$。独立均匀随机选取 $u_1,\dots,u_k\in\{0,1\}^m$。对任意固定 $r\in\{0,1\}^m$，由于按位异或为群平移，向量 $r\oplus u_1,\dots,r\oplus u_k$ 独立均匀分布于 $\{0,1\}^m$，从而 $r$ 漏网的概率满足

$$
\mathbb{P}\Bigl[\forall i\in[k],\ r\oplus u_i\notin S_x\Bigr]
    = \Bigl(1 - \frac{|S_x|}{2^m}\Bigr)^k
    \le 2^{-nk}.
$$

  对全部 $2^m$ 个 $r\in\{0,1\}^m$ 应用并集界，注意到 $nk = n(\lfloor m/n\rfloor+1) > m$（从而 $nk\ge m+1$），立得

$$
\mathbb{P}\Bigl[\exists r\in\{0,1\}^m\ \text{未被覆盖}\Bigr]
    \le 2^m \cdot 2^{-nk}
    \le 2^{-1} < 1.
$$

  由概率法，必存在一组平移 $u_1,\dots,u_k$ 使 $\bigcup_{i=1}^k(S_x\oplus u_i)=\{0,1\}^m$，即 (15.1) 右端为真。

由于 $k=\operatorname{poly}(n)$ 且 $M$ 运行多项式时间，(15.1) 直接给出 $L\in\Sigma_2^p$。 $\blacksquare$

若希望实现*确定性*去随机化（即证明 $\mathsf{BPP}=\mathsf{P}$），核心工具是把确定性计算中的**电路下界**转化为**伪随机生成器**（PRG）。

> [!NOTE] 定义 15.5（伪随机生成器与 Nisan–Wigderson 构造）
> 1. 称函数 $G:\{0,1\}^\ell\to\{0,1\}^m$（$\ell<m$）为对规模 $S$ 电路的**$\varepsilon$-伪随机生成器**，若对任意规模 $\le S$ 的布尔电路 $D:\{0,1\}^m\to\{0,1\}$ 均有
>
> $$
> \Bigl|\mathbb{P}_{z\sim U_\ell}\bigl[D(G(z))=1\bigr] - \mathbb{P}_{w\sim U_m}\bigl[D(w)=1\bigr]\Bigr| \le \varepsilon.
> $$
> 2. 称子集族 $\mathcal{I}=\{I_1,\dots,I_m\}$（每个 $I_j\subseteq[\ell]$）为**$(\ell, n, d)$-组合设计**，若对一切 $j$ 有 $|I_j|=n$，且对一切 $j\neq k$ 有 $|I_j\cap I_k|\le d$。给定布尔函数 $f:\{0,1\}^n\to\{0,1\}$，定义**Nisan–Wigderson 生成器**为
>
> $$
> \mathrm{NW}^f_{\mathcal{I}}(z)
>     \coloneqq \bigl(f(z|_{I_1}),\, f(z|_{I_2}),\, \dots,\, f(z|_{I_m})\bigr)\in\{0,1\}^m,
> $$
>
>   其中 $z|_{I_j}\in\{0,1\}^n$ 表示将种子 $z\in\{0,1\}^\ell$ 限制在坐标子集 $I_j$ 上。

一旦存在种子长度 $\ell=O(\log m)$、可在 $2^{O(\ell)}=\operatorname{poly}(m)$ 时间内求值的 $\tfrac16$-PRG 欺骗多项式规模电路，枚举全部 $2^\ell=\operatorname{poly}(n)$ 个种子并对 $M(x,G(z))$ 取多数决即直接推出 $\mathsf{BPP}=\mathsf{P}$。Nisan–Wigderson 定理展示了如何利用**混合论证**将低重叠组合设计与困难函数耦合起来。

> [!IMPORTANT] 定理 15.6（Nisan–Wigderson 困难性到随机性定理）
> 设 $\mathcal{I}=\{I_1,\dots,I_m\}$ 为 $(\ell,n,d)$-组合设计，布尔函数 $f:\{0,1\}^n\to\{0,1\}$ 满足：对任何规模不超过 $S + m\cdot (d+1)2^d$ 的电路 $B$，均有 $\mathbb{P}_{u\sim U_n}[B(u)=f(u)] < \tfrac12 + \frac{\varepsilon}{m}$。则 $\mathrm{NW}^f_{\mathcal{I}}$ 是对规模 $S$ 电路的 $\varepsilon$-伪随机生成器。
>
> 特别地，若存在函数族 $f\in\mathsf{E}\coloneqq\mathsf{DTIME}(2^{O(n)})$ 具有指数平均电路下界 $2^{\Omega(n)}$（结合 Impagliazzo–Wigderson 最坏到平均情形放大，仅需最坏电路下界 $2^{\Omega(n)}$），取 $n=\Theta(\log m)$、$d=\Theta(\log m)$、$\ell=O(n^2/d)=O(\log m)$，便得 $\mathsf{BPP}=\mathsf{P}$。

**证明.** 用反证法与**混合论证**（hybrid argument）。假设存在规模 $\le S$ 的判别电路 $D$ 使

$$
\mathbb{P}_{z\sim U_\ell}\bigl[D(\mathrm{NW}^f_{\mathcal{I}}(z))=1\bigr]
  - \mathbb{P}_{w\sim U_m}\bigl[D(w)=1\bigr] > \varepsilon
$$

（若差为负则对 $D$ 取反）。记 $R=(R_1,\dots,R_m)\coloneqq\mathrm{NW}^f_{\mathcal{I}}(Z)$（$Z\sim U_\ell$）并与独立均匀串 $W\sim U_m$ 构造 $m+1$ 个混合分布 $H_0,\dots,H_m$：

$$
H_i \coloneqq (R_1,\dots,R_i, W_{i+1},\dots,W_m), \qquad 0\le i\le m.
$$

由于 $H_0=W$ 且 $H_m=R$，伸缩求和给出 $\sum_{i=1}^m\bigl(\mathbb{P}[D(H_i)=1]-\mathbb{P}[D(H_{i-1})=1]\bigr) > \varepsilon$，故必存在某个下标 $i\in[m]$ 使 $\mathbb{P}[D(H_i)=1]-\mathbb{P}[D(H_{i-1})=1] > \varepsilon/m$。

按 Yao 预测引理构造预测器：给定前缀 $(R_1,\dots,R_{i-1})$，随机抽取后缀 $(W_i,\dots,W_m)$，若 $D(R_1,\dots,R_{i-1},W_i,\dots,W_m)=1$ 则输出 $W_i$，否则输出 $1\oplus W_i$。直接条件计算可知该预测器命中 $R_i$ 的概率恰好等于 $\tfrac12 + \bigl(\mathbb{P}[D(H_i)=1]-\mathbb{P}[D(H_{i-1})=1]\bigr) > \tfrac12 + \frac{\varepsilon}{m}$。由平均论证，可固定后缀比特 $w_i,\dots,w_m$ 以及种子在 $I_i$ 之外的全部坐标 $z_2 \coloneqq z|_{[\ell]\setminus I_i}$，得到仅以 $z_1\coloneqq z|_{I_i}\sim U_n$ 为输入的规模 $\le S$ 预测电路 $C$，满足

$$
\mathbb{P}_{z_1\sim U_n}\Bigl[C\bigl(f_1(z_1),\dots,f_{i-1}(z_1)\bigr) = f(z_1)\Bigr]
  > \frac{1}{2} + \frac{\varepsilon}{m},
$$

其中 $f_j(z_1) \coloneqq f(z_1|_{I_j\cap I_i}, z_2|_{I_j\setminus I_i})$。关键之处在于组合设计的低重叠性：对每个 $j < i$，由于 $|I_j\cap I_i|\le d$，函数 $f_j(z_1)$ 实际上至多依赖 $z_1$ 的 $d$ 个坐标，因而可用真值表直接编码为规模不超过 $(d+1)2^d$ 的小型布尔电路。将这 $i-1 < m$ 个小电路接入 $C$ 的输入端，便合成出总规模至多 $S + m(d+1)2^d$ 的电路 $B(z_1)$ 以超过 $\tfrac12+\frac{\varepsilon}{m}$ 的概率计算 $f(z_1)$，与假设矛盾。 $\blacksquare$

类似思想也可推广至对数空间类 $\mathsf{RL}$：由于 $\mathsf{RL}$ 的随机带单向只读一次，Nisan 伪随机生成器利用两两独立哈希递归构造出种子长度 $O(\log^2 n)$ 的对数空间 PRG，无条件推出 $\mathsf{RL}\subseteq\mathsf{DSPACE}(\log^2 n)$。

#### 例 15.7（多项式求值构造 $(\ell,n,d)$-组合设计）

如何显式构造定理 15.6 所需的低重叠设计？取素数 $q\ge n$，令全集为二维格点 $[\ell]\cong \mathbb{F}_q\times\mathbb{F}_q$（即 $\ell=q^2$）。对每个次数不超过 $d$ 的一元多项式 $p\in\mathbb{F}_q[t]$（共有 $q^{d+1}$ 个），定义其图像子集 $I_p \coloneqq \{(a, p(a)) : a\in\mathbb{F}_q\}$（截取前 $n$ 列即得大小 $n$ 的子集）。因为任意两个不同次数 $\le d$ 的多项式至多在 $d$ 个点处相交，必有 $|I_p\cap I_{p'}|\le d$。例如取 $q=7, n=7, d=2$，仅用 $\ell=49$ 位种子便可生出 $m=7^3=343$ 个两两重叠至多 $2$ 位的子集，将种子长度从 $343$ 压缩至 $49$，直观体现了有限域代数如何驱动组合设计与去随机化。

## 15.2 交互证明、和校验协议、Shamir 定理与 $\mathsf{MIP}/\mathsf{IOP}$

将静态 $\mathsf{NP}$ 见证升级为多项式轮次的多轮对话，同时赋予验证者掷硬币的权力，便得到交互式证明系统。

> [!NOTE] 定义 15.8（交互证明系统与 $\mathsf{IP}$ 类）
> 语言 $L$ 属于**交互证明类 $\mathsf{IP}$**，若存在概率多项式时间验证者 $V$ 与多轮对话协议（总轮数与消息长均为 $n=|x|$ 的多项式），记 $\langle P,V\rangle(x)$ 为交互结束时 $V$ 的输出，满足：
>
> 1. **完备性**（completeness）：若 $x\in L$，存在（计算能力无界的）诚实证明者 $P$ 使 $\mathbb{P}[\langle P,V\rangle(x)=1]\ge \tfrac23$；
> 2. **可靠性**（soundness）：若 $x\notin L$，对*任意*作弊策略 $P^*$ 均有 $\mathbb{P}[\langle P^*,V\rangle(x)=1]\le \tfrac13$（称此上界为**可靠性误差**）。
>
> 若验证者每轮发送的消息均是其刚掷出的公开随机串（无隐藏私钥），相应类记作**公共硬币协议类 $\mathsf{AM}$**（恒定轮次时特指 $\mathsf{AM}[2]$）。

在证明 $\mathsf{IP}$ 的表达能力之前，先看一个尚不知是否属于 $\mathsf{NP}$、但具有简洁两轮交互证明的经典例子。

#### 例 15.9（图非同构（$\mathsf{GNI}$）的交互证明）

给定两张 $n$ 顶点图 $G_0, G_1$，证明者欲向验证者证明 $G_0\not\cong G_1$：

1. $V$ 秘密均匀抽取 $b\in\{0,1\}$ 与随机置换 $\pi\in S_n$，构造同构副本 $H\coloneqq\pi(G_b)$ 发送给 $P$；
2. $P$ 向 $V$ 回复猜测 $b'\in\{0,1\}$，$V$ 当且仅当 $b'=b$ 时接受。

若 $G_0\not\cong G_1$，无界证明者 $P$ 唯一识别 $H$ 究竟与 $G_0$ 还是 $G_1$ 同构，恒返 $b'=b$（完备性 $1$）。若 $G_0\cong G_1$，则对任意固定 $H$，其在 $b=0$ 与 $b=1$ 下生成的条件分布完全相同，无论 $P^*$ 算力多强都无法从 $H$ 中读出任何关于 $b$ 的信息，猜中概率恰为 $\tfrac12$。独立重复 $2$ 次即可将可靠性误差降至 $\tfrac14<\tfrac13$。注意该协议看似依赖 $V$ 隐藏私有硬币 $b$，但 Goldwasser–Sipser 协议变换定理表明任何私有硬币 $k$-轮交互证明均可借助两两独立哈希的下界协议改写为 $k+2$ 轮公共硬币协议。

将布尔问题代数化并借助有限域多项式进行多轮降维核查，是刻画 $\mathsf{IP}$ 能力的核心方法。首先建立布尔函数到有限域多项式的典范桥梁。

> [!NOTE] 定义 15.10（多线性扩张（MLE））
> 设 $\mathbb{F}$ 为域，$f:\{0,1\}^m\to\mathbb{F}$ 为任意函数。称每个变元单独次数皆至多为 $1$ 的多元多项式 $\widetilde{f}\in\mathbb{F}[x_1,\dots,x_m]$ 为 $f$ 的**多线性扩张**（multilinear extension），若对一切 $b\in\{0,1\}^m$ 均有 $\widetilde{f}(b)=f(b)$。对每个 $w\in\{0,1\}^m$，定义**多线性 Lagrange 基多项式**
>
> $$
> \chi_w(x_1,\dots,x_m) \coloneqq \prod_{i=1}^{m}\bigl(x_i w_i + (1-x_i)(1-w_i)\bigr),
> $$
>
> 则 $\widetilde{f}$ 存在且唯一，显式表为
>
> $$
> \widetilde{f}(x_1,\dots,x_m) = \sum_{w\in\{0,1\}^m} f(w)\,\chi_w(x_1,\dots,x_m). \tag{15.2}
> $$

唯一性可由第 14 章习题 14.5（或直接对 $m$ 归纳）立得：若两多线性式在 $\{0,1\}^m$ 上一致，其差的多线性式按 $x_m$ 展开为 $A+Bx_m$，在 $x_m=0,1$ 处皆零迫使 $A\equiv B\equiv 0$。以多线性扩张或低次多元多项式为载体，**和校验协议**将指数项求和的核验压缩至线性轮次。

> [!IMPORTANT] 定理 15.11（和校验（Sum-Check）协议）
> 设 $\mathbb{F}$ 为有限域，$g\in\mathbb{F}[x_1,\dots,x_m]$ 为每个变元单独次数至多 $d$ 的多项式，验证者具备在任意单点 $r\in\mathbb{F}^m$ 求值 $g(r)$ 的能力。欲核查声称的布尔超立方体总和
>
> $$
> H = \sum_{b_1\in\{0,1\}}\sum_{b_2\in\{0,1\}}\cdots\sum_{b_m\in\{0,1\}} g(b_1,b_2,\dots,b_m), \tag{15.3}
> $$
>
> 存在 $m$ 轮公共硬币交互协议：证明者通信量为 $m(d+1)$ 个域元素（含验证者挑战共至多 $m(d+2)$ 个域元素），验证者仅调用一次 $g(r_1,\dots,r_m)$ 求值，具有完备性 $1$ 与至多 $md/|\mathbb{F}|$ 的可靠性误差。

**证明.** 记 $c_0\coloneqq H$。对轮次 $j=1,2,\dots,m$ 依次执行：

1. 诚实证明者计算一元多项式

$$
g_j(X_j) \coloneqq \sum_{b_{j+1},\dots,b_m\in\{0,1\}} g(r_1,\dots,r_{j-1}, X_j, b_{j+1},\dots,b_m),
$$

  向验证者发送一个声称等于 $g_j$ 的一元多项式 $s_j(X_j)$（给出其 $d+1$ 个系数）。
2. 验证者核查 $\deg(s_j)\le d$ 以及 $s_j(0)+s_j(1)=c_{j-1}$；若不通过则立即拒绝。否则独立均匀抽取挑战点 $r_j\in\mathbb{F}$ 发给证明者，并更新当前声明为 $c_j \coloneqq s_j(r_j)$。

全部 $m$ 轮结束后，验证者在单点 $(r_1,\dots,r_m)$ 独立求值 $g(r_1,\dots,r_m)$，当且仅当 $c_m = g(r_1,\dots,r_m)$ 时接受。

*完备性*：若 (15.3) 成立且证明者诚实发送 $s_j=g_j$，显然每轮 $\deg(g_j)\le d$、$g_1(0)+g_1(1)=H=c_0$、$g_j(0)+g_j(1)=g_{j-1}(r_{j-1})=c_{j-1}$，且末轮 $c_m=g_m(r_m)=g(r_1,\dots,r_m)$，故验证者以概率 $1$ 接受。

*可靠性*：设 $c_0 = H \neq \sum_{b\in\{0,1\}^m} g(b)$，任取作弊证明者 $P^*$。约定 $g_0\coloneqq \sum_b g(b)$，记事件 $F_j \coloneqq \{c_j \neq g_j(r_j)\}$（即第 $j$ 轮结束后声明仍为假；特别地 $F_0$ 恒发生，而 $F_m$ 不发生等价于通过终轮核查）。若 $V$ 最终接受，则从 $F_0$ 为真变到 $F_m$ 为假，必存在首次“由假转真”的轮次 $j\in\{1,\dots,m\}$，即事件 $E_j \coloneqq F_{j-1}\land\neg F_j$（且 $V$ 在第 $j$ 轮未拒绝）发生。

条件于 $F_{j-1}$ 成立（$c_{j-1}\neq g_{j-1}(r_{j-1}) = g_j(0)+g_j(1)$），要通过第 $j$ 轮和核查，作弊者发送的 $s_j$ 必满足 $s_j(0)+s_j(1)=c_{j-1}\neq g_j(0)+g_j(1)$，因而 $s_j$ 与 $g_j$ 必为两个*不同*的次数 $\le d$ 一元多项式。于是差多项式 $s_j - g_j$ 非零且在 $\mathbb{F}$ 中至多有 $d$ 个根。由于 $r_j$ 是在收到 $s_j$ 之后独立均匀抽取的，有

$$
\mathbb{P}\bigl[s_j(r_j)=g_j(r_j) \mid F_{j-1},\ \text{第 }j\text{ 轮核查通过}\bigr] \le \frac{d}{|\mathbb{F}|}.
$$

对 $j=1,\dots,m$ 应用并集界，即得作弊总接受概率

$$
\mathbb{P}\bigl[\langle P^*, V\rangle = 1\bigr]
  \le \mathbb{P}\Bigl(\bigcup_{j=1}^{m} E_j\Bigr)
  \le \sum_{j=1}^{m} \frac{d}{|\mathbb{F}|} = \frac{md}{|\mathbb{F}|}.
$$ $\blacksquare$

由定理 15.11 立即可将 $\mathsf{\#SAT}$ 放入 $\mathsf{IP}$（算术化 3CNF 公式 $\varphi$ 为 $3m$-次多项式并在大素域 $\mathbb{F}_p$ 上跑和校验，说明 $\mathsf{P}^{\sharpP}\subseteq\mathsf{IP}$，从而由第 14 章 Toda 定理已涵盖整个 $\mathsf{PH}$）。先用一个小算例说明和校验的逐轮过程。

#### 例 15.12（素域 $\mathbb{F}_{17}$ 上的两轮和校验与多线性扩张）

在 $\mathbb{F}_{17}$ 上考察 $g(x,y)=xy+x+2y$（单变量次数 $d=1$）。其在布尔超立方体 $\{0,1\}^2$ 上的四个取值为 $g(0,0)=0, g(0,1)=2, g(1,0)=1, g(1,1)=4$，真和 $H=0+2+1+4=7$。第一轮诚实证明者发送 $g_1(x)=g(x,0)+g(x,1)=x+(3x+2)=3x+2$；验证者核对 $g_1(0)+g_1(1)=2+5=7=H$ 后，抽中随机挑战 $r_1=5$，将声明更新为 $c_1=g_1(5)=17\equiv 0\pmod{17}$。第二轮证明者发送 $g_2(y)=g(5,y)=7y+5$，验证者核对 $g_2(0)+g_2(1)=5+12=17\equiv 0=c_1$，再抽中 $r_2=3$，最后直接核验 $g(5,3)=15+5+6=26\equiv 9=g_2(3)\pmod{17}$。整个过程验证者无需遍历超立方体，仅在单个随机点 $(5,3)$ 求值一次。

更进一步，加上针对全称/存在交替量词的**线性化降次技巧**，便可把交互证明的版图一直推至多项式空间类。

> [!IMPORTANT] 定理 15.13（Shamir 定理）
> 交互式证明系统精确刻画多项式空间可判定语言：
>
> $$
> \mathsf{IP} = \mathsf{PSPACE}.
> $$

**证明.** *包含关系 $\mathsf{IP}\subseteq\mathsf{PSPACE}$*：对任意固定语言 $L\in\mathsf{IP}$ 与输入 $x$，给定验证者 $V$ 的交互历史 $\tau$，最优证明者从状态 $\tau$ 出发能达到的最大接受概率满足动态规划递推：轮到证明者发消息时取所有多项式长度消息 $m_j$ 上的 $\max$；轮到验证者掷硬币时取所有多项式长度随机串 $r_j$ 上的算术平均 $\mathbb{E}_{r_j}$；到达终叶时直接运行 $V$ 输出 $0$ 或 $1$。因为总交互轮数为 $\operatorname{poly}(|x|)$，深度优先递归求值此博弈树只需在调用栈上保存当前路径与局部累加器，总工作空间为 $\operatorname{poly}(|x|)$，故判定最大接受概率是否 $\ge\tfrac23$ 属于 $\mathsf{PSPACE}$。

*包含关系 $\mathsf{PSPACE}\subseteq\mathsf{IP}$*：由第 12 章，真量化布尔公式问题 $\mathsf{TQBF}$ 是 $\mathsf{PSPACE}$-完全的。给定含 $m$ 个变量、矩阵 $\varphi(x_1,\dots,x_m)$ 为长 $L$ 无量词布尔公式的前束量化公式

$$
\Psi = Q_1 x_1\, Q_2 x_2 \cdots Q_m x_m\, \varphi(x_1,\dots,x_m),
  \qquad Q_i\in\{\exists,\forall\}.
$$

先将 $\varphi$ 算术化为多项式 $p_\varphi\in{\mathbb{Z}}[x_1,\dots,x_m]$：令 $\neg u\mapsto 1-u$、$u\land v\mapsto uv$、$u\lor v\mapsto 1-(1-u)(1-v)$，则在全部 $b\in\{0,1\}^m$ 上 $p_\varphi(b)=\varphi(b)\in\{0,1\}$ 且总次数至多 $D_0\coloneqq L$。接着定义三类作用在多项式上的算子：

$$
\begin{aligned}
(\Pi_{x} f) &\coloneqq f|_{x=0}\cdot f|_{x=1} &&\text{（对应 }\forall x\text{）}, \\
  (\amalg_{x} f) &\coloneqq 1 - (1-f|_{x=0})(1-f|_{x=1}) &&\text{（对应 }\exists x\text{）}, \\
  (R_{z} f)(x) &\coloneqq (1-z)\,f|_{z=0} + z\,f|_{z=1} &&\text{（对变量 }z\text{ 线性化降次）}.
\end{aligned}
$$

在布尔点上，$f|_{x=0}, f|_{x=1}\in\{0,1\}$ 保证 $\Pi_x f,\amalg_x f\in\{0,1\}$ 严格对应 $\forall x,\exists x$，且 $R_z f$ 与 $f$ 在所有布尔点上完全相等，故插入任意多 $R_z$ 均不改变布尔真值。

为防止每次 $\Pi_{x_i}$ 或 $\amalg_{x_i}$ 使其余变量次数翻倍，在每个量词算子 $O_i\in\{\Pi_{x_i},\amalg_{x_i}\}$ 的左侧（自内向外展开视角下即消除 $x_i$ 之后），对所有外层剩余变量 $x_1,\dots,x_{i-1}$ 依次施加线性化算子 $R_{x_1} R_{x_2}\cdots R_{x_{i-1}}$（并在最内层 $p_\varphi$ 之外先对全部 $m$ 个变量施以 $R_{x_1}\cdots R_{x_m}$）：

$$
\mathcal{E}(\Psi) \coloneqq O_1\, R_{x_1} O_2\, R_{x_1} R_{x_2} O_3 \cdots O_m\, R_{x_1}\cdots R_{x_m}\, p_\varphi. \tag{15.4}
$$

算子总数为 $T = m + \frac{m(m+1)}{2} = O(m^2)$。由于每次施加 $O_i$ 前，当前多项式在每个自由变元上的单独次数均已被 $R$ 压至至多 $1$，故经乘积运算 $O_i$ 后各变元次数至多变为 $2$，随后立即再被降回 $1$。只有最内层 $p_\varphi$ 处单变元次数可能高达 $D\coloneqq\max(L,2)$。

选取素数 $p > 3 T D$，在有限域 $\mathbb{F}_p$ 上从左至右沿 (15.4) 逐个剥离算子，维护当前自由变量赋值 $(r_1,\dots,r_k)$ 与当前声明值 $c$（初始 $c=1$）：

- **剥离 $\Pi_{x_i}$ 或 $\amalg_{x_i}$**：证明者发送一元多项式 $s(X_i)$（次数 $\le 2$），验证者核查 $\deg(s)\le 2$ 且 $c=s(0)s(1)$（对 $\Pi_{x_i}$）或 $c=1-(1-s(0))(1-s(1))$（对 $\amalg_{x_i}$），然后抽取均匀 $r_i\in\mathbb{F}_p$，固定 $x_i\leftarrow r_i$ 并更新 $c\leftarrow s(r_i)$。
- **剥离降次算子 $R_{x_j}$**：证明者发送针对已被固定为 $r_j$ 的变量 $x_j$ 的一元限制多项式 $s(X_j)$（次数 $\le D$），验证者核查 $\deg(s)\le D$ 且 $c=(1-r_j)s(0)+r_j s(1)$，然后抽取*全新的*均匀挑战 $r'_j\in\mathbb{F}_p$ 覆盖旧值 $r_j\leftarrow r'_j$，并更新 $c\leftarrow s(r'_j)$。

全部 $T$ 个算子剥离完毕后，验证者在当前点 $(r_1,\dots,r_m)\in\mathbb{F}_p^m$ 直接求值 $p_\varphi(r_1,\dots,r_m)$ 并核对是否等于 $c$。

与定理 15.11 完全相同，若 $\Psi$ 为真则诚实证明者以概率 $1$ 通过；若 $\Psi$ 为假（真实常数值为 $0\neq 1$），任何通过终轮核查的作弊策略必在某一步 $t\in[T]$ 首次由假声明转为真声明，而该步发出的非零差多项式次数至多 $D$，命中零点概率至多 $D/p$。由并集界，总可靠性误差至多 $TD/p < \tfrac13$。故 $\mathsf{TQBF}\in\mathsf{IP}$，从而 $\mathsf{PSPACE}\subseteq\mathsf{IP}$。 $\blacksquare$

若将单个证明者扩展为*两名或多名互不通信的隔离证明者*，或将交互轮次与后文静态预言机抽查合二为一，交互证明系统的能力边界还会产生两次关键跃升——前者通向非确定指数时间乃至不可判定停机问题，后者则直接构成现代透明零知识证明系统的理论基石。

> [!NOTE] 定义 15.14（多证明者交互证明（$\mathsf{MIP}/\mathsf{MIP}^*$）与交互式预言机证明（$\mathsf{IOP}$））
> 1. **多证明者交互证明类 $\mathsf{MIP}$**：验证者 $V$ 为概率多项式时间机器，与 $k\ge 2$ 名计算无界但在协议开始后*严格隔离、不可通信*的证明者 $P_1,\dots,P_k$ 多轮交互（标准模型取 $k=2$）。语言 $L\in\mathsf{MIP}$ 当且仅当存在验证者 $V$ 满足完备性 $\ge\tfrac23$ 与对一切隔离作弊策略 $(P_1^*,\dots,P_k^*)$ 的可靠性 $\le\tfrac13$。若进一步允许隔离的证明者在交互开始前共享任意有限维的*量子纠缠态*（通过对己方子系统施加局域测量协同作答，类似第 16 章 CHSH 非局域博弈），所刻画的语言类记为 $\mathsf{MIP}^*$。
> 2. **交互式预言机证明**（Interactive Oracle Proofs, $\mathsf{IOP}$）：设 $r, q, \ell:{\mathbb{N}}\to{\mathbb{N}}$。一个 $k$-轮、随机度 $r$、查询复杂度 $q$、证明总长 $\ell$ 的 $\mathsf{IOP}$ 由证明者 $P$ 与概率多项式时间验证者 $V$ 交替交互 $k$ 轮组成：在第 $i$ 轮，$P$ 生成一条长 $\ell_i$ 的**预言机消息** $\pi_i$（验证者不完整读取之），$V$ 随后回传随机挑战消息 $c_i$；交互结束后，$V$ 仅对历史全部预言机 $(\pi_1,\dots,\pi_k)$ 总计发起至多 $q$ 次单位置随机查询并输出接受或拒绝（总长 $\sum_{i=1}^k \ell_i\le \ell$）。当 $k=1$ 时 $\mathsf{IOP}$ 退化为下节的静态 $\mathsf{PCP}$；当 $q=\ell$（读取整条消息）时退化为经典 $\mathsf{IP}$。

> [!IMPORTANT] 定理 15.15（$\mathsf{MIP}=\mathsf{NEXP}$ 与纠缠多证明者定理 $\mathsf{MIP}^*=\mathsf{RE}$）
> 1. **Babai–Fortnow–Lund 定理**：多证明者交互证明精确刻画非确定指数时间类：
>
> $$
> \mathsf{MIP} = \mathsf{NEXP} \coloneqq \bigcup_{c\ge 1}\mathsf{NTIME}(2^{n^c}).
> $$
> 2. **纠缠多证明者定理（Ji–Natarajan–Vidick–Wright–Yuen）**：共享量子纠缠使多证明者交互证明的表达力跨越可判定边界，精确刻画全部递归可枚举语言类（见第 11 章）：
>
> $$
> \mathsf{MIP}^* = \mathsf{RE}.
> $$

**证明.** （结构与核心论证要点）(1) 隔离双证明者使验证者可扮演“分头审讯官”：若仅有一名证明者，其可根据问题自适应编造前后一致的局部回复；引入第二名隔离证明者后，验证者随机抽取一条有限域仿射直线 $\ell$ 令 $P_1$ 返回整条线上的低次多项式限制，同时随机抽取该线上一点 $u\in\ell$ 令 $P_2$ 返回单点值并比对一致性。这一**点–线交叉检验**迫使作弊者必须等价于一张事先写死的指数长度多线性函数表（即多证明者等价于向指数长静态预言机查询）。借此，验证者将任意 $\mathsf{NEXP}$ 语言的 $2^{\operatorname{poly}(n)}$ 规模 Cook–Levin 格局表编码为有限域低次多线性扩张，先用点–线低次测试锁定全局低次多项式，再运行定理 15.11 的和校验协议核验全部指数级局部转移约束，即可在多项式时间内验证 $\mathsf{NEXP}$；反向 $\mathsf{MIP}\subseteq\mathsf{NEXP}$ 只需非确定猜测所有隔离证明者在全部指数条可能历史上的确定性应答策略表，并验证接受概率 $\ge\tfrac23$。

(2) 在共享纠缠模型中，一方面作弊者可利用非局域关联打破经典策略约束，另一方面验证者亦可利用**量子自检验**（self-testing）——从第 16 章定理 16.2 的 CHSH 博弈刚性出发，凡几乎达到 Tsirelson 界 $2\sqrt{2}$ 的量子策略在局域等距意义下必然共享最大纠缠 Bell 态并使用反交换 Pauli 测量——把大规模 Pauli 编织测试与低次测试耦合，迫使证明者制备并操作指数规模 EPR 对。在此基础上建立**交互式压缩定理**：任何规模 $N$、时间 $T$ 的非局域博弈均可在多项式时间内压缩为规模 $\operatorname{polylog}(N)$ 而保持完备性与纠缠值间隙的更小博弈。对递归构造的停机问题验证器反复施加不动点压缩（呼应第 11 章停机不可判定性），即可将任意递归可枚举语言（含停机问题 $\mathrm{HALT}$）归约为常数间隙两证明者非局域博弈的纠缠值判定（同时反过来由近似枚举有限维纠缠策略知 $\mathsf{MIP}^*\subseteq\mathsf{RE}$）。该定理在算子代数中亦直接给出了 Connes 嵌入问题的否定解。 $\blacksquare$

当定义 15.14(2) 中的每轮预言机消息限定为有限域上低次多项式的求值表时，便得到**多项式 $\mathsf{IOP}$**（Polynomial IOP）：它把和校验协议的交互压缩力与局部抽查的极低验证代价融为一体，经由 Merkle 树哈希承诺与 Fiat–Shamir 变换编译后，即直接产生第 19 章的 FRI-STARK 透明简洁证明系统。

> [!WARNING] 无线性化导致的次数指数增长与抽样次序陷阱
> 1. **省略降次算子 $R_z$ 引发指数次数增长**：考察带 $k$ 个全称量词的简单式子 $\forall x_k\cdots\forall x_1\, f(x_1,\dots,x_k, z)$，其中 $f$ 关于 $z$ 为一次（如 $f(x,z)=z$）。每剥离一层 $\forall x_i$（取乘积 $f|_{x_i=0}\cdot f|_{x_i=1}$），变量 $z$ 的次数便翻倍：$z\to z^2\to z^4\to\cdots\to z^{2^k}$。在无线性化算子 $R_z$ 时，证明者仅发送最后一个关于 $z$ 的一元多项式就需要 $2^k+1$ 个系数，从而破坏验证者的多项式时间界限。注意 $R_z(z^2)=z$ 与 $z^2$ 在 $\mathbb{F}_p\setminus\{0,1\}$ 上取值不同，故协议必须严格记录每步降次算子所在位置。
> 2. **随机挑战必须在收到多项式之后公布**：若验证者提前泄露本轮挑战点 $r_j$，作弊者总可构造一次多项式 $s_j(X)$ 同时满足端点和 $s_j(0)+s_j(1)=c_{j-1}$ 与单点吻合 $s_j(r_j)=g_j(r_j)$（除非 $2r_j=1$），使可靠性误差骤升至接近 $1$。多项式根数上界仅对独立于多项式系数的事后随机抽样有效。

## 15.3 PCP 定理、长码测试与不可近似性

交互证明通过“主动对话”释放了随机核查的力量。进一步地，即便取消交互、退回静态书面证明，只要将证明编码为带冗余纠错的特殊格式并随机抽查常数个比特，依然足以刻画整个 $\mathsf{NP}$——并且这种刻画直接确立了诸多经典组合优化问题的不可近似阈值。

> [!NOTE] 定义 15.16（概率可检验证明（PCP）类）
> 设 $r,q:{\mathbb{N}}\to{\mathbb{N}}$，$0\le s < c\le 1$。语言 $L$ 属于**$\mathsf{PCP}_{c,s}[r(n), q(n)]$**, 若存在多项式时间随机验证者 $V$，对长 $n$ 输入 $x$ 至多使用 $r(n)$ 个均匀随机比特，非自适应地向静态二进制证明串 $\pi\in\{0,1\}^*$ 至多查询 $q(n)$ 个位置并输出接受或拒绝，满足：
>
> 1. 若 $x\in L$，存在证明 $\pi$ 使 $\mathbb{P}_\omega[V^\pi(x;\omega)=1]\ge c$；
> 2. 若 $x\notin L$，对任意证明 $\pi$ 均有 $\mathbb{P}_\omega[V^\pi(x;\omega)=1]\le s$。

现代计算复杂度理论的里程碑之一断言：只需对数级随机比特与常数次局部抽查，便等价于 $\mathsf{NP}$：

$$
\mathsf{NP} = \mathsf{PCP}_{1, 1/2}\bigl[O(\log n),\ O(1)\bigr].
$$

该定理的深远影响首先体现在它与**间隙约束满足问题（$\mathsf{Gap}\text{-}q\mathsf{CSP}$）**的完全等价性。一个二元字母表上的 $q$-元约束满足实例 $\Psi=(\Psi_1,\dots,\Psi_M)$ 由 $M$ 个约束组成，每个约束 $\Psi_j:\{0,1\}^q\to\{0,1\}$ 仅作用于变量集 $y_1,\dots,y_N$ 中的至多 $q$ 个变量；记其最大可满足约束比例为 $\mathrm{val}(\Psi)\coloneqq\max_{y\in\{0,1\}^N}\frac{1}{M}\sum_{j=1}^M \Psi_j(y)$。

> [!IMPORTANT] 定理 15.17（PCP 定理与 $\mathsf{Gap}\text{-}q\mathsf{CSP}$ 的等价性）
> 对任意常数 $q\ge 2$ 与 $0<s<1$，以下两命题等价：
>
> 1. $\mathsf{NP} = \mathsf{PCP}_{1,s}[O(\log n), q]$；
> 2. 存在多项式时间确定性归约，将任意 $\mathsf{3SAT}$ 实例 $\varphi$ 映射为约束总数 $M$ 为 $2$ 的幂的 $q$-元 CSP 实例 $\Psi$，满足：若 $\varphi\in\mathsf{3SAT}$ 则 $\mathrm{val}(\Psi)=1$，若 $\varphi\notin\mathsf{3SAT}$ 则 $\mathrm{val}(\Psi)\le s$（即以优于 $s$ 的比率近似最大可满足约束数是 $\mathsf{NP}$-困难的；注：若一般归约输出的 $M$ 非 $2$ 的幂，补添 $2^{\lceil\log_2 M\rceil}-M$ 条恒真约束即可化为 $2$ 的幂，并将否例界至多放宽至 $\frac{1+s}{2}<1$）。

**证明.** (1) $\Rightarrow$(2)：设 $\mathsf{3SAT}$ 拥有使用 $r(n)=c_0\log_2 n$ 个随机比特、查询 $q$ 个证明位的 $\mathsf{PCP}_{1,s}$ 验证者 $V$。给定输入 $\varphi$，因 $M\coloneqq2^{r(n)}=n^{c_0}=\operatorname{poly}(n)$，归约算法可在多项式时间内遍历全部 $M$ 条随机串 $\omega\in\{0,1\}^{r(n)}$。固定某条 $\omega$ 时，$V(\varphi;\omega)$ 读取的 $q$ 个证明下标 $i_1(\omega),\dots,i_q(\omega)$ 随之唯一确定；对这 $q$ 个位置的全部 $2^q$ 种布尔赋值逐一模拟 $V$（因 $q$ 为常数，耗时 $2^q\cdot\operatorname{poly}(n)=\operatorname{poly}(n)$），即可写出显式局部约束 $\Psi_\omega(\pi_{i_1(\omega)},\dots,\pi_{i_q(\omega)})$。将证明串 $\pi$ 中实际被查询到的位置（总数至多 $qM=\operatorname{poly}(n)$）视作布尔变量，汇总全部 $M$ 条局部约束（保留重复出现次数）构成 $q$-CSP 实例 $\Psi$。则对任意赋值 $\pi$，满足约束的比例精确等于 $\mathbb{P}_\omega[V^\pi(\varphi;\omega)=1]$，从而 $\varphi\in\mathsf{3SAT}\Rightarrow \mathrm{val}(\Psi)=1$，而 $\varphi\notin\mathsf{3SAT}\Rightarrow \mathrm{val}(\Psi)\le s$。

(2) $\Rightarrow$(1)：给定任意 $L\in\mathsf{NP}$，先经 Cook–Levin 归约至 $\mathsf{3SAT}$，再施加 (2) 中的间隙归约得到含 $M=\operatorname{poly}(n)$ 条约束的 $q$-CSP 实例 $\Psi$。验证者 $V$ 将证明串 $\pi$ 解读为 $\Psi$ 的变量赋值，因 $M$ 为 $2$ 的幂，耗费 $\log_2 M=O(\log n)$ 个均匀随机比特恰可精确均匀抽取一条约束 $\Psi_j$，读取其涉及的 $q$ 个比特并当且仅当 $\Psi_j(\pi)=1$ 时接受。若 $x\in L$，取最优赋值作证明即以概率 $1$ 接受；若 $x\notin L$，任何证明通过概率皆 $\le \mathrm{val}(\Psi)\le s$。 $\blacksquare$

由定理 15.17，证明 PCP 定理完全等价于在多项式时间内把 $\mathsf{3SAT}$ 初始极微小的 $1/m$ 不可满足间隙“放大”为绝对常数间隙 $\alpha_0>0$。下面给出 Dinur 的**组合间隙放大**（Combinatorial Gap Amplification）自包含证明骨架：它绕开了早期冗长的低次代数曲面测试，仅凭第 6 章的扩图随机游走与常数规模局部复合便在 $O(\log n)$ 轮内完成间隙放大。

> [!IMPORTANT] 定理 15.18（PCP 定理的 Dinur 组合间隙放大证明）
> 存在绝对常数 $W_0\in{\mathbb{N}}_+$、$\alpha_0\in(0,1)$ 与多项式时间确定性归约，将任意 $\mathsf{3SAT}$ 实例 $\varphi$ 映射为字母表大小 $|\Sigma|=W_0$ 的二元约束满足图 $G=(V,E,\Sigma,\{c_e\}_{e\in E})$（每条边 $e=(u,v)$ 配有约束谓词 $c_e:\Sigma\times\Sigma\to\{0,1\}$），记赋值 $\sigma:V\to\Sigma$ 的**不满足比例**为
>
> $$
> \operatorname{unsat}(G,\sigma) \coloneqq \frac{1}{|E|}\bigl|\{e=(u,v)\in E : c_e(\sigma(u),\sigma(v))=0\}\bigr|,
> $$
>
> 最小不满足度为 $\operatorname{unsat}(G)\coloneqq\min_\sigma \operatorname{unsat}(G,\sigma)$，使得：
>
> $$
> \varphi\in\mathsf{3SAT}\implies\operatorname{unsat}(G)=0,
>   \qquad
>   \varphi\notin\mathsf{3SAT}\implies\operatorname{unsat}(G)\ge \alpha_0.
> $$
>
> 结合定理 15.17 并对检验作常数次独立重复，立得 $\mathsf{NP} = \mathsf{PCP}_{1,1/2}[O(\log n), O(1)]$。

**证明.** 首先将 $m$-子句的 $\mathsf{3SAT}$ 实例 $\varphi$ 化为标准二元约束图 $G_0$：每个变元与每个子句各建一顶点，字母表取常数规模 $\Sigma$（$|\Sigma|=W_0\ge 8$，将 $\{0,1\}^3$ 嵌入其中：子句顶点记录其三文字的合法满足模式之一，变元顶点记录自身真值），每条子句—变元关联边校验取值一致。显然 $|E_0|=3m$；若 $\varphi$ 可满足则 $\operatorname{unsat}(G_0)=0$，否则任意赋值至少违背 $1$ 条边，即 $\operatorname{unsat}(G_0)\ge 1/(3m)$。

下面构造一个多项式时间单轮变换 $\mathcal{T}: G\mapsto G'$，它在保持字母表大小为常数 $W_0$、规模仅增长常数倍 $|E(G')|\le C\,|E(G)|$ 的同时，将不满足度严格加倍（直至触及绝对常数阈值 $\alpha_0$）：

$$
\operatorname{unsat}(G)=0\implies\operatorname{unsat}(G')=0,
  \qquad
  \operatorname{unsat}(G')\ge \min\bigl(2\,\operatorname{unsat}(G),\ \alpha_0\bigr). \tag{15.5}
$$

单轮变换 $\mathcal{T}$ 由以下三步串联而成（固定待定大常数步长 $t\in{\mathbb{N}}_+$）：

**第一步：降度与扩图预处理（$G\mapsto G_{\mathrm{prep}}$）**。对 $G$ 中每个度为 $\deg(v)$ 的顶点 $v$，将其分裂为 $\deg(v)$ 个副本构成**顶点云** $C_v$，云内连上显式常度 $d_0$-正则扩图并赋相等约束（$x_a=x_b$），把原图关联边一对一分散到云内各点，使全图变为常度正则；再在全体顶点上叠加一层显式 $d_1$-正则谱扩图 $H$（配恒真平凡约束，见第 6 章）并在每点添加 $D/2$ 条恒真自环（惰性化）。所得图 $G_{\mathrm{prep}}$ 具有统一常数度 $D$、规模线性 $|E_{\mathrm{prep}}|=O(|E|)$ 且归一化第二特征值 $\lambda(G_{\mathrm{prep}})\le\lambda_0<1$。对任一赋值 $\tau$，给原顶点 $v$ 取云 $C_v$ 上的多数值 $\sigma(v)$：若云内多数与少数各占非零份额，由云内扩图的边扩张性，云内违背相等约束的边数至少线性正比于少数集大小；从而必存在与 $t$ 无关的常数 $c_1>0$ 满足 $\operatorname{unsat}(G_{\mathrm{prep}})\ge c_1\operatorname{unsat}(G)$（且零不满足性不变）。

**第二步：$t$-步随机游走幂图（间隙放大 $G_{\mathrm{prep}}\mapsto G^t$）**。令球半径 $r\coloneqq t$，保持顶点集不变，将 $G_{\mathrm{prep}}$ 上全部长度为 $t$ 的随机游走路径 $w=(v_0,v_1,\dots,v_t)$（含自环步）作为幂图 $G^t$ 的多重边（总边数 $|E(G^t)|=|V|D^t=D^{O(t)}|E|$，对固定常数 $t$ 仍为线性增长）。由于 $D$-正则图半径 $t$ 球邻域 $B(u,t)$ 顶点数不超过 $D^{t+1}$，新字母表取 $\Sigma'\coloneqq \Sigma^{D^{t+1}}$（即每个顶点 $u$ 的新标签 $\tau(u)$ 宣布其半径 $t$ 球邻域 $B(u,t)$ 内全部顶点的局部赋值意见）。因为整条 $t$-步游走路径 $w$ 必然完全落入 $B(v_0,t)\cap B(v_t,t)$，定义约束 $c_w(\tau(v_0),\tau(v_t))=1$ 当且仅当两终点 $v_0, v_t$ 的意见在路径全部内部边 $e'=(v_j,v_{j+1})$ 上均满足原约束 $c_{e'}\bigl(\tau(v_0)_{v_j},\tau(v_t)_{v_{j+1}}\bigr)=1$。

*放大分析（多数决译码）*：显然若 $G_{\mathrm{prep}}$ 有满足赋值 $\sigma$，令每个点宣布 $\sigma$ 在其半径 $t$ 球上的真实限制即得 $\operatorname{unsat}(G^t)=0$。反之，任取 $G^t$ 的赋值 $\tau$，令 $r_0\coloneqq\lfloor t/2\rfloor$ 并按**随机游走多数决**导出原图赋值 $\sigma(x)\coloneqq\arg\max_{a\in\Sigma}\mathbb{P}_{y\sim W_{r_0}(x)}[\tau(y)_x = a]$（从 $x$ 走 $r_0$ 步惰性随机游走到达 $y\in B(x,r_0)\subseteq B(x,t)$，读取 $y$ 对 $x$ 的意见取众数）。记 $F\subseteq E(G_{\mathrm{prep}})$ 为被 $\sigma$ 违背的边集，密度 $\mu\coloneqq |F|/|E_{\mathrm{prep}}|\ge\operatorname{unsat}(G_{\mathrm{prep}})$，并取子集 $F'\subseteq F$ 使其密度 $\mu'\coloneqq\min(\mu, 1/t)$。随机抽一条 $t$ 步游走 $w=(v_0,\dots,v_t)$，考察中段步索引 $j\in[t/4, 3t/4]$ 中被 $w$ 踩中的 $F'$ 边数 $X$：

- 由平稳性与对称性，$\mathbb{E}[X]=\frac{t}{2}\mu'$；由扩图谱隙 $\lambda_0<1$ 控制的随机游走二阶矩界，有 $\mathbb{E}[X^2]\le \mathbb{E}[X] + O(t^2(\mu')^2) = O(t\mu')$（因 $t\mu'\le 1$），结合 Paley–Zygmund 不等式立得 $\mathbb{P}[X\ge 1]\ge (\mathbb{E}[X])^2/\mathbb{E}[X^2] = \Omega(t\mu')$。
- 进一步，在踩中坏边 $e^*=(v_j,v_{j+1})\in F'$ 的条件下，$j$ 落入中心窗口 $|j-t/2|\le \sqrt{t}$ 的概率为 $\Omega(1/\sqrt{t})$；此时惰性游走步数分布 $W_j(v_j)$、$W_{t-1-j}(v_{j+1})$ 与 $r_0$-步多数决分布 $W_{r_0}$ 具有常数级总变差重叠，故以 $\Omega(1/\sqrt{t})$ 概率同时出现 $\tau(v_0)_{v_j}=\sigma(v_j)$ 与 $\tau(v_t)_{v_{j+1}}=\sigma(v_{j+1})$——从而 $c_{e^*}(\sigma(v_j),\sigma(v_{j+1}))=0$ 立即触发约束 $c_w$ 违背。

更精细的势能耦合分析（将每个违背归咎于端点偏离多数决或命中 $F'$）给出绝对常数 $c_2>0$，使得

$$
\operatorname{unsat}(G^t) \ge c_2\sqrt{t}\cdot\min\!\bigl(\operatorname{unsat}(G_{\mathrm{prep}}),\ 1/t\bigr).
$$

**第三步：字母表归约（赋值测试器复合 $G^t\mapsto G'$）**。第二步将字母表膨胀至 $|\Sigma'|=W_0^{D^{t+1}}$；若直接重复 $O(\log n)$ 轮，字母表将呈双指数爆炸。为此，把 $G^t$ 的每条边约束 $c_w:\Sigma'\times\Sigma'\to\{0,1\}$ 视为输入长度仅 $2b\coloneqq 2\lceil\log_2|\Sigma'|\rceil=O(1)$ 的布尔电路，接入一个**常数规模赋值测试器**（Assignment Tester / PCPP）：将每个端点的 $b$ 比特标签编码为长度 $2^b$ 的 Hadamard 码字（第 18 章），并为每条边 $w$ 增设常数个辅助变量节点存储该电路约束的指数长 Hadamard/长码局部证明（利用第 5 章 BLR 线性测试与二次乘法校验 $a\otimes a$，每次检验仅查常数个二元位；由于 $b$ 仅依赖常数 $t$ 而与 $n$ 无关，该指数长局部证明的绝对大小 $2^{O(b^2)}$ 仍是常数）。将所有局部 $3$-查询约束再转为常数规模二元约束，所得新图 $G'$ 回到原始字母表大小 $W_0$，边数满足 $|E(G')|\le C(t)\,|E(G)|$，完备性严格保持，且由于 Hadamard 局部测试的可靠性常数 $c_3>0$ *独立于电路规模与步长 $t$*，恒有

$$
\operatorname{unsat}(G') \ge c_3\,\operatorname{unsat}(G^t).
$$

**第四步：锁定常数 $t$ 与 $O(\log n)$ 轮迭代**。由于 $c_1, c_2, c_3$ 均独立于 $t$，选定足够大的绝对常数 $t$ 使得 $c_1 c_2 c_3\sqrt{t}\ge 2$，并记 $\alpha_0 \coloneqq c_3 c_2 / \sqrt{t} > 0$ 与 $C\coloneqq C(t)$。三步复合即严格满足单轮不变量 (15.5)。从 $G_0$ 出发迭代运行 $k\coloneqq\lceil\log_2(3m)\rceil = O(\log n)$ 轮得 $G_k\coloneqq \mathcal{T}^k(G_0)$：图规模为 $|E(G_k)|\le C^k\cdot 3m = \operatorname{poly}(n)$，字母表恒为 $W_0$，每轮耗时多项式；若 $\varphi\in\mathsf{3SAT}$ 则 $\operatorname{unsat}(G_k)=0$，若 $\varphi\notin\mathsf{3SAT}$ 则不满足度经 $k$ 次倍增必达到 $\operatorname{unsat}(G_k)\ge \min(2^k/(3m), \alpha_0)=\alpha_0$。至此 PCP 定理得证。 $\blacksquare$

Dinur 单轮迭代的核心闭环可浓缩为如下流程图（重复 $O(\log n)$ 轮即可将 $1/m$ 间隙推升至常数 $\alpha_0$）：

```mermaid
flowchart LR
    n0_0["G"]
    n0_1["G_prep"]
    n0_2["G^t"]
    n0_3["G'"]
    n0_0 -->|"扩图预处理"| n0_1
    n0_1 -->|"t-步游走"| n0_2
    n0_2 -->|"赋值测试器"| n0_3
```

为了将 PCP 间隙收紧至最优阈值（如 $\mathsf{Max\text{-}3SAT}$ 的 $7/8$ 阈值），需要将 $\mathsf{NP}$ 见证的局部赋值编码为高度冗余的**长码**，并结合第 5 章的布尔 Fourier 分析开展局部测试。

> [!NOTE] 定义 15.19（长码与 BLR 线性测试）
> 1. 对 $k$ 比特串 $a\in\{0,1\}^k$，其**长码**（Long Code）定义为映射 $L_a:\{\pm 1\}^{2^k}\to\{\pm 1\}$：将每个布尔函数 $f:\{0,1\}^k\to\{\pm 1\}$ 视作索引，规定 $L_a(f)\coloneqq f(a)$。等价地，长码恰是超立方体 $\{\pm 1\}^{2^k}$ 上仅依赖单个坐标 $a$ 的**独裁函数**（dictator function），长度高达 $2^{2^k}$（当 $k=O(1)$ 时仍为常数）。
> 2. **BLR 线性测试**：检验函数 $g:\mathbb{F}_2^N\to\{\pm 1\}$ 是否接近某个线性特征 $\chi_S(x)=(-1)^{\langle S,x\rangle}$，只需独立均匀抽取 $x,y\in\mathbb{F}_2^N$ 并检验 $g(x)g(y)g(x\oplus y)=1$。由第 5 章布尔 Fourier 展开 $g=\sum_S \widehat{g}(S)\chi_S$，接受概率精确等于
>
> $$
> \frac{1}{2} + \frac{1}{2}\mathbb{E}_{x,y}\bigl[g(x)g(y)g(x\oplus y)\bigr]
>     = \frac{1}{2} + \frac{1}{2}\sum_{S\subseteq[N]} \widehat{g}(S)^3
>     \le \frac{1}{2} + \frac{1}{2}\max_S |\widehat{g}(S)|,
> $$
>
>   其中末步用到 Parseval 恒等式 $\sum_S \widehat{g}(S)^2 = 1$。因此只要接受率超过 $\tfrac12+\delta$，必存在某个线性特征与 $g$ 的相关性至少 $2\delta$。

在长码中，独裁函数恰是 Hamming 权重为 $1$ 的特殊线性特征。为了在仅作 $3$ 次查询的前提下排除高权重（$|S|\ge 2$）线性特征，Hå{}stad 在乘积查询中注入微小独立翻转噪声 $\eta\sim\mathrm{Ber}(\varepsilon)$（检验 $g(x)g(y)g(x\circ y\circ\eta)=1$），其接受概率的 Fourier 表达式变为

$$
\frac{1}{2} + \frac{1}{2}\sum_{S} (1-2\varepsilon)^{|S|} \widehat{g}(S)^3,
$$

因子 $(1-2\varepsilon)^{|S|}$ 对高次 Fourier 谱施加指数阻尼，迫使任何显著优于随机猜测 $\tfrac12$ 的作弊表都必须把谱质量集中在极少数低阶坐标上；与并行重复定理（Raz 定理）拼装后，便产生最优的 3-比特线性 PCP。

> [!IMPORTANT] 定理 15.20（Hå{}stad 3-比特线性 PCP 与 $\mathsf{Max\text{-}3SAT}$ 紧不可近似性）
> 以下紧不可近似阈值成立：
>
> 1. **Hå{}stad 3-比特 PCP**：对任意常数 $\varepsilon\in(0, 1/4)$，有 $\mathsf{NP} = \mathsf{PCP}_{1-\varepsilon,\ 1/2+\varepsilon}[O(\log n), 3]$，且验证者每次测试均为 $\mathbb{F}_2$ 上涉及 $3$ 个互异证明位置的线性奇偶检验 $\pi_{i_1}\oplus\pi_{i_2}\oplus\pi_{i_3}=b$；由此以优于 $\tfrac12+\varepsilon$ 的近似比求解 $\mathsf{Max\text{-}E3LIN}$ 是 $\mathsf{NP}$-困难的。
> 2. **$\mathsf{Max\text{-}E3SAT}$ 与 $\mathsf{Max\text{-}3SAT}$ 的紧不可近似性**：对任意常数 $\varepsilon\in(0, 1/8)$，以优于 $\tfrac78+\varepsilon$ 的近似比在多项式时间内近似求解每条子句恰含 $3$ 个互异变元文字的 $\mathsf{Max\text{-}E3SAT}$ 问题（进而对一般 $\mathsf{Max\text{-}3SAT}$ 问题）是 $\mathsf{NP}$-困难的。在 $\mathsf{Max\text{-}E3SAT}$ 上，均匀随机赋值满足每条子句的期望比例恰为 $\tfrac78$，故只要 $\mathsf{P}\neq\mathsf{NP}$，该阈值已不可超越。

**证明.** 承接 (1) 证明(2)。任取常数 $\varepsilon\in(0, 1/8)$，由 (1) 与定理 15.17 的相同归约框架，对任意 $\delta\in(0, 1/4)$，区分一个每方程含 $3$ 个互异变量的 $\mathbb{F}_2$ 线性方程组系统 $\mathcal{L}=\{e_1,\dots,e_M\}$ 究竟满足“至少 $(1-\delta)M$ 个方程同时可满足”还是“至多 $(\tfrac12+\delta)M$ 个方程同时可满足”是 $\mathsf{NP}$-困难的。

将每个方程 $e_j$ 等价改写为 $4$ 条恰好含 $3$ 个互异变量的 3CNF 子句。具体而言，对偶校验方程 $x\oplus y\oplus z=0$，其全部 $4$ 个不满足赋值为 $(1,0,0),(0,1,0),(0,0,1),(1,1,1)$，对应 $4$ 条子句

$$
(\neg x\lor y\lor z),\quad (x\lor\neg y\lor z),\quad (x\lor y\lor\neg z),\quad (\neg x\lor\neg y\lor\neg z);
$$

对奇校验方程 $x\oplus y\oplus z=1$，同理取其余 $4$ 条互补子句 $(x\lor y\lor z)$、$(\neg x\lor\neg y\lor z)$、$(\neg x\lor y\lor\neg z)$、$(x\lor\neg y\lor\neg z)$。直接检验可知：

- 若赋值 $(x,y,z)$ 满足方程 $e_j$，则 $4$ 条子句全部为真（贡献 $4$）；
- 若赋值 $(x,y,z)$ 违背方程 $e_j$，则它恰好命中 $4$ 个禁止模式之一，从而恰好满足 $3$ 条子句（贡献 $3$）。

汇总全部 $4M$ 条子句构成 $\mathsf{Max\text{-}E3SAT}$ 实例 $\Phi$。若某赋值满足 $\alpha M$ 个线性方程，则它满足的子句比例精确为

$$
\frac{4(\alpha M) + 3(1-\alpha)M}{4M} = \frac{3+\alpha}{4}.
$$

取 $\delta \coloneqq \varepsilon \in (0, 1/8)$。当 $\mathcal{L}$ 属于是例（$\alpha\ge 1-\delta$）时，$\mathrm{val}(\Phi)\ge 1-\frac{\delta}{4}$；当 $\mathcal{L}$ 属于否例（$\alpha\le \tfrac12+\delta$）时，$\mathrm{val}(\Phi)\le \frac{7}{8}+\frac{\delta}{4}$。两情形之比满足

$$
\frac{\tfrac78+\tfrac{\delta}{4}}{1-\tfrac{\delta}{4}} - \frac{7}{8}
  = \frac{\tfrac{15}{32}\delta}{1-\tfrac{\delta}{4}}
  < \frac{15}{31}\varepsilon < \varepsilon,
$$

从而比值严格小于 $\tfrac78+\varepsilon$。故任何针对 $\mathsf{Max\text{-}E3SAT}$（或一般 $\mathsf{Max\text{-}3SAT}$）的 $(\tfrac78+\varepsilon)$-近似算法皆可区分 $\mathcal{L}$ 的两类情形，导致 $\mathsf{P}=\mathsf{NP}$。 $\blacksquare$

从 PCP 到紧不可近似性的逻辑链条可凝练为如下归约图：

```mermaid
flowchart LR
    n0_0["NP"]
    n0_1["PCP_1-ε,\frac12+ε[O(\log n),3]"]
    n1_0["\mathsfMax-3SAT (\tfrac78+ε)"]
    n1_1["\mathsfMax-E3LIN (\tfrac12+ε)"]
    n0_0 -->|"长码+Fourier"| n0_1
    n0_1 -->|"展开约束"| n1_1
    n1_1 -->|"1 方程→4 子句"| n1_0
```

顺带一提，定理 15.20(1) 中*不完美完备性* $1-\varepsilon$ 对线性测试不可避免：因为判定线性方程组是否 $100\%$ 可解只需在 $\mathbb{F}_2$ 上高斯消元，已在 $\mathsf{P}$ 中。

## 15.4 算法镜像：有限域 MLE、和校验协议与扩图误差放大

本节以自包含 Python 程序（固定种子 `2026`）把本章三大核心构造落为可复现实验：

1. 在素域 $\mathbb{F}_{1009}$ 上实现 $m=4$ 变量的多线性扩张求值（式 (15.2)），逐点验证 $\widetilde{f}(b)=f(b)$ 在全部 $16$ 个布尔点上严格一致；
2. 对 $m=4$ 变量、单变量次数 $d=2$ 的多项式 $g(x)=\widetilde{f}(x)\cdot(x_1+2x_2+3x_3+4x_4+1)$ 完整跑通交互式和校验协议，对比诚实证明者（$100\%$ 通过）与声称假和 $H+1$ 的恶意证明者（在 $2000$ 次随机挑战中检验其作弊逃脱率是否严守定理 15.11 的理论界 $md/p=8/1009\approx 0.00793$）；
3. 在 $64$ 顶点的 $8$-正则显式 Margulis–Gabber–Galil 扩图（${\mathbb{Z}}_8\times{\mathbb{Z}}_8$ 上带扭转仿射平移）上，对比独立重复（每次耗 $6$ 比特）与扩图游走放大（首步 $6$ 比特、后续每步仅 $3$ 比特）在坏集密度 $21/64\approx 0.328$ 下的经验误判率与随机比特开销。

### Python 有限域 MLE、交互式和校验与扩图游走误差放大

```python
import random
import numpy as np

P = 1009

def eval_mle(table, r):
    m = len(r)
    val = 0
    for idx, fv in enumerate(table):
        chi = 1
        for i in range(m):
            bit = (idx >> (m - 1 - i)) & 1
            chi = chi * (r[i] if bit else (1 - r[i])) % P
        val = (val + fv * chi) % P
    return val

def g_poly(table, r):
    lin = (r[0] + 2*r[1] + 3*r[2] + 4*r[3] + 1) % P
    return eval_mle(table, r) * lin % P

def poly_eval(coeffs, x):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % P
    return acc

def interp_deg2(y0, y1, y2):
    # 插值二次式过 (0,y0),(1,y1),(2,y2) mod P
    inv2 = (P + 1) // 2
    c0 = y0 % P
    c2 = (y2 - 2 * y1 + y0) * inv2 % P
    c1 = (y1 - c0 - c2) % P
    return (c0, c1, c2)

def true_round_poly(table, prefix, j, m):
    rem = m - 1 - j
    ys = []
    for xj in (0, 1, 2):
        s = 0
        for mask in range(1 << rem):
            suf = [
                (mask >> t) & 1 for t in reversed(range(rem))
            ]
            s = (s + g_poly(table, prefix + [xj] + suf)) % P
        ys.append(s)
    return interp_deg2(*ys)

def run_sumcheck(table, m, claim, cheat, rng):
    prefix, cur = [], claim % P
    for j in range(m):
        poly = true_round_poly(table, prefix, j, m)
        s01 = (poly_eval(poly, 0) + poly_eval(poly, 1)) % P
        if cheat and s01 != cur:
            # 恶意篡改一次项使 s(0)+s(1)=cur 以绕过和校验
            delta = (cur - s01) % P
            poly = (poly[0], (poly[1] + delta) % P, poly[2])
        chk = (poly_eval(poly, 0) + poly_eval(poly, 1)) % P
        if chk != cur:
            return False
        rj = rng.randrange(P)
        prefix.append(rj)
        cur = poly_eval(poly, rj)
    return cur == g_poly(table, prefix)

# 1. MLE 验证与和校验诚实 vs 恶意测试
rng = random.Random(2026)
m = 4
table = [rng.randrange(P) for _ in range(1 << m)]
for idx in range(1 << m):
    bits = [(idx >> (m - 1 - i)) & 1 for i in range(m)]
    assert eval_mle(table, bits) == table[idx]
true_sum = sum(
    g_poly(table, [(k >> (m - 1 - i)) & 1 for i in range(m)])
    for k in range(1 << m)
) % P
honest_ok = sum(
    run_sumcheck(table, m, true_sum, False, rng)
    for _ in range(200)
)
cheat_ok = sum(
    run_sumcheck(table, m, true_sum + 1, True, rng)
    for _ in range(2000)
)
assert honest_ok == 200
print(f"MLE verified on 16 bool pts; true_sum={true_sum}")
print(f"SumCheck honest={honest_ok}/200")
print(f"SumCheck cheat={cheat_ok}/2000 (bnd {4*2/P:.4f})")

# 2. 64 顶点 8-正则 Margulis 扩图游走 vs 独立重复误差放大
N = 64
adj = [[] for _ in range(N)]
for x in range(8):
    for y in range(8):
        u = x * 8 + y
        nbrs = [
            ((x + y) % 8, y), ((x - y) % 8, y),
            ((x + y + 1) % 8, y), ((x - y - 1) % 8, y),
            (x, (y + x) % 8), (x, (y - x) % 8),
            (x, (y + x + 1) % 8), (x, (y - x - 1) % 8),
        ]
        adj[u] = [a * 8 + b for a, b in nbrs]
mat = np.zeros((N, N))
for u in range(N):
    for v in adj[u]:
        mat[u, v] += 0.125
eigs = np.sort(np.abs(np.linalg.eigvalsh(mat)))
lam2 = float(eigs[-2])
bad = set(range(21))  # 坏集密度 21/64 = 0.3281 < 1/3
trials = 4000
print(f"Expander N=64 deg=8 |lam2|={lam2:.4f}")
for k in (5, 11, 21):
    err_iid, err_walk = 0, 0
    for _ in range(trials):
        iid_hits = sum(
            rng.randrange(N) in bad for _ in range(k)
        )
        if iid_hits > k // 2:
            err_iid += 1
        v = rng.randrange(N)
        hits = int(v in bad)
        for _ in range(k - 1):
            v = adj[v][rng.randrange(8)]
            hits += int(v in bad)
        if hits > k // 2:
            err_walk += 1
    b_iid, b_walk = 6 * k, 6 + 3 * (k - 1)
    print(f"k={k:2d}: iid={err_iid/trials:.4f}({b_iid:3d}b)"
          f" walk={err_walk/trials:.4f}({b_walk:2d}b)")
```

**实际运行输出与解读**：

```text
MLE verified on 16 bool pts; true_sum=558
SumCheck honest=200/200
SumCheck cheat=6/2000 (bnd 0.0079)
Expander N=64 deg=8 |lam2|=0.8336
k= 5: iid=0.1875( 30b) walk=0.2855(18b)
k=11: iid=0.1168( 66b) walk=0.2377(36b)
k=21: iid=0.0500(126b) walk=0.1795(66b)
```

实验结果清晰印证了本章三条理论规律：(1) 多线性扩张在全部 $16$ 个布尔点上无误差还原函数表，真实总和为 $558$，且 $200$ 轮诚实和校验以 $100\%$ 完备性通过；(2) 恶意证明者篡改首轮一次项伪造假和时，在 $2000$ 次试验中仅逃脱 $6$ 次（经验概率 $0.0030$），严格低于定理 15.11 的理论可靠性上界 $md/p = 8/1009 \approx 0.0079$；(3) 对于 $64$ 顶点的 $8$-正则 Margulis–Gabber–Galil 扩图，实测归一化第二特征值 $|\lambda_2|=0.8336 < \frac{5\sqrt{2}}{8}\approx 0.8839$；在坏集密度 $21/64\approx 0.328$ 下，当重复次数增至 $k=21$ 时，扩图游走将随机比特消耗从 $126$ 比特压缩至 $66$ 比特（节省近半），同时误判率从 $0.2855$ 单调下降至 $0.2377$ 与 $0.1795$，直观展现了谱隙 $|\lambda_2|$ 对随机比特与衰减速率之间折中的定量支配。

> [!NOTE] 多维视角与跨卷贯通：从 Fourier 谱到现代零知识证明
> 1. **与谱图论和布尔分析的贯通**：命题 15.2(2) 的省币误差放大直接调用第 6 章的扩图谱隙，而定理 15.20 的长码测试则以第 5 章布尔 Fourier 系数 $\widehat{g}(S)$ 与 Parseval 恒等式为核心工具，展示了调和分析在计算复杂度下界证明中的作用。
> 2. **与代数复杂度和现代密码协议的贯通**：和校验协议本质上是第 14 章 Schwartz–Zippel 恒等检验在多轮条件期望上的动态展开；而多线性扩张（MLE）、和校验协议与低次 PCP/IOP 进一步演化为第 19 章现代简洁零知识证明系统（如 GKR 协议、ZK-SNARK 与 STARK）的底层验证骨架。

## 本章习题

1. **15.1** **[基础]**  (a) 在一个 $m=10$ 变量、每变量次数 $d=2$、有限域大小 $|\mathbb{F}|=1009$ 的和校验协议中，给出可靠性误差上界；(b) 若一个 $\mathsf{RP}$ 算法被独立运行 $k=5$ 次且只要有一次接受就输出接受，给出两侧误判率上界。
2. **15.2** **[基础]**  严格证明 $\mathsf{ZPP} = \mathsf{RP} \cap \mathsf{coRP}$（包括由期望多项式时间零误差算法构造 $\mathsf{RP}/\mathsf{coRP}$ 算法的 Markov 截断，以及反向交替运行的期望步数界）。
3. **15.3** **[进阶]**  说明在和校验协议每轮中验证者为何*必须*检验 $\deg(s_j)\le d$：设有限域 $|\mathbb{F}|=p>2$，真实和为 $H$，作弊者宣称假和 $H'\neq H$。利用 Lagrange 插值显式构造一个次数至多 $p-1$ 的单变量多项式 $s_1\in\mathbb{F}_p[X]$，使其满足 $s_1(0)+s_1(1)=H'$，同时在全部 $p-2$ 个非布尔点 $r\in\mathbb{F}_p\setminus\{0,1\}$ 处严格满足 $s_1(r)=g_1(r)$，从而使验证者接受假和的概率高达 $1-\tfrac{2}{p}$。
4. **15.4** **[进阶]**  验证定理 15.20 中奇校验方程 $x\oplus y\oplus z=1$ 所对应的 $4$ 条 3CNF 子句在满足方程时全真、违背方程时恰有 $3$ 条为真；并解释为何若存在*完美完备性*的 $3$-比特线性 PCP（即 $\mathsf{NP}=\mathsf{PCP}_{1,1/2+\varepsilon}[O(\log n),3]$ 且所有检查均为 $\mathbb{F}_2$ 线性方程），将直接导致 $\mathsf{P}=\mathsf{NP}$。
5. **15.5** **[挑战]**  设验证者使用 $r=c\log_2 n$ 个随机比特并对证明作至多 $q$ 次*自适应*二元查询（后一次查询位置可依赖先前读取的比特值）。(a) 说明为何仍可在多项式时间内归约为 $\mathsf{Gap}\text{-}q'\mathsf{CSP}$（其中 $q'\le 2^q-1$），并解释为何保留约束重数不可或缺；(b) 给出 FGLSS 冲突图构造，证明常数间隙 PCP 蕴含最大独立集问题的常数因子不可近似性。
6. **15.6** **[编程]**  编写自包含 Python 程序在素域 $\mathbb{F}_{17}$ 上完成两项实验：(a) 对二元多项式 $g(x,y)=xy+x+2y$，验证诚实和校验转录（$H=7, g_1(x)=3x+2$），再对假声明 $H'=8$ 构造一次伪造多项式 $\tilde{s}_1(x)=g_1(x)+x$，穷举全部 $r\in\mathbb{F}_{17}$ 验证其恰仅在 $r=0$ 逃脱（概率 $1/17$）；(b) 对 $k$ 层嵌套全称量词作用下的 $z$-一次式，分别计算不加降次算子 $R_z$ 与施加 $R_z$ 后的多项式次数（$k=1,\dots,5$），并在 $\mathbb{F}_{17}$ 上数值核验 $R_z(z^2)=z$ 与 $z^2$ 在 $\{0,1\}$ 上一致但在非布尔点上相异。
