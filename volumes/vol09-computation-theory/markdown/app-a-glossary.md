# 附录 A 计算理论核心术语中英对照与“定义—复杂度—代码”速查词典

本附录按全卷十编结构汇总计算理论、组合数学、逻辑、复杂性、量子信息与现代密码的核心术语。每一行并列同一概念的三重视角：**数学定义与核心定理**给出严格公理化表述或极值/等价定理；**结构与复杂度刻画**指明所属复杂度类、渐近主项或对偶结构；**Rust / Python 速查与反例**给出可落地实现要点或用以警示直觉误区的典型反例。记号与正文完全一致：$\log$ 默认以 $2$ 为底（形式幂级数中表形式自然对数），$\mathbb{F}_q$ 为有限域，$\ket{\psi}$ 为量子纯态。

## 第一编：计数组合与解析组合学（第 1–2 章）




**表 A.1：第一编核心术语与“定义—结构—代码”速查表（第 1–2 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 形式幂级数环 Formal Power Series Ring | $R[[z]]$ 上加法与 Cauchy 卷积；$A(z)$ 可逆 $\iff [z^0]A(z)\in R^\times$ | Newton 倍增求逆 $B_{k+1}\equiv B_k(2-AB_k)\pmod{z^{2^{k+1}}}$ | Rust `fps_inv` 模 $998\,244\,353$；$\sum n!z^n$ 形式有效但复收敛半径为 $0$ |
| 普通与指数生成函数 OGF / EGF | $A(z)=\sum a_n z^n$（无标号）；$\widehat{A}(z)=\sum a_n z^n/n!$（有标号） | 指数公式 $\widehat{A}=\exp(\widehat{C})$ 联系集合与连通分量 | 标号连通图 $C=\log(\sum 2^{\binom{n}{2}}z^n/n!)$；切勿混用 OGF 与 EGF 卷积 |
| 关联代数与 Möbius 反演 Incidence Algebra / Möbius | 局部有限偏序集上卷积 $(f*g)(x,y)=\sum_{x\le z\le y}f(x,z)g(z,y)$，$\mu=\zeta^{-1}$ | $g=f*\zeta \iff f=g*\mu$；布尔格 $\mu(S,T)=(-1)^{\|T\setminus S\|}$ | 非局部有限偏序集卷积和发散；数论整除偏序还原经典 $\mu(n)$ |
| Sperner 与 Dilworth 定理 Sperner / Dilworth | 布尔格最大反链 $\binom{n}{\lfloor n/2\rfloor}$；一般偏序集最大反链 $=$ 最小链覆盖 | LYM 不等式推 Sperner；Dilworth 等价二分图 König 定理 | 构造反链仅取中层；$n$ 为奇数时存在两个等大中层反链 |
| Burnside 与 P\'olya 定理 Burnside / P\'olya | $\|X/G\|=\frac{1}{\|G\|}\sum_{g\in G}\|X^g\|$；着色数 $=Z_G(q,\dots,q)$ | 轮换指标 $Z_G$ 按群元轮换型展开 | Rust 精确 `u128` 算 $C_n, D_n$ 颈链并与暴力最小表示核验 |
| Joyal 组合种与 LGV 引理 Species / LGV Lemma | 组合种以函子统一 OGF/EGF；无圈有向图不相交路径族计数等于路径矩阵行列式 $\det(e(u_i,v_j))$ | 交叉对合抵消所有相交路径；经 Jacobi–Trudi 恒等式直连 Schur 多项式 | 须满足相容配对顺序条件；若非恒等置换也能无交叉连接则行列式带符号项 |
| RSK 对应与 Young 表 RSK / Young Tableaux | 非负整数矩阵双射于同形半标准 Young 表偶 $(P,Q)$，排列满足 $\sum_\lambda (f^\lambda)^2=n!$ | Schensted 行插入导出 Cauchy 恒等式 $\prod(1-x_iy_j)^{-1}=\sum s_\lambda(x)s_\lambda(y)$ | 排列插入表首行长度等于最长递增子序列（LIS），支持 $O(n\log n)$ 耐心排序 |
| 符号方法 Symbolic Method | 组合类算子 $\mathrm{SEQ}, \mathrm{SET}, \mathrm{CYC}, \mathrm{MSET}$ 直接转译为生成函数方程 | 无标号 $\mathrm{SEQ}(\mathcal{A})\mapsto (1-A)^{-1}$；有标号 $\mathrm{SET}\mapsto \exp$ | 一般平面有根树 $\mathcal{T}=\mathcal{Z}\times\mathrm{SEQ}(\mathcal{T})$ 直接解出 Catalan 数 |
| Pringsheim 与迁移定理 Pringsheim / Transfer | 非负系数级数主奇点必在正实轴 $\rho$；$(1-z/\rho)^{-\alpha}$ 迁移出 $\rho^{-n}n^{\alpha-1}/\Gamma(\alpha)$ | Hankel 围道决定次主导阶与误差 $O(\rho^{-n}n^{\alpha-2})$ | 存在多主奇点（如 $(1-z^2)^{-1}$）时周期振荡导致单奇点公式失效 |
| 鞍点法与 Hayman 容许性 Saddle Point / Hayman | 沿过正实鞍点 $r$（$rA'(r)/A(r)=n$）的圆周积分取高斯主项 | 导出 Stirling 公式与 Hardy–Ramanujan 分拆数渐近 | Python 复圆周梯形法数值 Cauchy 积分高精度提取 $[z^n]A(z)$ |

## 第二编：极值、概率、加性组合与谱图论（第 3–6 章）




**表 A.2：第二编核心术语速查表之一：极值图论、集合系与组合设计（第 3 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| Ramsey 与 Hales–Jewett Ramsey / Hales–Jewett | $R(s,t)$ 为使任意红蓝边着色含红 $K_s$ 或蓝 $K_t$ 的最小顶点数；Hales–Jewett 证高维立方必有单色组合直线 | $2^{k/2}\lesssim R(k,k)\le \binom{2k-2}{k-1}$；Hales–Jewett 一步推出 van der Waerden 定理 | $R(3,3)=6, R(3,4)=9$；Rust 局部搜索构造无单色团证下界 |
| Tur\'an 与 ESS 定理 Tur\'an / Erd\H{o}s–Stone | 不含 $K_{r+1}$ 的最大边数由平衡 $r$-部图实现；$\mathrm{ex}(n,H)=(1-\frac{1}{\chi(H)-1}+o(1))\binom{n}{2}$ | 非二分图极值密度由色数决定，二分图退化为 $o(n^2)$ | $K_{2,2}=C_4$ 极值边数为 $\Theta(n^{3/2})$，不适用非退化渐近式 |
| Szemerédi 正则性引理 Szemerédi Regularity | 任意大图可划分为常数块，使几乎所有块对 $\varepsilon$-正则 | 能量增量至多 $O(\varepsilon^{-5})$ 轮，块数呈指数塔上界 | 推导出三角形移除引理与 Roth 3-AP；塔式界无法降至初等函数 |
| 奇偶城与 Shearer 熵法 Oddtown / Shearer | 奇大小且两两偶交集族至多 $n$ 个（$\mathbb{F}_2^n$ 线性无关）；$kH(X)\le \sum H(X_{S_i})$ | 线性代数维度界与熵次可加性提供简洁组合上界 | Python $\mathbb{F}_2$ 秩检验奇偶城；Shearer 一步证三角形数 $\le (2m)^{3/2}/6$ |
| EKR、Kruskal–Katona 与向日葵 EKR / KK / Sunflower | $n\ge 2k$ 时相交 $k$-均匀族最大为 $\binom{n-1}{k-1}$；影子 $\|\partial\mathcal{F}\|$ 由初段极小化；大族必含 $w$-瓣向日葵 | Katona 环排列证 EKR；KK 级联界控制层间扩张；向日葵引理支撑单调电路下界 | $n<2k$ 时任意两 $k$-集必交，EKR 退化为 $\binom{n}{k}$；向日葵界已由 ALWZ 改进 |
| Robertson–Seymour 图子式 Graph Minors / Grid Minor | 有限图在子式偏序下构成良拟序（WQO），任意子式封闭族仅有有限禁用子式 | 高树宽必含大网格子式；任意子式封闭族成员判定均落入 $O(n^3)$ 多项式时间 | 平面图禁 $K_5,K_{3,3}$（Kuratowski/Wagner）为其特例；良拟序证明本身非构造 |
| 完美图与 Lov\'asz $\vartheta$ 函数 Perfect Graph / Lov\'asz $\vartheta$ | 强完美图定理：图完美 $\iff$ 无奇洞与奇反洞；三明治界 $\omega(G)\le \vartheta(\overline{G})\le \chi(G)$ | $\vartheta$ 可经半正定规划（SDP）多项式时间求解，在完美图上精确给出 $\alpha$ 与 $\chi$ | $C_5$ 是最小非完美图，$\omega=2<\chi=3$ 而 $\vartheta(C_5)=\sqrt{5}$ |
| 区组设计 BIBD 与 Fisher BIBD / Fisher Inequality | $(v,k,\lambda)$-BIBD 满足 $bk=vr$ 与 $\lambda(v-1)=r(k-1)$；非退化设计必满足 $b\ge v$ | 关联阵 $MM^\top=(r-\lambda)I+\lambda J$ 满秩立证 Fisher；Steiner 系取 $\lambda=1$ | 正交拉丁方等价有限射影平面；$6$ 阶欧拉三十六军官问题无正交解 |




**表 A.3：第二编核心术语速查表之二：概率方法、加性组合与布尔分析（第 4–5 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 一阶矩与二阶矩方法 First / Second Moment | $\mathbb{P}[X\ge 1]\le \mathbb{E}[X]$；$\mathbb{P}[X>0]\ge \frac{(\mathbb{E} X)^2}{\mathbb{E}[X^2]}$ | 刻画随机图 $G(n,p)$ 子图出现与孤立点 $\frac{\ln n}{n}$ 尖锐阈值 | $\mathbb{E}[X]\to\infty$ 不保证 $\mathbb{P}[X>0]\to 1$（须控方差 $\operatorname{Var}(X)=o(\mathbb{E}[X]^2)$） |
| Lov\'asz 局部引理与 MT LLL / Moser–Tardos | 坏事件依赖度有限且满足局部权衡时，全不发生概率严格为正 | Moser–Tardos 随机重采样期望步数 $\le \sum \frac{x_i}{1-x_i}$ | Rust 见证树重采样解 $k$-SAT；打破对称性时须验证有向依赖图 |
| $G(n,p)$ 巨分支相变 Giant Component Phase | $p=c/n$：$c<1$ 最大分支 $O(\ln n)$，$c>1$ 涌现线性规模巨分支 | Galton–Watson 分支过程灭绝概率不动点 $q=e^{-c(1-q)}$ | Rust 并查集扫描 $c\in[0.5,2.0]$ 复现 $c=1$ 处二阶相变 |
| Roth 定理与切片秩 Roth / Slice Rank | 无 3-AP 子集密度趋零；$\mathbb{F}_3^n$ 中无 3-AP 的 Cap Set 大小 $\le 2.756^n$ | 有限阿贝尔群 Fourier 密度增量与三阶张量切片秩界 | Cap Set 上界在 $\mathbb{F}_3^n$ 获指数改进，避免正则性引理塔式损失 |
| Gowers 范数与 Szemerédi Gowers $U^k$ / Szemerédi | 迭代离散乘法导数定义一致范数 $\\|f\\|_{U^k}$；广义 von Neumann 界以 $U^{k-1}$ 控制 $k$-AP 计数 | $U^2$ 等价 Fourier $L^4$ 范数，高阶 $U^k$ 逆定理（幂零序列）支撑 Szemerédi 与 Green–Tao | 仅控 $U^2$ 无法控制 $4$-AP（二次相位 $e^{2\pi i x^2/N}$ 的 $U^2$ 极小却有高 $U^3$ 相关性） |
| Walsh–Hadamard 展开 Walsh–Hadamard | $f:\{-1,1\}^n\to{\mathbb{R}}$ 展开为 $\sum_S \widehat{f}(S)\chi_S$，满足 Parseval $\sum \widehat{f}(S)^2=\mathbb{E}[f^2]$ | 总影响力 $I(f)=\sum \|S\|\widehat{f}(S)^2$；噪声稳定 $\operatorname{Stab}_\rho(f)=\sum \rho^{\|S\|}\widehat{f}(S)^2$ | Rust 原地 $O(n 2^n)$ FWHT 精确计算多数/奇偶/部落函数谱权重 |
| 超压缩与 KKL 定理 Hypercontractivity / KKL | $\\|T_\rho f\\|_q\le \\|f\\|_p$（$\rho\le\sqrt{\frac{p-1}{q-1}}$）；平衡布尔函数必有变量影响力 $\Omega(\frac{\log n}{n})$ | 揭示低次布尔函数尾集中与投票规则不可均权 | 部落函数（Tribes）各变量影响力均为 $\Theta(\frac{\log n}{n})$，达到 KKL 下界 |
| BLR 线性测试与 Arrow BLR Test / Arrow | 随机验 $f(x)f(y)=f(xy)$ 接受率 $\frac{1}{2}+\frac{1}{2}\sum\widehat{f}(S)^3$；非独裁投票必出 Condorcet 环 | $3$-查询局部性质检测；Arrow 定理由 3 次谱系数直接推出 | 仅测少数点无法区分远于线性的高次函数，须靠 Fourier 极大系数 |
| 单调性与分布检测 Monotonicity / Distribution Test | 布尔超立方体边检测器以 $O(n/\varepsilon)$ 查询测单调性；碰撞计数以 $O(\sqrt{n}/\varepsilon^2)$ 样本测均匀/同一性 | 突破学习分布所需的线性 $\Omega(n)$ 样本门槛，匹配 $\Omega(\sqrt{n}/\varepsilon^2)$ 下界 | 均匀性检验样本不可少于生日碰撞临界点 $\sqrt{n}$；一般同一性经平展归约至均匀性 |




**表 A.4：第二编核心术语速查表之三：谱图论、谱稀疏化与扩图（第 6 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 图 Laplacian 与 Cheeger Graph Laplacian / Cheeger | $L=D-A$，$\mathcal{L}=I-D^{-1/2}AD^{-1/2}$；$\frac{h^2}{2}\le \lambda_2(\mathcal{L})\le 2h$ | 扫面割按第二特征向量排序在 $O(m+n\log n)$ 找到 $\sqrt{2\lambda_2}$ 稀疏割 | 哑铃图 $\lambda_2=O(n^{-2})$ 导致混合极慢；完全图 $K_n$ 谱隙最大 |
| 谱稀疏化与 BSS 定理 Spectral Sparsification / BSS | 稀疏子图满足 $(1-\varepsilon)L_G\preceq L_H\preceq(1+\varepsilon)L_G$；有效电阻采样 $O(n\log n/\varepsilon^2)$ 边，BSS 达线性 $O(n/\varepsilon^2)$ | 同时在 $1\pm\varepsilon$ 内保全部特征值、割容量与有效电阻；BSS 借双障碍势函数构造 | 均匀抽边会遗漏哑铃图关键桥边；Foster 恒等式 $\sum w_e R_{\mathrm{eff}}(e)=n-1$ 归一概率 |
| 近线性 Laplacian 求解器 Near-Linear Laplacian Solver | 求解对称对角占优（SDD）与图 Laplacian 方程 $L_Gx=b$ 至精度 $\varepsilon$ 仅需 $\widetilde{O}(m\log(1/\varepsilon))$ | 低伸展生成树预处理 + 稀疏 Cholesky Schur 补稀疏化 + JL 投影批量估有效电阻 | 突破稠密消元 $O(n^3)$ 瓶颈，是现代近线性最大流与内点法底层引擎 |
| Expander Mixing 与扩图 Expander Mixing / Zig-Zag | $\|e(S,T)-\frac{d}{n}\|S\|\|T\|\|\le \lambda\sqrt{\|S\|\|T\|}$；Alon–Boppana $\lambda\ge 2\sqrt{d-1}-o(1)$ | Ramanujan 图达谱下界；Zig-Zag 积组合构造常度显式扩图 | Python 实算 Paley 图、随机正则图与 Zig-Zag 谱隙及懒惰游走混合 |

## 第三编：组合优化、近似算法与算法博弈论（第 7–9 章）




**表 A.5：第三编核心术语速查表之一：网络流、匹配与动态数据结构（第 7 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 摊还势能与动态数据结构 Amortized / Dynamic DS | 势能法 $\hat{c}_i=c_i+\Phi(D_i)-\Phi(D_{i-1})$，由 $\Phi(D_n)\ge\Phi(D_0)$ 保证摊还和上界真实总代价 | Fibonacci 堆 $O(1)$ 均摊减键优化 Dijkstra；伸展树与 Link-Cut 动态树均摊 $O(\log n)$ | 单步最坏复杂度常为 $O(n)$；势能函数须始终非负以防透支信用 |
| 势能重权与最大流最小割 Potential / Max-Flow Min-Cut | $w_h(u,v)=w(u,v)+h(u)-h(v)\ge 0$；最大流值 $=$ 最小 $s$-$t$ 割容量（整性定理） | Johnson $O(VE+V^2\log V)$；Dinic $O(V^2E)$，单位顶点容量 $O(E\sqrt{V})$ | 无理容量下 Ford–Fulkerson 可不终止；Rust Dinic 提取残量网最小割 |
| 最小费用流与 Push–Relabel Min-Cost Flow / Push–Relabel | 可行流最优 $\iff$ 残量网无负费圈 $\iff$ 存在势能满足约化费用互补松弛；预流按高度标签局部推进 | 连续最短路配合势能重权保持边权非负；最高标号 Push–Relabel 达 $O(V^2\sqrt{E})$ | 若初图含负费用圈不能直接跑 Dijkstra，须先消圈或以 Bellman–Ford 建初始势能 |
| 匹配对偶与带花树 Matching Duality / Blossom | 二分图最大匹配 $=$ 最小点覆盖（König）；一般图由 Tutte–Berge 奇分量刻画 | Edmonds 带花树收缩奇环使一般图最大匹配落入 $\mathsf{P}$ | 非二分图奇环 $C_3$ 使最小点覆盖大于最大匹配（$2>1$） |
| Birkhoff–von Neumann 定理 Birkhoff–von Neumann | $n\times n$ 双随机矩阵多面体的全部极点恰为 $n!$ 个置换矩阵，任意双随机阵皆为置换阵凸组合 | 由 Hall 定理归纳分解；体现二分匹配约束全幺模整性与概率调度分解 | 非二分图分数匹配存在半整数极点（如奇环 $C_3$ 边全取 $1/2$），须加奇集花不等式 |




**表 A.6：第三编核心术语速查表之二：拟阵、次模优化与在线/流式算法（第 8 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 拟阵与拟阵交 Matroid / Intersection | 遗传性与交换公理；Rado–Edmonds 贪心最优 $\iff$ 拟阵；$\max\|I\|=\min_A(r_1(A)+r_2(E\setminus A))$ | 两拟阵交多项式可解（辅助有向图最短增广路），三拟阵交 $\mathsf{NP}$-难 | Rust 图拟阵 $\times$ 划分拟阵求彩虹生成树；非拟阵上贪心失效 |
| Tutte 多项式 Tutte Polynomial | $T_M(x,y)=\sum_{A\subseteq E}(x-1)^{r(E)-r(A)}(y-1)^{\|A\|-r(A)}$，满足删缩递推与唯一普适性 | 特化涵盖生成树数 $T(1,1)$、色多项式、流多项式、网络可靠度与 Potts 配分函数 | 除少量特殊点与双曲线外，一般点精确求值均为 $\sharpP$-难 |
| 次模函数与 Lov\'asz 延拓 Submodularity / Lov\'asz | 边际递减 $f(A\cup\{e\})-f(A)\ge f(B\cup\{e\})-f(B)$；$f$ 次模 $\iff$ Lov\'asz 延拓为凸 | 单调次模最大化贪心达 $(1-1/e)$，且信息论最优 | 非单调次模须改用随机双贪心；连续多线性延拓支持拟阵约束 |
| 原始-对偶与在线竞争比 Primal-Dual / Competitive | 同步抬升对偶变量构造近似解；在线算法代价相对离线最优之最坏比值 | 顶点覆盖 2-近似；确定分页 $\ge k$-竞争，随机 Marking 与在线覆盖规划达 $O(\ln k)$ | Python 对比 LRU/FIFO/Marking；随机滑雪最优竞争比 $\frac{e}{e-1}$ |
| $k$-服务器与度量嵌入 $k$-Server / Metric Embeddings | 一般度量 $k$-服务器确定下界 $k$，直线双覆盖 $k$-竞争、工作函数 $2k-1$；Bourgain 欧氏嵌入与 FRT 概率树嵌入期望失真 $O(\log n)$ | 概率树嵌入把一般度量割与在线问题约化到树上，衔接最优近似与竞争算法 | 扩图最短路度量无法以 $o(\log n)$ 失真嵌入任何欧氏空间或树分布 |
| 流式草图算法 Streaming Sketches | 单遍亚线性空间估流统计量：AMS $4$-独立估 $F_2$、FM/HyperLogLog 估基数 $F_0$、Count-Min 估点频 | 仅占 $O(\varepsilon^{-2}\log\delta^{-1})$ 或 $O(\varepsilon^{-1}\log\delta^{-1})$ 空间，线性草图支持合并与删除 | 单遍精确算 $F_0$ 或最大频率 $F_\infty$ 有通信复杂度 $\Omega(n)$ 空间下界 |




**表 A.7：第三编核心术语速查表之三：算法博弈、机制设计、差分隐私与共识（第 9 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| Nash 均衡与平滑性 PoA Nash / Smoothness PoA | 单方偏离无严格收益；$(\lambda,\mu)$-平滑性直接推出 $\mathrm{PoA}\le \frac{\lambda}{1-\mu}$ | 仿射拥塞路由 $\mathrm{PoA}\le 4/3$；乘法权重无悔经验分布收敛至 CCE | Braess 悖论：加零延迟新边反而使均衡延迟从 $1.5$ 恶化至 $2$ |
| 相关均衡、SPE、贝叶斯与 ESS CE / SPE / Bayesian / ESS | 相关均衡（CE）无条件改选收益；扩展式 SPE 逆向归纳；贝叶斯均衡处理私人类型；ESS 抗小比例变异入侵 | $\mathrm{NE}\subseteq\mathrm{CE}\subseteq\mathrm{CCE}$，CE 可多项式 LP 求解；内点 ESS 在复制者动力学下渐近稳定 | 非完美信息 Nash 均衡可含不可信威胁；纯策略 ESS 未必存在（如石头剪刀布） |
| VCG 与 Myerson 最优拍卖 VCG / Myerson Auction | VCG 按外部性定价满足 DSIC；Myerson 最大化期望虚拟估值 $\phi_i(v_i)$ | 单物品正则分布由带保留价的二价拍卖实现收益最优 | Python 实测 VCG 组合拍卖与 Myerson 保留价收益提升 |
| Gibbard–Satterthwaite 与公平分配 Gibbard–Satterthwaite / Fair Division | 无支付下 $\ge 3$ 候选项的满射防策略社会选择函数必为独裁；无嫉妒切蛋糕存在有限协议 | 揭示无货币机制设计根本障碍，阐明 VCG 为何依赖准线性货币转移 | 偏好限于单峰（single-peaked）时，中位数投票器可防策略且非独裁 |
| 合作博弈核与 Shapley 值 Core / Shapley Value | 核要求任一联盟分得不低于 $v(S)$；Shapley 值按随机排列平均边际贡献唯一满足四公理 | Bondareva–Shapley 定理以平衡族刻画核非空；凸博弈核必非空且含 Shapley 值 | 多数投票博弈核为空集；Shapley 值一般精确求值为 $\sharpP$-难 |
| 差分隐私与组合定理 Differential Privacy / RDP | 相邻库输出概率满足 $e^\varepsilon$ 乘性与 $\delta$ 加性界；Laplace/高斯机制依全局敏感度 $\Delta_1/\Delta_2$ 加噪 | 具后处理不变性、顺序基础与 $\sqrt{k}$ 高级组合及 Rényi 差分隐私（RDP）紧累积 | 过量高精度线性查询会触发 Dinur–Nissim 数据库重构攻击 |
| FLP 不可能性与 BFT 下界 FLP / Byzantine $3f+1$ | 异步网络容忍 1 个崩溃即无确定性终止共识；拜占庭容错需 $n\ge 3f+1$ | 双价配置归谬证 FLP；三分区裂脑论证证 $3f+1$ 下界 | 部分同步（GST 后）或随机化可绕过 FLP 确定性障碍 |

## 第四编：数理逻辑、证明论与可计算性（第 10–11 章）




**表 A.8：第四编核心术语速查表之一：数理逻辑、模型论、证明论与集合论（卷二·第 1 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 一阶完备性与紧致性 Completeness / Compactness | $T\models\varphi \iff T\vdash\varphi$（Henkin 构造）；有限子集皆可满足 $\Rightarrow T$ 可满足 | Löwenheim–Skolem 推出任意无限理论均有可数模型与非标准算术 | 二阶逻辑丧失紧致性与完备性；语义完备 $\neq$ 理论可判定 |
| EF 往返博弈与 Ł{}o\'s 超积 EF Games / Ultraproducts | 复写者 $k$ 轮必胜 $\iff$ 量词深度 $\le k$ 一阶等价；Ł{}o\'s 定理：超积满足 $\varphi\iff$ 几乎处处坐标满足 $\varphi$ | EF 博弈专证一阶不可表达性（连通性/奇偶性）；超积直构非标准实数与证紧致性 | 有限局域同构无法捕获全局连通性；非主超滤存在性依赖选择公理 |
| Morley 范畴性与稳定性 Morley Categoricity / Stability | 可数完全理论若在某不可数基数范畴，则在一切不可数基数皆范畴；Ryll–Nardzewski 刻画 $\aleph_0$-范畴 | 稳定性按类型数分层分类模型；$o$-极小结构（如实闭域 ${\mathbb{R}}$）定义子集仅为有限区间并 | $\mathrm{DLO}$ 仅 $\aleph_0$-范畴而非不可数范畴；$\mathrm{ACF}_0$ 不可数范畴但有 $\aleph_0$ 个可数模型 |
| 切消定理与量词消去 Cut Elimination / QE | Gentzen 矢列演算中任意证明可消去 Cut 规则（子公式性质）；Presburger/RCF 可消量词 | 切消带来一致性证明与插值定理；`DPLL(T)` 耦合 SAT 与理论求解 | Python 自包含迷你 `DPLL(T)`（差分逻辑负环 + 同余闭包 EUF） |
| 对角引理与不完备定理 Diagonal Lemma / Gödel | 足够强算术中任意公式 $\psi$ 有不动点 $\theta\leftrightarrow\psi(\ulcorner\theta\urcorner)$ | 一致可枚举扩张必不完备（第一定理）且不可自证一致（第二定理） | Tarski 定理：算术真理谓词不可定义；Löb 定理 $\mathrm{PA}\vdash\mathrm{Pr}(\ulcorner\varphi\urcorner)\to\varphi\Rightarrow\mathrm{PA}\vdash\varphi$ |
| 序数 $\varepsilon_0$、逆向数学与 $\mathbf{GL}$ Ordinal $\varepsilon_0$ / Reverse Math / GL | Gentzen 用至 $\varepsilon_0$ 无量词超限归纳证 $\mathrm{PA}$ 一致；逆向数学五大系统校准公理强度；Solovay 证 $\mathbf{GL}$ 完备刻画可证性 | $\mathbf{GL}$ 对应有限反自反传递（或传递逆良基）Kripke 框架；$\mathrm{WKL}_0/\mathrm{ACA}_0$ 精确等价经典分析核心定理 | $\mathrm{PA}$ 无法自证至 $\varepsilon_0$ 的超限归纳，印证第二不完备定理序数边界 |
| 可构造宇宙 $L$ 与 Cohen 力迫 Constructible $L$ / Forcing | Gödel 内模型 $L$ 证 $\mathrm{AC}$ 与 $\mathrm{GCH}$ 相对一致；Cohen 通有扩张 $M[G]$ 证 $\neg\mathrm{CH}$ 与 $\neg\mathrm{AC}$ 相对一致 | 确立连续统假设 $\mathrm{CH}$ 独立于 $\mathrm{ZFC}$；Martin 证所有 Borel 博弈皆决定 | 力迫扩张不增新序数，通过反链条件（c.c.c.）保基数不坍缩 |




**表 A.9：第四编核心术语速查表之二：自动机、程序验证与递归论（第 10 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| Myhill–Nerode 与 Büchi Myhill–Nerode / Büchi | $L$ 正则 $\iff$ 右同余等价类有限，类数 $=$ 最小 DFA 状态数；$\omega$-正则由 Büchi 接受环刻画 | LTL 模型检验归约为乘积自动机可达接受强连通分量（嵌套 DFS） | 存在满足泵引理的非正则语言；Rust 实现嵌套 DFS 抓 LTL 反例 |
| 树/奇偶自动机与 $\mathrm{MSO}$ Tree–Parity / MSO | Büchi–Elgot–Trakhtenbrot 证有限字正则 $\iff\mathrm{MSO}$；Rabin 树与奇偶自动机刻画无限树 $\mathrm{MSO}$ | 奇偶博弈无记忆决定性推出树自动机补闭性与二阶理论 $\mathrm{S2S}$ 可判定性 | 允许二元关系量化的完整二阶逻辑不可判定，仅一元集合量化保持可判定 |
| 互模拟、$\mu$-演算与分离逻辑 Bisimulation / $\mu$-Calculus / Sep. | 互模拟刻画分支行为等价；模态 $\mu$-演算以不动点 $\mu,\nu$ 统一 CTL/LTL；Hoare 与分离合取 $*$ 刻画堆不相交所有权 | 模态 $\mu$-演算模型检验等价奇偶博弈（拟多项式时间）；分离逻辑框架规则支撑局部验证 | 迹等价弱于互模拟；经典 Hoare 逻辑忽略指针别名（aliasing）即失效 |
| 图灵机与 Church–Turing Turing Machine / Equivalence | 有限控制 + 无限读写带；通用图灵机可模拟任意编码机，等价 $\lambda$-演算与部分递归 | 停机问题对角不可判定；Rice 定理：任意非平凡语义性质皆不可判定 | Rust 通用单带机跑 3 状态 Busy Beaver；语法性质（如状态数）可判定 |
| Kleene 递归、图灵度与优先权 Kleene Recursion / Turing Degrees | $s$-$m$-$n$ 参数定理与 Kleene 第二递归不动点 $\varphi_e=\varphi_{f(e)}$；图灵跳跃 $A'$ 逐层刻画算术层级 $\Sigma_n^0/\Pi_n^0$ | Post 定理桥接算术层级与跳跃；Friedberg–Muchnik 有限损伤优先权法造中间不可比 c.e. 度 | 否定 Post 问题（并非所有不可判定 c.e. 集均等价停机集）；可构造自印程序 Quine |
| BSS 实数机与可计算分析 BSS Model / Computable Analysis | BSS 机以单位代价行实数精确运算（$\mathsf{P}_{\mathbb{R}}$ vs $\mathsf{NP}_{\mathbb{R}}$）；Type-2 可计算分析以无限流编码实数并要求计算必连续 | BSS 下 4 次实多项式零点为 $\mathsf{NP}_{\mathbb{R}}$-完全；Type-2 刻画任意精度数值分析可计算极限 | BSS 中判零 $x=0$ 为一步，而在 Type-2 可计算分析中实数判等不可判定 |
| Kolmogorov 复杂度 Kolmogorov Complexity | $K(x)=\min\{\|p\|:U(p)=x\}$（至多差加性常数） | 计数论证存在不可压缩串 $K(x)\ge \|x\|$；$K(x)$ 本身不可计算 | 用不可压缩性可直接给出素数无穷的新证明 |

## 第五编：计算复杂度谱系与量子信息（第 12–16 章）




**表 A.10：第五编核心术语速查表之一：经典时空、并行与电路/参数化下界（第 12–13 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 层级定理与 Cook–Levin Hierarchy / Cook–Levin | 严格增时/空间界严格扩类；3-SAT 为 $\mathsf{NP}$-完全；Fagin 定理 $\mathsf{NP}=\exists\mathrm{SO}$ | 格局表局部窗口归约；Baker–Gill–Solovay 揭示相对化障碍 | Rust 迷你 CDCL（两监视文字 + 1-UIP）实测图 3-着色与 $\mathrm{PHP}$ |
| Savitch 与 Immerman 定理 Savitch / NL=coNL | $\mathrm{NSPACE}(s)\subseteq\mathrm{DSPACE}(s^2)$；归纳计数证 $\mathsf{NL}=\mathsf{coNL}$ | TQBF 为 $\mathsf{PSPACE}$-完全；$\mathsf{PH}=\bigcup_k\Sigma_k^p$ | $\mathsf{L}\subseteq\mathsf{NL}\subseteq\mathsf{P}\subseteq\mathsf{NP}\subseteq\mathsf{PH}\subseteq\mathsf{PSPACE}$ |
| 并行类 $\mathsf{NC}$、PRAM 与 $\mathrm{CVP}$ $\mathsf{NC}$ / PRAM / CVP | $\mathsf{NC}^k$ 为多项式规模 $O(\log^k n)$ 深度电路；PRAM 按工作量 $W$ 与跨度 $D$ 由 Brent 定理 $T_p=O(W/p+D)$ 调度；$\mathrm{CVP}$ 为 $\mathsf{P}$-完全 | 交错包含链 $\mathsf{NC}^1\subseteq\mathsf{L}\subseteq\mathsf{NL}\subseteq\mathsf{NC}^2\subseteq\mathsf{NC}\subseteq\mathsf{P}$ | 若电路求值 $\mathrm{CVP}\in\mathsf{NC}$ 则 $\mathsf{P}=\mathsf{NC}$；单调 $\mathrm{CVP}$ 亦具 $\mathsf{P}$-完全性 |
| 切换引理与通信下界 Switching / Communication | 随机限制下 $k$-CNF 化简为浅决策树；确定通信复杂度 $\ge \log_2\mathrm{rank}(M_f)$ | $\mathrm{PARITY}\notin\mathsf{AC}^0$；不相交性愚弄集与 $\mathsf{SETH}\Rightarrow$ OV 紧下界 | Karp–Lipton：$\mathsf{NP}\subseteq\mathsf{P}/\mathsf{poly}\Rightarrow\mathsf{PH}=\Sigma_2^p$；自然证明障碍 |
| Smolensky、Razborov 与 Barrington Smolensky / Barrington / Williams | 互异素数 $\mathrm{MOD}_q\notin\mathsf{AC}^0[p]$；单调 $k$-团需 $2^{\Omega(n^{1/6})}$ 门；$\mathsf{NC}^1=\mathrm{BWBP}$（宽 $5$）；Williams 证 $\mathsf{NEXP}\not\subseteq\mathsf{ACC}^0$ | 多项式低次逼近、向日葵近似、$S_5$ 非可解对易子与算法到下界四路突破 | 宽 $4$ 分支程序因 $S_4$ 可解不足模拟 $\mathsf{NC}^1$；单调下界不直接推广至含非门电路 |
| 归结复杂度与树宽 FPT Resolution / Treewidth | Haken 证鸽笼 $\mathrm{PHP}_n^{n+1}$ 归结宽度与长度指数下界；树宽 $w$ 独立集 $O(2^w n)$ | 优美树分解四类节点动态规划；参数化核化压输入至 $g(k)$ | Python 实测随机限制下的决策树化简、通信矩阵秩与树宽 DP |
| 代数化障碍与元复杂度 $\mathrm{MCSP}$ Algebrization / MCSP | Aaronson–Wigderson 证多项式扩张神谕下仍成立的技术无法分离 $\mathsf{P}$ 与 $\mathsf{NP}$；$\mathrm{MCSP}$ 判真值表最小电路规模 | 与相对化、自然证明并称下界三大障碍；时间有界 $K^t$ 平均难解性等价单向函数 | 算术化虽绕开相对化仍受困代数化；若 $\mathrm{MCSP}\in\mathsf{P}$ 则直接攻破一切 PRF |
| 细粒度 $\mathrm{OMv}$ 与 $\mathsf{W}$-层级 OMv / $\mathsf{W}$-Hierarchy | $\mathrm{OMv}$ 猜想断言在线布尔矩阵-向量乘无 $O(n^{3-\varepsilon})$ 算法，推动态图可达性下界；$\mathsf{W}[t]$ 按纬数刻画参数化难解性 | $\mathsf{FPT}\subseteq\mathsf{W}[1]\subseteq\mathsf{W}[2]\subseteq\cdots\subseteq\mathsf{XP}$；$k$-团 $\mathsf{W}[1]$-完全、$k$-支配集 $\mathsf{W}[2]$-完全 | 离线矩阵乘可 $O(n^\omega)$ 但在线依赖阻断批处理；$\mathsf{W}[1]$-难排斥 $f(k)n^{O(1)}$ 算法 |




**表 A.11：第五编核心术语速查表之二：计数、随机、交互证明与 PCP（第 14–15 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| $\sharpP$、积和式与 Toda 定理 #P / Permanent / Toda | 0-1 矩阵积和式计数二分完美匹配为 $\sharpP$-完全；$\mathsf{PH}\subseteq\mathsf{P}^{\sharpP}$ | Ryser 容斥 $O(n 2^n)$；Valiant–Vazirani 唯一化 + $\oplus\mathsf{P}$ 多项式放大 | 判定完美匹配在 $\mathsf{P}$，精确计数为 $\sharpP$-完全；DNF 可得 FPRAS |
| 算术电路与 Schwartz–Zippel Arithmetic Circuits / PIT | 多项式度 $d$ 非零元在有限集 $S^n$ 上零点比例 $\le d/\|S\|$；$\mathsf{VP}$ vs $\mathsf{VNP}$ | 随机 Tutte 矩阵判完美匹配在 $\mathsf{RP}$；行列式 $\in\mathsf{VP}$ 而积和式 $\mathsf{VNP}$-完全 | Rust Gray 码 Ryser 积和式 + Python Tutte PIT 与 Karp–Luby FPRAS |
| $\mathsf{BPP}$ 与 Sipser–G\'acs BPP / Derandomization | 双侧有界错概率多项式时间；$\mathsf{BPP}\subseteq\mathsf{P}/\mathsf{poly}$ 且 $\mathsf{BPP}\subseteq\Sigma_2^p\cap\Pi_2^p$ | Chernoff 放大误差至 $2^{-k}$；扩图随机游走省随机位；NW 伪随机生成 | 独立重复耗时随随机位线性增，扩图游走仅需 $O(n+k)$ 比特 |
| Sum-Check 与 $\mathsf{IP}=\mathsf{PSPACE}$ Sum-Check / Shamir | 交互验证有限域布尔超立方体上低次多项式和；Shamir 线性化算术化 TQBF | 轮数 $n$，可靠性误差 $\le nd/\|\mathbb{F}\|$；无线性化时量词嵌套致次数呈指数增长 | Python 实现有限域多线性扩张与交互 Sum-Check（诚实 vs 恶意作弊） |
| $\mathsf{MIP}^*=\mathsf{RE}$ 与 $\mathsf{IOP}$ $\mathsf{MIP}^*=\mathsf{RE}$ / IOP | 经典多证明者 $\mathsf{MIP}=\mathsf{NEXP}$；共享量子纠缠推 $\mathsf{MIP}^*=\mathsf{RE}$；交互式预言机证明（$\mathsf{IOP}$）结合多轮与常数查询 | $\mathsf{MIP}^*=\mathsf{RE}$ 附带否定 Connes 嵌入猜想；$\mathsf{IOP}$ 经 Merkle 树编译为现代透明 STARK/SNARK | 若允许证明者彼此通信则 $\mathsf{MIP}$ 坍缩为 $\mathsf{IP}=\mathsf{PSPACE}$；量子纠缠反令表达力升至不可判定 |
| PCP 定理与不可近似性 PCP / Inapproximability | $\mathsf{NP}=\mathrm{PCP}(O(\log n), O(1))$，等价于 Gap-3SAT $\mathsf{NP}$-难 | Hå{}stad 3-比特测试推 3-LIN 不可优于 $1/2+\varepsilon$、3-SAT 不可优于 $7/8+\varepsilon$ | 长码 + 布尔 Fourier 检验将第 5 章 BLR 升级为最优硬度归约 |
| Dinur 组合间隙放大 Dinur PCP Proof | 约束图上交替执行“扩图正则化 + $t$-步幂图间隙放大 + 字母表缩减”，以 $O(\log n)$ 轮将不可满足度从 $1/m$ 放至常数 | 每轮仅线性增规模，给出纯组合且模块化的 PCP 定理证明 | 缺少字母表缩减时幂图会导致字母表双指数爆炸，须借局部 PCP 压回常数 |




**表 A.12：第五编核心术语速查表之三：量子信息、量子算法与容错纠错（第 15 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 量子态、信道与 Holevo 界 Quantum State / Holevo | 密度矩阵 $\rho\succeq 0, \operatorname{Tr}\rho=1$；CPTP 信道 Kraus 表示 $\sum E_k\rho E_k^\dagger$ | 不可克隆定理；CHSH 量子违背达 Tsirelson $2\sqrt{2}$；Holevo 限经典信息 | 经典拷贝机无法推广到非正交量子态；约化密度矩阵刻画纠缠熵 |
| 隐形传态、超密编码与 BB84 Teleportation / Superdense / BB84 | 共享 $1$ 对 Bell 态实现 $1\text{ ebit}+2\text{ cbit}\ge 1\text{ qubit}$ 与 $1\text{ ebit}+1\text{ qubit}\ge 2\text{ cbit}$ 对偶；BB84 借共轭基测扰动分发无条件安全密钥 | 传态无超光速信号（接收端先见 $I/2$）；BB84 截获重发必留 $25\%$ QBER，安全性由纠缠单配性保证 | 传态坍缩原态不违背不可克隆；BB84 误码率超 Shor–Preskill 界（$11\%$）即失密 |
| Schumacher 与 HSW/LSD 容量 Schumacher / HSW / LSD | 量子信源无损压缩极限为 von Neumann 熵 $S(\rho)$；信道经典容量 $C=\lim\frac{1}{n}\chi(\mathcal{E}^{\otimes n})$，量子容量 $Q=\lim\frac{1}{n}\max I_c$ | 典型子空间投影证 Schumacher；一般信道 $\chi$ 与相干信息 $I_c$ 超可加，须保留正则化极限 | 两单次零容量量子信道的张量积可产生正容量（量子容量超激活现象） |
| QFT、Shor 与 Grover/BBBV QFT / Shor / Grover | QFT 经 $O(n^2)$ 门实现周期查找（Shor 多项式分解）；Grover $O(\sqrt{N})$ 搜索 | BBBV 混合论证证无结构量子查询 $\Omega(\sqrt{N})$ 下界；$\mathsf{BQP}/\mathsf{QMA}$ | Python NumPy 态矢量模拟 QFT 相位估计分解 $15$ 与 Grover 振幅放大 |
| Kitaev 局域哈密顿量 $\mathsf{QMA}$ Kitaev Local Hamiltonian | 判定 $k$-局域哈密顿量基态能量 $\le a$ 或 $\ge b$（$b-a\ge 1/\operatorname{poly}(n)$）为 $\mathsf{QMA}$-完全（$5$-局域乃至 $2$-局域） | Feynman–Kitaev 时钟历史态将量子验证线路编码为局域惩罚项，即量子 Cook–Levin | 需承诺能量间隙至少逆多项式；若间隙呈指数小，基态判定跃升至 $\mathsf{PSPACE}$ |
| 稳定子码与 Knill–Laflamme Stabilizer Code / QEC | 纠错充要条件 $PE_a^\dagger E_b P = c_{ab}P$；Pauli 阿贝尔子群共同 $+1$ 特征空间 | 7-比特 Steane CSS 码与 2D 表面码同时纠正 $X, Y, Z$ 单比特错 | 经典重复码仅防比特翻转 $X$，无法抵御相位翻转 $Z$ |
| Gottesman–Knill 与阈值定理 Gottesman–Knill / Threshold | 仅含 Clifford 门 $\{H,S,\mathrm{CNOT}\}$、计算基初态与 Pauli 测量的线路可在 $O(n^2T)$ 经典模拟；$p<p_{\mathrm{th}}$ 时级联压制逻辑错率 $p_L\le c^{-1}(cp)^{2^L}$ | Eastin–Knill 证单靠横截门无法通用，须借魔术态蒸馏补全非 Clifford 门 $T$ 实现通用容错 | 高度纠缠的 Clifford 线路（Bell/GHZ/Steane）本身无法超越经典 $\mathsf{BPP}$ |

## 第六编：代数算法、编码理论与现代密码学（第 17–20 章）




**表 A.13：第六编核心术语速查表之一：代数数论算法、信息论与纠错码（第 17–18 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 数论变换（NTT） Number Theoretic Transform | 在含 $n$ 次本原单位根的素域 $\mathbb{F}_P$（如 $P=998\,244\,353$）执行无舍入误差 FFT | 迭代位反转蝶形 $O(n\log n)$；负包裹卷积直接算 $\bmod(x^n+1)$ | 仅验 $\omega^n=1$ 而不验 $\omega^{n/2}=-1$ 会退化；Rust 实现零依赖 NTT |
| Miller–Rabin 与分解/DLOG Primality / Factoring | 奇合数强伪素数比例 $\le 1/4$；BSGS 步长 $\lceil\sqrt{m}\rceil$ 解离散对数 | AKS 给出确定多项式素性判别；Pollard-$\rho$ 期望 $O(N^{1/4})$ 寻因子 | Carmichael 数 $561$ 通过全部互素底的 Fermat 检验，但可被 Miller–Rabin 检验识别 |
| 普通数域筛法与指标演算法 GNFS / Index Calculus | GNFS 借有理与代数整数双边光滑关系达 $L_N[1/3,(64/9)^{1/3}]$ 亚指数分解；指标演算法用因子基线性代数解 $\mathbb{F}_p^\times$ 离散对数 | 稀疏矩阵核求解（块 Lanczos/Wiedemann）为关键代数瓶颈，大幅超越指数级 BSGS | 指标演算法不适用于一般椭圆曲线群（缺乏光滑因子基），故 ECDLP 仍为 $O(\sqrt{p})$ |
| Shannon 熵与信道容量 Entropy / Channel Capacity | $H(X)=-\sum p\log p$；BSC($p$) 容量 $C=1-H_2(p)$；码率 $R<C$ 存在可靠码 | Kraft/Huffman 达信源压缩极限；AEP 典型集证随机编码可达性 | 码率超过 $C$ 时任何译码器的误码率均受强逆定理下界限制 |
| 率失真与网络信息论 Rate-Distortion / Network IT | 有损压缩极限 $R(D)=\min_{\mathbb{E} d\le D}I(X;\hat{X})$；Slepian–Wolf 分布式无损达联合熵；MAC 五边形容量域；窃听保密容量 $C_s=\max[I(X;Y)-I(X;Z)]$ | 统一有损失真权衡、多用户共享接入与物理层信息论保密边界 | Slepian–Wolf 编码端无需协同即可达联合熵，但译码端须执行联合典型译码 |
| Plotkin/EB 界与 MacWilliams Plotkin–EB / MacWilliams | Plotkin 证二元码 $\delta>1/2$（一般 $\delta>1-1/q$）仅常数码字；Elias–Bassalygo 改进球填充界；MacWilliams 以 Krawtchouk 多项式联系 $C$ 与 $C^\perp$ 重量分布 | $W_{C^\perp}(x,y)=\|C\|^{-1}W_C(x+(q-1)y,x-y)$，即有限域 $\mathbb{F}_q^n$ 上 Poisson 求和特例 | 由对偶码重量枚举子可直接计算原码最小距离与未检出错误率 |
| Reed–Solomon 与列表译码 RS / Berlekamp–Welch | $\mathbb{F}_q$ 上度 $<k$ 多项式在 $n$ 点求值，达 Singleton 界 $d=n-k+1$ | BW 线性化唯一纠 $\lfloor(d-1)/2\rfloor$ 错；Guruswami–Sudan 列表译码达 $1-\sqrt{R}$ | 超 $d/2$ 唯一译码失效；Python $\mathbb{F}_{257}$ 实跑 BW 译码与 LDPC 和积 |
| Reed–Muller 码与扩图码 Reed–Muller / Expander Codes | $\mathrm{RM}(r,m)$ 为 $\mathbb{F}_2^m$ 上次数 $\le r$ 多元多项式求值，对偶为 $\mathrm{RM}(m-r-1,m)$；Sipser–Spielman 扩图码以线性时间比特翻转纠线性比例错 | Reed–Muller 已证明在 BSC/BEC 均达 Shannon 容量；扩图码需 Tanner 图扩张 $\gamma>3/4$ | 扩张不足 $3/4$ 时贪心比特翻转可能陷入高伴随式局部陷阱 |




**表 A.14：第六编核心术语速查表之二：现代密码原语、格密码与后量子前沿（第 19–20 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| IND-CPA 与单向/伪随机函数 OWF / PRF / IND-CPA | 敌手在多项式次预言机查询下区分密文优势 $\le\operatorname{negl}(\lambda)$ | Goldreich–Levin 硬核谓词；PRF 构造随机化 CPA 安全加密 | 确定性加密（如 ECB 模式）泄露相同明文模式，直接破坏 IND-CPA |
| MAC、Encrypt-then-MAC 与 CCA MAC / EtM / IND-CCA | MAC 抵御选择消息伪造（EUF-CMA）；独立密钥 Encrypt-then-MAC 组合 CPA 加密与强 MAC 达选择密文安全（IND-CCA） | 认证加密同时保障机密性与完整性，阻断解密预言机自适应探测 | MAC-then-Encrypt 易遭填充预言机攻击；Encrypt-and-MAC 可借确定标签泄明文 |
| 数字签名与 Pedersen 承诺 EUF-CMA / Pedersen | 非对称签名以私钥签发、公钥验真并满足 EUF-CMA；Pedersen 承诺 $C=g^m h^r$ 在 DLOG 下信息论隐藏且计算绑定 | 完美隐藏与完美绑定不可兼得；Pedersen 加法同态支撑零知识与范围证明 | 签名重复使用随机数（如 ECDSA 复用 $k$）将直接泄露长期签名私钥 |
| 零知识证明与 R1CS/QAP ZK / Sigma / SNARK | 完备性、知识可靠性（抽取器）与零知识性（无见证模拟器） | Schnorr $\Sigma$-协议 + Fiat–Shamir；R1CS 约束等价 QAP 多项式整除 | 复用随机数 $k$ 导致两次响应相减直接泄私钥；Python 验 QAP 整除 |
| 门限共享与安全多方计算 Shamir Secret Sharing / MPC | $(t,n)$ 门限：$t-1$ 次随机多项式求值，少于 $t$ 份信息论零泄露 | 不经意传输（OT）+ Yao 混淆电路实现任意函数半诚实安全计算 | 必须在大素域 $\mathbb{F}_p$ 上执行插值，整数域会泄露商与范围信息 |
| Impagliazzo 五世界与 UC 框架 Impagliazzo Worlds / UC | 依平均复杂度 $\mathsf{DistNP}$ 划分 Algorithmica 至 Cryptomania（Minicrypt 对称 vs Cryptomania 公钥）；UC 以环境区分器保并发任意组合安全 | 预言机分离揭示对称原语不足以黑盒构造公钥；UC 抵御多协议交错重放与并发攻击 | 纯标准模型下多项式时间 UC 实现一般两方计算不可能，须引入 CRS 等设立假设 |
| 欧氏格、Minkowski 与 LLL Lattice / Minkowski / LLL | $\Lambda=B{\mathbb{Z}}^n$；Minkowski 界 $\lambda_1\le\sqrt{n}\det(\Lambda)^{1/n}$；LLL 满足尺度约简与 Lov\'asz 条件 | LLL 在多项式时间给出 $2^{(n-1)/2}$-近似最短向量 | 势能函数 $D$ 每次交换严格乘以 $<\sqrt{3/4}$（即 $D^2$ 乘以 $<3/4$）保证终止；Python LLL 求解背包实例 |
| LWE 与全同态加密 LWE / GSW FHE | 给定 $(A, As+e\bmod q)$ 与均匀分布不可区分；量子/经典归约至最坏格问题 | GSW 特征向量密文支持不对称乘法噪声增长，自举刷新噪声 | 噪声累计超过 $q/4$ 导致解密失败；Python 追踪 LWE/GSW 噪声演化 |
| McEliece、SPHINCS+ 与同源 McEliece / SPHINCS+ / Isogeny | Classic McEliece 依托隐藏二元 Goppa 码随机译码困难性；SPHINCS+ 以无状态超树与 FORS 仅靠哈希安全；同源密码依托超奇异曲线图寻路 | 与格并列后量子四大路线：McEliece 公钥大/密文极短，SPHINCS+ 公钥短，SQIsign 签名极短 | SIDH/SIKE 因公开挠点像已被经典多项式攻破，新方案须严格无挠点泄露 |
| 高级密码原语：ABE、FE 与 iO ABE / FE / iO | ABE 按属性策略解密且抗合谋；FE 仅解密得函数值 $f(x)$；不可区分混淆（iO）使等价同规模电路混淆分布不可区分 | JLS 基于四项标准假设构出 iO，作为密码枢纽可导出 FE、NIZK 与 $\mathsf{PPAD}$ 难解性 | 更强的虚拟黑盒混淆（VBB）对一般电路不可能存在；纯格后量子 iO 仍为前沿难题 |
