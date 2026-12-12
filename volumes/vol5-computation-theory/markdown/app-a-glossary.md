# 附录 A 计算理论核心术语中英对照与“定义—复杂度—代码”速查词典

本附录按全卷六编结构汇总计算理论、组合数学、逻辑、复杂性、量子信息与现代密码的核心术语。每一行并列同一概念的三重视角：**数学定义与核心定理**给出严格公理化表述或极值/等价定理；**结构与复杂度刻画**指明所属复杂度类、渐近主项或对偶结构；**Rust / Python 速查与反例**给出可落地实现要点或用以警示直觉误区的典型反例。记号与正文完全一致：$\log$ 默认以 $2$ 为底，$\mathbb{F}_q$ 为有限域，$\ket{\psi}$ 为量子纯态。

## 第一编：计数组合与解析组合学（第 1–2 章）




**表 A.1：第一编核心术语与“定义—结构—代码”速查表（第 1–2 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 形式幂级数环 Formal Power Series Ring | $R[[z]]$ 上加法与 Cauchy 卷积；$A(z)$ 可逆 $\iff [z^0]A(z)\in R^\times$ | Newton 倍增求逆 $B_{k+1}\equiv B_k(2-AB_k)\pmod{z^{2^{k+1}}}$ | Rust `fps_inv` 模 $998\,244\,353$；$\sum n!z^n$ 形式有效但复收敛半径为 $0$ |
| 普通与指数生成函数 OGF / EGF | $A(z)=\sum a_n z^n$（无标号）；$\widehat{A}(z)=\sum a_n z^n/n!$（有标号） | 指数公式 $\widehat{A}=\exp(\widehat{C})$ 联系集合与连通分量 | 标号连通图 $C=\log(\sum 2^{\binom{n}{2}}z^n/n!)$；切勿混用 OGF 与 EGF 卷积 |
| 关联代数与 Möbius 反演 Incidence Algebra / Möbius | 局部有限偏序集上卷积 $(f*g)(x,y)=\sum_{x\le z\le y}f(x,z)g(z,y)$，$\mu=\zeta^{-1}$ | $g=f*\zeta \iff f=g*\mu$；布尔格 $\mu(S,T)=(-1)^{\|T\setminus S\|}$ | 非局部有限偏序集卷积和发散；数论整除偏序还原经典 $\mu(n)$ |
| Sperner 与 Dilworth 定理 Sperner / Dilworth | 布尔格最大反链 $\binom{n}{\lfloor n/2\rfloor}$；一般偏序集最大反链 $=$ 最小链覆盖 | LYM 不等式推 Sperner；Dilworth 等价二分图 König 定理 | 构造反链仅取中层；$n$ 为奇数时存在两个等大中层反链 |
| Burnside 与 P\'olya 定理 Burnside / P\'olya | $\|X/G\|=\frac{1}{\|G\|}\sum_{g\in G}\|X^g\|$；着色数 $=Z_G(q,\dots,q)$ | 轮换指标 $Z_G$ 按群元轮换型展开 | Rust 精确 `u128` 算 $C_n, D_n$ 颈链并与暴力最小表示核验 |
| 符号方法 Symbolic Method | 组合类算子 $\mathrm{SEQ}, \mathrm{SET}, \mathrm{CYC}, \mathrm{MSET}$ 直接转译为生成函数方程 | 无标号 $\mathrm{SEQ}(\mathcal{A})\mapsto (1-A)^{-1}$；有标号 $\mathrm{SET}\mapsto \exp$ | 递归二叉树 $\mathcal{T}=\mathcal{Z}\times\mathrm{SEQ}(\mathcal{T})$ 直接解出 Catalan 数 |
| Pringsheim 与迁移定理 Pringsheim / Transfer | 非负系数级数主奇点必在正实轴 $\rho$；$(1-z/\rho)^{-\alpha}$ 迁移出 $\rho^{-n}n^{\alpha-1}/\Gamma(\alpha)$ | Hankel 围道决定次主导阶与误差 $O(\rho^{-n}n^{\alpha-2})$ | 存在多主奇点（如 $(1-z^2)^{-1}$）时周期振荡导致单奇点公式失效 |
| 鞍点法与 Hayman 容许性 Saddle Point / Hayman | 沿过正实鞍点 $r$（$rA'(r)/A(r)=n$）的圆周积分取高斯主项 | 导出 Stirling 公式与 Hardy–Ramanujan 分拆数渐近 | Python 复圆周梯形法数值 Cauchy 积分高精度提取 $[z^n]A(z)$ |

## 第二编：极值、概率、加性组合与谱图论（第 3–6 章）




**表 A.2：第二编核心术语速查表之一：极值图论与概率方法（第 3–4 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| Ramsey 数 Ramsey Number | $R(s,t)$ 为使任意红蓝边着色含红 $K_s$ 或蓝 $K_t$ 的最小顶点数 | $2^{k/2}\lesssim R(k,k)\le \binom{2k-2}{k-1}$ | $R(3,3)=6, R(3,4)=9$；Rust 局部搜索构造无单色团证下界 |
| Tur\'an 与 ESS 定理 Tur\'an / Erd\H{o}s–Stone | 不含 $K_{r+1}$ 的最大边数由平衡 $r$-部图实现；$\mathrm{ex}(n,H)=(1-\frac{1}{\chi(H)-1}+o(1))\binom{n}{2}$ | 非二分图极值密度由色数决定，二分图退化为 $o(n^2)$ | $K_{2,2}=C_4$ 极值边数为 $\Theta(n^{3/2})$，不适用非退化渐近式 |
| Szemerédi 正则性引理 Szemerédi Regularity | 任意大图可划分为常数块，使几乎所有块对 $\varepsilon$-正则 | 能量增量至多 $O(\varepsilon^{-5})$ 轮，块数呈指数塔上界 | 推导出三角形移除引理与 Roth 3-AP；塔式界无法降至初等函数 |
| 奇偶城与 Shearer 熵法 Oddtown / Shearer | 奇大小且两两偶交集族至多 $n$ 个（$\mathbb{F}_2^n$ 线性无关）；$kH(X)\le \sum H(X_{S_i})$ | 线性代数维度界与熵次可加性提供简洁组合上界 | Python $\mathbb{F}_2$ 秩检验奇偶城；Shearer 一步证三角形数 $\le (2m)^{3/2}/6$ |
| 一阶矩与二阶矩方法 First / Second Moment | $\mathbb{P}[X\ge 1]\le \mathbb{E}[X]$；$\mathbb{P}[X>0]\ge \frac{(\mathbb{E} X)^2}{\mathbb{E}[X^2]}$ | 刻画随机图 $G(n,p)$ 子图出现与孤立点 $\frac{\ln n}{n}$ 尖锐阈值 | $\mathbb{E}[X]\to\infty$ 不保证 $\mathbb{P}[X>0]\to 1$（须控方差 $\operatorname{Var}(X)=o(\mathbb{E}[X]^2)$） |
| Lov\'asz 局部引理与 MT LLL / Moser–Tardos | 坏事件依赖度有限且满足局部权衡时，全不发生概率严格为正 | Moser–Tardos 随机重采样期望步数 $\le \sum \frac{x_i}{1-x_i}$ | Rust 见证树重采样解 $k$-SAT；打破对称性时须验证有向依赖图 |
| $G(n,p)$ 巨分支相变 Giant Component Phase | $p=c/n$：$c<1$ 最大分支 $O(\ln n)$，$c>1$ 涌现线性规模巨分支 | Galton–Watson 分支过程灭绝概率不动点 $q=e^{-c(1-q)}$ | Rust 并查集扫描 $c\in[0.5,2.0]$ 复现 $c=1$ 处二阶相变 |




**表 A.3：第二编核心术语速查表之二：加性组合、布尔分析与谱图论（第 5–6 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| Roth 定理与切片秩 Roth / Slice Rank | 无 3-AP 子集密度趋零；$\mathbb{F}_3^n$ 中无 3-AP 的 Cap Set 大小 $\le 2.756^n$ | 有限阿贝尔群 Fourier 密度增量与三阶张量切片秩界 | Cap Set 上界在 $\mathbb{F}_3^n$ 获指数改进，避免正则性引理塔式损失 |
| Walsh–Hadamard 展开 Walsh–Hadamard | $f:\{-1,1\}^n\to{\mathbb{R}}$ 展开为 $\sum_S \widehat{f}(S)\chi_S$，满足 Parseval $\sum \widehat{f}(S)^2=\mathbb{E}[f^2]$ | 总影响力 $I(f)=\sum \|S\|\widehat{f}(S)^2$；噪声稳定 $\operatorname{Stab}_\rho(f)=\sum \rho^{\|S\|}\widehat{f}(S)^2$ | Rust 原地 $O(n 2^n)$ FWHT 精确计算多数/奇偶/部落函数谱权重 |
| 超压缩与 KKL 定理 Hypercontractivity / KKL | $\\|T_\rho f\\|_q\le \\|f\\|_p$（$\rho\le\sqrt{\frac{p-1}{q-1}}$）；平衡布尔函数必有变量影响力 $\Omega(\frac{\log n}{n})$ | 揭示低次布尔函数尾集中与投票规则不可均权 | 部落函数（Tribes）各变量影响力均为 $\Theta(\frac{\log n}{n})$，达到 KKL 下界 |
| BLR 线性测试与 Arrow BLR Test / Arrow | 随机验 $f(x)f(y)=f(xy)$ 接受率 $\frac{1}{2}+\frac{1}{2}\sum\widehat{f}(S)^3$；非独裁投票必出 Condorcet 环 | $3$-查询局部性质检测；Arrow 定理由 3 次谱系数直接推出 | 仅测少数点无法区分远于线性的高次函数，须靠 Fourier 极大系数 |
| 图 Laplacian 与 Cheeger Graph Laplacian / Cheeger | $L=D-A$，$\mathcal{L}=I-D^{-1/2}AD^{-1/2}$；$\frac{h^2}{2}\le \lambda_2(\mathcal{L})\le 2h$ | 扫面割按第二特征向量排序在 $O(m+n\log n)$ 找到 $\sqrt{2\lambda_2}$ 稀疏割 | 哑铃图 $\lambda_2=O(n^{-2})$ 导致混合极慢；完全图 $K_n$ 谱隙最大 |
| Expander Mixing 与扩图 Expander Mixing / Zig-Zag | $\|e(S,T)-\frac{d}{n}\|S\|\|T\|\|\le \lambda\sqrt{\|S\|\|T\|}$；Alon–Boppana $\lambda\ge 2\sqrt{d-1}-o(1)$ | Ramanujan 图达谱下界；Zig-Zag 积组合构造常度显式扩图 | Python 实算 Paley 图、随机正则图与 Zig-Zag 谱隙及懒惰游走混合 |

## 第三编：组合优化、近似算法与算法博弈论（第 7–9 章）




**表 A.4：第三编核心术语与“定义—结构—代码”速查表（第 7–9 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 势能重权与最大流最小割 Potential / Max-Flow Min-Cut | $w_h(u,v)=w(u,v)+h(u)-h(v)\ge 0$；最大流值 $=$ 最小 $s$-$t$ 割容量（整性定理） | Johnson $O(VE+V^2\log V)$；Dinic $O(V^2E)$，单位容量 $O(E\sqrt{V})$ | 无理容量下 Ford–Fulkerson 可不终止；Rust Dinic 提取残量网最小割 |
| 匹配对偶与带花树 Matching Duality / Blossom | 二分图最大匹配 $=$ 最小点覆盖（König）；一般图由 Tutte–Berge 奇分量刻画 | Edmonds 带花树收缩奇环使一般图最大匹配落入 $\mathsf{P}$ | 非二分图奇环 $C_3$ 使最小点覆盖大于最大匹配（$2>1$） |
| 拟阵与拟阵交 Matroid / Intersection | 遗传性与交换公理；Rado–Edmonds 贪心最优 $\iff$ 拟阵；$\max\|I\|=\min_A(r_1(A)+r_2(E\setminus A))$ | 两拟阵交多项式可解（辅助有向图最短增广路），三拟阵交 $\mathsf{NP}$-难 | Rust 图拟阵 $\times$ 划分拟阵求彩虹生成树；非拟阵上贪心失效 |
| 次模函数与 Lov\'asz 延拓 Submodularity / Lov\'asz | 边际递减 $f(A\cup\{e\})-f(A)\ge f(B\cup\{e\})-f(B)$；$f$ 次模 $\iff$ Lov\'asz 延拓为凸 | 单调次模最大化贪心达 $(1-1/e)$，且信息论最优 | 非单调次模须改用随机双贪心；连续多线性延拓支持拟阵约束 |
| 原始-对偶与在线竞争比 Primal-Dual / Competitive | 同步抬升对偶变量构造近似解；在线算法代价相对离线最优之最坏比值 | 顶点覆盖 2-近似；确定分页 $\ge k$-竞争，随机 Marking $O(\ln k)$ | Python 对比 LRU/FIFO/Marking；随机滑雪最优竞争比 $\frac{e}{e-1}$ |
| Nash 均衡与平滑性 PoA Nash / Smoothness PoA | 单方偏离无严格收益；$(\lambda,\mu)$-平滑性直接推出 $\mathrm{PoA}\le \frac{\lambda}{1-\mu}$ | 仿射拥塞路由 $\mathrm{PoA}\le 4/3$；乘法权重无悔经验分布收敛至 CCE | Braess 悖论：加零延迟新边反而使均衡延迟从 $1.5$ 恶化至 $2$ |
| VCG 与 Myerson 最优拍卖 VCG / Myerson Auction | VCG 按外部性定价满足 DSIC；Myerson 最大化期望虚拟估值 $\phi_i(v_i)$ | 单物品正则分布由带保留价的二价拍卖实现收益最优 | Python 实测 VCG 组合拍卖与 Myerson 保留价收益提升 |
| FLP 不可能性与 BFT 下界 FLP / Byzantine $3f+1$ | 异步网络容忍 1 个崩溃即无确定性终止共识；拜占庭容错需 $n\ge 3f+1$ | 双价配置归谬证 FLP；三分区裂脑论证证 $3f+1$ 下界 | 部分同步（GST 后）或随机化可绕过 FLP 确定性障碍 |

## 第四编：数理逻辑、证明论与可计算性（第 10–11 章）




**表 A.5：第四编核心术语与“定义—结构—代码”速查表（第 10–11 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 一阶完备性与紧致性 Completeness / Compactness | $T\models\varphi \iff T\vdash\varphi$（Henkin 构造）；有限子集皆可满足 $\Rightarrow T$ 可满足 | Löwenheim–Skolem 推出任意无限理论均有可数模型与非标准算术 | 二阶逻辑丧失紧致性与完备性；语义完备 $\neq$ 理论可判定 |
| 切消定理与量词消去 Cut Elimination / QE | Gentzen 矢列演算中任意证明可消去 Cut 规则（子公式性质）；Presburger/RCF 可消量词 | 切消带来一致性证明与插值定理；`DPLL(T)` 耦合 SAT 与理论求解 | Python 自包含迷你 `DPLL(T)`（差分逻辑负环 + 同余闭包 EUF） |
| 对角引理与不完备定理 Diagonal Lemma / Gödel | 足够强算术中任意公式 $\psi$ 有不动点 $\theta\leftrightarrow\psi(\ulcorner\theta\urcorner)$ | 一致可枚举扩张必不完备（第一定理）且不可自证一致（第二定理） | Tarski 定理：算术真理谓词不可定义；Löb 定理 $\mathrm{PA}\vdash\mathrm{Pr}(\ulcorner\varphi\urcorner)\to\varphi\Rightarrow\mathrm{PA}\vdash\varphi$ |
| Myhill–Nerode 与 Büchi Myhill–Nerode / Büchi | $L$ 正则 $\iff$ 右同余等价类有限，类数 $=$ 最小 DFA 状态数；$\omega$-正则由 Büchi 接受环刻画 | LTL 模型检验归约为乘积自动机可达接受强连通分量（嵌套 DFS） | 存在满足泵引理的非正则语言；Rust 实现嵌套 DFS 抓 LTL 反例 |
| 图灵机与 Church–Turing Turing Machine / Equivalence | 有限控制 + 无限读写带；通用图灵机可模拟任意编码机，等价 $\lambda$-演算与部分递归 | 停机问题对角不可判定；Rice 定理：任意非平凡语义性质皆不可判定 | Rust 通用单带机跑 3 状态 Busy Beaver；语法性质（如状态数）可判定 |
| Kolmogorov 复杂度 Kolmogorov Complexity | $K(x)=\min\{\|p\|:U(p)=x\}$（至多差加性常数） | 计数论证存在不可压缩串 $K(x)\ge \|x\|$；$K(x)$ 本身不可计算 | 用不可压缩性可直接给出素数无穷的新证明 |

## 第五编：计算复杂度谱系与量子信息（第 12–16 章）




**表 A.6：第五编核心术语速查表之一：经典复杂度、下界与计数（第 12–14 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 层级定理与 Cook–Levin Hierarchy / Cook–Levin | 严格增时/空间界严格扩类；3-SAT 为 $\mathsf{NP}$-完全；Fagin 定理 $\mathsf{NP}=\exists\mathrm{SO}$ | 格局表局部窗口归约；Baker–Gill–Solovay 揭示相对化障碍 | Rust 迷你 CDCL（两监视文字 + 1-UIP）实测图 3-着色与 $\mathrm{PHP}$ |
| Savitch 与 Immerman 定理 Savitch / NL=coNL | $\mathrm{NSPACE}(s)\subseteq\mathrm{DSPACE}(s^2)$；归纳计数证 $\mathsf{NL}=\mathsf{coNL}$ | TQBF 为 $\mathsf{PSPACE}$-完全；$\mathsf{PH}=\bigcup_k\Sigma_k^p$ | $\mathsf{L}\subseteq\mathsf{NL}\subseteq\mathsf{P}\subseteq\mathsf{NP}\subseteq\mathsf{PH}\subseteq\mathsf{PSPACE}$ |
| 切换引理与通信下界 Switching / Communication | 随机限制下 $k$-CNF 化简为浅决策树；确定通信复杂度 $\ge \log_2\mathrm{rank}(M_f)$ | $\mathrm{PARITY}\notin\mathsf{AC}^0$；不相交性愚弄集与 $\mathsf{SETH}\Rightarrow$ OV 紧下界 | Karp–Lipton：$\mathsf{NP}\subseteq\mathsf{P}/\mathsf{poly}\Rightarrow\mathsf{PH}=\Sigma_2^p$；自然证明障碍 |
| 归结复杂度与树宽 FPT Resolution / Treewidth | Haken 证鸽笼 $\mathrm{PHP}_n^{n+1}$ 归结宽度与长度指数下界；树宽 $w$ 独立集 $O(2^w n)$ | 优美树分解四类节点动态规划；参数化核化压输入至 $g(k)$ | Python 实测随机限制下的决策树化简、通信矩阵秩与树宽 DP |
| $\sharpP$、积和式与 Toda 定理 #P / Permanent / Toda | 0-1 矩阵积和式计数二分完美匹配为 $\sharpP$-完全；$\mathsf{PH}\subseteq\mathsf{P}^{\sharpP}$ | Ryser 容斥 $O(n 2^n)$；Valiant–Vazirani 唯一化 + $\oplus\mathsf{P}$ 多项式放大 | 判定完美匹配在 $\mathsf{P}$，精确计数为 $\sharpP$-完全；DNF 可得 FPRAS |
| 算术电路与 Schwartz–Zippel Arithmetic Circuits / PIT | 多项式度 $d$ 非零元在有限集 $S^n$ 上零点比例 $\le d/\|S\|$；$\mathsf{VP}$ vs $\mathsf{VNP}$ | 随机 Tutte 矩阵判完美匹配在 $\mathsf{RP}$；行列式 $\in\mathsf{VP}$ 而积和式 $\mathsf{VNP}$-完全 | Rust Gray 码 Ryser 积和式 + Python Tutte PIT 与 Karp–Luby FPRAS |




**表 A.7：第五编核心术语速查表之二：随机、交互证明、PCP 与量子计算（第 15–16 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| $\mathsf{BPP}$ 与 Sipser–G\'acs BPP / Derandomization | 双侧有界错概率多项式时间；$\mathsf{BPP}\subseteq\mathsf{P}/\mathsf{poly}$ 且 $\mathsf{BPP}\subseteq\Sigma_2^p\cap\Pi_2^p$ | Chernoff 放大误差至 $2^{-k}$；扩图随机游走省随机位；NW 伪随机生成 | 独立重复耗时随随机位线性增，扩图游走仅需 $O(n+k)$ 比特 |
| Sum-Check 与 $\mathsf{IP}=\mathsf{PSPACE}$ Sum-Check / Shamir | 交互验证有限域布尔超立方体上低次多项式和；Shamir 线性化算术化 TQBF | 轮数 $n$，可靠性误差 $\le nd/\|\mathbb{F}\|$；无线性化时量词嵌套致次数呈指数增长 | Python 实现有限域多线性扩张与交互 Sum-Check（诚实 vs 恶意作弊） |
| PCP 定理与不可近似性 PCP / Inapproximability | $\mathsf{NP}=\mathrm{PCP}(O(\log n), O(1))$，等价于 Gap-3SAT $\mathsf{NP}$-难 | Hå{}stad 3-比特测试推 3-LIN 不可优于 $1/2+\varepsilon$、3-SAT 不可优于 $7/8+\varepsilon$ | 长码 + 布尔 Fourier 检验将第 5 章 BLR 升级为最优硬度归约 |
| 量子态、信道与 Holevo 界 Quantum State / Holevo | 密度矩阵 $\rho\succeq 0, \operatorname{Tr}\rho=1$；CPTP 信道 Kraus 表示 $\sum E_k\rho E_k^\dagger$ | 不可克隆定理；CHSH 量子违背达 Tsirelson $2\sqrt{2}$；Holevo 限经典信息 | 经典拷贝机无法推广到非正交量子态；约化密度矩阵刻画纠缠熵 |
| QFT、Shor 与 Grover/BBBV QFT / Shor / Grover | QFT 经 $O(n^2)$ 门实现周期查找（Shor 多项式分解）；Grover $O(\sqrt{N})$ 搜索 | BBBV 混合论证证无结构量子查询 $\Omega(\sqrt{N})$ 下界；$\mathsf{BQP}/\mathsf{QMA}$ | Python NumPy 态矢量模拟 QFT 相位估计分解 $15$ 与 Grover 振幅放大 |
| 稳定子码与 Knill–Laflamme Stabilizer Code / QEC | 纠错充要条件 $PE_a^\dagger E_b P = c_{ab}P$；Pauli 阿贝尔子群共同 $+1$ 特征空间 | 7-比特 Steane CSS 码与 2D 表面码同时纠正 $X, Y, Z$ 单比特错 | 经典重复码仅防比特翻转 $X$，无法抵御相位翻转 $Z$ |

## 第六编：代数算法、编码理论与现代密码学（第 17–20 章）




**表 A.8：第六编核心术语与“定义—结构—代码”速查表（第 17–20 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Rust / Python 速查与反例 |
| --- | --- | --- | --- |
| 数论变换（NTT） Number Theoretic Transform | 在含 $n$ 次本原单位根的素域 $\mathbb{F}_P$（如 $P=998\,244\,353$）执行无舍入误差 FFT | 迭代位反转蝶形 $O(n\log n)$；负包裹卷积直接算 $\bmod(x^n+1)$ | 仅验 $\omega^n=1$ 而不验 $\omega^{n/2}=-1$ 会退化；Rust 实现零依赖 NTT |
| Miller–Rabin 与分解/DLOG Primality / Factoring | 奇合数强伪素数比例 $\le 1/4$；BSGS 步长 $\lceil\sqrt{m}\rceil$ 解离散对数 | AKS 给出确定多项式素性判别；Pollard-$\rho$ 期望 $O(N^{1/4})$ 寻因子 | Carmichael 数 $561$ 通过全部互素底的 Fermat 检验，但可被 Miller–Rabin 检验识别 |
| Shannon 熵与信道容量 Entropy / Channel Capacity | $H(X)=-\sum p\log p$；BSC($p$) 容量 $C=1-H_2(p)$；码率 $R<C$ 存在可靠码 | Kraft/Huffman 达信源压缩极限；AEP 典型集证随机编码可达性 | 码率超过 $C$ 时任何译码器的误码率均受强逆定理下界限制 |
| Reed–Solomon 与列表译码 RS / Berlekamp–Welch | $\mathbb{F}_q$ 上度 $<k$ 多项式在 $n$ 点求值，达 Singleton 界 $d=n-k+1$ | BW 二元线性方程唯一纠 $\lfloor(d-1)/2\rfloor$ 错；Sudan 列表译码达 $1-\sqrt{R}$ | 超 $d/2$ 唯一译码失效；Python $\mathbb{F}_{257}$ 实跑 BW 译码与 LDPC 和积 |
| IND-CPA 与单向/伪随机函数 OWF / PRF / IND-CPA | 敌手在多项式次预言机查询下区分密文优势 $\le\operatorname{negl}(\lambda)$ | Goldreich–Levin 硬核谓词；PRF 构造随机化 CPA 安全加密 | 确定性加密（如 ECB 模式）泄露相同明文模式，直接破坏 IND-CPA |
| 零知识证明与 R1CS/QAP ZK / Sigma / SNARK | 完备性、知识可靠性（抽取器）与零知识性（无见证模拟器） | Schnorr $\Sigma$-协议 + Fiat–Shamir；R1CS 约束等价 QAP 多项式整除 | 复用随机数 $k$ 导致两次响应相减直接泄私钥；Python 验 QAP 整除 |
| 门限共享与安全多方计算 Shamir Secret Sharing / MPC | $(t,n)$ 门限：$t-1$ 次随机多项式求值，少于 $t$ 份信息论零泄露 | 不经意传输（OT）+ Yao 混淆电路实现任意函数半诚实安全计算 | 必须在大素域 $\mathbb{F}_p$ 上执行插值，整数域会泄露商与范围信息 |
| 欧氏格、Minkowski 与 LLL Lattice / Minkowski / LLL | $\Lambda=B{\mathbb{Z}}^n$；Minkowski 界 $\lambda_1\le\sqrt{n}\det(\Lambda)^{1/n}$；LLL 满足尺度约简与 Lov\'asz 条件 | LLL 在多项式时间给出 $2^{(n-1)/2}$-近似最短向量 | 势能函数 $D$ 每次交换严格乘 $\le 3/4$ 保证终止；Python LLL 求解背包实例 |
| LWE 与全同态加密 LWE / GSW FHE | 给定 $(A, As+e\bmod q)$ 与均匀分布不可区分；量子/经典归约至最坏格问题 | GSW 特征向量密文支持不对称乘法噪声增长，自举刷新噪声 | 噪声累计超过 $q/4$ 导致解密失败；Python 追踪 LWE/GSW 噪声演化 |
