# 附录 B 原著蓝本定位与跨卷接口溯源表

本卷遵循“以原典为本、正文纯粹、溯源集中”的编纂原则：正文各章只保留经过统一记号与重新组织的数学定义、定理证明与算法镜像，所依据的文献全部集中在本附录。全卷七编 20 章（原一阶逻辑与不完备性专著及矩阵条目已解耦迁至卷二·附录 B，数论/格算法主体亦见卷六）综合参考了以下**二十九部开放获取（Open Access）的组合数学、图论、组合优化、算法博弈、可计算性、计算复杂性、量子信息、编码理论与现代密码学原著和讲义**；第二节逐章列出主要依据的原著章节、代码镜像与反例要点，以及与第一至六卷和第十卷的理论接口，便于读者查阅原文。

## 本卷直接综合的二十九部开放获取原典清单

### 计数组合与解析组合学

1. **[Stanley EC1]** Richard P. Stanley，*Enumerative Combinatorics, Vol. 1*（2nd ed.，MIT 作者主页）——Ch. 1 计数基础与生成函数，Ch. 2 容斥与错排，Ch. 3 偏序集、关联代数、Möbius 反演、Dilworth 与 Sperner 定理（第 1 章）。
2. **[Wilf GF]** Herbert S. Wilf，*generatingfunctionology*（2nd ed.，宾夕法尼亚大学作者主页）——Ch. 1–3 OGF、EGF、指数公式与形式幂级数运算（第 1 章）；Ch. 5 解析方法与渐近估计（第 2 章）。
3. **[FS AC]** Philippe Flajolet & Robert Sedgewick，*Analytic Combinatorics*（INRIA / Princeton OA）——Ch. I–II 组合类符号方法（第 1–2 章）；Ch. IV 复分析奇点定位，Ch. VI 奇点分析与迁移定理，Ch. VIII 鞍点法与 Hayman 容许性（第 2 章）。

### 极值图论、加性组合、布尔分析与谱图论

1. **[Zhao GTAC]** Yufei Zhao，*Graph Theory and Additive Combinatorics*（MIT 作者主页）——Ch. 1 极值图论与概率方法（第 3–4 章）；Ch. 2 Szemerédi 正则性引理与三角形移除引理（第 3 章）；Ch. 6–7 有限域 Fourier 分析、Roth 定理与 Freiman 结构（第 5 章）。
2. **[O'Donnell ABF]** Ryan O'Donnell，*Analysis of Boolean Functions*（`arXiv:2105.10386`）——Ch. 1–2 Walsh–Hadamard 展开、影响力、BLR 测试与 Arrow 定理（第 5 章）；Ch. 4 随机限制与切换引理（第 12 章）；Ch. 7、9 噪声稳定性、超压缩与 KKL 定理（第 5 章）。
3. **[Goldreich PT]** Oded Goldreich，*Introduction to Property Testing*（v3 草稿，Weizmann 作者主页）——Ch. 2 线性性与低次测试，Ch. 8 稠密图性质检测（第 5 章）。
4. **[Spielman SAGT]** Daniel A. Spielman，*Spectral and Algebraic Graph Theory*（耶鲁作者主页）——Ch. 2–6 邻接矩阵、Laplacian、Courant–Fischer 与 Cheeger 不等式，Ch. 21 扫面割与扩图（第 6 章）；Ch. 3 图着色与代数方法（第 3 章）。
5. **[HLW Expander]** Shlomo Hoory, Nathan Linial & Avi Wigderson，*Expander Graphs and Their Applications*（*Bull. AMS* OA）——§2–5 谱隙、Expander Mixing、随机游走与 Alon–Boppana 界，§9 Zig-Zag 组合构造（第 6 章）。
6. **[Vadhan PR]** Salil P. Vadhan，*Pseudorandomness*（哈佛 SEAS 作者主页）——Ch. 2 概率基础与随机性（第 4 章）；Ch. 4 扩图随机游走与去随机化（第 6 章）；Ch. 7 伪随机生成器与 Nisan–Wigderson 构造（第 14 章）。

### 组合优化、近似算法与算法博弈论

1. **[Erickson Alg]** Jeff Erickson，*Algorithms*（UIUC 作者主页，CC BY 4.0）——Ch. 8–11 最短路、Johnson 重权、最大流最小割与匹配（第 7 章）；FFT 专题节（第 16 章）。
2. **[Schrijver CO]** Alexander Schrijver，*A Course in Combinatorial Optimization*（CWI 作者主页）——Ch. 1–3 最短路、网络流与一般图匹配（第 7 章）；Ch. 5–6 拟阵、拟阵交与次模函数最小化/最大化（第 8 章）。
3. **[WS Approx]** David P. Williamson & David B. Shmoys，*The Design of Approximation Algorithms*（康奈尔作者官网）——Ch. 1–2 贪心与局部搜索、Ch. 6–7 SDP 舍入与原始-对偶法、Ch. 14 不可近似性与在线分析（第 8 章）。
4. **[Nisan AGT]** Noam Nisan, Tim Roughgarden, Éva Tardos & Vijay V. Vazirani，*Algorithmic Game Theory*（康奈尔主页 OA）——Ch. 1–4 Nash 均衡、$\mathsf{PPAD}$ 与无悔学习，Ch. 9 机制设计与 VCG，Ch. 13 最优拍卖，Ch. 17–18 路由与无政府代价（第 9 章）。
5. **[Roughgarden CS364A]** Tim Roughgarden，*CS364A Algorithmic Game Theory*（作者官网 20 讲汇总）——Lect. 1–17 机制设计、Myerson 引理、平滑性框架与粗相关均衡（第 9 章）。

### 形式语言与可计算性（一阶逻辑与不完备性专著见卷二·附录 B）

1. **[OLP IC]** The Open Logic Project，*Incompleteness and Computability*（CC BY 4.0）——Ch. 2、6 图灵机、$\lambda$-演算与停机不可判定（第 10 章；一阶语义、完备性与不完备定理主体已迁至卷二·附录 B）。
2. **[Barak TCS]** Boaz Barak，*Introduction to Theoretical Computer Science*（`introtcs.org`）——Ch. 5–10 有限自动机、图灵机、通用机、不可计算性与 Kolmogorov 复杂度（第 10 章）；Ch. 13–17 时间空间复杂度与 $\mathsf{NP}$-完全性（第 11 章）。

### 计算复杂度谱系与量子信息

1. **[AB Complexity]** Sanjeev Arora & Boaz Barak，*Computational Complexity: A Modern Approach*（普林斯顿官方草稿）——Ch. 1–5、22 层级定理、Cook–Levin、空间复杂度、$\mathsf{PH}$ 与描述复杂度（第 11 章）；Ch. 6、13–14 非一致电路、通信与证明复杂度（第 12 章）；Ch. 16–17 $\sharpP$、Toda 定理与算术电路（第 13 章）；Ch. 7–8、11、20–21 $\mathsf{BPP}$、$\mathsf{IP}=\mathsf{PSPACE}$、PCP 与去随机化（第 14 章）。
2. **[SY Arith]** Amir Shpilka & Amir Yehudayoff，*Arithmetic Circuits: A Survey of Recent Results and Open Questions*（*FnT TCS*）——Ch. 1–4 算术电路、PIT / Schwartz–Zippel、行列式与积和式及 $\mathsf{VP}/\mathsf{VNP}$（第 13 章）；Baur–Strassen、VSBR 深度约化与部分导数下界（第 20 章）。
3. **[Thaler PAZK]** Justin Thaler，*Proofs, Arguments, and Zero-Knowledge*（乔治城作者主页）——Ch. 3–4 多线性扩张、Sum-Check 与 $\mathsf{IP}$（第 14 章）；Ch. 10–14 R1CS/QAP、多项式承诺、SNARK 与 FRI-STARK（第 18 章）。
4. **[de Wolf QC]** Ronald de Wolf，*Quantum Computing: Lecture Notes*（`arXiv:1907.09415`）——Ch. 1–7 量子线路、QFT、Shor 与 Grover，Ch. 11 BBBV 查询下界，Ch. 13–14 量子信息与纠错（第 15 章）。
5. **[Watrous TQI]** John Watrous，*The Theory of Quantum Information*（滑铁卢大学作者主页）——Ch. 2 密度算子与 CPTP 量子信道，Ch. 5 von Neumann 熵与 Holevo 界（第 15 章）。
6. **[Gottesman QEC]** Daniel Gottesman，*Surviving as a Quantum Computer in a Classical World*（2024 Draft，马里兰大学主页）——Ch. 1–3 量子纠错条件、稳定子群与 Steane 码，Ch. 19 拓扑表面码（第 15 章）。

### 代数算法、编码理论与现代密码学

1. **[Shoup NTB]** Victor Shoup，*A Computational Introduction to Number Theory and Algebra*（2nd ed.，`shoup.net`）——Ch. 4、10–11、15、17 同余、Miller–Rabin、二次剩余、离散对数与有限域多项式算术（第 16–17 章；素性/分解/离散对数核心亦见卷六·第 5 章）。
2. **[GRS Coding]** Venkatesan Guruswami, Atri Rudra & Madhu Sudan，*Essential Coding Theory*（UB CSE 作者主页）——Ch. 1–7 线性码、Hamming/Singleton/GV 界、Shannon 信道编码、RS 码，Ch. 11、13、15 Berlekamp–Welch、列表译码与极化/LDPC 码（第 17 章）。
3. **[BS Crypto]** Dan Boneh & Victor Shoup，*A Graduate Course in Applied Cryptography*（v0.6，`cryptobook.us`）——Ch. 2–5、8、15、19–20、22–23 语义安全、PRG/PRF、抗碰撞哈希、$\Sigma$-协议与零知识（第 18 章）；Ch. 17 格基与 LWE 加密（第 19 章）。
4. **[EKR MPC]** David Evans, Vladimir Kolesnikov & Mike Rosulek，*A Pragmatic Introduction to Secure Multi-Party Computation*（`securecomputation.org`）——Ch. 2–3 秘密共享、不经意传输与 Yao 混淆电路（第 18 章）。
5. **[Regev Lattices]** Oded Regev，*Lattices in Computer Science*（NYU Courant 12 讲讲义）——Lect. 1–8 格几何、Minkowski 定理、LLL 算法、对偶格与 LWE 归约（第 19 章）。
6. **[Peikert Lattice]** Chris Peikert，*A Decade of Lattice Cryptography*（IACR ePrint 2015/939）——§2、§4–6 离散高斯、Ring-LWE、全同态加密 GSW 与自举（第 19 章）。

### 算术电路与张量复杂度前沿

1. **[OpenAI Math VP$\neq$VNP]** OpenAI Math，*VP and VNP Are Different*（Nov 23, 2026，`openai/math`）——§1–3、§9 严格缩短框架、扩图平衡割下界、展伸复杂度与 $\mathsf{VP}\neq\mathsf{VNP}$ 分离架构（第 20 章）。

## 全卷第 1–20 章“百家之长”溯源与跨卷调用矩阵




**表 B.1：第一、二编（第 1–6 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 1 章 生成函数、反演与对称计数 | Stanley EC1 Ch. 1–3；Wilf GF Ch. 1–3；FS AC Ch. I–II | Rust：模 $998\,244\,353$ 形式幂级数牛顿求逆/对数与 P\'olya 颈链核验；发散级数 $2^{\binom{n}{2}}$ 不可直接求值 | 调用卷一·第 2 章类型半环、卷四·第 2 章群作用；输出至第 7 章匹配与第 16 章 NTT |
| 第 2 章 解析组合学：奇点分析与渐近估计 | FS AC Ch. I–II、IV、VI、VIII；Wilf GF Ch. 5 | Python：复圆周 Cauchy 数值积分提取系数对比迁移/鞍点渐近；多主奇点周期振荡 | 调用卷三·第 7 章复分析与留数；输出至卷七·第 4 章渐近与矩法 |
| 第 3 章 极值图论、图结构与线性代数/熵方法 | Zhao GTAC Ch. 1–2；Spielman SAGT Ch. 3 | Rust/Python：局部搜索构造无 $K_4$/无 $C_4$ 极值图与 $\mathbb{F}_2$ 奇偶城秩检验；正则性引理塔式界 | 调用卷四·第 1 章线性代数与卷七·第 6 章熵不等式 |
| 第 4 章 概率方法与随机图相变 | Zhao GTAC Ch. 1；AB Complexity 概率附录；Vadhan PR Ch. 2 | Rust：Moser–Tardos $k$-SAT 重采样求解器与 $G(n,c/n)$ 并查集巨分支相变；一阶矩发散但概率趋零 | 调用卷三·第 4 章测度论与卷七·第 1 章现代概率论；输出至卷七·第 4 章高维集中 |
| 第 5 章 加性组合、布尔函数 Fourier 分析与性质检测 | O'Donnell ABF Ch. 1–2、7、9；Zhao GTAC Ch. 6–7；Goldreich PT Ch. 2、8 | Rust/Python：原地 FWHT 算多数/部落函数谱能量与影响力、BLR 线性测试；部落函数紧逼 KKL | 调用卷四·第 3 章有限群表示；输出至第 12 章切换引理与第 14 章 PCP |
| 第 6 章 谱图论与扩图构造 | Spielman SAGT Ch. 2–6、21；HLW Expander §2–5、§9；Vadhan PR Ch. 4 | Python：Paley 图、随机正则图与 Zig-Zag 谱隙对比 Alon–Boppana 界及扫面割；哑铃图慢混合 | 调用卷三·第 12 章自伴算子谱定理；输出至第 14 章去随机化与卷十·第 15 章 MCMC 混合时间 |




**表 B.2：第三、四编（第 7–10 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 7 章 图论算法、网络流与匹配对偶 | Erickson Alg Ch. 8–11；Schrijver CO Ch. 1–3 | Rust：Dinic 最大流与最小割证书提取、二分图 König 对偶核验；无理容量 Ford–Fulkerson 不终止 | 呼应第 1 章 Dilworth 定理；输出至卷十·第 11 章 LP 强对偶与全幺模性 |
| 第 8 章 拟阵、次模优化、近似算法与在线竞争 | Schrijver CO Ch. 5–6；WS Approx Ch. 1–2、6–7、14 | Rust/Python：Edmonds 拟阵交求彩虹生成树与在线分页 LRU/FIFO/Marking 竞争比；非拟阵贪心失效 | 输出至卷十·第 11 章 SDP 舍入与卷十·第 12 章在线凸优化遗憾 |
| 第 9 章 算法博弈论、机制设计与分布式共识导引 | Nisan AGT Ch. 1–4、9、13、17–18；Roughgarden CS364A Lect. 1–17 | Python：VCG 组合拍卖、Myerson 保留价收益、Braess 路由均衡与乘法权重无悔收敛；Braess 悖论 | 调用卷五·第 1 章 Brouwer 不动点；输出至卷十·第 12–14 章在线学习与博弈 |
| 第 10 章 形式语言、时序逻辑、可计算性与 Kolmogorov 复杂度 | Barak TCS Ch. 5–10；OLP IC Ch. 2、6 | Rust：通用单带图灵机（Busy Beaver）与 LTL/Büchi 嵌套 DFS 反例检测；满足泵引理的非正则语言 | 调用卷一·第 9 章笛卡尔闭范畴（$\lambda$-演算）；输出至第 11 章时间空间复杂度 |




**表 B.3：第五、六编（第 11–19 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 11 章 经典时间空间复杂度与描述复杂度 | AB Complexity Ch. 1–5、22；Barak TCS Ch. 13–17 | Rust：迷你 CDCL SAT 求解器实测 3-着色与鸽笼 $\mathrm{PHP}$；Baker–Gill–Solovay 相对化障碍 | 承接卷二·第 1 章逻辑与本卷第 10 章图灵机；输出至第 12–14 章下界、计数与交互证明 |
| 第 12 章 电路、通信、证明复杂度与细粒度/参数化硬度 | AB Complexity Ch. 6、13–14；O'Donnell ABF Ch. 4 | Python：随机限制 $k$-CNF 决策树坍缩、通信矩阵秩与树宽独立集 FPT DP；自然证明障碍 | 调用第 3 章树宽与第 5 章布尔限制；输出至第 13 章算术电路下界 |
| 第 13 章 计数复杂度与代数复杂度 | AB Complexity Ch. 16–17；SY Arith Ch. 1–4 | Rust/Python：Gray 码 Ryser 积和式、Tutte 矩阵随机匹配检测与 DNF FPRAS；判定易而计数难 | 调用第 1 章容斥与卷四·第 4 章多项式环（及卷四·第 17 章计算代数）；呼应卷十·第 15 章 MCMC 采样 |
| 第 14 章 随机复杂度、交互证明与 PCP 定理 | AB Complexity Ch. 7–8、11、20–21；Thaler PAZK Ch. 3–4；Vadhan PR Ch. 7 | Python：有限域多线性扩张与交互 Sum-Check 协议、扩图游走误差放大；无线性化次数爆炸 | 调用第 5 章 BLR 与第 6 章扩图；输出至第 18 章简洁零知识证明 |
| 第 15 章 量子计算、量子信息论与量子纠错 | de Wolf QC Ch. 1–7、11、13–14；Watrous TQI Ch. 2、5；Gottesman QEC Ch. 1–3、19 | Python：态矢量与密度矩阵模拟 QFT/Shor 分解 $15$、Grover 与 7-比特 Steane 纠错；经典码不防相位错 | 调用卷三·第 12 章 Hilbert 空间算子与卷四·第 1 章张量积；呼应第 17 章纠错码 |
| 第 16 章 代数与数论算法引擎 | Shoup NTB Ch. 4、10–11、15、17；Erickson Alg FFT 节 | Rust：迭代位反转 NTT（模 $998\,244\,353$）、负包裹卷积与 Newton 幂级数求逆（素性/分解见卷六·第 5 章） | 调用卷四·第 7 章有限域与卷六·第 5 章数论算法；加速第 1 章形式幂级数算术 |
| 第 17 章 信息论、信源/信道编码与现代纠错码 | GRS Coding Ch. 1–7、11、13、15；Shoup NTB 有限域章 | Python：$\mathbb{F}_{257}$ Reed–Solomon Berlekamp–Welch 译码与 LDPC Tanner 图和积；超 $d/2$ 唯一译码失效 | 调用卷四·第 7 章有限域多项式；输出至第 18 章秘密共享与卷七·第 6 章信息论下界 |
| 第 18 章 现代密码学基石、安全多方计算与零知识证明 | BS Crypto Ch. 2–5、8、15、19–20、22–23；Thaler PAZK Ch. 10–14；EKR MPC Ch. 2–3 | Python：Schnorr 零知识认证（含模拟器/抽取器）、Shamir 门限共享与 R1CS/QAP 校验；复用随机数泄私钥 | 调用第 14 章交互证明与第 17 章 RS 插值；输出至第 19 章后量子格密码 |
| 第 19 章 格几何算法、后量子密码与全同态加密 | Regev Lattices Lect. 1–8；Peikert Lattice §2、§4–6；BS Crypto Ch. 17 | Python：对偶格平滑、小工具分解 $G^{-1}$、GSW 同态 $\mathrm{NAND}$ 与模数切换（Minkowski/LLL 见卷六·第 6 章） | 调用卷六·第 6 章格基约简、卷十·第 2 章 QR 正交分解与卷七·第 4 章亚高斯集中 |




**表 B.4：第七编（第 20 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 代码镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 20 章 算术电路下界、矩阵乘法与 $\mathsf{VP}$ vs $\mathsf{VNP}$ | SY Arith Ch. 2–4（Baur–Strassen、VSBR、移位偏导）；OpenAI Math VP$\neq$VNP §1–3、§9 | Python：Strassen/Laderman 乘法检验、$W$-张量边界秩、$\det_3/\operatorname{perm}_3$ 的 $\mathrm{SPD}$ 秩与 Mignon–Ressayre Hessian 秩 | 承接第 13 章代数复杂度，联动卷六·第 17–20 章张量渐近谱与算术张量几何 |
