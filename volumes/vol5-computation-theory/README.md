# 第五卷《超级计算理论》（规划骨架）

> **Super Theory of Computation: Combinatorics, Graphs, Optimization, Logic, Complexity, and Cryptography**  
> 镜像语言：**Rust / Python**（`arkworks-rs` · `petgraph` · `fpylll`） · 状态：骨架就绪

## 六大核心模块

1. **计数组合与解析组合学**：普通与指数生成函数、容斥与 Möbius 反演、Pólya 计数定理、奇点分析与留数渐近计数。
2. **极值图论、谱图论与概率方法**：Ramsey 定理、Turán 定理、Szemerédi 正则性引理、线性代数与熵方法、一阶与二阶矩方法、Lovász 局部引理、随机图相变阈值、图 Laplacian 与 Cheeger 不等式、Alon–Boppana 界与扩图谱构造。
3. **组合优化、拟阵与算法博弈**：最短路算法、网络最大流最小割定理、二分图与一般图匹配、拟阵贪心充要条件、拟阵交定理与次模函数极小化、LP 舍入与原始-对偶近似算法、在线竞争分析与算法博弈论 Nash 均衡/PPAD 初探。
4. **数理逻辑、形式语言与可计算性**：一阶逻辑完备性与紧致性定理、Löwenheim–Skolem 定理、Peano 算术与 Gödel 第一/第二不完备定理、有限自动机与 Chomsky 谱系、图灵机与 $\lambda$-演算等价性、归约与对角线法、Rice 定理、停机不可判定性与 Kolmogorov 复杂度。
5. **计算复杂度谱系**：时间与空间复杂度类 $\mathrm{P/NP/PH/PSPACE}$、Cook–Levin 定理、Savitch 定理与 Immerman–Szelepcsényi 定理、电路复杂度 $\mathrm{P/poly}$/$\mathrm{AC}^0$ 与 Håstad 切换引理、通信复杂度与细粒度复杂度；随机复杂度 $\mathrm{BPP/RL}$ 与困难度-随机性权衡、交互证明 $\mathrm{IP=PSPACE}$、PCP 定理与近似硬度、量子查询/Shor/Grover 算法与 $\mathrm{BQP/QMA}$ 边界。
6. **代数算法、编码与现代密码学**：FFT 与 NTT 多项式卷积、素性测试与数论算法、Shannon 信道编码定理、Hamming/Singleton 界、Reed–Solomon/LDPC 与局部可译码；单向函数与伪随机数生成器、零知识证明与 ZK-SNARK 算术电路、LLL 格基约简与基于格/LWE 的后量子密码学。

## 跨卷衔接

- 向上调用：**卷一**（CCC/$\lambda$-演算与逻辑语义）、**卷三**（有限域、多项式代数与格论）。
- 向下输出：**卷六**（谱图 Cheeger 间隙直连 MCMC 混合时间；LP 对偶与概率方法）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
