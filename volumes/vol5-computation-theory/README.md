# 第五卷《超级计算理论：组合、逻辑、复杂度与现代密码》

> **Super Theory of Computation: Combinatorics, Logic, Complexity, and Cryptography**

六编 20 章，主书 49 页，独立全解 8 页。全卷 120 题，168 条英中索引，60 段程序。配套语言为 Rust / Python（NumPy）。

[主书 PDF](./超级计算理论.pdf)　·　[全解 PDF](./超级计算理论_习题全解.pdf)　·　[分卷前言](./markdown/00-preface.md)　·　[阅读目录](./markdown/SUMMARY.md)　·　[习题全解](./markdown/solutions.md)

同一个二部图能否完美匹配、有多少种完美匹配、如何均匀抽出一种完美匹配，分别通向网络流、积和式和采样。建议对照第 7、14 章，再读卷六的马尔可夫链采样。

从一条最短路的证书读到一个下界的证明。每章用小规模构造检验推导，再考察参数变化或边界情形。密码部分的参数仅供手算和教学。

## 目录

### 计数组合与解析组合学

- [第 1 章 生成函数、反演与对称计数](./markdown/01-series.md)
- [第 2 章 解析组合学与奇点估计](./markdown/02-asymptotics.md)

### 极值、概率、加性组合与谱图论

- [第 3 章 极值图、着色与熵方法](./markdown/03-extremal.md)
- [第 4 章 概率方法与随机图相变](./markdown/04-random.md)
- [第 5 章 加性组合、布尔谱与性质检测](./markdown/05-fourier.md)
- [第 6 章 谱图论、游走与扩图](./markdown/06-spectral.md)

### 组合优化、近似算法与博弈

- [第 7 章 最短路、网络流与匹配对偶](./markdown/07-flow.md)
- [第 8 章 拟阵、次模优化与在线竞争](./markdown/08-greedy.md)
- [第 9 章 博弈、机制设计与分布式共识](./markdown/09-games.md)

### 数理逻辑、证明论与可计算性

- [第 10 章 一阶逻辑、证明论与可满足性](./markdown/10-logic.md)
- [第 11 章 形式语言、时序逻辑与不可计算性](./markdown/11-machines.md)

### 计算复杂度与量子信息

- [第 12 章 时间、空间与描述复杂度](./markdown/12-classes.md)
- [第 13 章 通信、电路与细粒度下界](./markdown/13-lower.md)
- [第 14 章 计数复杂度与代数电路](./markdown/14-counting.md)
- [第 15 章 随机计算、交互证明与局部核查](./markdown/15-proofs.md)
- [第 16 章 量子信息、算法与纠错](./markdown/16-quantum.md)

### 代数算法、编码与现代密码

- [第 17 章 有限域变换与数论算法](./markdown/17-ntt.md)
- [第 18 章 熵、信道容量与纠错码](./markdown/18-coding.md)
- [第 19 章 随机化加密、秘密分享与零知识](./markdown/19-privacy.md)
- [第 20 章 格约简、带误差学习与同态计算](./markdown/20-lattices.md)

### 附录与索引

- [附录 A 核心术语与结论速查](./markdown/app-a-glossary.md)
- [附录 B 分章读物与跨卷导读](./markdown/app-b-reading-guide.md)
- [名词索引（英中对照）](./markdown/app-d-index.md)

## 校核与延伸阅读

[原典清单](./sources/MANIFEST.md)记录各书的来源，附录 B 按章列出选读书目。更多选题和实验方案见[全书路线图](../../ROADMAP.md)。从仓库根目录执行下列命令即可重建本卷并运行书中的程序，所需环境见[根目录说明](../../README.md)。

```powershell
.\build.ps1 -Volume vol5
python shared/tools/check_examples.py --volume 5
```
