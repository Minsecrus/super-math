# 第 5 章 类型空间、Morley 秩与稳定理论导引

> [!TIP] 对一阶理论的无限模型进行分类与维数分析
> 本章进入 Shelah 分类理论大门：从 Stone 类型空间拓扑与不可辨识序列出发，定义强极小集与拟阵预几何维数，完整梳理 Morley 不可数范畴性定理（Baldwin–Lachlan 证明主干），并引入 $\kappa$-稳定性与分叉（Forking）抽象独立关系。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 5.1 Stone 类型空间与不可辨识序列

- TODO：完全 $n$-型空间 $S_n(A)$ 的紧 Hausdorff 零维拓扑、孤立型稠密与 Cantor–Bendixson 秩。
- TODO：怪物模型（Monster Model $\mathbb{M}$）约定、无限 Ramsey 定理与 Erd\H{o}s–Rado 提取不可辨识序列（EM-序列）。

## 5.2 强极小集、Morley 秩与 Morley 定理

- TODO：强极小理论中的代数闭包 $\mathrm{acl}$ 满足 Steinitz 交换律（拟阵预几何，呼应卷九·第 8 章），维数唯一决定模型同构类（$\mathrm{ACF}_0$ 超越次数与向量空间维数统一）。
- TODO：Morley 秩 $\mathrm{RM}$ 与 Morley 阶 $\mathrm{dM}$；$\omega$-稳定理论必有素模型与不可数饱和模型。
- TODO：Morley 不可数范畴性定理完整主干（Baldwin–Lachlan：$\aleph_1$-范畴 $\implies$ $\omega$-稳定 + 无 Vaughtian 对 $\implies$ 所有不可数基数范畴）。

## 5.3 稳定性与 Shelah 分叉独立性

- TODO：序性质（OP）、$\kappa$-稳定性等价刻画（无公式阶梯）与 Shelah 主线（超稳定/严格稳定/不稳定谱）。
- TODO：分裂（Dividing）与分叉（Forking）定义；稳定理论中非分叉拓展满足存在、单调、有限特征、对称、传递与驻留性，在 $\mathrm{ACF}$ 上恰为代数独立、在向量空间上恰为线性独立。
- TODO：Shelah 典范基（Canonical Bases）与虚元消除（$T^{\mathrm{eq}}$）概览。

## 5.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 枚举可数无限结构的有限片段（如等类无限等价关系、二部随机图 Rado 图、${\mathbb{F}}_2$-向量空间），计算有限参数集上 $S_1(A)$ 类型个数、$\mathrm{acl}$ 闭包拟阵基与 Cantor–Bendixson 秩演化。
- TODO（习题，对应 `_sol_05.tex`）：(1) 易：验证 $\mathrm{DLO}$ 满足 $\omega$-范畴但不满足 $\omega$-稳定（$|S_1({\mathbb{Q}})| = 2^{\aleph_0}$）；(2) 易：求无穷多个大小为 2 的等价类的理论 $T$ 的 $S_1(A)$ 与 Morley 秩/阶；(3) 中：证明强极小集中 $\mathrm{acl}$ 满足交换性质；(4) 中：证明 $\mathrm{ACF}_0$ 中 Morley 秩恰等于 Zariski 闭包 Krull 维数；(5) 难：证明无 Vaughtian 对与强极小集维度单射推出 Baldwin–Lachlan 结论；(6) 编：编写小型无限等价关系类型树并验证 Rado 图满足 $n$-扩张公理。
