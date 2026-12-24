# 第 11 章 描述集合论：Borel/射影层级与决定性公理

> [!TIP] 研究实数集与 Polish 空间中可定义集合的正则性
> 本章将测度论与拓扑学（卷三·第 2、4 章）推向极端精细的描述层级：建立 Polish 空间上的 Borel 层级、解析集 $\boldsymbol{\Sigma}^1_1$（Lusin 分离与非 Borel 性）、射影层级与 Kond\^o 一致化，最终完整梳理 Martin 对 Borel 决定性的精巧证明，并对接 Woodin 基数与决定性公理（AD）下全部实数集的正则性。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 11.1 Polish 空间、Borel 层级与解析集

- TODO：Baire 空间 $\omega^\omega$（同胚于无理数）、Cantor 空间 $2^\omega$ 与超限 Borel 层级 $\boldsymbol{\Sigma}^0_\alpha / \boldsymbol{\Pi}^0_\alpha$（通用集与对角线严格层级）。
- TODO：Suslin 方案与解析集 $\boldsymbol{\Sigma}^1_1$（Borel 集连续像/良基树投影）；Lebesgue 纠错典故（投影不保 Borel 性）。
- TODO：Lusin 第一分离定理（两不相交解析集可用 Borel 集分离）、Suslin 定理（$\boldsymbol{\Delta}^1_1 = \text{Borel}$）与解析集普遍 Lebesgue 可测/具有 Baire 性质/完美集性质。

## 11.2 射影层级、树结构与一致化

- TODO：射影集 $\boldsymbol{\Sigma}^1_n / \boldsymbol{\Pi}^1_n$、光面（Lightface）有效层级 $\Sigma^1_n / \Pi^1_n$ 与 Kleene 范式。
- TODO：量阶（Scale）性质、Kond\^o $\boldsymbol{\Pi}^1_1$ 一致化定理；说明在 $V=L$ 下 $\Delta^1_2$ 存在良序实数集（破坏可测性），因此高阶射影正则性独立于 ZFC。

## 11.3 无限博弈、Borel 决定性与 AD

- TODO：Gale–Stewart 博弈、开/闭决定性（反证赢家策略）与 Martin（1975）Borel 决定性定理完整证明主干（覆盖解开法 Unraveling）。
- TODO：决定性公理（AD）推论：全实数集 Lebesgue 可测、具有 Baire 性质与完美集性质（故 AD 与 AC 矛盾），但 $\mathrm{Con}(\text{无穷多 Woodin 基数}) \iff \mathrm{Con}(\mathrm{ZF}+\mathrm{AD})$（Martin–Steel–Woodin）。
- TODO：Borel 等价关系与银（Silver）二分定理、Glimm–Effros 二分定理（与遍历论/算子代数联系）。

## 11.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 实现有限深度 Gale–Stewart / Banach–Mazur 博弈树逆向归纳与必胜策略提取器，并在 Cantor 树 $2^{<\omega}$ 上构造闭集/良基树验证秩函数（Kleene–Brouwer 序）。
- TODO（习题，对应 `_sol_11.tex`）：(1) 易：证明任意闭集 $F\subseteq\omega^\omega$ 同胚于某修剪树 $[T]$ 的无限分支集；(2) 易：证明开博弈决定性（Gale–Stewart）；(3) 中：证明 $\omega^\omega$ 上存在 $\boldsymbol{\Sigma}^1_1 \setminus \text{Borel}$ 集合（通用解析集对角线）；(4) 中：用 Banach–Mazur 博弈证明任意集合具有 Baire 性质时 Player II 获胜等价于来集；(5) 难：证明若全部集合决定（AD），则 ${\mathbb{R}}$ 上无自由超滤子且不存在非可测集；(6) 编：编写有穷树 Kleene–Brouwer 线性序构造器并检测非良基环。
