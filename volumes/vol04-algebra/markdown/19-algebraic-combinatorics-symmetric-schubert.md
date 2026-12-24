# 第 19 章 代数组合：对称函数、Schubert 演算与组合 Hodge 理论

> [!TIP] 用表示论与代数几何不变量解决离散计数与单峰性猜想
> 本章将第 3 章对称群 Young 表与第 11 章 Grassmannian Plücker 嵌入深化为现代代数组合三大支柱：Hopf 代数视角下的对称函数环 $\Lambda$（Schur 基、RSK 双射与 Littlewood–Richardson 规则）、旗流形 Schubert 多项式演算，以及 Adiprasito–Huh–Katz 打破半个世纪僵局的拟阵组合 Hodge 理论。待补齐完整证明、Python/SymPy 镜像与 6 道分层习题及解答。

## 19.1 对称函数环 $\Lambda$、Schur 函数与 Hopf 代数

- TODO：单变元、初等 $e_\lambda$、完全齐次 $h_\lambda$、幂和 $p_\lambda$ 与 Schur 函数 $s_\lambda$ 五组基及转换矩阵（Kostka 数）。
- TODO：Hall 内积、Cauchy 恒等式 $\sum s_\lambda(x)s_\lambda(y) = \prod(1-x_iy_j)^{-1}$、Jacobi–Trudi 行列式与 $\Lambda$ 的自对偶 Hopf 代数结构（回调第 15 章 Hopf 代数）。
- TODO：Frobenius 特征映射（将 $\bigoplus_n R(S_n)$ 等距同构至 $\Lambda$，直连第 3 章 Specht 模）。

## 19.2 RSK 对应、Littlewood–Richardson 规则与晶体

- TODO：Schensted 行插入、RSK 双射（非负整数矩阵 $\leftrightarrow$ 同形半标准 Young 表偶）及 Erd\H{o}s–Szekeres 单调子序列推论。
- TODO：jeu de taquin、Littlewood–Richardson（LR）规则与蜂窝（Knutson–Tao）证明 $\mathrm{GL}_n$ 张量积重数正性与饱和性定理。

## 19.3 Grassmannian 与旗流形 Schubert 演算

- TODO：Schubert 胞腔分解、$H^*(\mathrm{Gr}(k,n), {\mathbb{Z}})$ 的 Schur 基同构与 Pieri / Giambelli 公式（联系卷五·第 10 章上同调环）。
- TODO：Lascoux–Schützenberger 分差算子 $\partial_i$、Schubert 多项式 $\mathfrak{S}_w$ 与几何解释（为什么一般结构常数仍缺乏纯粹组合规则）。

## 19.4 组合 Hodge 理论与拟阵对数凹性

- TODO：无环拟阵（回调卷九·第 8 章）的 Bergman 扇与 Chow 环 $A^*(M)$ 呈示。
- TODO：Adiprasito–Huh–Katz 证明框架：Kähler 包装（Poincaré 对偶、Hard Lefschetz 与 Hodge–Riemann 双线性关系，对照卷五·第 18 章）推出 Heron–Rota–Welsh 猜想（特征多项式系数的对数凹性）与 Mason 猜想。

## 19.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (SymPy/NumPy) 实现 (a) RSK 双射与逆映射（验证 Cauchy 恒等式）；(b) Schur 乘法 LR 系数自动计算；(c) 对均匀拟阵 $U_{k,n}$ 与小图拟阵（如 $K_4$）显式构建 Chow 环乘法表并检验 Hodge–Riemann 符号特征与色多项式对数凹性。
- TODO（习题，对应 `_sol_19.tex`）：(1) 易：手算 $e_2^2$ 的 Schur 展开与 $\mathrm{Gr}(2,4)$ 上四条一般直线相交数 $\sigma_1^4 = 2$；(2) 易：验证 Jacobi–Trudi 行列式给出 $s_{(2,1)}$；(3) 中：证明 RSK 插入保持逆矩阵对称性（$A^T \leftrightarrow (Q, P)$）并推导出回文对合计数；(4) 中：用分差算子算出 $S_3$ 全部 6 个 Schubert 多项式；(5) 难：证明 $K_4$ 图形拟阵 Chow 环在丰沛类 $\ell = \sum c_F x_F$ 下满足 1 维 Hodge–Riemann 指标定理（恰好一个正特征值）；(6) 编：验证 $n \le 6$ 时任意 $S_n$ 排列经 RSK 得到最长递增子序列长度恰等于第一行长度 $\lambda_1$。
