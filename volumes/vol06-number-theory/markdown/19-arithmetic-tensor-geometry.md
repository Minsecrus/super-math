# 第 19 章 算术张量几何（ATG）：Adèle 比较与 Hodge 滤过

> [!TIP] 将阿基米德与非阿基米德张量定价整合入统一的 Adèle 高度框架
> 本章将第 10 章 Adèle 环乘积公式、第 15 章 Arakelov 几何（Hermite 向量丛与斜率）、第 16 章 $p$-进 Hodge 滤过与第 17–18 章张量渐近谱/欧氏平均宽度定价汇入统一的算术张量几何（Arithmetic Tensor Geometry, ATG）体系，系统梳理张量 Adèle 比较定理、Hodge 滤过相容性与同步 Adèle 比较框架。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 19.1 数域张量格、Adèle 度量与斜率滤过

- TODO：数域 $K$ 上张量空间 $T \in V_1 \otimes \cdots \otimes V_k$ 的 Adèle 化：无穷位 Hermite 度规（第 18 章欧氏定价）与有限位 $p$-进超度量格（$\mathcal{O}_K$-模结构）。
- TODO：乘积公式下的 Arakelov 算术度数 $\widehat{\deg}$、张量斜率 $\widehat{\mu}$、Bost/Stuhler–Grayson 半稳定性与 Harder–Narasimhan（HN）典范滤过（对照第 15 章 Arakelov 几何）。

## 19.2 Adèle 比较定理与 Hodge 滤过

- TODO：阿基米德渐近谱/欧氏定价与算术高度/Arakelov 交截数之间的 Adèle 比较框架（将局部度量失衡转化为全局斜率上界）。
- TODO：Hodge 滤过与非阿基米德 $p$-进 Hodge 滤过（回调第 16 章 $\mathbf{B}_{\mathrm{dR}}/\mathbf{B}_{\mathrm{cris}}$ 周期环）在张量积与限制映射下的相容性。
- TODO：同时 Adèle 比较（Simultaneous Adelic Comparison）主干：在多组张量/多项式约束同时存在时统一控制阿基米德与有限位度量损耗，避免逐项放大损失常数。

## 19.3 算术张量不变量、高度比较不等式与下界传递

- TODO：算术张量秩、对数高度定价泛函与张量斜率不等式（Minkowski/Siegel 引理高维张量化接口，回调第 7 章）。
- TODO：建立向两类终端问题的标准传递接口：(a) 丢番图高度与超越性不等式（直通第 20 章 Schanuel/Vojta/abc）；(b) 代数电路与算术复杂度下界（联动卷九·第 20 章）。

## 19.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (Fraction/NumPy) 构造 ${\mathbb{Q}}$ 上低维带整数格结构的 Hermite 向量丛与 3 阶整数张量，逐位（$\infty$ 与小素数 $p=2,3,5$）计算 Arakelov 度数、斜率多边形（Harder–Narasimhan polygon），并数值检验张量积斜率次可加与 Adèle 高度乘积公式平衡。
- TODO（习题，对应 `_sol_19.tex`）：(1) 易：验证 ${\mathbb{Q}}$ 上一维 Hermite 线丛 $({\mathbb{Z}}, \|\cdot\|)$ 的 Arakelov 度数 $-\ln\|1\|$ 在基变换 $1 \mapsto q\in{\mathbb{Q}}^\times$ 下不变（乘积公式）；(2) 易：手算二维格 ${\mathbb{Z}}^2$（带非标准 Hermite 矩阵）的 Harder–Narasimhan 多边形与最大斜率 $\widehat{\mu}_{\max}$；(3) 中：验证 $p$-进格 ${\mathbb{Z}}_p^d$ 与无穷位欧氏范数在张量积下的度数公式 $\widehat{\deg}(E\otimes F) = \mathrm{rk}(F)\widehat{\deg}(E) + \mathrm{rk}(E)\widehat{\deg}(F)$；(4) 中：用 Minkowski 第二定理（第 7 章）写出二维 Arakelov 向量丛的 $h^0$（小向量个数）下界估计；(5) 难：证明带有过滤的有限维向量空间张量积的 HN 斜率比较引理（Faltings/Bost 经典步）；(6) 编：编写脚本在 $p$-进与欧氏位上随机生成低秩整数张量并验证算术斜率界与朴素高度界的紧度差。
