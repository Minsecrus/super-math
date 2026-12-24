# 第 22 章 凝缩数学、动机上同调与 $\mathbb{A}^1$-同伦论导引

> [!TIP] 统一拓扑代数基础与代数簇的泛上同调理论
> 本章并列呈现两项重塑现代代数与几何基石的宏伟纲领：其一是 Clausen–Scholze 凝缩数学（Condensed Mathematics），以射有限集位点上的层彻底修复拓扑阿贝尔群不是阿贝尔范畴的痼疾，并提出固体/液态张量积以统一泛函分析与 $p$-进解析几何；其二是 Morel–Voevodsky 动机上同调与 $\mathbb{A}^1$-同伦论，以仿射直线替代单位区间建立代数簇的同伦理论与泛上同调。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 22.1 凝缩集合、凝缩阿贝尔群与固体/液态理论

- TODO：为何 $\mathbf{TopAb}$ 失败（连续双射 ${\mathbb{R}}_{\mathrm{disc}} \to {\mathbb{R}}$ 非同构，无好核/余核）；射有限集（Profinite Sets）与极不连通集（Extremally Disconnected = Stone–Čech $\beta S$）作为射影生成元。
- TODO：$\mathbf{CondSet}$ / $\mathbf{CondAb}$ 满足 Grothendieck 公理 AB5、AB6 与 AB4*（完全阿贝尔范畴且有足够投射对象）；集合论基数截断（$\kappa$-small）与光凝缩（Light Condensed）改进。
- TODO：固体阿贝尔群（Solid ${\mathbb{Z}}_\blacksquare[S] \cong \prod {\mathbb{Z}}$，覆盖非阿基米德分析）与液态实向量空间（Liquid $p$-Banach，Scholze–Clausen 经 Lean 4 形式化核验的 Liquid Tensor Experiment 核心定理陈述）；衔接卷三·第 11 章局部凸空间与卷六·第 16 章类完美空间。

## 22.2 动机复形、Nisnevich 拓扑与 Voevodsky 范畴

- TODO：Nisnevich 拓扑（介于 Zariski 与 étale 之间，保留域上点提升）与有限对应范畴 $\mathrm{Cor}_k$。
- TODO：带转移的预层/层（PST/NST）、同伦不变层、Suslin 奇异复形与几何动机导出范畴 $\mathbf{DM}(k)$。
- TODO：动机上同调 $H^{p,q}_{\mathcal{M}}(X, {\mathbb{Z}})$ 与 Bloch 高阶 Chow 群同构定理、$\mathbb{A}^1$-同伦不变性与 Beilinson–Lichtenbaum 猜想（回调第 21 章范数剩余同构）。

## 22.3 $\mathbb{A}^1$-同伦论、动机谱与 $\mathbb{A}^1$-枚举几何

- TODO：Morel–Voevodsky 不稳定 $\mathbb{A}^1$-同伦范畴 $\mathcal{H}(k)$ 与稳定动机谱范畴 $\mathbf{SH}(k)$（以 $\mathbb{P}^1 = S^1 \wedge \mathbb{G}_m$ 反演，对照卷五·第 12 章稳定谱）。
- TODO：代数 $K$-理论（$\mathrm{KGL}$）与代数配边（$\mathrm{MGL}$）的可表性；Morel $\mathbb{A}^1$-映射度取于 Grothendieck–Witt 环 $\mathrm{GW}(k)$ 及 Kass–Wickelgren 对三次曲面 27 条直线的算术计数应用。

## 22.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (a) 构造有限离散集射有限逆极限 ${\mathbb{Z}}_p$ 截断层化模型并验证固体自由模 $\mathrm{Ext}^1$ 消没示意；(b) 在有限域 ${\mathbb{F}}_q$ 上计算光滑三次曲面 27 条直线（以及带 $\mathrm{GW}({\mathbb{F}}_q)$ 判别式符号的权重和）验证 $\mathbb{A}^1$-计数不变量与实/复情形一致。
- TODO（习题，对应 `_sol_22.tex`）：(1) 易：验证 ${\mathbb{R}}_{\mathrm{disc}} \to {\mathbb{R}}$ 在 $\mathbf{TopAb}$ 中既是单态射又是满态射但非同构，而在 $\mathbf{CondAb}$ 中其余核非零；(2) 易：证明紧 Hausdorff 空间全都是射有限集的商（经 $\beta S$）；(3) 中：验证极不连通集上任意满射均存在连续截面（Stone–Čech 泛性质）；(4) 中：用 Nisnevich 区分正方形计算 $\mathbb{P}^1$ 的动机复形分解 ${\mathbb{Z}} \oplus {\mathbb{Z}}(1)[2]$；(5) 难：证明 $\mathrm{GW}({\mathbb{R}}) \cong {\mathbb{Z}} \times {\mathbb{Z}}$（秩与符号差）并核验实三次曲面带符号直线计数总和恒为 $3$；(6) 编：在多个有限域 ${\mathbb{F}}_q$ 上数值验证 $\mathrm{GW}({\mathbb{F}}_q)$ 等价判准（秩 + 判别式）。
