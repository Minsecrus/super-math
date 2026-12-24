# 第 21 章 代数 $K$-理论进阶、导出代数几何与谱代数几何

> [!TIP] 用稳定同伦与高阶范畴改造代数几何的基础语言
> 本章将第 11–12 章经典概形与第 16 章 DGA/Koszul 推向 21 世纪同伦代数前沿：先梳理 Quillen/Waldhausen 高阶代数 $K$-理论与 Voevodsky 范数剩余同构定理，再以单纯交换环与导出概形修复非横截纤维积维数损失，最终俯瞰 Lurie $E_\infty$-环谱代数几何与 THH/TC 迹方法（衔接卷八·第 19 章虚基本类）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 21.1 低阶 $K$-群、Milnor $K$-理论与 Quillen/Waldhausen 构造

- TODO：$K_0(R)$（Grothendieck 群）、$K_1(R) = \mathrm{GL}(R)^{\mathrm{ab}}$、Whitehead 引理与 $K_2(R)$（Steinberg 符号与 Matsumoto 域表述）；Milnor $K$-理论 $K_*^M(F)$。
- TODO：Quillen $+$-构造与 $Q$-构造（正合范畴）、Devissage/Localization/Resolution 三大基本定理与 Bass 根本定理；Waldhausen $S_\bullet$-构造（带弱等价范畴）。
- TODO：Voevodsky 范数剩余同构定理（Bloch–Kato 猜想：$K_n^M(F)/\ell \xrightarrow{\sim} H^n_{\mathrm{\acute{e}t}}(F, \mu_\ell^{\otimes n})$，回调第 12 章平展上同调）概览。

## 21.2 导出概形、余切复形与位移辛几何

- TODO：动画环（Animated / Simplicial Commutative Rings）与导出仿射概形 $\mathrm{dSpec}(A)$；为何两条切线交截在经典概形丢掉 $\mathrm{Tor}_1$ 而导出纤维积精确保留。
- TODO：导出余切复形 $\mathbb{L}_{X/Y}$（衔接第 16 章 André–Quillen 同调）与 Behrend–Fantechi 完美障碍理论/虚基本类（直供卷八·第 19 章 Gromov–Witten）。
- TODO：Pantev–To\"en–Vaquié–Vezzosi（PTVV）$n$-位移辛结构与相交模空间（导出辛约化、DT 不变量）概览。

## 21.3 $E_\infty$-环谱、谱代数几何与 THH/TC

- TODO：交换环谱（$E_\infty$-rings，回调卷一·第 18 章稳定 $\infty$-范畴与卷五·第 12 章谱）、平坦谱概形与拟凝聚层稳定 $\infty$-范畴 $\mathrm{QCoh}(X)$。
- TODO：拓扑 Hochschild 同调 $\mathrm{THH}$、拓扑循环同调 $\mathrm{TC}$ 与 Nikolaus–Scholze 现代重构、Bökstedt–Hsiang–Madsen 分圆迹（Cyclotomic Trace）及 Bhatt–Morrow–Scholze 棱镜/motivic 滤过鸟瞰（联系卷六·第 16 章）。

## 21.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (SymPy) (a) 实现 Dold–Kan 对应（有限长度链复形 $\leftrightarrow$ 单纯阿贝尔群的归一化 Moore 复形往返转换）；(b) 计算抛物线 $y = x^2$ 与 $x$-轴相切交截的导出张量积 $k[x,y]/(y)\otimes^{\mathbb{L}}_{k[x,y]} k[x,y]/(y-x^2)$ 完整同调并验证 $\mathrm{Tor}_1$ 与 Euler 示性数守恒。
- TODO（习题，对应 `_sol_21.tex`）：(1) 易：用初等矩阵交换子证明 Whitehead 引理 $[E(R), E(R)] = E(R)$；(2) 易：计算 $K_0({\mathbb{Z}}), K_1({\mathbb{Z}}), K_0(k[x,y])$ 并用 Quillen–Suslin 解释射影模自由；(3) 中：验证 $\mathbb{P}^1$ 上 $K_0(\mathrm{Coh}(\mathbb{P}^1)) \cong {\mathbb{Z}}^2$ 与欧氏配对；(4) 中：用 Koszul 复形显式计算非横截平面曲线交截的 $\mathrm{Tor}_0, \mathrm{Tor}_1$ 与 Serre 交数；(5) 难：证明 $K_2({\mathbb{Q}}) \cong {\mathbb{Z}}/2 \oplus \bigoplus_p {\mathbb{F}}_p^\times$（Tate 证明主干，涉及二次互反）；(6) 编：验证 Dold–Kan 在度数 $\le 3$ 的单纯群面/退化恒等式。
