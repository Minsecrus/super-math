# 第 14 章 高度机器、Mordell–Weil 下降与 Faltings 定理路线

> [!TIP] 用算术高度衡量有理点复杂度并证明高亏格曲线有理点有限
> 本章将卷六·第 3 章椭圆曲线定性概述展开为可计算的定量算术几何：建立 Weil 高度机器与 Néron–Tate 典范高度二次型，完整走完弱 Mordell–Weil 定理、Kummer/Selmer/$\mathrm{III}$ 群与 2-下降法计算秩上界，并清晰拆解 Faltings 定理（Mordell 猜想）的两条经典证明脉络（Faltings Arakelov 同源估计与 Vojta 丢番图逼近路线，直通第 19–20 章）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 14.1 Weil 高度机器与 Néron–Tate 典范高度

- TODO：绝对值乘积公式、射影空间对数高度 $h(P)$、Northcott 有限性定理与 Weil 高度机器（Picard 群同态唯一性至 $O(1)$）。
- TODO：Tate 望远镜极限构造 Abel 簇典范高度 $\widehat{h}_D(P)$、正定二次型性质（$\widehat{h}(P)=0 \iff P$ 为挠点）、挠点有界定理（Lutz–Nagell、Mazur 有理椭圆曲线 15 种挠群分类与 Merel 一致有界定理）。

## 14.2 Galois 上同调、Selmer 群、$\mathrm{III}$ 与下降法

- TODO：弱 Mordell–Weil 定理（$E(K)/mE(K)$ 有限）通过非分歧 Kummer 扩张证明。
- TODO：精确正合列 $0 \to E(K)/mE(K) \to \mathrm{Sel}^{(m)}(E/K) \to \mathrm{III}(E/K)[m] \to 0$；Cassels–Tate 交错配对（$\#\mathrm{III}$ 若有限必为平方数！）。
- TODO：完整 2-下降算法实例（并解释 Selmer 三次曲线 $3x^3+4y^3+5z^3=0$ 如何见证非平凡 $\mathrm{III}$ 元素破坏局部–整体原理，回调第 8 章）。

## 14.3 Faltings 定理（Mordell 猜想）两条证明主干

- TODO：Parshin 构造（高亏格曲线有理点 $\implies$ 有限分歧覆叠族）化归至 Shafarevich 猜想与有限同源类定理。
- TODO：Faltings（1983）路线：Faltings 模高度、同源高度比较（Raynaud）、Tate 同态猜想（Abel 簇）与半单性；Vojta（1991）/Bombieri 丢番图逼近路线（Mumford 间隙原理 + Vojta 不等式直接推出曲线有理点有限，衔接第 20 章）。
- TODO：Chabauty–Coleman $p$-进积分有效求有理点方法（当秩 $< g$ 时有效给出 $C({\mathbb{Q}})$！）。

## 14.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (Fraction/NumPy) (a) 实现有理椭圆曲线 $y^2 = x^3 + ax + b$ 群律、Lutz–Nagell 挠点完全搜索与 Silverman 典范高度级数快速计算（精确至 $10^{-10}$），核验高度倍增 $\widehat{h}(nP) = n^2 \widehat{h}(P)$；(b) 对 $E: y^2 = x^3 - x$ 与 $y^2 = x^3 - 25x$ 执行完全 2-下降算出秩 $0$ 与秩 $1$。
- TODO（习题，对应 `_sol_14.tex`）：(1) 易：证明射影高度满足 $h(P) = h(\lambda P)$ 与 Northcott 定理；(2) 易：用 Lutz–Nagell 求 $y^2 = x^3 - 43x + 166$ 全部有理挠点；(3) 中：验证 $y^2 = x^3 + x$ 上 $h(2P) = 4h(P) + O(1)$ 显式误差常数；(4) 中：用 2-下降证明 $y^2 = x^3 - x$ 只有 4 个有理点（Fermat 无穷下降证明 $x^4 - y^4 = z^2$ 无解）；(5) 难：证明高度机器的函子性（若 $f^*L \cong M$，则 $h_L(f(P)) = h_M(P) + O(1)$）；(6) 编：验证 Mordell 曲线 $y^2 = x^3 + k$（$|k| \le 20$）典范高度矩阵（调节子）与线性无关生成元检测。
