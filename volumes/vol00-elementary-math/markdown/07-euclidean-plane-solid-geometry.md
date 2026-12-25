# 第 7 章 欧氏平面与立体几何精粹

> [!TIP] 公理综合法与坐标解析法的双轨对照
> 欧氏几何不必依靠冷门辅助线技巧取胜，真正跨卷通用的骨干只有三层：第一层是由平行公设引发的相似与三角不变量；第二层是圆周角、圆幂、Ceva/Menelaus 与 Ptolemy 等射影/共圆不变量；第三层是 Cavalieri 体积原理与球面三角形角盈。本章同时运用综合几何与向量坐标，为卷五《超级几何学》与卷四第 8 章（尺规作图不可解性）筑牢几何原型。

## 7.1 Euclid 公理、平行公设与全等/相似

### 7.1.1 五条公设与第五公设的独立性

Euclid 在平面几何起点立下五条**公设**（postulates）：(1) 过任意两点可连一条线段；(2) 线段可向两端无限延长；(3) 给定圆心与半径可画圆；(4) 所有直角彼此相等；(5) **平行公设**：若一条直线与另两条直线相交，使同侧两内角之和小于两直角，则这两条直线在同侧足够延长后必相交（等价于 Playfair 表述：过直线外一点*恰好存在一条*直线与已知直线平行）。

两千年来学界曾试图由前四条推出第五条，直至 19 世纪才确认第五公设独立于前四条——改变平行线的条数，便得到另外两种同样自洽的常曲率几何模型：

- **欧氏平面**（零曲率）：过线外一点恰有 $1$ 条平行线，三角形内角和 $= \pi$；
- **球面几何**（正曲率）：将“直线”理解为大圆，任意两大圆必交于对径两点（$0$ 条平行线），三角形内角和 $> \pi$。过对径两点的大圆不唯一，大圆的长度也有限，所以前两条公设在这里同样要放宽；
- **双曲几何**（负曲率，局部形如马鞍面）：在 Poincaré 圆盘等模型中，过线外一点有*无穷多条*平行线，三角形内角和 $< \pi$。

### 7.1.2 全等、相似与勾股定理双证

两个三角形**全等**（$\cong$）指边长与夹角完全一致（判据：SSS、SAS、ASA、AAS）；**相似**（$\sim$）指形状相同、边长按统一比例 $k$ 缩放（判据：AA、SAS、SSS）。相似三角形的面积之比等于相似比的平方 $k^2$。

> [!IMPORTANT] 命题 7.1（勾股定理）
> 直角三角形两直角边为 $a, b$，斜边为 $c$，则 $a^2 + b^2 = c^2$。

**证明.** **证法一（拼图面积法）**：构造边长为 $a + b$ 的大正方形，在其四边各取分点（按 $a, b$ 顺序轮换），连出四个全等的直角三角形。它们围住的中间四边形四边均为 $c$，每个内角为 $180^\circ - (\alpha + \beta) = 90^\circ$，故为边长 $c$ 的正方形。比较总面积：

$$
(a + b)^2 = 4 \cdot \frac{1}{2}ab + c^2 \;\Longrightarrow\; a^2 + 2ab + b^2 = 2ab + c^2 \;\Longrightarrow\; a^2 + b^2 = c^2.
$$

  **证法二（相似三角形投影法）**：从直角顶点 $C$ 向斜边 $AB$ 作垂线，垂足为 $D$，将斜边分成长度 $p$（邻 $a$）与 $q$（邻 $b$），满足 $p + q = c$。由于 $\triangle ACD \sim \triangle ABC$ 与 $\triangle CBD \sim \triangle ABC$（均有直角且共享锐角），得 $\frac{b}{c} = \frac{q}{b}$ 与 $\frac{a}{c} = \frac{p}{a}$，即 $b^2 = cq$、$a^2 = cp$。两式相加得 $a^2 + b^2 = c(p + q) = c^2$。 $\blacksquare$

### 7.1.3 三角形五心与 Euler 线

每个非退化三角形 $\triangle ABC$ 拥有五个经典交点：

- **重心 $G$**：三条中线的交点，位于每条中线距顶点 $2/3$ 处（用向量写：$G = \frac{A + B + C}{3}$）；
- **外心 $O$**：三边垂直平分线的交点，即外接圆圆心（$OA = OB = OC = R$）；
- **垂心 $H$**：三条高线的交点；
- **内心 $I$**：三条内角平分线的交点，即内切圆圆心（到三边距离均为 $r = \frac{2S}{a+b+c}$）；
- **旁心 $I_a, I_b, I_c$**：每个内角平分线与另两个外角平分线的交点，各切一条边及另两边的延长线。

> [!IMPORTANT] 定理 7.2（Euler 线）
> 任意非等边三角形的外心 $O$、重心 $G$ 与垂心 $H$ 三点共线（此线称为 **Euler 线**），且 $G$ 位于 $O$ 与 $H$ 之间满足
>
> $$
> \overrightarrow{OH} = 3\,\overrightarrow{OG} \qquad (\text{即 } HG = 2\,GO).
> $$

**证明.** 将坐标原点置于外心 $O$，记三顶点位置向量为 $\mathbf{a}, \mathbf{b}, \mathbf{c}$。因为 $O$ 是外心，三者长度相等：$|\mathbf{a}| = |\mathbf{b}| = |\mathbf{c}| = R$。重心位置向量为 $\mathbf{g} = \frac{\mathbf{a} + \mathbf{b} + \mathbf{c}}{3}$。

  直接定义向量 $\mathbf{h} \coloneqq \mathbf{a} + \mathbf{b} + \mathbf{c} = 3\mathbf{g}$，只需证明 $\mathbf{h}$ 正是垂心。检查 $\mathbf{h} - \mathbf{a}$ 与对边 $\mathbf{b} - \mathbf{c}$ 的点积：

$$
(\mathbf{h} - \mathbf{a}) \cdot (\mathbf{b} - \mathbf{c})
    = (\mathbf{b} + \mathbf{c}) \cdot (\mathbf{b} - \mathbf{c})
    = |\mathbf{b}|^2 - |\mathbf{c}|^2 = R^2 - R^2 = 0.
$$

  因此过 $H$ 与 $A$ 的直线垂直于 $BC$，即 $H$ 位于 $A$ 点的高线上。同理 $\mathbf{h}$ 也在 $B, C$ 两点的高线上。因为三条高线至多交于一点（在非退化三角形中 $BC, CA$ 不平行），故 $\mathbf{h}$ 唯一等于垂心位置向量，且 $\overrightarrow{OH} = \mathbf{h} = 3\mathbf{g} = 3\,\overrightarrow{OG}$。（由此还立得 $\overrightarrow{GH} = 2\,\overrightarrow{OG}$，即 $HG = 2\,GO$。） $\blacksquare$

## 7.2 圆周角、圆幂与共线/共点经典定理

### 7.2.1 圆周角定理、圆幂与根轴

> [!IMPORTANT] 定理 7.3（圆周角定理）
> 在圆 $O$ 中，同一段弧 $\widehat{AB}$ 所对的圆周角 $\angle APB$ 等于该弧所对圆心角 $\angle AOB$ 的一半（同弧所对圆周角均相等；特别地，直径所对圆周角恒为 $90^\circ$）。

**证明.** 分三种位置讨论：(1) **圆心 $O$ 落在边 $PB$ 上**：因 $OA = OP$，$\triangle OAP$ 为等腰三角形，$\angle OAP = \angle OPA$。外角 $\angle AOB = \angle OAP + \angle OPA = 2\angle APB$。(2) **圆心 $O$ 在 $\angle APB$ 内部**：作直径 $PQ$，由 (1) 得 $\angle APQ = \frac{1}{2}\angle AOQ$ 与 $\angle QPB = \frac{1}{2}\angle QOB$，相加即得 $\angle APB = \frac{1}{2}\angle AOB$。(3) **圆心 $O$ 在 $\angle APB$ 外部**：同样作直径 $PQ$，由 (1) 两式相减即得。当 $P$ 落在劣弧 $\widehat{AB}$ 上时，$\angle APB$ 所对的是优弧，相应的圆心角大于 $180^\circ$，论证同 (2)。 $\blacksquare$

> [!IMPORTANT] 定理 7.4（圆幂定理）
> 设点 $P$ 与圆 $(O, R)$ 位于同一平面。过 $P$ 任作一条割线（或弦所在直线）交圆于 $A, B$，则**有向乘积** $\overline{PA}\cdot\overline{PB}$ 仅取决于 $P$ 到圆心距离，不随割线方向改变，称为 $P$ 关于圆 $O$ 的**幂**（power）：
>
> $$
> \operatorname{Pow}_O(P) \coloneqq \overline{PA}\cdot\overline{PB} = PO^2 - R^2.
> $$
>
>   当 $P$ 在圆外且 $PT$ 为切线时，该值等于 $PT^2$；当 $P$ 在圆内时该值为负，绝对值等于 $PA \cdot PB$。

**证明.** 若 $P$ 在圆外，作两条割线 $PAB$ 与 $PCD$。由圆周角定理（圆内接四边形对角互补），$\angle PAC = \angle PDB$，且共享 $\angle P$，故 $\triangle PAC \sim \triangle PDB$，得 $\frac{PA}{PD} = \frac{PC}{PB}$，即 $PA \cdot PB = PC \cdot PD$。特别地将其中一条割线取为过圆心 $O$ 的直径直线，两交点距 $P$ 分别为 $PO - R$ 与 $PO + R$，乘积为 $(PO - R)(PO + R) = PO^2 - R^2$。切线情形由弦切角定理得 $\triangle PTA \sim \triangle PBT$，即 $PT^2 = PA \cdot PB$。若 $P$ 在圆内，同样由对顶角与同弧圆周角得 $\triangle PAC \sim \triangle PDB$，取过 $O$ 直径得 $PA\cdot PB = (R - PO)(R + PO) = R^2 - PO^2$，加上负号即 $\overline{PA}\cdot\overline{PB} = PO^2 - R^2$。 $\blacksquare$

对于两个不同心圆 $(O_1, R_1)$ 与 $(O_2, R_2)$，满足等幂 $\operatorname{Pow}_{O_1}(P) = \operatorname{Pow}_{O_2}(P)$ 的点集称为两圆的**根轴**（radical axis）。在坐标系下写 $|P - O_1|^2 - R_1^2 = |P - O_2|^2 - R_2^2$，二次项 $|P|^2$ 自动消去，化为线性方程

$$
2(O_2 - O_1) \cdot P = |O_2|^2 - |O_1|^2 + R_1^2 - R_2^2.
$$

因此根轴是一条**垂直于连心线 $O_1 O_2$ 的直线**（若两圆相交，根轴就是公共弦所在直线；若三圆圆心不共线，三条两两根轴必共点于**根心**）。

![矢量示意图](./figures/tikz-fb5afb542c.svg)

### 7.2.2 Ceva、Menelaus 与 Ptolemy 定理

> [!IMPORTANT] 定理 7.5（Ceva 与 Menelaus 定理）
> 设点 $D, E, F$ 分别位于 $\triangle ABC$ 的三边直线 $BC, CA, AB$ 上（不与顶点重合）。采用有向线段比：
>
> 1. **Ceva 定理（三线共点）**：三条直线 $AD, BE, CF$ 共点（或互相平行），当且仅当
>
> $$
> \frac{\overline{BD}}{\overline{DC}}\cdot\frac{\overline{CE}}{\overline{EA}}\cdot\frac{\overline{AF}}{\overline{FB}} = 1.
> $$
> 2. **Menelaus 定理（三点共线）**：三点 $D, E, F$ 共线，当且仅当
>
> $$
> \frac{\overline{BD}}{\overline{DC}}\cdot\frac{\overline{CE}}{\overline{EA}}\cdot\frac{\overline{AF}}{\overline{FB}} = -1.
> $$

**证明.** 这里证明内分点情形（有向符号只需按线段落于边内为正、延长线上为负统一处理）。

  **(1) Ceva**：若 $AD, BE, CF$ 共点于内部 $P$，用共底等高比例观察面积：

$$
\frac{BD}{DC} = \frac{S_{\triangle ABD}}{S_{\triangle ACD}} = \frac{S_{\triangle PBD}}{S_{\triangle PCD}} = \frac{S_{\triangle ABD} - S_{\triangle PBD}}{S_{\triangle ACD} - S_{\triangle PCD}} = \frac{S_{\triangle APB}}{S_{\triangle APC}}.
$$

  同理 $\frac{CE}{EA} = \frac{S_{\triangle BPC}}{S_{\triangle APB}}$ 与 $\frac{AF}{FB} = \frac{S_{\triangle APC}}{S_{\triangle BPC}}$。三式连乘，分子分母悉数抵消，结果为 $1$。逆命题用**同一法**：设 $AD, BE$ 交于 $P$，直线 $CP$ 交 $AB$ 于 $F'$，由必要性知 $\frac{AF'}{F'B} = \frac{AF}{FB}$，故 $F' = F$。

  **(2) Menelaus**：设直线 $\ell$ 穿过 $D, E, F$（不平行于各边）。从三顶点向 $\ell$ 作垂线，垂足距离分别为 $h_A, h_B, h_C$。由直角三角形相似得

$$
\left|\frac{BD}{DC}\right| = \frac{h_B}{h_C}, \qquad
    \left|\frac{CE}{EA}\right| = \frac{h_C}{h_A}, \qquad
    \left|\frac{AF}{FB}\right| = \frac{h_A}{h_B}.
$$

  三式相乘长度比为 $1$；又直线穿过三角形必然交于两内分点与一外分点（或三外分点），故负数因子个数为 $1$ 或 $3$，总符号为 $-1$。逆命题同样由同一法即得。 $\blacksquare$

> [!IMPORTANT] 定理 7.6（Ptolemy 定理）
> 对任意凸四边形 $ABCD$，恒有
>
> $$
> AB \cdot CD + BC \cdot DA \ge AC \cdot BD,
> $$
>
>   且等号成立当且仅当 $A, B, C, D$ 四点共圆（此时称为圆内接四边形的对边乘积之和等于对角线之积）。

**证明.** 这里给出圆内接情形（等号）的相似构造证法（不等号一般情形同理取点 $K$ 配合三角不等式）：在圆内接四边形 $ABCD$ 的对角线 $AC$ 上取一点 $K$，使得 $\angle ABK = \angle DBC$。因同弧 $\widehat{BC}$ 所对圆周角 $\angle BAC = \angle BDC$，故 $\triangle ABK \sim \triangle DBC$，得 $\frac{AK}{CD} = \frac{AB}{BD}$，即 $AB \cdot CD = AK \cdot BD$。

  同时，由 $\angle ABK = \angle DBC$ 两边同加 $\angle KBD$ 得 $\angle ABD = \angle KBC$；又同弧 $\widehat{AB}$ 所对 $\angle ADB = \angle KCB$，故 $\triangle ABD \sim \triangle KBC$，得 $\frac{DA}{KC} = \frac{BD}{BC}$，即 $BC \cdot DA = KC \cdot BD$。两式相加：

$$
AB \cdot CD + BC \cdot DA = (AK + KC)\cdot BD = AC \cdot BD.
$$

  对于一般凸四边形，取点 $K$ 使 $\triangle ABK \sim \triangle DBC$（不一定在 $AC$ 上），同样得到 $AB\cdot CD = AK\cdot BD$ 与 $BC\cdot DA = KC\cdot BD$；再由三角不等式 $AK + KC \ge AC$ 立得不等式，且等号成立当且仅当 $K$ 落在线段 $AC$ 上，亦即 $\angle ADB = \angle KCB = \angle ACB$（四点共圆）。 $\blacksquare$

## 7.3 立体几何、Cavalieri 原理与球面三角瞥见

### 7.3.1 空间直线、平面与二面角

三维空间中两条直线有三种位置关系：相交、平行、**异面**（既不相交也不平行，不在同一平面内）。任意两条异面直线存在**唯一**一条与两者都垂直相交的**公垂线**，其线段长度即为两异面直线的距离。两个相交半平面所夹的角称为**二面角**，用垂直于交棱的平面截出的两条射线夹角度量。

### 7.3.2 Cavalieri 原理与球体体积/表面积

**Cavalieri 原理**（祖暅原理）指出：夹在两个平行平面之间的两个立体，如果被平行于底面的*任意*平面所截得的截面面积始终相等，那么这两个立体的体积相等（这正是第 10、12 章用积分切片求体积的几何原型）。

由此立得两项核心体积公式：

1. **棱锥与圆锥体积 $V = \frac{1}{3} S h$**：截高距顶点 $t$（$0 \le t \le h$）处，截面与底面相似，面积为 $S(t/h)^2$，故所有同底等高的锥体体积相同。把边长 $a$ 的正方体从某个顶点向另外三个不相邻面剖开，恰好拆成 $3$ 个全等的四棱锥，它们各以正方体的一个面为底、一条棱为高，体积均为 $\frac{1}{3} a^3 = \frac{1}{3} S h$。
2. **球体体积 $V = \frac{4}{3}\pi R^3$ 与表面积 $S = 4\pi R^2$**：将半径为 $R$ 的半球平放于桌面，旁放一个底面半径为 $R$、高为 $R$ 的圆柱，并从圆柱中倒立挖去一个同底等高圆锥。在高度 $z \in [0, R]$ 处横截两者：

- 半球截面是半径 $\sqrt{R^2 - z^2}$ 的圆，面积为 $\pi(R^2 - z^2)$；
- 挖锥圆柱截面是外半径 $R$、内半径 $z$ 的圆环，面积为 $\pi R^2 - \pi z^2 = \pi(R^2 - z^2)$。

  两者截面面积处处相等，由 Cavalieri 原理得半球体积 $= \pi R^3 - \frac{1}{3}\pi R^3 = \frac{2}{3}\pi R^3$，故整球体积 $V(R) = \frac{4}{3}\pi R^3$。把半径从 $R$ 略增 $\Delta R$，新增薄球壳体积约 $S(R)\,\Delta R$，故表面积 $S(R) = V'(R) = 4\pi R^2$。

### 7.3.3 球面大圆与 Girard 球面三角形面积定理

在半径为 $R$ 的球面上，过球心的平面与球面截出的圆称为**大圆**（great circle）——球面两点间的最短路径就是大圆的劣弧。两条大圆相交于一对对径点，将球面分成两对对径的**球面月牙**（lune）；若两半大圆夹角（二面角）为 $\alpha$（弧度），月牙面积与角度成正比：占整球 $4\pi R^2$ 的 $\frac{\alpha}{2\pi}$，故 $S_{\text{lune}}(\alpha) = 2\alpha R^2$。

> [!IMPORTANT] 定理 7.7（Girard 球面三角形面积定理）
> 半径为 $R$ 的球面上，由三条大圆弧围成的球面三角形 $\triangle ABC$ 若三个内角（弧度）为 $\alpha, \beta, \gamma$，则其面积为
>
> $$
> S_{\triangle ABC} = R^2(\alpha + \beta + \gamma - \pi).
> $$
>
>   括号内的正量 $E \coloneqq \alpha + \beta + \gamma - \pi > 0$ 称为**球面角盈**（spherical excess），它正是卷五 Gauss–Bonnet 定理 $\iint K\,\mathrm{d} A = \alpha + \beta + \gamma - \pi$ 在常曲率 $K = 1/R^2$ 球面上的初等形式。

**证明.** 三条完整大圆将整球面划分出 $8$ 个球面三角形（与 $\triangle ABC$ 关于球心对称的是对径三角形 $\triangle A'B'C'$，两者面积相等）。考察三对对径月牙：夹角 $\alpha$ 的一对月牙覆盖 $\triangle ABC$、$\triangle A'B'C'$ 与另一对角区域；将三对月牙面积相加 $2(2\alpha R^2 + 2\beta R^2 + 2\gamma R^2) = 4(\alpha + \beta + \gamma)R^2$。观察覆盖次数：除 $\triangle ABC$ 与 $\triangle A'B'C'$ 各被覆盖了 $3$ 次外，球面上其余全部 $6$ 个三角形区域都恰好只被覆盖了 $1$ 次。因此

$$
4(\alpha + \beta + \gamma)R^2 = \underbrace{4\pi R^2}_{\text{整球面}} + 2\bigl(S_{\triangle ABC} + S_{\triangle A'B'C'}\bigr) = 4\pi R^2 + 4 S_{\triangle ABC}.
$$

  两边除以 $4$ 并移项，立得 $S_{\triangle ABC} = R^2(\alpha + \beta + \gamma - \pi)$。 $\blacksquare$

（检验特例：取北半球一象限的“三直角”球面三角形，$\alpha = \beta = \gamma = \frac{\pi}{2}$，面积公式给出 $R^2(\frac{3\pi}{2} - \pi) = \frac{\pi}{2}R^2$，恰为整球面积 $4\pi R^2$ 的 $1/8$。）

## 7.4 代码：Euler 线、圆幂与球面三角形角盈

### Python：验证 Euler 线共线、圆幂不变性与 Girard 角盈

下方脚本在具体三角形上求解外心 $O$、重心 $G$ 与垂心 $H$ 并验证 $\overrightarrow{OH} = 3\,\overrightarrow{OG}$；抽样多条割线验证圆幂不变；最后从单位球面三顶点向量算出球面三角形三内角并检验角盈。

```python
import math, numpy as np

def triangle_centers(A, B, C):
    G = (A + B + C) / 3.0
    # 外心满足到三顶点等距的线性方程组
    M = np.vstack([2 * (B - A), 2 * (C - A)])
    rhs = np.array([np.dot(B, B) - np.dot(A, A), np.dot(C, C) - np.dot(A, A)])
    O = np.linalg.solve(M, rhs)
    H = A + B + C - 2 * O  # 因为 H - O = (A-O)+(B-O)+(C-O)
    return O, G, H

A, B, C = np.array([0.0, 0.0]), np.array([6.0, 0.0]), np.array([2.0, 5.0])
O, G, H = triangle_centers(A, B, C)
print("O =", np.round(O, 4), "G =", np.round(G, 4), "H =", np.round(H, 4))
print("||OH - 3*OG|| =", f"{np.linalg.norm((H - O) - 3 * (G - O)):.2e}")
print("altitudes check:", f"{np.dot(H - A, C - B):.2e}, {np.dot(H - B, C - A):.2e}")

# 圆幂不变性: 圆心 (1, 2), R = 3, 外部点 P = (6, 2)
O_c, R, P = np.array([1.0, 2.0]), 3.0, np.array([6.0, 2.0])
pow_exact = np.dot(P - O_c, P - O_c) - R**2
powers = []
for ang in (0.0, 0.25, -0.4, 0.5):
    u = np.array([math.cos(ang), math.sin(ang)])
    d = P - O_c
    b = 2 * np.dot(d, u)
    c = np.dot(d, d) - R**2
    t1 = (-b - math.sqrt(b*b - 4*c)) / 2
    t2 = (-b + math.sqrt(b*b - 4*c)) / 2
    powers.append(t1 * t2)
print("exact power =", pow_exact, "secants =", [round(v, 6) for v in powers])

# 球面三角形三内角（过顶点两大圆的法向量夹角）
p1 = np.array([1.0, 0.0, 0.0])
p2 = np.array([0.0, 1.0, 0.0])
p3 = np.array([0.0, 0.0, 1.0])
def sph_angle(u, v, w):
    n1 = np.cross(u, v); n1 /= np.linalg.norm(n1)
    n2 = np.cross(u, w); n2 /= np.linalg.norm(n2)
    return math.acos(np.clip(np.dot(n1, n2), -1.0, 1.0))
ang_sum = sph_angle(p1, p2, p3) + sph_angle(p2, p3, p1) + sph_angle(p3, p1, p2)
print(f"octant excess = {ang_sum - math.pi:.6f} vs pi/2 = {math.pi/2:.6f}")
```

  **运行结果与观察**：三角形三心满足 $\|OH - 3\,OG\| \approx 0$ 且三条高线严格垂直对边；全部 $4$ 条不同方向割线给出的圆幂均严格等于 $PO^2 - R^2 = 25 - 9 = 16$；单位球第一卦限三角形的三内角之和为 $3\pi/2$，角盈恰好等于面积 $\pi/2 \approx 1.570796$。

> [!WARNING] 几何证明中最易忽视的两个前提
> (1) **画图决定拓扑位置**：证明圆周角或垂心位置时，锐角三角形的垂心在内部、直角在顶点、钝角在外部，若只画一张锐角图而漏掉钝角/外分点符号，论证就会缺分支（Ceva 与 Menelaus 引入有向线段正是为了消除画图偏差）；
>   (2) **空间共面误判**：“两条直线不相交就平行”只对同一平面成立，在三维空间中还有异面直线；“垂直于同一直线的两直线平行”在三维中同样不成立。

> [!NOTE] 从欧氏与球面几何走向卷四与卷五
> 本章从平行公设导出的三种常曲率空间（欧氏、球面、双曲）在卷五第 5、13 章演化为截面曲率与双曲几何；Ceva/Menelaus 的共线共点关系与圆幂/根轴在下一章和第 9 章汇入射影几何与圆反演；Girard 角盈定理则是卷五第 19 章 Chern–Gauss–Bonnet 定理的二维特例。

## 本章习题

1. **7.1** **[基础]**
    利用圆周角定理证明：凸四边形 $ABCD$ 四点共圆，当且仅当一对对角之和为 $180^\circ$（$\angle A + \angle C = 180^\circ$）。（提示：必要性直接数两条互补弧之和为 $360^\circ$；充分性用反证法，假设 $D$ 落在 $\triangle ABC$ 外接圆内部或外部，设直线 $BD$ 交圆于另一点 $D'$，用外角定理比较 $\angle ADC$ 与 $\angle AD'C$ 导出矛盾。）
2. **7.2** **[基础]**
    两圆 $(O_1, R_1)$ 与 $(O_2, R_2)$ 外离，圆心距 $d = O_1 O_2 > R_1 + R_2$。以 $O_1$ 为原点、$O_1 O_2$ 为 $x$ 轴建立坐标系，求出根轴的精确横坐标 $x$，并验证该直线到 $O_1, O_2$ 的距离差与半径平方差的关系，说明大圆一侧离根轴更远。
3. **7.3** **[进阶]**
    用 Ceva 定理证明：任意 $\triangle ABC$ 的三条中线交于一点，且三条内角平分线交于一点（提示：内角平分线定理 $\frac{BD}{DC} = \frac{AB}{AC}$ 可先用正弦面积比一行证出）。再给出 Menelaus 定理的一个数值例子验证三点共线。
4. **7.4** **[进阶]**
    （**Ptolemy 定理的经典妙用**）设正三角形 $\triangle ABC$ 内接于一圆，点 $P$ 位于不包含 $A$ 的劣弧 $\widehat{BC}$ 上。借助 Ptolemy 定理一行证明 $PA = PB + PC$。再在直径为 $1$ 的圆上构造斜边为直径的两个直角三角形，用 Ptolemy 定理重新推导出正弦和角公式 $\sin(\alpha + \beta) = \sin\alpha\cos\beta + \cos\alpha\sin\beta$。
5. **7.5** **[挑战]**
    （**球面多边形角盈与 Euler 示性数初现**）借助 Girard 定理证明：半径为 $R$ 的球面上，一个由 $n$ 条大圆弧围成的凸球面 $n$-边形若各内角为 $\alpha_1, \dots, \alpha_n$，则其面积为

$$
S = R^2\left(\sum_{i=1}^n \alpha_i - (n - 2)\pi\right).
$$

    再以此说明：为什么用大圆多边形密铺整球面（共 $V$ 个顶点、$E$ 条边、$F$ 个面），所有角盈之和为 $4\pi$ 恰好直接重新给出 $V - E + F = 2$。
6. **7.6** **[编程]**
    编写 Python（NumPy）脚本完成三项检验：(a) 随机生成 $10$ 个非退化三角形，验证外心 $O$、重心 $G$、垂心 $H$ 均满足 $\overrightarrow{OH} = 3\,\overrightarrow{OG}$；(b) 在单位圆上随机取 $4$ 个按逆时针排序的点组成圆内接四边形，验证 Ptolemy 等式误差近 $0$，再随机扰动一点到圆外确认不等号严格成立；(c) 在单位球上随机生成 $5$ 个球面三角形，用球面三内角之和验证角盈始终严格为正。
