# 第 18 章 统计推断、高维估计与信息几何

> [!TIP] 直觉
> 要测一个硬币的正面概率，既可以直接估计概率 $p$，也可估计对数胜算 $\theta=\log(p/(1-p))$。
> 在接近零的位置，概率变动很小却可能对应对数胜算的大幅变化。
> 用参数的欧氏步长判断两个分布相距多远，答案会依赖写法。

## 得分与期望曲率

> [!NOTE] 定义 18.1　得分与期望曲率
> 对具有公共支撑的可微密度族 $p_\theta$，得分为
>
>
> $$
> s_\theta(X)=\nabla_\theta\log p_\theta(X) ,
> $$
>
>
> Fisher 信息为
>
>
> $$
> I(\theta)=\mathbb E_\theta[s_\theta s_\theta^T] .
> $$
>
>
>
> 当对参数求导可移入积分，归一化给 $\mathbb E_\theta s_\theta=0$。
> 再求一次导，在相应二阶可交换条件下得
>
>
> $$
> I(\theta)=-\mathbb E_\theta\nabla_\theta^2\log p_\theta(X) .
> $$

> [!IMPORTANT] 定理 18.2　Cramér–Rao 下界
> 取 $n$ 个独立同分布样本，单样本信息阵正定，标量统计量 $T$ 有限方差且 $\mathbb E_\theta T=g(\theta)$。
> 假设可对该期望在积分号下求导，则 $\mathrm{Var}_\theta(T)\ge\nabla g^TI(\theta)^{-1}\nabla g/n$。

**证明**　样本总得分 $S$ 为单样本得分之和，均值为零，协方差为 $nI$。
对无偏条件求导得到 $\mathbb E_\theta[(T-g)S]=\nabla g$。
对任一向量 $a$ 展开 $\mathbb E_\theta[(T-g-a^TS)^2]$，得 $\mathrm{Var}_\theta(T)-2a^T\nabla g+na^TIa$。
取 $a=I^{-1}\nabla g/n$，由平方非负得到结论。
取等要求 $T-g$ 几乎处处是总得分的这个线性组合。 $\blacksquare$

## 指数族的两套坐标

写

$$
p_\theta(x)=h(x)\exp(\theta^TT(x)-A(\theta)) .
$$

联合密度对数据的参数依赖只经过 $\sum_iT(X_i)$，它是充分统计量。
对归一化函数求导，得均值坐标 $\eta=\nabla A$ 和信息阵 $I=\nabla^2A$。
内点极大似然解满足样本充分统计量均值等于 $\eta$。
Bernoulli 族中 $A=\log(1+e^\theta)$，故 $\eta=p,I_{\theta\theta}=p(1-p)$。
按概率坐标则 $I_{pp}=1/(p(1-p))$，两者乘各自坐标微分的平方后相同。

## 自然梯度与联络

在 Fisher–Rao 度规下，为损失 $L$ 的线性项加惩罚 $d^TId/(2\tau)$，最优步为 $-\tau I^{-1}\nabla L$。
在指数族的自然坐标中，以 $A$ 作镜像函数给出 $\eta^+=\eta-\tau\nabla_\theta L$，当新点仍可行时，一阶展开与自然梯度相同。
信息几何的 $\alpha$ 联络以三阶得分矩修正 Levi-Civita 联络。
取常用约定，正一和负一分别对应指数与混合联络，零对应度规的 Levi-Civita 联络。

## 大样本线性化

对经验损失求极小的 M 估计，记单样本梯度为 $\psi$，真值处期望为零。
若估计一致、真值为内点、局部经验 Hessian 一致收敛到非奇异矩阵 $H$，得分协方差 $V$ 有限，则沿真值到估计值的线段积分梯度差，得到

$$
\sqrt n(\hat\theta-\theta_0)=-H^{-1}\sum_i\psi_i/\sqrt n+o_P(1) .
$$

中心极限定理给渐近协方差 $H^{-1}VH^{-T}$。
正确设定的正则似然中 $V=H=I$，才简化为逆信息阵。

## 稀疏回归的限制曲率

设 $y=X\beta+\xi$，用平方损失除以 $2n$ 再加 $\lambda\lVert b\rVert_1$。
取 $S$ 为真支撑，大小 $s$，误差 $\Delta=\hat\beta-\beta$。
在 $\lVert X^T\xi/n\rVert_\infty\le\lambda/2$ 时，比较真值并展开平方可得

$$
\lVert X\Delta\rVert^2/n+\lambda\lVert\Delta_{S^c}\rVert_1\le3\lambda\lVert\Delta_S\rVert_1 .
$$

因此只需在这个锥内保证

$$
\lVert Xv\rVert/\sqrt n\ge\kappa\lVert v\rVert ,
$$

就有

$$
\lVert\Delta\rVert\le3\lambda\sqrt s/\kappa^2 .
$$

低秩补全对应地用核范数约束奇异值，还须排除奇异向量过于集中在未观测位置的情形。

## 为什么收缩能降低总风险

取 $X\sim N(\theta,I_d)$。
对光滑且衰减适当的向量场 $g$，逐坐标对高斯密度分部积分，得到

$$
\mathbb E[(X-\theta)^Tg(X)]=\mathbb E\,\mathrm{div}\,g(X) .
$$

因此估计 $X+g(X)$ 与原估计 $X$ 的平方风险之差为 $\mathbb E[\lVert g(X)\rVert^2+2\,\mathrm{div}\,g(X)]$。
令 $g(x)=-ax/\lVert x\rVert^2$，在非零处散度为 $-a(d-2)/\lVert x\rVert^2$。
当 $d\ge3$，原点附近逆平方可积，挖去半径 $\epsilon$ 的球所得边界项为 $O(\epsilon^{d-2})$，可令其趋零。
风险差化为 $(a^2-2a(d-2))\mathbb E\lVert X\rVert^{-2}$，在 $a=d-2$ 时严格为负。
这一改进针对所有坐标的损失总和，并不要求每个坐标的均方误差都变小。

## 由相关性计算一个稀疏恢复界

将设计阵各列归一化为长度 $\sqrt n$，不同列内积的绝对值除以 $n$ 至多为 $\mu$。
展开 Gram 二次型可得

$$
\lVert Xv\rVert^2/n\ge(1+\mu)\lVert v\rVert^2-\mu\lVert v\rVert_1^2 .
$$

在上文的误差锥内，

$$
\lVert v\rVert_1\le4\lVert v_S\rVert_1\le4\sqrt s\lVert v\rVert ,
$$

故可取 $\kappa^2=1-(16s-1)\mu$，前提是右侧为正。
若 $s=2,\mu=0.01$，则 $\kappa^2=0.69$。
在噪声事件成立且 $\lambda=0.02$ 时，估计误差至多为 $0.06\sqrt2/0.69$，约 $0.123$。
若 $\mu$ 变成 $0.04$，这条粗界失效，但不能据此判定实际设计缺少限制曲率，因为从逐列最坏相关性到整个二次型已放松了两次。

## 计算与诊断

> [!WARNING] 边界与偏差
> 十次全为正面时，概率的极大似然估计为一，对数胜算却没有有限极大值。
> 另一个边界来自无偏性，三维及以上单位协方差的高斯均值估计中，James–Stein 收缩允许偏差，可在总平方风险上严格优于直接观测。

> [!NOTE] 前后联系
> 卷四第 4 章从度规构造联络。
> 本卷第 12 章的镜像更新可由指数族对偶坐标解释，第 6 章的稀疏恢复则解释了为何高维估计只需限制一部分方向的曲率。

### 高斯均值族的欧氏梯度与自然梯度

```python
import jax.numpy as jnp
from jax import grad
v = jnp.array([1.,100.])
target = jnp.array([2.,2.])
def loss(m):
    return jnp.sum((m-target)**2/v)/2
g = grad(loss)
x = y = jnp.zeros(2)
for _ in range(12):
    x = x-.5*g(x)
    y = y-.5*v*g(y)
assert float(x[1]) < .2
assert float(jnp.max(abs(y-target))) < .001
```

## 观测时长不同的计数怎样合并

同一台计数器先后开启一小时、两小时和七小时，三个互不重叠的时段里依次记录到零次、四次和六次事件。
若要估计每小时的平均发生率，可以分别计算三段速率后取平均，也可以将总次数除以总时长。
两者在这组数据上相差不大，哪一个更能利用较长的观测？

假设事件按恒定速率 $\lambda>0$ 的 Poisson 过程发生，开启时长 $t_i$ 事先固定，计数 $Y_i$ 相互独立，均值和方差均为 $t_i\lambda$。
记总数为 $S$，总时长为 $T$。
把联合概率取对数，略去不含参数的项，得到

$$
\ell(\lambda)=S\log\lambda-T\lambda.
$$

本例 $S=T=10$。
导数为 $S/\lambda-T$，二阶导数为 $-S/\lambda^2$，所以唯一极大点为一。
联合概率中与参数有关的部分只通过总数依赖数据，说明在时长固定的前提下，总数已是充分统计量。

用各段速率无权平均则得到 $(0+2+6/7)/3=20/21$。
两种方法都无偏。
差别来自每段速率方差为 $\lambda/t_i$，最长一段的速率方差只有最短一段的七分之一。
记加权平均为 $\sum_i w_iY_i/t_i$，要求 $\sum_i w_i=1$。
由 Cauchy 不等式，

$$
1\le\left(\sum_i\frac{w_i^2}{t_i}\right)T.
$$

因此方差至少为 $\lambda/T$，取等要求 $w_i$ 与 $t_i$ 成比例。
这正好就是汇总计数法。
再由负二阶导数的期望得到整批信息量 $T/\lambda$，无偏信息下界也等于 $\lambda/T$。
这个结论还排除了其他满足正则条件的非线性无偏估计量严格改善方差的可能。

取真实速率为一，汇总法的理论方差为 $0.1$，无权平均的方差则为 $23/126$，约为 $0.1825$。
程序按给定三种时长生成十万批独立计数，分别检验样本均值和跨批方差。
实验采用已知真值造数，可以检查推导是否正确，并不能以此证明现实数据一定满足恒定速率假设。

若三段都没有观测到事件，似然随正参数严格递减，在开参数空间中没有最大值。
允许零速率时最大点移到边界，不能直接把零代入内部信息公式。
若不同时段的速率确实不同，无权平均对应等时段权重，汇总法对应按时长加权的平均，此时应先说清要估计的对象。

### 从批量模拟核对两种无偏估计的方差

```python
import numpy as np
t = np.array([1.,2.,7.])
y = np.array([0.,4.,6.])
assert np.isclose(np.mean(y/t),20/21)
assert y.sum()/t.sum()==1.
rng = np.random.default_rng(310)
N = 100000
Y = rng.poisson(t,size=(N,3))
a = np.mean(Y/t,axis=1)
b = Y.sum(axis=1)/t.sum()
print(a.mean(),a.var(),b.mean(),b.var())
assert abs(a.mean()-1)<.005
assert abs(b.mean()-1)<.005
assert abs(a.var()-23/126)<.004
assert abs(b.var()-.1)<.004
```

## 本章习题

1. **18.1** **[基础]** 计算一枚 Bernoulli 硬币在概率坐标中的得分。
2. **18.2** **[基础]** 证明样本比例达到无偏估计下界。
3. **18.3** **[进阶]** 为什么自然梯度方向在光滑可逆重参数化下相容？
4. **18.4** **[进阶]** 详细推导稀疏回归中的锥条件。
5. **18.5** **[挑战]** 设 $X$ 在 $[0,\theta]$ 上均匀，解释为何不能套用上述信息下界。
6. **18.6** **[编程]** 结合“高斯均值族的欧氏梯度与自然梯度”程序，将程序推广到非对角协方差 $\Sigma$，核对自然梯度的一步结果。
