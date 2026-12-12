# 第 2 章 稠密矩阵分解与非线性方程组求解

> [!TIP] 直觉
> 用两条几乎相同的样本列拟合观测量，列和方向很容易估计，列差方向却可能全由噪声决定。
> 若再把数据矩阵乘上自己的转置，微弱方向的相对尺度会被平方。
> 矩阵分解的选择应先看希望保留哪些方向。

## 奇异值与数值秩

> [!NOTE] 定义 2.1　奇异值与数值秩
> 实矩阵 $A\in\mathbb R^{m\times n}$ 的奇异值分解写成 $A=U\Sigma V^T$，其中 $U,V$ 正交，$\Sigma$ 的对角元非负且降序。
> 由 $A^TA$ 的正交特征向量构造 $v_i$，再对正奇异值取 $u_i=Av_i/\sigma_i$，最后补成正交基。
> 精确秩等于正奇异值个数。
> 给定误差预算 $\tau$，数值秩取 $\sigma_i>\tau$ 的个数，故对数据单位与阈值敏感。

> [!IMPORTANT] 定理 2.2　Eckart–Young 逼近
> 令 $0\le k<\min(m,n)$。
> 取 $A_k=\sum_{i=1}^k\sigma_i u_i v_i^T$。
> 在秩不超过 $k$ 的所有矩阵中，$A_k$ 的谱范数误差最小，最小值是 $\sigma_{k+1}$。

**证明**　任取候选 $B$。
把它限制到前 $k+1$ 个右奇异向量张成的空间，因秩至多为 $k$，必有单位向量 $x$ 在此空间中满足 $Bx=0$。
按右奇异向量展开，得

$$
\lVert(A-B)x\rVert_2=\lVert Ax\rVert_2\ge\sigma_{k+1} .
$$

另一方面 $A-A_k$ 的最大奇异值正是 $\sigma_{k+1}$，达到下界。 $\blacksquare$

## 从消元到平方根分解

部分选主元在每一步将当前列绝对值最大的未消元元素换到主对角上。
若主元非零，消元乘子模至多一，最后得到 $PA=LU$。
仍须留意消元生成元素的增长。
对称正定矩阵可直接取首个对角元 $a$ 的正平方根。
记首列余部为 $b$，右下块为 $C$，配方得到 Schur 补 $C-bb^T/a$。
将向量首分量取 $-b^Ty/a$，由原二次型为正知补仍正定。
递归即为 Cholesky 分解。

## 正交最小二乘

设 $A$ 列满秩且 $m\ge n$。
Householder 反射 $H=I-2vv^T/(v^Tv)$ 把非零列尾 $x$ 化为首轴向量，取 $v=x+s\lVert x\rVert e_1$ 且 $x_1\ge0$ 时取 $s=1$，否则取 $s=-1$，避免首分量相消。
Givens 旋转只消一对分量中的一个，便于逐行更新。
令 $Q^TA$ 上部为 $R$、下部为零，则最小二乘解只需解 $Rx=(Q^Tb)_{1:n}$。
正规方程的条件数为 $\kappa_2(A)^2$。
例如列为 $(1,0)^T$ 和 $(1,10^{-9})^T$ 时，双精度 Gram 矩阵可能已完全丢失第二个方向。

## 特征值迭代与非正规性

每步对 $A-\mu I=QR$ 作分解，再取 $RQ+\mu I=Q^TAQ$。
先将矩阵正交约化为上 Hessenberg 形，再用局部旋转追赶移位产生的凸起，可保持结构。
接近零的次对角元允许分块，实 Schur 形用二阶块表示共轭特征值。
非正规矩阵的谱未必稳定，例如二阶零特征值 Jordan 块左下角添入 $\epsilon>0$ 后，本征值变为 $\pm\sqrt\epsilon$。

## 非线性残差与阻尼

对 $F(x)=0$ 线性化，解 $Jp=-F$。
在单根附近，若 Jacobian 局部 Lipschitz 且逆一致有界，积分余项给

$$
\lVert e_{k+1}\rVert\le C\lVert e_k\rVert^2 .
$$

远处可对 $\lVert F\rVert^2/2$ 作回溯，因精确 Newton 方向的方向导数为 $-\lVert F\rVert^2$。
同伦法则从易解的 $H(x,0)=0$ 出发，解 $H_x x'=-H_t$ 预测下一点，再作 Newton 校正。
遇折点可改用弧长参数。

## 从拟合到信赖域

对多于未知数个数的残差，Gauss–Newton 极小化 $\lVert F+Jp\rVert^2$。
目标 $\lVert F\rVert^2/2$ 的精确 Hessian 为 $J^TJ+\sum_i F_i\nabla^2F_i$，残差小时忽略后一项较合理。
Levenberg–Marquardt 在模型中加 $\lambda\lVert p\rVert^2$，等价于增广矩阵下接 $\sqrt\lambda I$ 的最小二乘。
沿奇异方向的逆增益由 $1/\sigma$ 改为 $\sigma/(\sigma^2+\lambda)$，小奇异值不再任意放大误差。

## 两次观测怎样决定一条直线

取自变量 $1,1+\epsilon$，因变量 $2,2+\epsilon$，拟合直线 $y=a+bx$。
精确斜率为一，截距也为一。
若第二个因变量单独增加 $\eta$，则斜率增加 $\eta/\epsilon$，截距减少同样的量。
取 $\epsilon=10^{-4}$ 和 $\eta=10^{-6}$，观测只变百万分之一，斜率却变动百分之一。
改用中心化变量 $s=x-(1+\epsilon/2)$，模型成为 $y=\alpha+bs$。
设计矩阵两列正交，第一列长度 $\sqrt2$，第二列长度 $\epsilon/\sqrt2$。
再将 $s$ 除以 $\epsilon/2$ 可得到等长正交列，此时线性系统的二范数条件数降到一。
不过在恢复原斜率时仍须除以 $\epsilon/2$。
这样的换基改善了求解过程，却没有凭空增加分辨细小斜率变化的观测信息。

## 信赖域半径如何选出阻尼

考虑局部模型 $m(p)=\tfrac12\lVert F+Jp\rVert^2$，限制 $\lVert p\rVert\le\Delta$。
若 $\lambda\ge0$ 满足 $(J^TJ+\lambda I)p=-J^TF$ 和 $\lambda(\lVert p\rVert-\Delta)=0$，则 $p$ 极小化加罚模型 $m(v)+\lambda\lVert v\rVert^2/2$。
对任意可行 $v$，由加罚最优性可得

$$
m(v)-m(p)\ge\lambda(\lVert p\rVert^2-\lVert v\rVert^2)/2\ge0 ,
$$

因此它也是原约束问题的解。
以标量 $F=6,J=2,\Delta=1$ 为例，不加约束时校正为负三。
取 $\lambda=8$ 得 $p=-1$，恰好用尽半径。
实际迭代可将真实目标下降量与模型预测下降量相除，若预测过于乐观则缩小半径，若预测准确且步长贴近边界则适当扩大半径。

## 计算与诊断

> [!WARNING] 残差与参数误差
> 若 $A$ 有很小的正奇异值，沿相应右奇异向量移动一个单位只改变很小的残差。
> 实际报告至少要说明残差、数据尺度和估计秩。
> 秩亏时，最小范数解还取决于使用的参数单位。

> [!NOTE] 前后联系
> 卷三第 1 章讨论的正交分解在这里有直接的稳定性含义。
> 正交变换保持二范数，求解过程中的误差不会仅因换基而放大。
> 第 4 章将先随机选择一个较小的像空间，再在其中使用同一截断定理。

### 检验正规方程退化并拟合指数衰减

```python
import numpy as np
from scipy.optimize import least_squares
A = np.array([[1.,1.],[0.,1e-9]])
b = A @ np.array([1.,2.])
Q,R = np.linalg.qr(A)
x = np.linalg.solve(R,Q.T @ b)
assert np.allclose(x,[1.,2.])
assert (A.T @ A)[1,1] == 1.
t = np.linspace(0.,2.,21)
y = 3*np.exp(-0.7*t)
def residual(z):
    return z[0]*np.exp(-z[1]*t)-y
fit = least_squares(residual,[2.,1.],
                    method="lm")
assert fit.success
assert np.allclose(fit.x,[3.,0.7])
```

## 用三次测距确定平面位置

三台固定传感器分别位于 $a_0=(0,0)$、$a_1=(4,0)$、$a_2=(0,3)$。
它们测得一个标记点到各自的距离为 $\sqrt5,\sqrt{13},\sqrt2$。
假设位置为 $p=(x,y)$，将三个圆方程两两相减，二次项便消失。
用后两式各减去第一式，得到

$$
2(a_i-a_0)^Tp=\lVert a_i\rVert^2-d_i^2+d_0^2.
$$

这里原点处传感器的位置使右端省掉了 $\lVert a_0\rVert^2$。
代入数值得 $8x=8$、$6y=12$，故交点为 $(1,2)$。
两个线性方程只是三个圆相交的必要条件，仍须将解代回每个原方程。

现在让第二台传感器的读数增大 $0.1$，其余不变。
平方差方程仍有唯一解，横坐标变成 $1-(0.2\sqrt{13}+0.01)/8$，纵坐标仍为二。
但是新的点已不在第一个圆上，说明精确交点不再存在。
若各台的距离读数具有相同方差且误差互相独立，可按距离本身的残差拟合，取

$$
r_i(p)=\lVert p-a_i\rVert-d_i.
$$

$$
J_{i,:}=(p-a_i)^T/\lVert p-a_i\rVert.
$$

远离传感器时每行都是指向待估点的单位向量。
以刚才的平方差解为初值，解局部线性最小二乘，再以阻尼控制更新幅度。
终点检查的量是 $J^Tr$，因为它等于残差平方和一半的梯度。
本例校正后的坐标约为 $(0.944945,2.014508)$，残差平方和约为 $0.004635$。
三项残差不必各自消失。
程序还要求结果的平方和低于初值，以排除仅仅返回初值的实现。

为什么不一直用平方差解？
将 $d_i$ 平方会把小噪声 $\epsilon_i$ 变成首阶约为 $2d_i\epsilon_i$ 的噪声，较远传感器因而受到更大影响。
两次差分又共用同一个参考读数，使两条新方程的噪声相关。
除非重新计算权重，这个线性目标与原来的距离模型并不相同。

最后把第三台传感器移到 $(8,0)$。
三个中心共线，$(1,2)$ 与 $(1,-2)$ 对三台的读数完全相同。
即使在其中一个解处 Jacobian 仍列满秩，局部步能精确求出，也无法靠这三条观测判定标记点在哪个半平面。
这一歧义必须由新的观测或位置先验消除。

### 比较平方差初值与原距离残差的最小点

```python
import numpy as np
from scipy.optimize import least_squares
A = np.array([[0.,0.],[4.,0.],[0.,3.]])
def dist(x):
    return np.linalg.norm(x-A,axis=1)
d = np.sqrt([5.,13.,2.])
def initial():
    m = (A*A).sum(axis=1)-d*d+d[0]**2
    return np.linalg.solve(2*A[1:],m[1:])
assert np.allclose(initial(),[1,2])
d[1] += .1
x = initial()
def resid(x):
    return dist(x)-d
def jac(x):
    return (x-A)/dist(x)[:,None]
fit = least_squares(resid,x,jac=jac,
                    method="lm",gtol=1e-12,
                    ftol=1e-14,xtol=1e-14)
print(fit.x,fit.cost,fit.optimality)
assert 0 < 2*fit.cost < resid(x)@resid(x)
assert fit.optimality < 1e-7
A[2] = [8,0]
assert np.allclose(dist([1,2]),dist([1,-2]))
```

## 本章习题

1. **2.1** **[基础]** 对角阵 $\mathrm{diag}(5,3,1)$ 的最佳秩一逼近在两种范数下误差各是多少？
2. **2.2** **[基础]** 证明非零 $v$ 对应的反射阵正交。
3. **2.3** **[进阶]** 说明部分选主元为何能处理首项为零的可逆方阵。
4. **2.4** **[进阶]** 对 $f(x)=x^2-a$，$a>0$，推导 Newton 迭代的精确误差式。
5. **2.5** **[挑战]** 证明阻尼逆增益不超过 $1/(2\sqrt\lambda)$，并说明代价。
6. **2.6** **[编程]** 结合“检验正规方程退化并拟合指数衰减”程序，把实验中的 $10^{-9}$ 依次改成 $10^{-5},10^{-7},10^{-10}$，解释何时正规方程失效。
