# 图像处理与可视化 Homework

## Problem 1

编程实现: 

- ① 仿射变换
- ② 局部仿射变换
- ③ 基于 FFD 的空间变换

### 1.1 仿射变换

**仿射变换** (affine transformation) 保留二维空间中的点、直线和平面.  
它包含缩放变换 (scaling)、平移变换 (translation)、旋转变换 (rotation) 和剪切变换 (shearing)  
我们可用**齐次坐标** (homogeneous coordinates) 来表示仿射变换:
$$
\text{2D: }\begin{bmatrix}
x_{\text{new}}\\
y_{\text{new}}\\
1
\end{bmatrix} = A \begin{bmatrix}
x\\
y\\
1
\end{bmatrix} 
=
\begin{bmatrix}
a_{11} & a_{12} & a_{13}\\
a_{21} & a_{22} & a_{23}\\
0 & 0 & 1
\end{bmatrix}
\begin{bmatrix}
x\\
y\\
1
\end{bmatrix}
$$
<img src="DIP 2.3.png" style="zoom:50%;" />

**Python 代码:**

> 完整实现见 `affine/affine.py`（各变换的矩阵）、`affine/affine_backward.py`（矩阵复合与反向映射）与 `affine/interpolate.py`（内插）. 本文不再摘录代码，以免文档与代码各自漂移.



### 1.2 局部仿射

给定 $n$ 个局部区域 $\text{R}_i$，分别对应仿射变换 $T_i$   
记 $(x,y)$ 到区域 $\text{R}_i$ 的距离为 $d_i(x,y)$  
定义 $(x,y)\notin \bigcup_{i=1}^n \text{R}_i$ 关于区域 $\text{R}_i$ 的权重为:   
(良好的权重定义要求同一点对应的权重之和为 $1$) 
$$
w_i(x,y) := \frac{\frac{1}{(d_i(x,y))^p}}{\sum_{k=1}^n \frac{1}{(d_k(x,y))^p}}
$$
其中 $p$ 的一个比较好的选择是 $p=1.5$  
则局部仿射变换 $T$ 由以下公式给出:
$$
T(x,y)
:=
\begin{cases}
T_i(x,y) & \text{if }(x,y)\in \text{R}_i\text{ for a certain }i=1,\dots,n\\
\sum_{i=1}^n w_i(x,y) T_i(x,y) & \text{otherwise}
\end{cases}\\
$$
基本思想: 区域控制 $+$ 全局影响.    
优化方法: 

- 将区域控制调整为点控制 (即将区域 $\text{R}_i$ 调整为单个控制点 $\phi_i=(x_i,y_i)$)
- 将全局影响调整为局部影响 (即将全局性权重调整为局部性权重，使得控制点只对局部区域有影响，减少计算开销)

**Python 代码:**

> 完整实现见 `local_affine/local_affine_backward.py`. 本文不再摘录代码，以免文档与代码各自漂移.



### 1.3 FFD

使用径向基函数会导致每个控制点对变换都有全局影响，这可能会导致局部形变的建模变得困难.  
此外，当控制点的数量较多时，径向基函数样条的计算代价也会变得非常昂贵.  
一个替代方案是使用**自由形状变换** (Free-Form Deformation, FFD)  
(点控制 $+$ 局部影响 $+$ 规则化控制点)  
其基本思想是通过操作一个控制点网格来变形物体.  
由此产生的形变控制了 $\text{3D}$ 物体的形状，并产生平滑连续的变换.  
与允许控制点任意配置的径向基函数样条不同，  
基于样条的 $\text{FFD}$ 需要一个规则的控制点网格，且控制点之间均匀间隔.  

考虑一个基于 B-样条的 $\text{FFD}$ 模型.  
我们将二维图像表示为一个网格图，每个网格交叉点代表一个控制点.  
设 $x$ 轴方向上网格间距为 $h_x$，分为 $n_1$ 段，而 $y$ 轴方向上网格间距为 $h_y$，分为 $n_2$ 段.  
(医学图像配准通常选择 $h_x = h_y = 4$; 符号沿用 `materials/notation_guide.md` 的格宽 $\mathbf h$ 与单元数 $n_r$，不用 $\delta_x$/$n_x$)  
记控制点位移网格为 $\Phi=\{\mathbf c_{\mathbf i}\}$，锚点 $\phi_{\mathbf i}=\mathbf o+\mathbf i\odot\mathbf h$，其中 $0\leq i_x\leq n_1$、$0\leq i_y\leq n_2$  
(边界像素还要用到外圈锚点，故控制点指数集是 $I_\Phi=\{-1,\dots,n_r+1\}$，见 `notation_guide.md` §1.4)  
为配准图像中的控制点，我们设其在周围四个控制点的网格范围内移动.  
根据 B-样条理论，点 $\mathbf x=(x,y)$ 处的位移量 $\mathbf u_{\mathrm{FFD}}(\mathbf x)$ 可表示为:
$$
\mathbf u_{\mathrm{FFD}}(\mathbf x)
=
\sum_{l=0}^{3}\sum_{k=0}^{3} B_l(u_x)\,B_k(u_y)\,\mathbf c_{\,i_x+l,\;i_y+k}
\qquad\text{其中}\qquad
\begin{cases}
i_x = \left\lfloor \dfrac{x}{h_x}\right\rfloor-1,\quad u_x = \dfrac{x}{h_x}-\left\lfloor \dfrac{x}{h_x}\right\rfloor\\[1ex]
i_y = \left\lfloor \dfrac{y}{h_y}\right\rfloor-1,\quad u_y = \dfrac{y}{h_y}-\left\lfloor \dfrac{y}{h_y}\right\rfloor
\end{cases}
$$
注意求和对象是控制点**位移** $\mathbf c_{\mathbf i}$，不是控制点位置 $\phi_{\mathbf i}$: `1999` 式 (3) 写成位置，再与式 (2) 的绝对仿射映射相加，量纲上不自洽 (见 `notation_guide.md` §4.1).

**三次 B-样条函数**的定义为: (其中 $u\in [0,1)$)   
(事实上它们是三次 B-样条函数的 $4$ 段, 这样拆分可以方便代码实现)
$$
\begin{align}
B_0(u) &:= \frac{1}{6}(1-u)^3\\
B_1(u) &:= \frac{1}{6}(3u^3-6u^2 + 4)\\
B_2(u) &:= \frac{1}{6}(-3u^3 + 3u^2 + 3u + 1)\\
B_3(u) &:= \frac{1}{6}u^3
\end{align}
$$
**Python 代码:**

> 完整实现见 `FFD/ffd_backward.py`: 控制点是稠密的 `lattice`（与 $I_\Phi$ 一一对应），坐标通道顺序是 $(x,y)$，约定见 `materials/notation_guide.md` §1.5.



## Problem 2

将 Problem 1 中的空间变换应用于基于反向的图像变换过程.

### 2.1 图像内插

**内插** (interpolation) 是用已知数据来估计未知位置的值的过程，  
它通常在图像放大、缩小、旋转和几何校正等任务中使用.  

赋值的方法有以下几种:

- **① 最邻近内插 (nearest neighbor interpolation):**  
  将原图像中最近邻的灰度作为新图像中待求位置的灰度.   
  这种方法简单，但会产生一些人为失真，例如严重的直边失真.

- **② 双线性内插 (bilinear interpolation):**   
  使用尺寸为 $M\times N$ 的原图像 $f$ 中的 $4$ 个最近邻的灰度来计算新图像 $g$ 中待求位置 $(x,y)$ 的灰度.    
  取 $x,y$ 的小数部分为 ${\mathrm d}x,{\mathrm d}y$，记四个邻近点的灰度值为 $I_{11},I_{12},I_{22},I_{21}$ (左上, 右上, 右下, 左下)
  $$
  {\mathrm d}x = x - \lfloor x\rfloor\\
  {\mathrm d}y = y - \lfloor y\rfloor\\
  I_{11} = f(\lfloor x\rfloor,\lfloor y\rfloor)\\
  I_{12} = f(\lfloor x\rfloor,\min\{\lfloor y\rfloor +1, N-1\})\\
  I_{21} = f(\min\{\lfloor x\rfloor +1, M-1\},\lfloor y\rfloor)\\
  I_{22} = f(\min\{\lfloor x\rfloor +1, M-1\},\min\{\lfloor y\rfloor +1, N-1\})\\
  \hline
  g(x,y) = I_{11} (1-{\mathrm d}x)(1-{\mathrm d}y) + I_{12} (1-{\mathrm d}x){\mathrm d}y + I_{21}{\mathrm d}x (1-{\mathrm d}y) + I_{22}{\mathrm d}x {\mathrm d}y
  $$

- **③ 双三次内插 (bicubic interpolation):**     
  使用原图像 $f$ 中的 $16$ 个最近邻的灰度来计算新图像中待求位置 $(x,y)$ 的灰度.  
  $$
  g(x,y) = \sum_{i,j=0}^{3} a_{ij} f(x_i,y_j)
  $$
  其中 $16$ 个系数 $a_{ij}\ (i,j=0,1,2,3)$ 由点 $(x,y)$ 的 $16$ 个最近邻点 $(x_i,x_j)\ (i,j=0,1,2,3)$ 的梯度和 Hessian 矩阵求出.  
  BiCubic 基函数为:
  $$
  W(t):= \begin{cases}
  \frac32|t|^3 - \frac52|t|^2 + 1 & \text{if }0\leq |t|\leq 1\\
  - \frac12|t|^3 + \frac52 |t|^2 - 4|t| + 2 & \text{if }1< |t|<2\\
  0 & \text{otherwise}
  \end{cases}\\
  a_{ij} = W(x-x_i) W(y-y_j)\ (i,j=0,1,2,3)
  $$



### 2.2 仿射变换

> 完整实现见 `affine/affine_backward.py`.

**函数调用:**

> 调用方式见 `affine/affine_backward.py` 的 `__main__`.

**运行结果:**

- ① 绕图像中心顺时针旋转 $21\degree$ （空间帧取 $y$ 向上，故 $\theta=-21$ 在图上呈顺时针；见 `materials/notation_guide.md` 1.5）

<img src="affine_rotate.png" style="zoom:50%;" />

- ② 以图像中心为原点，纵向缩小为原来的 $0.7$ 倍，横向放大为原来的 $1.3$ 倍

<img src="affine_scale.png" style="zoom:50%;" />



### 2.3 局部仿射

**函数调用:**

> 调用方式见 `local_affine/local_affine_backward.py` 的 `__main__`.

**运行结果:**  

- 图像边框像素和黑色区域作为控制区域
- 图像边框像素不变 (或者说作用恒等变换)，黑色区域绕图像中心逆时针旋转 $30\degree$ （$\theta=30$，正值即图上逆时针）

<img src="local_affine_rotate.png" style="zoom:50%;" />



### 2.4 FFD

**函数调用:**

> 调用方式见 `FFD/ffd_backward.py` 的 `__main__`.

**运行结果:**

<img src="ffd.png" style="zoom:60%;" />

**The End**
