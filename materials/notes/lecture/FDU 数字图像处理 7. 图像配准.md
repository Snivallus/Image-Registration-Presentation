# FDU 数字图像处理 7. 图像配准

本文参考以下教材:

- Digital Image Processing (4th Edition, R. Gonzalez, R. Woods) Chapter $2$
- 数字图像处理 (第四版, R. Gonzalez, R. Woods) 第 $2$ 章
- 医学图像配准技术与应用 (吕晓琪, 张宝华, 杨立东, 赵瑛) 第 $2$ 章
- [Medical Image Registration (D. Hill, P. Batchelor, M. Holden, D. Hawkes)](https://www.cmor-faculty.rice.edu/~yzhang/caam699/p-files/Med-Im-Reg2000.pdf)
- Medical Image Registration (J. Hajnal, D. Hill, D. Hawkes) Chapter $13$

欢迎批评指正!

## 7.1 图像内插

**内插** (interpolation) 是用已知数据来估计未知位置的值的过程，  
它通常在图像放大、缩小、旋转和几何校正等任务中使用.  

下面用—个简单的例子开始这—主题的探讨:  
假设一幅大小为 $500\times 500$ 像素的灰度图像要放大 $1.5$倍，即放大到 $750\times 750$ 像素.  
一种简单的放大方法是，创建—个大小为 $750\times 750$ 像素的假想网格，网格的像素间隔与原图像的像素间隔相同.  
然后收缩这个网格，使它完全与原图像重叠.  
显然，收缩后的 $750\times 750$ 网格的像素间隔要小于原图像的像素间隔.  
我们可以基于原图像的灰度给新图像的像素赋值，最后将图像展开到指定的大小，得到放大后的图像.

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

<img src="DIP 例 2.4.jpeg" style="zoom:40%;" />



## 7.2 仿射变换

**几何变换** (geometric transformations) 改变图像中像素的空间排列.  
这些变换通常称为**橡皮膜变换** (rubber-sheet transformations)  
因为它们类似于在一块橡皮膜上打印图像，然后根据预定义的一组规则来拉伸或收缩橡皮膜.

数字图像的几何变换由两种基本运算组成:

- ① 坐标的**空间变换** (spatial transformation)  
  二维图像的空间变换可表示为:
  $$
  \begin{bmatrix}
  x_{\text{new}}\\
  y_{\text{new}}
  \end{bmatrix} = T \begin{bmatrix}
  x\\
  y
  \end{bmatrix} 
  =
  \begin{bmatrix}
  t_{11} & t_{12}\\
  t_{21} & t_{22}
  \end{bmatrix}
  $$

- ② **灰度内插** (interpolation)，即为空间变换后的像素赋灰度值.  
  在进行这些变换时，我们可考虑最近邻、双线性和双三次内插技术.

我们主要关注**仿射变换** (affine transformation)，它保留二维空间中的点、直线和平面.  
它包含缩放变换 (scaling)、平移变换 (translation)、旋转变换 (rotation) 和剪切变换 (shearing)  
我们可用**齐次坐标** (homogeneous coordinates) 来表示仿射变换:  
$$
\begin{align}
&\text{2D: }\begin{bmatrix}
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
\end{bmatrix}\\

&\text{3D: }\begin{bmatrix}
x_{\text{new}}\\
y_{\text{new}}\\
z_{\text{new}}\\
1
\end{bmatrix} = A \begin{bmatrix}
x\\
y\\
z\\
1
\end{bmatrix} 
=
\begin{bmatrix}
a_{11} & a_{12} & a_{13} & a_{14}\\
a_{21} & a_{22} & a_{23} & a_{24}\\
a_{31} & a_{32} & a_{33} & a_{34}\\
0 & 0 & 0 & 1
\end{bmatrix}
\begin{bmatrix}
x\\
y\\
z\\
1
\end{bmatrix}

\end{align}
$$
我们主要有两种基本方法来实现空间变换:

- **① 正向映射 (forward mapping)**  
  扫描输入图像的像素 $(x,y)$，计算输出图像中像素的空间位置 $(x_{\text{new}},y_{\text{new}})$  
  但一个问题是，输入图像中的某些像素可能变换到输出图像中的同一位置，  
  这就产生了如何把多个输出值合并为单个输出像素值的问题.  
  此外，某些输出位置可能根本没有要赋值的像素. 
- **② 反向映射 (inverse mapping)**  
  扫描输出像素的位置 $(x_{\text{new}},y_{\text{new}})$，并计算输入图像中的相应位置 $(x,y)$ (注意处理越界/缺失位置)  
  然后在最近的输入像素之间进行内插，求出输出像素的灰度值.  
  就实现而言，反向映射要比正向映射更有效，因而被许多商业软件采用.   
  (Python 实现参见 Homework 07)

<img src="DIP 2.3.png" style="zoom:50%;" />

<img src="DIP 例 2.9.png" style="zoom:50%;" />

****

**(医学图像配准技术与应用, $2.2.4$ 节)**  
两种常用的仿射变换: 

- **① 相似变换:** ($4$ 个自由度)
  $$
  \begin{bmatrix}
  x_{\text{new}}\\
  y_{\text{new}}\\
  1
  \end{bmatrix} = A(r,\theta,t_x,t_y) \begin{bmatrix}
  x\\
  y\\
  1
  \end{bmatrix} 
  =
  \begin{bmatrix}
  r\cos(\theta) & r\sin(\theta) & t_x\\
  -r\sin(\theta) & r\cos(\theta) & t_y\\
  0 & 0 & 1
  \end{bmatrix}
  \begin{bmatrix}
  x\\
  y\\
  1
  \end{bmatrix}
  $$
  其中 $r>0$ 代表各向同性缩放.  
  可以证明相似变换可以保持两条曲线在交点处的角度，即保角性 (因此相似变换又称同形变换)

  <img src="MIR 2.31.png" style="zoom:40%;" />

- **② 等距变换:** ($4$ 个自由度)
  $$
  \begin{bmatrix}
  x_{\text{new}}\\
  y_{\text{new}}\\
  1
  \end{bmatrix} = A(e,\theta,t_x,t_y) \begin{bmatrix}
  x\\
  y\\
  1
  \end{bmatrix} 
  =
  \begin{bmatrix}
  e\cos(\theta) & \sin(\theta) & t_x\\
  -e\sin(\theta) & \cos(\theta) & t_y\\
  0 & 0 & 1
  \end{bmatrix}
  \begin{bmatrix}
  x\\
  y\\
  1
  \end{bmatrix}
  $$
  其中 $e=\pm 1$ (若 $e=1$，则保持朝向; 若 $e=-1$，则反转朝向，即镜像变换)  
  可以证明等距变换保持了任意两点之间的距离 (与相似变换相比，少了各向同性缩放)  

  <img src="MIR 2.32.png" style="zoom:50%;" />



## 7.3 非线性变换

### 7.3.1 局部仿射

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
(Python 实现参见 Homework 07)    
优化方法: 

- 将区域控制调整为点控制 (即将区域 $\text{R}_i$ 调整为单个控制点 $\phi_i=(x_i,y_i)$)
- 将全局影响调整为局部影响 (即将全局性权重调整为局部性权重，使得控制点只对局部区域有影响，减少计算开销)

<img src="Local Affine.png" style="zoom:50%;" />

缺点: 不保证光滑，容易产生褶皱问题.  
非线性变换导致两个点映射到同一个位置 (导致没有逆变换)，称为**褶皱** (folding) 问题:

<img src="folding.png" style="zoom:50%;" />

我们可以通过将变换函数光滑化来解决某些折叠问题，但不能保证解决所有折叠问题.  
例如我们可以将某个有折叠问题的局部仿射变换拆分成若干个小的局部仿射变换去做，
以保证每一步都没有折叠问题 (庄老师说他 PPT 里的结果这么好就是因为使用了这种 "continuization" 的做法)
$$
T_{\text{sum}} = T_n\circ T_{n-1}\circ T_{n-2}\circ \dotsm \circ T_2\circ T_1
$$
局部仿射变换是否有折叠问题可以根据其 Jacobi 行列式是否小于零来检验.  



### 7.3.2 基于样条的变换

我们可以使用**样条** (spline) 来建模空间变换:

<img src="MIR 13.2.png" style="zoom:50%;" />

许多使用样条的配准技术基于这样一个假设:  
我们可以在源图像和目标图像中识别出一组对应点，称为**控制点** (control point) 或**地标** (landmark)  
我们在这些控制点处使用插值，而在控制点之间提供一个平滑变化的位移场.    
控制点的选取主要有两种方法:

- ① 使用在两幅图像中都能识别的解剖学或几何学地标作为控制点，  
  并通过优化像素相似性度量来更新控制点位置.
- ② 将控制点等距排列在图像上，形成一个规则的网格.  
  此时控制点仅用作变换的参数化，并不对应于解剖学或几何学地标. 
  因此这类控制点通常被称为**伪地标** (pseudo-landmark)



### 7.3.3 薄板样条

**薄板样条** (thin-plate spline) 是基于径向基函数 (radial basis functions) 的一类样条.  
它可被定义为若干个径向基函数的线性组合.  
(点控制 $+$ 全局影响 $+$ 任意控制点)  
薄板样条函数可以将映射分解为仿射变换和非线性变换，  
图像中一个控制点的移动将影响到整个图像控制点的移动.

给定目标图像的 $n$ 个控制点 $\phi_1 = (x_1,y_1),\dots,\phi_n=(x_n,y_n)$   
(对应的源图像的 $n$ 个控制点为 $\phi_1'=(x_1',y_1'),\dots,\phi_n'=(x_n',y_n')$)  
定义径向基函数 $\sigma(d)$ 为:  
$$
\sigma(d):= d^2 \log(d)
$$
其中 $d$ 代表像素点与控制点之间的某种距离.  

**径向基函数** (radial basis function, RBF) 样条是最直接的一类:  
位移由若干个只依赖距离的核函数叠加而成，  
$$
T(\mathbf x) = \sum_{i=1}^{n}\mathbf b_i\,\sigma\big(\lVert\mathbf x-\mathbf p_i\rVert_2\big) + \big(\mathbf A\mathbf x+\mathbf t\big).
$$
最后那个仿射部分是为了让整体趋势也能被表达.  
RBF 的特点是**点控制 $+$ 全局影响 $+$ 控制点可任意配置**: 每个控制点的移动都会影响整幅图像.  

**薄板样条** (thin-plate spline, TPS) 是 RBF 里最常用的一种，取核函数  
$$
\sigma(d) := d^2\log(d),
$$
其中 $d$ 代表像素点与控制点之间的某种距离.  
当 $d\to 0$ 时，我们有 $\sigma(d)\to 0$ 成立.

给定固定图像上的 $n$ 个控制点 $\phi_1,\dots,\phi_n$ 与浮动图像上的对应控制点 $\phi_1',\dots,\phi_n'$，内插函数写成
$$
\begin{align}
T(x,y)
&=
\begin{bmatrix}
t_1\\
t_2
\end{bmatrix}
= 
\begin{bmatrix}
a_{11} & a_{21} & a_{31}\\
a_{12} & a_{22} & a_{32}
\end{bmatrix}
\begin{bmatrix}
x\\
y\\
1
\end{bmatrix} 
+
\sum_{i=1}^n 
\begin{bmatrix}
b_{i1}\\
b_{i2}
\end{bmatrix} \sigma(\|\phi_i - (x,y)\|_2)\\
&=
\begin{bmatrix}
a_{11} & a_{21} & a_{31}\\
a_{12} & a_{22} & a_{32}
\end{bmatrix}
\begin{bmatrix}
x\\
y\\
1
\end{bmatrix}
+
\begin{bmatrix}
b_{11} & \cdots & b_{n1}\\
b_{12} & \cdots & b_{n2}\\
\end{bmatrix}
\begin{bmatrix}
\sigma(\|\phi_1 - (x,y)\|_2)\\
\vdots\\
\sigma(\|\phi_n - (x,y)\|_2)
\end{bmatrix}\\
&= 
\mathbf A\begin{bmatrix}x\\ y\\ 1\end{bmatrix}
+ \mathbf B
\begin{bmatrix}
\sigma(\lVert\phi_1-(x,y)\rVert_2)\\
\vdots\\
\sigma(\lVert\phi_n-(x,y)\rVert_2)
\end{bmatrix},
\end{align}
$$
其中 $\mathbf A\in\mathbb R^{2\times3}$，$\mathbf B\in\mathbb R^{2\times n}$，一共 $2(n+3)$ 个参数.

因为薄板样条要求目标图像的控制点和源图像的控制点完全重合，  
所以目标图像和源图像的 $n$ 对控制点 $(\phi_1,\phi_1'),\dots,(\phi_n,\phi_n')$ 的对应可以提供 $2n$ 个方程:
$$
\begin{align}
\mathbf{P}'
&=
\begin{bmatrix}
x_1' & \cdots & x_{n}'\\
y_1' & \cdots & y_{n}'
\end{bmatrix}\\
&=
\begin{bmatrix}
T(x_1,y_1) & \dotsm & T(x_n,y_n)
\end{bmatrix}\\
&=
\mathbf A
\begin{bmatrix}
x_1 & \cdots & x_n\\ 
y_1 & \cdots & y_n\\ 
1 & \cdots & 1
\end{bmatrix}
+ \mathbf B
\begin{bmatrix}
\sigma(\lVert\phi_1-(x_1,y_1)\rVert_2) & \cdots & \sigma(\lVert\phi_1-(x_n,y_n)\rVert_2)\\
\vdots & & \vdots\\
\sigma(\lVert\phi_n-(x_1,y_1)\rVert_2) & \cdots & \sigma(\lVert\phi_n-(x_n,y_n)\rVert_2)
\end{bmatrix}\\
&=
\mathbf{A}\mathbf{P} + \mathbf{B} \mathbf{\Sigma}.
\end{align}
$$
考虑到总参数量为 $2(n+3)$，故我们增加 $6$ 个方程以保证解的唯一性:
$$
\begin{align}
\mathbf B\mathbf P^\top
&= 
\begin{bmatrix}
b_{11} & \cdots & b_{n1}\\
b_{12} & \cdots & b_{n2}\\
\end{bmatrix}
\begin{bmatrix}
x_1 & \cdots & x_n\\ 
y_1 & \cdots & y_n\\ 
1 & \cdots & 1
\end{bmatrix}^\top\\
&=
\begin{bmatrix}
\sum_{i=1}^n b_{i1} x_i & \sum_{i=1}^n b_{i1} y_i & \sum_{i=1}^n b_{i1} \\
\sum_{i=1}^n b_{i2} x_i & \sum_{i=1}^n b_{i2} y_i & \sum_{i=1}^n b_{i2}
\end{bmatrix}\\
&=
\begin{bmatrix}
0 & 0 & 0\\
0 & 0 & 0
\end{bmatrix}\\
&=
0_{2\times 3}.
\end{align}
$$
于是我们得到以下线性方程组:  
$$
\begin{bmatrix}
\mathbf{A} & \mathbf{B}
\end{bmatrix}
\begin{bmatrix}
\mathbf{P} & 0_{3\times 3}\\
\mathbf{\Sigma} & \mathbf{P}^\top
\end{bmatrix}
=
\begin{bmatrix}
\mathbf P' & 0_{2\times 3}
\end{bmatrix},
$$
求解上述线性方程组即可得到参数矩阵 $\mathbf{A}\in \mathbb R^{2\times 3}$ 和 $\mathrm{B}\in \mathbb R^{2\times n}$.

"薄板" 这个名字来自它的构造原理:  
在所有经过这 $n$ 对控制点的内插函数里，薄板样条是**弯曲能**最小的那一个.    
其代价也很清楚:  
每个控制点都影响整幅图像，所以局部形变不好建模;  
控制点一多，$\mathbf{\Sigma}$ 变成大稠密矩阵，求解代价迅速上升.



### 7.3.4 B-样条

**(医学图像配准技术与应用, $6.1$ 节)**  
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
设 $x$ 轴方向上网格间距为 $\delta_x$，分为 $n_x$ 段，而 $y$ 轴方向上网格间距为 $\delta_y$，分为 $n_y$ 段.  
(医学图像配准通常选择 $\delta_x = \delta_y = 4$)  
记控制点网格为 $\Phi=[\phi_{i,j}]$ (其中 $0\leq i\leq n_x,0\leq j\leq n_y$)  
为配准图像中的控制点，我们设其在周围四个控制点的网格范围内移动.  
根据 B-样条理论，点 $(x,y)$ 到 $(x+\Delta x,y+\Delta y)$ 的位移量可表示为:
$$
{\begin{bmatrix}
\Delta x\\
\Delta y
\end{bmatrix}
=
\sum_{l=0}^3\sum_{k=0}^3 B_l(u)B_k(v)\phi_{i+l,j+k}}\quad \text{where }
\begin{cases}
i = \left\lfloor \frac{x}{\delta_x}\right\rfloor-1\\
u = \frac{x}{\delta_x}-\left\lfloor \frac{x}{\delta_x}\right\rfloor\\
j = \left\lfloor \frac{y}{\delta_y}\right\rfloor-1\\
v = \frac{y}{\delta_y}-\left\lfloor \frac{y}{\delta_y}\right\rfloor
\end{cases}
$$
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
<img src="B-spline.png" style="zoom:33%;" />

与薄板样条不同，B-样条由于其具有**局部支撑性**，在计算位移量时仅与周围 $4\times 4$ 个控制点有关.  
单个控制点位置的改变影响的只是该控制点周围网络区域内的点，而不影响更远的区域.  
(控制点越多，移动单个控制点所需改变的区域)  
我们根据相似度函数的差分来迭代地移动单个控制点的位置.  
(Python 实现参见 Homework 07)

***

**三维情形:**  
每个点的位移量仅与周围 $4 \times 4 \times 4 = 64$ 个控制点有关.

<img src="FFD-3D.png" style="zoom:40%;" />



## 7.4 图像配准

**图像配准** (image registration) 用于对齐同一场景的两幅或多幅图像.  
组合或比较这些图像都要求对几何失真进行补偿，  
其中几何失真由视角、距离、方向、传感器分辨率、物体位置的移动和其他因素导致.  
解决上述问题的主要方法之一是使用**控制点** (control point)，即其精确位置在输入图像和参照图像中已知的对应点.  
选取控制点的方法有多种，既可以交互地选择，也可以用自动检测算法进行选择.  

***

我们主要有两种基本方法来实现空间变换:

- **① 正向映射 (forward mapping)**  
  扫描输入图像的像素 $(x,y)$，计算输出图像中像素的空间位置 $(x_{\text{new}},y_{\text{new}})$  
  但一个问题是，输入图像中的某些像素可能变换到输出图像中的同一位置，  
  这就产生了如何把多个输出值合并为单个输出像素值的问题.  
  此外，某些输出位置可能根本没有要赋值的像素. 
- **② 反向映射 (inverse mapping)**  
  扫描输出像素的位置 $(x_{\text{new}},y_{\text{new}})$，并计算输入图像中的相应位置 $(x,y)$ (注意处理越界/缺失位置)  
  然后在最近的输入像素之间进行内插，求出输出像素的灰度值.  
  就实现而言，反向映射要比正向映射更有效，因而被许多商业软件采用.  

****

<img src="image registration.png" style="zoom:50%;" />

**The End**
