# 自由形变

本文档只讲 FFD 本身: 位移场的参数化与解析梯度 ($2.1$)，以及在此之上具体怎么算的两个版本.  
$2.1$ 给出的模型是它们共用的底座，因此先把这一节写完，再进入各版本的分岔点.  

## 2.1 参数化

**模型.**  
FFD 用一张规则的控制网格上的位移来参数化形变.  
第 $r$ 维把图像域划成 $n_r$ 个单元，格宽 $h_r$; 锚点位置由固定格点给出
$$
\phi_{\mathbf i} = \mathbf o + \mathbf i\odot\mathbf h,
$$
其中 $\mathbf o$ 是网格原点偏移，$\odot$ 是逐分量乘.  
真正参与优化的是每个锚点上的**控制点位移** $\mathbf c_{\mathbf i}$，全部控制点位移构成参数集 $\Phi=\{\mathbf c_{\mathbf i}\}_{\mathbf i\in I_\Phi}$.  
这样分工的好处是: 零参数恰好对应恒等变换，"当前形变离恒等有多远" 就等于参数的大小.

每个单元里的点用到哪几个控制点，由三次 B 样条的支撑决定.  
落在一个单元内的一维坐标只触及 $4$ 个控制点 (例如 $2$D 用 $4\times4=16$ 个、$3$D 用 $4\times4\times4=64$ 个).  
写成一般 $d$ 维即
$$
T_\Phi(\mathbf x)=\mathbf x+\sum_{l_1=0}^{3}\dotsm\sum_{l_d=0}^{3}
\Big[\prod_{r=1}^{d}B_{l_r}(u_r)\Big]\,\mathbf c_{\lfloor\mathbf x/\mathbf h\rfloor-\mathbf 1+\mathbf l},
\qquad
u_r=\frac{x_r}{h_r}-\Big\lfloor\frac{x_r}{h_r}\Big\rfloor,
$$
其中 $\lfloor\cdot\rfloor$ 逐分量作用，$u_r\in[0,1)$ 是单元内的归一化坐标，$\mathbf l$ 是 $4^d$ 个 tap 的编号向量.  
四段三次均匀 B 样条基为
$$
B_0(t)=\frac{(1-t)^3}{6},\quad
B_1(t)=\frac{3t^3-6t^2+4}{6},\quad
B_2(t)=\frac{-3t^3+3t^2+3t+1}{6},\quad
B_3(t)=\frac{t^3}{6}.
$$
它们在每个单元上恰好是张成 $1$ 的一组权重:  
下面这幅图的 (a) 画出四段基函数，(b) 画出决定单元 $k$ 的那 $4$ 个 tap (锚点 $k-1,\dots,k+2$)，  
四条曲线在单元 $k$ 上的高度和恒为 $1$:

<img src="img/fig2_1_bspline_basis.png" style="zoom:70%;" />

两张恒等式把这件事说完了 (实测误差均为 $2.2\times10^{-16}$):
$$
\sum_{l=0}^{3}B_l(t)=1,
\qquad
\sum_{l=0}^{3}B_l(t)\,(l-1)=t.
$$
第一式给出**常值再现**: 整个控制网格取同一个位移时，位移场处处就是这个位移，也就是一次纯平移.  
两式合起来给出**线性再现**: 控制点位移取自同一个仿射函数时，FFD 输出的位移场就是这个仿射函数，  
即 FFD 能精确表示任意仿射变换 (实测最大偏差 $5.3\times10^{-15}$).  
第二条性质有一个直接推论，后面反复要用: 仿射部分可以交给 FFD 自己表达，不必另设一个全局变换项.

**外圈.**  
上面两条再现性只在一种约定下成立: 落在图像边界之外的那一圈控制点也必须是自由度.  
设每维把域划成 $n_r$ 个单元，落在单元 $j$ 内的点用到锚点 $j-1,\dots,j+2$，故控制点指数集取
$$
I_\Phi = \{-1,0,\dots,n_1{+}1\}\times\{-1,0,\dots,n_2{+}1\}\times\cdots,
$$
每维 $n_r+3$ 个锚点，边界像素才能拿到完整的 $4^d$ 支撑.  
若把外圈固定为零位移，图像边界就被钉在恒等映射上，而且两侧钉得还不一样紧:  
实测 ($128\times128$ 图像，一维取 $8$ 个单元即 $h=16$，内部锚点一律取位移 $5$):  
若整个 $I_\Phi$ 都取 $5$ (外圈在内)，位移场处处为 $5.00$;  
若只在内部锚点上取 $5$、外圈留 $0$，中部位移仍是 $5.00$，但边界守不住了: 左边界的中点只剩 $4.17$、右边界的中点 $4.31$，四个角上分别是 $3.47$、$3.59$、$3.59$、$3.72$.  
所以本文档的约定是**整个 $I_\Phi$ 上的控制点位移都是自由度**;  
凡度量形变本身的量 (弯曲能、位移界) 都在整个 $I_\Phi$ 上求，数组也不设任何不属于 $I_\Phi$ 的余量格.

**总变换.**  
保留一个全局项是方便的，但并非必需:
$$
T = W_{\Theta} + \mathbf u_{\mathrm{FFD}},
$$
其中 $W_{\Theta}(\mathbf x)=A\mathbf x+\mathbf b$ 是仿射部分，$\Theta$ 是它的参数.  
保留它的理由是弯曲能对任意仿射变换为零 (仿射变换的二阶导数为零)，所以仿射部分不会被正则项罚，  
于是可以先做仿射配准、再做形变配准，两个阶段互不干扰.  
但按线性再现性，FFD 自己就能精确表示任何仿射变换，所以把 $\Theta$ 去掉、全部交给 $\Phi$ 在表达能力上是等价的;  
不过单独优化几个仿射参数比让上千个控制点自己去凑出仿射要容易得多，因此实践上通常还是把全局项留着.

**目标函数.**  
两条路线的目标函数形式一致:
$$
J(\Phi) = \mathcal S\big(I_{\mathrm f},\,I_{\mathrm m}\circ T_\Phi\big)
+ \lambda\,\mathcal R(T_\Phi),
$$
其中 $\mathcal S$ 是相似度 (进目标函数时取负号，越小越对齐)，$\mathcal R$ 是正则项，$\lambda$ 是权重.  
$\mathcal S$ 与 $\mathcal R$ 的具体选择是后续各节的岔路口.

**解析梯度.**  
下面把 $J$ 对控制点位移的导数一次推完.  
链条有三段，写成
$$
\frac{\partial J}{\partial c_{\mathbf i,r}}
= \sum_{\mathbf x}\frac{\partial \mathcal S}{\partial I_{\mathrm m}(T(\mathbf x))}\,
\frac{\partial I_{\mathrm m}}{\partial x_r}\bigg|_{T(\mathbf x)}\,
\frac{\partial T_r(\mathbf x)}{\partial c_{\mathbf i,r}},
$$
其中求和遍历固定格点 $\mathbf x$，下标 $r$ 是坐标分量.  
三段各有名字，也各有各的难点:

- 第一段 $\partial\mathcal S/\partial I_{\mathrm m}$ 是"灰度改变一点，相似度变多少".  
  它只依赖相似度度量，是两条路线唯一不同的地方;
- 第二段 $\partial I_{\mathrm m}/\partial x_r$ 是"采样点挪一点，取到的灰度变多少"，即连续图像 $I_{\mathrm m}(\mathbf x)$ 的梯度.  
  它依赖内插方式 (最近邻、双线性或三次);
- 第三段 $\partial T_r/\partial c_{\mathbf i,r}$ 是"控制点挪一点，采样点挪多少".

**第三段为什么便宜.**  
由位移场的定义，$T$ 对控制点是**线性**的，于是
$$
\frac{\partial T_r(\mathbf x)}{\partial c_{\mathbf i,r}}
= \prod_{r'=1}^{d}B_{l_{r'}}(u_{r'})\Big|_{\text{对应 }\mathbf i},
$$
也就是该控制点对应的那个张量积基函数值，而且除 $4^d$ 个邻居之外全为零.  
这正是 FFD 解析梯度便宜的根本原因:  
每个像素只往 $4^d$ 个参数上散射一次，不必逐参数扰动.  
一次遍历就能算出整个梯度
$$
\frac{\partial J}{\partial \mathbf c_{\mathbf i}}
= \sum_{\text{像素}} w(\mathbf x)\,\frac{\partial \mathcal S}{\partial I_{\mathrm m}}\,
\nabla I_{\mathrm m}\big(T(\mathbf x)\big),
\qquad
w(\mathbf x)=\prod_{r=1}^{d}B_{l_r}(u_r),
$$
即 "每个像素把它自己的灰度梯度按 $4^d$ 个基权重分给周围的控制点".  
这个散射还能再推进一层:  
对每个像素的散射可以写成一个**可分离卷积再下采样**，于是 $\mathcal O(k^d)$ 的求和降成 $\mathcal O(kd)$.
