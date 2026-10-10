# 图像配准符号体系

本文件是《医学影像分析与应用》配准理论文档的符号与术语规范.   
它规定正文采用什么符号、这些符号与 `materials/reference/` 中各篇论文的符号如何换算、以及术语采用哪个中文译法.   
本文件遵循 `materials/writing_guide.md` 的撰写规范.

本文件的权威范围仅限于符号与术语.   
正文各章的局部符号回顾表只作检索提示，定义一律以本文件为准; 两者不一致时以本文件为准.

> **醒目声明.** 本文件的符号与 `materials/reference/` 中除 `2003 Kybic` 与 `庄吓海博士论文` 外的原文均不一致.   
> 正文引用原文公式时，必须经第 4 节的 `关系` 列转写，不得直接照抄.   
> 其中 `关系` 列取值为 `逆` 的行最危险: 照抄会得到方向相反的形变场.

---

## 1. 通用约定

### 1.1 坐标系与索引

全文采用一般 $d$ 维写法，$d=2,3$; 需要区分维度时另见第 3 节.

- 图像域 $\Omega\subset\mathbb R^d$ 是连续区域;   
  采样格点集合记 $\Omega_{\mathbb Z}\subset\mathbb Z^d$，其元素为格点索引 $\mathbf i$.

- 坐标用粗体 $\mathbf x=(x_1,\dots,x_d)\in\Omega$，恒为连续量;   
  格点索引用 $\mathbf i,\mathbf j,\mathbf k$ 等，恒为整数. 两者不混用.

- 索引一律从 $0$ 开始 (zero-indexed)，与 numpy 一致.   
  因此下文凡出现 $\lfloor\cdot\rfloor-1$ 的下标运算，其偏移量均以此为基准.

- 控制网格锚点 $\phi_{\mathbf i}$ 由一个固定的规则格点给出:
  $$
  \phi_{\mathbf i} = \mathbf o + \mathbf i\odot\mathbf h
  $$
  其中 $\mathbf h=(h_1,\dots,h_d)$ 是格宽，$\mathbf o$ 是网格原点偏移，$\odot$ 是逐分量乘.   
  $\mathbf o$ 的取值规则如下: 外扩后的控制网格 ($1.4$ 节) 必须与像素中心对齐，  
  使得恒等格 (所有 $\mathbf c_{\mathbf i}=\mathbf 0$) 产生的位移场严格为零.



### 1.2 记号总则

- 粗体表示向量或向量值场 ($\mathbf x,\mathbf u,\mathbf c,\mathbf h,\mathbf m,\mathbf o$); 细体表示标量.
- 大写花体 $\mathcal C,\mathcal M,\mathcal R,\mathcal S$ 表示泛函或准则 (代价函数、匹配准则、正则项、相似度); $H$ 表示熵.
- 上标 $\Phi$ 表示参数依赖 (如 $T_\Phi$)，上标 $l$ (或 $h$) 表示多分辨率层级，上标 $-1$ 表示逆映射.
- 下标 $\mathbf i$ 表示控制点索引 (是一个 $d$ 元组)，下标 $r$ 表示坐标分量序号 $r=1,\dots,d$.
- 算子写法: 梯度 $\nabla$，散度 $\nabla\cdot$，Laplacian 一律写作 $\nabla^2$ 而不写作 $\Delta$ (理由见 $1.5$ 节字母保留表).
- 函数复合一律写作 $\circ$: $(I_{\mathrm{m}}\circ T)(\mathbf x):=I_{\mathrm{m}}\big(T(\mathbf x)\big)$.



### 1.3 图像、变换与映射方向

这是全文最关键的一组约定.

| 记法 | 含义 |
|---|---|
| $I_{\mathrm{f}}$ | 固定图像 (fixed image)，也是重采样的参考格点所在的那幅图 |
| $I_{\mathrm{m}}$ | 浮动图像 (moving image)，只有它被重采样 |
| $\Omega_{\mathrm{f}},\Omega_{\mathrm{m}}$ | 两幅图像各自的定义域 |
| $T:\Omega_{\mathrm{f}}\mapsto\Omega_{\mathrm{m}}$ | 坐标映射，方向为 fixed 坐标 $\to$ moving 坐标 |
| $T_\Phi$ | 由参数 $\Phi$ 决定的 $T$ |
| $\mathbf u(\mathbf x):=T(\mathbf x)-\mathbf x$ | 位移场 ($T$ 在该点的位移) |
| $I_{\mathrm{m}}\circ T$ | 重采样后的浮动图像，即变形 (warped) 的 $I_{\mathrm{m}}$ |
| $J(\Phi)$ | 待最小化的目标函数 |

**为什么方向这样定.**   
$T$ 取 fixed 坐标 $\mapsto$ moving 坐标，就是重采样实际干的事:   
对固定格的每个格点 $\mathbf x$，到浮动图像里取该处的灰度值.   
因此
$$
J(\Phi) = \mathcal C\big(I_{\mathrm{f}},\; I_{\mathrm{m}}\circ T_\Phi\big)
$$
可以一整式写到底，不需要引入 $T^{-1}$，  
也不需要把 $T$ 同时作用在坐标和图像上 (那正是 `1999` 与 `2001` 的写法，见第 4 节).   
附带结论: $\det J_T>0$ 处处成立 $\iff$ 映射局部一一，  
这正是 $2000$ (单射性) 与 $2006$ (微分同胚) 两篇要保证的性质.

**由此派生的三条推论.**

1. 本文件的 $T$ 与 `1999 Rueckert` 的 $\mathbf T$ 互为逆: $\mathbf T_{\text{1999}} = T^{-1}$. `2001`、`2006` 同此.
2. 本文件的 $T$ 与 `2003 Kybic` 的 $\mathbf g$、`庄吓海博士论文` 的 $T$ 同向同形.
3. 若某篇论文的形变场是 "moving 坐标 $\to$ fixed 坐标"，  
   则在正文引用时必须取逆，第 4 节 `关系` 列标为 `逆`.



### 1.4 控制网格定义域 (外扩约定)

三次 B 样条的 tensor-product 支撑在每个方向需要 $4$ 个控制点.   
对 $\Omega$ 边界附近的格点，这 $4^d$ 个控制点里有若干落在图像域之外.   
本文件把这件事写进数学，而不是当作实现细节隐藏:

- 设控制网格的指数集为
  $$
  I_\Phi = \{-1,0,\dots,m_1\}\times\{-1,0,\dots,m_2\}\times\cdots
  $$
  即每维比内部多出外圈 $2$ 个位置，使每个 $\mathbf x\in\Omega$ 的 $4^d$ 支撑被 $I_\Phi$ 完整包含.

- 内部控制点指 $\mathbf i\in\{0,\dots,m_1-1\}\times\cdots$，图像域 $\Omega$ 只覆盖内部单元.
- 外圈控制点不参与弯曲能与优化; 其默认取值一律为零位移 $\mathbf c_{\mathbf i}=\mathbf 0$.   
  只有这两条同时成立，恒等格才既产生零位移场，又产生零弯曲能.
- 因此凡度量 "形变本身" 的量 (弯曲能、控制点位移界) 一律只在内部控制点上求，并显式写作 $\mathbf i\in \mathrm{int}(I_\Phi)$.

**为什么必须这样写.**   
若把外圈控制点计入二阶差分，则外圈恒为零、内部为常数位移时，  
交界处会出现人为落差，于是一个纯平移会被算出非零的弯曲能.   
这类错不是实现 bug，而是离散化约定未声明造成的.



### 1.5 数组布局与通道约定

本文件含代码实现约定.

| 数学量 | 数组形式 | 约定 |
|---|---|---|
| $I_{\mathrm{f}},I_{\mathrm{m}}$ | `image[row，col]` | 第 $0$ 轴是 $y$ ($x_2$)，第 $1$ 轴是 $x$ ($x_1$) |
| $T,\mathbf u$ | `disp[row=y，col=x，ch]` | `ch = 0` 对应 $x_1$ ($x$) 分量，`ch = 1` 对应 $x_2$ ($y$) 分量 |
| $\phi_{\mathbf i},\mathbf c_{\mathbf i}$ | `lattice[row，col，ch]` | 第 $0$ 轴是锚点的 $y$ 索引，第 $1$ 轴是锚点的 $x$ 索引; `ch` 同上 |

**两条必须记住的脚注.**

1. 控制网格数组的两个空间轴顺序，与锚点索引 $\mathbf i$ 的分量顺序相反:   
   $\mathbf i=(i_x,i_y)$ 落在 `lattice[PAD + i_y，PAD + i_x]`.   
   其中 `PAD` 是 $1.4$ 节外圈在数组里的格数.
2. `materials/notes/homework/FFD/ffd_backward.py` 的 `shift_dict` 用 $(i,j)=(x$ 索引$,y$ 索引$)$ 作键，  
   且其内部槽位名 `(delta_y，delta_x)` 与槽位实际含义相反 (槽位 $0$ 实际驱动 $x$ 位移).   
   引用该脚本时必须按本节换算，不要依它的变量名.   
   `lectures/ffd_registration.py` 的 `disp[...，0] = dx，disp[...，1] = dy` 与本节一致.   
   两套实现的几何输出完全等价，差别仅在存储布局与命名.



### 1.6 字母保留表

每个字母的归属如下. 凡本表已占用的含义，正文其他地方不得复用.

| 字母 | 保留给 | 备注 |
|---|---|---|
| $d$ | 空间维度 | 不用 $N$ 表示维度，以免与控制点数相撞 |
| $\mathbf x$ | 连续坐标 | |
| $\mathbf i,\mathbf j,\mathbf k$ | 格点 / 控制点索引 ($d$ 元组) | 与 $x,y,z$ 索引分开写 |
| $\Omega,\Omega_{\mathbb Z}$ | 图像域 (连续) / 采样格点集 | |
| $I_{\mathrm{f}},I_{\mathrm{m}}$ | 固定 / 浮动图像 | 图像一律用 $I$ 下标形式，不用 $A,B$ |
| $T$ | 坐标映射 (fixed $\to$ moving) | 不表示图像 |
| $\mathbf u$ | 位移场 | |
| $\mathbf c_{\mathbf i}$ | 控制点位移 (自由度) | |
| $\phi_{\mathbf i}$ | 控制网格锚点 (固定格点，无自由度) | |
| $\Phi$ | 控制点位移的集合 $\{\mathbf c_{\mathbf i}\}$ | |
| $\Theta$ | 全局 (刚性 / 仿射) 变换参数 | |
| $B_l$ | 三次 B 样条基函数 | 四篇论文共用，保留原名 |
| $\mathbf h$ | 格宽 | |
| $\mathbf m$ | 控制网格规模 (每维个数) | 不用 $n$ 或 $n_x$ |
| $\mathbf o$ | 网格原点偏移 | 属扩展符号，论文中无 |
| $\delta_{\mathbf c}$ | 控制点位移界 | 一律带下标，不用 $\delta_x$ |
| $\kappa_d$ | 单射性常数统一记号 | 见第 3 节与 $K_2,K_3$ 的对应 |
| $u_r$ | 局部 (单元内) 归一化坐标，$r=1,\dots,d$ | 小写细体，与位移 $\mathbf u$ 区分 |
| $l$ | 多分辨率层数，或基函数求和下标 | 上下文唯一，层数时与 $2001$ 的 $H$ 对应 |
| $H$ | 熵 (信息论) | **不**表示层数; $2001$ 的层数 $H$ 改记 $l$ |
| $\mathcal C$ | 目标函数 / 代价 | 相似度与正则项用下标区分 |
| $\mathcal M$ | 泛匹配准则 | |
| $\mathcal R$ | 泛正则项 | |
| $\mathcal S$ | 泛相似度函数 | |
| $\mathbf J_T$ | **Jacobian 矩阵** | |
| $\det\mathbf J_T$ | **Jacobian 行列式** | 必须写 $\det$，不得像 $2006$ 那样只写 $\lvert J\rvert$ |
| $\alpha$ | 步长 (优化) | 沿用 $2013$ 式 (9) 的 $\alpha_t$ |
| $\lambda$ | 正则项权重 | |
| $\varepsilon$ | 迭代停止阈值 | |
| $\mu$ | **不保留** (主表范围内) | 弹性模型的 Lamé 系数 $\mu$ 只出现在第 4 节映射表 |
| $\Delta$ | **不保留** | Laplacian 用 $\nabla^2$; 位移增量用 $\mathbf c$ |



## 2. 主符号表

本表只覆盖本汇报主题 (FFD 一脉): 变换模型、B 样条、相似度度量、正则化、优化.   
弹性体、粘性流体、扩散、曲率、LDDMM、RBF / 薄板样条、局部仿射等模型的符号不进本表，只出现在第 4 节.   
`定位` 列: `核心` = 汇报主题必用; `扩展` = 本文件补充、论文中无对应写法.

### 2.1 图像与域

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $I_{\mathrm{f}}$ | 固定图像 | 核心 | 本文件约定 |
| $I_{\mathrm{m}}$ | 浮动图像 (被重采样) | 核心 | 本文件约定 |
| $\Omega$ | 连续图像域 | 核心 | `1999` 行 $41$ |
| $\Omega_{\mathbb Z}$ | 采样格点集 (像素索引集) | 扩展 | 本文件约定 |
| $\mathbf x$ | 连续坐标，$\mathbf x\in\Omega$ | 核心 | `1999` 行 $21$ |
| $\mathbf i$ | 格点 / 控制点索引 | 核心 | `1999` 行 $47$ |
| $T$ | 坐标映射，fixed $\to$ moving | 核心 | 本文件约定 |
| $T_\Phi$ | 由 $\Phi$ 决定的 $T$ | 核心 | 本文件约定 |
| $\mathbf u(\mathbf x)$ | 位移场，$=T(\mathbf x)-\mathbf x$ | 核心 | `2013` 行 $25$ |
| $I_{\mathrm{m}}\circ T$ | 重采样后的浮动图像 | 核心 | `2013` 行 $20$ |
| $J(\Phi)$ | 目标函数 | 核心 | `1999` 行 $98$ |
| $V$ | 图像域的体积 / 体积归一化常数 | 核心 | `1999` 行 $75$ |



### 2.2 变换模型

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $\Theta$ | 全局 (刚性 / 仿射) 变换参数 | 核心 | `1999` 行 $98$ |
| $W_{\Theta}(\mathbf x)$ | 全局变换的坐标映射 | 核心 | `1999` 行 $32$ 式 (2) |
| $T_{\mathrm{glob}},T_{\mathrm{loc}}$ | 全局 / 局部两部分变换 | 核心 | `1999` 行 $24$ |
| $\phi_{\mathbf i}$ | 控制网格锚点 (固定规则格点) | 核心 | `1999` 行 $41$ 的 $\phi$ (含义已改) |
| $\mathbf c_{\mathbf i}$ | 控制点位移 (自由度) | 核心 | `2013` 行 $251$ 的 $\mathbf d$ |
| $\Phi$ | 控制点位移集合 $\{\mathbf c_{\mathbf i}\}$ | 核心 | `1999` 行 $98$ |
| $I_\Phi$ | 控制点指数集 (含外圈) | 扩展 | 本文件约定 |
| $I_\Phi^{\mathrm{int}}$ | 内部控制点指数集 | 扩展 | 本文件约定 |
| $\mathbf h$ | 控制网格格宽 | 核心 | `2003` 行 $99$ 的 $\mathbf h$ |
| $\mathbf m$ | 控制网格规模 (每维控制点个数) | 扩展 | 本文件约定 |
| $\mathbf o$ | 网格原点偏移 | 扩展 | 本文件约定 |
| $W_{\mathrm{FFD}}$ | FFD 局部变换的坐标映射 | 核心 | 本文件约定 |
| $l$ | 多分辨率层数; 层级上标 | 核心 | `1999` 行 $57$ 的 $L$; `2001` 行 $35$ 的 $H$ |
| $\Phi^l$ | 第 $l$ 层的控制点集 | 核心 | `1999` 行 $57$ |



### 2.3 B 样条基

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $B_l(t)$ | 三次均匀 B 样条基函数，$l=0,1,2,3$ | 核心 | `1999` 行 $50$ |
| $u_r$ | 第 $r$ 维单元内归一化坐标，$u_r\in[0,1)$ | 核心 | `1999` 行 $47$ 的 $u,v,w$ |
| $\mathbf i$ | $\mathbf x$ 所在单元的左下 (前) 控制点索引 | 核心 | `1999` 行 $47$ |
| $4^d$ | 单点支撑的控制点数 | 核心 | 由 $2.3$ 推出，见第 3 节 |

三次均匀 B 样条的四个基函数 (与 `1999` 行 $50$、作业 `ffd_backward.py` 的 `beta` 一致):

$$
B_0(t)=\frac{(1-t)^3}{6},\quad B_1(t)=\frac{3t^3-6t^2+4}{6},\quad B_2(t)=\frac{-3t^3+3t^2+3t+1}{6},\quad B_3(t)=\frac{t^3}{6}
$$
它们满足 $\sum_l B_l(t)=1$ 对一切 $t$ 成立.  
这正是 FFD 能精确表示刚性平移 (而非近似) 的原因.



### 2.4 相似度度量

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $\mathcal S$ | 泛相似度函数 | 核心 | `1999` 行 $82$ 的 $\mathcal C_{\mathrm{similarity}}$ |
| $\mathcal S_{\mathrm{SSD}}$ | 平方差之和 (代码中按像素数归一化) | 核心 | `1999` 行 $124$ |
| $\mathcal S_{\mathrm{CC}}$ | 相关系数 | 核心 | `1999` 行 $130$ |
| $\mathrm{MI}$ | 互信息 | 核心 | `1999` 行 $82$ |
| $\mathrm{NMI}$ | 归一化互信息 | 核心 | `1999` 行 $88$ |
| $H(\cdot)$ | 边缘熵 | 核心 | `1999` 行 $82$ |
| $H(\cdot,\cdot)$ | 联合熵 (由联合直方图算) | 核心 | `1999` 行 $82$ |
| $p(\cdot),p(\cdot,\cdot)$ | 边缘 / 联合概率分布 | 核心 | 博士论文 行 $140$ |
| $\overline{I}$ | 图像的平均灰度 | 核心 | `1999` 行 $133$ |

两幅图像之间的互信息与归一化互信息 (图像实参一律写成 $I_{\mathrm{f}}$ 与 $I_{\mathrm{m}}\circ T$):

$$
\mathrm{MI}\big(I_{\mathrm{f}},I_{\mathrm{m}}\circ T\big) = H(I_{\mathrm{f}})+H(I_{\mathrm{m}}\circ T)-H\big(I_{\mathrm{f}},I_{\mathrm{m}}\circ T\big)\\
\mathrm{NMI}\big(I_{\mathrm{f}},I_{\mathrm{m}}\circ T\big) = \frac{H(I_{\mathrm{f}})+H(I_{\mathrm{m}}\circ T)}{H\big(I_{\mathrm{f}},I_{\mathrm{m}}\circ T\big)}
$$
$\mathrm{MI}$ 越大越对齐，故进入目标函数时取负号;   
$\mathrm{NMI}$ 取倒式方向——`1999` 式 (7) 把它定义为比值本身并最大化，  
本文件保留该方向，在目标函数里取负.



### 2.5 正则化

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $\mathcal R_{\mathrm{bend}}(T)$ | 弯曲能 (bending energy) | 核心 | `1999` 行 $68$ |
| $\mathcal R_{\mathrm{soft}}(T)$ | 软约束惩罚项 (非微分同胚惩罚) | 核心 | `2006` 行 $40$ |
| $\gamma$ | 软约束的 Jacobian 行列式阈值 | 核心 | `2006` 行 $40$ |
| $\lambda$ | 正则项权重 | 核心 | `1999` 行 $98$ |
| $\mathbf J_T$ | Jacobian 矩阵 | 核心 | `2000` 行 $85$ |
| $\det\mathbf J_T$ | Jacobian 行列式 | 核心 | `2006` 行 $43$ (原文只写 $\lvert J\rvert$) |
| $\delta_{\mathbf c}$ | 控制点位移界，$\max_{\mathbf i\in I_\Phi^{\mathrm{int}}}\lVert\mathbf c_{\mathbf i}\rVert_\infty$ | 核心 | `2006` 行 $55$ |
| $\kappa_d$ | 单射性常数 (统一记号) | 核心 | 见第 3 节 |

弯曲能写成对 $\Omega$ 的体积分 ($1999$ 式 (5)).   
注意 $T(\mathbf x)=\mathbf x+\mathbf u(\mathbf x)$ 中 $\mathbf x$ 是线性的，故二阶导数满足 $\partial^2 T=\partial^2\mathbf u$，两者可互换:
$$
\mathcal R_{\mathrm{bend}}(T) = \frac{1}{V}\int_\Omega \Bigg[\sum_{r=1}^{d}\Big(\frac{\partial^2 T}{\partial x_r^2}\Big)^2 + 2\sum_{r<s}\Big(\frac{\partial^2 T}{\partial x_r\partial x_s}\Big)^2\Bigg]\,\mathrm d\mathbf x
$$
该式在 $d=3$ 时展开即 `1999` 式 (5):   
三个纯二阶项 + 三个交叉项 (各带系数 $2$)，共 $2d+\binom{d}{2}=9$ 项.   
另注意 $1999$ 原文把交叉项的分母写成 $\partial xy$、$\partial xz$、$\partial yz$，规范写法应为 $\partial x\partial y$ 等.

弯曲能对任意仿射变换为零，故它只惩罚非仿射部分.  
这条性质是 `1999` 分两阶段优化 (先全局后局部) 的依据，也是实现上必须只在内部控制点上求和的原因.



### 2.6 优化

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $J(\Phi)$ | 目标函数 | 核心 | `1999` 行 $98$ |
| $\nabla_\Phi J$ | 目标函数对参数的梯度 | 核心 | `1999` 行 $106$ |
| $\alpha$ | 步长 (增益) | 核心 | `2013` 行 $616$ 的 $\alpha_t$ |
| $\varepsilon$ | 停止阈值 | 核心 | `1999` 行 $106$; `2003` 行 $309$ |
| $\mathcal M$ | 泛匹配准则 (优化器所 minimize 的量) | 核心 | `2013` 行 $20$ |
| $\mathcal R$ | 泛正则项 (优化器所 minimize 的量) | 核心 | `2013` 行 $20$ |
| $\Phi^{l+1}$ | 细化后的下一层控制点集 | 核心 | `1999` 行 $107$ |

一般的连续优化迭代写成 ($2013$ 式 (9) 的修正式，步长符号改为 $\alpha$):

$$
\Phi_{t+1} = \Phi_t + \alpha_t\,\mathbf g_t(\Phi_t)
$$
其中 $t$ 是迭代序号 ($2013$ 原文也写作 $t$，但该文的 $t$ 同时用作 LDDMM 的流参数 $t\in[0,1]$，本文件不用后一含义).   
`1999` 的梯度下降取 $\mathbf g_t=\nabla_\Phi J/\lVert\nabla_\Phi J\rVert$，即归一化梯度方向，并取固定步长 $\mu$; 本文件把该步长记作 $\alpha$.



## 3. 维度特化表

第 1 节的约定以一般 $d$ 维写就; 涉及 $2$D 与 $3$D 差异的量集中列在此处，以免公式里到处带 $d$ 的括注.

| 量 | $d=2$ | $d=3$ |
|---|---|---|
| 坐标 | $\mathbf x=(x,y)$ | $\mathbf x=(x,y,z)$ |
| 控制点索引 | $\mathbf i=(i,j)$ | $\mathbf i=(i,j,k)$ |
| 单点 B 样条支撑 | $4^2=16$ 个控制点 | $4^3=64$ 个控制点 |
| 弯曲能项数 | $2d+\binom{d}{2}=5$ | $2d+\binom{d}{2}=9$ |
| 位移分量数 | $2$ | $3$ |
| 逐轴位移界 | $\lVert\mathbf c_{\mathbf i}\rVert_\infty<\kappa_2^{-1}h$ | $\lVert\mathbf c_{\mathbf i}\rVert_\infty<\kappa_3^{-1}h$ |
| 球形位移界 | $\lVert\mathbf c_{\mathbf i}\rVert_2<\varkappa_2^{-1}h$ | $\lVert\mathbf c_{\mathbf i}\rVert_2<\varkappa_3^{-1}h$ |
| 刚性变换自由度 | $3$ | $6$ |
| 相似变换自由度 | $4$ | $7$ |
| 仿射变换自由度 | $6$ | $12$ |

### 3.1 单射性常数

`2000 Choi` 给出两组常数，分别对应逐轴界与球形界.   
本文件给出统一记号 $\kappa_d$，与该论文原符号的对应如下.

| 统一记号 | 含义 | `2000` 原符号 | 数值 |
|---|---|---|---|
| $\kappa_2$ | $2$D 逐轴界的常数 | $K_2$ | $\approx 2.046392675$ |
| $\kappa_3$ | $3$D 逐轴界的常数 | $K_3$ | $\approx 2.479472335$ |
| $\varkappa_2$ | $2$D 球形界的常数 | $A_2$ | $\sqrt{(3/2)^2+(K_2-3/2)^2}$ |
| $\varkappa_3$ | $3$D 球形界的常数 | $A_3$ | $\sqrt{(3/2)^2+(K_2-3/2)^2+(K_3-K_2)^2}$ |

**三条必须注意的换算规则.**

1. **单位.**   
   $2000$ 的推导假设控制点排在单位格距的格点上 ($2006$ 行 $55$ 明确写出这条 "without loss of generality").   
   因此 $\kappa_d^{-1}$ 的单位是格宽，不是毫米、也不是像素. 换算成物理长度必须乘 $h$.   
   例: `2006` 行 $59$ 的 "$K\approx2.48$，位移上界约 $0.40$" 就是 $\kappa_3^{-1}\approx0.4033$ 个格宽;   
   格宽 $20$ mm 时最大位移约 $8$ mm，格宽 $2.5$ mm 时约 $1$ mm.
2. **幂次不同.**   
   逐轴界与球形界不是同量级的数: $\kappa_2^{-1}\approx0.4887$，而 $\varkappa_2^{-2}\approx0.3924$.   
   前者界的是 $\max\lvert\Delta x\rvert$ 的和，后者界的是平方和.   
   把 $0.4887$ 与 $0.3924$ 直接比较是错的.
3. **常数是数值算出来的.**   
   $\kappa_2,\kappa_3$ 由 $2000$ 在间距 $10^{-10}$ 的网格上求 $g_2,g_3$ 的极大值得到，属数值结果而非解析式.   
   引用时保留原文精度，不要自行舍入成 $2.05$ / $2.48$ 后再参与推导.



## 4. 逐论文映射表

每篇论文一节.   
`关系` 列取值四种:

| 取值 | 含义 |
|---|---|
| `=` | 字面等价 (同一对象，同向同形) |
| `逆` | 需取逆 (方向相反) |
| `换名` | 同一对象，仅符号不同 |
| `仅该论文` | 该论文特有，主表无对应 |

> 凡 `关系` 为 `逆` 的行，在正文引用该论文公式时**必须**改写方向.

### 4.1 `1999` Rueckert: Nonrigid Registration Using Free-Form Deformations

来源: `materials/reference/1999_Rueckert_Nonrigid_Registration_Using_Free-Form_Deformations_Application_to_Breast_MR_Images.md`

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $I(x,y,z,t)$ | 动态 (增强后) 图像序列，即浮动图像 | $I_{\mathrm{m}}$ | 换名 | 多一个时间参数 $t$ |
| $I(x',y',z',t_0)$ | 增强前参考图像，即固定图像 | $I_{\mathrm{f}}$ | 换名 | 该文行 $21$ 把方向说成 moving $\to$ reference |
| $\mathbf T$ | 总变换，行 $21$ 声明为 moving $\to$ reference | $T^{-1}$ | **逆** | 同时被用作图像算子 $\mathbf T(I)$ (式 $8$–$10$)，而全文从未定义该算子 |
| $\mathbf T_{\mathrm{global}}$ | 全局 (仿射) 部分 | $W_{\Theta}$ | 逆 + 换名 | |
| $\mathbf T_{\mathrm{local}}$ | 局部 FFD 部分 | $W_{\mathrm{FFD}}^{-1}$ | **逆** | 行 $44$ 的求和对象是控制点**位置**，与行 $32$ 的绝对仿射映射相加，只有当作位移才量纲自洽 |
| $\theta_{11}\dots\theta_{34}$ | $12$ 个仿射自由度 | $\Theta$ | 换名 | |
| $\Omega$ | 图像域 $\{0\le x<X,\dots\}$ | $\Omega$ | = | |
| $n_x\times n_y\times n_z$ | 行 $41$ 说是控制点**个数**; 行 $47$ 却当**除数/格宽**用 | $\mathbf m$ 与 $\mathbf h$ | 换名 | **同一符号两种含义，且行 $41$ 的格宽符号 $\delta$ 被 OCR 丢弃**. 该文的 $n_x$ 在行 $47$ 处对应本文件的 $h$ |
| $\phi_{i,j,k}$ | 控制点 | $\phi_{\mathbf i}+\mathbf c_{\mathbf i}$ | 换名 | 该文当绝对位置; 本文件拆成固定锚点与位移，故 $\phi^{\text{1999}}=\phi+\mathbf c$ |
| $B_l(u)$ | 三次 B 样条基 | $B_l(u_r)$ | = | |
| $u,v,w$ | 单元内归一化坐标 | $u_1,u_2,u_3$ | 换名 | |
| $i,j,k$ | 所在单元的控制点索引 | $\mathbf i$ | = | 该文的 $\lfloor x/n_x\rfloor-1$ 与本文件的 $0$ 基、外扩网格须按 $1.1$/$1.4$ 节换算 |
| $\Phi^1,\dots,\Phi^L$ | 各层控制点网格 | $\Phi^1,\dots,\Phi^l$ | 换名 | 层数符号由 $L$ 改记 $l$ |
| $L$ | 分辨率层数 | $l$ | 换名 | 改记以免与 Laplacian 之类相混 |
| $\mathcal C_{\mathrm{smooth}}$ | 光滑项 = $3$D 弯曲能 | $\mathcal R_{\mathrm{bend}}$ | 换名 | |
| $V$ | 图像域体积 (归一化常数) | $V$ | = | |
| $\mathcal C_{\mathrm{similarity}}(A,B)$ | 相似度函数，$A,B$ 为被比较的两幅图像 | $\mathcal S(I_{\mathrm{f}},I_{\mathrm{m}}\circ T)$ | 换名 | 该文**从未说明** $A$ 与 $B$ 谁是参考; 按行 $98$ 的实参顺序推 $A$ = 参考 |
| $A,B$ | 被比较的两幅图像 | $I_{\mathrm{f}},I_{\mathrm{m}}\circ T$ | 换名 | 本文件不用 $A,B$ 作图像 (见 $1.6$ 节) |
| $H(A),H(B),H(A,B)$ | 边缘熵、联合熵 | $H$ | = | |
| $\mathcal C(\Theta,\Phi)$ | 目标函数 | $J(\Phi)$ | 换名 | 本文件的 $J$ 把 $\Theta$ 一并纳入 $\Phi$ 或视为已初始化 |
| $\lambda$ | 光滑项权重 ($\lambda=0.01$) | $\lambda$ | = | |
| $\nabla C$ | 目标函数对 FFD 参数的梯度 | $\nabla_\Phi J$ | 换名 | |
| $\mu$ | 梯度下降步长 | $\alpha$ | 换名 | **跨论文陷阱**: 同一字母在 `2013` 是 Lamé 第一系数 |
| $\epsilon$ | 停止阈值 | $\varepsilon$ | 换名 | |
| SSD | 行 $124$ 名为 "平方差之和"，实际写了**开方**，即均方根 | $\mathcal S_{\mathrm{SSD}}$ | 换名 | 该文式 (9) 与名字不符; 本文件按代码实现取均方 (无开方) |
| CC | 相关系数 | $\mathcal S_{\mathrm{CC}}$ | 换名 | |
| $n$ | 重叠区体素数 (SSD 归一化) | $\lvert\Omega_{\mathbb Z}\rvert$ | 换名 | 本文件把 $n$ 不保留给计数 |
| $\overline{I}(t_0),\overline{I}(t)$ | 平均灰度 | $\overline{I}$ | = | 该文把 $\mathbf T$ 作用在平均灰度上 ($\mathbf T(\overline{I}(t))$)，这是额外的记号滥用 |

### 4.2 `2000` Choi: Injectivity Conditions of 2D and 3D Uniform Cubic B-Spline Functions

来源: `materials/reference/2000_Choi_Injectivity_Conditions_of_2D_and_3D_Uniform_Cubic_B-Spline_Functions.md`

该文是**纯几何论文**: 没有图像、没有变换、没有相似度度量、没有正则项、没有优化步骤. 故主表里它**一个符号都不贡献**; 它贡献的是单射性条件与常数 (第 3 节) 以及下列换算.

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $F_2,F_3$ | $2$D / $3$D 均匀三次 B 样条**函数** | 由 $T$ 的 B 样条参数化表示 | 换名 | |
| $f_2,f_3$ | 该函数的一个**单元** (patch) | 单元上的 $T$ 限制 | 换名 | |
| $u,v$ / $u,v,w$ | 单元内参数，$0\le u,v,w\le1$ | $u_1,\dots,u_d$ | 换名 | **注意反向**: 该文 $u,v$ 是参数空间、$x,y$ 是像空间，与所有配准论文的习惯相反 |
| $(x,y)$ / $(x,y,z)$ | B 样条函数输出的像空间坐标 | $\mathbf x$ | 换名 | |
| $\phi_{ij}$ / $\phi_{ijk}$ | 单元的控制点 | $\phi_{\mathbf i}+\mathbf c_{\mathbf i}$ | 换名 | 与 `1999` 同样，该文是绝对位置 |
| $\phi^0_{ij}=(i-1,j-1)$ | 规范 (恒等) 控制点位置 | $\phi_{\mathbf i}$ (取 $\mathbf o=\mathbf 0,\mathbf h=\mathbf 1$) | 换名 | **该文是 $1$ 基索引**，换算须减常数偏移 (见 $1.1$ 节) |
| $\Delta\phi_{ij}$ / $\Delta\phi_{ijk}$ | 控制点相对规范位置的位移 | $\mathbf c_{\mathbf i}$ | **换名 (等价)** | 这是该文与本文件控制点记号的桥梁 |
| $\mathbf J(f_2),\mathbf J(f_3)$ | 单元映射的 Jacobian **矩阵** | $\mathbf J_T$ | 换名 | |
| $\mathbf r_1,\mathbf r_2(,\mathbf r_3)$ | Jacobian 矩阵的行向量 | $\mathbf J_T$ 的行 | 换名 | 用于把局部单射化为 "行向量线性无关" |
| $D^u_{ij},D^v_{ij}$ | 求导后的基函数乘积 | 基函数的偏导 | 换名 | |
| $\Omega_2,\Omega_3$ | 参数域 $\{0\le u,v(,w)\le1\}$ | **不是**图像域 $\Omega$ | 仅该论文 | 与其混淆会得出错误的积分域 |
| $S_2(\mathbf c,\delta)$ / $S_3$ | 位移有界时可取到的 Jacobian 行向量区域 | 无 | 仅该论文 | |
| $BS,BD,BP,BC$ | $2$D 的矩形 / 旋转方形 / 多边形 / 圆形包围区域 | 无 | 仅该论文 | |
| $BTS,BTD,BTX,BTY,BTZ,BTO,BTP,BSP$ | $3$D 的各类包围区域 | 无 | 仅该论文 | |
| $\delta$ | 控制点位移**界** ($\lvert\delta_{ij}\rvert\le\delta$) | $\delta_{\mathbf c}$ | 换名 | **该文 $\delta$ 不是格宽**; 与 `1999` 被丢弃的格宽符号同名，极易相混 |
| $\delta_x,\delta_y(,\delta_z)$ | 逐轴位移最大值 $\max\lvert\Delta x_{ij}\rvert$ 等 | $\delta_{\mathbf c}$ 的分量 | 换名 | 本文件不用 "$\delta$ + 轴" 写法，见 $1.6$ 节 |
| $\kappa_2,\kappa_3$ | 逐轴界常数 | $\kappa_d$ | = | 数值见第 3 节 |
| $\varkappa_2,\varkappa_3$ | 球形界常数 | $\varkappa_d$ | = | 数值见第 3 节 |
| $g_2,g_3$ | 极大化以求常数的辅助函数 | 无 | 仅该论文 | |
| $M_2,M_3$ | 把控制点规范化的仿射变换 | 无 | 仅该论文 | |
| $\phi'_{ij},\Delta\phi'_{ij},\delta'_x,\dots$ | 规范化后的位置 / 位移 / 逐轴最大值 | 无 | 仅该论文 | |

### 4.3 `2001` Schnabel: A Generic Framework ... Non-uniform Multi-level FFDs

来源: `materials/reference/2001_Schnabel_A_Generic_Framework_{\mathrm{f}}or Non-rigid_Registration_Based_on_Non-uniform_Multi-level_Free-Form_Deformations.md`

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $\mathbf T(x,y,z)$ | 总变换 | $T^{-1}$ | **逆** | 全文**未声明方向**，亦未提插值/重采样约定 |
| $\mathbf T_{\mathrm{global}}$ | 全局部分 | $W_{\Theta}$ | 逆 + 换名 | |
| $\mathbf T_{\mathrm{local}}$ | 局部 FFD 部分 | $W_{\mathrm{FFD}}^{-1}$ | **逆** | |
| $\mathcal C$ | 目标函数 | $J(\Phi)$ | 换名 | |
| $\mathcal C_{\mathrm{similarity}}(\mathcal I_A,\mathbf T(\mathcal I_B))$ | 相似度项 | $\mathcal S(I_{\mathrm{f}},I_{\mathrm{m}}\circ T)$ | 逆 + 换名 | 该文把 $\mathbf T$ 作用在**图像**上，与式 (1) 作用于坐标矛盾 |
| $\mathcal I_A,\mathcal I_B$ | 图像对 | $I_{\mathrm{f}},I_{\mathrm{m}}$ | 换名 | **该文从未说明谁是参考**; 按式 (2) 的实参顺序推 $\mathcal I_A$ = 参考 |
| $\mathcal C_{\mathrm{deformation}}(\mathbf T)$ | 形变代价 = $3$D 薄板弯曲能 | $\mathcal R_{\mathrm{bend}}$ | 换名 | |
| $\lambda$ | 形变代价权重 (该文取 $0$) | $\lambda$ | = | 该文论证可以取 $\lambda=0$ |
| $\Phi^1,\dots,\Phi^H$ | 各层控制点网格 | $\Phi^1,\dots,\Phi^l$ | 换名 | |
| $H$ | 多分辨率**层数** | $l$ | **换名 (必须)** | **该文的 $H$ 同时又是 Shannon 熵** (行 $71$)，同一符号两义; 本文件把层数改记 $l$、熵保留 $H$ |
| $\mathbf T^h_{\mathrm{local}}$ | 第 $h$ 层的局部变换 | 第 $l$ 层的 $W_{\mathrm{FFD}}$ | 换名 | 该文的多分辨率是**求和** ($\sum_h$)，`2006` 是**复合** ($\circ$)，两者不可混用 |
| $\phi_{i,j,k}$ | 控制点 | $\phi_{\mathbf i}+\mathbf c_{\mathbf i}$ | 换名 | |
| $\Phi_{i,j,k}$ | 控制点的**局部 B 样条支撑域** | 无 (本文件用 $I_\Phi$ 表示指数集) | 仅该论文 | **该文的 $\Phi$ 不是参数集合**，与 `1999` 的 $\Phi$ 含义不同 |
| $\mathcal S(\phi_{i,j,k})$ | 控制点状态 $\in\{$active，passive$\}$ | 无 | 仅该论文 | 非均匀性靠冻结部分控制点实现，**不是** NURBS 式结点向量 |
| $\mathcal M$ / $M$ | 判定状态的局部统计量 (多态) | 无 | 仅该论文 | 该文同一字母有时花体有时正体 |
| $\epsilon$ | 状态判定阈值 | $\varepsilon$ | 换名 | |
| $H=-\sum p(a)\log p(a)$ | Shannon-Wiener 熵 (参考图像测度) | $H$ | = | 与层数 $H$ 撞车，见上 |
| $\sigma$ | 局部灰度方差 (参考图像测度) | 无 | 仅该论文 | |

### 4.4 `2003` Kybic: Fast Parametric Elastic Image Registration

来源: `materials/reference/2003_Kybic_Fast_Parametric_Elastic_Image_Registration.md`

这是七篇里**方向最清楚**的一篇，与本文件约定一致. 标题里的 "elastic" **不代表** Lamé 常数弹性正则化 — 该文的模型是参数化 B 样条，正则化只有虚拟弹簧，全文无 $\mu,\lambda$ 弹性系数.

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $f_r(\mathbf i)$ | 参考图像，离散 | $I_{\mathrm{f}}$ | 换名 | |
| $f_t(\mathbf i)$ | 测试图像，离散 | $I_{\mathrm{m}}$ | 换名 | 行 $33$ 与行 $43$ 对 "谁是谁的形变版本" 表述矛盾 |
| $f_t^c(\mathbf x)$ | 测试图像的连续 (B 样条插值) 版本 | $I_{\mathrm{m}}$ | 换名 | |
| $f_w(\mathbf x)=f_t^c(\mathbf g(\mathbf x))$ | 重采样后的测试图像 | $I_{\mathrm{m}}\circ T$ | = | |
| $\mathbf g(\mathbf x)$ | 待求的对应 (形变) 函数，参考 $\to$ 测试 | $T$ | **=** | 与本文件方向一致，是全库唯一 |
| $\mathbf i\in I$ | 离散像素坐标，与像素坐标集合 | $\mathbf i\in\Omega_{\mathbb Z}$ | 换名 | **该文的 $I$ 一符四义**: 坐标集合、$\lVert I\rVert$ 基数、$I_b$ 图像系数索引集、$I_c$ 形变系数索引集 |
| $\lVert I\rVert$ | 像素数 (准则归一化) | $\lvert\Omega_{\mathbb Z}\rvert$ | 换名 | 行 $40$ 与 $191$ 的范数记号写法不一致 |
| $N$ | 数据维数 | $d$ | 换名 | 本文件不用 $N$ 表示维数 |
| $G$ | 容许形变函数的空间 | 无 | 仅该论文 | |
| $E(\mathbf g)$ | 待最小化的准则 | $J(\Phi)$ | 换名 | |
| $e_{\mathbf i}$ | 逐像素灰度差 | 无 | 仅该论文 | |
| $b_{\mathbf i}$ | 插值测试图像的 B 样条系数 | 无 | 仅该论文 | **$b$ 是图像系数，与形变参数 $\mathbf c$ 是两套** |
| $\beta_n$ | 图像模型的 B 样条张量积 | $B_l$ | 换名 | 该文的 $n$ 是**次数**; 与博士论文的 $\beta^{(3)}$ 同一族 |
| $\mathbf c_{\mathbf j}$ | 形变参数 (形变的 B 样条系数) | $\mathbf c_{\mathbf i}$ / $\Phi$ | 换名 | |
| $\varphi_{\mathbf j}(\mathbf x)$ | 形变模型的基函数 | $B$ 张量积 | 换名 | |
| $n_{\mathrm{m}}$ | 形变样条的次数 | 无 | 仅该论文 | 次数记号，与网格规模无关 |
| $\mathbf h$ | **结间距** (knot spacing) | $\mathbf h$ | **=** | 本文件的格宽符号沿用此篇; 该文行 $102$ 的定义句符号被 OCR 丢弃 |
| $N_{pix},N_{cnt},N_{tot}$ | 求值点数 / 单点基函数数 / 参数总数 | 无 | 仅该论文 | |
| $\mathbf c^{(i)},\Delta\mathbf c^{(i)}$ | 第 $i$ 次迭代的参数估计与更新量 | $\Phi_t$ | 换名 | |
| $\nabla_{\mathbf c}E,\nabla^2_{\mathbf c}E$ | 准则的梯度与 Hessian | $\nabla_\Phi J$ | 换名 | |
| $\mu$ | 梯度下降步长 | $\alpha$ | 换名 | |
| $\mu_{\mathrm{f}},\mu_{\mathrm{f}}'$ | 步长的放大 / 缩小因子 | 无 | 仅该论文 | |
| $\mu^*$ | 二次模型估计的最优步长 | 无 | 仅该论文 | |
| $\alpha$ | 二次模型中的曲率系数 | 无 | 仅该论文 | **该文的 $\alpha$ 不是步长**; 本文件把步长统一记 $\alpha$，与此相反 |
| $\alpha_i$ | 第 $i$ 根虚拟弹簧的刚度 | 无 | 仅该论文 | $E_s=\sum_i\alpha_i\lVert\mathbf g(\mathbf x_i)-\mathbf z_i\rVert^2$ |
| $E_s,E_c=E+E_s$ | 弹簧能量与增广准则 | 无 | 仅该论文 | 半自动 (地标) 配准用 |
| $\mathbf x_i,\mathbf z_i$ | 地标在参考 / 测试图像中的位置 | 无 | 仅该论文 | 该文的 $\mathbf x$ 兼作坐标与试探步，又作地标 |
| $n_c$ | 参数网格规模 | $\mathbf m$ | 换名 | |
| $\varepsilon$ | 停止阈值 | $\varepsilon$ | = | |
| $\varpi$ | 变形恢复误差 (warping index) | 无 | 仅该论文 | 评价指标，非优化目标 |
| $\mathbf g^*$ | 真实 (ground-truth) 形变 | 无 | 仅该论文 | |
| $r$ | 随机形变的 Sobolev 光滑指数 | 无 | 仅该论文 | 与 $\alpha=r-0.5$ 中的 $\alpha$ 又是第三义 |

### 4.5 `2006` Rueckert: Diffeomorphic Registration Using B-Splines

来源: `materials/reference/2006_Rueckert_Diffeomorphic_Registration_Using_B-Splines.md`

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $\mathbf T(\mathbf x)$ | FFD 变换 | $T^{-1}$ | **逆** | 全文**未声明方向**; 且式 (1) **漏了恒等项** $\mathbf x+$，故其 $\mathbf T$ 实际只是位移和 |
| $\mathbf c_{i+l,j+m,k+n}$ | 控制点 | $\phi_{\mathbf i}+\mathbf c_{\mathbf i}$ | 换名 | 该文符号含糊于 "位置" 与 "位移" 之间 |
| $B_l(u),B_{\mathrm{m}}(v),B_n(w)$ | 三次 B 样条基 | $B_l$ | = | |
| $i,j,k$ / $u,v,w$ | 所在单元索引 / 单元内坐标 | $\mathbf i$ / $u_r$ | = | **两者在该文中均未定义**，需由 `1999` 行 $47$ 导入 |
| $\mathbf T_i(x,y,z)$ | 多分辨率中第 $i$ 个单层 FFD | 第 $l$ 层 $W_{\mathrm{FFD}}$ | 逆 + 换名 | 该文式 (2) 是**求和**; 式 (4) 是**复合**，两者共用字母 $\mathbf T$ |
| $\mathbf T_n\circ\cdots\circ\mathbf T_1$ | 微分同胚的复合变换 | $T$ (复合形式) | 逆 | 该文自称与多分辨率 FFD 的区别 "fundamental"; 复合次序为 $T_n$ 最外层 |
| $\mathcal P$ | 非微分同胚软约束惩罚 | $\mathcal R_{\mathrm{soft}}$ | 换名 | 式 (3) 定义域只在 $\lvert J\rvert\le\gamma$ 分支，且**无负号前的常数项** |
| $\gamma$ | Jacobian 行列式阈值 ($\gamma=0.3$) | $\gamma$ | = | 该文只对 $\lambda$ 做了敏感性分析，未做 $\gamma$ |
| $\lvert J(x,y,z)\rvert$ | **Jacobian 行列式** | $\det\mathbf J_T$ | 换名 | **该文明确说明 $\lvert J\rvert$ 是行列式**，而 $J$ 通常是 Jacobian 矩阵; `2013` 行 $72$ 专门警告过这两者常被混用. 本文件强制写 $\det$ |
| $\mathcal C$ | 目标函数 | $J(\Phi)$ | 换名 | 该式在原文中**未编号** |
| $\mathcal I$ | 相似度项 (= 归一化互信息) | $\mathcal S$ | 换名 | 该文用 $\mathcal I$ 表示**标量相似度值**，而 $I$ 在文献中多指图像 |
| $\lambda$ | 相似度与惩罚的权重 ($\lambda=0.01$) | $\lambda$ | = | |
| $\Delta\mathbf c_{i,j,k}$ | 控制点位移 | $\mathbf c_{\mathbf i}$ (的差) | 换名 | |
| $\delta_x,\delta_y,\delta_z$ | 逐轴位移最大值 | $\delta_{\mathbf c}$ 的分量 | 换名 | |
| $K$ | 单射性常数 ($K\approx2.48$)，界为 $1/K$ | $\kappa_3$ | 换名 | **该文只搬了 $3$D 常数**，`2000` 的 $2$D 常数 $K_2$ 未出现; $1/2.4795=0.4033$ 被写作 "约 $0.40$" |
| $SI_{\mathrm{m}}$ | 第 $m$ 个解剖结构的相似度指数 | 无 | 仅该论文 | 评价指标 |
| $\mathcal S_a^m,\mathcal S_b^m$ | 两套分割标签 | 无 | 仅该论文 | 与相似度函数 $\mathcal S$ 撞名 |
| $n(\cdot)$ | 标签集体素数 | 无 | 仅该论文 | |

### 4.6 `2013` Sotiras，Davatzikos & Paragios: Deformable Medical Image Registration: A Survey

来源: `materials/reference/2013_Paragios_Deformable_Medical_Image_Registration_A_Survey.md` (正文为行 $1$–$738$)

> **该文件的 OCR 大量丢失行内公式符号**，因此下表中若干 "该论文符号" 是从式 (1) 与上下文**反推**的. 空白不等于原文没有符号.

该文**唯一给出 forward / backward 取舍论证** (行 $47$–$51$)，是判断其他论文方向问题的权威依据; 但其自身记号**故意不统一** (行 $619$ 明说为了减少记号冗余)，且其 $T$ 是**图像**而非变换.

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $S$ | 源图像 (source / moving) | $I_{\mathrm{m}}$ | 换名 | 原文该符号被 OCR 丢弃 |
| $T$ | **目标图像** (target / fixed) | $I_{\mathrm{f}}$ | **换名 (最危险)** | **同一字母在 `1999`/`2001`/`2006`/博士论文中都是变换**; 照抄必错 |
| $\Omega$ | 两幅图像共同的域 | $\Omega$ | = | 原文该符号被 OCR 丢弃 |
| $W$ | 联系两幅图像的变换 | $T$ | 换名 | 该文方向: target $\to$ source，即 backward，与本文件**一致** |
| $W(\mathbf x)=\mathbf x+\mathbf u(\mathbf x)$ | 恒等 + 位移 | $T=\mathbf x+\mathbf u$ | = | |
| $\mathbf u(\mathbf x)$ | 位移场 | $\mathbf u$ | = | 在 §II-B3 又兼指 FFD 的位移场 |
| $\mathcal M(T,S\circ W)$ | 匹配准则 (亦称 distance measure) | $\mathcal S(I_{\mathrm{f}},I_{\mathrm{m}}\circ T)$ | 换名 | |
| $\mathcal R(W)$ | 正则项 | $\mathcal R$ | = | |
| $\mu,\lambda$ | **Lamé 第一 / 第二系数** (Navier-Cauchy) | 不进主表 | 仅该论文 | **与 `1999`/`2003` 的 $\mu$ (步长)、`1999`/`2001`/`2006` 的 $\lambda$ (权重) 正面撞车**; 因主表不含弹性模型，本文件不为它让位，仅在此登记 |
| $\mathbf F(\mathbf x)$ | 驱动力场 | 无 | 仅该论文 | |
| $\mu_{\mathrm{f}},\lambda_{\mathrm{f}}$ | 粘性系数 | 无 | 仅该论文 | |
| $\mathbf v$ | 速度场 | 无 | 仅该论文 | |
| $\Delta,\Delta^2$ | 扩散模型用 Laplacian; 曲率模型用双调和算子 | $\nabla^2$; 双调和写作 $(\nabla^2)^2$ | 换名 | **该文的 $\Delta$ 就是本文件禁用的 Laplacian 记法** ($1.6$ 节); 另有第四义: SGD 的随机扰动向量 $\boldsymbol\Delta$ (行 $660$) |
| $t$ | LDDMM 流参数 $t\in[0,1]$ **与** 迭代序号 | 仅迭代序号保留 | 换名 | **同一符号两义** |
| $\mathbf v_t,\lVert\cdot\rVert_V,V,D$ | 时变速度场 / $V$ 空间范数 / 速度场空间 / 微分算子 | 无 | 仅该论文 | |
| $\mathbf p_i,\phi(\lVert\mathbf x-\mathbf p_i\rVert),\omega_i,N$ | RBF 中心 / 核函数 / 权重 / 个数 | 无 | 仅该论文 | 该文的 $\phi$ 是 RBF 核; 与 `1999` 的控制点 $\phi$ 撞名 |
| $G=K_x\times K_y\times K_z$ | FFD 控制网格 | $I_\Phi$ 的规模 | 换名 | 与 MRF 图 $\mathcal G$ 撞名 |
| $K_x,K_y,K_z$ | 网格维数 | $\mathbf m$ | 换名 | 与地标集 $\mathcal K$ 撞名 |
| $N_x\times N_y\times N_z$ | **图像尺寸** | 图像尺寸 | 换名 | 该文行 $254$ 却拿它当**格宽除数** ($i=\lfloor x/N_x\rfloor-1$)，量纲上不成立; 本文件改用 $\mathbf h$ |
| $\mu_x,\mu_y,\mu_z$ | 单元内局部坐标 | $u_1,u_2,u_3$ | 换名 | **该文的 $\mu$ 在此又是第三义** (与 Lamé 系数同名) |
| $\mathbf d_{i+l,j+m,k+n}$ | 控制点**位移** | $\mathbf c_{\mathbf i}$ | 换名 | 与该文 Lamé 无冲突，但与本文件位移符号一致 |
| $a_i,p_i,\sigma_i,G_{a_i,\sigma_i}$ | 多仿射模型的锚点 / 重要性 / 距离参数 / Gaussian | 无 | 仅该论文 | |
| $\mathcal K=\{\kappa_1,\dots\},\Lambda=\{\lambda_1,\dots\}$ | 两组地标 | 无 | 仅该论文 | **该文的 $\lambda$ 在此是地标元素**，与 Lamé 系数、与正则权重三义 |
| $\Omega_S,\Omega_T$ | 源域与目标域 | $\Omega_{\mathrm{m}},\Omega_{\mathrm{f}}$ | 换名 | 顺序须按方向重排 |
| $A$ | 结构张量 (Harris 角点) | 无 | 仅该论文 | 与 `1999` 的 "图像 $A$" 撞名 |
| $R_\alpha(\mathbf p),\alpha$ | Rényi 熵及其阶 | 无 | 仅该论文 | $\alpha$ 在该文还是 Harris 权重、又是优化步长 |
| $\boldsymbol\theta$ | 变换参数向量 | $\Theta$ 或 $\Phi$ | 换名 | |
| $\alpha_t,\mathbf g_t(\boldsymbol\theta_t)$ | 第 $t$ 次迭代的步长与搜索方向 | $\alpha_t,\mathbf g_t$ | = | 本文件步长符号 $\alpha$ 取自此处 |
| $\beta_t$ | 共轭梯度的组合权重 | 无 | 仅该论文 | |
| $H^{-1},\hat H^{-1}$ | (近似) 逆 Hessian | 无 | 仅该论文 | |
| $J$ | 残差的 **Jacobian 矩阵** ($\hat H=2J^TJ$) | $\mathbf J_T$ | 换名 | 与 `1999` 的 $J$ (目标函数) 撞名 |
| $\zeta$ | Levenberg-Marquardt 阻尼权重 | 无 | 仅该论文 | |
| $\mathcal G=\{\mathcal V,\mathcal E\},\mathcal L,\mathcal U_p,\mathcal P_{pq},l_p^\star$ | 离散优化的 MRF 图 / 标签集 / 一元势 / 二元势 / 最优标签 | 无 | 仅该论文 | 离散化路线，与主表的连续优化并列但不进主表 |
| $\lvert J\rvert$ | Jacobian 行列式 ($>0$ 保拓扑) | $\det\mathbf J_T$ | 换名 | 该文**未给行列式任何符号**，只写了一对竖线 |

### 4.7 `庄吓海博士论文` (§3.2 配准框架)

来源: `materials/reference/庄吓海博士论文-4.2-registration-framework.md`

> 文件名写 `4.2`，实际内容是 **§3.2**. 该文方向与记号集合与本文件**最接近**，是全库第二篇可直接对齐的文献.

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $I_r$ | 参考图像 | $I_{\mathrm{f}}$ | 换名 | |
| $I_{\mathrm{f}}$ | 浮动图像 | $I_{\mathrm{m}}$ | **换名 (字母相撞)** | **该文的 $I_{\mathrm{f}}$ 是本文件的 $I_{\mathrm{m}}$**，反之亦然; 引用该文时必须逐字替换，不能沿用字母 |
| $T$ | 浮动图像的变换 | $T$ | **=** | 方向与形制均与本文件一致 (行 $122$ 用 $I_{\mathrm{f}}(T(x))$，即 gather) |
| $S(I_r,I_{\mathrm{f}},T)$ | 泛相似度函数 | $\mathcal S(I_{\mathrm{f}},I_{\mathrm{m}}\circ T)$ | 换名 | |
| $x$ | 重叠区中的采样点 | $\mathbf x$ | = | 该文正体/斜体混用 ($x$ 与 $\mathrm x$) |
| $V,\lvert V\rvert$ | 重叠区体积与其基数 | $V$ | = | |
| $S_{\mathrm{MSID}}$ | 均方差度量 | $\mathcal S_{\mathrm{SSD}}$ | 换名 | 与本文件代码实现 (均方) 一致 |
| $S_{\mathrm{CC}}$ | 相关系数度量 | $\mathcal S_{\mathrm{CC}}$ | 换名 | 该文 $a,b$ 在此是**求和哑标**，而行 $127$ 的 $a,b$ 是灰度仿射关系 $I_1\approx bI_2+a$ 的系数 — 三行内两义 |
| $\overline{I}_r,\overline{I}_{T,f}$ | 平均灰度 | $\overline{I}$ | 换名 | |
| $\mathrm{MI},\mathrm{NMI},H,p(r,f)$ | 互信息 / 归一化互信息 / 熵 / 概率分布 | $\mathrm{MI},\mathrm{NMI},H,p$ | = | |
| $S_{\mathrm{GD}},A_d,s$ | 梯度差度量 / 梯度差方差 / 尺度因子 | 无 | 仅该论文 | |
| $S_{\mathrm{NV}},\theta_x,e,\varepsilon$ | 法向量相似度 / 夹角 / 余弦指数 / 正则常数 | 无 | 仅该论文 | 该文的 $\varepsilon$ 在此**不是**停止阈值 |
| $\phi(\mathrm x),g,h_d,H_d,o_d$ | 局部相位 / 带通滤波 / 奇对称滤波 / 频域形式 / 局部朝向 | 无 | 仅该论文 | **该文的 $\phi$ 在 §3.2.3 是局部相位**，与 §3.2.2 的控制点 $\phi$ 同字母两义 |
| $\beta^{(3)}(a)$ | 三次 B 样条核 (分段写法) | $B_l$ | 换名 | 与本文件 $B_l$ 是同一族函数，但索引含义不同: 该文索引是**核参数**，本文件索引是**基函数编号** |
| $T(\mathbf x)=\mathbf x+\sum_{ijk}\mathbf c_{ijk}\prod\beta^{(3)}((\cdot-\phi^{(\cdot)}_{ijk})/l_{(\cdot)})$ | FFD 变换 | $T=\mathbf x+\sum B\mathbf c$ | **=** | 该文把位移与控制点**分开记** ($\mathbf c$ 位移、$\phi$ 坐标)，与本文件第 $8$ 项决策一致 |
| $\mathbf c_{ijk}$ | 控制点位移 | $\mathbf c_{\mathbf i}$ | = | |
| $\phi_{ijk}$ | 控制点坐标 | $\phi_{\mathbf i}$ | = | |
| $l_x,l_y,l_z$ | 网格间距 | $\mathbf h$ | 换名 | 该文是全库**唯一无歧义**的格宽记号 |
| $G_i,V_i,n$ | 第 $i$ 个局部仿射变换 / 其作用区域 / 区域数 | 无 | 仅该论文 | 局部仿射不进主表 |
| $T=T_1\circ\cdots\circ T_N$ | 局部仿射的微分同胚复合 | 无 | 仅该论文 | 与 `2006` 式 (4) 同构 |
| $L(i),l,R(i),\nabla\mathcal C_i,r$ | 步长递减正则化方案 | 无 | 仅该论文 | 该文的 $r$ 是**优化**正则率，不是形变正则化 |
| $P_{00},P_{0n},P_{10}$ | Powell 共轭方向法的位置 | 无 | 仅该论文 | |
| DOF ($6/9/15$) | $3$D 刚性 / 相似 / 仿射的自由度 | 见第 3 节 | 换名 | 与该文正文的 $6/9/15$ 及本文件第 3 节的 $6/7/12$ **不一致**: 第 3 节按常用约定给出，引用该文具体数字时以该文为准 |



## 5. 术语中英对照表

`中文` 列是本项目**指定采用**的唯一译法. `别名与出处` 列记录材料中出现过的其他说法，以便写正文时判断某个说法是否需要改写.   
只收录会在正文反复出现的概念术语; 只出现一次的描述性词组不收.

| 英文 | 中文 (采用) | 别名与出处 |
|---|---|---|
| registration | 配准 | 注册; 通用软件译法. 本项目一律用 配准 |
| image registration | 图像配准 | |
| rigid registration | 刚性配准 | |
| affine registration | 仿射配准 | |
| non-rigid / deformable registration | 形变配准 | 非刚性配准、可变形配准、弹性配准. `1999` 标题用 nonrigid; `2013` 标题用 deformable |
| free-form deformation，FFD | 自由形变 | 自由形状变换 (笔记 $7.3.4$)、自由变形 |
| control point | 控制点 | 地标 (landmark); `1999` 行 $41$ 的 $\phi$. 两者本文件区分使用 |
| landmark | 地标 | 控制点 |
| pseudo-landmark | 伪地标 | 笔记 $7.3.2$ 用此译法 |
| control lattice / control mesh | 控制网格 | 控制点网格、控制晶格. 本文件一律用 控制网格 |
| transformation | 变换 | 映射 (mapping)、变形. 坐标层面用 变换，图像层面用 重采样 |
| coordinate map | 坐标映射 | |
| displacement field | 位移场 | 形变场 (deformation field). 两者本文件区分: 位移场指 $\mathbf u$ |
| deformation field | 形变场 | 位移场 |
| fixed image | 固定图像 | 参考图像 (reference，博士论文)、目标图像 (target，`2013`)、基准图像 |
| moving image | 浮动图像 | 源图像 (source，`2013`)、测试图像 (test，`2003`). 笔记的 源图像 属此类 |
| forward mapping | 正向映射 | 前向映射、推送 (push-forward). `2013` 行 $47$ 用 forward |
| backward mapping | 反向映射 | 逆向映射、拉回 (pull-back)、gather. `2013` 行 $47$ 用 backward. 本文件采用 backward |
| resampling | 重采样 | 重取样 |
| interpolation | 内插 | 插值. 笔记 $7.1$ 用 内插，代码与多数文献用 插值; 本文件一律用 内插 |
| similarity measure | 相似度度量 | 相似度、相似性、相似性测度、匹配准则 (`2013` 的 matching criterion) |
| matching criterion | 匹配准则 | 相似度度量 |
| squared sum of intensity differences，SSD | 灰度平方差之和 | 平方差之和. 注意 `1999` 式 (9) 名实不符 (它开了方) |
| correlation coefficient，CC | 相关系数 | 互相关系数 |
| mutual information，MI | 互信息 | |
| normalized mutual information，NMI | 归一化互信息 | 标准互信息 |
| joint histogram | 联合直方图 | |
| joint entropy | 联合熵 | |
| marginal entropy | 边缘熵 | |
| regularization | 正则化 | 规则化、规整化 |
| regularization term | 正则项 | 惩罚项、罚项 |
| penalty term | 惩罚项 | 正则项 |
| bending energy | 弯曲能 | 弯曲能量、弯曲势能. `1999` 式 (5) 处用此概念 |
| smoothness constraint | 光滑性约束 | 平滑约束 |
| thin-plate spline，TPS | 薄板样条 | 薄板样条函数 |
| radial basis function，RBF | 径向基函数 | |
| B-spline | B 样条 | B-样条、B 样条函数 |
| basis function | 基函数 | |
| knot | 结点 | 节点. 本文件用 结点 |
| knot spacing | 结间距 | 网格间距、格宽. 本文件用 格宽 ($\mathbf h$) 表示控制网格的间距 |
| support | 支撑 | 支撑域、支撑集 |
| local support | 局部支撑性 | 局部支撑 |
| local injectivity | 局部单射性 | 局部一一性 |
| injectivity | 单射性 | 一一映射 |
| folding | 折叠 | 褶皱 (笔记 $7.3.1$)、翻转. 本文件用 折叠，呼应 Jacobian 行列式为负 |
| Jacobian matrix | Jacobian 矩阵 | 雅可比矩阵. 人名按 `writing_guide.md` 保留原文 |
| Jacobian determinant | Jacobian 行列式 | 雅可比行列式. 必须与 Jacobian 矩阵区分 |
| diffeomorphism | 微分同胚 | 微分同胚映射 |
| diffeomorphic | 微分同胚的 | 保拓扑的 |
| topology preservation | 拓扑保持 | 保拓扑性 |
| multi-resolution | 多分辨率 | 多尺度、多层级 |
| multi-level | 多层级 | 多分辨率 |
| hierarchical | 分层的 | 层次化的 |
| non-uniform | 非均匀 | 非均匀的、非等距的 |
| optimization | 优化 | 最优化 |
| gradient descent | 梯度下降 | 最陡下降 |
| conjugate gradient | 共轭梯度 | |
| step size | 步长 | 步长因子、增益 |
| cost function | 代价函数 | 目标函数、能量函数、代价泛函 |
| objective function | 目标函数 | 代价函数 |
| convergence | 收敛 | |
| global transformation | 全局变换 | 整体变换 |
| local transformation | 局部变换 | |
| degrees of freedom，DOF | 自由度 | |
| hierarchical transformation model | 分层变换模型 | `1999` 摘要用语 |
| intensity | 灰度 | 强度. 医学影像语境本文件一律用 灰度 |
| voxel | 体素 | |
| pixel | 像素 | |
| image domain | 图像域 | 定义域 |
| region of interest，ROI | 感兴趣区域 | |
| ground truth | 真值 | 金标准 |
| warping index | 形变恢复误差 | `2003` 专用评价指标 |
| nearest neighbor interpolation | 最邻近内插 | 最近邻插值 |
| bilinear interpolation | 双线性内插 | 双线性插值 |
| bicubic interpolation | 双三次内插 | 双三次插值 |
| homogeneous coordinates | 齐次坐标 | |
| elastic registration | 弹性配准 | 注意与 形变配准 的混用: 狭义的弹性配准指以 Lamé 常数建立的弹性体模型 (`2013` 行 $87$)，而 `2003` 标题中的 "elastic" 并非此义 |
| viscous fluid | 粘性流体 | |
| diffusion registration | 扩散配准 | |
| curvature registration | 曲率配准 | |
| locally affine | 局部仿射 | |
| poly-affine | 多仿射 | `2013` §II-B5 |
| statistical shape model | 统计形状模型 | |
| graph cut | 图割 | |
| Markov random field，MRF | 马尔可夫随机场 | |

