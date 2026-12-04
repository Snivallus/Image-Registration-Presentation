# 图像配准符号体系

本文件是《医学影像分析与应用》配准理论文档的符号与术语规范: 规定正文采用什么符号、这些符号与 `materials/reference/` 中各篇论文的符号如何换算、术语采用哪个中文译法.  
撰写格式遵循 `materials/writing_guide.md`.

本文件的权威范围仅限于符号与术语. 正文各章的局部符号回顾表只作检索提示， 定义一律以本文件为准.

> **醒目声明.** 本文件的符号与 `materials/reference/` 中除 `2003 Kybic` 与 `庄吓海博士论文` 外的原文均不一致.  
> 正文引用原文公式时必须经本文件第 4 节的 `关系` 列转写， 不得照抄.  
> 其中标 `逆` 的行最危险: 照抄会把变换方向搞反.

---

## 1. 通用约定

### 1.1 坐标系与索引

全文采用一般 $d$ 维写法， $d=2,3$; 维度特化见本文件第 3 节.

- 图像域 $\Omega\subset\mathbb R^d$ 是连续区域; 采样格点集合记 $\Omega_{\mathbb Z}\subset\mathbb Z^d$, 其元素为格点索引 $\mathbf i$.
- 坐标用粗体 $\mathbf x=(x_1,\dots,x_d)\in\Omega$, 恒为连续量; 格点索引用 $\mathbf i,\mathbf j,\mathbf k$ 等， 恒为整数. 两者不混用.
- 二维时记 $\mathbf x=(x,y)$: $x$ 沿列索引方向 (向右), $y$ 沿行索引的**反**方向 (向上), 原点取在图像左下角; 细节见正文第 $3$ 节. 故 $x_1=x,\ x_2=y$, 与各篇论文的分量顺序一致.
- 索引一律从 $0$ 开始 (zero-indexed), 与 numpy 一致.

- 控制网格锚点 $\phi_{\mathbf i}$ 由一个固定的规则格点给出:
  $$
  \phi_{\mathbf i} = \mathbf o + \mathbf i\odot\mathbf h
  $$
  其中 $\mathbf h=(h_1,\dots,h_d)$ 是格宽， $\mathbf o$ 是网格原点偏移 ($\mathbf i=\mathbf 0$ 处锚点的位置), $\odot$ 是逐分量乘.  
  对 $\mathbf o$ 只有一个要求: 加上本文件 §1.4 的外圈后， 每个 $\mathbf x\in\Omega$ 的 $4^d$ 个 B 样条支撑都落在控制点指数集内.  
  恒等格 (所有 $\mathbf c_{\mathbf i}=\mathbf 0$) 的位移场恒为零， 这一点与 $\mathbf o$ 无关.



### 1.2 记号总则

- 粗体表示向量或向量值场 ($\mathbf x,\mathbf u,\mathbf c,\mathbf h,\mathbf m,\mathbf o$); 细体表示标量.
- 大写花体 $\mathcal C,\mathcal M,\mathcal R,\mathcal S$ 表示泛函或准则 (代价函数、匹配准则、正则项、相似度); $H$ 表示熵.
- 上标 $\Phi$ 表示参数依赖 ($T_\Phi$), 上标 $L$ 表示多分辨率层级， 上标 $-1$ 表示逆映射.
- 下标 $\mathbf i$ 表示控制点索引 (是一个 $d$ 元组), 下标 $r$ 表示坐标分量序号 $r=1,\dots,d$.
- 算子写法: 梯度 $\nabla$, 散度 $\nabla\cdot$, Laplacian 一律写作 $\nabla^2$ 而不写作 $\Delta$ (理由见正文第 $6$ 节).
- 函数复合一律写作 $\circ$: $(I_{\mathrm{m}}\circ T)(\mathbf x):=I_{\mathrm{m}}\big(T(\mathbf x)\big)$.



### 1.3 图像、变换与映射方向

这是全文最关键的一组约定.

| 记法 | 含义 |
|---|---|
| $I_{\mathrm{f}}$ | 固定图像 (fixed image), 也是重采样的参考格点所在的那幅图 |
| $I_{\mathrm{m}}$ | 浮动图像 (moving image), 只有它被重采样 |
| $\Omega_{\mathrm{f}},\Omega_{\mathrm{m}}$ | 两幅图像各自的定义域 |
| $T:\Omega_{\mathrm{f}}\mapsto\Omega_{\mathrm{m}}$ | 坐标映射， 方向为 fixed 坐标 $\to$ moving 坐标 |
| $T_\Phi$ | 由参数 $\Phi$ 决定的 $T$ (取名理由见 `ch2_free_form_deformation.md` 的 §2.1) |
| $\mathbf u(\mathbf x):=T(\mathbf x)-\mathbf x$ | 位移场 ($T$ 在该点的位移) |
| $I_{\mathrm{m}}\circ T$ | 重采样后的浮动图像， 即变形 (warped) 的 $I_{\mathrm{m}}$ |
| $J(\Phi)$ | 待最小化的目标函数 |

**为什么方向这样定.**  
$T$ 取 fixed 坐标 $\mapsto$ moving 坐标， 就是重采样实际干的事: 对固定格的每个格点 $\mathbf x$, 到浮动图像里取该处的灰度值. 因此
$$
J(\Phi) = \mathcal C\big(I_{\mathrm{f}},\; I_{\mathrm{m}}\circ T_\Phi\big)
$$
可以一整式写到底， 不需要引入 $T^{-1}$, 也不需要把 $T$ 同时作用在坐标和图像上 (那正是 `1999` 与 `2001` 的写法， 见本文件第 4 节).

**由此派生的三条推论.**

1. 本文件的 $T$ 与 `1999 Rueckert` 的 $\mathbf T$ 互为逆: $\mathbf T_{\text{1999}} = T^{-1}$. `2001`、`2006` 同此.
2. 本文件的 $T$ 与 `2003 Kybic` 的 $\mathbf g$、`庄吓海博士论文` 的 $T$ 同向同形.
3. 若某篇论文的变换方向是 "moving 坐标 $\to$ fixed 坐标", 则在正文引用时必须取逆， 本文件第 4 节 `关系` 列标为 `逆`.



### 1.4 控制网格定义域 (外扩约定)

三次 B 样条的 tensor-product 支撑在每个方向需要 $4$ 个控制点， 因此 $\Omega$ 边界附近的格点会用到 $\Omega$ 之外的控制点. 本文件把这件事写进数学， 而不是当作实现细节隐藏:

- 设每维把 $\Omega$ 划成 $n_1\times n_2\times\cdots$ 个单元， 单元宽 $h_r$ (即格宽 $h$). 落在单元 $j$ 内的 $\mathbf x$ 用到锚点 $j-1,\dots,j+2$, 故控制点指数集取
  $$
  I_\Phi = \{-1,0,\dots,n_1{+}1\}\times\{-1,0,\dots,n_2{+}1\}\times\cdots
  $$
  每维 $n_r+3$ 个锚点， 使每个 $\mathbf x\in\Omega$ 的 $4^d$ 支撑被 $I_\Phi$ 完整包含.
- $\mathrm{int}(I_\Phi)=\{0,\dots,n_1\}\times\cdots$ 是落在 $\overline\Omega$ 内的锚点 (与单元角点重合， 每维 $n_r+1$ 个); 其余每维各 $1$ 个称为**外圈锚点**.
- **整个 $I_\Phi$ 上的 $\mathbf c_{\mathbf i}$ 都是自由度**: 外圈不固定为零， 与内部一样参与优化、正则化与位移界约束. 外圈存在的唯一理由是让边界格点拿到完整支撑， 并让 $T_\Phi$ 在 $\Omega$ 之外也有定义.
- 因此凡度量形变本身的量 (弯曲能、位移界 $\delta_{\mathbf c}$) 都在整个 $I_\Phi$ 上求; 数组也不设任何不属于 $I_\Phi$ 的余量格 (见正文第 $3$ 节).

**为什么外圈必须自由.**  
若把外圈固定为零位移， 图像边界就被钉在恒等映射上， 而且两侧钉得还不一样紧. 实测 ($128\times128$ 图， 每维 $8$ 个单元， 内部一律取位移 $5$): 中部位移 $5.00$, 左边界 $4.17$ ($=5\times\frac56$), 右边界 $4.31$ ($=5\times0.8627$). 左端像素恰在 $u=0$， 外圈锚点 ($l=0$) 的权重是 $\frac16$; 右端像素的 $u=\frac{15}{16}$， 外圈锚点 ($l=3$) 的权重是 $(\frac{15}{16})^3/6\approx0.137$——被钉住的程度因此不同. 由此有三条结论:

1. "常值控制点 = 精确整体平移"只在**外圈也取该常值**时成立. 外圈置零时得到的是边界衰减场， 此时弯曲能非零是**正确**的， 不是实现 bug; 反过来说， 手工演示里没被指定的控制点默认零位移， 那是这次形变的选择， 不是本文件的约定.
2. 边界内容无法被配准移动， 这对真实三维数据不可接受.
3. 外圈自由时仿射形变可被精确再现: 把整个 $I_\Phi$ 按 $\mathbf c_{\mathbf i}=A\phi_{\mathbf i}+\mathbf b$ 赋值， 位移场与 $A\mathbf x+\mathbf b$ 的最大偏差实测为 $5.3\times10^{-15}$ (即机器精度); 外圈置零时同一实验的偏差达 $12.5$ 像素.



### 1.5 空间帧、数组布局与通道约定

**空间帧.** 一句话记住: $x$ 沿列索引方向 (向右), $y$ 沿行索引的**反**方向 (向上), 原点取在图像左下角， 像素 $(\text{row},\text{col})$ 的位置取它所在单位方格的**左上角**:
$$
(x,y) = (\text{col},\ n_{\mathrm{row}}-\text{row}), \qquad n_{\mathrm{row}} = \text{图像行数},\quad n_{\mathrm{col}} = \text{图像列数}
$$
于是图像落在第一象限 (方格并集为 $[0,n_{\mathrm{col}}]\times[0,n_{\mathrm{row}}]$, 像素位置为 $x\in[0,n_{\mathrm{col}}-1]$, $y\in[1,n_{\mathrm{row}}]$), $(x,y)$ 是右手系， **$\theta>0$ 在图上就是逆时针**, 教科书上的旋转/缩放/平移矩阵原样可用 —— 既不用转置， 也不用换轴. "行索引向下"这条显示习惯只体现在 $y=n_{\mathrm{row}}-\text{row}$ 一个式子里: 行号加一， $y$ 减一.

**数组布局.** 数组一律 numpy 布局， 索引 $0$ 基; 从磁盘读进来的数组**不翻转**, 与文件一致. $(x,y)\leftrightarrow[\text{row},\text{col}]$ 的兑换只发生在采样函数内部.

| 数学量 | 数组形式 | 约定 |
|---|---|---|
| $I_{\mathrm{f}},I_{\mathrm{m}}$ | `image[row, col]` | 轴 $0$ 是行 (沿 $-y$), 轴 $1$ 是列 (沿 $+x$) |
| $T,\mathbf u$ | `disp[row, col, ch]` | `ch = 0` 是 $u_1$ ($x$ 分量), `ch = 1` 是 $u_2$ ($y$ 分量， **向上为正**) |
| 采样点坐标数组 | `coords[row, col, ch]` | 与 `disp` 同序; 采样函数内部按 $[\text{row}]=\lfloor n_{\mathrm{row}}-y\rfloor$、$[\text{col}]=\lfloor x\rfloor$ 落到下标 |
| $\phi_{\mathbf i},\mathbf c_{\mathbf i}$ | `lattice[row, col, ch]` | 轴 $0$ 是锚点 $y$ 索引 $i_y$ (沿 $+y$ 递增), 轴 $1$ 是 $x$ 索引 $i_x$; `ch` 同上; 锚点位置 $\phi_{\mathbf i}=(i_x h_x,\ i_y h_y)$ |

**四条命名规范.**

1. 锚点索引 $\mathbf i=(i_x,i_y)$ 落在 `lattice[RING + i_y, RING + i_x]`: 数组两个空间轴的顺序与索引元组的分量顺序**相反**. 这是 numpy 行优先布局的结果， 与内容无关; `RING` 是外圈锚点数 ($1$).
2. 变量名必须让轴可读: 索引用 `row`/`col` 或 `iy`/`ix`, 位移分量用 `dx`/`dy`. 在正文第 $3$ 节的帧里 `dx` 就是 $u_1$、`dy` 就是 $u_2$ (向上为正), 名字与内容一致; 不要用 `i, j` 单独承担 "哪个轴" 的含义.
3. **$u_2$ 向上为正**, 与 "行号向下" 相反: 向下运动对应 $u_2<0$. 这是全文唯一一处方向与显示习惯相反的地方， 换来的是右手系与免转置的矩阵. 实测: `materials/notes/homework/FFD/ffd_backward.py` 与 `deck/ppt/code/ffd_registration.py` 在同一形变下的几何输出差 $7.3\times10^{-12}$ (舍入级， 无一个像素差超过 $10^{-9}$); 而把 $u_2$ 当作"行位移 (向下为正)"的旧版实现， 在同一用例下输出与本约定上下镜像.
4. `lattice` 的每个空间轴必须**恰好**放下 $I_\Phi$: 每维 $n_r+3$ 个锚点， 即内部 $n_r+1$ 个单元角点加两侧各 $1$ 个外圈锚点. 不要为寻址方便多留余量格 —— 一旦多留， "哪些格参与弯曲能" 就重新变成一个需要解释的问题. 参考实现 `deck/ppt/code/ffd_registration.py` 与本节一致 (`RING = 1`, 数组形状 $(n+3,n+3,2)$).

**一个边角情形.** 像素位置取在格子左上角， 最上一行 ($\text{row}=0$) 的 $y$ 恰好落在 $y=n_{\mathrm{row}}$, 即定义域上边界: 它的第 $4$ 个三次 B 样条基权重恒为 $0$. 实现里把索引夹到 $I_\Phi$ 内即可， 数值一字不变， 也不需要为此把上侧外圈加深 —— 这正是正文 §$4.1$ "外圈只加深 $1$" 仍然成立的原因.



### 1.6 字母保留表

每个字母的归属如下. 凡本表已占用的含义， 正文其他地方不得复用.

| 字母 | 保留给 | 备注 |
|---|---|---|
| $d$ | 空间维度 | 不用 $N$ 表示维度 |
| $n_r$ | 某一维的**单元数** | 与格宽 $h_r$、规模 $m_r$ 区分 |
| $n_{\mathrm{row}},n_{\mathrm{col}}$ | 图像的行数 / 列数 | 取代旧写法的 $H,W$ ($H$ 留给熵) |
| $\mathbf x$ | 连续坐标 | |
| $\mathbf i,\mathbf j,\mathbf k$ | 格点 / 控制点索引 ($d$ 元组) | |
| $\Omega,\Omega_{\mathbb Z}$ | 图像域 (连续) / 采样格点集 | |
| $I_{\mathrm{f}},I_{\mathrm{m}}$ | 固定 / 浮动图像 | 图像一律用 $I$ 加下标， 不用 $A,B$ |
| $T$ | 坐标映射 (fixed $\to$ moving) | **不表示图像** |
| $\mathbf u$ | 位移场 | |
| $\phi_{\mathbf i}$ | 控制网格锚点 (固定格点， 无自由度) | |
| $\mathbf c_{\mathbf i}$ | 控制点位移 (自由度) | |
| $\Phi$ | 控制网格的参数， 即 $\{\mathbf c_{\mathbf i}\}_{\mathbf i\in I_\Phi}$ (含外圈) | 沿用 `1999`; `2001` 的 $\Phi$ 是支撑域 |
| $I_\Phi$ | 控制点指数集 (含外圈， 全部是自由度) | |
| $\mathrm{int}(I_\Phi)$ | 落在 $\overline\Omega$ 内的锚点指数集 | 仅用于说明网格几何， 不用于排除参数 |
| $\Theta$ | 全局 (刚性 / 仿射) 变换参数 | |
| $B_l$ | 三次 B 样条基函数， $l=0,1,2,3$ | 四篇论文共用， 保留原名 |
| $L$ | 多分辨率层数 | 不用 $H$ (`2001` 的层数 $H$ 与此撞车), 也不用 $l$ ($l$ 已经是基函数下标) |
| $\mathbf h$ | 格宽 (结间距) | |
| $\mathbf m$ | 控制网格规模 (每维锚点数， $=n_r+3$) | 不用 $n$ 或 $n_x$ |
| $\mathbf o$ | 网格原点偏移 | 属扩展符号， 论文中无 |
| $\delta_{\mathbf c}$ | 控制点位移界 | 一律带下标， 不用 $\delta_x$ |
| $\kappa_d,\varkappa_d$ | 单射性常数统一记号 (逐轴 / 球形) | 见本文件第 3 节与 $K_2,K_3,A_2,A_3$ 的对应 |
| $u_r$ | 局部 (单元内) 归一化坐标， $r=1,\dots,d$ | 小写细体， 与位移 $\mathbf u$ 区分; 需要整体书写时写 $u_r$, **不**引入 $\mathbf u$ 的第二种含义 |
| $\mathbf l=(l_1,\dots,l_d)$ | $4^d$ 个 tap 的编号向量， 分量 $\in\{0,1,2,3\}$ | 标量 $l$ 是它的分量 |
| $\mathbf 1=(1,\dots,1)$ | 全 $1$ 向量 | 只出现在锚点索引式 $\lfloor\mathbf x/\mathbf h\rfloor-\mathbf 1+\mathbf l$ |
| $H$ | 熵 (信息论) | **不**表示层数， 也不表示图像行数 (行数见 $n_{\mathrm{row}}$) |
| $\mathcal C$ | 目标函数 / 代价 | 相似度与正则项用下标区分 |
| $\mathcal M$ | 泛匹配准则 | |
| $\mathcal R$ | 泛正则项 | |
| $\mathcal S$ | 泛相似度函数 | |
| $\mathbf J_T$ | **Jacobian 矩阵** | |
| $\det\mathbf J_T$ | **Jacobian 行列式** | 必须写 $\det$, 不得像 `2006` 那样只写 $\lvert J\rvert$ |
| $\alpha$ | 步长 (优化) | 沿用 `2013` 式 (9) 的 $\alpha_t$ |
| $\lambda$ | 正则项权重 | |
| $\varepsilon$ | 迭代停止阈值 | |
| $\mu$ | **不保留** (主表范围内) | 弹性模型的 Lamé 系数 $\mu$ 只出现在本文件第 4 节映射表 |
| $\Delta$ | **不保留** | Laplacian 用 $\nabla^2$ |



## 2. 主符号表

本表只覆盖本汇报主题 (FFD 一脉): 变换模型、B 样条、相似度度量、正则化、优化.  
弹性体、粘性流体、扩散、曲率、LDDMM、RBF / 薄板样条、局部仿射等模型的符号不进本表， 只出现在本文件第 4 节; 但正文还要讲内插与这些模型， 它们的局部符号集中列在本文件 §2.7.  
`定位` 列: `核心` = 汇报主题必用; `扩展` = 本文件补充、论文中无对应写法.

### 2.1 图像与域

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $I_{\mathrm{f}}$ | 固定图像 | 核心 | 本文件约定 |
| $I_{\mathrm{m}}$ | 浮动图像 (被重采样) | 核心 | 本文件约定 |
| $I_{\mathrm{m}}(\mathbf i)$ | 浮动图像在格点 $\mathbf i\in\Omega_{\mathbb Z}$ 上的采样值 | 扩展 | 本文件约定 |
| $I_{\mathrm{m}}(\mathbf x)$ | 浮动图像在连续坐标 $\mathbf x$ 处的内插值 | 扩展 | 本文件约定 |
| $\Omega$ | 连续图像域 | 核心 | `1999` 行 $41$ |
| $\Omega_{\mathbb Z}$ | 采样格点集 (像素索引集) | 扩展 | 本文件约定 |
| $\mathbf x$ | 连续坐标， $\mathbf x\in\Omega$ | 核心 | `1999` 行 $21$ |
| $\mathbf i$ | 格点 / 控制点索引 | 核心 | `1999` 行 $47$ |
| $T$ | 坐标映射， fixed $\to$ moving | 核心 | 本文件约定 |
| $T_\Phi$ | 由 $\Phi$ 决定的 $T$ | 核心 | 本文件约定 |
| $\mathbf u(\mathbf x)$ | 位移场， $=T(\mathbf x)-\mathbf x$ | 核心 | `2013` 行 $25$ |
| $I_{\mathrm{m}}\circ T$ | 重采样后的浮动图像 | 核心 | `2013` 行 $20$ |
| $J(\Phi)$ | 目标函数 | 核心 | `1999` 行 $98$ |
| $V$ | 图像域的体积 (弯曲能的归一化常数) | 核心 | `1999` 行 $75$ |

**同一个 $I$ 的两种读法.** $I_{\mathrm{m}}(\mathbf i)$ 是格点上的采样值， $I_{\mathrm{m}}(\mathbf x)$ 是内插出来的连续值; 靠自变量是格点索引 $\mathbf i$ 还是连续坐标 $\mathbf x$ 区分， 不为内插另立字母. 于是 $I_{\mathrm{m}}\circ T$ 就是"按 $T(\mathbf x)$ 到浮动图像里取内插值", 而 $2003$ 那样把图像模型与形变模型分成两套系数的写法 ($f_t(\mathbf i)$ 与 $f_t^c(\mathbf x)$) 在本文件里不必出现.



### 2.2 变换模型

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $\Theta$ | 全局 (刚性 / 仿射) 变换参数 | 核心 | `1999` 行 $98$ |
| $W_{\Theta}(\mathbf x)$ | 全局变换的坐标映射， $=A\mathbf x+\mathbf b$ | 核心 | `1999` 行 $32$ 式 (2) |
| $\mathbf u_{\mathrm{FFD}}(\mathbf x)$ | FFD 的位移项， 见下表后的展开式 | 核心 | 本文件约定 |
| $\phi_{\mathbf i}$ | 控制网格锚点 (固定规则格点) | 核心 | `1999` 行 $41$ 的 $\phi$ (含义已改) |
| $\mathbf c_{\mathbf i}$ | 控制点位移 (自由度， $\mathbf i\in I_\Phi$) | 核心 | `2013` 行 $251$ 的 $\mathbf d$ |
| $\Phi$ | 控制网格的参数 $\{\mathbf c_{\mathbf i}\}_{\mathbf i\in I_\Phi}$ | 核心 | `1999` 行 $98$ |
| $I_\Phi$, $\mathrm{int}(I_\Phi)$ | 控制点指数集 (含外圈， 全是自由度) / 落在 $\overline\Omega$ 内的锚点 | 扩展 | 本文件约定 |
| $\mathbf h$ | 控制网格格宽 | 核心 | `2003` 行 $99$ 的 $\mathbf h$ |
| $\mathbf m$ | 控制网格规模 (每维锚点数， $=n_r+3$) | 扩展 | 本文件约定 |
| $\mathbf o$ | 网格原点偏移 | 扩展 | 本文件约定 |
| $L$ | 多分辨率层数; 层级上标 | 核心 | `1999` 行 $57$ 的 $L$; `2001` 行 $35$ 的 $H$ (改名) |
| $\Phi^L$ | 第 $L$ 层的控制点集 | 核心 | `1999` 行 $57$ |

总映射 $T=\mathbf x+\mathbf u$; 纯 FFD 时 $\mathbf u=\mathbf u_{\mathrm{FFD}}$, 含全局部分时与 `1999` 式 (1) 同构地取 $T=W_{\Theta}+\mathbf u_{\mathrm{FFD}}$. 张量积展开式为

$$
T_\Phi(\mathbf x)=\mathbf x+\sum_{l_1=0}^{3}\cdots\sum_{l_d=0}^{3}\Big[\prod_{r=1}^{d}B_{l_r}(u_r)\Big]\mathbf c_{\,\lfloor\mathbf x/\mathbf h\rfloor-\mathbf 1+\mathbf l},\qquad
u_r=\frac{x_r}{h_r}-\Big\lfloor\frac{x_r}{h_r}\Big\rfloor
$$
其中 $\lfloor\cdot\rfloor$ 逐分量作用， $\mathbf l$ 是 tap 编号向量 (正文第 $6$ 节). 求和号里只有 $4^d$ 项的权重大于零: 每个 $\mathbf x$ 只触及索引为 $\lfloor\mathbf x/\mathbf h\rfloor-\mathbf 1+\mathbf l$ 的那 $4^d$ 个控制点.  
`1999` 式 (3) 与 `2006` 式 (1) 都是这个式子的写法， 区别只在它们把 $\mathbf c$ 叫 "控制点" 而不是 "控制点位移" — 这个区别在本文件 §4.1 与 §4.5 的备注里说明.

**$\Phi$ 为什么是这个字母.**  
参数记 $\Phi$ 是沿用 `1999`: 该文用 $\Theta$ 记全局 (仿射) 参数、$\Phi$ 记局部 FFD 参数， 目标函数写成 $\mathcal C(\Theta,\Phi)$ (行 $98$), 多层网格写成 $\Phi^1,\dots,\Phi^L$ (行 $57$), 算法描述里也直接说 "initialize the control points $\Phi$" (行 $104$). 保留这一分工有两个好处: 一是与原始文献可直接对照， 二是大写 $\Phi$ 正是控制点符号 $\phi_{\mathbf i}$ 的集合形式， $T_\Phi$ 因此可以直接读作 "由控制网格决定的变换".  
要注意 $\Phi$ 与 $\phi_{\mathbf i}$ 只差大小写而含义不同 (前者是参数集合， 后者是锚点位置), 且 `2001` 的 $\Phi_{i,j,k}$ 指支撑域 (见本文件 §4.3), `2013` 则用 $\boldsymbol\theta$ 记参数向量.



### 2.3 B 样条基

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $B_l(t)$ | 三次均匀 B 样条基函数， $l=0,1,2,3$ | 核心 | `1999` 行 $50$ |
| $B_{\mathbf l}(u_r)$ | 张量积基， $\prod_{r=1}^{d}B_{l_r}(u_r)$ | 扩展 | 本文件约定 |
| $u_r$ | 第 $r$ 维单元内归一化坐标， $u_r\in[0,1)$ | 核心 | `1999` 行 $47$ 的 $u,v,w$ |
| $4^d$ | 单点支撑的控制点数 | 核心 | 由本表推出， 见本文件第 3 节 |

四个基函数 (与 `1999` 行 $50$ 一致):

$$
B_0(t)=\frac{(1-t)^3}{6},\quad B_1(t)=\frac{3t^3-6t^2+4}{6},\quad B_2(t)=\frac{-3t^3+3t^2+3t+1}{6},\quad B_3(t)=\frac{t^3}{6}
$$
它们满足 $\sum_l B_l(t)=1$ 对一切 $t$ 成立， 且满足一阶矩条件 $\sum_l B_l(t)(l-1)=t$ (两者实测误差均为 $2.2\times10^{-16}$).  
前一条给出常值再现， 两条合起来给出**线性再现**: 控制点位移取自仿射函数时， FFD 输出的位移就是同一个仿射函数. 这正是正文 §$4.1$ 要求外圈也自由、本文件 §2.2 说仿射形变可被精确表示的依据.



### 2.4 相似度度量

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $\mathcal S$ | 泛相似度函数 | 核心 | `1999` 行 $82$ 的 $\mathcal C_{\mathrm{similarity}}$ |
| $\mathcal S_{\mathrm{SSD}}$ | 平方差之和 (按像素数归一化) | 核心 | `1999` 行 $124$ |
| $\mathcal S_{\mathrm{CC}}$ | 相关系数 | 核心 | `1999` 行 $130$ |
| $\mathrm{MI}$ | 互信息 | 核心 | `1999` 行 $82$ |
| $\mathrm{NMI}$ | 归一化互信息 | 核心 | `1999` 行 $88$ |
| $H(\cdot)$, $H(\cdot,\cdot)$ | 边缘熵 / 联合熵 (由联合直方图算) | 核心 | `1999` 行 $82$ |
| $p(\cdot)$, $p(\cdot,\cdot)$ | 边缘 / 联合概率分布 | 核心 | 博士论文 行 $140$ |
| $\overline{I}$ | 图像的平均灰度 | 核心 | `1999` 行 $133$ |

两幅图像之间的互信息与归一化互信息 (图像实参一律写成 $I_{\mathrm{f}}$ 与 $I_{\mathrm{m}}\circ T$):

$$
\mathrm{MI}\big(I_{\mathrm{f}},I_{\mathrm{m}}\circ T\big) = H(I_{\mathrm{f}})+H(I_{\mathrm{m}}\circ T)-H\big(I_{\mathrm{f}},I_{\mathrm{m}}\circ T\big)\\
\mathrm{NMI}\big(I_{\mathrm{f}},I_{\mathrm{m}}\circ T\big) = \frac{H(I_{\mathrm{f}})+H(I_{\mathrm{m}}\circ T)}{H\big(I_{\mathrm{f}},I_{\mathrm{m}}\circ T\big)}
$$
$\mathrm{MI}$ 与 $\mathrm{NMI}$ 都是越大越对齐， 故进入目标函数时取负号; `1999` 式 (8) 正是 $-\mathcal C_{\mathrm{similarity}}+\lambda\mathcal C_{\mathrm{smooth}}$.  
`1999` 用它们是因为增强前后灰度会变， 逐像素比较 (SSD、CC) 不适合; `2003` 用 SSD 的前提是灰度关系稳定.



### 2.5 正则化

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $\mathcal R_{\mathrm{bend}}(T)$ | 弯曲能 (bending energy) | 核心 | `1999` 行 $68$ |
| $\mathcal R_{\mathrm{soft}}(T)$ | 软约束惩罚项 (非微分同胚惩罚) | 核心 | `2006` 行 $40$ |
| $\gamma$ | 软约束的 Jacobian 行列式阈值 | 核心 | `2006` 行 $40$ |
| $\lambda$ | 正则项权重 | 核心 | `1999` 行 $98$ |
| $\mathbf J_T$ | Jacobian 矩阵 | 核心 | `2000` 行 $85$ |
| $\det\mathbf J_T$ | Jacobian 行列式 | 核心 | `2006` 行 $43$ (原文只写 $\lvert J\rvert$) |
| $\delta_{\mathbf c}$ | 控制点位移界， $\max_{\mathbf i\in I_\Phi}\lVert\mathbf c_{\mathbf i}\rVert_\infty$ | 核心 | `2006` 行 $55$ |
| $\kappa_d,\varkappa_d$ | 单射性常数 | 核心 | 见本文件第 3 节 |

弯曲能写成对 $\Omega$ 的体积分 ($1999$ 式 (5)). 注意 $T(\mathbf x)=\mathbf x+\mathbf u(\mathbf x)$ 中 $\mathbf x$ 是线性的， 故二阶导数满足 $\partial^2 T=\partial^2\mathbf u$, 两者可互换:
$$
\mathcal R_{\mathrm{bend}}(T) = \frac{1}{V}\int_\Omega \Bigg[\sum_{r=1}^{d}\Big(\frac{\partial^2 T}{\partial x_r^2}\Big)^2 + 2\sum_{r<s}\Big(\frac{\partial^2 T}{\partial x_r\partial x_s}\Big)^2\Bigg]\,\mathrm d\mathbf x
$$
该式在 $d=3$ 时展开即 `1999` 式 (5): 三个纯二阶项加三个交叉项 (各带系数 $2$), 共 $2d+\binom{d}{2}=9$ 项.

弯曲能对任意仿射变换为零， 故它只惩罚非仿射部分. 这条性质有两个用处: 一是 `1999` 可以先用式 (7) 优化仿射部分、再优化 FFD 部分 (行 $117$ 的两阶段); 二是它给出了一个廉价的正确性检查 — 把整个控制网格取成常数 (整体平移) 时， 弯曲能必须是精确的 $0$.

离散化时弯曲能取**控制网格阵列上二阶差分的平方和**, 在正文 §$4.1$ 的约定下对整个 $I_\Phi$ 求和 (外圈是自由度， 不排除), 只排除数组为寻址多留的余量格. 因为外圈也参与， 常数格无论取值如何都给出 $0$, 不需要"只在内部求和"这类补丁.

$\det\mathbf J_T>0$ 处处成立可以保证映射局部一一 (逆映射定理); 反过来不成立， 局部单射的映射仍可能在个别点处退化. 这正是 `2000` 与 `2006` 两篇要处理的问题: 前者给出控制点位移的充分条件 (本文件第 3 节), 后者把 $\det\mathbf J_T$ 直接写进惩罚项 $\mathcal R_{\mathrm{soft}}$.



### 2.6 优化

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $J(\Phi)$ | 目标函数 | 核心 | `1999` 行 $98$ |
| $\nabla_\Phi J$ | 目标函数对参数的梯度 | 核心 | `1999` 行 $106$ |
| $\Phi_t$ | 第 $t$ 次迭代的参数; $\Phi_0$ 是初始参数 | 扩展 | 本文件约定 |
| $\alpha$ | 步长 | 核心 | `2013` 行 $616$ 的 $\alpha_t$ |
| $\varepsilon$ | 停止阈值 | 核心 | `1999` 行 $106$; `2003` 行 $309$ |
| $\mathcal M$ | 泛匹配准则 | 核心 | `2013` 行 $20$ |
| $\mathcal R$ | 泛正则项 | 核心 | `2013` 行 $20$ |
| $\Phi^{L+1}$ | 细化后的下一层控制点集 | 核心 | `1999` 行 $107$ |

连续优化的迭代写成 ($2013$ 式 (9) 的修正式， 步长符号改为 $\alpha$):
$$
\Phi_{t+1} = \Phi_t + \alpha_t\,\mathbf g_t(\Phi_t)
$$
其中 $t$ 是迭代序号，$\mathbf g_t$ 取**负梯度** $-\nabla_\Phi J$，步长用固定值 (原文记 $\mu$，与梯度的模长一起决定实际步长); 本文件把步长记 $\alpha$.



### 2.7 非主表符号 (内插、局部仿射与薄板样条)

正文第 $3$ 节 (图像内插)、§$4.2$ (局部仿射) 与 §$4.3$ (基于样条的非线性变换， 即 §$4.3.1$ 径向基样条 / 薄板样条) 会用到一组局部符号. 它们不属于 FFD 一脉， 按本文件第 $2$ 节开头的约定不进主表， 但一旦在正文出现， 归属也在这里固定下来.

| 符号 | 含义 | 定位 | 出处 |
|---|---|---|---|
| $I$ | 泛指任意图像 (只出现在内插公式里); 配准里它通常就是 $I_{\mathrm{m}}$ | 扩展 | 本文件约定; 具体图像一律带下标 |
| $\mathbf i^\star$ | 离 $\mathbf x$ 最近的格点索引 (最邻近内插) | 扩展 | 本文件约定 |
| $x_0,y_0$ | 包围 $\mathbf x$ 的格点整数坐标， $x_0=\lfloor x\rfloor$, $y_0=\lfloor y\rfloor$ | 扩展 | 笔记 $7.1$ |
| ${\mathrm d}x,{\mathrm d}y$ | $\mathbf x$ 在所在单元内的小数部分 (正体 $\mathrm d$, 与维度 $d$ 区分) | 扩展 | 笔记 $7.1$ |
| $W(t)$ | 三次内插核 (双三次内插) | 扩展 | 笔记 $7.1$; 与 `ch2_free_form_deformation.md` 的 $W_{\Theta}$ 区分 |
| $l_x,l_y$ | 内插核的 tap 编号， 与主表 $\mathbf l$ 同族 | 扩展 | 本文件约定 |
| $\Omega_i$ | 第 $i$ 个局部区域， $\Omega_i\subset\Omega$ | 扩展 | 笔记 $7.3.1$ 的 $\mathrm R_i$ (改名) |
| $G_i$ | 分配给区域 $\Omega_i$ 的仿射变换 | 扩展 | 笔记 $7.3.1$ |
| $w_i(\mathbf x)$ | 区域 $i$ 的权重， 满足 $\sum_i w_i(\mathbf x)=1$ | 扩展 | 笔记 $7.3.1$ |
| $\rho_i(\mathbf x)$ | $\mathbf x$ 到区域 $\Omega_i$ 的距离 | 扩展 | 笔记 $7.3.1$ 的 $d_i$ (**改名**) |
| $n$ | 控制点数 (或区域数) | 扩展 | 计数用， 本文件不为它固定含义 |
| $p$ | 局部仿射权重的距离指数 (常取 $1.5$) | 扩展 | 笔记 $7.3.1$ |
| $\sigma(\rho)$ | 径向基核， 自变量是距离; 薄板样条取 $\rho^2\log\rho$ | 扩展 | 笔记 $7.3.3$ 的 $\sigma(d)$ (**改名**) |
| $\mathbf p_i$ | 第 $i$ 个径向基函数的中心 | 扩展 | 笔记 $7.3.3$ |
| $\mathbf b_i$ | 第 $i$ 个中心的系数向量 (即 $\mathbf B$ 的第 $i$ 行) | 扩展 | 笔记 $7.3.3$ |
| $\Sigma$ | 控制点两两之间的核矩阵， $\Sigma_{ij}=\sigma(\lVert\phi_i-\phi_j\rVert_2)$ | 扩展 | 笔记 $7.3.3$ |
| $\mathbf P,\mathbf P'$ | 固定 / 浮动图像控制点的齐次坐标矩阵， $\mathbf P\in\mathbb R^{n\times3}$, $\mathbf P'\in\mathbb R^{n\times2}$ | 扩展 | 笔记 $7.3.3$ 的 $\Phi,\Phi'$ (**必须改名**) |
| $a_{ij}$ | 仿射矩阵的元素， 即参数 $\Theta$ 的分量 | 扩展 | 笔记 $7.2$ |
| $\phi_i,\phi_i'$ | 固定 / 浮动图像上对应的控制点 (地标) | 扩展 | 笔记 $7.3.3$ |
| $\mathbf A,\mathbf B$ | 薄板样条的仿射部分与核部分系数矩阵 | 扩展 | 笔记 $7.3.3$ 的 $A,B$ (**加粗**) |

**三条硬约定** (都是为了避免与主表撞车):

1. 局部仿射的区域**不叫** $V_i$: $V$ 已保留给图像域的体积 (弯曲能的归一化常数).
2. 到区域的距离**不叫** $d_i$: $d$ 已保留给空间维度.
3. 薄板样条的控制点坐标矩阵**不叫** $\Phi$: $\Phi$ 已保留给 FFD 控制网格的参数集 $\{\mathbf c_{\mathbf i}\}$; 系数矩阵 $A,B$ 加粗写作 $\mathbf A,\mathbf B$, 以与基函数 $B_l$ 区分.
4. 三次内插核**写作** $W(t)$ 并带上自变量 $t$: 带下标的 $W_{\Theta}$ 是全局变换的坐标映射， 两者靠下标与自变量区分.



## 3. 维度特化表

第 1 节的约定以一般 $d$ 维写就; 涉及 $2$D 与 $3$D 差异的量集中列在此处， 以免公式里到处带 $d$ 的括注.

| 量 | $d=2$ | $d=3$ |
|---|---|---|
| 坐标 | $\mathbf x=(x,y)$ | $\mathbf x=(x,y,z)$ |
| 控制点索引 | $\mathbf i=(i,j)$ | $\mathbf i=(i,j,k)$ |
| 单点 B 样条支撑 | $4^2=16$ | $4^3=64$ |
| 弯曲能项数 | $2d+\binom{d}{2}=5$ | $2d+\binom{d}{2}=9$ |
| 位移分量数 | $2$ | $3$ |
| 逐轴位移界 | $\lVert\mathbf c_{\mathbf i}\rVert_\infty<\kappa_2^{-1}h$ | $\lVert\mathbf c_{\mathbf i}\rVert_\infty<\kappa_3^{-1}h$ |
| 球形位移界 | $\lVert\mathbf c_{\mathbf i}\rVert_2<\varkappa_2^{-1}h$ | $\lVert\mathbf c_{\mathbf i}\rVert_2<\varkappa_3^{-1}h$ |
| 刚性变换自由度 | $3$ | $6$ |
| 相似变换自由度 | $4$ | $7$ |
| 仿射变换自由度 | $6$ | $12$ |

### 3.1 单射性常数

`2000 Choi` 给出两组常数， 对应两条充分条件 (都是充分不必要). 本文件给出统一记号 $\kappa_d,\varkappa_d$, 与该论文原符号的对应如下.

| 统一记号 | 条件类型 | `2000` 原符号 | 数值 |
|---|---|---|---|
| $\kappa_2$ | $2$D 逐轴 | $K_2$ | $2.046392675$ |
| $\kappa_3$ | $3$D 逐轴 | $K_3$ | $2.479472335$ |
| $\varkappa_2$ | $2$D 球形 | $A_2$ | $\sqrt{(\frac32)^2+(K_2-\frac32)^2}\approx1.596416$ |
| $\varkappa_3$ | $3$D 球形 | $A_3$ | $\sqrt{(\frac32)^2+(K_2-\frac32)^2+(K_3-K_2)^2}\approx1.654117$ |

两条充分条件 ($\delta_x=\max\lvert\Delta x_{\mathbf i}\rvert$ 等， 即各轴位移的最大值):

- **逐轴** (`2000` 定理 $1$ 与定理 $4$; `2006` 定理 $1$ 直接引用): $\delta_x<\kappa_d^{-1}h$ **且** $\delta_y<\kappa_d^{-1}h$ (三维再加 $\delta_z$). 等价于 $\lVert\mathbf c_{\mathbf i}\rVert_\infty<\kappa_d^{-1}h$.
- **球形** (`2000` 定理 $2$ 与定理 $5$): $\delta_x^2+\delta_y^2(+\delta_z^2)<\varkappa_d^{-2}h^2$, 等价于 $\lVert\mathbf c_{\mathbf i}\rVert_2<\varkappa_d^{-1}h$.

**三条换算规则.**

1. **两个常数不可互换.**  
   逐轴条件约束各分量的最大值， 球形条件约束平方和， 量纲相同但含义不同. 数值上 $\kappa_2^{-1}\approx0.4887$, $\varkappa_2^{-1}\approx0.6264$, 而 $\varkappa_2^{-2}\approx0.3924$; 后一个数界的是 $\delta_x^2+\delta_y^2$, 不能与 $0.4887$ 直接比大小. 两条件的强弱也随情形互换: 各轴同量时球形更严 ($2\times0.4887^2\approx0.4776>0.3924$), 单轴偏大时逐轴更严. 紧性方面， `2000` 证明逐轴界是紧的 (在 $\delta=1/K$ 处存在 Jacobian 行列式为零的配置), 球形界的紧性原文未解决.
2. **单位是格宽.**  
   `2000` 的推导假设控制点排在单位格距上 (`2006` 行 $55$ 也显式声明 "without loss of generality"), 故 $\kappa_d^{-1}$ 的单位是格宽， 不是毫米也不是像素; 换算成物理长度必须乘 $h$. 例: `2006` 行 $59$ 的 "$\approx0.40$" 就是 $\kappa_3^{-1}\approx0.4033$; 格宽 $20$ mm 时最大控制点位移约 $8$ mm.
3. **常数是数值算出来的.**  
   $\kappa_d$ 由 `2000` 在间距 $10^{-10}$ 的网格上求 $g_d$ 的极大值得到， 引用时保留原文精度， 不要舍入成 $2.05$ / $2.48$ 后再参与推导.



## 4. 逐论文映射表

每篇论文一节. `关系` 列取值四种:

| 取值 | 含义 |
|---|---|
| `=` | 同一对象、同一方向， 写法可直接对应 |
| `换名` | 同一对象、同一方向， 但字母或写法不同 |
| `逆` | 方向相反， 必须取逆 |
| `仅该论文` | 该论文特有， 本文件无对应 |

> 凡 `关系` 为 `逆` 的行， 在正文引用该论文公式时**必须**改写方向.

### 4.1 `1999` Rueckert: Nonrigid Registration Using Free-Form Deformations

来源: `materials/reference/1999_Rueckert_Nonrigid_Registration_Using_Free-Form_Deformations_Application_to_Breast_MR_Images.md`

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $I(x,y,z,t)$ | 动态 (增强后) 图像序列， 即浮动图像 | $I_{\mathrm{m}}$ | 换名 | 多一个时间参数 $t$ |
| $I(x',y',z',t_0)$ | 增强前参考图像， 即固定图像 | $I_{\mathrm{f}}$ | 换名 | 行 $21$ 把方向说成 moving $\to$ reference |
| $\mathbf T$ | 总变换， 行 $21$ 声明为 moving $\to$ reference | $T^{-1}$ | **逆** | 同时被用作图像算子 $\mathbf T(I)$ (式 $8$–$10$), 而全文从未定义该算子 |
| $\mathbf T_{\mathrm{global}}$ | 全局 (仿射) 部分 | $W_{\Theta}$ | 逆 | 式 (2) 是绝对仿射映射 |
| $\mathbf T_{\mathrm{local}}$ | 局部 FFD 部分， 式 (3) | $\mathbf u_{\mathrm{FFD}}$ | **逆** | 求和对象是控制点**位置**, 与式 (2) 的绝对仿射映射相加， 只有当作位移才量纲自洽 |
| $\theta_{11}\dots\theta_{34}$ | $12$ 个仿射自由度 | $\Theta$ | 换名 | |
| $\Omega$ | 图像域 $\{(x,y,z)\mid 0\le x<X,\dots\}$ | $\Omega$ | = | |
| $n_x\times n_y\times n_z$ | 行 $41$ 说是控制点**个数**; 行 $47$ 却当**格宽**的分母用 | $\mathbf m$ 与 $\mathbf h$ | 换名 | 转录把两处的 $\delta$ 都误显示成 $n_x,n_y,n_z$; 核对 PDF 后: 行 $41$ 的 $n_x\times n_y\times n_z$ 确为控制点个数， 行 $47$ 的 $\lfloor x/\delta\rfloor-1$ 与 $u=x/\delta-\lfloor x/\delta\rfloor$ 用的是**格宽** $\delta$ |
| $\delta$ (行 $41$ 的 `uniform spacing`) | 控制点**格宽** | $\mathbf h$ | 换名 | **跨论文陷阱**: 同一字母在 `2000` 是位移**界** $\delta_{\mathbf c}$ (见本文件 §4.2), 在 `2006` 是逐轴位移最大值; 本文件的格宽一律写 $\mathbf h$ |
| $\phi_{i,j,k}$ | 控制点 (该文按绝对位置用) | $\phi_{\mathbf i}+\mathbf c_{\mathbf i}$ | 换名 | 本文件拆成固定锚点与位移 |
| $B_l(u)$ | 三次 B 样条基 | $B_l(u_r)$ | = | |
| $u,v,w$ | 单元内归一化坐标 | $u_1,u_2,u_3$ | 换名 | |
| $i,j,k$ (行 $47$) | 所在单元的左下控制点索引 $\lfloor x/\delta\rfloor-1$ | $\mathbf i$ | = | 须按正文第 $1$ 节与 §$4.1$ 的 $0$ 基与外扩网格换算 |
| $\Phi^1,\dots,\Phi^L$ | 各层控制点网格 | $\Phi^1,\dots,\Phi^L$ | = | |
| $L$ | 分辨率层数 | $L$ | = | |
| $\mathcal C_{\mathrm{smooth}}$ | 光滑项 $=$ $3$D 弯曲能 | $\mathcal R_{\mathrm{bend}}$ | 换名 | |
| $V$ | 图像域体积 (归一化常数) | $V$ | = | |
| $\mathcal C_{\mathrm{similarity}}(A,B)$ | 相似度函数 (式 (6) MI / 式 (7) NMI) | $\mathcal S(I_{\mathrm{f}},I_{\mathrm{m}}\circ T)$ | 换名 | 该文**从未说明** $A,B$ 谁是参考; 按式 (8) 的实参顺序推 $A$ $=$ 参考 |
| $A,B$ | 被比较的两幅图像 | $I_{\mathrm{f}},I_{\mathrm{m}}\circ T$ | 换名 | 本文件不用 $A,B$ 作图像 (正文第 $6$ 节) |
| $H(A),H(B),H(A,B)$ | 边缘熵、联合熵 | $H(\cdot),H(\cdot,\cdot)$ | = | |
| $\mathcal C(\Theta,\Phi)$ | 目标函数 | $J(\Phi)$ | 换名 | 本文件的 $J$ 把 $\Theta$ 视为已初始化， 或一并纳入 |
| $\lambda$ | 光滑项权重 (该文取 $0.01$) | $\lambda$ | = | |
| $\nabla C$ | 目标函数对 FFD 参数的梯度 | $\nabla_\Phi J$ | 换名 | |
| $\mu$ | 梯度下降步长 | $\alpha$ | 换名 | **跨论文陷阱**: 同一字母在 `2013` 是 Lamé 第一系数 |
| $\epsilon$ | 停止阈值 | $\varepsilon$ | 换名 | |
| SSD (式 (9)) | 名为 "平方差之和", 实际写成 $\frac1n\sqrt{\sum(\cdot)^2}$, 即均方根 | $\mathcal S_{\mathrm{SSD}}$ | 换名 | 名实不符; 本文件按代码实现取均方 (无开方) |
| CC (式 (10)) | 相关系数 | $\mathcal S_{\mathrm{CC}}$ | 换名 | |
| $n$ | 重叠区体素数 | $\lvert\Omega_{\mathbb Z}\rvert$ | 换名 | 本文件不把 $n$ 保留给计数 |
| $\overline{I}(t_0),\overline{I}(t)$ | 平均灰度 | $\overline{I}$ | = | 该文把 $\mathbf T$ 作用在平均灰度上 ($\mathbf T(\overline{I}(t))$), 该写法只在 $\mathbf T$ 是位移时成立 |

### 4.2 `2000` Choi: Injectivity Conditions of 2D and 3D Uniform Cubic B-Spline Functions

来源: `materials/reference/2000_Choi_Injectivity_Conditions_of_2D_and_3D_Uniform_Cubic_B-Spline_Functions.md`

该文是**纯几何论文**: 没有图像、没有变换、没有相似度度量、没有正则项、没有优化步骤. 故主表里它**一个符号都不贡献**; 它贡献的是单射性条件与常数 (第 3 节) 以及下列换算.

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $F_2,F_3$ | $2$D / $3$D 均匀三次 B 样条**函数** | 无 | 仅该论文 | 配准中它被用来参数化 $T$ |
| $f_2,f_3$ | 该函数的一个**单元** (patch) | 单元上的 $T$ 限制 | 换名 | |
| $u,v$ / $u,v,w$ | 单元内参数， $0\le u,v,w\le1$ | $u_1,\dots,u_d$ | 换名 | 该文 $u,v$ 是参数、$x,y$ 是函数取值; 配准中两者同属图像坐标， 两套记法地位不同 |
| $(x,y)$ / $(x,y,z)$ | B 样条函数输出的像空间坐标 | $\mathbf x$ | 换名 | |
| $\phi_{ij}$ / $\phi_{ijk}$ | 单元的控制点 | $\phi_{\mathbf i}+\mathbf c_{\mathbf i}$ | 换名 | 与 `1999` 同样， 该文按绝对位置用 |
| $\phi^0_{ij}=(i-1,j-1)$ | 规范 (恒等) 控制点位置 | $\phi_{\mathbf i}$ (取 $\mathbf o=\mathbf 0,\mathbf h=\mathbf 1$) | 换名 | **该文是 $1$ 基网格**, 换算须减常数偏移 (见正文第 $1$ 节) |
| $\Delta\phi_{ij}$ / $\Delta\phi_{ijk}$ | 控制点相对规范位置的位移 | $\mathbf c_{\mathbf i}$ | 换名 | 这是该文与本文件控制点记号的桥梁 |
| $\mathbf J(f_2),\mathbf J(f_3)$ | 单元映射的 Jacobian **矩阵** | $\mathbf J_T$ | 换名 | |
| $\mathbf r_1,\mathbf r_2(,\mathbf r_3)$ | Jacobian 矩阵的行向量 | $\mathbf J_T$ 的行 | 换名 | 局部单射化为 "行向量线性无关" |
| $D^u_{ij},D^v_{ij}$ | 求导后的基函数乘积 | 基函数的偏导 | 换名 | |
| $\Omega_2,\Omega_3$ | 参数域 $\{0\le u,v(,w)\le1\}$ | **不是**图像域 $\Omega$ | 仅该论文 | 与其混淆会得出错误的积分域 |
| $S_2(\mathbf c,\delta)$ / $S_3$ | 位移有界时可取到的 Jacobian 行向量区域 | 无 | 仅该论文 | |
| $BS,BD,BP,BC$ | $2$D 的矩形 / 旋转方形 / 多边形 / 圆形包围区域 | 无 | 仅该论文 | |
| $BTS,BTD,BTX,BTY,BTZ,BTO,BTP,BSP$ | $3$D 的各类包围区域 | 无 | 仅该论文 | |
| $\delta$ (行 $106$、行 $323$ 等) | 控制点位移**界** ($\lvert\delta_{ij}\rvert\le\delta$) | $\delta_{\mathbf c}$ | 换名 | **该文 $\delta$ 不是格宽**; 与 $4.1$ 节 `1999` 的格宽 $\delta$ 同字母反义， 正文引用时两者都不得照抄 |
| $\delta_x,\delta_y(,\delta_z)$ | 逐轴位移最大值 $\max\lvert\Delta x_{ij}\rvert$ 等 | $\delta_{\mathbf c}$ 的分量 | 换名 | 本文件不用 "$\delta+$ 轴" 写法， 见正文第 $6$ 节 |
| $K_2,K_3$ | 逐轴条件的常数 | $\kappa_2,\kappa_3$ | 换名 | 数值见本文件第 3 节 |
| $A_2,A_3$ | 球形条件的常数 | $\varkappa_2,\varkappa_3$ | 换名 | 数值见本文件第 3 节 |
| $g_2,g_3$ | 极大化以求常数的辅助函数 | 无 | 仅该论文 | |
| $M_2,M_3$ | 把控制点规范化的仿射变换 | 无 | 仅该论文 | |
| $\phi'_{ij},\Delta\phi'_{ij},\delta'_x,\dots$ | 规范化后的位置 / 位移 / 逐轴最大值 | 无 | 仅该论文 | |

### 4.3 `2001` Schnabel: A Generic Framework for Non-rigid Registration Based on Non-uniform Multi-level FFDs

来源: `materials/reference/2001_Schnabel_A_Generic_Framework_for Non-rigid_Registration_Based_on_Non-uniform_Multi-level_Free-Form_Deformations.md`

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $\mathbf T(x,y,z)$ | 总变换 | $T^{-1}$ | **逆** | 全文**未声明方向**, 亦未提插值 / 重采样约定 |
| $\mathbf T_{\mathrm{global}}$ | 全局部分 | $W_{\Theta}$ | 逆 | |
| $\mathbf T_{\mathrm{local}}$ | 局部 FFD 部分 | $\mathbf u_{\mathrm{FFD}}$ | **逆** | |
| $\mathcal C$ | 目标函数 | $J(\Phi)$ | 换名 | |
| $\mathcal C_{\mathrm{similarity}}(\mathcal I_A,\mathbf T(\mathcal I_B))$ | 相似度项 | $\mathcal S(I_{\mathrm{f}},I_{\mathrm{m}}\circ T)$ | 逆 | 该文把 $\mathbf T$ 作用在**图像**上， 与式 (1) 作用于坐标矛盾 |
| $\mathcal I_A,\mathcal I_B$ | 图像对 | $I_{\mathrm{f}},I_{\mathrm{m}}$ | 换名 | **该文从未说明谁是参考**; 按式 (2) 的实参顺序推 $\mathcal I_A$ $=$ 参考 |
| $\mathcal C_{\mathrm{deformation}}(\mathbf T)$ | 形变代价 $=$ $3$D 薄板弯曲能 | $\mathcal R_{\mathrm{bend}}$ | 换名 | |
| $\lambda$ | 形变代价权重 (该文取 $0$) | $\lambda$ | = | 该文论证可以取 $\lambda=0$ |
| $\Phi^1,\dots,\Phi^H$ | 各层控制点网格 | $\Phi^1,\dots,\Phi^L$ | 换名 | |
| $H$ | 多分辨率**层数** | $L$ | 换名 | **该文的 $H$ 同时又是 Shannon 熵** (行 $71$); 本文件把层数改记 $L$, 熵保留 $H$ |
| $\mathbf T^h_{\mathrm{local}}$ | 第 $h$ 层的局部变换 | 第 $L$ 层的 $\mathbf u_{\mathrm{FFD}}$ | 逆 | 该文多分辨率是**求和** ($\sum_h$), `2006` 是**复合** ($\circ$), 两者不可混用 |
| $\phi_{i,j,k}$ | 控制点 | $\phi_{\mathbf i}+\mathbf c_{\mathbf i}$ | 换名 | |
| $\Phi_{i,j,k}$ | 控制点的**局部 B 样条支撑域** | 无 (本文件用 $I_\Phi$ 记指数集) | 仅该论文 | **该文的 $\Phi$ 不是参数集合** |
| $\mathcal S(\phi_{i,j,k})$ | 控制点状态 $\in\{$active, passive$\}$ | 无 | 仅该论文 | 非均匀性靠冻结部分控制点实现， **不是** NURBS 式结点向量 |
| $\mathcal M$ / $M$ | 判定状态的局部统计量 (多态) | 无 | 仅该论文 | 同一字母时而花体时而正体 |
| $\epsilon$ | 状态判定阈值 | $\varepsilon$ | 换名 | |
| $H=-\sum p(a)\log p(a)$ | Shannon-Wiener 熵 (参考图像的测度) | $H$ | = | 与层数 $H$ 撞车， 见上 |
| $\sigma$ | 局部灰度方差 (参考图像的测度) | 无 | 仅该论文 | |

### 4.4 `2003` Kybic: Fast Parametric Elastic Image Registration

来源: `materials/reference/2003_Kybic_Fast_Parametric_Elastic_Image_Registration.md`

这是七篇里**方向最清楚**的一篇， 与本文件约定一致. 标题里的 "elastic" **不代表** Lamé 常数弹性正则化: 该文的模型是参数化 B 样条， 正则化只有虚拟弹簧， 全文无 $\mu,\lambda$ 弹性系数.

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $f_r(\mathbf i)$ | 参考图像， 离散 | $I_{\mathrm{f}}$ | 换名 | |
| $f_t(\mathbf i)$ | 测试图像， 离散 | $I_{\mathrm{m}}$ | 换名 | 行 $33$ 与行 $43$ 对 "谁是谁的形变版本" 表述矛盾 |
| $f_t^c(\mathbf x)$ | 测试图像的连续 (B 样条插值) 版本 | $I_{\mathrm{m}}$ | 换名 | |
| $f_w(\mathbf x)=f_t^c(\mathbf g(\mathbf x))$ | 重采样后的测试图像 | $I_{\mathrm{m}}\circ T$ | 换名 | |
| $\mathbf g(\mathbf x)$ | 待求的对应 (形变) 函数， 参考 $\to$ 测试 | $T$ | 换名 | 方向与本文件一致， 是全库唯一直说的 |
| $\mathbf i\in I$ | 离散像素坐标， 与像素坐标集合 | $\mathbf i\in\Omega_{\mathbb Z}$ | 换名 | **该文的 $I$ 一符四义**: 坐标集合、$\lVert I\rVert$ 基数、$I_b$ 图像系数索引集、$I_c$ 形变系数索引集 |
| $\lVert I\rVert$ | 像素数 (准则归一化) | $\lvert\Omega_{\mathbb Z}\rvert$ | 换名 | 行 $40$ 与行 $191$ 的范数记号写法不一致 |
| $N$ | 数据维数 | $d$ | 换名 | 本文件不用 $N$ 表示维数 |
| $G$ | 容许形变函数的空间 | 无 | 仅该论文 | |
| $E(\mathbf g)$ | 待最小化的准则 | $J(\Phi)$ | 换名 | |
| $e_{\mathbf i}$ | 逐像素灰度差 | 无 | 仅该论文 | |
| $b_{\mathbf i}$ | 插值测试图像的 B 样条系数 | 无 | 仅该论文 | **与形变参数是两套系数** |
| $\beta_n$ | 图像模型的 B 样条张量积 | $B_l$ | 换名 | 该文的 $n$ 是**次数**; 与博士论文的 $\beta^{(3)}$ 同一族 |
| $\mathbf c_{\mathbf j}$ | 形变参数 (形变的 B 样条系数) | $\mathbf c_{\mathbf i}$ / $\Phi$ | 换名 | |
| $\varphi_{\mathbf j}(\mathbf x)$ | 形变模型的基函数 | $B$ 张量积 | 换名 | |
| $n_{\mathrm{m}}$ | 形变样条的次数 | 无 | 仅该论文 | 次数记号， 与网格规模无关 |
| $\mathbf h$ | **结间距** (knot spacing) | $\mathbf h$ | = | 本文件格宽符号沿用此篇; 行 $102$ 的定义句符号被 OCR 丢弃 |
| $N_{pix},N_{cnt},N_{tot}$ | 求值点数 / 单点基函数数 / 参数总数 | 无 | 仅该论文 | |
| $\mathbf c^{(i)},\Delta\mathbf c^{(i)}$ | 第 $i$ 次迭代的参数估计与更新量 | $\Phi_t$ | 换名 | |
| $\nabla_{\mathbf c}E,\nabla^2_{\mathbf c}E$ | 准则的梯度与 Hessian | $\nabla_\Phi J$ | 换名 | |
| $\mu$ | 梯度下降步长 | $\alpha$ | 换名 | |
| $\mu_{\mathrm{f}},\mu_{\mathrm{f}}'$ | 步长的放大 / 缩小因子 | 无 | 仅该论文 | |
| $\mu^*$ | 二次模型估计的最优步长 | 无 | 仅该论文 | |
| $\alpha$ | 二次模型中的曲率系数 | 无 | 仅该论文 | **该文的 $\alpha$ 不是步长**; 本文件的步长符号与此相反 |
| $\alpha_i$ | 第 $i$ 根虚拟弹簧的刚度 | 无 | 仅该论文 | $E_s=\sum_i\alpha_i\lVert\mathbf g(\mathbf x_i)-\mathbf z_i\rVert^2$ |
| $E_s,E_c=E+E_s$ | 弹簧能量与增广准则 | 无 | 仅该论文 | 半自动 (地标) 配准用 |
| $\mathbf x_i,\mathbf z_i$ | 地标在参考 / 测试图像中的位置 | 无 | 仅该论文 | 该文的 $\mathbf x$ 兼作坐标、试探步与地标 |
| $n_c$ | 参数网格规模 | $\mathbf m$ | 换名 | |
| $\varepsilon$ | 停止阈值 | $\varepsilon$ | = | |
| $\varpi$ | 变形恢复误差 (warping index) | 无 | 仅该论文 | 评价指标， 非优化目标 |
| $\mathbf g^*$ | 真实 (ground-truth) 形变 | 无 | 仅该论文 | |
| $r$ | 随机形变的 Sobolev 光滑指数 | 无 | 仅该论文 | 与 $\alpha=r-0.5$ 中的 $\alpha$ 又是第三义 |

### 4.5 `2006` Rueckert: Diffeomorphic Registration Using B-Splines

来源: `materials/reference/2006_Rueckert_Diffeomorphic_Registration_Using_B-Splines.md`

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $\mathbf T(\mathbf x)$ | FFD 变换 | $T^{-1}$ | **逆** | 全文**未声明方向**; 且式 (1) **漏了恒等项** $\mathbf x+$, 故其 $\mathbf T$ 实际只是位移和 |
| $\mathbf c_{i+l,j+m,k+n}$ | 控制点 (式 (1) 中即位移) | $\phi_{\mathbf i}+\mathbf c_{\mathbf i}$ | 换名 | 该文符号含糊于 "位置" 与 "位移" 之间 |
| $B_l(u),B_{\mathrm{m}}(v),B_n(w)$ | 三次 B 样条基 | $B_l$ | = | |
| $i,j,k$ / $u,v,w$ | 所在单元索引 / 单元内坐标 | $\mathbf i$ / $u_r$ | = | **两者在该文中均未定义**, 需由 `1999` 行 $47$ 导入 |
| $\mathbf T_i(x,y,z)$ | 多分辨率 (求和) 中第 $i$ 个单层 FFD | 第 $L$ 层的 $\mathbf u_{\mathrm{FFD}}$ | 逆 | 式 (2) 是**求和**; 式 (4) 是**复合**, 两者共用字母 $\mathbf T$; 层下标 $i$ 又与本文件的控制点索引 $\mathbf i$ 撞名 |
| $\mathbf T_n\circ\cdots\circ\mathbf T_1$ | 微分同胚的复合变换 | $T$ (复合形式) | 逆 | 该文自称与多分辨率 FFD 的区别 "fundamental"; 复合次序为 $\mathbf T_n$ 最外层 |
| $\mathcal P$ | 非微分同胚软约束惩罚 | $\mathcal R_{\mathrm{soft}}$ | 换名 | 式 (3) 的 $\lvert J\rvert\le\gamma$ 分支在 $\lvert J\rvert=\gamma$ 处取 $-1$, 与 $0$ 分支不连续， 疑为原文笔误或转录丢符号， 引用前须核对原文 PDF |
| $\gamma$ | Jacobian 行列式阈值 (该文取 $0.3$) | $\gamma$ | = | 该文只对 $\lambda$ 做了敏感性分析， 未做 $\gamma$ |
| $\lvert J(x,y,z)\rvert$ | **Jacobian 行列式** | $\det\mathbf J_T$ | 换名 | 该文明确说 $\lvert J\rvert$ 是行列式， 而 $J$ 通常是 Jacobian 矩阵; `2013` 行 $72$ 专门警告过这两者常被混用. 本文件强制写 $\det$ |
| $\mathcal C$ | 目标函数 | $J(\Phi)$ | 换名 | 该式在原文中**未编号** |
| $\mathcal I$ | 相似度项 ($=$ 归一化互信息) | $\mathcal S$ | 换名 | 该文用 $\mathcal I$ 表示**标量相似度值**, 而 $I$ 在文献中多指图像 |
| $\lambda$ | 相似度与惩罚的权重 (该文取 $0.01$) | $\lambda$ | = | |
| $\Delta\mathbf c_{i,j,k}$ | 控制点位移 | $\mathbf c_{\mathbf i}$ | 换名 | |
| $\delta_x,\delta_y,\delta_z$ | 逐轴位移最大值 | $\delta_{\mathbf c}$ 的分量 | 换名 | |
| $K$ | 单射性常数 (该文取 $K\approx2.48$), 界为 $1/K$ | $\kappa_3$ | 换名 | 该文只搬了 $3$D 逐轴常数， `2000` 的 $2$D 常数与球形常数均未出现; $1/2.4795=0.4033$ 被写作 "约 $0.40$". 行 $61$ 指出该界对真实形变太小， 故改用 FFD 复合 (式 (4)) 而不是单层大位移 |
| $SI_{\mathrm{m}}$ | 第 $m$ 个解剖结构的相似度指数 | 无 | 仅该论文 | 评价指标 |
| $\mathcal S_a^m,\mathcal S_b^m$ | 两套分割标签 | 无 | 仅该论文 | 与相似度函数 $\mathcal S$ 撞名 |
| $n(\cdot)$ | 标签集体素数 | 无 | 仅该论文 | |

### 4.6 `2013` Sotiras, Davatzikos & Paragios: Deformable Medical Image Registration: A Survey

来源: `materials/reference/2013_Paragios_Deformable_Medical_Image_Registration_A_Survey.md` (正文为行 $1$–$738$)

> **该文件的 OCR 大量丢失行内公式符号**, 因此下表中若干 "该论文符号" 是从式 (1) 与上下文**反推**的. 空白不等于原文没有符号.

该文**唯一给出 forward / backward 取舍论证** (行 $47$–$51$), 是判断其他论文方向问题的权威依据; 但其自身记号**故意不统一** (行 $619$ 明说为了减少记号冗余), 且其 $T$ 是**图像**而非变换.

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $S$ | 源图像 (source / moving) | $I_{\mathrm{m}}$ | 换名 | 原文该符号被 OCR 丢弃 |
| $T$ | **目标图像** (target / fixed) | $I_{\mathrm{f}}$ | **换名** | **最危险的一行**: 同一字母在 `1999`/`2001`/`2006`/博士论文中都是变换; 照抄必错 |
| $\Omega$ | 两幅图像共同的域 | $\Omega$ | = | 原文该符号被 OCR 丢弃 |
| $W$ | 联系两幅图像的变换 | $T$ | 换名 | 该文方向 target $\to$ source, 即 backward, 与本文件**一致** |
| $W(\mathbf x)=\mathbf x+\mathbf u(\mathbf x)$ | 恒等 $+$ 位移 | $T=\mathbf x+\mathbf u$ | 换名 | 写法与本文件一致， 仅字母不同 |
| $\mathbf u(\mathbf x)$ | 位移场 | $\mathbf u$ | = | 在 §II-B3 又兼指 FFD 的位移场 |
| $\mathcal M(T,S\circ W)$ | 匹配准则 (亦称 distance measure) | $\mathcal S(I_{\mathrm{f}},I_{\mathrm{m}}\circ T)$ | 换名 | |
| $\mathcal R(W)$ | 正则项 | $\mathcal R$ | = | |
| $\mu,\lambda$ | **Lamé 第一 / 第二系数** (Navier-Cauchy) | 不进主表 | 仅该论文 | **与 `1999`/`2003` 的 $\mu$ (步长)、`1999`/`2001`/`2006` 的 $\lambda$ (权重) 正面撞车**; 因主表不含弹性模型， 本文件不为它让位， 仅在此登记 |
| $\mathbf F(\mathbf x)$ | 驱动力场 | 无 | 仅该论文 | |
| $\mu_{\mathrm{f}},\lambda_{\mathrm{f}}$ | 粘性系数 | 无 | 仅该论文 | |
| $\mathbf v$ | 速度场 | 无 | 仅该论文 | |
| $\Delta,\Delta^2$ | 扩散模型用 Laplacian; 曲率模型用双调和算子 | $\nabla^2$; 双调和写 $(\nabla^2)^2$ | 换名 | **该文的 $\Delta$ 就是本文件禁用的 Laplacian 记法** (正文第 $6$ 节); 另有第四义: SGD 的随机扰动向量 $\boldsymbol\Delta$ (行 $660$) |
| $t$ | LDDMM 流参数 $t\in[0,1]$ **与** 迭代序号 | 仅迭代序号保留 | 换名 | **同一符号两义** |
| $\mathbf v_t,\lVert\cdot\rVert_V,V,D$ | 时变速度场 / $V$ 空间范数 / 速度场空间 / 微分算子 | 无 | 仅该论文 | |
| $\mathbf p_i,\phi(\lVert\mathbf x-\mathbf p_i\rVert),\omega_i,N$ | RBF 中心 / 核函数 / 权重 / 个数 | 无 | 仅该论文 | 该文的 $\phi$ 是 RBF 核， 与 `1999` 的控制点 $\phi$ 撞名 |
| $G=K_x\times K_y\times K_z$ | FFD 控制网格 | $I_\Phi$ | 换名 | 与 MRF 图 $\mathcal G$ 撞名 |
| $K_x,K_y,K_z$ | 网格维数 | $\mathbf m$ | 换名 | 与地标集 $\mathcal K$ 撞名 |
| $N_x\times N_y\times N_z$ | **图像尺寸** | 图像尺寸 | 换名 | 该文行 $254$ 却拿它当**格宽除数** ($i=\lfloor x/N_x\rfloor-1$), 量纲上不成立; 本文件改用 $\mathbf h$ |
| $\mu_x,\mu_y,\mu_z$ | 单元内局部坐标 | $u_1,u_2,u_3$ | 换名 | **该文的 $\mu$ 在此又是第三义** |
| $\mathbf d_{i+l,j+m,k+n}$ | 控制点**位移** | $\mathbf c_{\mathbf i}$ | 换名 | |
| $a_i,p_i,\sigma_i,G_{a_i,\sigma_i}$ | 多仿射模型的锚点 / 重要性 / 距离参数 / Gaussian | 无 | 仅该论文 | |
| $\mathcal K=\{\kappa_1,\dots\},\Lambda=\{\lambda_1,\dots\}$ | 两组地标 | 无 | 仅该论文 | **该文的 $\lambda$ 在此是地标元素**, 与 Lamé 系数、正则权重三义 |
| $\Omega_S,\Omega_T$ | 源域与目标域 | $\Omega_{\mathrm{m}},\Omega_{\mathrm{f}}$ | 换名 | 顺序须按方向重排 |
| $A$ | 结构张量 (Harris 角点) | 无 | 仅该论文 | 与 `1999` 的 "图像 $A$" 撞名 |
| $R_\alpha(\mathbf p),\alpha$ | Rényi 熵及其阶 | 无 | 仅该论文 | $\alpha$ 在该文还是 Harris 权重， 又是优化步长 |
| $\boldsymbol\theta$ | 变换参数向量 | $\Theta$ 或 $\Phi$ | 换名 | |
| $\alpha_t,\mathbf g_t(\boldsymbol\theta_t)$ | 第 $t$ 次迭代的步长与搜索方向 | $\alpha_t,\mathbf g_t$ | = | 本文件步长符号 $\alpha$ 取自此处 |
| $\beta_t$ | 共轭梯度的组合权重 | 无 | 仅该论文 | |
| $H^{-1},\hat H^{-1}$ | (近似) 逆 Hessian | 无 | 仅该论文 | |
| $J$ | 残差的 **Jacobian 矩阵** ($\hat H=2J^TJ$) | 无 | 仅该论文 | 与 $\mathbf J_T$ **不是**同一对象 (前者对参数求导， 后者对坐标求导); 又与 `1999` 的目标函数 $J$ 撞名 |
| $\zeta$ | Levenberg-Marquardt 阻尼权重 | 无 | 仅该论文 | |
| $\mathcal G=\{\mathcal V,\mathcal E\},\mathcal L,\mathcal U_p,\mathcal P_{pq},l_p^\star$ | 离散优化的 MRF 图 / 标签集 / 一元势 / 二元势 / 最优标签 | 无 | 仅该论文 | 离散化路线， 与主表的连续优化并列但不进主表; 该文的 $l_p^\star$ 又占用了基函数下标 $l$ |
| $\lvert J\rvert$ | Jacobian 行列式 ($>0$ 保拓扑) | $\det\mathbf J_T$ | 换名 | 该文**未给行列式任何符号**, 只写了一对竖线 |

### 4.7 `庄吓海博士论文` (§3.2 配准框架)

来源: `materials/reference/庄吓海博士论文-4.2-registration-framework.md`

> 文件名写 `4.2`, 实际内容是 **§3.2**. 该文方向与记号集合与本文件**最接近**, 是全库第二篇可直接对齐的文献.

| 该论文符号 | 该论文中的含义 | 本文件符号 | 关系 | 冲突备注 |
|---|---|---|---|---|
| $I_r$ | 参考图像 | $I_{\mathrm{f}}$ | 换名 | |
| $I_{\mathrm{f}}$ | 浮动图像 | $I_{\mathrm{m}}$ | **换名** | **该文的 $I_{\mathrm{f}}$ 恰是本文件的 $I_{\mathrm{m}}$**, 反之亦然; 引用时必须逐字替换， 不能沿用字母 |
| $T$ | 浮动图像的变换 | $T$ | **=** | 方向与形制均与本文件一致 (行 $122$ 用 $I_{\mathrm{f}}(T(x))$, 即 gather) |
| $S(I_r,I_{\mathrm{f}},T)$ | 泛相似度函数 | $\mathcal S(I_{\mathrm{f}},I_{\mathrm{m}}\circ T)$ | 换名 | |
| $x$ | 重叠区中的采样点 | $\mathbf x$ | = | 该文正体 / 斜体混用 ($x$ 与 $\mathrm x$) |
| $V,\lvert V\rvert$ | 重叠区体积与其基数 | $V$ | = | |
| $S_{\mathrm{MSID}}$ | 均方差度量 | $\mathcal S_{\mathrm{SSD}}$ | 换名 | 与本文件代码实现 (均方) 一致 |
| $S_{\mathrm{CC}}$ | 相关系数度量 | $\mathcal S_{\mathrm{CC}}$ | 换名 | 该文的 $a,b$ 在此是**求和哑标**, 而行 $127$ 的 $a,b$ 是灰度仿射关系 $I_1\approx bI_2+a$ 的系数: 三行内两义 |
| $\overline{I}_r,\overline{I}_{T,f}$ | 平均灰度 | $\overline{I}$ | 换名 | |
| $\mathrm{MI},\mathrm{NMI},H,p(r,f)$ | 互信息 / 归一化互信息 / 熵 / 概率分布 | $\mathrm{MI},\mathrm{NMI},H,p(f,m)$ | =, 但**哑标换名** | 前三个符号对应; $p$ 的哑标必须换 —— 该文的 $r$ 是 reference 图、$f$ 是 floating 图, 而本文件的 $f$ 是**固定**图, 若原样照抄, 同一个 $f$ 在正文里会指两幅不同的图 (与行 $628$ 同一个陷阱) |
| $S_{\mathrm{GD}},A_d,s$ | 梯度差度量 / 梯度差方差 / 尺度因子 | 无 | 仅该论文 | |
| $S_{\mathrm{NV}},\theta_x,e,\varepsilon$ | 法向量相似度 / 夹角 / 余弦指数 / 正则常数 | 无 | 仅该论文 | 该文的 $\varepsilon$ 在此**不是**停止阈值 |
| $\phi(\mathrm x),g,h_d,H_d,o_d$ | 局部相位 / 带通滤波 / 奇对称滤波 / 频域形式 / 局部朝向 | 无 | 仅该论文 | **该文的 $\phi$ 在 §3.2.3 是局部相位**, 与 §3.2.2 的控制点 $\phi$ 同字母两义 |
| $\beta^{(3)}(a)$ | 三次 B 样条核 (分段写法) | $B_l$ | 换名 | 同一族函数， 但索引含义不同: 该文索引是**核参数**, 本文件索引是**基函数编号** |
| $T(\mathbf x)=\mathbf x+\sum_{ijk}\mathbf c_{ijk}\prod\beta^{(3)}((\cdot-\phi_{ijk})/l_{(\cdot)})$ | FFD 变换 | $T=\mathbf x+\sum B\mathbf c$ | **=** | 该文把位移与控制点**分开记** ($\mathbf c$ 位移、$\phi$ 坐标), 与本文件一致 |
| $\mathbf c_{ijk}$ | 控制点位移 | $\mathbf c_{\mathbf i}$ | = | |
| $\phi_{ijk}$ | 控制点坐标 | $\phi_{\mathbf i}$ | = | |
| $l_x,l_y,l_z$ | 网格间距 | $\mathbf h$ | 换名 | 该文是全库**唯一无歧义**的格宽记号 |
| $G_i,V_i,n$ | 第 $i$ 个局部仿射变换 / 其作用区域 / 区域数 | 无 | 仅该论文 | 局部仿射不进主表 |
| $T=T_1\circ\cdots\circ T_N$ | 局部仿射的微分同胚复合 | 无 | 仅该论文 | 与 `2006` 式 (4) 同构 |
| $L(i),l,R(i),\nabla\mathcal C_i,r$ | 步长递减正则化方案 | 无 | 仅该论文 | 该文的 $r$ 是**优化**正则率， 不是形变正则化 |
| $P_{00},P_{0n},P_{10}$ | Powell 共轭方向法的位置 | 无 | 仅该论文 | |
| DOF ($6/9/15$) | $3$D 刚性 / 相似 / 仿射的自由度 | 见本文件第 3 节 | 换名 | 该文写 $6/9/15$, 与常用约定 ($6/7/12$, 本文件第 3 节) 不同; 引用该文具体数字时以该文为准 |



## 5. 术语中英对照表

`中文` 列是本项目**指定采用**的唯一译法. `别名与出处` 列记录材料中出现过的其他说法， 以便写正文时判断某个说法是否需要改写.  
只收录会在正文反复出现的概念术语.

| 英文 | 中文 (采用) | 别名与出处 |
|---|---|---|
| registration | 配准 | 注册 (通用软件译法) |
| rigid / affine registration | 刚性 / 仿射配准 | 线性配准 (linear registration); **本文档不把这一族叫"线性变换"**, 类名一律用 仿射 |
| non-rigid, deformable registration | 形变配准 | 非刚性配准、可变形配准、弹性配准. `1999` 标题用 nonrigid, `2013` 标题用 deformable |
| free-form deformation (FFD) | 自由形变 | 自由形状变换 (笔记 $7.3.4$)、自由变形. **自由形变 指控制点排成规则网格这一模型， B 样条只是它的一种基函数选择**: 原文最早用 Bernstein 多项式， 医学图像配准改用三次 B 样条. 正文写 "基于样条的非线性变换" 时， 类别按控制点怎么排划分， 不按基函数划分 |
| transformation | 变换 | 映射 (mapping)、变形. 坐标层面用 变换， 图像层面用 重采样 |
| coordinate map | 坐标映射 | |
| control point | 控制点 | 该词的另一个来源是 landmark, 两者本文件区分使用 |
| landmark / pseudo-landmark | 地标 / 伪地标 | 伪地标 见笔记 $7.3.2$ |
| control lattice, control mesh | 控制网格 | 控制点网格、控制晶格 |
| displacement field | 位移场 | 形变场 (deformation field) 指 $\mathbf u$; **本文件不再使用"形变场"这个说法** |
| fixed image | 固定图像 | 参考图像 (reference, 博士论文)、目标图像 (target, `2013`)、基准图像 |
| moving image | 浮动图像 | 源图像 (source, `2013`)、测试图像 (test, `2003`) |
| forward mapping | 正向映射 | 前向映射、推送 (push-forward). `2013` 行 $47$ |
| backward mapping | 反向映射 | 逆向映射、拉回 (pull-back)、gather. `2013` 行 $47$; 本文件采用 backward |
| resampling | 重采样 | 重取样 |
| interpolation | 内插 | 插值. 笔记 $7.1$ 用 内插， 代码与多数文献用 插值; 本文件一律用 内插 |
| nearest neighbor interpolation | 最邻近内插 | 最近邻插值 |
| bilinear interpolation | 双线性内插 | 双线性插值 |
| bicubic interpolation | 双三次内插 | 双三次插值 |
| similarity measure | 相似度度量 | 相似度、相似性、相似性测度、匹配准则 (`2013` 的 matching criterion) |
| squared sum of intensity differences (SSD) | 灰度平方差之和 | 平方差之和. 注意 `1999` 式 (9) 名实不符 (它开了方) |
| correlation coefficient (CC) | 相关系数 | 互相关系数 |
| mutual information (MI) | 互信息 | |
| normalized mutual information (NMI) | 归一化互信息 | 标准互信息 |
| joint histogram | 联合直方图 | |
| joint / marginal entropy | 联合熵 / 边缘熵 | |
| regularization | 正则化 | 规则化、规整化 |
| regularization term / penalty term | 正则项 / 惩罚项 | 罚项 |
| bending energy | 弯曲能 | 弯曲能量、弯曲势能. `1999` 式 (5) |
| smoothness constraint | 光滑性约束 | 平滑约束 |
| thin-plate spline (TPS) | 薄板样条 | 薄板样条函数 |
| radial basis function (RBF) | 径向基函数 | |
| B-spline | B 样条 | B-样条、B 样条函数 |
| basis function | 基函数 | |
| knot | 结点 | 节点. 本文件用 结点 |
| knot spacing | 结间距 | 网格间距. 本文件把控制网格的间距叫 格宽 ($\mathbf h$) |
| support (local support) | 支撑 (局部支撑性) | 支撑域、支撑集 |
| injectivity / local injectivity | 单射性 / 局部单射性 | 局部单射性 亦称 局部一一性 |
| folding | 折叠 | 褶皱 (笔记 $7.3.1$)、翻转; 呼应 Jacobian 行列式为负 |
| Jacobian matrix | Jacobian 矩阵 | 雅可比矩阵. 人名按 `writing_guide.md` 保留原文 |
| Jacobian determinant | Jacobian 行列式 | 雅可比行列式; 必须与 Jacobian 矩阵区分 |
| diffeomorphism | 微分同胚 | 微分同胚映射 |
| topology preservation | 拓扑保持 | 保拓扑性 |
| multi-resolution / multi-level | 多分辨率 / 多层级 | 多尺度; 两者本文件不再区分 |
| hierarchical | 分层的 | 层次化的 |
| non-uniform | 非均匀 | 非均匀的、非等距的 |
| optimization | 优化 | 最优化 |
| gradient descent | 梯度下降 | 最陡下降 |
| conjugate gradient | 共轭梯度 | |
| step size | 步长 | 步长因子、增益 |
| cost function / objective function | 目标函数 | 代价函数、能量函数、代价泛函 |
| degrees of freedom (DOF) | 自由度 | |
| intensity | 灰度 | 强度. 医学影像语境一律用 灰度 |
| warping index | 形变恢复误差 | `2003` 专用评价指标 |
| elastic registration | 弹性配准 | 与 形变配准 有混用: 狭义的弹性配准指以 Lamé 常数建立的弹性体模型 (`2013` 行 $87$), 而 `2003` 标题中的 "elastic" 并非此义 |
| viscous fluid | 粘性流体 | |
| diffusion registration | 扩散配准 | |
| curvature registration | 曲率配准 | |
| locally affine / poly-affine | 局部仿射 / 多仿射 | `2013` §II-B5 |
| Markov random field (MRF) | 马尔可夫随机场 | 与图割 (graph cut) 一起构成离散优化路线 |
