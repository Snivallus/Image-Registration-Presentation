# 医学影像分析与应用 — 形变配准汇报

本仓库是《医学影像分析与应用》课程汇报的全部材料与工程实现.   
主题为 **FFD (Free-Form Deformation) 自由形变配准**，  
依据 `materials/` 中老师提供的论文与要求组织.   
中文文档的撰写遵循 `materials/writing_guide.md`，本文件亦不例外. 

汇报的 visual aids 由两部分构成:

- ① 用一份 HTML slides 介绍 FFD 的概念、公式和 $2$D 交互式代码演示
- ② 模仿 Stanford CS336 的 "executable lecture" 风格，使用 edtrace 展示 $3$D 交互式代码演示



## 1. 目录结构

```bash
医学影像分析与应用/
├── README.md              # 本文件: 整体规划、环境、运行方式
├── docs/                  # 理论文档: 配准框架 + FFD, 按章分文件
│   ├── ch1_registration_basics.md          # 第一章 基础知识 (已完成, 本仓库维护)
│   ├── ch2_free_form_deformation.md        # 第二章 自由形变 (交给他人撰写)
│   ├── img/                                # 各章插图: 论文/笔记裁剪图 + 自绘生成图
│   ├── make_fig1.py                        # §$1$–§$3$ 插图的生成脚本 (自绘 + 拼版)
│   ├── make_fig4.py                        # §$4$ 主例两张拼版图的生成脚本
│   └── make_fig2.py                        # 第二章插图的生成脚本 (自绘 + 拼版)
├── data/                  # 出图用的原始扫描件
│   └── DIP 2.20(a) (chronometer 3600x2808).tif     # §$3$ 三方法对比图的原始扫描件
├── materials/             # 老师提供的论文、课程笔记、作业代码
│   ├── writing_guide.md                            # 中文文档撰写风格规范
│   ├── notation_guide.md                           # 符号与术语规范 (正文以此为准)
│   ├── presentation_requirement.md                 # 汇报要求 (逐条分解为三部分要点)
│   ├── 1999_MI_FFD_by_Rueckert.pdf          		# NMI + FFD
│   ├── 2000_Injectivity_FFDs.pdf            		# 单射性 / 折叠
│   ├── 2001_Schnabel_multi-level FFD.pdf    		# 多分辨率
│   ├── 2003_kybic_implementation_SSD_BSpline.pdf   # SSD + B 样条
│   ├── 2006_DiffeomorphicFFD.pdf            		# 微分同胚
│   ├── 2012_paragios_def_reg_survey.pdf     		# 形变配准综述
│   ├── 庄吓海博士论文-4.2-registration-framework.pdf # 配准框架
│   ├── 主题要求_Deform_FFD_Reg.pptx          		 # 汇报要求
│   ├── reference/                           		# 论文转录 (md, 可检索) + 抽出的插图
│   └── notes/                               		# 课程笔记 + 作业实现
├── lectures/              # edtrace "Python as slides": 讲代码
│   ├── ffd_registration.py                  # FFD 内核 (纯 numpy; HTML demo 也用它)
│   ├── test_ffd.py                          # FFD 内核的正确性检查
│   ├── template/                            # CS336 范例讲义 + 其图片 (模板，非本汇报内容)
│   ├── run_lecture.py                       # 运行包装
│   ├── var/traces/                          # 生成的 trace
│   └── index.html / viewer.html             # edtrace 查看器外壳
└── deck/                  # HTML 幻灯片: 讲概念 + 交互演示
    ├── tools/fetch_vendor.py                # 本地化第三方资源 (Pyodide/Reveal/MathJax)
    └── vendor/                              # 下载产物
```



## 2. 演示形式规划

### 2.1 两条轨道

| | HTML deck (`deck/`) | edtrace Python slides (`lectures/`) |
|---|---|---|
| 承担内容 | 概念、公式、FFD 交互演示 | 真实医学影像上的完整程序演示 |
| 语言 | HTML + JS + Pyodide | Python |
| 交互 | 可运行可编辑的代码块、拖动控制点 | 逐行步进、`@inspect` 展开数组 |
| 依赖 | 浏览器 (离线可用，资源已本地化) | 本地 Python + SimpleITK |
| 何时用 | 第 $1$–$4$ 段 | 第 $5$ 段，只切换一次 |



### 2.2 章节规划

理论文档按章分成两个文件: 第一章 `docs/ch1_registration_basics.md` (本仓库维护)，第二章 `docs/ch2_free_form_deformation.md` (交给他人撰写).

第一章 (基础知识) 已定下 $8$ 节:

| 节 | 内容 |
|---|---|
| 1 | 配准问题与术语 |
| 2 | 配准框架: 五要素、目标函数、正向/反向映射 |
| 3 | 图像内插: 最邻近 / 双线性 / 双三次, 以及内插在配准里的三个位置 |
| 4 | 变换模型: 仿射 (刚性、相似、仿射)、局部仿射、基于样条的非线性变换 (薄板样条、B 样条 FFD)、其他非线性变换 |
| 5 | 相似度度量: SSD / CC / MI / NMI |
| 6 | 正则化与弯曲能 |
| 7 | 优化: 梯度下降 / Powell / 多分辨率 |
| 8 | 小结与接口 |

第一章的插图按 **`fig1_<节号>_<英文名>.png`** 命名: 前缀里的数字就是图所在的节号, 例如第 $4$ 节的图一律 `fig1_4_*`. 同一节下有多张图时靠英文名区分 (如 `fig1_4_before_registration`、`fig1_4_affine_table`). §$1$ 与 §$4$ 在正文里都排在最前, 因此各节的图依次是 `fig1_1_*` (§$1$)、`fig1_2_*` (§$2$)、…、`fig1_8_*` (§$8$). **面板编号每张图各自从 (a) 重新起算**; 正文指代子图时若可能与其他图混淆, 冠上图号写成 "图 $4.4$ (b)" 的形式.  
自绘与拼版的图由 `docs/make_fig1.py` (§$1$–§$3$)、`docs/make_fig4.py` (§$4$ 主例的两张拼版图) 与 `docs/make_fig2.py` (第二章) 生成, 三个脚本都用 `lectures/.venv` 里的 Python 运行:

```powershell
lectures\.venv\Scripts\python.exe docs\make_fig1.py     # 重写 docs/img/fig1_1/1_2/1_3_*.png
lectures\.venv\Scripts\python.exe docs\make_fig4.py     # 重写 §4 主例的两张 fig1_4_*.png
lectures\.venv\Scripts\python.exe docs\make_fig2.py     # 重写 docs/img/fig2_*.png
```

其中 §$1$ 的第一张图 (固定图像 / 浮动图像 / 形变后的浮动图像) 不是手调参数画出来的: 脚本用 `lectures/ffd_registration.py` 的 B 样条基做最小二乘拟合, 把"圆面 $\to$ 三角形"的径向映射拟合到控制网格上, 再用同一内核重采样, 所以那圈网格确实是位移场的可见形式; 脚本会顺手打印最大位移、格宽与折叠像素比例.

§$3$ 的三张图也都由这个脚本生成: 采样几何与三个权重核是自绘的; 三方法对比图**不是**从教材页面截图, 而是读 `data/DIP 2.20(a) (chronometer 3600x2808).tif`, 按面积平均降采样 $13$ 倍再用三种方法放大回原尺寸 (与教材同一个实验, 同一量级的倍数), 局部放大那一行取 $1$:$1$ 原尺寸; 位移场两个分量则按"方块 $\to$ 圆"的径向映射算出来 (等面积, 角度按 $p$-范数光滑), 图上另附方块与圆的示意. 因此 §$3$ 的每个例子都在本节内部定义, 不依赖别节的示例.

§$4$ 目前只有两张图由脚本生成, 且都是**拼版而不是重画**: 从 $1999$ 年那篇论文抽出的面板里裁掉 PDF 提取时残留的正文行, 再把面板字母放大重画, 临床图像本身不动. 这一节另外三张图 (仿射变换表、旋转与内插、局部仿射) 直接引自课件与教材, 不由脚本生成. 需要说明的是, 本节主例的**三档配准结果按文献原样引用**, 我们并没有重跑那三档: 手上只有论文里 $392^2$ 的截图, 没有形成它们的原始数据. 这一条已写在正文里. 本节新增的 TPS 与 FFD 对照图经过一轮试做后判定效果不佳, 已全部撤掉, 待重新设计.

第二章 (自由形变) 目前只写完 $2.1$ 节; 其余小节按下表规划:

| 节 | 内容 |
|---|---|
| 2.1 | 参数化、位移场与解析梯度 (两篇主文献共用; 含外圈与三段链条) |
| 2.2 | 路线一: 归一化互信息 (`1999 Rueckert`) |
| 2.3 | 路线二: 灰度平方差之和 (`2003 Kybic`) |
| 2.4 | 遗留问题: 一张均匀单层网格的两难 |
| 2.5 | 改进一: 非均匀多层网格 (`2001 Schnabel`) |
| 2.6 | 改进二: 单射性条件与微分同胚 (`2000 Choi` / `2006 Rueckert`) |
| 2.7 | 小结与待办 |

第三部分 (代码实现) 待写.

汇报要求 (`主题要求_Deform_FFD_Reg.pptx`):
> 讲解基础知识要点:   
> 配准概念和实现配准的框架; Bending energy 等正则化项的概念、定义和计算; 
> 详细讲解 free-form deformation (FFD) 形变配准;   
> 讲解 FFD 改进版本 (Schnabel multi-level / Diffeomorphic / Injectivity);
> 实现 FFD 配准 (SSD+FFD 或 NMI+FFD 二选一);   
> 数据自己下载三维医学图像.
> 课件和 PRE 过程中要详细解释代码，并用实例进行演示.




## 3. 环境配置

### 3.1 Python 环境 (`lectures/`)

用 `uv` 管理. 

```powershell
cd lectures
uv sync          # 创建 .venv
```

已装依赖:

| 包 | 版本 | 用途 |
|---|---|---|
| numpy | 2.5.3 | FFD 内核、数组运算 |
| scipy | 1.18.1 | 插值、优化器、ndimage |
| SimpleITK | 2.5.6 | 读写 NIfTI/DICOM、重采样真实影像 |
| matplotlib | 3.11.2 | 出图 (配准前后对比、曲线) |
| torch | 2.14.0+cpu | edtrace 硬依赖 (CPU 版，避免数 GB 的 CUDA 栈) |
| edtrace | 0.1.16 | Python-as-slides 框架 |
| sympy / einops | — | 公式符号推导 / 张量记法 |



### 3.2 HTML deck 环境 (`deck/`) 

deck 是纯静态站点，不需要 Python 环境.   
所需第三方资源已全部本地化到 `deck/vendor/` ($38$ MB)，  
避免演示现场网络不可靠导致交互演示不稳定. 

| 资源 | 版本 | 大小 |
|---|---|---|
| Pyodide 运行时 | 0.27.7 | $13.9$ MB |
| Pyodide 包: numpy 2.0.2 / openblas / scipy 1.14.1 | — | $22.7$ MB |
| Reveal.js | 5.2.1 | $1.2$ MB |
| MathJax (tex-svg) | 3 | $2.1$ MB |

`deck/vendor/` 不提交 ($40$ MB 可由固定版本重现).   
首次使用或重新 clone 后跑一次:

```powershell
cd lectures
uv run python ../deck/tools/fetch_vendor.py             # 只下缺失的
uv run python ../deck/tools/fetch_vendor.py --verify    # 只校验
```

已本地化但故意不装的是 Pyodide 版 matplotlib:   
它会连带 fonttools / pillow / pytz 等一堆依赖.   
deck 里的结果渲染改用 HTML canvas，  
这样演示代码保持纯 numpy + scipy，视觉部分交给 JS，体积更小、层次也更清楚.   
演示前务必离线演练一次: 把网线拔掉，确认 `deck/` 与 `lectures/` 都仍可用. 



## 4. 运行与查看

### 4.1 起服务

```powershell
python -m http.server 8000 --bind 127.0.0.1
```

| 目标 | URL |
|---|---|
| HTML deck (概念 + 交互) | `http://127.0.0.1:8000/deck/` |
| edtrace 演示 (代码) | `http://127.0.0.1:8000/lectures/` |
| 运行某个讲义后查看 | `http://127.0.0.1:8000/lectures/?trace=var/traces/<name>.json` |

`lectures/` 的 URL 不能改:   
edtrace 的查看器把 React Router 的 `basename` 编译成了 `/lectures` 且只有一条路由 `/`，  
目录名不是 `lectures` 就会白屏. 



### 4.2 生成 / 更新 slides

```powershell
cd lectures
uv run python run_lecture.py template.lecture_17   # 写入 var/traces/lecture_17.json
```

> <name> 可以是带点的模块路径 (如 	emplate.lecture_17);
> trace 仍按模块名的最后一段命名，所以搬动源码目录不会改变查看器 URL.
> 
> 必须用 un_lecture.py，不要用 python -m edtrace.execute:   
> 在中文 Windows 上后者会因为 cp936 编码崩溃 (源码含 `⇒ → ≈ ∂` 或中文时必崩).   
> `run_lecture.py` 修了三处: 编码 (打印与读取两侧)、trace 里的反斜杠路径、arXiv 编号正则. 



### 4.3 edtrace 查看器按键

| 键 | 作用 |
|---|---|
| `A` | 动画模式 (讲的时候用这个) |
| `→` / `←` | 前进 / 后退 |
| `R` | 显示底层 Python 代码 |
| `E` | 变量面板 (`@inspect` 的值) |
| `N` | 备注 |



## 5. 已验证的技术结论

以下都是在本机实测得到的，不是推测.   
后续设计以此为准. 

### 5.1 FFD 的数学不需要 SimpleITK

用纯 numpy 实现了完整内核 (`lectures/ffd_registration.py`)，  
覆盖 B 样条基、控制网格→位移场、重采样、SSD、NMI、bending energy、Jacobian 折叠检测、解析梯度.   
正确性由 `lectures/test_ffd.py` 断言 (`uv run python test_ffd.py`)，分组覆盖: 

| 组 | 断言 |
|---|---|
| B 样条基 | 权重和 $= 1$ (误差 $2.2 \times 10^{-16}$); 恒等格 → 零位移、零弯曲能、Jacobian 恒为 $1$; 单点影响范围局部 ($4$ 格支撑外为 $0$); 网格形状恰为 $I_\Phi$ (每维 $n+3$) |
| 度量 | `ssd(x,x)=0`; 整个控制网格取常值 → bending energy $= 0$ (这才是纯平移); 只填内部、外圈留零 → $1624$ (那是边界衰减场，本应非零); 弯曲格 → $2975$; NMI 在真对齐处 ($1.0295$) 高于平移 $4$ 像素处 ($1.0029$) |
| 解析梯度 | **SSD 精确**: 与中心差分逐参数比对，相对误差中位数 $1.3\times10^{-3}$、最大 $2.2\times10^{-2}$ (最大处都在边界)，模长一致到 $5\%$ 内; 弯曲能梯度闭式解与差分一致 ($6.0\times10^{-10}$); `d(H_ab)/d(jh) = -ln(jh)`; `sum(jh * d(NMI)/d(jh)) = 0` |
| 折叠 | $1.0$ 格宽不折叠、$1.5$ 格宽开始折叠、$3.0$ 格宽折叠 $15.1\%$ 且 $\min J < 0$ |
| 重采样 | 零位移 $=$ 恒等; 整像素位移 $=$ `np.roll` (x、y 各一条; y 那条锁住"$u_2$ 向上为正"这个符号约定) |

> **一条如实记录**: NMI 的解析梯度只做到**结构正确、量级正确**, 未与有限差分逐点相符
> (实测比值落在 $[-0.0009,+0.0021]$ 之间, 没有稳定常数因子), 因此断言只验符号一致性 ($0.740$).
> 原因两处都记在内核注释里: 联合直方图是按像素**求平均**, 故 $\partial p/\partial I_{\mathrm m}$ 是
> $\mathcal O(1/M)$ 而非 $\mathcal O(1)$ (漏掉会让梯度大 $10^{10}$ 倍);
> 且归一化直方图还依赖自己的总质量 $Z$, 于是多出一项 $-(1/Z)\,p\,\partial Z$.
> 正文里所有实测数字都取自 SSD、弯曲能与 Jacobian, 没有一条来自这个近似.

结论: 浏览器里可以完整演示 FFD 的数学，SimpleITK 仅用于真实影像 I/O. 

> 这里有一条约定改过，值得记下来:   
> 早期版本把控制网格外圈固定为零位移，再用 `interior()` 切片、仅在内部做二阶差分，  
> 于是"内部填常数位移 $+$ 外圈留零"被当成了纯平移. 那个场其实不是平移 —— 外圈置零会让边界衰减 ——  
> 它算出 $2784$ 的弯曲能是**对的**，被切片藏掉的只是这个事实.   
> 现在按符号体系 §1.4: 整个 $I_\Phi$ (含外圈) 都是自由度，数组形状恰为 $I_\Phi$ (每维 $n+3$)，  
> 弯曲能在整个阵列上求. 于是"常值格 $\Rightarrow$ 弯曲能精确为 $0$"重新成为一个数学命题，  
> 而不是一句关于切片方式的话; `interior()` 这个补丁也随之删除.



### 5.2 向量化的必要性

用作业代码 `materials/notes/homework/FFD/ffd_backward.py` 做基准对比
($400 \times 400$ 图、$20 \times 20$ 控制网格，同等条件: 位移场 $+$ 插值/重采样全流程):

| 实现 | 耗时 | 说明 |
|---|---|---|
| 作业版 (逐像素 Python 循环) | 8.32 s | 浏览器里约 10 秒量级，不可用; 早期用稀疏 dict 存控制网格的版本为 23.3 s |
| 向量化版 | 0.35 s | 24× 加速，逐像素差异 = 7.3e-12 (同一声明式重写，差在舍入) |

另一处改进: 作业版原来在边界处索引越界，靠 `defaultdict` 静默返回零位移，边界欠约束;   
现在两边都按符号体系 §1.4 用**恰好 $I_\Phi$** 的控制网格 (每维 $n+3$，四周各一个自由外圈锚点)，  
边界像素拿得到完整 $4 \times 4$ 支撑，而数组里没有任何不属于 $I_\Phi$ 的余量格.

**实测耗时** (CPython 高重复次数: $128$ / $200$ 各 $30$–$60$ 次，$400$ 为 $6$ 次):

| 尺寸 | 控制网格 | 位移场 | 重采样 | 合计 |
|---|---|---|---|---|
| $128 \times 128$ | $6 \times 6$ | $22.6$ ms | $3.2$ ms | $25.8$ ms |
| $128 \times 128$ | $20 \times 20$ | $21.1$ ms | $4.2$ ms | $25.3$ ms |
| $200 \times 200$ | $6 \times 6$ | $67.7$ ms | $9.3$ ms | $77.0$ ms |
| $200 \times 200$ | $20 \times 20$ | $66.2$ ms | $8.9$ ms | $75.1$ ms |
| $400 \times 400$ | $6 \times 6$ | $266.0$ ms | $48.3$ ms | $314.4$ ms |
| $400 \times 400$ | $20 \times 20$ | $268.2$ ms | $45.4$ ms | $313.6$ ms |

位移场耗时与控制网格大小无关 ($6 \times 6$ 与 $20 \times 20$ 相同):   
$16$ 个 tap 的循环次数固定，成本由 $h \times w$ 的数组分配与 gather 主导，而非算术量.   
这也是它用不到 BLAS 的原因. 


**交互演示选 $128 \times 128$**; 再大就接近或超过 $100$ ms 的单帧预算，拖动会开始跟手不上. 



### 5.3 浏览器跑不动真实 3D 数据

按实测速度外推 (解析梯度，非有限差分):

| 规模 | 体素数 | 单次迭代 |
|---|---|---|
| 2D 128×128，6×6 网格 | 16 K | ~70 ms |
| 3D 128×128×64，6×6×6 网格 | 1.0 M | ~32 s |
| 3D 512×512×288，8×8×8 网格 | 75 M | ~95 分钟 |

两条结论，都可直接进 slides: 
1. 真实 3D 配准必须在本地跑，这决定了 edtrace 那一轨的存在. 
2. FFD 必须用多分辨率降采样 (Schnabel 2001)——这不是优化技巧，是可行性前提.



### 5.4 空间帧统一为 $y$ 向上 (符号体系 §1.5)

$x$ 沿列索引方向 (向右), $y=H-\text{row}$ (向上), 原点在图像左下角, 像素位置取格子左上角.  
这一条把"数学约定"和"数组布局"之间的矛盾一次性消掉, 三条路线只留一条:

| 做法 | 图上正角 | 矩阵 | 采样函数 | 代价 |
|---|---|---|---|---|
| 数组轴直接当坐标轴 ($y$ 向下) | 顺时针 | 教科书形式 | 无需换算 | 与数学直觉相反; 用例里旋转/缩放/平移的语义全部反过来 |
| **本仓库: $y$ 向上** | **逆时针** | 教科书形式, 一个元素不改 | `y -> H - y` 一行 | 唯一一处与显示习惯相反: $u_2$ 向上为正, 向下运动是负的 |
| 把 $A$ 写成转置/换轴形式 | 逆时针 | 非教科书形式 | 无需换算 | 矩阵元素与轴的关系只能靠注释, 与其它代码组合即出错 |

验收 (四张现存对比图重跑, 全部按 $y$ 向上): 仿射旋转 NCC $0.9996$、仿射缩放 $0.9989$、FFD 变形 $0.9909$  
(残差全部来自把存档图的显示面板重采样回原尺寸); 局部仿射的箭头主轴角 $-29.8\degree$ 与旧输出逐位相同.  
更硬的一条: 与 `97e0b5d` 的原版实现逐像素直接对比 (同一用例, 只把常数按新帧换算) ——  
仿射旋转 $\max|\Delta|=1.98\times10^{-11}$、仿射缩放 $1.94\times10^{-11}$、局部仿射 $1.22\times10^{-10}$,  
三者**无一个像素差超过 $10^{-6}$**, 即**图一张都不用重画**, 只需按新帧改写用例常数 (平移量按宽高互换, `cx/cy` 互换).  
配套改动: 内核 `warp` 的取样与 `jacobian` 的行方向导数取负、作业脚本的坐标基准与区域区间、`test_ffd.py` 增加一条锁住 $u_2$ 符号的断言.

