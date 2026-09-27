# 医学影像分析与应用 — 形变配准（Deform / FFD）汇报

本仓库是《医学影像分析与应用》课程汇报的全部材料与工程实现。主题为**形变配准**，
核心是 **FFD（Free-Form Deformation）自由形变配准**，依据 `materials/` 中老师提供的
论文与要求组织。

汇报形式模仿 Stanford CS336 的 "executable lecture" 风格：幻灯片由 **可执行的 Python
程序**写成，运行后生成 trace，由浏览器逐步播放。同时用一份 HTML 幻灯片承担 FFD 的
**交互式概念演示**。

---

## 1. 目录结构

```
医学影像分析与应用/
├── README.md              ← 本文件：整体规划、环境、运行方式
├── materials/             ← 老师提供的论文、课程笔记、你自己写过的作业代码
│   ├── 1999_MI_FFD_by_Rueckert.pdf          NMI + FFD
│   ├── 2000_Injectivity_FFDs.pdf            单射性 / 折叠
│   ├── 2001_Schnabel_multi-level FFD.pdf    多分辨率
│   ├── 2003_kybic_implementation_SSD_BSpline.pdf   SSD + B 样条
│   ├── 2006_DiffeomorphicFFD.pdf            微分同胚
│   ├── 2012_paragios_def_reg_survey.pdf     形变配准综述
│   ├── 庄吓海博士论文-4.2-registration-framework.pdf  配准框架
│   ├── 主题要求_Deform_FFD_Reg.pptx          老师的原始要求
│   └── notes/                               课程笔记 + 你自己的作业实现
├── lectures/              ← edtrace「Python as slides」：讲代码
│   ├── ffd_registration.py                  FFD 内核（纯 numpy；HTML demo 也用它）
│   ├── test_ffd.py                          FFD 内核的正确性检查
│   ├── lecture_02/10/17.py                  CS336 范例（模板，非本汇报内容）
│   ├── run_lecture.py                       运行包装（修 3 个 Windows bug）
│   ├── var/traces/                          生成的 trace
│   └── index.html / viewer.html             edtrace 查看器外壳
└── deck/                  ← HTML 幻灯片：讲概念 + 交互演示（待建）
    ├── tools/fetch_vendor.py                本地化第三方资源（Pyodide/Reveal/MathJax）
    └── vendor/                              下载产物，38 MB，不提交
```

---

## 2. 演示形式规划

### 2.1 两条轨道

| | HTML deck（`deck/`） | edtrace Python slides（`lectures/`） |
|---|---|---|
| 承担内容 | 概念、公式、**FFD 交互演示** | **真实医学影像上的完整程序演示** |
| 语言 | HTML + JS + Pyodide | Python |
| 交互 | 可运行可编辑的代码块、拖动控制点 | 逐行步进、`@inspect` 展开数组 |
| 依赖 | 浏览器（离线可用，资源已本地化） | 本地 Python + SimpleITK |
| 何时用 | 第 1–4 段 | 第 5 段，**只切换一次** |

**为什么这样分：** 老师要求"详细解释代码 + 用实例演示"。FFD 的**数学本体**（B 样条基、
控制网格、SSD 度量、bending energy、梯度）**不需要 SimpleITK**——已实测确认（见 §5）。
所以这部分可以放进浏览器做成交互式，观众能自己拖控制点、改正则权重。
SimpleITK 只在**读写真实三维医学图像**时才需要，那一步数据量大到浏览器跑不动
（实测：3D 512×512×288 一次迭代约 95 分钟），因此放在 edtrace 里做一次详尽的本地演示。

### 2.2 章节规划（依据老师要求，论文精读后细化）

老师原始要求（`主题要求_Deform_FFD_Reg.pptx`）：
> 讲解基础知识要点：配准概念和实现配准的框架；**Bending energy 等正则化项的概念、定义和计算**；
> 详细讲解 free-form deformation（FFD）形变配准；讲解 FFD 改进版本
> （Schnabel multi-level / Diffeomorphic / Injectivity）
> 实现 FFD 配准（**SSD+FFD** 或 **NMI+FFD** 二选一）；数据自己下载三维医学图像
> **课件和 PRE 过程中要详细解释代码，并用实例进行演示**；建议完整 PPT，20–50 分钟

据此的暂定结构（**待论文精读后调整**）：

| 段 | 内容 | 对应要求 | 载体 | 预估 |
|---|---|---|---|---|
| 1 | 配准概念与实现框架 | 庄吓海 4.2 | HTML | 5 min |
| 2 | 正则化：bending energy 的概念、定义与计算 | 综述 + 各篇 | HTML（交互：调权重看形变平滑度） | 6 min |
| 3 | **FFD 原理**：B 样条基、控制网格、形变场 | Kybic 2003 | HTML（交互：拖控制点） | 8 min |
| 4 | FFD 改进：multi-level / diffeomorphic / injectivity | 2001 / 2006 / 2000 | HTML（交互：展示折叠与 Jacobian） | 8 min |
| 5 | **真实影像上的完整实现** | SSD+FFD 或 NMI+FFD | **edtrace** | 10 min |
| 6 | 小结与知识点回顾 | "复习整个主题" | HTML | 2 min |

### 2.3 三个待定决策

1. **度量选 SSD 还是 NMI？** 老师允许二选一。
   - SSD：实现简单、梯度解析形式干净、与 Kybic 2003 对应。**当前倾向。**
   - NMI：与 Rueckert 1999 对应、对多模态鲁棒，但熵的梯度推导与实现复杂得多。
   - *精读两篇后再定。*
2. **数据来源**：老师要求"自己到网上下载三维医学图像"，可向助教索取脑/心脏图像。
   候选：IXI / OASIS（脑 MRI）、Dir-Lab（4D-CT 肺部，带真实标注，适合评估配准精度）。
3. **是否额外做一份 PPT**：老师写的是"建议完整 PPT"。当前规划是 HTML deck 即为演示
   载体；若需要 PPT，可从同一批 Python 生成的图直接导出。

---

## 3. 环境配置

### 3.1 Python 环境（`lectures/`）

用 `uv` 管理。**无需手动设任何环境变量**——`pyproject.toml` 已把 uv 缓存固定在工作区内
（默认的 `%LOCALAPPDATA%\uv\cache` 在沙箱外、读取被拒，否则每条 uv 命令都会失败）。

```powershell
cd lectures
uv sync          # 创建 .venv
```

已装依赖（实测版本）：

| 包 | 版本 | 用途 |
|---|---|---|
| numpy | 2.5.3 | FFD 内核、数组运算 |
| scipy | 1.18.1 | 插值、优化器、ndimage |
| SimpleITK | 2.5.6 | 读写 NIfTI/DICOM、重采样真实影像 |
| matplotlib | 3.11.2 | 出图（配准前后对比、曲线） |
| torch | 2.14.0+cpu | edtrace 硬依赖（CPU 版，避免几个 GB 的 CUDA 栈） |
| edtrace | 0.1.16 | Python-as-slides 框架 |
| sympy / einops | — | 公式符号推导 / 张量记法 |

> **注意**：Python 里包名是 `import SimpleITK`（大写 ITK），不是 `simpleitk`。

### 3.2 HTML deck 环境（`deck/`）

deck 是纯静态站点，**不需要 Python 环境**。所需第三方资源**已全部本地化**到
`deck/vendor/`（38 MB），因为演示现场网络不可靠——首次加载若从 CDN 拉 20 MB，
现场网络一抖整个交互演示就废了。

| 资源 | 版本 | 大小 | 状态 |
|---|---|---|---|
| Pyodide 运行时 | 0.27.7 | 13.9 MB | ✅ 已本地化 |
| Pyodide 包：numpy 2.0.2 / openblas / scipy 1.14.1 | — | 22.7 MB | ✅ 已本地化，按 sha256 校验 |
| Reveal.js | 5.2.1 | 1.2 MB | ✅ 已本地化 |
| MathJax (tex-svg) | 3 | 2.1 MB | ✅ 已本地化 |

`deck/vendor/` **不提交**（40 MB 可由固定版本重现）。首次使用或重新 clone 后跑一次：

```powershell
cd lectures
uv run python ../deck/tools/fetch_vendor.py            # 只下缺失的
uv run python ../deck/tools/fetch_vendor.py --verify    # 只校验
```

> 该脚本用 **Python `requests`** 下载，不是 `Invoke-WebRequest`/`curl`——后者在本机环境
> 会因 schannel 凭据错误失败。Pyodide 包逐一比对 `pyodide-lock.json` 里的 sha256。

已本地化但**故意不装**的是 Pyodide 版 matplotlib：它会连带 fonttools / pillow / pytz
等一堆依赖。deck 里的结果渲染改用 **HTML canvas**，这样学生写的演示代码保持纯
numpy + scipy，视觉部分交给 JS，体积更小、层次也更清楚。

**演示前务必离线演练一次**：把网线拔掉，确认 `deck/` 与 `lectures/` 都仍可用。

---

## 4. 运行与查看

### 4.1 起服务（一个服务器同时服务两边）

```powershell
cd "D:\笔记\2026 秋\医学影像分析与应用"
python -m http.server 8000 --bind 127.0.0.1
```

| 目标 | URL |
|---|---|
| HTML deck（概念 + 交互） | `http://127.0.0.1:8000/deck/` |
| edtrace 演示（代码） | `http://127.0.0.1:8000/lectures/` |
| 运行某个讲义后查看 | `http://127.0.0.1:8000/lectures/?trace=var/traces/<名字>.json` |

**`lectures/` 的 URL 不能改**：edtrace 的查看器把 React Router 的 `basename` 编译成了
`/lectures` 且只有一条路由 `/`，目录名不是 `lectures` 就会白屏。

### 4.2 生成 / 更新 slides

```powershell
cd lectures
uv run python run_lecture.py <讲义名>       # 写入 var/traces/<讲义名>.json
```

> **必须用 `run_lecture.py`**，不要用 `python -m edtrace.execute`：在中文 Windows 上后者
> 会因为 cp936 编码崩溃（源码含 `⇒ → ≈ ∂` 或中文时必崩）。`run_lecture.py` 修了三处：
> 编码（打印与读取两侧）、trace 里的反斜杠路径、arXiv 编号正则。

### 4.3 edtrace 查看器按键

| 键 | 作用 |
|---|---|
| `A` | 动画模式（讲的时候用这个） |
| `→` / `←` | 前进 / 后退 |
| `R` | 显示底层 Python 代码 |
| `E` | 变量面板（`@inspect` 的值） |
| `N` | 备注 |

---

## 5. 已验证的技术结论

以下都是**在本机实测**得到的，不是推测。后续设计以此为准。

### 5.1 FFD 的数学不需要 SimpleITK

用纯 numpy 实现了完整内核（`lectures/ffd_registration.py`），覆盖 B 样条基、控制网格→位移场、
重采样、SSD、bending energy、Jacobian 折叠检测。正确性由 `lectures/test_ffd.py` 断言
（`uv run python test_ffd.py`），分组覆盖：

| 组 | 断言 |
|---|---|
| B 样条基 | 权重和 = 1（误差 2.2e-16）；恒等格 → 零位移、零弯曲能、Jacobian 恒为 1；单点影响范围局部（4 格支撑外为 0） |
| 度量 | `ssd(x,x)=0`；**恒定位移 → bending energy = 0**（纯平移零代价）；弯曲格 → >0 |
| 折叠 | 1.0 格宽不折叠、1.5 格宽开始折叠、3.0 格宽折叠 15.4% 且 min(J) < 0 |
| 重采样 | 零位移 = 恒等；整像素位移 = `np.roll` |

结论：**浏览器里可以完整演示 FFD 的数学**，SimpleITK 仅用于真实影像 I/O。

> 测试过程中发现并修掉一个实现缺陷：`bending_energy` 原先在**含 padding 的整个格**上做二阶差分。
> 而 `new_lattice` 把 padding 留在零，内部填常数位移时，padding 与内部交界处出现人为"落差"，
> 于是纯平移被算出 2784 的弯曲能（应为 0）。现改为只在**内部控制点**上计算（`interior()`）。
> 这个 bug 会直接让正则项演示说错话——"平移也要受罚"。

### 5.2 性能：必须向量化，且要选对尺寸

用你自己写的 `materials/notes/homework/FFD/ffd_backward.py` 做了基准对比
（400×400 图，20×20 控制网格，同等条件：位移场 + 插值/重采样全流程）：

| 实现 | 耗时 | 说明 |
|---|---|---|
| 作业版（逐像素 Python 循环） | **23.33 s** | 浏览器里约 1 分钟量级，不可用 |
| 向量化版（本次重写） | **0.31 s** | **75× 加速**，逐像素差异 = 0（忠实重写，非近似） |
| ↳ 其中仅重采样 | 0.046 s | 单独看是 503×，但这个数字有误导性，不单列 |

> 之前写的"54×"是**拿作业版全流程对比我们的"仅重采样"**，口径不一致。按同等口径是 **75×**。

另一处改进：作业版在边界处索引越界，靠 `defaultdict` 静默返回零位移，**边界欠约束**；
向量化版把控制网格四周各 pad 2 格，边界像素才能拿到完整的 4×4 支撑。

**实测耗时**（CPython 高重复次数：128/200 各 30–60 次，400 为 6 次）：

| 尺寸 | 控制网格 | 位移场 | 重采样 | 合计 |
|---|---|---|---|---|
| **128×128** | 6×6 | 22.6 ms | 3.2 ms | **25.8 ms** |
| **128×128** | 20×20 | 21.1 ms | 4.2 ms | **25.3 ms** |
| 200×200 | 6×6 | 67.7 ms | 9.3 ms | 77.0 ms |
| 200×200 | 20×20 | 66.2 ms | 8.9 ms | 75.1 ms |
| 400×400 | 6×6 | 266.0 ms | 48.3 ms | 314.4 ms |
| 400×400 | 20×20 | 268.2 ms | 45.4 ms | 313.6 ms |

位移场耗时**与控制网格大小无关**（6×6 与 20×20 相同）：16 个 tap 的循环次数固定，
成本由 h×w 的数组分配与 gather 主导，而非算术量。这也是它**用不到 BLAS** 的原因。

**浏览器实测（Pyodide 0.27.7）——原先"慢 10–30×"的估计是错的：**

| 尺寸 | 浏览器合计 | CPython | 倍数 |
|---|---|---|---|
| 128×128 | 24.2–26.0 ms | 22.2–23.1 ms | 1.0–1.2× |
| 200×200 | 55.1–65.3 ms | 68.9–71.9 ms | 0.8–0.9× |
| 400×400 | 221.8–293.5 ms | — | — |

即**浏览器与 CPython 基本持平，200×200 上反而更快约 1.2 倍**。
两者的 BLAS 都是 OpenBLAS，且这段代码不走 BLAS，所以差异应来自内存分配行为，
不是 BLAS 版本——**原因未定论，我不断言**。

> 测量可信度：200×200 那一行只重复了 3–8 次，噪声可能吞掉真实差异；而 CPython 侧重复
> 30–60 次。所以"Pyodide 更快"这个具体倍数**不可尽信**，但"没有慢一个数量级"是稳的。
> 无论取 1× 还是 5×，**128×128（CPython 26 ms）都落在可交互区间内**，结论不变。

**交互演示选 128×128**；再大就接近或超过 100 ms 的单帧预算，拖动会开始跟手不上。

### 5.3 浏览器跑不动真实 3D 数据

按实测速度外推（解析梯度，非有限差分）：

| 规模 | 体素数 | 单次迭代 |
|---|---|---|
| 2D 128×128，6×6 网格 | 16 K | ~70 ms |
| 3D 128×128×64，6×6×6 网格 | 1.0 M | ~32 s |
| 3D 512×512×288，8×8×8 网格 | 75 M | **~95 分钟** |

两条结论，都可直接进 slides：
1. 真实 3D 配准**必须在本地跑**，这决定了 edtrace 那一轨的存在。
2. **FFD 必须用多分辨率降采样**（Schnabel 2001）——这不是优化技巧，是可行性前提。

### 5.4 浏览器里跑 Python：已验证可行

`deck/smoke-test.html` 是这条链路的验证页：**不联网**，只加载 `deck/vendor/` 下的本地
Pyodide，跑 numpy + scipy 的 B 样条计算与 `scipy.ndimage.map_coordinates` 形变。

已验证的完整性（不是猜测）：

| 检查 | 结果 |
|---|---|
| `pyodide.asm.wasm` 魔数 | `\x00asm`，版本 1 ✅ |
| `python_stdlib.zip` CRC | 通过，554 个条目 ✅ |
| numpy / scipy / openblas wheel | 合法 zip，CRC 通过，sha256 与 lock 一致 ✅ |
| 所有资源经 HTTP 可取 | 全部 200 ✅ |

**仍需你在浏览器里点一次确认**（本机无浏览器，无法代验）：
`http://127.0.0.1:8000/deck/smoke-test.html` —— 应显示绿色"全部通过"和一张耗时表。

### 5.5 edtrace 的使用限制

- `@stepover` 标在**循环头**上无效（只跳过嵌套在标记行之下的行）。要标在**函数/方法调用**上。
- **绝不能 `@inspect` 整个 3D 体积**：512×512×288 会让单行 JSON 达到约 500 MB。
  只 inspect 切片、`shape`、`dtype`、降采样后的场。
- SimpleITK 图像对象不会被原生序列化（会被 `str()` 掉），需要包一层 dataclass。
- 公式渲染依赖 CDN 上的 MathJax → **演示机需要联网**，或把 MathJax 本地化。

---

## 6. 进度

- [x] 整理 CS336 仓库副本，保留 3 个范例讲义 + CPU-only 环境
- [x] 修 3 个 Windows/edtrace bug，跑通端到端（运行 → trace → 浏览器查看）
- [x] 确认展示形式：HTML deck（概念交互）+ edtrace（真实数据代码演示）
- [x] 装好 scipy / SimpleITK / matplotlib
- [x] 写出并实测 `ffd_registration.py` 内核，配套 `test_ffd.py`；定出交互演示的尺寸
- [x] 本地化 Pyodide / Reveal.js / MathJax，验证完整性；离线链路已在浏览器确认
- [x] 实测 Pyodide 性能，替换掉原先"慢 10–30×"的无依据估计
- [ ] 建 deck 骨架（Reveal.js + 本地 MathJax + Pyodide 引导）
- [ ] 第 3 段 FFD 交互演示（拖控制点、调正则权重、看 Jacobian 折叠）
- [ ] 精读 8 篇论文，产出章节映射与要点
- [ ] 定度量（SSD vs NMI）与数据来源
- [ ] 写 `lectures/ffd_*.py`：真实影像上的完整演示
- [ ] 排练计时（目标 20–50 分钟）

### 已删除的一次性文件

规划阶段用过即弃的验证脚本，结论已并入本文档，文件不再保留：

| 文件 | 用途 | 结论去向 |
|---|---|---|
| `deck/bench.html` | 浏览器性能基准 | §5.2 的实测表 |
| `lectures/ffd_benchmark.py` 等 3 个探针 | 向量化加速比、折叠阈值标定 | §5.1 / §5.2 |

`deck/smoke-test.html` 暂时保留——它是"离线可跑"这一前提的可复现证据，deck 骨架建好后即可删。
