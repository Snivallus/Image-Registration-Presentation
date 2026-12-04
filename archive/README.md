# 医学影像分析与应用 · 期末提交

> 课程：医学影像分析与应用（2026 秋）
> 姓名：`<待填>`　学号：`<待填>`
> 组内成员：`<待填>`　`<待填>`

本目录是最终提交版，分四部分：**PPT**（`deck/`）、**笔记**（`docs/`）、**代码与 Demo**（`docs/make_fig1.py`、`docs/demo/`、`deck/ppt/code/`）、**数据**（`data/`）. 目录结构与源仓库一致，所有相对路径都可用 —— 整个目录可以拷到任意位置打开或直接打包上传，不必再调整任何引用.

## 1. 目录

```
.
├── deck/
│   ├── 图像配准与自由形变_汇报.pdf      ← 101 页打印版（PPT 兜底）
│   └── ppt/
│       ├── index.html                   ← 最终 PPT，双击打开
│       ├── style.css
│       ├── assets/                      ← 图 42 张、字体、动画、主题
│       └── code/                        ← 实现代码，见 §4
├── docs/
│   ├── ch1_registration_basics.md/.pdf  ← 笔记 第一章（34 页）
│   ├── ch2_free_form_deformation.md/.pdf ← 笔记 第二章（16 页）
│   ├── img/                             ← 两章共 35 张图
│   ├── make_fig1.py                     ← 生成其中 27 张
│   └── demo/                            ← TPS 独立 Demo
├── data/
│   ├── DIP 2.20(a) (chronometer 3600x2808).tif
│   ├── aanlib/mr1_024.gif
│   └── README.md                        ← 出处、许可、OASIS 下载方式
├── materials/                           ← 正文引用的两份规范
│   ├── notation_guide.md
│   └── writing_guide.md
├── pyproject.toml, uv.lock              ← 复现环境
└── README.md
```

四类交付物与路径的对应：

| 交付物 | 路径 |
|---|---|
| PPT 最终版 | `deck/ppt/index.html`（101 页），打印版 `deck/图像配准与自由形变_汇报.pdf` |
| Notes | `docs/ch1_*.md` / `.pdf`、`docs/ch2_*.md` / `.pdf` |
| Code 与 Demo | `docs/make_fig1.py`、`docs/demo/`、`deck/ppt/code/` |
| Data | `data/` |

## 2. PPT

- **打开**：双击 `deck/ppt/index.html`（Edge / Chrome）。设计画布 $1920\times1080$，按 `f` 全屏后即 1:1.
- **结构**：$101$ 页，三部分 ——
  - 第一部分 基础知识（约 $50$ 分钟）：第 $1$–$8$ 节；
  - 第二部分 FFD 精讲（约 $50$ 分钟）：第 $9$–$15$ 节；
  - 第三部分 代码实现（约 $30$ 分钟）：第 $16$–$19$ 节.
- **键位**：`←` `→` / `空格` / `PageUp` `PageDown` 翻页，`Home` `End` 首末页，`f` 全屏，`o` 页面总览，`n` 演讲者备注，`s` 第二窗口（演讲者视图），`t` 切主题，`a` 切动画.
- **公式**：由 MathJax 渲染，脚本从 CDN 加载，**打开时需要联网**。断网时公式不显示 —— 这种情况请看同目录的 `图像配准与自由形变_汇报.pdf`.
- **PDF**：$101$ 页，每页 $1920\times1080$ 光栅，由 `render_pdf.py --scale 1` 从同一份 HTML 逐页截取后装订；页面尺寸 $1440\times810$ pt，与幻灯片同比例. 因为整页是截图，文字不可选中或搜索，需要矢量文字时请用 HTML 版. `--scale 2` 可出 $3840\times2160$ 的印刷版（体积约四倍）.

## 3. 笔记

- 两章各自一份 Markdown 与同名 PDF。Markdown 里的图用 `<img src="img/…">` **相对引用**，所以 `docs/` 要整体拷贝，单独拎出一个 `.md` 会掉图.
- PDF 由 pandoc 转 HTML、MathJax 排版、Edge 打印生成，公式与 PPT 用同一套渲染引擎，字体与分页都已校对过.
- 笔记覆盖第一、二部分；第三部分是代码实现，对应内容在 PPT 第三部分与 notebook 的 markdown 说明里.

## 4. 代码与 Demo

环境：Python $\ge 3.11$，用 `uv` 管理（`pyproject.toml` + `uv.lock`）.

```powershell
uv sync                                     # 装 numpy / scipy / matplotlib / pillow
uv run --group pdf python deck\ppt\code\render_pdf.py --scale 1   # 仅在要重出 PDF 时
```

| 入口 | 命令 | 产物 |
|---|---|---|
| `docs/make_fig1.py` | `uv run python docs\make_fig1.py` | `docs/img/` 下 27 张图 |
| 同上，单张 | `uv run python docs\make_fig1.py --only 4_tps_warp` | 只重画那一张 |
| `docs/demo/tps_warp.py` | `uv run python docs\demo\tps_warp.py` | `docs/demo/fig1_4_tps_warp.png` |
| `deck/ppt/code/ffd_registration.py` | 被上面几处 import | ——（共享配准内核，numpy-only） |
| `deck/ppt/code/test_ffd.py` | `uv run python deck\ppt\code\test_ffd.py` | 内核正确性断言 |
| `deck/ppt/code/make_fig_*.py` | `uv run python deck\ppt\code\make_fig_displacement.py` 等 | deck 专用图的裁切 / 拼版 |
| `deck/ppt/code/render_pdf.py` | `uv run --group pdf python deck\ppt\code\render_pdf.py --scale 1` | 本文档的 PPT PDF |
| `deck/ppt/code/ffd_ssd_3d/FFD_SSD_3D.ipynb` | 见同目录 `README.md`（独立环境） | 第三部分的结果与消融 |

两点说明：

- **Demo 是自包含的**：`docs/demo/tps_warp.py` 不引用配准内核、也不读任何图像数据，它要弯的内容是当场用 numpy 画的，所以那个目录可以单独拷走运行. 它产出的 PNG 与 `docs/img/fig1_4_tps_warp.png` **逐字节相同**（SHA256 `E3C80587…E5DADED`）.
- **Notebook 需要独立环境**：主环境锁 `numpy 2.5.x`，而 `numba` 要求 `numpy < 2.5`，两者不能同装；`deck/ppt/code/ffd_ssd_3d/README.md` 里写了三步建环境的命令.

## 5. 数据

`data/README.md` 说明了两个文件的出处、许可与用途，以及第三部分 OASIS 数据集的下载方式（$1.35$ GiB，未随包提交 —— 平台带宽与许可都不适合塞进来，notebook 里已保存的输出不依赖它）.

## 6. 声明

- 第三部分的 notebook 实现**原稿由本章作者（本组同学）提供**；本目录这一份只改了两处引导格与依赖说明，改动清单见 `deck/ppt/code/ffd_ssd_3d/README.md`.
- 第二、三部分的原始 HTML 同样来自本组同学；本目录中的 PPT 是合并、统一体例与页码后的版本，不再是三份独立幻灯片.
- 引用图（教材与论文截图、AANLIB 脑切片）在正文图注与图内标题里都注明了出处；AANLIB 底图按该站点版权页的教育用途条款引用.
- `docs/img/` 的 35 张图里，27 张由 `docs/make_fig1.py` 生成，其余 8 张是引用图或手工拼版（`fig1_4_affine_table`、`fig1_4_local_affine`、`fig1_4_rotation_crop`、`fig1_4_rotation_interpolation`、`fig1_6_folding`、`fig1_7_multiresolution`、`fig1_7_optimization`、`fig1_8_progression`），仓库里没有能重建它们的脚本.

## 7. 已知限制

- PPT 的目标画布是 $1920\times1080$，在 $1366\times768$ 的投影仪上，第一部分有少数页（第二、三部分亦有几页）内容会越过页面边界 —— 最早那版在 $1366$ 下就有 $20$ 页越界，属设计画布与投影分辨率不匹配，不是本次整理引入的.
- 第三部分的实验只做了**一对**受试者（0002 $\to$ 0001）的完整配准，消融覆盖参数与自由度的取舍，不覆盖多例统计；结果在 $2$ mm 工作网格上求得、也在该网格上展示.
- 笔记只覆盖第一、二部分，第三部分没有单独成册.

## 8. 这份目录是快照

`archive/` 里的文件与源仓库对应文件**逐字节相同**（`README.md`、`data/README.md` 与三份 PDF 除外，它们是本次新写的；另外 `deck/ppt/assets/img` 里有两张没有任何页面引用的旧图未收录，见 `fig1_2_mapping_direction.png` / `fig1_5_joint_histogram.png` 的替代版本）. 它是提交快照，不参与日常编辑：改稿请改源仓库再重新导出，不要在这里直接改 —— 否则下一次导出会把这些改动覆盖掉.
