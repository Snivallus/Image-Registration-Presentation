# FFD + SSD 三维配准 · 教学用 Notebook

这是第三部分「代码实现」所讲的那份实现：三次 B 样条图像模型、B 样条形变（FFD）、
SSD 数据项与解析梯度、五阶段双重多分辨率优化，以及结果与 Jacobian 的可视化。

原文件由本章作者提供，交付时放在 `docs/` 下，归档时移到这里。只做了两处改动，
其余代码、markdown 与已保存的输出保持原样：

1. 引导格不再写死 `SSD+FFD/brain_mri_3d` 与 `_deps`，改为 `PROJECT = Path.cwd()`；
2. 依赖说明改成指向本 README（`nibabel` 不再走 sys.path 注入了）。

## 依赖

本仓库主环境（`pyproject.toml`）锁的是 `numpy 2.5.x`，而 `numba` 目前要求
`numpy < 2.5`，两者不能装在同一个环境里。所以这个 notebook 用独立环境：

```powershell
uv venv --python 3.11 .venv-notebook
uv pip install --python .venv-notebook numpy scipy matplotlib nibabel numba jupyterlab
.venv-notebook\Scripts\python -m ipykernel install --user --name ffd-ssd --display-name "FFD+SSD"
```

`.venv-notebook/` 已在 `.gitignore` 里。

## 数据

数据不在仓库内（约 1.35 GiB）。用 Learn2Reg 2021 的 OASIS 任务包：

- 数据集页：<https://learn2reg.grand-challenge.org/Datasets/>
- 直接下载：<https://cloud.imi.uni-luebeck.de/s/xcZrLSQYtK68em8/download>

解压后放到仓库根的 `data/OASIS/`，notebook 读的是：

```
data/OASIS/imagesTr/OASIS_0001_0000.nii.gz   # 固定图像
data/OASIS/imagesTr/OASIS_0002_0000.nii.gz   # 移动图像
```

`labelsTr/` 与 `masksTr/` 只有评价与掩膜会用（notebook 里 Mask 由固定图像的灰度阈值
现场生成，不依赖 `masksTr`）。

## 运行

```powershell
# 从仓库根目录启动：PROJECT = Path.cwd() 依赖这一点
.venv-notebook\Scripts\python -m jupyter lab deck/ppt/code/ffd_ssd_3d/FFD_SSD_3D.ipynb
```

或者用自己的 Jupyter 打开，选上面注册的 `FFD+SSD` kernel。整份跑完约数分钟（五个阶段，
2 mm 工作分辨率，400 步上限）。

## 与 deck 第三部分的对应

| 第三部分 | notebook 位置 |
|---|---|
| 3.1 算法回顾 | §0–§7 的标题、主流程 6 格 |
| 3.2 数据与实验配置 | §1（`read_mri` / `preprocess_volume` / `match_histogram`）、`SCHEDULE` |
| 3.3 代码讲解 | §2（`cubic_bspline_kernel_1d` / `image_coefficients` / `sample_volume`）、§3（金字塔与 `refine_control_grid`）、§4（`build_ffd_grid` / `ssd_loss_and_gradient`）、§5（`gradient_descent` / `register_ffd_ssd`） |
| 3.4 结果与消融 | §6（`show_registration`）、§7 主流程的输出图 |

页面里引用的写法是「函数名 + notebook 小节号」，例如
`cubic_bspline_kernel_1d`（§2），不写 cell 序号——cell 会随编辑漂移。

## 已知限制

- 只对**一对**受试者（0002 → 0001）做了完整配准，不是论文意义上的批量实验；
  因此「消融」只覆盖参数与自由度的取舍，不覆盖多例统计。
- 结果为 2 mm 工作网格上求得、也在这个网格上展示，没有重采样回 1 mm；工作层与 1 mm 上的
  SSD 不能直接比较，页面里报的数都标明是工作层的。
- 已保存的输出是作者本机运行的结果；在没有数据的情况下打开 notebook 只能看代码与图，
  重新执行会失败在读取 `.nii.gz` 那一步。
