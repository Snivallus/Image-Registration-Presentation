# 数据 (data/)

本目录只有两个文件，都是第三方素材，也是 `docs/make_fig1.py` 的输入。脚本按**完整文件名**读取，改名会直接报错。

## 1. `DIP 2.20(a) (chronometer 3600x2808).tif`

- **出处**：`Gonzalez & Woods, Digital Image Processing` 图 $2.20$(a) 的秒表扫描件，$3600\times2808$ 灰度；课程作业范围内引用.
- **用途**：`docs/ch1_registration_basics.md` §$3$ 的三种内插方法对比图 `fig1_3_interpolation_comparison.png`. 脚本取 $2080$ 像素的裁块，按面积平均降采样 $13$ 倍，再用最近邻 / 双线性 / 双三次放回原尺寸 —— 与教材同一个实验、同一量级的倍数.
- 文件名里的空格与括号是原始命名，脚本按字符串全等匹配，**不要改名**.

## 2. `aanlib/mr1_024.gif`

- **出处**：Whole Brain Atlas (Harvard) case M 的 `mr1` 第 $24$ 层 T2 加权切片，原地址 <http://www.med.harvard.edu/AANLIB/cases/caseM/mr1/024.gif>.
- **许可**：该站点版权页允许教育用途的单幅下载与引用，需注明出处；正文图注与图内标题都写了来源.
- **用途**：§$5$ 的三张图与 §$6$ 两张场蒙太奇的底图. 注意同一层的 T1 / PD / T2 三张导出**并不像素对齐** (实测同一层 T1 与 T2 的互信息 $0.580$ bit 反而低于相邻两层两张 T2 的 $0.909$)，所以它只当"一幅真实纹理"用，不当作已配准的多模态对.

## 3. 不在本目录的数据

第三部分的 notebook 用 Learn2Reg 2021 的 OASIS 任务包（约 $1.35$ GiB），因体积原因没有随包提交：

- 数据集页：<https://learn2reg.grand-challenge.org/Datasets/>
- 直接下载：<https://cloud.imi.uni-luebeck.de/s/xcZrLSQYtK68em8/download>
- 解压后放到本目录的 `OASIS/` 下，notebook 读其中两个文件：

```
data/OASIS/imagesTr/OASIS_0001_0000.nii.gz   # 固定图像
data/OASIS/imagesTr/OASIS_0002_0000.nii.gz   # 移动图像
```

`labelsTr/` 与 `masksTr/` 只有评价与掩膜会用到，而 notebook 里的掩膜是由固定图像灰度阈值现场生成的，不依赖 `masksTr`.

notebook 里**已保存的输出**不依赖这份数据，直接打开就能看到结果图；**重新执行**才会在读 `.nii.gz` 那一步失败.
