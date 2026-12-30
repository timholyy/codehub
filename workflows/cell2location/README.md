# cell2location —— 空间转录组去卷积

## 内容

| 文件 | 作用 |
|---|---|
| `Cell2Location.py` | cell2location 训练主脚本：读取空间转录组 + 单细胞参考的表达矩阵/基因列表/细胞类型标签，训练参考模型与空间模型，导出细胞类型比例。 |
| `Spatial_cell2location.py` | 另一版空间数据脚本：同样基于 cell2location，参数/数据准备更接近"空间切片直接输入"，与 `Cell2Location.py` 是两套不同写法（按项目选一个用）。 |
| `C2L_Visualisation.ipynb` | 结果可视化：读入训练输出的 h5ad 细胞类型丰度，做空间分布图/汇总图。 |
| `C2L.slurm` | 提交脚本模板（含 `/PERSONALBIO/...` 路径与 conda 环境激活）。 |

## 与 `sc/` 的关系

- 原 `sc/SRC/cell2location.py`、`sc/SRC/C2L.slurm` 与本目录文件内容完全相同（md5 一致），已移入废纸篓，本目录为唯一保留位置。
- `sc/zhaoyunfei/cell2location/Spatial_cell2location.py` 是 `Spatial_cell2location.py` 的另一版本（按作者目录保留一份）。

## 运行

```bash
sbatch C2L.slurm          # 需先改里面的 project 路径、conda 环境与 python 路径
```
或在已有 Python 环境下：

```bash
python Cell2Location.py        # 或 python Spatial_cell2location.py
```

依赖：`cell2location`、`scanpy`、`anndata`、`torch`（GPU）、`scvi-tools`、`numpy`、`pandas`；可视化 notebook 另需 `matplotlib`/`seaborn`/`scanpy`。

## 注意

- `C2L.slurm` / 两个 py 里均有 `/PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/...` 之类的绝对路径（输入 h5ad、输出目录、脚本位置），换环境需修改。
