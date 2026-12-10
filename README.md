# sporagent

从 SPORA 官方目录检索空间蛋白组队列，并把已下载的 SPORA 图像和细胞分割转换成 `细胞 × 蛋白标记` 矩阵。

## 安装

```bash
python -m pip install -e ".[matrix]"
```

只检索目录时可用 `python -m pip install -e .`。`--deepseek` 复用已安装的 `SRAgent-spatial` 模型配置和环境变量 `DEEPSEEK_API_KEY`。

## 检索队列

```bash
sporagent search breast --modality IMC --extent ROI --output cohorts.json
sporagent search --with-he
sporagent search "有 H&E 的乳腺癌成像质谱队列" --modality IMC --with-he --deepseek
```

结果保留队列编号、原论文、BibTeX、原始资料入口、SPORA 对象目录和目录快照的 SHA-256。`--with-he` 表示队列目录列出了 H&E，逐切片配对与配准仍需查看原始样本记录。DeepSeek 只能选择官方目录中实际存在的编号。

[SPORA 官方下载与目录](https://spora.bioimagearchive.org/bioimage-archive/projects/spora/dataset)

## 按切片批量处理

```powershell
sporagent batch phillips2021immune --paired-only --limit 2 --plan-only --out outputs/phillips
sporagent batch phillips2021immune --paired-only --limit 2 --cofactor 5 --out outputs/phillips
```

第一条查询队列和切片清单，输出 `plan.json`。第二条从 SPORA 公开存储下载两张切片需要的原件，核验同切片的图像和掩膜，生成归一化矩阵、叠图和 `index.html` 报告。`batch.json` 保留下载入口、SHA-256、网格和核验结果。`slices.csv` 可用于筛选或导入其他目录。重复运行会复用已校验的下载和输出。

切片按队列编号、`tissue_id`、成像模态和像素尺寸去重。可用 `--accession` 或 `--tissue` 精确选择，两个参数均可重复。`--max-download-mib` 可限制本次新下载量。批处理的默认 arcsinh cofactor 是 5，可按实验要求覆盖。

| 代码 | 核验条件 |
| --- | --- |
| `2` | 发布方把相同 `tissue_id` 的 H&E 和多重图像都标为 `exact`，两份可读图像的像素尺寸、物理比例和网格原点一致 |
| `2?` | 有 H&E 或配准线索，仍缺可读图像、发布方明确声明或一致的坐标网格 |
| `3`、`cell` | 同编号的细胞掩膜、实际测量通道和图像网格通过检查，逐细胞矩阵生成成功 |
| `3?` | 缺少可核验的细胞掩膜、通道表或矩阵结果 |

配对确认依据是发布方的配准声明和坐标网格检查。报告里的叠图供查看配准与分割；网格核验会记录缺项，已经获得的其他切片可以继续处理。

## 构建和归一化矩阵

从官方目录下载目标队列，保留原目录名。从 `metadata/tissues.parquet` 取得对应 `tissue_id`，并选取同一像素尺寸的原图与细胞实例掩膜。

```bash
sporagent run --dataset-dir data/allam2022spatially --accession BIA-SPORA-001 --tissue "<tissue_id>" --modality imc --mpp 1.0 --output outputs/tissue.h5ad
sporagent normalize --dataset-dir data/allam2022spatially --tissue "<tissue_id>" --modality imc --mpp 1.0 --cofactor 5 --output outputs/tissue_arcsinh.h5ad
```

`run` 会先核对官方队列编号，再处理本地文件。`normalize` 直接处理本地队列。`<tissue_id>` 要替换成实际编号，`--cofactor 5` 是归一化参数示例，需按所用实验协议选择。

AnnData 沿用 scRecouter-spatial 的行列布局。`obs` 是分割掩膜中的细胞，`var` 是该切片实际测到的蛋白标记。`X` 保存每个标记在细胞内的原始像素平均强度。传入 `--cofactor` 时，`layers["arcsinh"]` 增加 `arcsinh(X / cofactor)`。`obsm["image_xy"]` 和 `obsm["spatial"]` 分别保存像素和微米坐标。矩阵保留表达含义、输入来源和校验值。

矩阵构建依赖同一分辨率的多通道图像和细胞实例掩膜，并按块读取图像。可用 `--mask-set instances_virtues` 指定分割版本。缺少实例掩膜、通道数不符或坐标网格尺寸不符时会明确报错。

[SPORA 源数据格式](https://spora.epfl.ch/docs/io/format.html) · [SRAgent-spatial](https://github.com/moujinpeng6-bit/SRAgent-spatial) · [scRecouter-spatial](https://github.com/moujinpeng6-bit/scRecouter-spatial)
