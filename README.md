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
