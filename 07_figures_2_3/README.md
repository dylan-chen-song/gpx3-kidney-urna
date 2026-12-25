# GPX3 主文图 1 和图 2 生成脚本

图 1 使用两行选区，分别为 Calgary 1A_066 和 4A_067。图 2 的 A–C 来自 2A_036，D 比较 18 个分析单位的 GPX3 总数与阴性探针 P99，E 保留 31 个单位的类别构成。统计图采用 Paul Tol High Contrast 配色。

## 从已有素材重建

使用 Python 3.12，在解压目录运行以下命令。rebuild.py 是本次增加的入口，调用归档各阶段的生成脚本，只输出图 1 和图 2。未提供数据、模型或图片。

    python -m pip install -r requirements.txt
    python rebuild.py /path/to/gpx3 --out ./figures

参数可以是保留原有 work 与 outputs 目录的项目根目录。也可以将以下素材放入同一文件夹，再把该文件夹路径作为参数。

- GPX3_Figures_1-2_v2_CN.pdf，取自 Drive 的 GPX3_Figures_1-2_CN_code_Drive.zip 内的 original 目录。
- 06_2A_036_ROI01_ABC_paper_light.png 及同名 .json，取自提亮版 8 选区导出。
- 图 1 无内嵌字母的四张图 1A_066_A.png、1A_066_B.png、4A_067_A.png、4A_067_B.png，来自 GPX3_Paul_Tol_Fig4_PT/inputs/roi。在原项目内运行时会直接调用 prepare_rois.py 重新裁出这些图。
- control_by_probe.csv 和 00_unit.csv.gz，分别来自 GPX3_R345_TroutPy_v2/results 和 GPX3_127_9/results。也可提供图 2D 已整理输入 negative_probe_totals.csv、GPX3_counts.csv。

程序输出两张图各自的 PDF、PNG 以及 Figure_2D_data.csv，逐一核对阴性探针阈值，并报告 PNG 的 SHA-256 是否匹配主稿。已在原项目根目录、固定版本环境下验证两张 PNG 逐字节相同。PDF 的创建标识可随运行变化。

## 脚本与绘图工具

- english/extract.py 和 build_en.py 用 PyMuPDF 拆出原中文 PDF 矢量图层、重排英文标注和嵌入单视野三联图。早期图 1 统计图及图 2 环形图沿用归档图层，最初从原始表格生成这些图层的脚本未找到。
- layout/build.py 由入口调用 recolor 和 verify 函数。roi_grid.py 用 PyMuPDF 和 Pillow 完成双行布局与图像核对。palette.py 统一统计图颜色。原脚本直接运行时会调用其他主图，请使用顶层入口重建图 1–2。
- fig2_AE/assemble.py 删除旧面板，重新编号。fig2_P99/build.py 用 pandas、NumPy 复核 P99 后，通过 PyMuPDF 绘制对数轴、阈值线、点和文字。blurhash 仅用于预览元数据。历史中间图注不用于当前主稿。
- roi 目录提供上游工作台导出源码备查。两份 batch.cjs 分别用于图 1 无字母选区和图 2 提亮选区。SciPy 高斯平滑，scikit-image 提取等高线，浏览器 Canvas 2D 绘制，Playwright 批量导出，Swift CoreGraphics 与 ImageIO 合成。上游程序依赖原工作台数据缓存、选区标注和 macOS 环境。已有上述素材时无需运行。roi/build.py 为工作台 src/build.py 的副本，沿用原项目相对路径。
