# 论文图版说明（7a_figures.smk）

**用途**：本文件是最终正文图 / 附图的唯一说明文档。每个 figure 一节，每个 panel 一小节，按"输入 → 变换 → 画法 → 版式数字 → 产物"五要素写清。

**唯一真相**：脚本常量是**执行真相**，本文件是**描述**。两者不一致时以脚本为准，并在改图时同步更新本文件（`workflow/scripts/figures/figureN.py` → 本文对应小节）。

**Stage 约定**：

- 规则：`workflow/rules/7a_figures.smk`，一个 figure 一条 rule（`plot_figure1`、`plot_figure_s1` …）。
- 脚本：`workflow/scripts/figures/`，每个 figure 一个独立脚本。
- 产物：`results/7a_figures/`（**真实目录**，不是软链；worktree 里写这里不会污染主仓库）。
- 环境：`workflow/envs/final_figures.yml`（cnsplots 0.8.0 + pypdf + poppler）。
- 脚本**不 import 任何 stage renderer**，只读上游已产出的表，改图不会触发其它 stage 的重算；唯一共享依赖是 house-style 库 `workflow/src/figures.py` 里的纯绘图 helper，以及 `workflow/scripts/figures/figure_limits.py` 里的 DR/DL 轴范围常量。
- DR/DL 轴范围：所有图的 DR / DL 轴统一取 `figure_limits.py` 的 `DR_AXIS_LIMITS = (−1.5, 0.3)` 与 `DL_AXIS_LIMITS = (0, 10)`（数值来自 Figure 2 panel C）。超出窗口的点不画——最终图关闭了 scatter 裁剪，画出去会落到坐标区外；新增 DR/DL 面板时导入这两个常量与 `inside_limits()`，不要再按各图数据极值推导。
- 圆点裁剪：`unclip_scatter_markers()` 把 `Axes.scatter` 的默认 `clip_on` 改为 `False`。matplotlib 默认按坐标区矩形裁剪，贴在轴限上的圆点（如 Figure 1 D 插入图的 ORF 两端，Figure 3 D 与 Figure 4 的 DL=0 底边）会被削成半圆；改为不裁剪后圆心在框内的点整圆绘制，拟合线/轨迹线仍照常裁剪。五个最终图统一调用 `figures.apply_final_figure_style()`（= `apply_house_style(panel_label_pad_pt=0)` + 该补丁）；pipeline 的 stage 图仍只调 `apply_house_style()`，因为它们的坐标轴会故意截断离群点，不裁剪会把点画到框外。

**重建单张图**（worktree 里必须带 `--directory`）：

```bash
env -i HOME="$HOME" USER="$USER" TMPDIR=/tmp \
  CONDA_PKGS_DIRS=/data/c/yangyusheng_optimized/DIT_HAP_analysis/.snakemake/conda-pkgs \
  PATH="/data/a/yangyusheng/miniforge3/condabin:/data/a/yangyusheng/miniforge3/bin:/usr/local/bin:/usr/bin:/bin" \
  /data/a/yangyusheng/.local/share/mamba/envs/snakemake/bin/snakemake \
  --directory "$(pwd)" --use-conda --cores 2 \
  --conda-prefix /data/c/yangyusheng_optimized/DIT_HAP_analysis/.snakemake/conda \
  -R plot_figure1 -- results/7a_figures/figure1.pdf
```

`-R` 是必须的：脚本不在 rule 的 `input` 里，改脚本不会触发重跑；`--` 之前不能跟目标（会被 `--forcerun` 吃掉）。其它图把 `plot_figure1` 与目标路径换成对应的（如 `plot_figure_s1` / `results/7a_figures/figure_s1.pdf`）。

---

## Figure 1 — DIT-HAP 流程、覆盖度、spike-in、LFC 轨迹、FACS 验证与聚合算法

**画布**：A4 整页 595.28 × 841.89 pt（210 × 297 mm）。`cns.multipanel` 只决定宽度，所以内容画布宽 515.28 pt（= 595.28 − 2 × 40 pt 页边距）、高由四行面板推出（实测 658.1 pt）；组装时 pypdf 把内容页贴到 A4 页 (40, 40) pt 处（距左、距上各 40 pt，右侧也留 40 pt），页面其余部分留白。内容画布本身由 `cns.multipanel(max_width=515.28, unit="pt")` 流式排版，三个 `mp.newline()` 隔开四行：

```
A 行：     10（字母带 = 7.2 标签高 + 2.8 净空） + 141.6（示意图页面实际高度） + 6（行距）            = 157.6
B/C/D 行： 7.2（字母带） + 17.3（图例，实测） + 100（面板高） + 26（下方装饰）                        = 150.50
E 行：     6（行距） + 7.2（字母带） + 6.6（图例，实测） + 171（容器高） + 0（行距由 F 的 margin_top 给） = 190.80
F 行：     6（行距） + 7.2（字母带） + 120（容器高） + 26（下方装饰：x 刻度 + 标题）                  = 159.20
            内容高合计 658.1，贴到 841.89 高的 A4 页上距顶 40 pt 处
```

B/C/D 用同一个 100 × 100 pt 方形 axes，三块绘图区大小一致、长宽相等（house 面板契约 80–150 pt 内）；A4 宽度下这一行右端会留出空白。E 是一个 509.28 pt 宽的空白容器 axes，内部再排 4 列 × 2 行的 mini axes（每个 80 × 60 pt，字号沿用 house 的 8/7 pt）；图例一行放在容器上方。F 是一个 **400 × 120 pt** 的空白容器 axes，左对齐、右侧留白；内部按点坐标排五个 inset axes（左侧镜像剖面、中间过渡、右侧聚合曲线）。F 的 x 刻度标签与 x 标题放在容器**下方**的 26 pt 装饰带里（与 B/C/D 的 `margin_bottom` 同理），所以 120 pt 容器内只放绘图区本身。

**版式机制**：`mp.panel()` 的 `width/height` 是 axes 尺寸，面板的外框在渲染时再加上**实测**的 y 轴装饰宽度（刻度标签 + ylabel）与右边距 10 pt。所以 B/C/D 从左往右流式排列、行首贴页面左边；ylabel 变长只会把它自己这一列往右推，不会压到前一个面板。面板字母由 multipanel 放在每列外框的左缘（8 pt 粗体），A、B、E、F 的字母因此都在 x = 0。E、F 的 inset axes 用 `container.inset_axes()` 建，位置是容器 axes 的分数坐标，渲染时自动跟随容器。

**产物**：

| 文件 | 说明 |
|---|---|
| `results/7a_figures/figure1.pdf` | 最终矢量图：单页 A4，内容距左、上、右各 40 pt |
| `results/7a_figures/figure1.review.png` | 360 dpi 评审位图，由最终 PDF 栅格化（含 A 面板） |
| `results/7a_figures/_work/figure1_canvas.pdf` | 叠加示意图前、贴 A4 前的内容画布（A 区空白，515.28 × 470.7 pt）；排查版式时看这个 |

**为什么 A 面板用 pypdf 叠加**：matplotlib / cnsplots 没有把 SVG/PDF 当矢量嵌入的 API，`ax.imshow` 一定栅格化。脚本先用 matplotlib 画整张画布（A 区留白），再用 `pypdf` 把示意图 PDF 等比缩放、平移进 A 区，最后 `merge_transformed_page` 合成单页 PDF。示意图的 4 个 Arial 子集与 4 张 601 ppi 位图都原样保留。

---

### Panel A — DIT-HAP 工作流示意图（外部绘制）

| 要素 | 内容 |
|---|---|
| 输入 | `resources/figures/figure1a.pdf`（单页，页面框即内容框，510 × 141.6 pt） |
| 变换 | 不缩放（×1.0000）：预留框就是示意图页面框 510 × 141.6 pt，pypdf 原样平移到该框，不加边、不缩放 |
| 画法 | multipanel 建一个空 axes（`set_xticks([]) + set_yticks([]) + set_axis_off()`，清刻度是为了让 multipanel 量到 0 宽的左装饰）；`pypdf` 的 `PdfWriter(clone_from=canvas)` + `merge_transformed_page(schematic, Transformation().scale(s).translate(x,y))`；坐标原点是 PDF 左下角 |
| 版式 | 预留框 `x=5.775, y_top=10, w=510, h=141.6`（示意图页面框原尺寸；右缘比 515.28 pt 的内容画布多约 0.5 pt，pypdf 合成时会被页面框裁掉这一条）；不裁边、不补白边 |
| 产物 | 并入 `figure1.pdf` |

可编辑母版是 `resources/figures/figure1a.svg`；**管线只读 PDF**。SVG 换新后需重新导出 PDF（当前 PDF 由 PDFKit 生成，文字保持矢量）。

---

### Panel B — Traditional Tn-Seq vs DIT-HAP 的 LFC 覆盖度

| 要素 | 内容 |
|---|---|
| 输入 | `results/2a_coverage/cross_dataset/lfc_coverage_comparison.tsv`（`compare_lfc_coverage` 产出） |
| 必需列 | `dataset`、`fypo_class`、`n_lfc`、`pct_lfc`（缺列在 I/O 边界直接报错） |
| 变换 | 只取 `LD_haploid`（显示名 `Traditional Tn-Seq`）与 `HD_DIT_HAP`（显示名 `DIT-HAP`）；`coverage_pct = pct_lfc × 100` |
| 类顺序 | `inviable → viable → depends_on_conditions → unknown → total`，显示名 `Inviable / Viable / Depends on\nconditions / Unknown / Total` |
| 画法 | `cns.barplot(x="coverage_pct", y="class_label", orient="h", hue="dataset_label", hue_order=[Traditional Tn-Seq, DIT-HAP], palette=SERIES_COLORS[2,3], order=类顺序)`；柱端 `ax.bar_label` 标 `n_lfc` 千分位整数，无星号、无脚注 |
| 高亮 | Inviable 组（索引 0）画 `axhspan(-0.5, 0.5)`，accent 色（palette 0）8% alpha；该组刻度文字同色加粗 |
| 轴 | x `Covered genes (%)`，刻度 0/20/40/60/80/100，上限 112 只给柱端数字留头空；y `FYPO viability class` |
| 版式 | axes `100 × 100` pt，由 flow 排到行首（x 含实测 ylabel 宽度）；图例两列、无边框，用 `bbox_to_anchor=(0, 1)` 挂在 axes 上方，由 multipanel 实测为顶部装饰 |
| 产物 | 并入 `figure1.pdf` |

数据口径：`n_lfc` = 至少一个通过 hard filter + 重复合并（`release/insertion_level/LFC.tsv`）且满足 `IN_GENE_FILTER` 的插入所覆盖的基因数；分母为 `gene_result` 的 5,126 个蛋白编码基因。无置信区间、无 p 值（2026-11-07 用户决定）。

---

### Panel C — Spike-in 稀释线性

| 要素 | 内容 |
|---|---|
| 输入 | `results/1a_pcr_qc/spike_in_stats.tsv` |
| 必需列 | `Sample`、`Name`、`Relative_Dilution_Ratio`、`Relative_Read_Ratio` |
| 变换 | 丢弃 `Spikein0`（零稀释参考，读数为 0，会把拟合锚到 −inf）；`Name` 的 `Spike-in Insertion ` 前缀换成 `#`；按 `Name` 稳定排序固定颜色顺序 |
| 画法 | `cns.regplot(x="Relative_Dilution_Ratio", y="Relative_Read_Ratio", color="Name", add_equation=True)`——`color=` 而不是 `hue=`：每个位点一个图例项，但全局只拟合一条线。cnsplots 自带左上 `r / P` 标注与右下拟合方程 + R² |
| 图例 | `cns.take_legend_out(title="Spike-in")`，右侧竖排 #1–#5 |
| 轴 | `log₂(relative dilution ratio)` / `log₂(relative read ratio)` |
| 版式 | axes `100 × 100` pt，紧随 B；图例 `cns.take_legend_out` 移到 axes 上方右侧竖排 |
| 产物 | 并入 `figure1.pdf` |

不用 y=x 参考线：稀释比是设定值、读数是测量值，参考线会暗示两者应当逐点相等。

---

### Panel D — 基因级 LFC 时间轨迹

| 要素 | 内容 |
|---|---|
| 输入 | `<HD_DIT_HAP release>/gene_level/LFC.tsv` |
| 必需列 | `Systematic ID`、`FYPOviability`、`YES0`…`YES4`（缺列在 I/O 边界直接报错） |
| 变换 | 只留 `inviable` 与 `viable` 两类；宽表 melt 成每基因每世代一行；`YES0…YES4` 映射到世代 `0 / 2.352 / 5.588 / 9.104 / 12.48`（上游 config 的 time_points） |
| 画法 | 每个类别把全部基因 pivot 成"一列一基因"，一次 `ax.plot` 画完整类：线宽 0.5 pt、alpha 0.05，密集处靠叠加变深。inviable 用 accent（palette 0），viable 用 palette 1；inviable 的 zorder 更高，重叠处保留高亮色。`axhline(0)` 灰色虚线 |
| 图例 | 每类一个不透明色块（线本身不带 label，否则上千条曲线各成一个图例项），标签带样本量 `Inviable (n = 1,082)` / `Viable (n = 3,161)`；单列、无边框，横跨 axes 上边缘（下半在图内），`pad_top` 把下半高度还给行基线 |
| 轴 | x 刻度 `0 / 2.4 / 5.6 / 9.1 / 12.5`（世代数取三位小数会在 100 pt 内打架，标签只做显示舍入）；x `Generations`，y `Gene-level LFC (log₂)` |
| 版式 | axes `100 × 100` pt，紧随 C；x 刻度 + xlabel 由 `ROW_BELOW_DECORATION_PT` 预留 |
| 产物 | 并入 `figure1.pdf` |

---

### Panel E — FACS 验证基因的耗竭曲线 vs DIT-HAP

| 要素 | 内容 |
|---|---|
| 输入 | `resources/curated/FACS_depletion_curves_from_XH.xlsx`（XH 提供的 FACS 耗竭曲线）+ 上一个 panel 同源的 `gene_level/LFC.tsv` |
| 必需列 | FACS：`Name`、`Strain_alias`、`Generations`、`LFC`；release：`Name` 与 `YES0`…`YES4`（缺列在 I/O 边界直接报错） |
| 数据形状 | workbook 是 tidy 长表（每行 = 基因 × 菌株 × 时间点），10 个基因、每株 9 个时间点（Spore + YES0…YES7），共 171 行；panel 去掉 `orc6`、`srb4` 后画 8 个基因（`FACS_EXCLUDED_GENES`）；`fal1` 只有 `Strain#1`，没有 `Strain#2` |
| 变换 | 每个基因把 FACS 两条独立菌株曲线与 release 的 5 点 LFC 拼成一张长表：`gene / source / series / generation / lfc`。**符号对齐**：FACS 的 LFC 以耗竭为正，release 以耗竭为负，故 FACS 乘 −1 后与 panel D 同向（耗竭基因向下）。共享 y 范围取两源合并后的最小值/最大值向外取整 |
| 画法 | 一个 509.28 pt 容器 axes（`set_axis_off()`）内嵌 8 个 `inset_axes`，4 列 × 2 行、按基因名排序（每行 4 个）。每格画 3 条线：DIT-HAP（palette 4 绿）、FACS `Strain#1`（palette 5 鲑红）、FACS `Strain#2`（palette 6 紫）——两条是独立菌株而非技术重复，所以都画，各用一色、不用线型区分；三条数据线线宽 2 pt（用户指定，覆盖 house 默认 1.5）、`alpha=0.8`，图例色块保持不透明；零线灰色虚线 0.5 pt；基因名斜体加粗作 title（house 8 pt） |
| 轴 | 全格共享 x `0–12.8`（刻度 0/4/8/12）与 y（刻度间隔 2、向外取整）；只有第一列显示 y 刻度标签、只有底行显示 x 刻度标签；两个共享轴标题用容器 `text()` 居中在整个网格上，不用某个 mini axes 的 label |
| 图例 | 一行三列、无边框，挂在容器 axes 上方（`loc="lower center"`，锚点 x = 网格水平中心 = 209/509.28 ≈ 0.411），水平居中于整个网格：`DIT-HAP`、`FACS Strain#1`、`FACS Strain#2`；multipanel 把它量作 E 的顶部装饰（实测高 6.6 pt、宽 152.6 pt） |
| 版式 | mini axes `80 × 60` pt（4 列共 350 pt，加左侧 34 pt 后仍留白）；列距 10 pt、行距 16 pt（给下一行 8 pt title 留位）；左侧 34 pt（y 刻度 + 旋转 y 标题）、底部 22 pt（x 刻度 + x 标题）、顶部 13 pt（首行 title）；容器高 = 13 + 2×60 + 16 + 22 = 171 pt；图例在容器外上方另计；E 的 `margin_bottom=0`（到 F 的行距由 F 的 `margin_top` 给） |
| 产物 | 并入 `figure1.pdf` |

数据口径：FACS 表的 `Generations` 每株各自记录（同名的 YES 时间点不等于同一世代值），因此不能共用 x 向量；`Spore` 恒为 0，有三个 block 的 YES0 略小于 0（如 `arg6/Strain#1` 的 −0.18），x 下限留到 −0.3。

---

### Panel F — 从 insertion level 到 gene level 的加权聚合（cdc7 实例；figure 中为 Panel D）

| 要素 | 内容 |
|---|---|
| 输入 | `<HD_DIT_HAP release>/insertion_level/LFC.tsv`（每插入方向一行 × YES0…YES4）、`insertion_level/insertion_weights.tsv`（长表：插入 × 时间点的基因内归一化权重，同基因-时间点求和为 1）、`gene_level/LFC.tsv`（右侧珊瑚色基因级曲线）、`resources/external/pombase/<version>/genome_region/coding_gene_primary_transcripts.bed`（primary transcript 的 CDS/intron 分段与 ORF 边界） |
| 必需列 | release 两表：`Chr`、`Coordinate`、`Strand`、`Target` + `YES0`…`YES4`，weights 另加 `Timepoint`、`Weight`、`Systematic ID`；BED：`Systematic ID`、`Feature`、`Start`、`End`、`Strand`、`ParentalRegion_start`、`ParentalRegion_end`（缺列在 I/O 边界直接报错） |
| 示例基因 | 固定在 `AGGREGATION_GENE_ID = SPBC21.06c`（cdc7）；选它而不是逐次挑：在 inviable 基因里，它是唯一同时有 ≥10 个测得 TTAA 位点跨过 ORF、且有 ≥3 个末端位点在 12.5 代仍停在 0 附近（LFC > −0.5）的基因。换基因只改这一个常量，但聚合核对（见下）会要求该基因在 gene-level 表里存在 |
| 变换 | ① `LFC.tsv` 与 `insertion_weights.tsv` 按 4 级插入键 + `Timepoint` 拼成一张长表（每个插入方向一行 × 5 个时间点）。② **左块逐方向**：每个插入方向直接取该行的 `lfc`（LFC 热图）与 `Weight`（权重热图，基因-时间点内归一化）；**棒棒糖按相对基因转录方向判别**（`is_sense = Strand == gene_strand`：`cdc7` 为负链 `−` 基因，故 `−` 链插入为 Sense、`+` 链插入为 Antisense），只标该位点有没有 Sense / Antisense 插入，不再编码权重或显著性。③ **右块与核对仍按位点合并**：同一坐标的 +/− 两方向共享物理位点，`site_weight = ΣWeight`、`site_lfc = Σ(Weight·LFC)/site_weight`；右侧灰色轨迹画位点级 `site_lfc`。④ 坐标换到 ORF 坐标：plus 链 `coord − ParentalRegion_start`、minus 链 `ParentalRegion_end − coord`；插入与热图列都按位置排序，同一位点先 Sense 后 Antisense |
| 聚合核对 | 画之前把 `Σ(site_weight · site_lfc)` 与 release 的 gene-level 行逐时间点比较；偏差 > `AGGREGATION_TOLERANCE = 1e-2` 直接报错（实测 3.79e-4，覆盖 release 的三位小数舍入）。这一步只防图内 join 错位，不改变任何发布值 |
| 画法 | **左块 = 上插入图 + 上下两个热图**。上 **22 pt**：`vlines + scatter` 双向插入图，x = ORF 坐标，Sense（相对基因同向）固定向上 `+1`、Antisense（反向）固定向下 `−1`，**高度不编码任何量**；Sense 用 palette 2 赭黄 `#e1a22e`、Antisense 用 palette 6 紫 `#8b6fa8`，竖线 0.8 pt、圆点 10 pt²；y 轴无刻度、无标题。同一 axes 的 y = 0 处画**基因模型**：intron 一条 0.5 pt 横线 + CDS `barh` 实心块（palette 3 蓝 `#4e5a8a`，高 0.5 数据单位），画在插入之上，插入茎像从基因体上下长出；bar 两端外标 `5'` / `3'`（1 pt offset，`clip_on=False`）。下方 76 pt 上下叠两个 `imshow` 热图（`aspect="auto"`、`interpolation="nearest"`）：**上 = 插入 LFC、下 = 归一化权重**；两者的 **x 轴 = 42 个插入方向**（按 5′→3′ 从左到右，同一位点 Sense 左 Antisense 右）、**y 轴 = 5 个世代 YES0…YES4**（从上到下）。LFC 用珊瑚 accent 单色相 ramp（深珊瑚 `-8` → 白 `0.6`，`Normalize(-8, 0.6)`），权重用白 → 青 single-hue ramp（`Normalize(0, 0.14)`）。每个热图上方 10 pt 带内：名称（`log₂ LFC` / `Weight`）作标题放**热图左上**；**1/3 宽**的渐变条**右缘与热图右缘对齐**，范围文字（`-8 → 0.6` / `0 → 0.14`）在条正下方**居中**。**中/右**：过渡箭头、`Weighted aggregation`、单行分式公式（`\frac{\sum_i w_i\cdot\mathrm{LFC}_{i,t}}{\sum_i w_i}`，上下堆叠的分子/分母）整体**垂直居中**于 120 pt 面板，右侧 aggregate 本身不变（灰色位点轨迹 1.0 pt、alpha 0.3，珊瑚 gene-level 3.0 pt；零线灰虚线） |
| 图例 | 基因模型右侧空白区（`AGG_ORIENT_LEGEND_PT = (153, 84, 74, 38)` pt）放置独立矢量子 axes `orientation_legend`，以圆角白卡展示紧凑 **PB[*ura4*⁺] 相对基因方向图例**：两行按**左棒棒糖 — 中 Sense/Antisense 文字 — 右迷你基因 `5'→3'` 与嵌入式 `ITR | ura4⁺ | ITR` 方向箭头（高 `4.0 pt`）**排布（Sense 同向、赭黄、向上棒棒糖；Antisense 反向、紫、向下棒棒糖）。右侧 `Insertion-level LFC`/`Gene-level LFC` 保持原样（aggregate axes 顶部、一列两行、水平锚点 0.7） |
| 轴 | 插入图：x = ORF 坐标（0/1,000/2,000/3,000，千分位）+ `Position along gene (bp)`；y 无刻度。两个热图：x = 插入方向（42 列，无刻度），容器 `text()` 在下方写 `Insertions (5'→3')`；y = `Generations`（0/2.4/5.6/9.1/12.5，4.5 pt；`Generations` 标题只在上面那个热图左侧）。右侧 aggregate x `Generations`、y `Gene-level LFC (log₂)`，刻度 0…−8、y 上限 +1.5 不变 |
| 版式 | 容器仍 **353.33 × 120** pt；左装饰 25 pt、左 axes 宽 **120 pt**。上插入图 **120 × 22**，其 bp 刻度 + 坐标轴标题占 **18 pt**；下方 **76 pt** 给两个热图：每个 block 34 pt（图像 24 + 上方 scale 带 10），中间 **8 pt** 缝；热图区与 bp 装饰带之间再留 **4 pt**。中间过渡区收窄为 **83.33 × 120**、右 axes **100 × 120** 不变（`AGG_RIGHT_X_PT` 仍为 253.33）；热图下方 26 pt `margin_bottom` 放 `Insertions (5'→3')` |
| 产物 | 并入 `figure1.pdf` |

数据口径：权重来自上游 `-log10(padj)` 再按基因-时间点归一化；新图的棒棒糖只表示"该位点有 + / − 插入"，不再画 padj 或归一化权重。热图画的是**归一化后**的 `Weight`（与公式里的 `w_i` 同一口径）；由于 YES0 的 LFC 恒为 0、YES0/YES1 的权重在基因内均匀，LFC 热图最上面一行与权重热图最上面两行是平色。两个方向的 `Weight` 相加即该位点的归一化权重；`site_lfc` 是这两个方向的权重加权均值，因此 `Σ(site_weight · site_lfc)` 与逐方向求和完全等价，右侧珊瑚曲线可由灰色轨迹严格复现。

---

### 面板字母

六个字母由 `mp.panel(label=...)` 自动放置：8 pt 粗体 Arial，每列外框左缘、面板顶端上方（A 用 `pad_top` 留 2.8 pt，D 用 `pad_top` 抵消图例下半，其余为 0）。`multipanel` 把它放在"实测左装饰外侧"，而列的外框左缘就是页面的列起点，所以 A、B、E、F 的字母都在 x = 0，不随 ylabel 宽度漂移。**不要**再手摆 `fig.text` 字母——会和 multipanel 的自动标签重影。

---

### 可调旋钮（全部在 `workflow/scripts/figures/figure1.py` 顶部）

| 常量 | 当前值 | 作用 |
|---|---:|---|
| `A4_WIDTH_PT` / `A4_HEIGHT_PT` | 595.28 / 841.89 | 最终页面尺寸（210 × 297 mm） |
| `PAGE_MARGIN_PT` | 40 | 内容页距 A4 页左、上、右的留白 |
| `CANVAS_WIDTH_PT` | 515.28 | 内容画布宽（= A4 宽 − 2 × 页边距），即 `multipanel(max_width=...)` |
| `PANEL_LABEL_COLUMN_PT` | 6 | 给每列字母留的那一列；`PAGE_CONTENT_WIDTH_PT = 515.28 − 6`（E、F 用它做宽度；A 用示意图自身的页面框） |
| `PANEL_LETTER_PAD_TOP_PX` | 14 | A 上方字母净空（显示像素，≈2.8 pt @360 dpi） |
| `ROW_GAP_PT` | 6 | A 行与 B/C/D 行之间（A 的 `margin_bottom`）；E、F 的行距（各自的 `margin_top`） |
| `ROW_PANEL_SIZE_PT` | 100 | B/C/D 共用的方形 axes 边长（x 由 flow 决定） |
| `ROW_BELOW_DECORATION_PT` | 26 | x 刻度 + xlabel 所占高度（`margin_bottom`） |
| `BAR_COUNT_FONT_PT` | 5 | 柱端数字字号（fit-critical 覆盖，house 允许） |
| `LFC_LEGEND_HALF_HEIGHT_PT` | 8.4 | D 的图例跨过 axes 顶边时，`pad_top` 补偿的下半高度 |
| `FACS_GRID_COLUMNS` | 4 | E 的列数；行数由 `ceil(基因数 / 4)` 自动推出 |
| `FACS_MINI_AXES_WIDTH_PT` / `FACS_MINI_AXES_HEIGHT_PT` | 80 / 60 | E 每个基因 mini axes 的尺寸（80×4 + 10×3 + 34 = 384，图例在上方另占一行） |
| `FACS_EXCLUDED_GENES` | `orc6`、`srb4` | 不画的基因（用户 2026-11-12 决定），在 frame 构建时剔除 |
| `FACS_LINE_WIDTH_PT` | 2 | E 的三条数据线线宽（用户指定） |
| `FACS_COLUMN_GAP_PT` / `FACS_ROW_GAP_PT` | 10 / 16 | E 的列距/行距；行距要给下一行基因名 title 留位 |
| `FACS_TITLE_BAND_PT` | 13 | E 首行基因名 title 的顶部留白 |
| `FACS_BOTTOM_DECORATION_PT` | 22 | E 的 x 刻度标签 + 共享 x 标题 |
| `FACS_LEFT_DECORATION_PT` | 34 | E 的 y 刻度标签 + 共享 y 标题 |
| `FACS_LFC_SIGN` | −1 | FACS LFC 符号翻转，与 release 的"耗竭为负"对齐 |
| `AGGREGATION_GENE_ID` | `SPBC21.06c` | F 的示例基因（cdc7，固定不做逐次选择） |
| `AGG_PANEL_WIDTH_PT` / `AGG_PANEL_HEIGHT_PT` | 353.33 / 120 | D 容器尺寸（左块 22+18+80 = 120） |
| `AGG_LEFT_DECORATION_PT` / `AGG_LEFT_AXES_WIDTH_PT` | 25 / 120 | D 左侧 y 装饰宽、插入图与热图区总宽（过渡列收窄 20 pt 让给左块） |
| `AGG_LOLLIPOP_HEIGHT_PT` / `AGG_GENE_X_DECORATION_PT` | 22 / 18 | 上插入图高度、其 bp 刻度 + 标题占高 |
| `AGG_HEATMAP_SCALE_BAND_PT` / `AGG_HEATMAP_IMAGE_HEIGHT_PT` / `AGG_HEATMAP_GAP_PT` | 10 / 24 / 8 | 每热图上方 scale 带、热图本体、两热图间缝（两个 34 pt block + 8 = 76，另 4 pt 留给 bp 带） |
| `AGG_TRANSITION_WIDTH_PT` / `AGG_TRANSITION_HEIGHT_PT` | 83.33 / 120 | 中间过渡区尺寸（容纳 7 pt 标签 + 10 pt 分式，总宽约 72 pt） |
| `AGG_RIGHT_DECORATION_PT` / `AGG_RIGHT_X_PT` | 25 / 253.33 | 右侧 y 装饰宽、aggregate axes 左缘 |
| `AGG_BELOW_DECORATION_PT` | 26 | D 的 `Insertions (5'→3')` 装饰带（`margin_bottom`） |
| `INSERTION_STEM_LINE_WIDTH_PT` / `INSERTION_MARKER_SIZE_PT2` | 0.8 / 10 | 插入图竖线宽、圆点面积（pt²） |
| `INSERTION_STEM_HEIGHT` / `INSERTION_Y_MARGIN` | 1.0 / 0.35 | 固定茎长（不再编码权重）、上下留白 |
| `SENSE_INSERTION_COLOR` / `ANTISENSE_INSERTION_COLOR` | palette 2 `#e1a22e` / palette 6 `#8b6fa8` | Sense / Antisense（相对宿主基因转录方向）的两种颜色 |
| `AGG_ORIENT_LEGEND_PT` | (155, 85, 71, 40) | Panel D 基因模型右侧迷你方向图例卡片位置与尺寸（pt） |
| `GENE_MODEL_COLOR` / `GENE_MODEL_BAR_HEIGHT` / `GENE_MODEL_LINE_WIDTH_PT` | palette 3 `#4e5a8a` / 0.5 / 0.5 | 基因模型 CDS 块与 intron 线 |
| `GENE_MODEL_END_LABEL_PAD_PT` | 1.0 | `5'` / `3'` 相对 bar 两端的横向 offset |
| `AGGREGATION_INSERTION_LINE_WIDTH_PT` / `AGGREGATION_GENE_LINE_WIDTH_PT` | 1.0 / 3.0 | 右侧灰轨迹、右侧 gene-level 曲线线宽 |
| `INSERTION_LFC_HEATMAP_LIMITS` / `INSERTION_WEIGHT_HEATMAP_MAX` | (−8, 0.6) / 0.14 | 两个热图的色阶范围（LFC 深珊瑚→白，权重白→青） |
| `HEATMAP_SCALE_STRIP_WIDTH` / `HEATMAP_SCALE_TITLE_Y` / `HEATMAP_SCALE_TEXT_Y` | 1/3 / 0.70 / 0.25 | 渐变条宽度（右对齐）、标题纵向位置、范围文字纵向位置 |
| `HEATMAP_TICK_FONT_PT` / `HEATMAP_SCALE_TITLE_FONT_PT` | 4.5 / 5.0 | 世代行标签、scale 带文字字号 |
| `AGG_ARROW_Y` / `AGG_LABEL_Y` / `AGG_FORMULA_Y` | 0.48 / 0.52 / 0.32 | 中间过渡块箭头/标题/公式的纵向位置（`AGG_FORMULA_Y` 为公式块垂直中心，整体居中于 120 pt） |
| `AGGREGATION_LHS_FONT_PT` / `AGGREGATION_RHS_FONT_PT` / `AGGREGATION_FORMULA_GAP` | 7.0 / 10.0 / 0.02 | 公式等号左侧标签与右侧分式的字号（pt）、两段间距（过渡 axes 宽度比例）；右侧 10 pt 分式宽约 35.5 pt，与左侧 7 pt 标签合计约 72 pt，在 83.33 pt 过渡列内居中 |
| `AGGREGATE_HEADROOM` | 1.5 | 右图 y = 0 上方的空带（给两行图例；刻度仍到 0） |
| `AGGREGATION_TOLERANCE` | 1e-2 | 图内加权聚合与 release gene-level 行的最大允许偏差 |

改 axes 尺寸后画布高度自动重算；B/C/D 不会再被"摆到中间"，它们总是从行首左对齐。若想改变面板之间的空隙，调 `mp.panel(..., margin_right=...)`（默认 10 pt）。

---

## Figure 2 — 耗竭动力学：一条拟合曲线如何定义 A、DR、DL

**画布**：A4 整页 595.28 × 841.89 pt（210 × 297 mm）。内容画布宽 515.28 pt（= 595.28 − 2 × 40 pt 页边距）、高由各面板行推出（当前实测 464.6 pt = A/C 行 7.2 + 100 + B/D 行（行距 10 + 7.2 + 258）+ F/G 行（行距 10 + 7.2 + 65））；组装时 pypdf 把内容页贴到 A4 页 (40, 40) pt 处（距左、距上、距右各 40 pt），页底留约 337 pt 空白。

**当前是 A、B、C、D、E、F、G 七个面板**（2026-11-13 起逐步搭建；2026-12-21 去掉原 F（菌落平板条）与原 G（WT2nonWT/E2V donut），原 H/J 改为 F/G）。第一行左侧 A 是"模型定义"面板：数据 → 公式 → 参数的分析流程，右侧用 mtf1 的真实拟合把三个参数画成几何元素；A 右侧的 C 是 DR 与 DL 的分布（全体基因），每个直方图的空白角里嵌一组 viable / inviable 小图；第二行 B 在 A 正下方、等宽，用 2×2 的四个基因展示同一模型在真实数据上的拟合；D 在 B 右侧、C 正下方，是外部绘制的生长表型分类示意图，取 C 的列宽等比缩放后矢量叠加；E 挂在 D 下方、同一列，是五类生长表型的 DR 小提琴图；最后一行 F、G 并排，各自左边是该组（WT2E / E2WT）的四分子解剖示例平板图（外部 PDF，与 D 同一套叠加机制）、右边是同组验证结果 donut，两个 donut 共用一个图例。

**产物**：

| 文件 | 说明 |
|---|---|
| `results/7a_figures/figure2.pdf` | 最终矢量图：单页 A4，内容距左、上、右各 40 pt |
| `results/7a_figures/figure2.review.png` | 360 dpi 评审位图，由最终 PDF 栅格化 |
| `results/7a_figures/_work/figure2_canvas.pdf` | 叠加示意图前、贴 A4 前的内容画布（515.28 × 464.6 pt，D、F/G 的图区空白）；排查版式时看这个 |

---

### Panel A — 模型定义：数据 → Gompertz 公式 → 三个参数（mtf1 示例）

**版式**：一个 `236 × 100` pt 的容器 axes（字母 A 由 multipanel 放在列首）。容器内部分三块：

```
x 2–80    左侧流程列（78 pt 宽）：数据框 / 公式框 / 参数框，竖直箭头连接
x 80–101  水平箭头（约 20 pt），指向右侧曲线
x 101–126 解剖图的 y 轴装饰（y 刻度 + 旋转 ylabel）
x 126–226 解剖图 axes（100 × 76 pt）
x 226–236 右边距（给最右 x 刻度标签留位）
```

| 要素 | 内容 |
|---|---|
| 输入 | `<HD_DIT_HAP release>/gene_level/gene_level_fitting_statistics.tsv`（release 的基因级拟合表，一行一个基因） |
| 必需列 | `Name`、`time_points`、`A`、`DR`、`DL`、`R2`、`t_inflection`、`y_inflection`、`YES0`…`YES4`、`YES0_fitted`…`YES4_fitted`（缺列在 I/O 边界直接报错） |
| 变换 | 按 `Name == "mtf1"` 取唯一一行（缺失或重复都报错）；`time_points` 的逗号串解析为世代向量 `0 / 2.352 / 5.588 / 9.104 / 12.48`；平滑曲线由发布的 `A/DR/DL` 代入模型求值（300 点）；`*_fitted` 五列只用来核对模型一致（逐点偏差 ≤ 5e-3，覆盖参数舍入的传播），不用于摆线。mtf1：A = −5.509、DR = −0.656、DL = 4.606、R² = 0.999、t_inflection = 7.698、y_inflection = −2.027 |
| 流程框 | 圆角框 `78 × 17 / 33.5 / 19.5` pt，浅灰底 `#f7f7f7`、灰色 0.6 pt 描边；框间竖箭头（灰色 0.8 pt，`mutation_scale=6`）；顶部框文字 `Time-series LFC data` 6.5 pt；底部框 `Extracted parameters` 6.5 pt + 彩色参数名 `DR / DL / A` 7 pt 加粗。每个框的内容块都按框的几何中心水平、垂直居中：顶部框单行居中；公式框内第一行与分式块作为整体在框内垂直居中（行间 1 pt 间隙）；底部框的标题与参数名行以 8.5 pt 间距对称居中 |
| 公式 | 放在中间框，6.5 pt，整个两行块在框内垂直居中：① `LFC(t) = A·exp(−exp[`；② 括号包住上下堆叠的分式 `DR·e / A`，后接 `(DL−t) + 1])`。分式分子/分母行距 7.5 pt、细横线（0.4 pt）两端各外延 1 pt；包分式的左右括号按分式块高度动态放大字号，仍走同一 `FormulaPiece` 排版。参数名 `A / DR / DL / A` 带同色 25% alpha 圆角底（`FancyBboxPatch`）。**实现注意**：matplotlib 的 mathtext 不支持 `\colorbox`，所以公式被拆成若干 `FormulaPiece`，用 Agg renderer 逐段量宽后在框内左→右排，参数段再按实测 bbox 画圆角底；全程矢量、可进 Illustrator 编辑 |
| 参数配色 | `A` = Cell 槽 2 赭黄 `#e1a22e`；`DR` = 槽 6 紫 `#8b6fa8`；`DL` = 槽 4 绿 `#5f9862`。数据与拟合线用中性色：曲线 = 槽 3 蓝灰 `#4e5a8a`（1.5 pt），实测点 = 槽 9 灰 `#6b6b6b`（`s=12`、白边 0.4 pt）。DR/DL 特意避开红与青：这两个色在 Figure 1 里是 inviable / viable 的类别色，Panel C 的嵌入小图沿用它们 |
| 解剖图 | 实测 5 点 + 拟合曲线；灰色点线 `y=0` 基线。三条 guide 全部用参数色：① **A**：`y=A` 横虚线（4,2），右端圆点，标签 `A (asymptote)` 在渐近线右段上方（x = 6）；② **DR**：拐点切线 `y=DR·(x−DL)`（点划线 5,1.4,0.8,1.4），在交点处画圆点 `(t_inflection, y_inflection)`，标签 `DR (slope)` 在拐点圆点右上方；③ **DL**：`x=DL` 竖点线（1,1.6）从 `y=0` 到轴底，两端各一个圆点，标签 `DL (intercept)` 在顶端右侧。所有 guide 线宽 1 pt、圆点 `s=16`。拟合优度 `R² = 0.999` 画在坐标区右下角（axes 坐标 0.97 / 0.02，右对齐、底对齐，6.5 pt 灰字）：该处位于渐近线下方、曲线终点之下，是图内唯一不会被数据或 guide 标签占用的空区 |
| 轴 | x `Generations`，刻度为五个世代值（一位小数，`2.352 → 2.4`、`12.48 → 12.5`，末尾 `.0` 去掉），6.5 pt；y `LFC (log₂)`，7 pt，刻度只取数据范围内的 2 单位网格（mtf1 为 −4/−2/0），6.5 pt |
| 比例 | y 轴数据下限**包含 A**（即使曲线在观测窗口内还没接近 A，否则渐近线会贴到轴上）；下留白 28%，上侧固定在 1（上方只需容纳切线与标签）；x 两侧各 3% |
| 字体 | 流程/公式/刻度 6.5 pt；参数名与轴标题 7 pt；全部 Arial（TrueType 嵌入） |
| 产物 | 并入 `figure2.pdf` |

数据口径：面板里**不写基因名**（这是模型定义面板，不是基因故事），示例基因 mtf1 的记录在本文档与图注；实测点保留，用来连接左侧"Time-series LFC data"这一步。`A` 是曲线的水平渐近值（负值 = 耗竭到底）、`DR` 是拐点处切线的斜率（最大耗竭速率）、`DL` 是切线与 `y=0` 的交点（延迟）。mtf1 的曲线在 12.48 代时约 −4.45，尚未到达 A = −5.51，渐近线因此画在数据末端之下。

---

### Panel B — 四个基因的示例拟合（2 × 2）

**版式**：一个 `236 × 258` pt 的容器（与 A 等宽），内部 2 列 × 2 行 mini axes，每个 `100 × 76` pt（与 A 右侧 plot 同一 footprint），下方 58 pt 是参数表带。行主序：`tna1`、`pst2` 在上排，`rpl3801`、`nrs1` 在下排。左装饰 25 pt（y 刻度 + 共享 ylabel）、列距 6 pt、行距 14 pt（给下排基因名 title 留位）、顶部 title 带 12 pt、底部 x 装饰 22 pt；网格下方 10 pt 净空 + 46 pt 表格（表头 10 + 4 行 × 9）+ 2 pt 底边。右侧留 5 pt 给最右 x 刻度标签。

| 要素 | 内容 |
|---|---|
| 输入 | 与 A 同一张 release 表，按 `Name` 取四行 |
| 基因 | `tna1`、`pst2`、`rpl3801`、`nrs1`（`PANEL_B_GENES` 的顺序就是行主序） |
| 变换 | 每个基因各自 `build_gene_fit`：解析世代串、用发布的 A/DR/DL 求 300 点曲线、`*_fitted` 五列核对（≤ 5e-3）。四行都必须存在，缺一行直接报错 |
| 轴 | **共享** x 与 y。x 用 B 自己的留白：左 9%、右 3% → −1.12…12.85（左侧多留的 0.75 代是为了让 `DL = 0` 的竖线离左轴脊足够远，三个基因的 DL 都是 0）；y 数据范围取四基因的 min（含各自 A）到 max，四个基因合并后为 −6.677…0.03，下留白 8%、上留白 12% → 约 −7.21…0.83；y 刻度 −6/−4/−2/0，2 单位网格；x 刻度为五个世代值。只有左列显示 y 刻度标签、只有底行显示 x 刻度标签；共享 `LFC (log₂)` 在网格左侧居中、共享 `Generations` 在网格底部居中 |
| 画法 | 每格画拟合曲线（槽 3 蓝灰、1.5 pt）、实测点（槽 9 灰、`s=12`、白边 0.4 pt）、灰色点线 `y=0` 基线；**每格都带 A 的三条 guide**（A 渐近线 + 右端圆点、DR 拐点切线 + 拐点圆点、DL 竖点线 + 两端圆点），但**不重复 guide 的文字标签**——标签只在 A 出现，四格靠颜色 + 下方参数表对应。B 的 guide 比 A 轻：线宽 0.8 pt、圆点 `s=8`（A 为 1 pt / `s=16`） |
| 参数表 | 网格下方一张表：行 = 四个基因（斜体黑字），列 = `Gene`、`A`、`DR`、`DL`、`R²`。表头与数值按参数配色（A 赭黄 / DR 紫 / DL 绿、R² 灰），数值右对齐（A/DR/DL 两位小数、R² 三位小数、`-0.0` 显示为 `0.00`），表头下一条 0.4 pt 灰横线；列锚点 x = 42 / 111 / 144 / 177 / 214 pt |
| 标题 | 每个 mini axes 用基因名作 title（house 8 pt，斜体加粗） |
| 产物 | 并入 `figure2.pdf` |

数据口径（四个基因的发布拟合）：`tna1` A = 0.025、DR = 0.003、DL = 0.000、R² = −0.225——这是一条退化的近平线（实测点都在 0 ± 0.05），在面板里就是"不耗竭"的例子，曲线贴着零线；`pst2` A = −2.901、DR = −0.200、DL = 0.830、R² = 0.993；`rpl3801` A = −3.963、DR = −0.454、DL = −0.000、R² = 0.979；`nrs1` A = −6.677、DR = −1.119、DL = −0.000、R² = 0.968。共享 y 轴让四者的耗竭深度可直接比较（tna1 ≈ 0 → nrs1 ≈ −6.7）。

---

### Panel C — DR 与 DL 的分布（全体基因 + viable / inviable 嵌入小图）

**版式**：一个 `265 × 100` pt 的容器，放在 A 同一行的右侧。两个 `99 × 76` pt 的 mini axes：左 DR、右 DL，间距 27 pt；左装饰 34 pt（旋转的 `Number of genes` + DR 的计数标签）；DL 的计数标签同样放在**它自己的 y 轴左侧**，占两图之间的 27 pt，右装饰 6 pt 只给最右 x 刻度 `10` 留位。两图**各自独立计数轴**（DR 峰 1,263 / DL 峰 3,113）。每个主图的空白角里嵌一组小图：两行 `20` pt 高、无刻度的 mini 直方图，上行 `viable`、下行 `inviable`，各按自身峰值缩放，并在标签里写出自己的计数上限（1,500 / 300、3,000 / 500），否则等高柱子会被读成等计数。DR 的空白角在左上（x 3 pt 起，该区域主图柱最高 15 pt），DL 的在右上（x 44 pt 起，该区域主图计数 ≤ 82）。

multipanel 会把面板字母宽度计入行宽，所以 C 定为 265 且 A 的 `margin_right` 设为 0：236（A）+ 2 × 5.8（字母）+ 265 = 512.6 ≤ 515.28；C 的 plot 是 99 pt（A 为 100），这 1 pt 就是为了让 C 留在 A 这一行。

| 要素 | 内容 |
|---|---|
| 输入 | 与 A/B 同一张 release 表，只读 `Status`、`FYPOviability`、`DR`、`DL` |
| 筛选 | `Status == "Success"`（4,521 行）画主图；按 `FYPOviability` 再取 `viable`（3,171）与 `inviable`（1,082）画嵌入小图；`condition-dependent`（159）与 `unknown`（109）不进图 |
| 分箱 | DR：`−1.5…0.3`，宽 0.1（18 箱）；范围外另有 4 个基因（均为 viable，最小 −2.091），不进柱。DL：`0…10`，宽 0.5（20 箱） |
| 主图计数轴 | 每图独立：上限 = 最大 bin × 1.08 后向上取到 `1 / 1.5 / 2 / 2.5 / 3 / 3.5 / 4 / 5 / 8` × 10^k（DR 1,500 / DL 3,500），只标 `0` 与上限两个刻度；y 刻度**不画短横线**（正数旁的短横线会被读成负号）。两图的计数标签都在各自 y 轴左侧——右图的标签放在 27 pt 的列距里，读两个直方图时视线落在同一侧 |
| 嵌入小图 | 每格两行：`viable` 在上、`inviable` 在下，各 `52 × 20` pt、`set_axis_off()`；与主图共享 x 范围，y 各自按峰值取整（viable 1,500 / 3,000，inviable 300 / 500），标签 5.5 pt 斜体写在各自小图上方并带上该上限（如 `viable (max 3,000)`），读者不必假设两组同尺度。**柱子不用参数色**，而用 Figure 1 的类别色：viable = Cell 槽 1 青 `#2f7e8f`、inviable = 槽 0 红 `#c84c3a`（`VIABILITY_COLORS`），所以小图里颜色表达的是分组，主图里颜色表达的是参数 |
| 画法 | `cns.histplot(x=values, bins=edges, color=参数色, legend=False)`；DR 用紫（槽 6）、DL 用绿（槽 4）；柱间无描边 |
| 轴 | x `Depletion rate (DR)` / `Depletion lag (DL)`（7 pt）；容器最左一条旋转 90° 的共享 `Number of genes`（7 pt） |
| 产物 | 并入 `figure2.pdf` |

数据口径：viable 的 DR 中位 −0.016、峰在 [0, 0.1)（1,191 个）；inviable 的 DR 中位 −0.915、峰在 [−1.1, −1.0)（257 个），范围 −1.344…0.061——嵌入小图里最直观的对比是 inviable 整体左移约 0.9。DL 两组都从 0 起峰（viable 2,510 / inviable 447），但 inviable 的尾部厚得多（中位 0.737 vs 0.000，75% 1.94 vs 0.006）。DL 的零膨胀是拟合下界 + L1 惩罚的结果。

---

### Panel D — 生长表型分类示意图（外部绘制）

| 要素 | 内容 |
|---|---|
| 输入 | `resources/figures/figure2d.pdf`（单页，页面框即内容框，297.72 × 113.4 pt） |
| 变换 | **等比缩放 ×0.8901**（= 265 / 297.72）：D 的预留框宽取 C 的列宽 265 pt，高按页面框长宽比得 100.94 pt；pypdf 按 `min(框宽/页宽, 框高/页高)` 缩放后居中平移到该框。原尺寸放不下——B 列（字母 + 236 pt）之后只剩约 267 pt，297.72 pt 会溢出页面右缘 |
| 画法 | multipanel 建空 axes（`set_xticks([]) + set_yticks([]) + set_axis_off()`）；`PdfWriter(clone_from=canvas)` + `merge_transformed_page(schematic, Transformation().scale(s).translate(x,y))`；坐标原点为 PDF 左下角 |
| 版式 | 与 B 同一行、紧随 B 之后（B 的 `margin_right=0`，D 的字母列即两面板间距），顶部与 B 同一条行基线（`margin_top=10` 给 C 行的行距）；D 的左右缘与 C 的容器列对齐 |
| 产物 | 并入 `figure2.pdf` |

数据口径：示意图画的是 FYPO 生长表型的原始描述串（如 `"ESSENTIAL spores at 25,32"`、`"VIABLE WT cells at 25,32"`）经 custom script 解析为 Growth categories（Spores / Germinated / Microcolonies / Small Colonies / WT-like）的流程，示例基因 prp22、rad50、mmf2、mtf1、sgt1。页面框内 artwork 实际占 287.75 × 109.25 pt（四周约 2–5 pt 留白），缩放后约 256 × 97 pt。

---

### Panel E — 生长表型的 DR 小提琴图（相邻类两两检验）

**版式**：一个 `265 × 125` pt 的容器，用 multipanel 的 `below="D"` 挂在 D 下方（同一列），与 D 相距 10 pt；D + E 的子树约 260 pt 仍在 B 行 275 pt 之内，第二行高度仍由 B 决定。容器内一个 `125 × 103` pt 的 inset axes：左侧 99 pt 给 essentiality 括号、行标签（如 `small colonies (n = 271)`）与刻度，下方 20 pt 给 x 刻度与标题，右侧 41 pt 给 p 值列。

| 要素 | 内容 |
|---|---|
| 输入 | `results/2b_verification/HD_DIT_HAP/_work/merged.parquet`（2b 的每基因中间表，只读 `Category`、`DR`；2b 只发布汇总表，没有每基因的公开产物，取法与 figure_s1 读 `_work` 相同） |
| 类顺序 | `spores → germinated → microcolonies → small colonies → WT-like`（最严重在上），`CATEGORY_ORDER` 同时是检验的相邻链 |
| 行标签 | `类别 (n = 计数)`，计数为该类在拟合成功基因中的行数：143 / 352 / 464 / 271 / 2,927 |
| 画法 | `cns.violinplot(x="dr", y="category", order=..., width=0.65, add_box=True, density_norm="width")`——seaborn 默认按面积归一，密集行（WT-like）会画得更细；按宽度归一后每行的最大体厚一致（实测均约 13.6 pt），五行可横向比较。violin 体是 collections、按 `order` 一一对应，画完后按 `CATEGORY_COLORS` 上色，嵌入的白色箱线保持原样。箱须之外的离群点经 `box_kws` 打开（cnsplots 默认关闭）：空心圆点（2 pt、0.4 pt 描边、透明度 0.25），画完后按行涂成该行的类别色；`ax.lines` 里 marker 为 `o` 的那条就是该行的 fliers，一行一条 |
| 配色 | 与 D 的分类色块同色（Cell 槽 0/5/2/1/4）：spores 红、germinated 浅红、microcolonies 赭黄、small colonies 青、WT-like 绿，五类连成从红到绿的严重度渐变 |
| 检验 | 相邻两类（spores–germinated、germinated–microcolonies、microcolonies–small colonies、small colonies–WT-like）做双侧 Mann–Whitney U，报告未校正 p——这四对是预设的相邻严重度比较，不是探索性全排列 |
| 左侧分组 | 行标签左侧一条竖线括号把五类按 essentiality 分成两组：`spores` / `germinated` / `microcolonies` 为 `Essential`，`small colonies` / `WT-like` 为 `Non-essential`。括号沿用 p 值梯的样式（竖线 + 3 pt 横齿、端点从行心内缩 2 pt），但用家具灰 `#A3A3A3`——它表示类别分组而非显著性；分组名旋转 90°、写在竖线左侧、垂直居中于各组 |
| p 值标注 | 四条相邻对的括号共用绘图区右缘外 3 pt 的同一条竖线；每对括号的上下横齿（各 3 pt）从行心向对内侧缩 2 pt，因此相邻括号在共享行处的端点上下分开 4 pt、不再重叠，悬空在行心之间。四个标签 `$p$=9.2E-6`（6 pt，p 为 mathtext 斜体、其余保持原样）全部从同一 x 起排、垂直居中在各对中点，数值列对齐。用 accent 红（槽 0）表示显著性；spores 小提琴也取同一红，所以红色在此面板兼指最严重类别与显著性 |
| 轴 | x `Depletion rate (DR)`，范围 = `DR_AXIS_LIMITS`（−1.5…0.3），0.5 单位刻度（−1.5 / −1 / −0.5 / 0）；y 无标题，类别已在行标签里 |
| 产物 | 并入 `figure2.pdf` |

数据口径：当前 release 的计数为 143 / 352 / 464 / 271 / 2,927；`small colonies` 是原始 curated `Category` 一档（含 65 个 E 与 206 个 V），不按 essentiality 拆分。左侧分组是表型类别层面的归类（`small colonies` 整档记为 Non-essential），不是逐基因的 essentiality 判定。相邻对比的 p 值：9.2e-6 / 4.1e-30 / 7.5e-46 / 5.3e-90。

---

### Panel F/G — WT2E 与 E2WT 两个不一致组的四分子示例与 donut（同一行）

| 要素 | 内容 |
|---|---|
| 输入 | `results/2b_verification/HD_DIT_HAP/critical_genes/` 下的 `critical_genes_WT2nonWT.tsv`（显示名 WT2E）、`critical_genes_E2V.tsv`（显示名 E2WT），各只读 `Verification result bucket`；示例平板图 `resources/figures/figure2WT2E.pdf` / `figure2E2WT.pdf`（每页两块平板，约 107.8 × 104 pt） |
| 口径 | 两组即 2b 的 WT2nonWT / E2V，只换显示名：WT2E = WT-like 却强烈耗竭（当前 234 个），E2WT = essential 类却不耗竭（当前 34 个） |
| 画法 | 每个面板左半：该组的四分子解剖示例——外部绘制的两平板 PDF，用与 D 相同的 `merge_transformed_page` 矢量叠加到 65 pt 高的方框里；右半：同组 60 pt donut，标题写组名，扇区外置 `数 (占比%)` 标签（按固定半径放在角平分线上、5.5 pt，占比分母是该组全部基因，含 Not verified；零计数桶不标、未做纵向避让）；两个 donut 共用后一个的图例（标题 `Verification results`） |
| 桶顺序 | `E → very small colonies → small colonies → WT → Not verified`（沿用 2b 的严重度顺序），`BUCKET_ORDER` 过滤到该组实际出现的桶（两组都是 5 个桶） |
| 配色 | `E` 玫瑰 `#b85f7a`（Cell 槽 8）、`very small colonies` 紫 `#8b6fa8`（槽 6）、`small colonies` 青（槽 1）、`WT` 绿（槽 4）、`Not verified` 家具灰（`BUCKET_COLORS`） |
| 版式 | `mp.newline()` 起最后一行，F、G 两面板在同一行依次排开、`margin_top=10`、高 65 pt；每个面板依次为平板框（按页面长宽比取宽，约 67 pt）+ 间距 40 pt（让开 donut 左侧外置标签）+ donut 60 pt + 右侧 40 pt（让开右侧标签，避免压到下一个面板），图例锚在 `x=1.55`；该行把内容画布从约 400 pt 推到 464.6 pt |
| 产物 | 并入 `figure2.pdf` |

---

### 可调旋钮（全部在 `workflow/scripts/figures/figure2.py` 顶部）

| 常量 | 当前值 | 作用 |
|---|---:|---|
| `PANEL_A_GENE` | `mtf1` | A 面板示例基因（固定） |
| `PANEL_B_GENES` | `tna1, pst2, rpl3801, nrs1` | B 面板四基因（行主序） |
| `PANEL_WIDTH_PT` / `PANEL_HEIGHT_PT` | 236 / 100 | A 面板容器尺寸 |
| `PANEL_B_WIDTH_PT` / `PANEL_B_HEIGHT_PT` | 236 / 258 | B 面板容器尺寸（含 58 pt 参数表带） |
| `FLOW_X_PT` / `FLOW_WIDTH_PT` | 2 / 78 | A 左侧流程列的位置与宽度 |
| `DATA_BOX_Y_PT` / `FORMULA_BOX_Y_PT` / `PARAMETER_BOX_Y_PT` | 80 / 40 / 14 | A 三个流程框的底边 |
| `PLOT_X_PT` / `PLOT_Y_PT` / `PLOT_WIDTH_PT` / `PLOT_HEIGHT_PT` | 126 / 22 / 100 / 76 | A 解剖图的 inset 位置与大小（B 的 mini axes 复用 100 × 76） |
| `B_LEFT_DECORATION_PT` / `B_COLUMN_GAP_PT` / `B_ROW_GAP_PT` | 25 / 6 / 14 | B 网格的左侧装饰、列距、行距 |
| `B_TOP_TITLE_BAND_PT` / `B_BOTTOM_DECORATION_PT` | 12 / 22 | B 顶部基因名带、底部 x 装饰 |
| `B_Y_PADDING_BOTTOM` / `B_Y_PADDING_TOP` | 0.08 / 0.12 | B 共享 y 轴上下留白 |
| `B_X_PADDING_LEFT` / `B_X_PADDING_RIGHT` | 0.09 / 0.03 | B 共享 x 轴左右留白（左多留是为了 DL = 0 的竖线） |
| `B_GUIDE_LINE_WIDTH_PT` / `B_GUIDE_DOT_SIZE` | 0.8 / 8 | B 每格 guide 的线宽与圆点大小（A 为 1 / 16） |
| `B_TABLE_BAND_PT` / `B_TABLE_BOTTOM_PT` | 58 / 2 | B 参数表带高、表格底边 |
| `B_TABLE_HEADER_HEIGHT_PT` / `B_TABLE_ROW_HEIGHT_PT` | 10 / 9 | 表头高、每行高 |
| `B_TABLE_GENE_X_PT` … `B_TABLE_R2_RIGHT_PT` | 42 / 111 / 144 / 177 / 214 | 表列锚点（Gene 左对齐，其余右对齐） |
| `B_TABLE_FONT_PT` / `B_TABLE_RULE_Y_PT` | 6.5 / 38 | 表字号、表头下横线高度 |
| `PANEL_C_WIDTH_PT` / `PANEL_C_HEIGHT_PT` | 265 / 100 | C 面板容器尺寸（含字母留白的行宽约束） |
| `C_PLOT_X_PT` / `C_PLOT_Y_PT` / `C_PLOT_WIDTH_PT` | 34 / 22 / 99 | C 主图的左装饰、底边、宽（高复用 A 的 `PLOT_HEIGHT_PT` 76） |
| `C_COLUMN_GAP_PT` / `C_RIGHT_DECORATION_PT` | 27 / 6 | 两图间距（放右图左侧的计数标签）、最右 x 刻度的留白 |
| `C_Y_LABEL_CENTER_X_PT` | 4 | C 共享 `Number of genes` 的 x 位置 |
| `C_Y_HEADROOM` / `C_TICK_MULTIPLIERS` | 1.08 / 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 8, 10 | 计数轴上限的向上取整规则（主图与小图共用） |
| `C_INSET_X_PT` / `C_INSET_WIDTH_PT` | (3, 44) / 52 | 嵌入小图在 DR / DL 主图中的起点 x 与宽度 |
| `C_INSET_TOP_PT` / `C_INSET_MINI_HEIGHT_PT` / `C_INSET_LABEL_BAND_PT` | 74 / 20 / 6 | 小图组顶部、每个小图高度、组名占的高度 |
| `C_INSET_LABEL_FONT_PT` | 5.5 | 小图标签（组名 + 计数上限）字号 |
| `VIABILITY_GROUPS` / `ALL_GENES` | viable, inviable / all | 小图的两行（自上而下）与主图的分组键 |
| `DR_AXIS_LIMITS` / `DR_BIN_WIDTH` | −1.5…0.3（`figure_limits.py`）/ 0.1 | DR 直方图范围（共用常量）与箱宽 |
| `DL_AXIS_LIMITS` / `DL_BIN_WIDTH` | 0…10（`figure_limits.py`）/ 0.5 | DL 直方图范围（共用常量）与箱宽 |
| `ROW_GAP_PT` | 10 | 面板行间距（A/C 行与 B、B 与 D） |
| `PANEL_D_WIDTH_PT` | 265（= `PANEL_C_WIDTH_PT`） | D 面板预留框宽；高由示意图页面长宽比推出 |
| `--schematic` | `resources/figures/figure2d.pdf` | D 面板示意图 PDF；面板框取其页面框，换图后尺寸自动跟随 |
| `--schematic-wt2e` / `--schematic-e2wt` | `.../figure2WT2E.pdf` / `.../figure2E2WT.pdf` | F/G 的四分子示例平板 PDF；框宽按页面长宽比随 65 pt 行高推出 |
| `--critical-genes` / `--critical-genes-e2v` | `.../critical_genes_WT2nonWT.tsv` / `.../critical_genes_E2V.tsv` | F、G 的临界组每基因表（bucket） |
| `PANEL_E_WIDTH_PT` / `PANEL_E_HEIGHT_PT` | 265 / 125 | E 容器尺寸（与 D 同列，`below="D"`） |
| `E_PLOT_X_PT` / `E_PLOT_Y_PT` / `E_PLOT_WIDTH_PT` | 99 / 20 / 125 | E 的 inset 绘图区（高 = 容器高 − 20 − 2）；右缘固定 224 pt，左缘比原先右移 14 pt 给左侧分组让位 |
| `E_ESSENTIALITY_SPLIT` / `E_ESSENTIALITY_LABELS` | 3 / Essential, Non-essential | 左侧分组的切分位置（`CATEGORY_ORDER` 前 3 类）与两个组名 |
| `E_GROUP_LINE_X_PT` / `E_GROUP_LABEL_X_PT` | 17 / 9 | 左侧分组竖线与旋转组名的容器 x 坐标 |
| `E_GROUP_TICK_PT` / `E_GROUP_ROW_GAP_PT` / `E_GROUP_LINE_WIDTH_PT` / `E_GROUP_FONT_PT` | 3 / 2 / 0.6 / 7 | 分组括号的横齿长度、端点从行心的内缩、线宽、组名字号（加粗） |
| `E_BRACKET_OFFSET_PT` / `E_BRACKET_ROW_GAP_PT` / `E_BRACKET_TICK_PT` | 3 / 2 / 3 | p 值竖线距绘图区右缘的距离、每对括号端点从行心的垂直内缩、横齿长度（pt） |
| `E_VIOLIN_WIDTH` / `E_ROW_PAD` / `E_TICK_STEP` | 0.65 / 0.5 / 0.5 | violin 最大体厚（行距占比，按宽度归一）、行上下留白（半行，防首末行被裁）、共享 DR 范围上的刻度间隔 |
| `E_OUTLIER_MARKER_SIZE_PT` / `E_OUTLIER_EDGE_WIDTH_PT` / `E_OUTLIER_ALPHA` | 2 / 0.4 / 0.25 | 离群点空心圆的直径、描边宽度与透明度 |
| `CATEGORY_ORDER` / `CATEGORY_COLORS` | 见上文 | E 的行顺序 / 与 D 分类色块一致的严重度渐变（同时决定检验的相邻链） |
| `WEDGE_LABEL_RADIUS` / `WEDGE_LABEL_FONT_PT` | 1.08 / 5.5 | F/G donut 扇区外侧标签的半径（axes units）与字号 |
| `BUCKET_ORDER` / `BUCKET_COLORS` | 见上文 | F/G 的验证桶顺序与颜色（`E` 玫瑰、very small colonies 紫、small colonies 青、WT 绿、Not verified 灰） |
| `CRITICAL_PANEL_GROUPS` / `CRITICAL_PANEL_LETTERS` | `WT2E, E2WT` / `F, G` | F/G 的组顺序与显示名（数据表仍用 2b 的 WT2nonWT/E2V） |
| `CRITICAL_ROW_HEIGHT_PT` / `CRITICAL_PLATE_GAP_PT` | 65 / 40 | F/G 的行高、示例平板框与 donut 的间距（让开左侧外置标签） |
| `CRITICAL_DONUT_SIZE_PT` / `CRITICAL_LEGEND_ANCHOR_X` | 60 / 1.55 | F/G 的 donut 边长与图例锚点 |
| `CRITICAL_RIGHT_PAD_PT` | 40 | F/G 每个面板右缘余量（让开右侧标签，同时间隔下一个面板） |
| `CHIP_ALPHA` | 0.25 | 公式参数底色透明度 |
| `Y_PADDING_BOTTOM` / `ANATOMY_Y_TOP` | 0.28 / 1.0 | A 面板 y 轴下留白占数据跨度的比例（下限包含 A）/ 固定的 y 轴上限 |
| `ASYMPTOTE_LABEL_X` | 6.0 | `A (asymptote)` 标签所在的世代坐标 |
| `Y_TICK_STEP` | 2 | y 刻度间隔（只在数据范围内取刻度） |
| `X_PADDING` | 0.03 | x 两侧留白占跨度比例 |
| `FLOW_TEXT_FONT_PT` / `EQUATION_FONT_PT` | 6.5 | 流程文字与公式字号 |
| `PLOT_TICK_FONT_PT` / `PLOT_LABEL_FONT_PT` | 6.5 / 7 | 解剖图刻度与轴标题字号 |
| `EQUATION_LINE_GAP_PT` / `CHIP_PAD_PT` | 0.7 / 0.8 | 公式分段的水平间距、圆角底外扩 |
| `FRACTION_BLOCK_GAP_PT` / `FRACTION_ROW_SPACING_PT` / `FRACTION_BAR_PAD_PT` / `FRACTION_BAR_WIDTH_PT` | 1.0 / 7.5 / 1.0 / 0.4 | 第一行与分式块间隙、分子分母行心距、分数线两端外延与线宽 |
| `OBSERVED_MARKER_SIZE` / `GUIDE_DOT_SIZE` | 12 / 16 | 实测点与 guide 圆点大小 |

颜色、基因、公式分段与三条 guide 的标签都在同一批常量里；A 换基因只改 `PANEL_A_GENE`，轴范围与曲线跟着该行重算（但 guide 标签的绝对位置是按 mtf1 调的，换基因需复查）。B 换基因改 `PANEL_B_GENES`，共享 y 范围与网格跟着四行重算。

---

## Figure 3 — 基因组的连贯性：z-score、显著性、以及 term 在 DR-DL 空间的位置

**画布**：A4 整页 595.28 × 841.89 pt（210 × 297 mm）。内容画布宽 515.28 pt（= 595.28 − 2 × 40 pt 页边距）、高为 426.6 pt（= 第 1 行 142.2 + 下方两行块 284.4，每行 = 7.2 字母带 + 135 面板）。组装时 pypdf 把内容页贴到 A4 页 (40, 40) pt 处，页面其余部分留白。

**当前是 A–G 七个面板**：第 1 行是 A、B、C（C 在 B 右侧）；第 2 行起是 D，横跨 A+B 的列宽，右侧是纵向跨第 2–3 行的 G；D 下方的一行拆成 E（135 pt，A 的列内）与 F（166 pt，E 的右侧）。A 为 `135 × 135` pt 方形，B 为 `150 × 135` pt，C 为 `190 × 135` pt；D 为 `301 × 135` pt（= A+B 两列 317 pt 减去字母列与右边距）；E 为 `135 × 135` pt；F 为 `166 × 130` pt（在 135 pt 行内与 E 顶对齐）；G 为 `190 × 277.2` pt（与 C 共用 190 pt 右列）。A 是连贯性方法示意图：观测的 median pairwise distance、置换零分布、以及 z-score 公式；B 把每个去冗余代表 term 放进 coherence z 与 FDR（BH-adjusted p）的平面，并在上方、右方各挂一条同轴直方图；C 在 Panel B 的 143 个 coherent L1 代表之上再施加与 Panel G 完全一致的 Layer 2 有向包含去冗余（`overlap/min ≥ 1.0`、`size_ratio ≥ 0.2`、`balanced` 选代表），将 86 个 L2 coherent 代表放回 Mean DR / Mean DL 空间，点面积按 log10 编码成员数，采用数据自适应坐标范围并叠加 Panel E 的四条 grid9 切线（DR −0.8 / −0.4，DL 0.5 / 3.0）及 `A1…C3` 格标，右侧分带用无交叉引线尽量逐点标出原始 term 名；D 用 2 × 4 个小图给出 4 个 coherent 与 4 个 incoherent 示例（每图 = 全基因灰云 + 该 term 的成员基因，共用图版级 DR/DL 范围）；E 改用 grid9 变体：把每个拟合基因放回原始 DR-DL 平面并画出 9 格网格，每格按空间方位命名（字母 = DL 行，A 底、C 顶；数字 = DR 列，1 左、3 右；左下角 A1）并标注基因数；F 把同样的 9 个格子变成 3 × 3 张 depletion curve 小图（与 E 同方位，每图 = 该格子全部基因的灰色拟合曲线 + 红色均值）；G 改用全部 source 合并后 L2 去冗余富集（GO BP/CC + KEGG pathway/BRITE），按 A1…C3 顺序精选 34 个代表性 L2 term 排成 term × cluster 点阵（颜色 = −log10 FDR，面积 = query fraction；增大散点面积、压缩色条高度），辅以极浅行引导线与 A/B/C 分组虚线，右侧是紧凑的 query-fraction 尺寸图例与短色条。

**产物**：

| 文件 | 说明 |
|---|---|
| `results/7a_figures/figure3.pdf` | 最终矢量图：单页 A4，内容距左、上、右各 40 pt |
| `results/7a_figures/figure3.review.png` | 360 dpi 评审位图，由最终 PDF 栅格化 |
| `results/7a_figures/_work/figure3_canvas.pdf` | 叠加示意图前、贴 A4 前的内容画布（515.28 × 426.6 pt，A 区空白）；排查版式时看这个 |

**为什么面板 A 用 pypdf 叠加**：与 Figure 1 的 A 面板同一机制——matplotlib 不能把 PDF 当矢量嵌入，`imshow` 一定栅格化。A 的预留框是 135 × 135 pt；示意图页面框 184.56 × 184.56 pt，`pypdf` 以 scale 0.7315 等比缩放并居中，文字仍是矢量。评审 PNG 从合成后的 PDF 栅格化，而不是从画布。

**行宽与行高**：第 1 行三列：A 列 6 + 135 + 10 = 151 pt，B 列 6 + 150 + 10 = 166 pt，C 列 6 + 190 + 0 = 196 pt（`margin_right=0`，与 G 的右缘对齐），总宽 513 pt（贴合 515.28 pt 内容画布）。第 2 行：D 列 6 + 301 + 10 = 317 pt（正好等于 A+B 两列），G 列 6 + 190 + 0 = 196 pt，总宽同样是 513 pt。行高：第 1 行 7.2 + 135 = 142.2 pt；下方块由 D 的 142.2 + E/F 的 142.2 = 284.4 pt 组成，G 的 7.2 + 277.2 = 284.4 pt 与之等高，所以 G 的顶边与 D 对齐、底边与 E/F 对齐（画布高 426.6 pt）。D 是第 2 行的 root panel；E/F 那一行是一个 301 pt 宽的容器，用 `below="D"` 挂在 D 下面，容器内部再用两个 inset 分成 E（左 135 pt，占满 135 pt 高）与 F（右 166 × 130 pt，与 E 顶对齐、底部留 5 pt），F 的字母由 F inset 按 multipanel 的同一字号/对齐手绘（画在容器 axes 上会被 multipanel 计入顶部装饰、把整行撑高 7.2 pt）。G 是同一行的第二个 root panel。`mp.newline()` 把第 1 行与下方块分开。

---

### Panel A — 连贯性方法示意图（外部绘制）

| 要素 | 内容 |
|---|---|
| 输入 | `resources/figures/figure3a.pdf`（单页，页面框即内容框，184.56 × 184.56 pt） |
| 变换 | 等比缩放 ×0.7315（= 135 / 184.56）：示意图页面框比面板框大，pypdf 按 `min(框宽/页宽, 框高/页高)` 缩放后居中平移 |
| 画法 | multipanel 建空 axes（`set_xticks([]) + set_axis_off()`）；`PdfWriter(clone_from=canvas)` + `merge_transformed_page(schematic, Transformation().scale(s).translate(x,y))`；坐标原点为 PDF 左下角 |
| 版式 | A 的 axes 为 135 × 135 pt，由 multipanel 放在行首；字母 A 在列外框左缘 |
| 产物 | 并入 `figure3.pdf` |

可编辑母版是 `resources/figures/figure3a.svg`（若存在）；**管线只读 PDF**。

---

### Panel B — coherence z 与 BH-adjusted p 的联合分布（上方 + 右方边缘直方图）

**版式**：一个 `150 × 135` pt 的容器，内部三块：主散点 `102 × 98` pt；上方直方图 `102 × 15` pt；右方直方图 `16 × 98` pt。左装饰 28 pt（y 刻度 + 旋转 ylabel）、下装饰 22 pt（x 刻度 + xlabel）、上/右直方图紧贴主图的 spine（无间距）、右侧留 4 pt。

| 要素 | 内容 |
|---|---|
| 输入 | `results/3a_coherence/HD_DIT_HAP/dedup/coherence_terms_representatives.tsv` |
| 必需列 | `source`、`group_id`、`group_name`、`n_scored_members`、`scored_member_names`、`median_pairwise_distance_z`、`q_value_coherent`（缺列在 I/O 边界直接报错） |
| 筛选 | 全部 1,183 个去冗余代表 term；其中 coherent = `q_value_coherent <= 0.05` 且 `median_pairwise_distance_z < −2`，共 143 个（go_bp 49 / go_cc 38 / kegg_brite 30 / go_macrocomplex 14 / kegg_pathway 12） |
| 坐标 | x = `median_pairwise_distance_z`（−7.54…5.71，两侧各 3% 留白）；y = `q_value_coherent`（FDR，0…0.99999，上限 ×1.03 留白） |
| 画法 | 先画非 coherent（house 灰 `#A3A3A3`、`s=10`、alpha 0.50），再画 coherent（Cell 槽 3 蓝灰 `#4e5a8a`、`s=10`、alpha 0.80），两点列都不描边；y 轴 `FDR = 0.05` 与 x 轴 `z = −2` 画灰色虚线；两个 4.5 pt 灰字标注都用点的偏移量摆放：`FDR = 0.05` 右缘对齐右 spine 内侧 1.5 pt、底边在水平虚线上方 1.5 pt，`z = −2` 右缘对齐竖线左侧 1.5 pt、顶边在 top spine 下方 1.5 pt；上、右 spine 与左、下一样显示 |
| 边缘直方图 | 与主图共享 x（上）/ y（右），40 个等宽 bin；每个 bin 从基线起先画 coherent 的蓝灰柱、再在其上叠非 coherent 的灰色柱（堆叠）；计数轴各自独立、不显示刻度与框线；空 bin 跳过（零高柱会留下基线假线）；两条直方图也分别画出 `z = −2` / `FDR = 0.05` 的虚线延长；基线紧贴主图的上/右 spine |
| 图例 | 主图上方、上直方图顶上方的角部：图例块顶缘对齐上直方图顶边（= 容器顶边）、左缘对齐 `z = 1`（该处起柱高都在图例两行文字下方）；灰点 `All terms (n = 1,183)`、蓝点 `Coherent (n = 143)` 各占一行；无边框、无内边距、5 pt |
| 轴 | x `Coherence z-score`（6.5 pt），刻度间隔 2（−8…6）；y `FDR (BH-adjusted p)`（6.5 pt），刻度间隔 0.2（0…1） |
| 产物 | 并入 `figure3.pdf` |

数据口径：`q_value_coherent` 是 combined 表上对所有 term 做 BH 的 pooled q；代表集只改变展示行、不重算 q。y 轴按需求用线性 FDR：q 在代表集里近似均匀（中位 ~0.38），线性轴可读；代价是 0.05 阈值只占轴高 5%，143 个 coherent 点在底边压成一条窄带。

---

### Panel C — coherent L2 代表 term 的平均 DR / DL（数据自适应范围 + 360° 均匀标注）

**版式**：一个 `190 × 135` pt 的容器，在第 1 行、B 的右侧（与 G 共用 190 pt 右列）。内部一个 `166 × 109` pt 的 inset axes（左装饰 22 pt、下装饰 22 pt、上留 4 pt、右留 2 pt）；先将 Panel B 的 143 个 coherent L1 代表按与 Panel G 完全一致的 Layer 2 规则折叠为 **86 个 L2 代表**，再按数据本身自适应设置 `xlim` / `ylim`（不叠 grid9 切线，当前 `DR −1.24…−0.34`、`DL −0.36…4.35`）；紧凑尺寸图例置于右上空白角，与左下主点云对角平衡。

| 要素 | 内容 |
|---|---|
| 输入 | 同 B 的代表集 + `<HD_DIT_HAP release>/gene_level/fitting_results.tsv`（只读 `Name`、`DR`、`DL`） |
| 必需列 | 代表集另读 `n_annotated_members`、`dag_depth`、`redundancy_cluster`；fit 表 `Name`、`DR`、`DL`（缺列在 I/O 边界直接报错） |
| Layer 2 去冗余 | 在上游 Layer 1（`Jaccard ≥ 0.65`、`complete linkage`、`pooled`）的 143 个 coherent 代表上，施加与 Panel G 完全相同的 Layer 2 有向包含树（`overlap/min ≥ 1.0` 严格子集 + `size_ratio ≥ 0.2`，同时约束 `scored_member_names` 与 `n_annotated_members`），并用 `balanced` 综合评分（显著性 0.50、适中规模 ~70 基因 0.15、效应量 `|z|` 0.20、名称简洁度 0.15）选代表，143 项折叠为 **86 个 L2 代表**（如 6 项线粒体核糖体/翻译→`mitochondrial ribosome`、7 项蛋白酶体→`endopeptidase complex`、6 项剪接体→`post-mRNA release spliceosomal complex`、4 项高尔基运输→`Golgi vesicle transport`、2 项 V-ATPase→`vacuolar proton-transporting V-type ATPase complex`） |
| 成员集合 | **只用该 L2 代表 term 参与 coherence 的成员**：`scored_member_names` 展开后与 fit 表按 `Name` join；解析出的成员数必须等于 `n_scored_members`，缺失直接报错 |
| 变换 | 每个 L2 代表对成员求 `mean(DR)` 与 `mean(DL)`（算术平均，而非几何中位数） |
| 画法 | `ax.scatter(s = 22 × log10(n_scored_members), color=蓝灰, alpha=0.78, edgecolor=white, linewidth=0.35)`；所有 86 个 L2 点均绘制（引线置于 `zorder=1.5` 气泡白边之后，不压点心） |
| 标注策略 | 剔除非酵母 KEGG 伪信号、减数分裂误标、跨源重名与超长冗余描述后，按空间极值（高 DL / 高 DR）+ 高显著性地标（`z ≤ −4.7`，完整覆盖 Panel D 四个 coherent 示例）+ `|z|`/`log10(n)`/孤立度排序并抽稀，采用 360° 径向无碰撞排布算法（`_best_callout_placement`，36 方向 × 多半径 + 自动双行折行 + 标签间排斥均匀项），在零文字重叠、零盖点、零引线交叉、零穿字约束下于点云四周均匀标出 21 个代表性 L2 term |
| 尺寸图例 | 右上空白角（`loc="upper right", bbox_to_anchor=(0.99, 0.99)`）：5 / 20 / 50 / 200 四个圆 + 数字，标题 `Genes (n)`，无边框、4.0 pt |
| 轴 | 纯数据自适应范围（`panel_c_adaptive_limits`，当前 x `Mean DR` `−1.24…−0.34`，0.2 单位刻度；y `Mean DL` `−0.36…4.35`，1.0 单位刻度）；隐藏上、右 spine |
| 产物 | 并入 `figure3.pdf` |

数据口径：经与 Panel G 对齐的 Layer 2 去冗余后，86 个 coherent L2 代表的 `mean DR` 范围 −1.068…−0.488（中位 −0.919），`mean DL` 范围 0…3.993（中位 0.830）；成员数范围 4…209（中位 20）。全部 86 点均为 Panel B 的 143 个 L1 coherent 代表的严格子集，每个点的成员集合严格等于其 coherence 打分集合。

---

### Panel D — coherent / incoherent 示例（2 × 4 个成员基因小图）

**版式**：一个 `301 × 135` pt 的容器，横跨 A+B 两列（第 2 行）。内部 2 行 × 4 列小图（上排 coherent、下排 incoherent），每个小图 `61 × 45` pt；左侧 9 pt 旋转 `DL`、30 pt 两行彩色行标签（`Coherent` / `Incoherent`）、9 pt 给第一列的 y 刻度；下方 16 pt 放 x 刻度与 `DR`；小图上方 11 pt 放 term 名；两行间距 3 pt，上留白 4 pt。

| 要素 | 内容 |
|---|---|
| 输入 | 同 B 的代表集 + `<HD_DIT_HAP release>/gene_level/fitting_results.tsv`（只读 `Name`、`DR`、`DL`）；灰云的 DR/DL 取自 `results/3b_clustering/HD_DIT_HAP/grid9/final_clusters.tsv`（与 E 同一份基因表） |
| 必需列 | 代表集同上；fit 表 `Name`、`DR`、`DL` |
| 选例（coherent） | 在 `n_scored_members >= 20` 的 coherent GO term（`source` 以 `go_` 开头）中按 z 升序贪心选取；若某 term 的成员集与已选例子的重叠系数（交集 / 较小集合）≥ 0.5 就跳过，避免 4 个例子都是核糖体生成变体。当前选中：ribosome biogenesis（z=−7.54, n=209）、endopeptidase complex（−5.26, 37）、mitochondrial ribosome（−5.00, 50）、Golgi vesicle transport（−4.85, 67） |
| 选例（incoherent） | 非 cohort（q > 0.05 或 z ≥ −2）且 `n_scored_members >= 20` 的 term 按 z 降序取前 4 个：transmembrane transport（+2.84, 47）、organelle inner membrane（+2.76, 35）、Transfer RNA biogenesis（+2.27, 79）、regulation of reproductive process（+2.16, 25） |
| 成员集合 | 每个例子的 `scored_member_names` 展开后与 fit 表按 `Name` join；解析出的成员数必须等于 `n_scored_members`，缺失直接报错 |
| 画法 | 每个小图先画全部 4,521 个拟合基因（house 灰 `#A3A3A3`、`s=0.8`、alpha 0.14；`rasterized=True`，避免 8 × 4,521 条装饰性矢量路径把 PDF 撑大），再画该 term 的成员（coherent 蓝灰 `#4e5a8a`、incoherent Cell 槽 1 青 `#2f7e8f`、`s=4`、alpha 0.90、无描边） |
| 轴 | 所有小图共用与 C、E 相同的图版级范围（`DR_AXIS_LIMITS` −1.5…0.3 / `DL_AXIS_LIMITS` 0…10）；x 刻度只标在下排（间隔 1），y 刻度只标在第一列（间隔 5）；隐藏上、右 spine |
| 标注 | 小图上方是 term 名（4.6 pt，按 61 pt 行宽贪心折行）；右上角 `z=...`（3.6 pt 灰字 + 白描边）；两行左侧分别是 `Coherent` / `Incoherent`（5.5 pt，行色） |
| 产物 | 并入 `figure3.pdf` |

数据口径：coherent 的 z 越负越紧；incoherent 的 z 为正表示比随机置换更散。示例只用于说明两种极端，不参与任何统计检验。

---

### Panel E — 全部基因的 DR-DL 散点 + grid9 九宫格

**版式**：E 是 D 下方那一行容器（`301 × 135` pt）的左 135 pt，落在 A 的列内（左对齐）。内部一个 `107 × 105` pt 的 inset axes：左装饰 28 pt（y 刻度 + 旋转 `DL`）、下装饰 22 pt（x 刻度 + `DR`）、上留 8 pt（给两条 DR 切线的数值标注）。

| 要素 | 内容 |
|---|---|
| 输入 | `results/3b_clustering/HD_DIT_HAP/grid9/final_clusters.tsv` |
| 必需列 | `A`、`DR`、`DL`、`cluster`（缺列在 I/O 边界直接报错）；4,521 个拟合基因 |
| 切分口径 | `config/analysis.yaml` 的 grid9 切点在**缩放空间**：DR 只在下侧 clamp 到 −1.3（不会跨过任何切线），DL 先除以 10。因此图上的原始坐标切线是 DR `−0.8 / −0.4`、DL `0.5 / 3.0`（= 缩放空间 0.05 / 0.3 × 10） |
| 一致性校验 | 每个 cluster 的全部基因必须落在同一个格子；跨格直接报错（防止拿错 variant 的表却画出"看似合理"的网格） |
| 画法 | 全部基因散点：house 灰 `#A3A3A3`、`s=2`、alpha 0.45、无描边；两条 DR 竖线 + 两条 DL 横线（house 灰、0.6 pt、zorder 在点之上）；每条切线旁 4 pt 灰色数字（DR 标在顶边、DL 标在右边） |
| 格内标注 | 每格在左缘写 `<name>: <n>`（4.2 pt、`#4D4D4D`、白色 1.2 pt 描边光晕以免被点云淹没）。命名按 panel E 的空间方位：字母 = DL 行（A 底、B 中、C 顶），数字 = DR 列（1 左、2 中、3 右），左下角是 `A1`。135 pt 宽下中带只有 18.9 pt，只留 `A2: 110` 这类紧凑形式。DL < 0.5 的三格因只有 6 pt 高、且 DL = 0 处有 2,600+ 个点堆成一条线，标签改锚在格子上缘（`va="top"`）；其余格子取垂直中线 |
| 计数 | A1: 437、A2: 110、A3: 2,559、B1: 337、B2: 266、B3: 293、C1: 74、C2: 215、C3: 230（A 行 = DL=0 的 WT 带，A3 是 WT 格） |
| 轴 | x `DR`（`DR_AXIS_LIMITS` −1.5…0.3，0.5 单位刻度）；y `DL`（`DL_AXIS_LIMITS` 0…10，2 单位刻度）；隐藏上、右 spine |
| 产物 | 并入 `figure3.pdf` |

数据口径：`final_clusters.tsv` 的 `DR/DL` 是 release 的原始值（未 clamp、未缩放），`cluster` 是 `renumber_by_dr()` 之后的 1…9；图上不再用这套 id，格名由每格的 DR/DL bin 直接推出（`grid_cell_name`），所以名称与空间方位一一对应。

---

### Panel F — 每个 grid 格子的 depletion curves（3 × 3 小图）

**版式**：E/F 那一行容器的右 166 pt、高 130 pt（与 E 顶对齐，底部留 5 pt）。内部 3 列 × 3 行小图，每个小图 `48.67 × 32.33` pt；左侧 14 pt 放 `LFC` 与第一列 y 刻度；下方 11 pt 放最底行的 x 刻度与 `Generations`；每个小图上方 6 pt 标题带、行间 2 pt 间距、列间 3 pt 间距。9 张图共用同一 x 范围（0…12.48 generations）与同一 y 范围（全部曲线的最小/最大值上下各 3% 留白）。

| 要素 | 内容 |
|---|---|
| 输入 | `results/3b_clustering/HD_DIT_HAP/grid9/final_clusters.tsv` |
| 必需列 | `A`、`DR`、`DL`、`cluster`（缺列在 I/O 边界直接报错） |
| 数据口径 | 每个基因的曲线 = release 的 Gompertz 模型 `A·exp(−exp((DR·e/A)·(DL − t) + 1))`，用该行自己的 A/DR/DL 在 120 个等距 generation 上求值；`A == 0` 的 13 个基因曲线取 0。用 A/DR/DL 重算的曲线与该表 `YES*_fitted` 列的最大偏差 < 0.005 LFC |
| 采样点 | `GENERATIONS = (0, 2.352, 5.588, 9.104, 12.48)`（上游 config 的 time_points，与 Figure 1 E 面板同一组；只用于 x 轴范围与竖直虚线） |
| 画法 | 每张小图先画该 cluster 全部基因的曲线（house 灰、0.3 pt、alpha 0.10、`rasterized=True`，4,521 条线不进入矢量流），再画 cluster 均值（house 红 `#c84c3a`、0.9 pt）；水平虚线 `LFC = 0`，竖直虚线在第一个非零采样点（2.352 generations）；上、右 spine 隐藏 |
| 轴 | x 刻度 0 / 5 / 10（只在最底行标数字），y 刻度 0 / −2.5 / −5 / −7.5（只在第一列标数字）；刻度字 3.4 pt，共享轴标题 `LFC` / `Generations`（4.5 pt） |
| 标题 | 每张小图上方 `<name> (n=<基因数>)`（4.2 pt、粗体、居中）；小图按 panel E 的方位摆放（A 行在底、C 行在顶），名字即 `A1`…`C3` |
| 产物 | 并入 `figure3.pdf` |

数据口径：格名与计数来自 `build_grid_cells` 的格子（A1: 437、A2: 110、A3: 2,559、B1: 337、B2: 266、B3: 293、C1: 74、C2: 215、C3: 230），每格画该 cluster 的全部基因；格子数必须正好 9 个（grid9），否则直接报错。

---

### Panel G — 合并全源 L2 去冗余富集的 term × cluster 点阵

**版式**：一个 `190 × 277.2` pt 的容器，在 D 右侧，纵向跨第 2–3 行（顶边与 D 对齐、底边与 E/F 对齐，左右缘与 C 对齐）。内部：左侧 96 pt term 标签列（全部 34 个 term 单行展示、无需折行）；`73 × 246.2` pt 的矩阵（9 个 cluster 列 × 34 个 term 行）；右侧 3 pt 间距 + 18 pt 图例带。顶部 9 pt 给面板标题，底部 22 pt 给 cluster 刻度与 xlabel。图例带上方是 44 pt 高的 dot-size legend，下方是 **42 pt** 高的紧凑短色条（方头 `extend="neither"`）。

| 要素 | 内容 |
|---|---|
| 输入 | `results/3c_enrichment/HD_DIT_HAP/grid9/{pombase_version}/merged_enrichment_deduplicated.tsv` |
| 必需列 | `Cluster`、`source`、`term_id`、`term`、`p_fdr`、`query_fraction`、`is_representative`（缺列在 I/O 边界直接报错） |
| 选词与校验 | 从合并全源（GO BP/CC + KEGG pathway/BRITE）L2 去冗余代表集（`is_representative == True`）精选 34 个兼顾完整度与叙事主线的代表 term（`CURATED_L2_TERMS`）：A1（7）、A2（2）、A3（3）、B1（5）、B2（4）、B3（3）、C1（3）、C2（4）、C3（3）。脚本在构建时 fail-fast 校验每个 `(source, term_id)` 均为 L2 代表，再从同一张表取出该 `(source, term_id)` 在全部 9 个格子里的所有显著行（当前共 47 个点），完整保留跨格共富集（如核糖体生成 A1+A2、剪接体 A1+B1+B2、线粒体翻译/核糖体 C1+C2、Mis6-Sim4 C1+C2、氨酰-tRNA A1+C2） |
| 叙事主线 | 沿 DL 轴（A → B → C）展现细胞内缓冲延迟递增（即时核心合成 → 1–2 代有丝分裂/糖基化/修复 → 4–5 代线粒体池与动粒/染色质稀释）；沿 DR 轴（1 → 2 → 3）展现必需性与代谢语境分层（如 A1 单拷贝 RiBi vs A2 旁系缓冲胞质核糖体、C1/C2 致死线粒体翻译 vs B3 可活氧化磷酸化、C1/C2 内动粒 Mis6-Sim4 vs C3 外动粒 DASH），并以 A3 经典可替代通路作 WT 锚点 |
| 行序与列序 | 列按 Panel E 的空间顺序（A1…C3），在 A3\|B1 与 B3\|C1 间画浅灰虚线分隔三个 DL 延迟带；行按 `CURATED_L2_TERMS` 的 A1…C3 顺序排布，每行附极浅水平引导线（`#F0F0F0`） |
| 画法 | 每个显著 `(source, term_id, cluster)` 一个圆点：增大散点面积至 `s = 6 + query_fraction × 120`（pt²，约 7…38 pt²）、颜色 = `−log10(p_fdr)`（viridis，vmin 0、vmax = ceil(最大值)）、白色 0.35 pt 描边 |
| 轴与刻度 | 保留左、下 spine（0.5 pt）和刻度线：x 刻度在 9 个格子列上（A1…C3，5 pt），y 刻度在 34 个 term 行上（4.5 pt）；隐藏上、右 spine |
| dot-size legend | 图例带顶部：`Query\nfraction`（3.8 pt）+ 0.02 / 0.1 / 0.2 / 0.3 四个灰点（3.6 pt 数字，行距 9 pt），点面积与矩阵同一公式 |
| 色标 | 图例带下方：紧凑 42 × 4.5 pt 竖直 viridis 色条（`extend="neither"`）；刻度间隔 10（最大值 < 20 时改 5、< 5 时改 1）；标签 `−log10(FDR)`（旋转 270°、3.8 pt） |
| 轴标题 / 标题 | xlabel `Cluster  (dot size = query fraction)`（5.5 pt）；容器左上 `Merged L2 enrichment`（5.5 pt） |
| 产物 | 并入 `figure3.pdf` |

数据口径：`merged_enrichment_deduplicated.tsv` 是 `3c_enrichment.smk` 的 `deduplicate_merged_enrichment` 产物（其中 `is_representative == True` 的 319 行与 `merged_enrichment_representatives.tsv` 完全一致），与 Panel E 同属 `grid9` 变体。

---

### 可调旋钮（全部在 `workflow/scripts/figures/figure3.py` 顶部）

| 常量 | 当前值 | 作用 |
|---|---:|---|
| `A4_WIDTH_PT` / `A4_HEIGHT_PT` | 595.28 / 841.89 | 最终页面尺寸（210 × 297 mm） |
| `PAGE_MARGIN_PT` | 40 | 内容页距 A4 页左、上、右的留白 |
| `CANVAS_WIDTH_PT` | 515.28 | 内容画布宽（= A4 宽 − 2 × 页边距），即 `multipanel(max_width=...)` |
| `PANEL_A_SIZE_PT` | 135 | A 的方形面板边长（示意图按比例缩进这个框） |
| `PANEL_B_WIDTH_PT` / `PANEL_B_HEIGHT_PT` | 150 / 135 | B 容器宽、高（宽 = 左装饰 28 + 绘图 102 + 右直方图 16 + 右侧留白 4） |
| `PANEL_B_LEFT_DECORATION_PT` / `PANEL_B_BOTTOM_DECORATION_PT` | 28 / 22 | B 主图左、下装饰 |
| `PANEL_B_TOP_HISTOGRAM_HEIGHT_PT` / `PANEL_B_RIGHT_HISTOGRAM_WIDTH_PT` | 15 / 16 | 上、右边缘直方图的厚度（紧贴主图 spine，无间距） |
| `PANEL_B_RIGHT_MARGIN_PT` | 4 | 右侧留白 |
| `PANEL_B_LEGEND_Z` | 1 | 图例块左缘对齐的 z 值（图例顶缘始终对齐上直方图顶边） |
| `PANEL_B_BINS` | 40 | 两条边缘直方图的 bin 数（与主图同域） |
| `PANEL_C_WIDTH_PT` / `PANEL_C_HEIGHT_PT` | 190 / 135 | C 容器宽、高（与 G 共用 190 pt 右列） |
| `PANEL_C_PLOT_WIDTH_PT` / `PANEL_C_LEFT_DECORATION_PT` / `PANEL_C_BOTTOM_DECORATION_PT` / `PANEL_C_TOP_MARGIN_PT` / `PANEL_C_RIGHT_MARGIN_PT` | 166 / 22 / 22 / 4 / 2 | C 绘图区 inset 几何 |
| `PANEL_C_DR_LEFT_PAD` / `PANEL_C_DR_RIGHT_PAD` / `PANEL_C_DL_BOTTOM_PAD` / `PANEL_C_DL_TOP_PAD` | 0.16 / 0.14 / 0.36 / 0.35 | C 数据自适应坐标边界留白（为四周 360° 标注留出均匀空间） |
| `PANEL_C_DR_TICK_STEP` / `PANEL_C_DL_TICK_STEP` | 0.2 / 1.0 | C 的 x/y 刻度间隔 |
| `PANEL_C_MAX_LABELS` / `PANEL_C_MIN_POINT_SEP_PT` / `PANEL_C_LABEL_PAD_X_PT` / `PANEL_C_LABEL_PAD_Y_PT` | 24 / 2.8 / 2.5 / 2.1 | C 360° 径向标注上限、最小点距与标签间最小留白（pt） |
| `PANEL_C_L2_OVERLAP_MIN` / `PANEL_C_L2_RATIO_MIN` | 1.0 / 0.2 | C 的 Layer 2 有向包含去冗余阈值（与 Panel G 完全一致） |
| `PANEL_C_LABEL_FONT_PT` / `PANEL_C_LEADER_WIDTH_PT` | 3.15 / 0.35 | C 的 term 标注字号与引线宽（引线置于 `zorder=1.5` 气泡之后） |
| `PANEL_D_WIDTH_PT` / `PANEL_D_HEIGHT_PT` | 301 / 135 | D 容器宽、高（横跨 A+B 两列，第 2 行） |
| `PANEL_D_Y_LABEL_PT` / `PANEL_D_ROW_LABEL_PT` / `PANEL_D_Y_TICK_PT` | 9 / 30 / 9 | D 左侧 DL 标签、两行行标签、第一列 y 刻度的宽度 |
| `PANEL_D_BOTTOM_DECORATION_PT` / `PANEL_D_TOP_MARGIN_PT` / `PANEL_D_GAP_PT` / `PANEL_D_TITLE_PT` | 16 / 4 / 3 / 11 | D 的下装饰、上留白、两行小图间距、小图标题带高 |
| `PANEL_D_PLOT_WIDTH_PT` / `PANEL_D_PLOT_HEIGHT_PT` / `PANEL_D_PLOT_LEFT_PT` | 61 / 45 / 48 | D 每个小图的绘图区宽、高与首列左缘 |
| `EXAMPLE_GROUPS_PER_ROW` / `EXAMPLE_MIN_MEMBERS` / `EXAMPLE_OVERLAP_MAX` / `EXAMPLE_SOURCE_PREFIX` | 4 / 20 / 0.5 / `go_` | D 每行示例数、最小成员数、去重重叠阈值、coherent 候选来源前缀 |
| `EXAMPLE_CLOUD_SIZE` / `EXAMPLE_CLOUD_ALPHA` / `EXAMPLE_MEMBER_SIZE` / `EXAMPLE_MEMBER_ALPHA` | 0.8 / 0.14 / 4 / 0.90 | D 灰云与成员点的面积、透明度 |
| `EXAMPLE_TITLE_FONT_PT` / `EXAMPLE_Z_FONT_PT` / `EXAMPLE_ROW_LABEL_FONT_PT` | 4.6 / 3.6 / 5.5 | D 的 term 名、z 标注、行标签字号 |
| `EXAMPLE_DR_TICK_STEP` / `EXAMPLE_DL_TICK_STEP` | 1 / 5 | D 小图的 x/y 刻度间隔 |
| `PANEL_D_X_LABEL` / `PANEL_D_Y_LABEL` | `DR` / `DL` | D 轴标题 |
| `PANEL_E_WIDTH_PT` / `PANEL_E_HEIGHT_PT` | 135 / 135 | E 容器宽、高（挂在 D 下方，A 的列内） |
| `PANEL_E_PLOT_WIDTH_PT` / `PANEL_E_LEFT_DECORATION_PT` / `PANEL_E_BOTTOM_DECORATION_PT` / `PANEL_E_TOP_MARGIN_PT` | 107 / 28 / 22 / 8 | E 的 inset 几何 |
| `GRID_DR_CUTS` / `GRID_DL_CUTS` | (−0.8, −0.4) / (0.5, 3.0) | grid9 切点的原始坐标（必须与 `config/analysis.yaml` 的 grid9 对应） |
| `GRID_ROW_LETTERS` | `ABC` | 格子命名的行字母（按 DL bin 从底到顶：A = DL<0.5、B = 0.5–3、C = >3；列数字 = DR bin + 1） |
| `GENE_POINT_SIZE` / `GENE_POINT_ALPHA` | 2 / 0.45 | E 的基因点面积与透明度 |
| `GRID_LINE_WIDTH_PT` / `GRID_CELL_FONT_PT` / `GRID_CUT_FONT_PT` | 0.6 / 4.2 / 4.0 | E 的网格线宽、格内标注字号、切线数值字号 |
| `GRID_LABEL_STROKE_PT` | 1.2 | E 的格内标注白色描边光晕宽度 |
| `GRID_LABEL_X_INSET_PT` / `GRID_LABEL_Y_INSET_PT` | 1.5 / 0.6 | E 的格内标注距格子左缘/上缘的间距（pt） |
| `GENE_DR_TICK_STEP` / `GENE_DL_TICK_STEP` | 0.5 / 2 | C、E 的 x/y 刻度间隔（两面板共用图版级 DR/DL 范围） |
| `PANEL_BOTTOM_ROW_WIDTH_PT` / `PANEL_F_WIDTH_PT` / `PANEL_F_HEIGHT_PT` | 301 / 166 / 130 | D 下方一行容器宽（= D 宽）、F 的宽、高（F 在 135 pt 行内与 E 顶对齐） |
| `PANEL_F_GRID_COLUMNS` / `PANEL_F_GRID_ROWS` | 3 / 3 | F 的小图行列数（= grid9 的 cluster 数） |
| `PANEL_F_PLOT_WIDTH_PT` / `PANEL_F_PLOT_HEIGHT_PT` | 48.67 / 32.33 | F 每个小图的绘图区宽、高 |
| `PANEL_F_LEFT_DECORATION_PT` / `PANEL_F_BOTTOM_DECORATION_PT` / `PANEL_F_TITLE_PT` | 14 / 11 / 6 | F 的左装饰、下装饰、每行标题带高 |
| `PANEL_F_COLUMN_GAP_PT` / `PANEL_F_ROW_GAP_PT` | 3 / 2 | F 小图的列间距、行间距 |
| `GENERATIONS` | 0 / 2.352 / 5.588 / 9.104 / 12.48 | release 的五个采样世代（上游 config 的 time_points；与 Figure 1 E 一致） |
| `CURVE_SAMPLES` / `CURVE_Y_PADDING` | 120 / 0.03 | F 的稠密 generation 采样数、y 范围留白比例 |
| `CURVE_X_TICK_STEP` / `CURVE_Y_TICK_STEP` | 5 / 2.5 | F 的 x/y 刻度间隔 |
| `CLUSTER_CURVE_LINE_WIDTH_PT` / `CLUSTER_CURVE_ALPHA` | 0.3 / 0.10 | F 的单个基因曲线线宽、透明度 |
| `CLUSTER_MEAN_LINE_WIDTH_PT` / `CLUSTER_GUIDE_LINE_WIDTH_PT` | 0.9 / 0.3 | F 的 cluster 均值线宽、虚线宽 |
| `CLUSTER_MEAN_COLOR` | Cell 槽 0 `#c84c3a` | F 的 cluster 均值颜色（house 红） |
| `CLUSTER_TITLE_FONT_PT` / `CLUSTER_TICK_FONT_PT` / `CLUSTER_LABEL_FONT_PT` | 4.2 / 3.4 / 4.5 | F 的小图标题、刻度、共享轴标题字号 |
| `PANEL_G_WIDTH_PT` / `PANEL_G_HEIGHT_PT` | 190 / 277.2 | G 容器宽、高（277.2 = 2 × 135 + 7.2，跨第 2–3 行，与 C 同宽） |
| `PANEL_G_LEFT_LABEL_PT` / `PANEL_G_PLOT_WIDTH_PT` / `PANEL_G_PLOT_HEIGHT_PT` | 96 / 73 / 246.2 | G 的 term 标签列、矩阵宽、矩阵高 |
| `PANEL_G_TOP_TITLE_PT` / `PANEL_G_BOTTOM_DECORATION_PT` | 9 / 22 | G 的标题带、底部装饰带 |
| `PANEL_G_LEGEND_GAP_PT` / `PANEL_G_LEGEND_WIDTH_PT` | 3 / 18 | 图例带与矩阵的间距、图例带宽 |
| `PANEL_G_COLORBAR_WIDTH_PT` / `PANEL_G_COLORBAR_HEIGHT_PT` / `PANEL_G_COLORBAR_TOP_PT` | 4.5 / 42 / 212 | G 短色条的宽、高、顶边 y（底部 = 170） |
| `PANEL_G_SIZE_LEGEND_TOP_PT` / `PANEL_G_SIZE_LEGEND_HEIGHT_PT` | 266 / 44 | dot-size legend 的顶边 y、高度 |
| `CURATED_L2_TERMS` | 34 项 `(source, term_id)` | G 精选的合并全源 L2 代表 term 及 A1…C3 行序 |
| `ENRICHMENT_LABEL_LINE_PT` | 94 | G 的 term 名折行行宽上限（pt，34 项均为单行） |
| `ENRICHMENT_SIZE_BASE` / `ENRICHMENT_SIZE_SCALE` | 6 / 120 | G 的点面积 = base + query_fraction × scale（pt²） |
| `ENRICHMENT_SIZE_LEGEND_VALUES` / `ENRICHMENT_SIZE_LEGEND_TITLE` | 0.02 / 0.1 / 0.2 / 0.3 · `Query\nfraction` | dot-size legend 的档位与标题 |
| `ENRICHMENT_COLOR_MAP` / `ENRICHMENT_CBAR_STEP_LARGE` / `ENRICHMENT_CBAR_STEP_SMALL` | `viridis` / 10 / 5 | G 的色带与色标刻度间隔（最大值 < 20 用 5、< 5 用 1） |
| `ENRICHMENT_TITLE_FONT_PT` / `ENRICHMENT_ROW_FONT_PT` / `ENRICHMENT_TICK_FONT_PT` / `ENRICHMENT_CBAR_FONT_PT` / `ENRICHMENT_SIZE_LEGEND_FONT_PT` | 5.5 / 4.5 / 5 / 3.6 / 3.6 | G 的标题、term 名、cluster 刻度、色标、size legend 字号 |
| `ENRICHMENT_X_TICK_PAD_PT` | 2 | G 的 cluster 刻度 pad |
| `COHERENT_Q_MAX` / `COHERENT_Z_CUT` | 0.05 / −2.0 | 与 `config/analysis.yaml` 的 coherence cohort 定义一致，同时决定 B 的虚线和蓝色高亮 |
| `COHERENT_COLOR` / `INCOHERENT_COLOR` / `BACKGROUND_COLOR` | Cell 槽 3 `#4e5a8a` / Cell 槽 1 `#2f7e8f` / house 灰 `#A3A3A3` | B/C 的 coherent 蓝灰、D 的 incoherent 行色、B/E/D 的背景灰 |
| `PANEL_B_POINT_SIZE` | 10 | B 两类点面积（pt²，直径 ≈ 3.2 pt） |
| `PANEL_B_POINT_ALPHA` / `PANEL_B_COHERENT_ALPHA` | 0.50 / 0.80 | B 两类点的透明度 |
| `PANEL_B_X_LABEL` / `PANEL_B_Y_LABEL` | `Coherence z-score` / `FDR (BH-adjusted p)` | B 轴标题 |
| `PANEL_C_X_LABEL` / `PANEL_C_Y_LABEL` | `Mean DR` / `Mean DL` | C 轴标题 |
| `TERM_SIZE_SCALE` | 22 | C 的标记面积（pt²）/ log10(成员数) |
| `TERM_SIZE_LEGEND_VALUES` | 5, 20, 50, 200 | C 的尺寸图例档位 |
| `TERM_POINT_ALPHA` / `TERM_POINT_EDGE_PT` | 0.78 / 0.35 | C 的点的透明度与白边宽度 |
| `X_PADDING` / `FDR_HEADROOM` | 0.03 / 1.03 | B 的 z 两侧留白与 FDR 上留白（DR/DL 面板不再按数据留白，改用 `figure_limits.py`） |
| `DR_AXIS_LIMITS` / `DL_AXIS_LIMITS` | −1.5…0.3 / 0…10 | D、E 的图版级 DR/DL 范围（`figure_limits.py`，与 Figure 2 panel C 一致；Panel C 改用数据自适应范围） |
| `COHERENCE_TICK_STEP` / `FDR_TICK_STEP` | 2 / 0.2 | B 的刻度间隔 |
| `PLOT_TICK_FONT_PT` / `PLOT_LABEL_FONT_PT` | 6 / 6.5 | 刻度与轴标题字号 |
| `LEGEND_FONT_PT` / `LEGEND_TITLE_FONT_PT` | 5 / 5.5 | 图例字号 |

布局是三行：第 1 行 A、B、C 是三个 root panel，`mp.newline()` 之后第 2 行从 D 开始；D 是 root panel，E/F 那一行（一个 301 pt 宽容器）用 `below="D"` 挂在它下面——容器内部再分成 E（左 135）与 F（右 166），F 的字母由 F inset 按 multipanel 的字号/对齐手绘；G 是同一行的第二个 root panel 且 277.2 pt 高，因此跨第 2–3 行。第 1 行与下方块总宽都是 513 pt（贴合 515.28 pt 内容画布，C 与 G 左右对齐）；下方块高 284.4 pt。改 `PANEL_*_HEIGHT_PT` 会改变对应面板高度，列内字母与 axes 顶对齐；G 的高度需要保持 2 × 135 + 7.2 才能让上下边缘与 D/E/F 对齐（画布高度自动重算）。

---

## Figure 4 — 三个功能模块在 DR-DL 适应度空间中的位置

**画布**：A4 整页 595.28 × 841.89 pt（210 × 297 mm）。内容画布宽 515.28 pt（= 595.28 − 2 × 40 pt 页边距）、高由一行面板推出（实测 203.56 pt）；组装时 pypdf 把内容页贴到 A4 页 (40, 40) pt 处（距左、距上、距右各 40 pt），页面其余部分留白。内容画布由 `cns.multipanel(max_width=515.28, unit="pt")` 一行排出 A–C。

**当前是 A–C 三个面板**：A 为 Kinetochore（5 个亚复合物）、B 为 Vesicle trafficking（3 个）、C 为 Mitochondrion（4 个）。每个面板都把该模块的基因画在全基因组拟合云之上，一个亚复合物一种 Cell 调色板颜色；三块 axes 共用 `figure_limits.py` 的图版级 DR/DL 范围与刻度，所以“紧凑的模块”和“散开的模块”可以在同一尺度上直接比较。

**基因集来源**：三个模块的基因名单是论文期 `DIT_HAP_pipeline/workflow/notebooks/complex_analysis.ipynb` 里三张 `plot_complexes` 图（cell 19 / 22 / 25）的策展名单，逐字搬进 `figure4.py` 的 `MODULES`。匹配时大小写不敏感，先按 `Name`（基因名）再按 `Systematic ID`；名单里写系统 ID 的条目（如 `SPAC29E6.06c`）同样能命中。

**版式机制**：每个面板 axes `120 × 120` pt（house 80–150 pt 契约），左侧 26 pt（multipanel 的字母列 + y 轴刻度 + `DL`）；三列总宽约 438 pt，内容宽 515.28 pt 下右侧留约 77 pt。图例挂在 axes 上方（`bbox_to_anchor=(-0.12, 1.05)`、无边框、无边距），条目单行 `名称, n = 实际画出数`；左移 0.12 个 axes 宽（≈14 pt）让长标签伸进左装饰区，上移 0.05（≈6 pt）避开顶端 `10` 刻度。内容文字 6.5 pt（比 house 的 7 pt 小 0.5 pt），标题保持 8 pt。multipanel 按“顶部装饰高度”对齐面板，因此图例必须等高，否则三块 axes 的顶边会错开。最长模块有 5 个亚复合物，脚本给每个图例补空条目到 5 条，使三块 axes 的顶边、底边与共享刻度严格对齐；图例圆点用 `Line2D` 显式构造，`markersize = √(s) = √7`，与散点的 `s=7` pt² 直径一致。

**产物**：

| 文件 | 说明 |
|---|---|
| `results/7a_figures/figure4.pdf` | 最终矢量图：单页 A4，内容距左、上、右各 40 pt |
| `results/7a_figures/figure4.review.png` | 360 dpi 评审位图，由最终 PDF 栅格化 |
| `results/7a_figures/_work/figure4_canvas.pdf` | 贴 A4 前的内容画布（515.28 × 203.56 pt）；排查版式时看这个 |

---

### Panel A — Kinetochore

| 要素 | 内容 |
|---|---|
| 输入 | `<HD_DIT_HAP release>/gene_level/fitting_results.tsv`（只读 `Name`、`Systematic ID`、`DR`、`DL`） |
| 亚复合物 | CENP-A（`cnp1`，1）、mis6-sim4 (inner)（12）、CENP-T-W-S-X (inner)（3；`mhf2` 未拟合）、KMN (outer)（10）、DASH (outer)（6；`ask1` / `dad1` / `dad5` / `spc34` 未拟合） |
| 画法 | 全基因组云与亚复合物都用 cnsplots 默认面积 `s=7` pt²（原生 `ax.scatter` 需显式传入）：云 `color=#A3A3A3, alpha=0.45`，亚复合物按 palette 槽 0–4 依次取色、`alpha=0.90`，两者均无描边；点按字典顺序绘制，后面的亚复合物压在前面的上面 |
| 图例 | 上方偏左（`bbox_to_anchor=(-0.12, 1.05)`）、左对齐、无边框，标题 `Kinetochore`（8 pt）；条目单行 `名称, n = 实际画出数`（6.5 pt）；图例圆点 `markersize=√7`，与散点 `s=7` pt² 一致 |
| 轴 | x `DR`（`DR_AXIS_LIMITS` −1.5…0.3，0.5 刻度）、y `DL`（`DL_AXIS_LIMITS` 0…10，2 刻度）；隐藏上、右 spine |
| 版式 | axes `120 × 120` pt，`margin_bottom=26`（x 刻度 + xlabel），行首；字母 A 在列外框左缘 |
| 产物 | 并入 `figure4.pdf` |

---

### Panel B — Vesicle trafficking

| 要素 | 内容 |
|---|---|
| 亚复合物 | SNARE（18；`use1` 未拟合）、exocyst（8）、TRAPP（11） |
| 画法 | 同 A；palette 槽 0–2 |
| 图例 | 上方偏左、左对齐、无边框，标题 `Vesicle trafficking`；3 条 + 2 条空条目补齐到 5 条，与 A/C 等高 |
| 轴 / 版式 | 同 A；与 A 共用 DR/DL 范围与刻度 |
| 产物 | 并入 `figure4.pdf` |

---

### Panel C — Mitochondrion

| 要素 | 内容 |
|---|---|
| 亚复合物 | Fe-S assembly (cytosolic/nuclear)（6）、PAM-TIM23-TOM import（16；`mom14` / `pam18` / `tom22` / `tom6` 未拟合）、mitochondrial translation（100；23 个名单基因未拟合）、oxidative phosphorylation（30；14 个名单基因未拟合） |
| 画法 | 同 A；palette 槽 0–3 |
| 图例 | 上方偏左、左对齐、无边框，标题 `Mitochondrion`；4 条 + 1 条空条目补齐到 5 条 |
| 轴 / 版式 | 同 A；与 A/B 共用 DR/DL 范围与刻度 |
| 产物 | 并入 `figure4.pdf` |

**数据口径**：DR/DL 直接用 release 的 `fitting_results.tsv`（4,521 个成功拟合基因），不做居中、缩放或符号翻转；全基因组云在三个面板中完全相同，高亮基因只是同一批点的子集。名单中未被 release 拟合的基因不会出现在图里，脚本在日志里按亚复合物逐条列出（当前共 47 个）；图例的 n 与上表括号都是实际画出的点数——这样名单与数据版本不一致时，图上读到的始终是真实点数。

---

## Figure 5 — 基因内 DR 剖面与蛋白 domain 注释

**画布**：A4 整页 595.28 × 841.89 pt（210 × 297 mm）。内容画布宽 515.28 pt（= 595.28 − 2 × 40 pt 页边距）、高由单行面板推出（实测 128.4 pt）；组装时 pypdf 把内容页贴到 A4 页 (40, 40) pt 处（距左、距上、距右各 40 pt），其余留白。内容画布由 `cns.multipanel(max_width=515.28, unit="pt")` 排出。

**当前只有 Panel A**。这张图钉死在一个示例基因 eso1（SPBC16A3.11；872 aa）上：14 个 in-gene 插入（7 个 TTAA 位点 × Forward/Reverse 两个方向）按受影响残基摆在共用的氨基酸坐标上，Pfam domain 注释画在点云上方的基因模型式轨道里（图例与标题在坐标区外的最上方）。

---

### Panel A — eso1 的插入 DR 剖面 + Pfam domain 轨道

| 要素 | 内容 |
|---|---|
| 输入 | `results/4a_domain_differences/HD_DIT_HAP/_work/insertions.parquet`（4a 的 prepared 插入表，只读 `Systematic ID`、`Insertion_direction`、`Residue_affected`、`DR`）；`resources/external/pombase/2026-06-01/Protein_features/protein_families_and_domains.tsv`（只读 `database == "PFAM"` 的行）；`.../peptide_stats.tsv` 的 `Residues`（eso1 = 872，定下 x 轴全长） |
| 数据口径 | 插入点沿用 4a 的 in-gene 定义（`Type == "Coding gene" and Distance_to_stop_codon > 4`），`Residue_affected` 是拼接后 CDS 上的残基序号；eso1 无内含子，故与蛋白坐标一致。Forward / Reverse 是同一 TTAA 位点的两个插入方向，DR 用 release 原始值，不做基因内聚合 |
| 画法 | 每个插入一个点，两个方向都是圆点、只用颜色区分：Forward Cell palette 槽 1（青 `#2f7e8f`）、Reverse 槽 2（琥珀 `#e1a22e`）；`s=16` pt²、`alpha=0.60`、无描边——低透明度让两个方向重叠时互相透出。同一位点的两个方向共用一个残基，x 加 ±3 aa 的 dodge 只为让两个点可辨（872 aa 轴宽下远小于一个 marker） |
| Domain 轨道 | 与 Figure 1F 的 cdc7 基因模型同一套画法：grey 基线（0.8 pt）上画 domain 盒，盒高 0.06 个 y 单位，填 palette 槽 3（靛 `#4e5a8a`）；盒上方 4.2 pt 黑字标短名（`Pol η` / `HhH` / `UBZ` / `zf-C2H2` / `AcTase`，全名见脚本 `DOMAIN_LABELS` 注释）。只画 PFAM 行（eso1 共 5 个：PF00817 / PF21704 / PF18439 / PF13878 / PF13880）；出现未命名的 Pfam 条目会 fail-fast |
| 轴 | x 氨基酸位置 1…872（全长），刻度 1 / 200 / 400 / 600 / 800；y `DR` 取 `DR_AXIS_LIMITS`（−1.5…0.3），刻度 −1.5 / −1.0 / −0.5 / 0（与其它图的 DR 轴统一，数据只占中段）。轨道基线在 y = 0.15，仍在坐标区顶部的空带里 |
| 版式 | 标准单 panel：axes `120 × 80` pt（`margin_bottom=22`、`margin_right=0`）；左侧实测装饰约 36 pt，画布其余留白。panel title 为斜体加粗的基因名 `eso1`（7 pt，house 的基因名写法），`pad=14` pt 抬高以让出图例行；字母 A 在 axes 左上外。图例不放进数据区（放右上角会被误读成实际插入）：在 axes 上缘上方排成一行两列（显示名 `Sense` / `Antisense`，由 `DIRECTION_LABELS` 从数据列 `Forward` / `Reverse` 映射，与 Figure 1D/S1B 统一；无边框、6.5 pt、两色圆点、居中于标题下方），`borderpad=0.25`、`borderaxespad=0.25` 控制与坐标区的留白，`markerscale=1.0` 抵消 cnsplots 默认的 0.5 缩小，圆点与图内一致 |
| 产物 | 并入 `figure5.pdf` |

**产物**：

| 文件 | 说明 |
|---|---|
| `results/7a_figures/figure5.pdf` | 最终矢量图：单页 A4，内容距左、上、右各 40 pt |
| `results/7a_figures/figure5.review.png` | 360 dpi 评审位图，由最终 PDF 栅格化 |
| `results/7a_figures/_work/figure5_canvas.pdf` | 贴 A4 前的内容画布（515.28 × 128.4 pt）；排查版式时看这个 |

**可调旋钮（全部在 `workflow/scripts/figures/figure5.py` 顶部）**：`GENE_ID` / `GENE_NAME`（示例基因）、`DIRECTION_COLORS` / `DIRECTION_DODGE_AA`、`DOMAIN_LABELS` / `DOMAIN_TRACK_Y` / `DOMAIN_BOX_HEIGHT` / `DOMAIN_LABEL_FONT_PT`、`PANEL_WIDTH_PT` / `PANEL_HEIGHT_PT`、`TITLE_PAD_PT`（标题与图例行的高度分配）、`Y_TICKS` / `X_TICK_STEP`；y 范围 `Y_LIMITS` 固定导入 `figure_limits.py` 的 `DR_AXIS_LIMITS`。

---

## Figure S1 — 流程示意图 + 插入方向双坐标系定义 + 文库制备重复性 + 每基因插入条数分布 + 生长曲线

**画布**：A4 整页 595.28 × 841.89 pt（210 × 297 mm）。内容画布宽 515.28 pt（= 595.28 − 2 × 40 pt 页边距）、高由五行面板推出（实测约 718–735 pt，完整落在 A4 可用高 761.89 pt 内）；组装时 pypdf 先把外部示意图叠进 A 面板预留框，再把内容页贴到 A4 页 (40, 40) pt 处（距左、距上、距右各 40 pt）。内容画布由 `cns.multipanel(max_width=515.28, unit="pt")` 流式排版：

```
A 行：    7.2（字母带） + 160.8（示意图面板高，实测） + 8（行距）                           = 176.0
B 行：    7.2（字母带） + 78.0（方向定义示意图高） + 8（行距）                              = 93.2
C–E 行：  7.2（字母带） + 120（面板高） + 24（x 刻度 + xlabel）                             = 151.2
F–H 行：  8（行距）+ 7.2（字母带）+ 9.6（标题，实测）+ 100（面板高） + 24（x 刻度 + xlabel） = 148.8
J / I 行：8（行距）+ 7.2（字母带）+ 顶部图例或标题带 + 100（面板高） + 24（x 刻度 + xlabel） ≈ 149–166
```

A 是通栏外部示意图（页面框 538.56 × 170.04 pt，等比缩小到内容宽 `SCHEMATIC_MAX_WIDTH_PT` = 509.28 pt 后为 509.28 × 160.8 pt；小于内容宽时保持原尺寸）；B 是通栏矢量插入方向双坐标系定义图（`509.28 × 78.0` pt，无框极简左右两栏，以细竖线分隔基因间区基因组 `+`/`−` 链与编码基因内相对转录方向 `Sense`/`Antisense`）；C–E 是三个 120 pt 方形重复性面板并排；F–H 在第四行由 `mp.newline()` 从行首起横向 flow，全部用 house 的 SQUARE 尺寸 100 × 100 pt。F 是 DIT-HAP 的全基因分布；G–H 并排对比 DIT-HAP / Traditional Tn-Seq；I（Spore-to-YES6 1328）用 `mp.panel(..., below="H")` 固定在 H 正下方；J（HD DIT-HAP 绝对培养时间 vs 累计代数生长曲线）用 `mp.panel(..., below="F")` 固定在 F 正下方。

**版式机制**：`mp.panel(width, height)` 只给 axes 尺寸；每列的横向宽度和字母位置在渲染时按实测的 y 轴装饰宽度算出，所以每行行首的 A、B、E 字母落在画布左缘（x = 0，左对齐），H 的字母与 G 同列。ylabel 或标题变长只会把它自己这一列往右/往下推，不会压到前一个面板；E–H 的标题等高于测量，所以同排 axes 不会被推得高低不齐。

**产物**：

| 文件 | 说明 |
|---|---|
| `results/7a_figures/figure_s1.pdf` | 最终矢量图：单页 A4，内容距左、上、右各 40 pt |
| `results/7a_figures/figure_s1.review.png` | 360 dpi 评审位图，由最终 PDF 栅格化（含 A 面板） |
| `results/7a_figures/_work/figure_s1_canvas.pdf` | 叠加示意图前、贴 A4 前的内容画布（A 区空白，515.28 × 758.09 pt）；排查版式时看这个 |

**为什么复制而不是复用**：这三张重复性图原本由 `workflow/scripts/pcr_qc/plot_pcr_qc.py` 画在 1a 的 2×2 图里。本脚本自带一份密度着色、对数轴与 n/r/P 标注的实现（KDE 部分对应 `workflow/src/figure_render/_point_density.py`，其余对应 `_scatter.py` 的密度路径），不 import 任何 stage 模块——改 S1 的版式不会动 1a 的 QC 图。

**输入为什么是 `_work/` 下的 parquet**：1a_pcr_qc 对 B–D 三个面板只发布了一张 2×2 PDF，没有发布表；`pbl_pbr / tech / bio.parquet` 就是它准备的表，rule 把它们声明为 input，1a 重算时 S1 会自动跟着重建。

**E–H 面板的输入**：E–H 都读各文库上游的 `reports/insertion_density_analysis/insertion_density_analysis.tsv`（HD_DIT_HAP、LD_haploid、Spore2YES6_1328 各一份），只读 `Systematic ID`、`total_insertions` 两列；`total_insertions` 是上游密度分析在共享 hard filter（初始时间点 reads ≥ 8）、in-gene cutoff（`Distance_to_stop_codon > 4`）之后保留的基因内插入位点数（有生物学重复的项目取 FR 填补后的 replicate-complete 表，其余取 hard-filtered 表），不是逐插入注释表的行数，也不是 reads 深度。F–H 的必需性仍来自 1c 注释参考 `gene_annotation_reference.<type>.parquet` 的 `deletion_essentiality` 列（按 `gene_systematic_id` 对齐，E = essential、V = non-essential）。路径在 `7a_figures.smk` 里由 `_density_report()` 从各数据集的 `release_dir` 推出。没有保留下来的基因内插入的基因不出现在报告里，因此分布覆盖的是有 ≥1 条保留插入的基因：HD_DIT_HAP（图中 DIT-HAP）4,519 个、LD_haploid 4,397 个、Spore2YES6_1328 4,714 个。

---

### Panel A — DIT-HAP 工作流示意图（外部绘制）

| 要素 | 内容 |
|---|---|
| 输入 | `resources/figures/figureS1a.pdf`（单页，页面框 538.56 × 170.04 pt） |
| 变换 | 等比缩小到内容宽 `SCHEMATIC_MAX_WIDTH_PT` = 509.28 pt（缩放比 0.9456），高 160.8 pt；小于内容宽时保持原尺寸（scale 1.0） |
| 画法 | multipanel 建一个空 axes（`set_xticks([]) + set_yticks([]) + set_axis_off()`，清刻度是为了让 multipanel 量到 0 宽的左装饰）；`pypdf` 的 `PdfWriter(clone_from=canvas)` + `merge_transformed_page(schematic, Transformation().scale(s).translate(x,y))` 把示意图叠入预留框，再把整页贴到 A4；坐标原点是 PDF 左下角 |
| 版式 | 预留框 `x=5.8, y_top=7.2, w=509.3, h=160.8`（右缘 515.1 pt，在 515.28 pt 内容画布内）；字母 A 在画布左缘 x = 0 |
| 产物 | 并入 `figure_s1.pdf` |

---

### Panel B — PB[*ura4*⁺] 插入方向双坐标系定义（脚本原生矢量绘制）

| 要素 | 内容 |
|---|---|
| 输入 | 无数据表依赖；由 `render_orientation_panel()` 按等比物理点坐标（`0..509.28 × 0..78.0 pt`）原生矢量绘制 |
| 左栏 | **1. Intergenic region (genomic strand)**：直接以两行 `5'→3'`（青色，`Plus (+) strand`）与 `3'←5'`（珊瑚色，`Minus (−) strand`）参考链箭头搭配嵌入式 `ITR \| ura4⁺ \| ITR` 展示基因间区方向定义 |
| 右栏 | **2. Coding gene (gene-relative)**：分 `Gene on + strand`（`5'→3'`）与 `Gene on − strand`（`3'←5'`）两行；与基因转录**同向**一律为赭黄（槽 2）向上棒棒糖 **`Sense`**，**反向**一律为紫（槽 6）向下棒棒糖 **`Antisense`** |
| 备注 | 示意图使用对称 `ITR` 端帽与 *ura4*⁺ 方向箭头，不臆测未核对的 `PBL`/`PBR` 启动子相对位置 |
| 产物 | 并入 `figure_s1.pdf` |

---

### Panel C — PBL vs PBR（同一文库两个引物）

| 要素 | 内容 |
|---|---|
| 输入 | `results/1a_pcr_qc/_work/pbl_pbr.parquet` |
| 必需列 | `PBL`、`PBR`（缺列在 I/O 边界直接报错） |
| 变换 | 只保留两列都 > 0 的行（对数轴画不出 0）：164,820 → 108,717 行 |
| 画法 | 在 log10 空间做 2D 核密度（`gaussian_kde`，>5000 点时固定种子抽 5,000 点、128×128 网格插值），逐点按密度排序后 `ax.scatter(s=1.5, alpha=0.6, linewidths=0, rasterized=True)`，viridis 着色并归一化到 [0,1]；灰色虚线 x=y；左上 `n / r / P`（log10 空间 Pearson，`P < 1e-9` 显示为 `P < 1E-9`，否则 `P = mantissa E±exp`）；右下 inset 密度色条（0→low、1→high，标题 Density）；双对数轴（本图中 matplotlib 只给 y 轴次刻度，按 house 规则两侧一并关闭，与 1a 的 QC 图一致） |
| 版式 | axes `w=120, h=120` pt；由 flow 排到 `x=28.8, y_top=185.2`（x 含实测 ylabel 宽度）；字母 B 由 multipanel 放在列首，x = 0 |
| 产物 | 并入 `figure_s1.pdf` |

### Panel D — 技术重复

| 要素 | 内容 |
|---|---|
| 输入 | `results/1a_pcr_qc/_work/tech.parquet`（同一份样品在两个上游项目各跑一次，按 (Chr, Coordinate, Strand) 合并） |
| 必需列 | `Reads_1`、`Reads_2` |
| 变换 | 两列都 > 0：152,276 → 117,297 行 |
| 画法 | 与 B 相同；轴标签 `Reads of Technical Replicate 1 / 2` |
| 版式 | axes `w=120, h=120`，紧随 B 排到 `x=187.6`（比 B 宽 159 pt，因为 ylabel 更长）；字母 C 在列首，x ≈ 158.8 |
| 产物 | 并入 `figure_s1.pdf` |

### Panel E — 生物学重复

| 要素 | 内容 |
|---|---|
| 输入 | `results/1a_pcr_qc/_work/bio.parquet`（同一项目内两个样品） |
| 必需列 | `Reads_1`、`Reads_2` |
| 变换 | 两列都 > 0：125,566 → 92,704 行 |
| 画法 | 与 B 相同；轴标签 `Reads of Biological Replicate 1 / 2` |
| 版式 | axes `w=120, h=120`，排到 `x=346.5`，右缘 466.5 pt（内容宽 515.28，行未占满）；字母 D 在列首，x ≈ 317.6 |
| 产物 | 并入 `figure_s1.pdf` |

### Panel F — 每个基因的插入条数分布（全部有保留插入的基因）

| 要素 | 内容 |
|---|---|
| 输入 | `…/HD_DIT_HAP/reports/insertion_density_analysis/insertion_density_analysis.tsv`（上游逐基因插入密度报告） |
| 必需列 | `Systematic ID`、`total_insertions`（缺列在 I/O 边界直接报错） |
| 变换 | 直接取 `total_insertions`：4,519 个基因（中位 6，四分位 4–10，最大 111）；按 2 条一档分箱，0–49 共 25 档，≥50 合并为最后一档（10 个基因：6 non-essential、4 essential）。第一档的刻度是 bin 左边界 `0`，实际装的是 1 条（零插入基因不在报告里） |
| 画法 | 手写 `ax.bar`（26 档等距柱，柱心在 bin 区间中心、宽 `2 × 0.9 = 1.8`（`COUNT_BAR_WIDTH_RATIO = 0.9`，两侧各留 0.1 间隙）、`edgecolor="none"`，柱子按各自区间的真实计数坐标排布，如第一根中心在 1、位于 0–2，第二根位于 2–4，尾档位于 50–52），柱色取 Figure 1 panel B 的 DIT-HAP 色（Cell 槽 3 蓝紫 `#4e5a8a`）；无零线；y 轴上方留 25% 余量给轴内图例；26 个刻度标签在 100 pt 里放不下，每 5 档在 bin 左边界显示一个刻度（0 / 10 / 20 / 30 / 40 / ≥50），刻度与 bin 边界对齐；标题 `DIT-HAP`，轴内右上图例 `All genes`；x `Insertions per gene`、y `Number of genes`；中位线为中位数处的虚线 `vlines`（x = 中位数，上限 50；柱色加深 0.6 倍压在柱上仍可见），数值 6 标在线顶 |
| 版式 | axes `w=100, h=100` pt（house SQUARE），排在 `x=33.1, y_top=362.0`（计数行行首）；字母 E 在列首，x = 0（与 A、B 左对齐） |
| 产物 | 并入 `figure_s1.pdf` |

**为什么是 2 条一档 + 单尾档**：新口径的每基因条数中位 6–8、最大 167；按 5 条或 10 条一档太粗，读不出 2–10 条区间的形状。2 条一档后众数是 2–3 条（868 个基因），其次 4–5 条（856 个）、6–7 条（757 个），长尾用一根 `≥50` 的柱交代（10 个基因，占 0.22%）。最后一档标成 `≥50`，避免被误读成又一个 2 宽的 bin。

### Panel G — 按必需性拆分的插入条数分布（DIT-HAP）

| 要素 | 内容 |
|---|---|
| 输入 | 同 E 的 HD_DIT_HAP 密度报告 + 1c 注释参考的 `deletion_essentiality` |
| 必需列 | 报告 `Systematic ID`、`total_insertions`；注释参考 `deletion_essentiality`（缺列在 I/O 边界直接报错） |
| 变换 | 把每基因 `total_insertions` 按 `gene_systematic_id` 对齐到 `deletion_essentiality`；只保留有明确判定的两组：V（non-essential，3,179 个基因）画在零线上方，E（essential，1,144 个）画在零线下方；`Not_determined` 196 个基因只在 E 里、不进入此面板；分箱与 E 相同（2 条一档、≥50 单尾档；尾档 6 个 non-essential、4 个 essential） |
| 画法 | 同一 axes 上两组柱：`ax.bar(positions, +n_non_essential)` 与 `ax.bar(positions, -n_essential)`，颜色取 Figure 1 panel E 的类别色——Non-essential = Cell 槽 1 青 `#2f7e8f`（viable）、Essential = 槽 0 红 `#c84c3a`（inviable），essential/inviable 与 non-essential/viable 跨图同色；`axhline(0)` 画零线；y 刻度用 `FuncFormatter` 取绝对值（上下都是“基因数”）；轴内右上两行图例 `Non-essential` / `Essential`；标题 `DIT-HAP`；x/y 轴标签同 E；中位线每组各一条、只画在自己那半场（V 中位 6、E 中位 6，两条同 x、上下相接），颜色同各自柱色加深 0.6 倍，数值贴在线的远端 |
| 版式 | axes `w=100, h=100` pt，排在 `x=171.9, y_top=362.0`（计数行、紧随 E）；字母 F 在列首 |
| 产物 | 并入 `figure_s1.pdf` |

### Panel H — 按必需性拆分的插入条数分布（Traditional Tn-Seq）

| 要素 | 内容 |
|---|---|
| 输入 | `…/LD_haploid/reports/insertion_density_analysis/insertion_density_analysis.tsv` + 同一份 1c 注释参考 |
| 必需列 | 同上 |
| 变换 | 与 F 相同，换成 LD_haploid 的密度报告：4,397 个基因（中位 8，四分位 4–14，最大 167）；V 3,372 个基因画上方、E 816 个画下方，`Not_determined` 209 个不进入；尾档 `≥50` 有 29 个 non-essential、0 个 essential |
| 画法 | 与 F 完全相同；标题 `Traditional Tn-Seq`（中位 V 9 / E 3） |
| 版式 | axes `w=100, h=100` pt，排在 `x=312.0, y_top=362.0`（计数行、紧随 F）；字母 G 在列首 |
| 产物 | 并入 `figure_s1.pdf` |

### Panel I — 按必需性拆分的插入条数分布（Spore-to-YES6 1328）

| 要素 | 内容 |
|---|---|
| 输入 | `…/Spore2YES6_1328/reports/insertion_density_analysis/insertion_density_analysis.tsv` + 同一份 1c 注释参考 |
| 必需列 | 同上 |
| 变换 | 与 F/G 相同，换成 Spore2YES6_1328 的密度报告：4,714 个基因（中位 6，四分位 4–10，最大 117）；V 3,311 个基因画上方、E 1,197 个画下方，`Not_determined` 206 个不进入；尾档 `≥50` 有 9 个 non-essential、3 个 essential |
| 画法 | 与 F 完全相同；标题 `Spore-to-YES6 1328`（中位 V 6 / E 7）；通过 `CountPanel.below="G"` 让 multipanel 把它固定在 G 正下方，与 G 做上下比较 |
| 版式 | axes `w=100, h=100` pt，排在 `x=311.6, y_top=518.9`（G 列、G 正下方）；字母 H 在列首 |
| 产物 | 并入 `figure_s1.pdf` |

### Panel J — 培养时间与累计分裂代数的关系（HD DIT-HAP 生长曲线）

| 要素 | 内容 |
|---|---|
| 输入 | `resources/curated/HD_DIT_HAP_growth_curve.tsv`（人工维护的原始表，后续修改直接改此文件） |
| 必需列 | `sample`、`replicate_label`、`timepoint`、`time_h`、`generations`（`accumulated_od` 保留在原表中，脚本不触碰） |
| 变换 | 仅用 `YES1–YES4` 做 OLS 线性拟合（`scipy.stats.linregress`），计算 `slope`、`intercept`、`R²`、`doubling_time_h = 1 / slope` 和 `onset_gen0_h = -intercept / slope`（当前实测 `slope=0.4221 gen/h`、`Td=2.37 h`、`Lag (G = 0) = 9.1 h`、`R²=0.995`）；绘图时去掉独立的 `YES0` 点，只画 `Spore`（T0）与 `YES1–YES4`（T1–T4）共 5 个时间点 |
| 画法 | 极简风格（对齐 Figure 1C）：纯白背景、单条黑色实线拟合（自 `G = 0` 外推截距处开始，不延伸至负代数）、统一实心圆点（`s=18`、白边 0.3 pt、`alpha=0.85`，按 Cell 调色板 2/3/4 着色）；样品顺序与图例标签直接读表中的 `(sample, replicate_label)`（当前为 `#1/#2/#3`）；坐标区上方居中无边框横向图例（标题 `Replicate`）；左上角标 `Doubling time` 与 `Lag (G = 0)`，右下角标拟合方程与 `R²` |
| 版式 | axes `w=100, h=100` pt（`COUNT_PANEL_SIZE_PT`），`below="F"` 放在第 5 行最左、与 F/A/B/C 左对齐（I 保持在 H 正下方）；轴范围默认 `x: -2..42`、`y: -0.8..14.2`（若后续表新增更大时间点或代数则自适应放大） |
| 产物 | 并入 `figure_s1.pdf` |

---

### 可调旋钮（全部在 `workflow/scripts/figures/figure_s1.py` 顶部）

| 常量 | 当前值 | 作用 |
|---|---:|---|
| `A4_WIDTH_PT` / `A4_HEIGHT_PT` | 595.28 / 841.89 | 最终页面尺寸（210 × 297 mm） |
| `PAGE_MARGIN_PT` | 40 | 内容页距 A4 页左、上、右的留白 |
| `CANVAS_WIDTH_PT` | 515.28 | 内容画布宽（= A4 宽 − 2 × 页边距），即 `multipanel(max_width=...)` |
| `PANEL_LABEL_COLUMN_PT` / `SCHEMATIC_MAX_WIDTH_PT` | 6 / 509.28 | 面板字母列宽；A 面板示意图可用宽度（= 内容宽 − 字母列） |
| `PANEL_SIZE_PT` | 120 | C–E 每个方形面板的 axes 边长 |
| `BELOW_DECORATION_PT` | 24 | x 刻度 + xlabel 所占高度（`margin_bottom`） |
| `ROW_GAP_PT` | 8 | 行距（A→B、B→C–E、C–E→F–H、H→I） |
| `ORIENTATION_PANEL_HEIGHT_PT` | 78 | Panel B 通栏插入方向定义图高度（pt） |
| `COUNT_PANEL_SIZE_PT` | 100 | F–I 的 axes 边长（80–150 pt 契约） |
| `COUNT_BIN_WIDTH` / `COUNT_TAIL_START` | 2 / 50 | 直方图档宽与最后一档的起点 |
| `COUNT_LABEL_EVERY` | 5 | 每 5 档显示一个 x 刻度（0 / 10 / … / ≥50） |
| `COUNT_BAR_WIDTH_RATIO` | 0.9 | 柱子占各自 bin 区间宽度的比例（居中，两侧留 5%） |
| `COUNT_HEADROOM` | 1.25 | 最高柱只占 y 轴 80%，余量留给轴内图例 |
| `MEDIAN_LINE_WIDTH_PT` / `MEDIAN_LINE_DARKEN_FACTOR` / `MEDIAN_TEXT_PAD_PT` | 0.75 / 0.6 / 1.5 | 中位虚线的线宽、相对柱色的加深系数、线端数值的偏移（pt） |
| `DENSITY_SCATTER_S` / `DENSITY_SCATTER_ALPHA` | 1.5 / 0.6 | 点大小与透明度（密云例外） |
| `DENSITY_CBAR_BOUNDS` | (0.82, 0.02, 0.035, 0.30) | 密度色条在 axes 分数坐标中的位置与大小 |
| `GROWTH_PANEL_LETTER` / `GROWTH_PANEL_ANCHOR` | `J` / `F` | Panel J 字母与堆叠锚点（位于 F 正下方） |
| `GROWTH_EXCLUDED_TIMEPOINT` / `GROWTH_EXPONENTIAL_TIMEPOINTS` | `YES0` / `YES1–YES4` | 绘图剔除的独立基线点 / 指数拟合使用的时间点 |
| `GROWTH_MARKER_SIZE_PT2` / `GROWTH_FIT_LINE_WIDTH_PT` | 18.0 / 1.0 | 生长曲线散点面积与黑色拟合线宽 |
| `GROWTH_ANNOTATION_FONT_PT` | 6.5 | 左上与右下角统计文本字号 |

改 `PANEL_SIZE_PT` 后列宽和画布高度自动重算。B–D 三列总宽 = Σ(axes + 实测装饰 + `margin_right` 10)，当前 3 × 158.8 ≈ 476 pt；E–G 每列 ≈139 pt，三列右缘 ≈412 pt，内容宽 515.28 pt 下仍有富余；H 叠在 G 下方，不占横向位置。`PANEL_SIZE_PT` 加到 ~130 pt 仍能并排，再大就会被 `max_width` 换行。面板间距用 `mp.panel(..., margin_right=...)` 调。

---

## Supplementary figures

（其余 S 图待加入：每个 S 图同样一条 rule、一节说明。）
