# 基因内 TGUH 分割典型案例文献整理（Part 1 支撑材料）

本文件整理了 `HD_DIT_HAP` 阶段 `4a_domain_differences` 中 10 个代表性双/多结构域分段基因（9 个通过无偏 TGUH 分割：`eso1`, `dfr1`, `rib2`, `tad2`, `met9`, `cdc12`, `cdc15`, `ppc89`, `nup189`；外加 1 个人工注释检出、文献直接验证但未达 TGUH 全局阈值的亚阈值案例 `sog2`）的 DIT-HAP 定量分割结果、一手支撑文献（含直接链接）、**原文逐字摘录（Verbatim Excerpts）**与核心文献图版，以及 PomBase `PBO:0000229` 串联融合蛋白全集重叠情况和补充背景文献（全基因组 tagging `nbt1222`、酵母转座子亚基因筛选）。

> **诚实性声明**：本文档所有英文引用块均逐字摘自已检索到的 PMC / PubMed / JBC / J-STAGE / PomBase 原文或摘要，未做改写。对于尚未有裂殖酵母遗传截短实验直接证明的基因（`dfr1`, `rib2`, `nup189` 极端 C 端尾）、存在体外/体内差异的基因（`tad2`），以及仅由人工注释检出而未通过无偏 TGUH 全局阈值的案例（`sog2`），均已在证据层级与指标口径中明确标出。
>
> **图版与文献归档说明**：各基因下方嵌入的核心图版均保存在相对目录 [`assets/domain_segmentation_figures/`](assets/domain_segmentation_figures/)，来源为 PMC / J-STAGE 开放获取论文原图及 PomBase 蛋白特征图（其中 `dfr1` 的 Bertani & Campbell 1994 为 *Gene* 付费文献，早期 JBC 1999/2004 图源受网站人机验证限制，故以对应的开放获取 PMC 图版和 PomBase 结构域特征图替代展示）。10 个基因的全部 26 篇一手文献均已同步归档至 Zotero `4_Research_Lab > Lilin Du > DIT_HAP > Domain essentiality > <基因名>` 子目录（无重复条目）。

---

## 一、10 个典型案例总览与证据层级

| 基因 | Systematic ID | 蛋白长度 (aa) | FYPOviability | 可容忍区（TGUH / 人工注释） | 必需/耗竭区（TGUH / 位点） | `max\|Δ\|` | 文献证据层级 | 主要文献 |
|---|---|---:|---|---|---|---:|---|---|
| `eso1` | `SPBC16A3.11` | 872 | `inviable` | N 端 `26–461` (`n=6`, DR `−0.05`) | C 端 `823` (`n=1`, DR `−0.71`) | `0.66` | **裂殖酵母直接截短证明** | Tanaka et al. 2000; Madril et al. 2001 |
| `dfr1` | `SPCC1223.08c` | 461 | `inviable` | N 端 `6–82` (`n=3`, DR `−0.16`) | C 端 `258` (`n=1`, DR `−0.99`) | `0.83` | **融合注释明确，无裂殖酵母截短实验（DIT-HAP 首次体内拆解）** | Bertani & Campbell 1994; PomBase `PBO:0000229` |
| `rib2` | `SPCC4G3.16` | 405 | `inviable` | N 端 `44–227` (`n=4`, DR `−0.14`) | C 端 `316` (`n=1`, DR `−0.98`) | `0.84` | **独立融合进化明确，无裂殖酵母截短实验（DIT-HAP 首次体内拆解）** | Behm-Ansmant et al. 2004; Webb et al. 2011; PomBase |
| `tad2` | `SPBC16D10.10` | 386 | `inviable` | N 端 `33–167` (`n=3`, DR `−0.12`) | C 端 `252–327` (`n=2`, DR `−0.74`) | `0.63` | **失活激酶样融合域，但体外敲除降活（需注意体外/体内差异）** | Liu et al. 2021; Tsutsumi et al. 2007; PomBase |
| `met9` | `SPAC56F8.10` | 603 | `inviable` | C 端 `480–591` (`n=3`, DR `−0.05`) | N 端 `117–285` (`n=4`, DR `−0.59`) | `0.53` | **人源/芽殖酵母直系同源截短互补证明；裂殖酵母本源为主要 MTHFR** | Naula et al. 2002; Shan et al. 1999; Roje et al. 1999; Bhatia et al. 2020 |
| `cdc12` | `SPAC1F5.04c` | 1841 | `inviable` | N 端 `249–920` (`n=5`, DR `−0.17`); C 端 `1529–1811` (`n=3`, DR `−0.24`) | 中部 FH2 `1124–1356` (`n=4`, DR `−0.95`) | `0.78` | **裂殖酵母直接截短证明（N/C 冗余，仅 FH1-FH2 严格必需）** | Yonetani et al. 2008; Saito, Ren & Berro 2025 |
| `cdc15` | `SPAC20G8.05c` | 927 | `depends_on_conditions` | C 端 `871–909` (`n=2`, DR `−0.31`, 注：`871` 正反链不一致) | N 端 `20–446` (`n=7`, DR `−0.88`) | `0.57` | **裂殖酵母直接截短证明（C 端 SH3 与 Imp2 SH3 冗余，可单独缺失）** | Roberts-Galbraith et al. 2009; Ren et al. 2015 |
| `ppc89` | `SPAC4H3.11c` | 783 | `inviable` | C 端 `712–752` (`n=2`, DR `+0.00`) | N 端至核心 `5–655` (`n=5`, DR `−0.84`) | `0.85` | **裂殖酵母直接截短证明（`ppc89(1–707)` 截除 α-螺旋 8–9 在 25–32°C 存活）** | Hanna et al. 2025; Rosenberg et al. 2006 |
| `sog2` (`lrp1`) | `SPBC887.09c` | 886 | `inviable` | N 端 `18, 149` (DR `−0.16, +0.05`); 极端 C 端 `854` (DR `−0.10`) *(人工注释 `N+C`，未过 TGUH 阈值)* | 中部 `442, 596` (DR `−0.51, −1.01`) | `—` | **裂殖酵母直接域缺失证明（`lrp1Δ1` 缺 N 端 aa 95–484 存活；`550–600` 结合 Nak1）** | Kume et al. 2013; Gupta et al. 2013; PomBase |
| `nup189` | `SPAC1486.05` | 1807 | `inviable` | 极端 C 端尾 `1664–1774` (`n=2`, DR `−0.01`) | Nup98+Nup96 核心 `603–1569` (`n=8`, DR `−0.88`) | `0.86` | **双亚基均必需、自剪切非必需；极端 C 端尾（`PF12110` 后）尚无直接截短实验** | Asakawa et al. 2015; Asakawa et al. 2014; PomBase |

*(注：`eso1`, `dfr1`, `rib2` 的耗竭端均为单点 `n=1`，虽与文献/结构域高度一致，但在正文统计口径中应诚实标明位点数。`cdc15` 在 `domain_mechanism_classification.tsv` 中 `strand_discordant = True`：aa 871 Forward DR = `−0.435`, DL = `2.28` vs. Reverse DR = `−0.043`, DL = `0.00`。`sog2` 仅含 5 个插入位点且呈 N/C 两端可耐受、中部耗竭的 V 型分布，虽被 `domain_hand_regions.tsv` 标为 `N+C` 且与文献高度吻合，但因相邻差分噪声估计较高未通过 TGUH 全局分割阈值，不计入无偏 TGUH 检出数。）*

---

## 二、逐基因文献证据与原文摘录

### 1. `eso1` (`SPBC16A3.11`) — 经典的“可容忍 N 端融合酶 + 必需 C 端乙酰转移酶”金标准

- **DIT-HAP 分割**：`2` segments (`n_sites = 7`, `sigma_gene = 0.039`, `lambda_dr = 0.192`, `hand_term = N`)
  - Segment 1 (aa `26–461`, `n_sites = 6`, mean DR = `−0.0462`) — N 端 Pol η (Rad30) 融合域
  - Segment 2 (aa `823–823`, `n_sites = 1`, mean DR = `−0.7090`, `z_boundary = 15.61`) — C 端 Eco1/Ctf7 同源黏连建立域
- **一手文献**：
  1. **Tanaka K, Yonekawa T, Kawasaki Y, Kai M, Furuya K, Iwasaki M, Murakami H, Yanagida M, Okayama H. (2000).** *Fission Yeast Eso1p Is Required for Establishing Sister Chromatid Cohesion during S Phase.* **Molecular and Cellular Biology**, 20(10):3459–3469.
     - DOI: https://doi.org/10.1128/MCB.20.10.3459-3469.2000
     - PMID: [10779336](https://pubmed.ncbi.nlm.nih.gov/10779336/) | PMCID: [PMC85639](https://pmc.ncbi.nlm.nih.gov/articles/PMC85639/)
  2. **Madril AC, Johnson RE, Washington MT, Prakash L, Prakash S. (2001).** *Fidelity and Damage Bypass Ability of Schizosaccharomyces pombe Eso1 Protein, Comprised of DNA Polymerase η and Sister Chromatid Cohesion Protein Ctf7.* **Journal of Biological Chemistry**, 276(46):42857–42862.
     - DOI: https://doi.org/10.1074/jbc.M106917200
  3. **Chen Z, McCroskey S, Guo W, Li H, Gerton JL. (2012).** *A Genetic Screen to Discover Pathways Affecting Cohesin Function in Schizosaccharomyces pombe Identifies Chromatin Effectors.* **G3 (Bethesda)**.
     - PMCID: [PMC3464108](https://pmc.ncbi.nlm.nih.gov/articles/PMC3464108/)
  4. **PomBase**: https://www.pombase.org/gene/SPBC16A3.11
- **原文摘录**：
  - *Tanaka et al., 2000 (PMC85639, Abstract)*:
    > "Deletion analysis and determination of the mutation site reveal that the function of the Eco1p/Ctf7p-homologous domain is necessary and sufficient for sister chromatid cohesion. On the other hand, deletion of the DNA polymerase η domain in Eso1p increases sensitivity to UV irradiation. These results indicate that Eso1p plays a dual role during DNA replication. The C-terminal region acts to establish sister chromatid cohesion, and the N-terminal region presumably catalyzes translesion DNA synthesis when template DNA contains lesions that block regular DNA replication."
  - *Tanaka et al., 2000 (PMC85639, Results)*:
    > "As shown in Fig. 6, the Rad30p-homologous region was totally dispensable, and the gene truncated in the entire amino-terminal region (ΔN597) retained nearly all its ability to suppress the mutant. On the other hand, the carboxyl-terminal region homologous to Eco1p/Ctf7p was absolutely essential for function. Even a deletion of only 16 amino acids from the C terminus (ΔC16) largely abrogated the activity."
  - *Chen et al., 2012 (PMC3464108)*:
    > "eso1 in S. pombe is actually a fusion of two genes that are separate in S. cerevisiae and mammals. The N-terminal two-thirds is homologous to RAD30, also known as DNA polymerase eta, which is involved in translesion synthesis during postreplication DNA repair (Tanaka et al. 2000;Madril et al. 2001). The C-terminal one-third is homologous to ECO1. The ECO1 domain is sufficient for the establishment of cohesion in S. pombe because deletion of the N-terminus increases sensitivity to ultraviolet irradiation but does not compromise cohesion (Tanaka et al. 2000)."
- **核心文献图版**：
  - **Tanaka et al., 2000 (*Mol Cell Biol*, [PMC85639](https://pmc.ncbi.nlm.nih.gov/articles/PMC85639/figure/F6/)) Fig. 6**：N 端与 C 端系列截短体对 `eso1-H17` 的回补实验。切除 N 端至 aa 597（`ΔN597`，完整去除 Pol η/Rad30 同源域）仍保留回补存活能力，而 C 端仅缺失 16 aa（`ΔC16`）即丧失活性——与 DIT-HAP 中 N 端 aa `26–461` 可容忍、C 端 aa `823` 必需的分割完全吻合。

    ![Tanaka et al. 2000 Fig. 6: Eso1p truncation complementation](assets/domain_segmentation_figures/eso1_tanaka2000_fig6.jpg)

  - **Tanaka et al., 2000 (*Mol Cell Biol*, [PMC85639](https://pmc.ncbi.nlm.nih.gov/articles/PMC85639/figure/F7/)) Fig. 7**：`Δeso1` 敲除株由 N 端截短体（`ΔN458`, `ΔN597`）回补后的表型。在标准生长条件下（B `control`、C 生长曲线）与野生型无异，但对 UV 照射高度敏感（B `UV`、D 存活曲线），解释了为何标准培养下的 DIT-HAP 显示 N 端域完全非必需。

    ![Tanaka et al. 2000 Fig. 7: Phenotypes of N-terminally truncated eso1](assets/domain_segmentation_figures/eso1_tanaka2000_fig7.jpg)

---

### 2. `dfr1` (`SPCC1223.08c`) — 裂殖酵母特有串联融合（FSH1 丝氨酸水解酶 + DHFR）

- **DIT-HAP 分割**：`2` segments (`n_sites = 4`, `sigma_gene = 0.143`, `lambda_dr = 0.392`, `hand_term = N`)
  - Segment 1 (aa `6–82`, `n_sites = 3`, mean DR = `−0.1627`) — 位于 N 端 `PF03959`（丝氨酸水解酶/FSH1 同源区，aa 1–213）
  - Segment 2 (aa `258–258`, `n_sites = 1`, mean DR = `−0.9930`, `z_boundary = 4.96`) — 位于 C 端 `PF00186`（DHFR 催化域，aa 234–410）
- **证据定位**：PomBase 明确将 `dfr1` 标注为 `PBO:0000229` (*tandem fusion protein*) 和 `PBO:0000228` (*domain combination not observed in other organisms*)。目前文献尚未发表针对 *S. pombe* `dfr1` N 端水解酶域缺失的遗传存活实验，**DIT-HAP 提供了该融合蛋白在正常生长条件下的首次直接体内域必需性拆解**。
- **一手文献 / 数据库**：
  1. **Bertani LE, Campbell JL. (1994).** *The isolation and characterization of the gene (dfr1) encoding dihydrofolate reductase (DHFR) in Schizosaccharomyces pombe.* **Gene**, 147(1):131–135.
     - DOI: https://doi.org/10.1016/0378-1119(94)90052-3
     - PMID: [8088538](https://pubmed.ncbi.nlm.nih.gov/8088538/)
  2. **PomBase**: https://www.pombase.org/gene/SPCC1223.08c（`PF03959` aa 1–213, Serine hydrolase domain; `PF00186` aa 234–410, Dihydrofolate reductase domain; `PBO:0000229`; `PBO:0000228`）
- **原文摘录**：
  - *Bertani & Campbell, 1994 (PMID: 8088538, Abstract)*:
    > "The 1.6-kb insert contains a 1.5-kb open reading frame (ORF) with strong sequence similarity to other described DHFR-encoding genes. The similarity, however, is limited to a 678-bp sequence, occupying the 3'-half of the ORF. No similarity to other described DNA sequences or proteins could be found for the 5'-half. Southern and Northern blots indicate that the entire insert is present intact in the Sz. pombe genome and produces a 1.7-kb RNA transcript."
- **核心结构域图版**：
  - **PomBase Protein Features ([`SPCC1223.08c`](https://www.pombase.org/gene_protein_features/SPCC1223.08c))**：由于 Bertani & Campbell (1994, *Gene*) 为非开放获取文献且尚无 *S. pombe* `dfr1` 域截短遗传实验，此处展示 PomBase 权威结构域注释图。可见 N 端 `PFAM FSH1`（`PF03959`, aa `1–213`）与 C 端 `PFAM DHFR_1`（`PF00186`, aa `234–410`，含全部 `BINDING SITES`）界线分明，与 DIT-HAP 检出的 N 端 aa `6–82` 可容忍、C 端 aa `258` 必需高度一致。

    ![PomBase Protein Features: dfr1 / SPCC1223.08c](assets/domain_segmentation_figures/dfr1_pombase_features.png)

---

### 3. `rib2` (`SPCC4G3.16`) — 与芽殖酵母独立演化的串联融合（Rkm5 赖氨酸甲基转移酶 + DRAP/HTPAP 脱氨酶）

- **DIT-HAP 分割**：`2` segments (`n_sites = 5`, `sigma_gene = 0.155`, `lambda_dr = 0.425`, `hand_term = N`)
  - Segment 1 (aa `44–227`, `n_sites = 4`, mean DR = `−0.1371`) — 覆盖 N 端 `PF10294`（赖氨酸甲基转移酶，aa 55–217；芽殖酵母直系同源为 `RKM5 / YLR137W`）
  - Segment 2 (aa `316–316`, `n_sites = 1`, mean DR = `−0.9790`, `z_boundary = 4.85`) — 位于 C 端 `PF00383`（DRAP/HTPAP 脱氨酶，aa 257–360；核黄素合成必需，对应芽殖酵母 `RIB2 / YOL066C`）
- **证据定位**：演化生物学非常漂亮——芽殖酵母的 `RIB2/PUS8` 融合的是假尿苷合酶（`Pus8`）+ DRAP 脱氨酶，且仅限于酵母亚门（Saccharomycetales）；而裂殖酵母 `rib2` 独立融合了另一个完全不同的 N 端酶（`RKM5` 甲基转移酶）。文献同样尚无裂殖酵母 `rib2` N 端域遗传敲除报道，**DIT-HAP 为首次体内证实其 N 端融合域在标准条件下非必需、仅 C 端脱氨酶必需**。
- **一手文献 / 数据库**：
  1. **Behm-Ansmant I, Grosjean H, Massenet S, Motorin Y, Branlant C. (2004).** *Pseudouridylation at Position 32 of Mitochondrial and Cytoplasmic tRNAs Requires Two Distinct Enzymes in Saccharomyces cerevisiae.* **Journal of Biological Chemistry**.
     - DOI: https://doi.org/10.1074/jbc.M409581200
  2. **Webb KJ, Al-Hadid Q, Zurita-Lopez CI, Young BD, Lipson RS, Clarke S. (2011).** *The Ribosomal L1 Protuberance in Yeast Is Methylated on a Lysine Residue Catalyzed by a Seven-β-strand Methyltransferase.* **Journal of Biological Chemistry**.
     - DOI: https://doi.org/10.1074/jbc.M110.200410
  3. **PomBase**: https://www.pombase.org/gene/SPCC4G3.16（Product: `"tandem fusion lysine methyltransferase/HTPAP deaminase"`; `PF10294` aa 55–217; `PF00383` aa 257–360）
- **原文摘录**：
  - *Behm-Ansmant et al., 2004 (DOI: 10.1074/jbc.M409581200, Discussion)*:
    > "This conclusion is reinforced by the observation that the presence of both tRNA:⌿32-synthase and DRAP-deaminase domains in a given protein is restricted to species from the yeast Saccharomycetoı ¨daea subfamily. Genes encoding putative Rib2/Pus8p counterparts were detected in several species of the Saccharomyces genus and in species from the Candida, Eremothecium, and Kluyveromyces genera, but not in yeast species from the Schizoccharomycetoı ¨dae and Pezizomycotinaea subfamilies."
  - *Webb et al., 2011 (DOI: 10.1074/jbc.M110.200410, Discussion)*:
    > "The UniProt identification designation, corresponding protein name if given, and BLAST expect value for each sequence identified are as follows: ... S. cerevisiae (YLR137W/RKM5, Q12367), and S. pombe (diaminohydroxyphosphoribosylamino-pyrimidine deaminase, P87241; expect value, 4 ϫ 10 Ϫ5 ). ... The S. pombe sequence contains a hypothetical pyrimidine deaminase domain in the C-terminal region adjacent to the aligned sequence."
- **核心文献与结构域图版**：
  - **PomBase Protein Features ([`SPCC4G3.16`](https://www.pombase.org/gene_protein_features/SPCC4G3.16))**：直观展示 *S. pombe* `rib2` 独特的双结构域融合——N 端赖氨酸甲基转移酶 `PFAM METHYLTRANSF_16`（`PF10294`, aa `55–217`）与 C 端核黄素合成必需脱氨酶 `PFAM DCMP_CYT_DEAM_1`（`PF00383`, aa `257–360`，含 `ACTIVE SITES`），直接对应 DIT-HAP 中 N 端 aa `44–227` 可容忍、C 端 aa `316` 必需的分割边界。

    ![PomBase Protein Features: rib2 / SPCC4G3.16](assets/domain_segmentation_figures/rib2_pombase_features.png)

  - **Webb et al., 2011 (*JBC*, [PMC3099657](https://pmc.ncbi.nlm.nih.gov/articles/PMC3099657/figure/F8/)) Fig. 8**：芽殖酵母核糖体赖氨酸甲基转移酶 `Rkm5 (YLR137W)` 与真菌同源物的多序列比对，证实 *S. pombe* `rib2`（`P87241`）的 N 端区域完整保留了 Class I 甲基转移酶的特征基序（Motif I、Motif Post I、Motif II），而 C 端则串联融合了嘧啶脱氨酶结构域（注：Behm-Ansmant et al. 2004 文献已同步保存至 Zotero，其 *JBC* 网页原图受站点验证限制未直接抓取）。

    ![Webb et al. 2011 Fig. 8: RKM5 homolog alignment including S. pombe Rib2](assets/domain_segmentation_figures/rib2_webb2011_fig8.jpg)

---

### 4. `tad2` (`SPBC16D10.10`) — 失活激酶样 N 端融合域（重要提醒：体外 vs. 体内表型差异）

- **DIT-HAP 分割**：`2` segments (`n_sites = 5`, `sigma_gene = 0.194`, `lambda_dr = 0.410`, `hand_term = N`, `is_multi_site_clean = True`)
  - Segment 1 (aa `33–167`, `n_sites = 3`, mean DR = `−0.1157`) — 位于 N 端失活激酶样域（`PF00485`, Met1–Thr202）
  - Segment 2 (aa `252–327`, `n_sites = 2`, mean DR = `−0.7408`, `z_boundary = 3.00`) — 位于 C 端 tRNA A34 脱氨酶催化域（`PF00383`, Thr212–Gln360）
- **关键科学细节（必须如实报告）**：
  - **支持点**：Liu et al. (2021) 解析了 N-SpTad2 晶体结构，证明它缺乏尿苷激酶/泛酸激酶的关键催化残基（无激酶活性），且 EMSA 显示它不直接结合 tRNA 或 ssDNA；这与芽殖酵母 `ScTad2` 不同（`ScTad2` 没有这个 N 端融合域）。
  - **反直觉差异（重要 Caveat）**：**同一篇论文的体外生化实验发现，在大肠杆菌共表达体系中删除 N-SpTad2 后，SpTad2-CD/Tad3 异二聚体体外几乎丧失了 tRNA 脱氨酶活性**，且加入纯化的 N-SpTad2 也无法补回。这与我们 DIT-HAP 中 N 端 3 个独立插入位点均良好存活（mean DR `−0.12`）形成有趣对照——可能原因包括：(a) 体内微量残余活性或内源伴侣蛋白足以维持存活；(b) 体内 N 端插入可能仍产生部分截短片段或通过下游 Met 重起始而稳定折叠；(c) 体外重组纯化条件放大了对 N 端溶解/稳定性的依赖。写作时切勿简单宣称“文献已证实 N-SpTad2 完全非必需”。
- **一手文献 / 数据库**：
  1. **Liu X, Zhou J, Ge R, Xie W. (2021).** *Functional and structural investigation of N-terminal domain of the SpTad2/3 heterodimeric tRNA deaminase.* **Computational and Structural Biotechnology Journal**, 19:3384–3393.
     - PMID: [34194665](https://pubmed.ncbi.nlm.nih.gov/34194665/) | PMCID: [PMC8217354](https://pmc.ncbi.nlm.nih.gov/articles/PMC8217354/)
  2. **Tsutsumi S, Sugiura R, Ma Y, et al. (2007).** *Journal of Biological Chemistry*, 282:33459.
     - PMID: [17875641](https://pubmed.ncbi.nlm.nih.gov/17875641/)
  3. **PomBase**: https://www.pombase.org/gene/SPBC16D10.10
- **原文摘录**：
  - *Liu et al., 2021 (PMC8217354, Sequence homology with kinases)*:
    > "However, close inspection of the sequence alignments with the two kinases indicated that several important residues for the kinase functions are missing. Namely, crucial residues His117, Arg166, Arg169, Arg176, and Gln184 in the human uridine-cytidine kinase 2 [17] and Asp45, Tyr55, Thr103, and Lys303 in Escherichia coli pantothenate kinase do not exist [18]. Instead, they are replaced by residues that are unlikely to play catalytic roles (Fig. 1A-B)."
  - *Liu et al., 2021 (PMC8217354, Structure of N-SpTad2)*:
    > "However, EMSA immediately excluded the possibility for N-SpTad2 as a tRNA-binder. When present at two-fold excess, N-SpTad2 barely generated any supershift, while the fulllength SpTad2/3 showed reasonable binding (Fig. 3E). Consequently, we speculate that N-SpTad2 barely contributes to tRNA deamination, the intrinsic function of the deaminase. We subsequently created the SpTad2-CD/Tad3 truncation mutant (the deletion of N-SpTad2 from the holoenzyme), and conducted the deamination assays. ... In contrast, removal of the N-terminal domain resulted great loss in activity, and the cleaved tRNA product was hardly observed. Additionally, the complementation of the truncated enzyme with purified N-SpTad2 were unsuccessful in salvaging the activity (Fig. 3F)."
  - *Liu et al., 2021 (PMC8217354, Conclusions)*:
    > "Due to the missing of some key residues, N-SpTad2 did not display the kinase activities. While EMSA assays indicated that this domain was unlikely to bind tRNA or ssDNA, the loss of N-SpTad2 from the heterodimer eliminated the tRNA deamination capability of the holoenzyme, suggesting that N-SpTad2 may still mediate important protein-protein interactions in the deamination process."
- **核心文献图版**：
  - **Liu et al., 2021 (*Comput Struct Biotechnol J*, [PMC8217354](https://pmc.ncbi.nlm.nih.gov/articles/PMC8217354/figure/f0005/)) Fig. 1**：N-SpTad2 与大肠杆菌/人源尿苷-胞苷激酶（A）及泛酸激酶（B）的序列比对。蓝色箭头标注的底物结合与激酶催化关键残基在 N-SpTad2 中均已丢失或替换，从进化与序列层面解释其为何成为失活激酶样融合域。

    ![Liu et al. 2021 Fig. 1: Sequence alignment of N-SpTad2 with UCK and PanK](assets/domain_segmentation_figures/tad2_liu2021_fig1.jpg)

  - **Liu et al., 2021 (*Comput Struct Biotechnol J*, [PMC8217354](https://pmc.ncbi.nlm.nih.gov/articles/PMC8217354/figure/f0015/)) Fig. 3**：N-SpTad2 晶体结构（A–D）及关键体外生化实验。**Panel E**（EMSA）表明 N-SpTad2 自身不结合 tRNA；**Panel F**（体外 tRNA 脱氨活性检测）显示缺失 N 端结构域的重组异二聚体 `SpTad3CD` 几乎丧失体外切割产物且反式补加 N-SpTad2 无法挽救——这与 DIT-HAP 体内 N 端 3 个插入位点均可耐受（mean DR `−0.12`）形成值得深入讨论的“体外 vs. 体内”对照。

    ![Liu et al. 2021 Fig. 3: Structure, EMSA, and in vitro deamination assay of N-SpTad2](assets/domain_segmentation_figures/tad2_liu2021_fig3.jpg)

---

### 5. `met9` (`SPAC56F8.10`) — N 端催化域必需 vs. C 端 SAM 变构调控域可容忍

- **DIT-HAP 分割**：`2` segments (`n_sites = 7`, `sigma_gene = 0.147`, `lambda_dr = 0.299`, `hand_term = C`, `is_multi_site_clean = True`)
  - Segment 1 (aa `117–285`, `n_sites = 4`, mean DR = `−0.5859`) — 位于 N 端催化域 `PF02219`（aa 13–292）
  - Segment 2 (aa `480–591`, `n_sites = 3`, mean DR = `−0.0517`, `z_boundary = 4.60`) — 位于 C 端 SAM 结合变构调控域 `PF21895`（aa 313–590）
- **证据定位**：真核生物 MTHFR（裂殖酵母 `met9`, 芽殖酵母 `MET13`, 人类 `MTHFR`）呈高度保守的双结构域结构：原核 `MetF` 仅含 N 端催化域，而真核额外演化出 C 端 SAM（AdoMet）变构抑制调控域。人源 MTHFR 截去整个 C 端（仅保留 aa 1–349）仍保留催化活性并可回补芽殖酵母 `met11Δ` 蛋氨酸营养缺陷型。注意 `met9` 是裂殖酵母中占 80–85% 活性的主 MTHFR 基因（另一个旁系同源 `met11` 仅占 15–20%）。
- **一手文献 / 数据库**：
  1. **Naula N, Walther C, Baumann D, Schweingruber ME. (2002).** *Two non-complementing genes encoding enzymatically active methylenetetrahydrofolate reductases control methionine requirement in fission yeast Schizosaccharomyces pombe.* **Yeast**, 19(10):841–848.
     - DOI: https://doi.org/10.1002/yea.877 | PMID: [12112238](https://pubmed.ncbi.nlm.nih.gov/12112238/)
  2. **Shan X, Wang L, Hoffmaster R, Kruger WD. (1999).** *Functional Characterization of Human Methylenetetrahydrofolate Reductase in Saccharomyces cerevisiae.* **Journal of Biological Chemistry**, 274(46):32613–32618.
     - DOI: https://doi.org/10.1074/jbc.274.46.32613 | PMID: [10551815](https://pubmed.ncbi.nlm.nih.gov/10551815/)
  3. **Roje S, Wang H, McNeil S, et al. (1999).** *Isolation, Characterization, and Functional Expression of cDNAs Encoding NADH-dependent Methylenetetrahydrofolate Reductase from Higher Plants.* **Journal of Biological Chemistry**, 274(51):36089–36096.
     - DOI: https://doi.org/10.1074/jbc.274.51.36089
  4. **Bhatia M, Thakur J, Suyal S, et al. (2020).** *Allosteric inhibition of MTHFR prevents futile SAM cycling and maintains nucleotide pools in one-carbon metabolism.* **Journal of Biological Chemistry**.
     - DOI: https://doi.org/10.1074/jbc.RA120.015129
  5. **PomBase**: https://www.pombase.org/gene/SPAC56F8.10（`PF02219` aa 13–292; `PF21895` aa 313–590）
- **原文摘录**：
  - *Naula et al., 2002 (PMID: 12112238, Abstract)*:
    > "In vitro measurements of enzymatic activities showed that the met11-encoded enzyme was responsible for only 15-20% of the total methylenetetrahydrofolate reductase activity. ... The in vitro and in vivo data thus indicated that met9 was the major expressed gene."
  - *Shan et al., 1999 (DOI: 10.1074/jbc.274.46.32613, Abstract)*:
    > "To understand the domain structure of human MTHFR, we have truncated the C terminus (50%) of the protein and demonstrated that expressing an N-terminal human MTHFR in met11 − yeast cells rescues the growth phenotype, indicating that this region contains the catalytic domain of the enzyme. However, the truncation leads to the reduced protein levels, suggesting that the C terminus may be important for protein stabilization."
  - *Roje et al., 1999 (DOI: 10.1074/jbc.274.51.36089)*:
    > "Two domains have been identified in mammalian MTHFR polypeptides. The NH 2 -terminal catalytic domain (about 40 kDa) shows 30% sequence identity to E. coli MetF and, like MetF, contains FAD as a noncovalently bound prosthetic group (2). The COOH-terminal domain contains the AdoMet binding site; [methyl- 3 H]AdoMet photoaffinity labeling located this site about 50 residues from the junction between the domains (2,3). Yeast and other eukaryotic MTHFRs have a two-domain structure similar to the mammalian enzyme (5,6)."
- **核心文献与结构域图版**：
  - **PomBase Protein Features ([`SPAC56F8.10`](https://www.pombase.org/gene_protein_features/SPAC56F8.10))**：*S. pombe* `met9` 的双结构域布局——N 端催化域 `PFAM MTHFR`（`PF02219`, aa `13–292`，集中了全部 `ACTIVE SITES` 与 `BINDING SITES`）vs. C 端变构调控域 `PFAM MTHFR_C`（`PF21895`, aa `313–590`），与 DIT-HAP 分割（N 端 aa `117–285` 耗竭、C 端 aa `480–591` 可容忍）精确对应。

    ![PomBase Protein Features: met9 / SPAC56F8.10](assets/domain_segmentation_figures/met9_pombase_features.png)

  - **Bhatia et al., 2020 (*JBC*, [PMC7681022](https://pmc.ncbi.nlm.nih.gov/articles/PMC7681022/figure/F2/)) Fig. 2C–E**：酵母 MTHFR（`Met13p`, 600 aa，与 *S. pombe* `met9` 603 aa 高度保守）双结构域示意图（**C**：N 端催化域 aa 1–297、Linker、C 端 SAM 变构调控域 aa 330–600 含 CR1–CR3），以及 C 端调控域位点突变后的酵母生长点板（**D**：突变株在各含硫培养基中仍良好存活）与酶活检测（**E**：`E422A`/`M2` 丧失 `+SAM` 变构抑制但维持催化活性）。（注：Shan et al. 1999 文献已保存至 Zotero，其早期 *JBC* 网页图源受站点人机验证限制，故此处选用开放获取的 Bhatia et al. 2020 图版搭配 PomBase 结构域图展示。）

    ![Bhatia et al. 2020 Fig. 2C-E: Yeast MTHFR catalytic vs C-terminal SAM regulatory domain](assets/domain_segmentation_figures/met9_bhatia2020_fig2_cde.jpg)

---

### 6. `cdc12` (`SPAC1F5.04c`) — 经典“三段式”：N 端与 C 端冗余可耐受，中部催化 FH1–FH2 严格必需

- **DIT-HAP 分割**：`3` segments (`n_sites = 12`, `sigma_gene = 0.148`, `lambda_dr = 0.309`, `hand_term = N+C`, `is_multi_site_clean = True`)
  - Segment 1 (aa `249–920`, `n_sites = 5`, mean DR = `−0.1655`) — N 端区域
  - Segment 2 (aa `1124–1356`, `n_sites = 4`, mean DR = `−0.9467`, `z_boundary = 7.88`) — 中部核心 FH2 催化域
  - Segment 3 (aa `1529–1811`, `n_sites = 3`, mean DR = `−0.2398`, `z_boundary = 3.64`) — C 端区域
- **一手文献**：
  1. **Yonetani A, Lustig RJ, Moseley JB, Takeda T, Goode BL, Chang F. (2008).** *Regulation and Targeting of the Fission Yeast Formin cdc12p in Cytokinesis.* **Molecular Biology of the Cell**, 19(5):2208–2219.
     - DOI: https://doi.org/10.1091/mbc.E07-07-0731
     - PMID: [18305104](https://pubmed.ncbi.nlm.nih.gov/18305104/) | PMCID: [PMC2366869](https://pmc.ncbi.nlm.nih.gov/articles/PMC2366869/)
  2. **Saito Y, Ren L, Berro J. (2025).** *PMCID:* [PMC12132495](https://pmc.ncbi.nlm.nih.gov/articles/PMC12132495/)
  3. **Willet AH, McDonald NA, Bohnert KA, et al. (2015).** *PMCID:* [PMC4332253](https://pmc.ncbi.nlm.nih.gov/articles/PMC4332253/)
  4. **Willet AH, Bohnert KA, Gould KL. (2018).** *PMCID:* [PMC6003227](https://pmc.ncbi.nlm.nih.gov/articles/PMC6003227/)
- **原文摘录**：
  - *Yonetani et al., 2008 (PMC2366869, Results)*:
    > "No single region outside the FH1-FH2 domain was strictly required for cdc12p function. Deletions of other single domains did not abolish cdc12 function, as these alleles could still drive actin ring assembly and sustain cell viability ( Figure 1 and Figure S1 and S2). Truncated cdc12 mutant proteins lacking the entire N-terminal region of cdc12p upstream of the FH1-FH2 domain (FH1FH2-C) or mutant proteins bearing large deletions spanning the C-terminus (ΔC1 and ΔC2) were functional. Thus, for rescue, portions of either the N- or C-terminal regions were needed in addition to the catalytic FH1-FH2 domains."
- **核心文献图版**：
  - **Yonetani et al., 2008 (*Mol Biol Cell*, [PMC2366869](https://pmc.ncbi.nlm.nih.gov/articles/PMC2366869/figure/F1/)) Fig. 1**：*S. pombe* `cdc12p`（1841 aa）系统性结构域缺失/截短图谱（A–B）及对 `cdc12-112` 与 `cdc12Δ` 的遗传回补结果（C）。单独破坏 FH1 profilin 结合位点（`ΔPBD`）或 FH2 核心催化位点（`FH2A`）完全致死（`−`），而单独缺失 N 端各区域（`ΔN`, `ΔFH3`, `ΔM` 乃至整个 N 端 `FH1-FH2-C`）或 C 端大片段（`ΔC1`, `ΔC2`）均能回补存活（`+`），与 DIT-HAP 的三段式分割（N 端 `249–920` 可耐受 | 中部 FH2 `1124–1356` 严格必需 | C 端 `1529–1811` 可耐受）一一对应。

    ![Yonetani et al. 2008 Fig. 1: cdc12 domain deletion constructs and rescue summary](assets/domain_segmentation_figures/cdc12_yonetani2008_fig1.jpg)

---

### 7. `cdc15` (`SPAC20G8.05c`) — F-BAR 与 IDR 必需，C 端 SH3 与 `Imp2` SH3 冗余可缺失

- **DIT-HAP 分割**：`2` segments (`n_sites = 9`, `sigma_gene = 0.153`, `lambda_dr = 0.338`, `hand_term = NaN`, `FYPOviability = depends_on_conditions`)
  - Segment 1 (aa `20–446`, `n_sites = 7`, mean DR = `−0.8836`) — N 端 F-BAR 膜结合/寡聚域及相邻区域
  - Segment 2 (aa `871–909`, `n_sites = 2`, mean DR = `−0.3110`, `z_boundary = 4.44`) — C 端 SH3 结构域（注：aa 871 存在正反链差异，F DR = `−0.435` vs. R DR = `−0.043`）
- **一手文献**：
  1. **Roberts-Galbraith RH, Chen JS, Wang J, Gould KL. (2009).** *The SH3 domains of two PCH family members cooperate in assembly of the Schizosaccharomyces pombe contractile ring.* **Journal of Cell Biology**, 184(1):113–127.
     - PMID: [19139265](https://pubmed.ncbi.nlm.nih.gov/19139265/) | PMCID: [PMC2615086](https://pmc.ncbi.nlm.nih.gov/articles/PMC2615086/)
  2. **Ren L, Willet AH, Roberts-Galbraith RH, McDonald NA, Feoktistova A, Chen JS, Huang H, Guillen R, Boone C, Sidhu SS, Beckley JR, Gould KL. (2015).** *The Cdc15 and Imp2 SH3 domains cooperatively scaffold a network of proteins that redundantly ensure efficient cell division in fission yeast.* **Molecular Biology of the Cell**.
     - PMCID: [PMC4294673](https://pmc.ncbi.nlm.nih.gov/articles/PMC4294673/)
  3. **Bhattacharjee R, et al. (2023).** *PMCID:* [PMC9904764](https://pmc.ncbi.nlm.nih.gov/articles/PMC9904764/)
  4. **Turner M, et al. (2025).** *PMCID:* [PMC11923602](https://pmc.ncbi.nlm.nih.gov/articles/PMC11923602/)
- **原文摘录**：
  - *Ren et al., 2015 (PMC4294673, Introduction)*:
    > "Although Cdc15 is essential for cytokinesis (Nurse et al., 1976;Fankhauser et al., 1995), its C-terminal SH3 domain is dispensable,"
  - *Roberts-Galbraith et al., 2009 (PMC2615086, Results)*:
    > "We also exposed a functional redundancy between the SH3 domains of Cdc15 and the PCH family member Imp2 in recruitment of contractile ring components and an additional cooperation between proteins such as Fic1 and Pxl1 recruited by these SH3 domains. The shared function of the Cdc15 and Imp2 SH3 domains is essential for cytokinesis."
    > "Based on this hypothesis, we tested whether the cdc15 Δ SH3 and imp2 Δ SH3 truncations were synthetically lethal and did not recover any double mutants at any tested temperature ( Fig. 7 A and Fig. S1 E), and double mutants died before the fi rst cell division ( Fig. 7 B )."
  - *Bhattacharjee et al., 2023 / Turner et al., 2025 (PMC9904764 / PMC11923602)*:
    > "Between the F-BAR and SH3 domains lies a predicted intrinsically disordered region (IDR) essential for Cdc15 function (Mangione et al., 2019)."
- **核心文献图版**：
  - **Turner et al., 2025 (*microPublication Biology*, [PMC11923602](https://pmc.ncbi.nlm.nih.gov/articles/PMC11923602/figure/f1/)) Fig. 1A**：Cdc15 等比例结构域图（N 端 `F-BAR` aa `19–312`、中部必需 `IDR` aa `312–854`、C 端 `SH3` aa `854–927`）及经典致死温敏（ts）突变位点汇总，可见所有关键致死/温敏突变均落在 N 端 F-BAR 与相邻 IDR 区域（aa `50–430`），高度吻合 DIT-HAP 的耗竭段（aa `20–446`, mean DR `−0.88`）。

    ![Turner et al. 2025 Fig. 1A: Cdc15 domain schematic and ts mutant alleles](assets/domain_segmentation_figures/cdc15_turner2025_fig1a.jpg)

  - **Roberts-Galbraith et al., 2009 (*J Cell Biol*, [PMC2615086](https://pmc.ncbi.nlm.nih.gov/articles/PMC2615086/figure/fig7/)) Fig. 7**：`cdc15ΔSH3 × imp2ΔSH3` 四分体分析与孢子萌发实验。**Panel A–B** 显示单缺失 `cdc15ΔSH3` 可正常回收并形成菌落（`44/49`），仅当同时缺失旁系同源物 `Imp2` 的 SH3 结构域时才出现合成致死（`0/51`）及分裂环崩解（**Panel C–D**），直接揭示了 DIT-HAP 单基因插入筛选中 C 端 SH3 域（aa `871–909`）可耐受的遗传冗余机制。

    ![Roberts-Galbraith et al. 2009 Fig. 7: Synthetic lethality of cdc15ΔSH3 and imp2ΔSH3](assets/domain_segmentation_figures/cdc15_roberts_galbraith2009_fig7.jpg)

---

### 8. `ppc89` (`SPAC4H3.11c`) — SPB 核心支架：Sid4 结合 α-螺旋 6–7 必需，极端 C 端 α-螺旋 8–9 可截短存活

- **DIT-HAP 分割**：`2` segments (`n_sites = 7`, `sigma_gene = 0.314`, `lambda_dr = 0.604`, `hand_term = N+C`, `tolerant_region = C_term`, `FYPOviability = inviable`)
  - Segment 1 (aa `5–655`, `n_sites = 5`, mean DR = `−0.8441`) — 覆盖 N 端核心（结合 Pcp1）至 C 端近侧的 Sid4 锚定域（预测 α-helices 6–7, aa `545–687`；注：最 N 端 aa `5` 位点为中等耗竭 mean DR `−0.478`，被人工注释标为 `Less essential`）
  - Segment 2 (aa `712–752`, `n_sites = 2`, mean DR = `+0.0025`, `z_boundary = 3.23`, `max|Δ| = 0.85`) — 精准落于最 C 端预测 α-helices 8–9（aa `708–783`；aa `712` mean DR `−0.024`，aa `752` mean DR `+0.029`）
- **证据定位**：**边界精确到单个结构域的裂殖酵母直接截短金标准**。Hanna et al. (2025) 证明 Ppc89 通过预测 α-helices 6–7（如 `ppc89-3` 的 `V654A`/`C676R`）直接结合 Sid4 以锚定必需的 SIN 信号通路；而将内源 `ppc89` 在 **aa 707 之后截短**（`ppc89(1–707)`，精准去除 α-helices 8–9）后，菌株在 25–32°C 正常存活且正常招募 Sid4 与 Mto1，仅在 36°C 高温下表现出温敏致死、SPB 碎片化与偏心隔膜表型——与 DIT-HAP 在 30°C 条件下 aa `655` 强烈耗竭（DR `−0.85`）、aa `712–752` 完全可容忍（DR `+0.0025`）无缝吻合。
- **一手文献 / 数据库**：
  1. **Hanna SM, Tavafoghi B, Chen JS, Howard I, Ren L, Willet AH, Gould KL. (2025).** *New mutations in the core Schizosaccharomyces pombe spindle pole body scaffold Ppc89 reveal separable functions in regulating cell division.* **G3 (Bethesda)**, 15(1):jkae249.
     - DOI: https://doi.org/10.1093/g3journal/jkae249
     - PMID: [39471327](https://pubmed.ncbi.nlm.nih.gov/39471327/) | PMCID: [PMC11708228](https://pmc.ncbi.nlm.nih.gov/articles/PMC11708228/)
  2. **Rosenberg JA, Tomlin GC, McDonald WH, Snydsman BE, Muller EG, Yates JR 3rd, Gould KL. (2006).** *Ppc89 links multiple proteins, including the septation initiation network, to the core of the fission yeast spindle-pole body.* **Molecular Biology of the Cell**, 17(9):3793–3805.
     - DOI: https://doi.org/10.1091/mbc.e06-01-0039
     - PMID: [16775007](https://pubmed.ncbi.nlm.nih.gov/16775007/) | PMCID: [PMC1593159](https://pmc.ncbi.nlm.nih.gov/articles/PMC1593159/)
  3. **PomBase**: https://www.pombase.org/gene/SPAC4H3.11c
- **原文摘录**：
  - *Hanna et al., 2025 (PMC11708228, Introduction)*:
    > "Additionally, we found that Ppc89 could be truncated of its most C-terminal predicted α-helices (numbers 8 and 9) without loss of Sid4 or complete loss of viability. However, loss of α-helices 8 and 9 led to temperature-dependent growth, the accumulation of fragmented Ppc89 foci during mitosis, and the appearance of uninucleate cells with an off-center septum due to the formation and constriction of a second cytokinetic ring in 1 daughter cell soon after its birth."
  - *Hanna et al., 2025 (PMC11708228, Results — Ppc89 C-terminal residues are dispensable for viability and Sid4 interaction)*:
    > "To verify that predicted Ppc89 α-helices 8 and 9 are not required to support Sid4 interaction, we generated a C-terminal truncation mutant by introducing sequences encoding mNG or Myc13 after the codon specifying amino acid 707 at the endogenous ppc89 locus (Fig. 3a). An immunoblot confirmed that the insertion of sequences after residue 707 resulted in a truncated protein (Fig. 3b). ppc89(1–707)-mNG cells were viable but ts (Fig. 3c). Both Ppc89(1–707)-mNG and Sid4-RFP localized to the SPB with comparable intensity to wildtype at both 25°C and 36°C (Fig. 3d and e). Thus, Ppc89 α-helices 8 and 9 are not necessary for the Ppc89–Sid4 interaction."
- **核心文献图版**：
  - **Hanna et al., 2025 (*G3*, [PMC11708228](https://pmc.ncbi.nlm.nih.gov/articles/PMC11708228/figure/jkae249-F1/)) Fig. 1a–b**：Ppc89 温敏致死等位基因（`ppc89-2`, `ppc89-3`, `ppc89-4`）的突变分布图与点板验证。`ppc89-2/3` 的致死突变密集落在 α-helices 6–7（如 `V654A`, `E659G`, `C676R`），与 DIT-HAP 耗竭段的末端位点 aa `655` 精确重合。

    ![Hanna et al. 2025 Fig. 1a-b: Ppc89 ts mutant alleles in C-terminal helices 6-7](assets/domain_segmentation_figures/ppc89_hanna2025_fig1ab.jpg)

  - **Hanna et al., 2025 (*G3*, [PMC11708228](https://pmc.ncbi.nlm.nih.gov/articles/PMC11708228/figure/jkae249-F3/)) Fig. 3**：内源 C 端截短体 `ppc89(1–707)`（去除 α-helices 8–9）的构造（a）、Western blot 验证（b）、梯度稀释生长测试（c：在 25°C、29°C、32°C 下均接近野生型生长，仅 36°C 温敏）及 Sid4-RFP 定位定量（d–e：与野生型无差异），直接验证 DIT-HAP 中 C 端 aa `712–752`（mean DR `+0.0025`）的可容忍性。

    ![Hanna et al. 2025 Fig. 3: Ppc89(1-707) truncation deleting helices 8-9 is viable at 25-32C and recruits Sid4](assets/domain_segmentation_figures/ppc89_hanna2025_fig3.jpg)

---

### 9. `sog2` / `lrp1` (`SPBC887.09c`) — MOR 信号网络支架：N 端 LRR 与极端 C 端可耐受，中部 Nak1 结合基序必需（亚阈值人工注释案例）

- **DIT-HAP 位点分布（口径说明）**：`n_sites = 5`（10 insertions，全长 886 aa，`FYPOviability = inviable`）。该基因被人工注释表 `domain_hand_regions.tsv` 标为 `hand_term = N+C`（可容忍区间 `1–149 | 854–886`），但因有效插入位点仅 5 个且呈“两端可耐受、中部耗竭”的 V 型曲线，导致逐点差分噪声估计偏高，**未通过无偏 TGUH 全局分割阈值进入 `domain_summary.tsv`**，作为“低位点密度但有裂殖酵母直接缺失证明的补充案例”单独列明：
  - **N 端区**（覆盖 `PF23598` LRR 重复 aa `71–152`）：aa `18`（mean DR `−0.160`）、aa `149`（mean DR `+0.048`）——完全可耐受
  - **中部 `PF10428` SOG2 核心域**（aa `505–812`，含 Nak1 结合基序 aa `550–600`）：aa `442`（mean DR `−0.512`）、**aa `596`（mean DR `−1.013`）**——强烈耗竭
  - **极端 C 端尾**（位于 `PF10428` 末端 aa `812` 之后）：aa `854`（mean DR `−0.102`）——可耐受
- **证据定位**：Kume et al. (2013) 在裂殖酵母中直接构建了两个缺失等位基因：近全长缺失 `lrp1Δ2`（删除 aa `32–803`）**致死**，而删除几乎整个 N 端半段（含 LRR2–4）的 `lrp1Δ1`（删除 aa `95–484`）在 25°C 与 36°C 均**可存活**（仅约半数细胞呈圆/柠檬形形态缺陷）；酵母双杂交进一步证明 N 端 LRR 对结合 MOR 上游激酶 Nak1 非必需，真正结合 Nak1 的关键区段为 C 端半段仅 **50 个氨基酸（aa `550–600`）**——DIT-HAP 最强耗竭位点 **aa `596`（DR `−1.013`）** 恰好落在该 50-aa 核心基序内部！
- **一手文献 / 数据库**：
  1. **Kume K, Kubota S, Koyano T, Kanai M, Mizunuma M, Toda T, Hirata D. (2013).** *Fission yeast leucine-rich repeat protein Lrp1 is essential for cell morphogenesis as a component of the morphogenesis Orb6 network (MOR).* **Bioscience, Biotechnology, and Biochemistry**, 77(5):1086–1091.
     - DOI: https://doi.org/10.1271/bbb.130064 | PMID: [23649273](https://pubmed.ncbi.nlm.nih.gov/23649273/)
  2. **Gupta S, Mana-Capelli S, McLean JR, Chen CT, Ray S, Gould KL, McCollum D. (2013).** *Identification of SIN pathway targets reveals mechanisms of crosstalk between NDR kinase pathways.* **Current Biology**, 23(4):333–338.
     - DOI: https://doi.org/10.1016/j.cub.2013.01.014 | PMID: [23394829](https://pubmed.ncbi.nlm.nih.gov/23394829/) | PMCID: [PMC3580008](https://pmc.ncbi.nlm.nih.gov/articles/PMC3580008/)
  3. **PomBase**: https://www.pombase.org/gene/SPBC887.09c（`PF23598` LRR domain aa 71–152; `PF10428` RAM signalling pathway SOG2 domain aa 505–633 & 638–812）
- **原文摘录**：
  - *Kume et al., 2013 (DOI: 10.1271/bbb.130064, Results)*:
    > "To investigate whether the lrp1+ gene is essential for cell growth, we deleted almost the whole region (from 32 to 803 amino acids) of one copy of the lrp1+ gene in diploid cells by the one-step gene disruption method using the ura4+ gene as selection marker (Fig. 2A, lrp1Δ2). In tetrad analysis of the resulting Ura+ diploid cells, 2 viable and 2 non-viable spores were obtained, and the viable spores produced Ura− colonies with an intact lrp1+ gene, indicating that the lrp1+ gene is indispensable for cell growth."
    > "To investigate further the role of Lrp1 in cell morphogenesis, we constructed lrp1Δ1 mutant cells in which the N-terminal half (from 95 to 484 amino acids) of the lrp1+ gene was deleted (Fig. 2A, lrp1Δ1). At 25°C, the lrp1Δ1 mutant cells showed apparently normal cell growth (Fig. 2B), but about 50% of them exhibited an abnormal cell shape, being lemon-shaped or round (Fig. 2C, 0 h, gray or black respectively). The lrp1Δ1 mutant cells grew at 36°C (Fig. 2B)"
    > "The C-terminal half of Lrp1, but not the N-terminal half containing leucine-rich repeats, interacted with Nak1 (Fig. 4B). We found that at least 50 amino acids (550–600) of Lrp1 were required for interaction with Nak1 (Fig. 4B, red region)."
  - *Kume et al., 2013 (DOI: 10.1271/bbb.130064, Discussion)*:
    > "The leucine-rich repeats of Lrp1 were dispensable in the interaction of Lrp1 with Nak1 (Fig. 4B), suggesting that Lrp1 interacted with other protein(s) in addition to Nak1. ... The lrp1Δ2 mutant was lethal, but the lrp1Δ1 mutant was viable (Fig. 2A)."
- **核心文献与结构域图版**：
  - **Kume et al., 2013 (*Biosci Biotechnol Biochem*, [DOI: 10.1271/bbb.130064](https://doi.org/10.1271/bbb.130064)) Fig. 2**：`lrp1`/`sog2` 区域缺失表型验证。**A** 示近全长缺失 `lrp1Δ2`（Δ32–803）致死，而删除 N 端半段（Δ95–484，含 LRR2–4）的 `lrp1Δ1` 存活；**B** 示 `lrp1Δ1` 在 25°C 和 36°C 均正常生长（区别于其他 MOR 温敏致死突变株），直接呼应 DIT-HAP 中 N 端 aa `18`/`149` 插入可耐受。

    ![Kume et al. 2013 Fig. 2: N-terminal deletion lrp1Δ1 is viable whereas near-full deletion lrp1Δ2 is lethal](assets/domain_segmentation_figures/sog2_kume2013_fig2.jpg)

  - **Kume et al., 2013 (*Biosci Biotechnol Biochem*, [DOI: 10.1271/bbb.130064](https://doi.org/10.1271/bbb.130064)) Fig. 4B–C**：酵母双杂交精确定位 Lrp1/Sog2 与 Nak1 激酶的相互作用界面为 C 端半段 aa `550–600`（红色区段），N 端 LRR 区域完全非必需；DIT-HAP 在 `sog2` 中唯一完全耗竭的位点 aa `596`（mean DR `−1.013`）正位于该 Nak1 结合基序内。

    ![Kume et al. 2013 Fig. 4B-C: Mapping of Nak1-binding region to aa 550-600 of Lrp1/Sog2](assets/domain_segmentation_figures/sog2_kume2013_fig4bc.jpg)

  - **PomBase Protein Features ([`SPBC887.09c`](https://www.pombase.org/gene_protein_features/SPBC887.09c))**：汇总展示了 `sog2` 的 Pfam 结构域（`PFAM LRR_14` aa `71–152` vs. `PFAM SOG2` aa `505–812`）与文献部分缺失（`PARTIAL DELETIONS`）轨道，可直观看出末端 aa `812` 之后的极端 C 端尾（含 DIT-HAP 可容忍位点 aa `854`）位于 `PFAM SOG2` 核心域之外。

    ![PomBase Protein Features: sog2 / SPBC887.09c](assets/domain_segmentation_figures/sog2_pombase_features.png)

---

### 10. `nup189` (`SPAC1486.05`) — 自剪切核孔蛋白前体（Nup98–Nup96）：双亚基均必需，DIT-HAP 精准界定 `PF12110` 下游极端 C 端尾可耐受

- **DIT-HAP 分割**：`2` segments (`n_sites = 10`, `sigma_gene = 0.223`, `lambda_dr = 0.460`, `hand_term = C`, `hand_agrees = yes`, `FYPOviability = inviable`)
  - Segment 1 (aa `603–1569`, `n_sites = 8`, mean DR = `−0.8763`) — 跨越 Nup98 C 端自剪切域（`PF04096`, aa `823–968`, `HFS` 剪切位点 aa `963–965`）及 Nup96 核心结构域（含 `PF12110`, aa `1361–1655`）；注：N 端 FG 重复区（aa `1–602`）无插入覆盖（`n_gap_aa = 602`）
  - Segment 2 (aa `1664–1774`, `n_sites = 2`, mean DR = `−0.0132`, `z_boundary = 4.66`, `max|Δ| = 0.86`) — 恰好位于 `PF12110`（NUP96 C-terminal domain, aa `1361–1655`）下游仅 9 个残基之外，覆盖 Nup96 极端 C 端尾巴（aa `1664–1807`；aa `1664` mean DR `+0.010`，aa `1774` mean DR `−0.037`）
- **关键科学界定（避免误读文献）**：
  - `nup189+` 以单一 ORF 编码两个核心核孔蛋白：**Nup98**（`spNup189n`, aa `1–963`）与 **Nup96**（`spNup189c`, aa `964–1807`），经 `HFS`（aa `963–965`）自剪切分离。
  - **文献已证明的结论**：Asakawa et al. (2014, *Nucleus*) 明确证明 **Nup98 与 Nup96 两者各自均严格必需**（`nup189Δ` 需同时表达两个亚基才能回补存活）；Asakawa et al. (2015, *FEBS Open Bio*) 证明的是**自剪切事件本身（`S965A` 不可剪切的 Nup98–Nup96 融合分子）及可变剪接在常规培养条件下非必需**，而非 Nup96 结构域整体非必需。
  - **DIT-HAP 的增量发现**：DIT-HAP 在 Nup98（aa `603–926`）和 Nup96 主体（aa `989–1569`）全部呈现强耗竭，与“两亚基均必需”完全一致；同时进一步在体内将 Nup96 的必需区域边界精确收敛到 **`PF12110` 末端（aa `1655`）**，揭示其下游最后 ~143 aa 的无注释极端 C 端尾（aa `1664–1807`）在正常生长条件下完全可容忍插入截断（目前尚未有针对该极端 C 端尾的裂殖酵母直接截短报道）。
- **一手文献 / 数据库**：
  1. **Asakawa H, Mori C, Ohtsuki C, Iwamoto M, Hiraoka Y, Haraguchi T. (2015).** *Uncleavable Nup98–Nup96 is functional in the fission yeast Schizosaccharomyces pombe.* **FEBS Open Bio**, 5(1):508–514.
     - DOI: https://doi.org/10.1016/j.fob.2015.06.004 | PMID: [26137436](https://pubmed.ncbi.nlm.nih.gov/26137436/) | PMCID: [PMC4483485](https://pmc.ncbi.nlm.nih.gov/articles/PMC4483485/)
  2. **Asakawa H, Yang HJ, Yamamoto TG, Ohtsuki C, Chikashige Y, Sakata-Sogawa K, Tokunaga M, Iwamoto M, Hiraoka Y, Haraguchi T. (2014).** *Characterization of nuclear pore complex components in fission yeast Schizosaccharomyces pombe.* **Nucleus**, 5(2):149–162.
     - DOI: https://doi.org/10.4161/nucl.28487 | PMCID: [PMC4049921](https://pmc.ncbi.nlm.nih.gov/articles/PMC4049921/)
  3. **PomBase**: https://www.pombase.org/gene/SPAC1486.05（`PF13634` Nucleoporin FG repeat aa 51–649; `PF04096` Autopeptidase S59 aa 823–968; `PF12110` NUP96 C-terminal domain aa 1361–1655）
- **原文摘录**：
  - *Asakawa et al., 2014 (PMC4049921, Results)*:
    > "We found that cells were viable only when spNup189n and spNup189c were simultaneously expressed. Thus, we concluded that spNup189n and spNup189c were both essential for cell growth."
  - *Asakawa et al., 2015 (PMC4483485, Abstract)*:
    > "To understand the importance of autocleavage, we examined a mutant that produces the Nup98–Nup96 joint molecule as a sole protein product of the nup189+ gene in the fission yeast Schizosaccharomyces pombe. Cells expressing only the joint molecule were found to be viable. This result indicates that autocleavage of Nup98–Nup96 is dispensable for cell growth, at least under normal culture conditions in S. pombe."
  - *Asakawa et al., 2015 (PMC4483485, Results)*:
    > "We examined a strain simultaneously expressing Nup98 and Nup96 from two separate genomic loci, and found that expression of both Nup98 and Nup96 rescued lethality in nup189Δ cells (Table 1). This result shows that each of the proteins, Nup98 and Nup96, is essential for cell growth."
- **核心文献与结构域图版**：
  - **Asakawa et al., 2015 (*FEBS Open Bio*, [PMC4483485](https://pmc.ncbi.nlm.nih.gov/articles/PMC4483485/figure/f0010/)) Fig. 2**：*S. pombe* `nup189+` 未剪接（编码 Nup98–`HFS`–Nup96）与可变剪接（编码 Nup98–Tail）双前体架构示意图（A）及不可剪切/不可剪接存活突变株的 Western blot 验证（B–C）。

    ![Asakawa et al. 2015 Fig. 2: S. pombe nup189+ Nup98-Nup96 precursor architecture and cleavage-deficient mutants](assets/domain_segmentation_figures/nup189_asakawa2015_fig2.jpg)

  - **PomBase Protein Features ([`SPAC1486.05`](https://www.pombase.org/gene_protein_features/SPAC1486.05))**：清晰展示 `CLEAVAGE SITES`（aa `963–965`）、两个红色致死半段缺失（`PARTIAL DELETIONS`），以及 `PFAM NUP96`（`PF12110`, aa `1361–1655`）——其末端止于 aa `1655`，紧接其后的无结构域注释极端 C 端尾（aa `1656–1807`）与 DIT-HAP 检出的可容忍段（aa `1664–1774`, mean DR `−0.013`）高度吻合。

    ![PomBase Protein Features: nup189 / SPAC1486.05](assets/domain_segmentation_figures/nup189_pombase_features.png)

---

## 三、延伸亮点：PomBase `PBO:0000229` 串联融合蛋白（+ `rib2`）重叠表

PomBase 本体词条 [`PBO:0000229` (tandem fusion protein)](https://www.pombase.org/term/PBO:0000229) 收录了 16 个裂殖酵母串联融合蛋白，加上产物名同样为串联融合的 `rib2`，共 17 个基因。其中 **10 个 `inviable` 且进入分析空间（`n_sites >= 4`）的融合蛋白中，有 5 个被 TGUH 无偏分割检出（50%，显著高于全基因组平均 ~33.7%）**：

| Systematic ID | 基因名 | FYPOviability | `n_sites` | TGUH 段数 | `max\|Δ\|` | 可容忍端及区间 (aa) | 产物描述 |
|---|---|---|---:|---:|---:|---|---|
| `SPCC4G3.16` | `rib2` | `inviable` | 5 | **2** | `0.84` | `N_term` `44–227` | tandem fusion lysine methyltransferase/HTPAP deaminase |
| `SPCC1223.08c` | `dfr1` | `inviable` | 4 | **2** | `0.83` | `N_term` `6–82` | dihydrofolate reductase/lysophospholipase fusion protein |
| `SPBC13E7.02` | `cwf24` | `inviable` | 4 | **2** | `0.75` | `C_term` `463–524` | ubiquitin-protein ligase E3/GCN5-related N acetyltransferase fusion protein |
| `SPBC16A3.11` | `eso1` | `inviable` | 7 | **2** | `0.66` | `N_term` `26–461` | mitotic cohesin N-acetyltransferase/DNA polymerase eta Eso1 fusion protein |
| `SPAC806.02c` | `SPAC806.02c` | `inviable` | 4 | **2** | `0.62` | `C_term` `607` | CIA machinery CIA1/CFD1 fusion protein |
| `SPCC1450.15` | `SPCC1450.15` | `inviable` | 5 | — | — | — | pig-F/3-ketosphinganine reductase fusion protein |
| `SPAC22A12.08c` | `crd1` | `inviable` | 7 | — | — | — | cardiolipin synthase/hydrolase fusion protein |
| `SPAC22E12.10c` | `etp1` | `inviable` | 5 | — | — | — | ferredoxin Etp1/heme O monooxygenase Cox15 fusion protein |
| `SPBC530.12c` | `pdf1` | `inviable` | 4 | — | — | — | palmitoyl protein thioesterase/dolichol pyrophosphate phosphatase fusion protein |
| `SPAC6F12.05c` | `tnr3` | `inviable` | 6 | — | — | — | thiamine diphosphokinase Tnr3/Nudix hydrolase fusion protein |
| `SPBP4H10.15` | `aco2` | `inviable` | 3 | — | — | — | (未达 `>=4` 位点阈值) |
| `SPAC1420.04c` | `cox1101` | `viable` | 0 | — | — | — | mitochondrial fusion protein |
| `SPAC19B12.13` | `cox1102` | `viable` | 0 | — | — | — | mitochondrial fusion protein |
| `SPAC1782.04` | `cox24` | `viable` | 1 | — | — | — | mitochondrial ribosomal protein S38 |
| `SPAC15E1.04` | `hal3` | `viable` | 5 | — | — | — | Hal3/Tds1 moonlighting protein |
| `SPBC2D10.09` | `snr1` | `viable` | 6 | — | — | — | mitochondrial S47/3-hydroxyisobutyryl-CoA hydrolase fusion protein |
| `SPCC1442.07c` | `wss2` | `viable` | 3 | — | — | — | ubiquitin/metalloprotease fusion protein Udp7 |

---

## 四、补充背景文献（末端可容忍性与转座子亚基因筛选）

### A. 全基因组 C 端 Tagging（`nbt1222`）能否直接用于验证可容忍末端？

- **Matsuyama A, Arai R, Yashiroda Y, et al. (2006).** *ORFeome cloning and global analysis of protein localization in the fission yeast Schizosaccharomyces pombe.* **Nature Biotechnology**, 24(7):841–847.
  - 链接: https://www.nature.com/articles/nbt1222 | PMID: [16823372](https://pubmed.ncbi.nlm.nih.gov/16823372/) | DOI: https://doi.org/10.1038/nbt1222
- **关键实验设计核查**：该研究将 4,910 个 *S. pombe* ORF 克隆至 `pDUAL` 载体（在 `leu1` 位点异位整合，`nmt1` 启动子过表达，C 端融合 YFP-FLAG-His6），**内源野生型等位基因完全保留**。因此，它报告的是 4,431 个异位过表达 C 端融合蛋白的定位，**并不能直接检验内源基因 C 端是否可耐受破坏/标签插入**。
- **真正检验内源末端耐受性的酵母参考库**（若需做跨物种或概念对照）：
  - **Huh WK et al. (2003)** (*Nature*, *S. cerevisiae* 内源位点 C 端 GFP 融合库)
  - **Yofe I et al. (2016)** & **Weill U et al. (2018)** (*S. cerevisiae* SWAT 内源启动子 N 端标签库，与 C 端库互补，弥补部分 C 端不可加标签的必需基因)

### B. 酵母转座子亚基因/N 端插入存活相关文献

- **Michel AH, Hatakeyama R, Kimmig P, Arter M, Peter M, Matos J, De Virgilio C, Kornmann B. (2017).** *Functional mapping of yeast genomes by saturated transposition.* **eLife**.（SATAY：展示高密度转座子插入在亚基因结构域分辨率下的应用，以及 `PIB2` N 端截短插入的耐药表型）
- **Guo Y, Park JM, Cui B, et al. (2013).** *Integration profiling of gene function with dense maps of transposon integration.* **PNAS**.（*S. pombe* Hermes 转座子研究，本仓库本地数据表格见 `resources/literature/guoIntegrationProfilingGene2013.xls`）
