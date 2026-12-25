# 基因内 TGUH 分割典型案例文献整理（Part 1 支撑材料）

本文件整理了 `HD_DIT_HAP` 阶段 `4a_domain_differences` 中 7 个代表性双/多结构域分段基因（`eso1`, `dfr1`, `rib2`, `tad2`, `met9`, `cdc12`, `cdc15`）的 DIT-HAP 定量分割结果、一手支撑文献（含直接链接）、**原文逐字摘录（Verbatim Excerpts）**，以及 PomBase `PBO:0000229` 串联融合蛋白全集重叠情况和补充背景文献（全基因组 tagging `nbt1222`、酵母转座子亚基因筛选）。

> **诚实性声明**：本文档所有英文引用块均逐字摘自已检索到的 PMC / PubMed / JBC / PomBase 原文或摘要，未做改写。对于尚未有裂殖酵母遗传截短实验直接证明的基因（`dfr1`, `rib2`）或存在体外/体内差异的基因（`tad2`），已在证据层级中明确标出。

---

## 一、7 个典型案例总览与证据层级

| 基因 | Systematic ID | 蛋白长度 (aa) | FYPOviability | 可容忍区（TGUH） | 必需/耗竭区（TGUH） | `max\|Δ\|` | 文献证据层级 | 主要文献 |
|---|---|---:|---|---|---|---:|---|---|
| `eso1` | `SPBC16A3.11` | 872 | `inviable` | N 端 `26–461` (`n=6`, DR `−0.05`) | C 端 `823` (`n=1`, DR `−0.71`) | `0.66` | **裂殖酵母直接截短证明** | Tanaka et al. 2000; Madril et al. 2001 |
| `dfr1` | `SPCC1223.08c` | 461 | `inviable` | N 端 `6–82` (`n=3`, DR `−0.16`) | C 端 `258` (`n=1`, DR `−0.99`) | `0.83` | **融合注释明确，无裂殖酵母截短实验（DIT-HAP 首次体内拆解）** | Bertani & Campbell 1994; PomBase `PBO:0000229` |
| `rib2` | `SPCC4G3.16` | 405 | `inviable` | N 端 `44–227` (`n=4`, DR `−0.14`) | C 端 `316` (`n=1`, DR `−0.98`) | `0.84` | **独立融合进化明确，无裂殖酵母截短实验（DIT-HAP 首次体内拆解）** | Behm-Ansmant et al. 2004; Webb et al. 2011; PomBase |
| `tad2` | `SPBC16D10.10` | 386 | `inviable` | N 端 `33–167` (`n=3`, DR `−0.12`) | C 端 `252–327` (`n=2`, DR `−0.74`) | `0.63` | **失活激酶样融合域，但体外敲除降活（需注意体外/体内差异）** | Liu et al. 2021; Tsutsumi et al. 2007; PomBase |
| `met9` | `SPAC56F8.10` | 603 | `inviable` | C 端 `480–591` (`n=3`, DR `−0.05`) | N 端 `117–285` (`n=4`, DR `−0.59`) | `0.53` | **人源/芽殖酵母直系同源截短互补证明；裂殖酵母本源为主要 MTHFR** | Naula et al. 2002; Shan et al. 1999; Roje et al. 1999; Bhatia et al. 2020 |
| `cdc12` | `SPAC1F5.04c` | 1841 | `inviable` | N 端 `249–920` (`n=5`, DR `−0.17`); C 端 `1529–1811` (`n=3`, DR `−0.24`) | 中部 FH2 `1124–1356` (`n=4`, DR `−0.95`) | `0.78` | **裂殖酵母直接截短证明（N/C 冗余，仅 FH1-FH2 严格必需）** | Yonetani et al. 2008; Saito, Ren & Berro 2025 |
| `cdc15` | `SPAC20G8.05c` | 927 | `depends_on_conditions` | C 端 `871–909` (`n=2`, DR `−0.31`, 注：`871` 正反链不一致) | N 端 `20–446` (`n=7`, DR `−0.88`) | `0.57` | **裂殖酵母直接截短证明（C 端 SH3 与 Imp2 SH3 冗余，可单独缺失）** | Roberts-Galbraith et al. 2009; Ren et al. 2015 |

*(注：`eso1`, `dfr1`, `rib2` 的耗竭端均为单点 `n=1`，虽与文献/结构域高度一致，但在正文统计口径中应诚实标明位点数。`cdc15` 在 `domain_mechanism_classification.tsv` 中 `strand_discordant = True`：aa 871 Forward DR = `−0.435`, DL = `2.28` vs. Reverse DR = `−0.043`, DL = `0.00`。）*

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
