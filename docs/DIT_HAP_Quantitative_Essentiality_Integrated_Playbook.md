# 定量与时间分辨基因必需性预测与机制解析：跨项目整合技术指南（面向 *S. pombe* DIT-HAP）

> **文档定位**：本报告对两个互补研究项目——**项目 A**（`gene_essentiality_survey`，侧重 2000–2026 年 ML/DL/GNN/基础大模型预测架构、特征工程工具链与防泄漏评估）与**项目 B**（`gene_features_vs_essentiality`，侧重定量/时间分辨表型机制、28×8 实证覆盖矩阵、混杂控制 DAG 与裂殖酵母 *S. pombe* 专有组学资源）——进行了**全面去冗余整合**，面向第三个 **DIT-HAP 定量必需表型分析项目** 直接提供可复现的技术规格书、特征宽表标准、四级建模阶梯、验证铁律与作图蓝图。
>
> **去冗余原则**：凡两项目共同覆盖的背景概念、数据库（DEG 15、OGEE v3、YKO、DepMap、gnomAD 等）、经典论文（Papp 2004、Zotenko 2008、Kim 2010、Rancati 2018、Grech 2019、Rodríguez-López 2023 等）及指标陷阱，全文**仅在最恰当的模块合并陈述一次**，不作机械拼接。
>
> **核验说明**：所有精确统计量、模型成绩、特征维度及文献 DOI/PMCID/PMID 均已在两项目原始核验文件中交叉确认；历史二手笔记中的 8 处偏差已集中收敛于 [模块 7](#模块-7两项目已核实的关键文献勘误与避坑备忘录)。

---

## 目录

- [模块 0：执行摘要与两项目融合导航图](#模块-0执行摘要与两项目融合导航图)
- [模块 1：定量与时间分辨表型的统一定义与建模目标拆分](#模块-1定量与时间分辨表型的统一定义与建模目标拆分)
- [模块 2：统一去冗余的 6 大层级基因特征总目录（L1–L6 + C0/BAN）](#模块-2统一去冗余的-6-大层级基因特征总目录l1l6--c0ban)
- [模块 3：从统计基线到基础大模型的四级建模方法阶梯](#模块-3从统计基线到基础大模型的四级建模方法阶梯)
- [模块 4：统一防泄漏验证协议、混杂控制与评价指标铁律](#模块-4统一防泄漏验证协议混杂控制与评价指标铁律)
- [模块 5：面向 *S. pombe* DIT-HAP 的六阶段落地实施路线图](#模块-5面向-s-pombe-dit-hap-的六阶段落地实施路线图)
- [模块 6：发表级可视化图件总蓝图（Fig. 1–Fig. 6）](#模块-6发表级可视化图件总蓝图fig-1fig-6)
- [模块 7：两项目已核实的关键文献勘误与避坑备忘录](#模块-7两项目已核实的关键文献勘误与避坑备忘录)
- [模块 8：去冗余统一核心参考文献索引](#模块-8去冗余统一核心参考文献索引)

---

## 模块 0：执行摘要与两项目融合导航图

### 0.1 两项目优势互补与交付件清单

| 维度 | 项目 A（`gene_essentiality_survey`） | 项目 B（`gene_features_vs_essentiality`） | 本整合报告的融合产物 |
| :--- | :--- | :--- | :--- |
| **核心视角** | 计算预测（ML → DL/GNN → 生物基础大模型 FM） | 机制解释与时间分辨动力学（`lag` vs `rate`） | **可解释机制 × 可泛化预测双轨统一流水线** |
| **特征体系** | 8 模态 48 项预测特征 + 计算工具链（CodonW/`protr`/`rDNAse`/`node2vec`/FM） | 5 层 28 类实证特征 + 28×8 覆盖矩阵 + *S. pombe* 实测组学库 | **去重合并的 6 大层级（L1–L6）特征宽表 + `C0`/`BAN` 隔离清单** |
| **目标表型** | 二元分类、连续回归（CERES/Chronos）、贝叶斯后验 $s_{\text{het}}$ | 4 定性 + 2 定量静态 + 2 时间分辨动力学（`rate` / `lag`） | **表型到数学损失函数的 4 类精准映射（主推双参数回归+概率后验）** |
| **审计与防泄漏** | 同源记忆化、GO 泄漏、PPI 热度偏倚、25× 度保持重连零模型 | E–R 中心混杂、基因长度/插入效力、稀释天花板、复合物内度归零 | **10 条强制防泄漏与混杂控制铁律** |
| **实操产出** | 30 项代表方法对照、Liao & Thomas (2026) 真菌双线性融合蓝图 | 12 条科学假设（H1–H12）、8 大 *S. pombe* 功能模块画像、6 大相关性图型 | **6 阶段工程路线图 + 4 级模型阶梯 + 6 张发表级主图设计** |

```mermaid
flowchart LR
    A["项目 A: 预测架构与特征工具链<br/>(ML / GNN / PLM / ProteomeLM / Evo 2)"] --> M["统一整合蓝图<br/>(本报告)"]
    B["项目 B: 时间分辨机制与 Pombe 资产<br/>(ODE 解耦 / 28x8 空白 / 混杂 DAG)"] --> M
    M --> O1["1. 6 层统一特征宽表<br/>(L1-L6 + C0/BAN 隔离)"]
    M --> O2["2. 四级建模阶梯<br/>(Nested Stat -> Tree/NGBoost -> GNN -> FM)"]
    M --> O3["3. 防泄漏验证协议<br/>(MMseqs2 + GroupKFold + 25x Rewire)"]
    M --> O4["4. 闭环与可视化<br/>(H1-H12 / AID2 / Fig.1-6)"]
```

### 0.2 接收项目启动前必须先对齐的 5 条核心先验共识

1. **`depletion lag` 与 `depletion rate` 在物理机制上高度解耦，切勿混成单一末端分数**：在最简中心法则 ODE 模型下，`lag` 由扰动起效延迟、拷贝数稀释、mRNA 清除、**蛋白过丰度比 $\ln(P_0/K)$ 与有效半衰期 $t_{1/2,\text{eff}}$** 主导；`rate` 在进入耗竭期后由 **Hill 协同陡峭度 $n$、主动致死速率 $k_{\text{death}}$ 与复合物共降解/旁路缓冲** 支配。`Bosch et al. (2021, Cell)` 亦证实基因级曲线参数 $(\gamma, M, \beta_{\max})$ 两两之间仅 `R² = 0.01–0.19`。
2. **表达丰度并不决定脆弱性或耗竭速率，但却是定量癌症依赖与静态必需性的核心驱动**：`Bosch et al. (2021)` 显示 *M. tuberculosis* 脆弱指数 `VI` 与基线 mRNA（`R² = 0.02`）和蛋白丰度（`R² = 0.08`）几乎无关，反而是纯化选择 `dN/dS (ω)` 更具区分力（Vulnerable `0.281` vs Invulnerable `0.332`, `p = 7.4×10⁻⁷`）；相反，在跨癌细胞系定量依赖预测（Tsherniak 2017、Dempster 2020 预印本、DeepDEP 2021）中，**样本特异性 RNA 表达谱**远强于体细胞突变、CNA 与甲基化。
3. **蛋白半衰期是动态耗竭与可绕过性的枢纽，但在快生长酵母中存在“稀释天花板”**：无论是人类 CRISPR 晚掉线（`Rahman et al., 2021`）、酵母不可绕过必需基因（`Liu et al., 2015`）还是核心/可豁免必需分化（`Pons & van Leeuwen, 2024`），蛋白周转率都比长度或丰度更敏感；然而指数期 *S. pombe*（$T_{\text{div}} \approx 2.5\ \text{h}$）的蛋白中位半衰期高达 **`12.0 h`**（`Christiano et al., 2014`），直接回归原始半衰期会被严重右截尾压扁，**必须转化为有效衰减率 $k_{\text{eff}} = \ln 2/t_{1/2,\text{prot}} + \ln 2/T_{\text{div}}$ 或有效半衰期 $t_{1/2,\text{eff}}$**。
4. **所有经典静态基因特征都受“E–R 中心混杂”与“复合物内度陷阱”纠缠**：高表达基因同时更保守、更短、密码子更优、噪声更低、PPI 度更高；`Song et al. (2013)` 证明控制复合物内度后，Direct 网络中 PPI 总度与必需性的相关系数从 **`0.17 → −0.01`**。**在宣称任何特征“重要”前，必须先跑 `Model 0/1` 偏相关校正与 6 块层级方差分解。**
5. **精悍策展特征依然极具竞争力，单模态大模型不是免死金牌**：`Liao & Thomas (2026)` 同折复测显示，13 个手工策展特征 + MLP（白念珠菌 `AUROC 0.921 / AUPRC 0.676`）明显强于单模态 `Evo 2-MLP`（`0.864 / 0.582`）、`PIC`（`0.862 / 0.560`）与 `Bingo`（`0.850 / 0.533`）；**真正突破天花板的是“多模态双线性融合”（`Evo 2 + 酵母直系同源 + 预测 PPI`：`0.921 / 0.709`）与“全蛋白质组上下文”（`ProteomeLM` L8 AUC `~0.93` vs 单蛋白 `ESM-C ~0.83`）**。同时，`DIT-HAP` 在 **28 类特征 × `Lag / Arrest Time`（当前仅 6/28 有证据）** 和 **mRNA 半衰期（当前 `0/8` 全空白）** 上占据绝对原创生态位。

---

## 模块 1：定量与时间分辨表型的统一定义与建模目标拆分

### 1.1 生物学层级 × 8 类表型读出覆盖全景

“基因必需性”并非固定 0/1 常数，而是遗传背景、环境条件、发育阶段与测定方法的连续函数（Rancati et al., 2018; Cacheiro & Smedley, 2023）。在构建模型前必须先锁定目标属于哪一层级与哪一读出类型：

- **三大生物学层级**（多细胞/哺乳动物不可混用标签；`CLEARER 2021`, `FUSIL 2020`, `PIC 2025`）：
  1. **细胞自主核心必需性（CEG）**：体外单细胞分裂存活（如酵母 YKO/缺失库、人类 DepMap / Project Score CRISPR）。
  2. **个体发育必需性（OEG）**：胚胎/器官发育与繁殖可活（如 IMPC/MGI 小鼠 KO、拟南芥 SeedGenes）。
  3. **自然群体演化约束（Population LoF Intolerance）**：如 gnomAD `LOEUF` 与 `GeneBayes` $s_{\text{het}}$。
- **8 类表型读出与全球文献实证覆盖率（来自项目 B 28 类基因特征 × 8 类指标 = 224 组合审计）**：
  - 总计 **`120/224 (53.6%)`** 已有直接文献证据，分布极不均衡：
    - **定性必需性（4 类，`73/112 = 65.2%`）**：二元 `Ess vs NE`（`27/28`）、三级 `CE/DE/NE`（`22/28`）、泛谱系/特异 `UE/LE/NE`（`11/28`）、结构域/条件 `Domain/Cond.`（`13/28`）。
    - **定量静态（2 类，`31/56 = 55.4%`）**：连续评分/LFC/排位/插入密度（`21/28`）、剂量–适合度曲率/单倍不足/缓冲（`10/28`）。
    - **定量时间分辨动力学（2 类，`16/56 = 28.6%`）**：耗竭速率/脆弱指数 `VI`（`10/28`）、**耗竭滞后/停滞/死亡时间 `Lag / Arrest`（仅 `6/28` = `21.4%`！）**。
  - **最突出空白**：① **22 类基础基因特征**（含 mRNA/蛋白丰度、mRNA 半衰期、CDS 长度、内含子、`dN/dS`、基因年龄、旁系重复、PPI 度/中心性）与 `Lag / Arrest Time` 尚无全基因组直接实证回归；② **`mRNA half-life / decay` 为 `0/8` 全空白**；③ 氨基酸电荷/极性与 PTM 仅停留在哺乳动物二元分类（`1/8`）。

### 1.2 中心法则 ODE 解耦 `depletion lag` 与 `depletion rate`

设 $t=0$ 触发转录/遗传失活，野生型指数生长速率 $\mu_{\max} = \ln 2 / T_{\text{div}}$，则：

$$\frac{dM}{dt} = k_{\text{tx}}(t) - (k_m + \mu) M(t), \qquad \frac{dP}{dt} = k_{\text{tl}} M(t) - (k_d + \mu) P(t), \qquad \mu(P) = \mu_{\max}\frac{P^n}{P^n + K^n}$$

在群体竞争测序中，相对丰度衰减 $\log_2 \frac{N_{\text{mut}}(t)}{N_{\text{WT}}(t)} = \frac{1}{\ln 2}\int_0^t [\mu(P(\tau)) - \mu_{\max} - k_{\text{death}}(\tau)]\,d\tau$ 可近似拆解为两个物理意义正交的参数：

1. **耗竭滞后期（$\tau_{\text{lag}}$，五大串联时钟）**：
   $$\tau_{\text{lag}} \approx \tau_{\text{perturb}} + \tau_{\text{polyploidy}} + \tau_{\text{mRNA}} + \frac{1}{k_d + \mu_{\max}}\ln\!\left(\frac{P_0}{K}\right) + \tau_{\text{buffer}}$$
   依次对应：① 扰动起效延迟；② 拷贝数/有效多倍体稀释（细菌多叉复制 $\log_2 c$ 代，Sun et al., 2018；*S. pombe* G2 期占细胞周期 ~70% 为 2C 基因组）；③ mRNA 清除门控（*S. pombe* 中位仅 `12 min`，Eser et al., 2016）；④ **主导项——蛋白过丰度 $P_0/K$（Choi et al., 2024 测得中位 `7-fold`）与有效半衰期 $t_{1/2,\text{eff}}$ 稀释周转**；⑤ 代谢物/变构/伴侣/旁系缓冲（Donati et al., 2021）。
2. **耗竭速率（$k_{\text{dep}}$）与物理天花板**：
   $$k_{\text{dep}} \approx \mu_{\max}\left(1 - \frac{\mu_{\text{res}}}{\mu_{\max}}\right) + k_{\text{death}}$$
   - **抑菌天花板**：单纯立即停止分裂（$\mu_{\text{res}}=0, k_{\text{death}}=0$）时，竞争测序中每野生型世代最大理论衰减为 $\Delta \log_2 \text{FC} = -1$（受 $-\mu_{\max}$ 封顶）；**超越该斜率必然意味着主动裂解/细胞死亡毒性（$k_{\text{death}} > 0$）**。
   - **转折陡峭度**：由 Hill 系数 $n$ 决定（多亚基必需复合物高 $n$ → 先平后陡；单倍不足/可缓冲酶低 $n$ → 早偏离缓斜率）。

#### `Lag × Rate` 四象限生物学定位与等价术语速查

| 象限 | 动力学特征 | 典型生物学过程 / 代表基因 | 文献等价术语与来源 |
| :---: | :--- | :--- | :--- |
| **Q1** | 短滞后 + 快耗竭 | ATP 合成酶、dNTP 合成（*nrdAB*）、单拷贝核糖体蛋白 | 高脆弱 `VI`（Bosch 2021）、快死亡（Gallagher 2020: 2.5–3.4 h） |
| **Q2** | 长滞后 + 快耗竭 | DNA 复制机器、RNA Pol II/剪接体、动粒/有丝分裂灾难、高储备 aaRS/Fe-S | 高过丰度阶跃停滞（Choi 2024）、陡崖崩溃 |
| **Q3** | 短滞后 + 慢耗竭 | 部分单倍不足基因、低冗余限速代谢酶（有变构或旁路缓冲） | 低 Hill 斜率 / 渐进适应度缺陷（Keren 2016; Mathis 2021） |
| **Q4** | 长滞后 + 慢耗竭 | 细胞分裂隔膜/细胞壁装配（`cdc` 伸长伪影）、外膜蛋白、线粒体 55S/OXPHOS、高相似度旁系、微量辅因子（生物素/叶酸） | 晚掉线偏差（Rahman 2021）、表型延迟（Sun 2018）、微菌落残余分裂（Gallagher 2020: 6.9 h） |

### 1.3 将 DIT-HAP 生物学表型映射为 4 类 ML 数学目标

| 优先级 | 数学任务形态 | 目标变量 $y$ | 推荐损失函数 | 适用场景与核心注意事项 |
| :---: | :--- | :--- | :--- | :--- |
| **主推荐** | **连续回归（Regression）** | 连续 `depletion_rate`、`depletion_lag`（及综合连续 `LFC` / `VI`） | MSE / Huber / Student-$t$ | 完整保留从轻微缺陷到急性致死的梯度。**必须分别在“全基因集”和“仅必需基因子集（Essential-only）”上建模**，否则回归只学会区分 E vs NE。 |
| **强推荐** | **概率后验回归（Uncertainty-aware）** | 条件分布 $(\mu_i, \sigma_i)$ | 经验贝叶斯边际似然（NGBoost） / Student-$t$ HDI | 借鉴 **GeneBayes (2024)** 与 **Stone & Behringer (2026)**；自动对插入数少、噪声大的短基因做方差收缩并输出 95% 区间。 |
| **辅助** | **派生二分类 / 多分类** | 事后阈值切分 `Ess vs NE`、`Fast vs Slow`、`Short vs Long lag`、`Q1–Q4` | BCEWithLogitsLoss（带类权重） / 多分类 CE | 借鉴 **Rahimi et al. (2026)**“主训练回归、事后阈值派生分类”；低阳性率场景务必校准工作阈值（勿死守 `0.50`）。 |
| **探索** | **无监督排序 / 模块聚类 / 归因** | 零样本 $\Delta \log P$、复合物内 `(lag, rate)` 欧氏/余弦距离 | 无需标签 | 用于检验同复合物亚基同步性（H12）、定位未知必需基因功能模块及单核苷酸/结构域归因。 |

---

## 模块 2：统一去冗余的 6 大层级基因特征总目录（L1–L6 + C0/BAN）

本模块将项目 A 的 **8 模态 48 项预测特征** 与项目 B 的 **5 层 28 类实证特征** 彻底合并去重，并直接锚定裂殖酵母 *S. pombe* 可获取的公共数据源、证据等级与实施优先级。

> **优先级标记说明**：`P0` = 第一版宽表核心必做；`P1` = 高价值扩展/消融对比；`P2` = 大模型与高阶前沿实验；`C0` = **仅作技术协变量（放入 `Model 0` 剥离伪影，不当生物学结论）**；`BAN` = **严禁作为从头预测特征（循环/标签泄漏）**。
> **证据等级说明**：`E1` 直接动力学实证；`E2` 定量适合度/剂量滴定；`E3` 静态必需性/组学代理；`Gap` 现有文献空白（DIT-HAP 创新点）。

### L1：DNA / 基因组与编码语法层

| 统一特征名 | 定义 / 维度 / 计算工具 | *S. pombe* 专属数据源 | 静态 E/NE | `rate` / 连续 | `lag` / 时间 | 变换 / 混杂警告 | 优先级 |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- | :---: |
| **基因 / CDS / ORF 长度** | 核苷酸长度（`CodonW` / GFF3） | PomBase GFF3 (`Wood 2002`) | E3 (长↑) | E2/Gap | **Gap** | `log1p`；**高危插入密度/效力混杂**，须同时控制 `n_insertions` | `C0` / `P0` |
| **GC / GC3s / 局部 5'–3' GC** | 全局与前/后窗 GC（`CodonW` / Biopython） | PomBase FASTA | E3 | E2 (`Quandt 2018`) | **Gap** | PCR 偏倚与局部翻译折叠速率混杂 | `P0` |
| **链偏性 / 染色体位置 / 距邻近必需 TSS** | 正负链、着丝粒/端粒距、邻近必需基因 TSS 距离 | PomBase GFF3 | E3 (`Zheng 2015`) | Gap | Gap | 排查双向启动子/终止子串扰（类操纵子极性替代） | `C0` / `P1` |
| **密码子最优性与稳定性系数** | `CAI`、`CBI`、`Fop`、`Nc`、`RSCU_max`、`tAI`、**`CSC`**（`CodonW`） | PomBase CDS + **`Harigaya 2016`** | E3 (强正) | E3 | **Gap** | 与 mRNA 丰度及半衰期极强共线（E–R 混杂） | `P0` |
| **64 维密码子频率 & 第三位碱基** | $4^3$ 密码子归一化 + `A3s/T3s/C3s/G3s`（DeepHE/DeeplyEssential） | PomBase CDS | E3 (`TTT`↓AUC 3.5%) | Gap | Gap | Z-score；高维需配合正则化/筛选 | `P1` |
| **近终止密码子比 (`close_stop_ratio`)** | 距终止密码子仅 1 次第 3 位突变的密码子占比 | PomBase CDS 自算 | E3 (强负) | Gap | Gap | 反映无义突变脆弱度 | `P1` |
| **内含子数 / 长度 & 外显子/转录本结构** | 含内含子二值、数量、总长、UTR 长、外显子数 | PomBase GFF3 (`Kim 2010`: 33% vs 21%) | E3 (正) | E3 (`G19`) | **Gap** | *S. pombe* >43% 基因含内含子；剪接仅 ~37 s，多为表达共线 | `P0` |
| **高维纯 DNA 编码（可选消融）** | $k$-interval Z-curve（`Pheg` 4,545d）、`rDNAse` 2–7 mer/PseDNC、信息论 `E/MI/CMI/KLD/M`（91d）、Hurst 指数 | PomBase CDS 自算 | E3 | Gap | Gap | 仅做纯序列基线对照；易在未去同源切分下过拟合 | `P2` |

### L2：mRNA / 转录动态与共表达层

| 统一特征名 | 定义 / 维度 / 计算工具 | *S. pombe* 专属数据源 | 静态 E/NE | `rate` / 连续 | `lag` / 时间 | 变换 / 混杂警告 | 优先级 |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- | :---: |
| **mRNA 稳态丰度 / 拷贝数** | 细胞均拷贝数 / TPM / `log2(TPM+1)` | **`Marguerat 2012`** (增殖/静息)、`Eser 2016` | E3 (强正) | **E1/E2** (B21 `R²=0.02`; 癌系定量王者) | **Gap** | `log1p`；**E–R 中心混杂变量**，必入 `Model 1` | `P0` |
| **转录合成速率 & 剪接时间** | 4tU-Seq 新生转录率 / 合成与剪接时间 | **`Eser 2016` *MSB***（合成 6.1 min, 剪接 37 s） | E3 | Gap | Gap | `log1p`；快生长下远短于蛋白半衰期 | `P0` |
| **mRNA 半衰期 / 衰减速率** ★ | $t_{1/2,\text{mRNA}}$（4tU-Seq vs cDTA） | **`Eser 2016`**（首选, 中位 **`12 min`**）+ **`Sun 2012`**（敏感性对照, `59 min`） | **Gap (0/8)** | **Gap (0/8)** | **Gap (0/8)** | **领域 0/8 全空白！** 务必两套数据交叉核对 | `P0` |
| **翻译效率 (TE) / 核糖体占有率** | 核糖体图谱 / 蛋白合成代理 | `Lackner 2007` *Mol Cell* / PomBase | E3 | Gap | Gap | `log1p`；与表达及 CSC 共线 | `P1` |
| **表达波动 / 噪声 / 跨条件 $\tau$** | CV、噪声、组织/条件特异性 $\tau$、静息/增殖比 | `Marguerat 2012` + 公共 RNA-seq 汇总 | E3 (`P24`) | E2 (`K16` 曲率×噪声禁区) | **Gap** | **Keren 2016**：高曲率×高噪声为选择禁区 | `P0` |
| **共表达网络度 / 模块规模** | 共表达度、`CEH` 枢纽、`CEB` 瓶颈 | *S. pombe* 表达谱 / 公共库自算 | E3 (`P24`, `L15`) | E2 (`D20`) | **Gap** | 与复合物成员高度共线 | `P1` |
| **启动子 / 染色质开放性 / 调控复杂度** | 基因间区长、核小体/ATAC/组蛋白/CAGE 代理 | PomBase GFF3 + 公共染色质数据 | E3 (`B18`, `GeneBayes`) | E3 (`B18`) | Gap | 可选扩展（多细胞中作用更强） | `P1` |

### L3：蛋白质理化、结构、定位与周转层（时间分辨动力学主导层！）

| 统一特征名 | 定义 / 维度 / 计算工具 | *S. pombe* 专属数据源 | 静态 E/NE | `rate` / 连续 | `lag` / 时间 | 变换 / 混杂警告 | 优先级 |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- | :---: |
| **蛋白稳态丰度 / 拷贝数** | 绝对拷贝数/细胞（或跨条件均值） | **`Marguerat 2012`**、`Carpy 2014` | E3 (强正) | **E1/E2** (B21 `R²=0.08`; C24/D21) | **Gap** | `log1p`；与 mRNA 共线（*S. pombe* 增殖期 $R^2=0.55$） | `P0` |
| **蛋白过丰度代理 / RLTO 交互项** | $\text{expr}\times\text{essentiality}$、蛋白/mRNA 比 (PTR)、低丰度安全裕度 | `Marguerat 2012` + `Eser 2016` 派生 | E3 | E2 (`C24`) | **E1/E4** (`C24` 中位 **`7-fold`**) | 检验 H2：低表达必需基因是否反而更长 `lag` | `P0` |
| **SILAC 蛋白半衰期 & 有效衰减率** ★ | 原始 $t_{1/2,\text{prot}}$ + **$k_{\text{eff}} = \frac{\ln 2}{t_{1/2}} + \frac{\ln 2}{T_{\text{div}}}$** + **$t_{1/2,\text{eff}}$** + **`is_short_lived`** ($<2 T_{\text{div}}$) | **`Christiano 2014` *Cell Rep***（*S. pombe* 中位 **`12.0 h`**） | E3 (`L15`, `P24`) | **E1** (`R21`, `M21`) | **E1** (`R21`) | **严防稀释天花板右截尾！** 必同时测原始与有效半衰期及短寿命二值 | `P0` |
| **蛋白长度 / 分子量 (MW)** | 残基数 `L_aa`/`PL`、分子量（`Pepstats`/`seqinR`） | PomBase 蛋白 FASTA | E3 (`K17` 529 vs 452 aa) | E3 (`G19`) | **Gap** | `log1p`；**与 CDS 长度几乎完全共线**，留意 `Warringer 2006` 控表达效应 | `P0` |
| **20 AA 频率 / 稀有 AA / 理化属性** | 20 AA、`rare_aa_ratio`、`pI`、`GRAVY`、`Aromo`、Tiny/Small/Polar/Charged/Acidic/Basic | `EMBOSS Pepstats` / `seqinR` / `CodonW` | E3 (`K17` 极性/带电富集) | Gap | Gap | Z-score；极性/电荷定量维度仍为空白（`1/8`） | `P0` |
| **高阶蛋白序列描述符** | `protr`：二肽 (400)、三肽 (8,000)、自相关 (720)、CTriad (343)、CTD (147)、QSO (160)、PseAAC (130) | PomBase FASTA + R `protr` | E3 (`Campos 2019` / `CLEARER`) | Gap | Gap | **须经 ElasticNet/SPLS/LASSO 降维**，防 9,920 维严重过拟合 | `P1` |
| **内在无序区 (IDR) 比例** | 低复杂度 / `pLDDT < 50` 残基占比 | AlphaFold DB *S. pombe* / IUPred | E3 (`P24`, `B18`) | Gap | Gap | 区分柔性连接区 vs 紧凑催化核心 | `P0` |
| **Pfam 结构域类型 / 数量 / 保守度** | 结构域计数、`DES`、`DoT`、`DoC`、必需结构域标记 | PomBase / Pfam / InterProScan | E3 (`P24`, `K17`) | E1/E2 (`B21` Domain Ess) | **Gap** | 可结合 DIT-HAP 内部插入位置做亚基因结构域映射 | `P0` |
| **跨膜螺旋 & PTM 位点** | `TMHMM` (`PredHel`/`ExpAA`/`First60`)、磷酸化/乙酰化/糖基化 | TMHMM / `Carpy 2014` 磷酸化 / DTU | E3 (`K17`: 膜↓、磷酸化/乙酰化↑) | Gap | Gap | **PTM 仅 `1/8` 覆盖**，*S. pombe* 有现成磷酸化组 | `P1` |
| **亚细胞定位（核心区分项！）** | 10–11 类真核区室 one-hot/概率（特别标记：**核/核仁、线粒体、核糖体、膜/胞壁/分泌**） | PomBase GO CC / `DeepLoc` / `COMPARTMENTS` / `ProtT5` | E3 (核正相关，膜/壁负相关) | **E1/E2** (`M23`, `S21`) | **E1** (`G20`, `R21` 线粒体晚耗竭) | **必建 `is_ribosome` 与 `is_mitochondrial` 独立敏感性标签** | `P0` |

### L4：演化、同源、复制与群体约束层

| 统一特征名 | 定义 / 维度 / 计算工具 | *S. pombe* 专属数据源 | 静态 E/NE | `rate` / 连续 | `lag` / 时间 | 变换 / 混杂警告 | 优先级 |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- | :---: |
| **谱系保留率 (`PR` / `NS`)** | 跨参考物种直系同源存在比例/计数（eggnog/RBH/PSI-BLAST） | PomBase / EggNOG / OrthoDB | E3 (最强单特征之一) | E2 (`B21`) | **Gap** | 注意区分全物种核心 vs 真菌特异必需基因 | `P0` |
| **跨物种直系同源必需性** ★ | 酿酒酵母 YKO / 白念珠菌 / 人类 DepMap 映射二值或连续分 | PomBase DIOPT + `OrthoFinder` | E3 (Fu 2021 / Liao 2026 **第 1 强特征**) | E2 (`B21`, `P24`) | **Gap** | **严格区分“跨种迁移”与“有监督外推”**，勿混入目标自身实验标签 | `P0` |
| **旁系同源冗余 & 基因家族** ★ | 种内旁系数 `NP`/`PA`、最高旁系序列一致性分箱（singleton / 30% / 50%）、复制类型（串联/WGD）、酵母旁系合成致死 | PomBase paralogs / `MMseqs2` / `BLASTP` | E3 (强负：`P04`, `D20`, `P24`) | E2/E3 (`D20`, `B18`) | **Gap** (理论强延长) | **核糖体蛋白必按单/双拷贝分层！**（*S. pombe* 未经历 WGD，但核糖体大量成对复制） | `P0` |
| **纯化选择速率 & 保守度** | **`dN/dS` ($\omega$)**、`phyloP`、`phastCons`、错义约束 | **`Rhind 2011`** / **`Harnqvist 2021`** / **`Grech 2019`** (phyloP) | E3 (强负) | **E1/E2** (`B21`: 0.281 vs 0.332) | **Gap** | **强 E–R 混杂**：控表达后效应明显收敛，必做偏相关 | `P0` |
| **基因演化年龄 (Phylostratigraphy)** | 系统发育起源层级（如 5 级） | PomBase / OrthoDB / `Rhind 2011` | E3 (`P24`, `K17`) | E2 (`B21`) | **Gap** | 古老基因富集必需核心 | `P0` |
| **可绕过性 / 单倍不足代理** | 已知可绕过必需基因标记、杂合子适合度缺陷 | `Kim 2010` / **`Takeda 2019`** (15 个 *S.p.* 新可绕过) / `Pons 2024` / `Liu 2015` | E3 (`L15`, `P24`) | E2/E3 | Gap | 作分层解释与案例验证标签 | `P1` |
| **自然群体变异 / SNP 密度** | 野生株非同义/失活 SNP 密度或 pLoF 代理 | 公共 *S. pombe* 野生分离株重测序（如 Jeffares 等） | E3 (`Fu 2021` $\rho=0.302$) | E2 (`B18`) | **Gap** | 若无现成汇总表，可作 `P1` 选做 | `P1` |

### L5：生物分子网络、复合物与代谢通量层

| 统一特征名 | 定义 / 维度 / 计算工具 | *S. pombe* 专属数据源 | 静态 E/NE | `rate` / 连续 | `lag` / 时间 | 变换 / 混杂警告 | 优先级 |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- | :---: |
| **蛋白复合物成员 & 复合物内度** ★ | 布尔标记、复合物大小、**复合物内度 (`intra_complex_deg`)** vs 复合物间度 | PomBase Macromolecular Complexes / CORUM 同源 / **`Song 2013`** 方法 | E3 (强正：`Z08`, `P24`) | **E1/E2** (`R21`, `C24`, `B21`) | E1 (`G20`) | **必拆出！** 控制它后 PPI 总度相关从 **`0.17 → −0.01`** | `P0` |
| **PPI 经典中心性 & 局部拓扑** | `DC`/`BC`/`CC`/`EC`/`PageRank`/`ECC`/`LAC`/聚类系数（`NetworkX`） | BioGRID / STRING v12 (置信 >800) / **无偏实验子网** | E3 (偏倚高危!) | E2/Gap | **Gap** | `log1p`；**严防文献热度偏倚**（`r=0.52`），必配 25× 度保持重连对照 | `P0` |
| **递归图特征 (`ReFeX`) & 图嵌入 (`node2vec`)** | `ReFeX`（267d 递归邻域聚合）；`node2vec`（64/128d，支持无偏或预测 PPI `FlashPPI`） | *S. pombe* BioGRID/STRING/FlashPPI | E3 (`Azhagesan 2018`, `DeepHE 2020`, `Liao 2026`) | Gap | Gap | 无监督图嵌入在 DeepEP/DeepHE 中稳定击败单标量中心性；**仍需重连对照** | `P1` |
| **遗传互作度 (GI Degree)** ★ | 负/正遗传互作度数（SGA/EMAP） | **`Roguev 2008`** / **`Ryan 2012`** / **`Koch 2012`** | E3 | **E2/E3** (`Koch 2012` 跨酵母预测 $r=0.51$) | **Gap** | 与单突变适合度强相关，需做控适合度检验 | `P0` |
| **代谢网络通量 / 同工酶 / MFG** | FBA 反应必需性、通量值、同工酶缓冲状态、质量流图特征（`COBRApy`） | *S. pombe* 代谢重建（PomBase / SpoMBEL） | E3 (`P04`: 69% vs 6%) | E2 (`D21`, `K16`) | E1 (`G20` 核苷酸 vs 辅因子) | 仅覆盖代谢酶子集（~15%–30% 基因），务必区分 YES vs EMM 培养基 | `P1` |
| **邻域 GO 富集（CLEARER 式）** | STRING **邻居**的 GO Fisher 精确检验 $-\log_{10}(p)$（**不含自身 GO！**） | PomBase GO Slim + STRING 邻居 | E3 (`CLEARER` 3,874d) | Gap | Gap | 需警惕间接致死注释渗漏，**仅用于独立消融对比**，主机制分析禁用 | `P1` |
| **条件表型指纹（非必需对照/迁移）** | 多条件生长敏感度向量（类似 DeepDEP CGP 3,115d） | **`Rodríguez-López 2023` *eLife***（3,509 非必需×98 条件） / `Grech 2019` Hermes | E3 (`DeepDEP`) | E2 (`Grech 2019`) | Gap | 可作非必需基因定量功能指纹，勿混入必需基因“未知”缺失值 | `P1` |

### L6：生物基础大模型预训练表征层（2023–2026 新模态）

| 统一特征 / 模型底座 | 提取方式与精确维度 | 核心物理/生物学盲区诊断 | 典型先验基准（供对齐预期） | 优先级 |
| :--- | :--- | :--- | :--- | :---: |
| **单蛋白 LM：`ESM-2 650M` / `ESM-C 600M` / `ProtT5`** | 冻结提取残基级嵌入（`1,280d` / `1,152d` / `1,024d`）→ 平均池化或 PIC 式多头注意力池化；`ESM-2` 可另抽 Top-20% 接触图（Bingo） | 看不见旁系替补、非编码区与动态环境；`ESM-C 600M` 远端接触 `P@L-LR=0.589` ≈ `ESM-2 3B` | `PIC`: 人 `0.913/0.786`、细胞 `0.857/0.428`、鼠 `0.874/0.306` | `P2` (推荐首个 FM) |
| **全蛋白质组上下文：`ProteomeLM-L`（Layer 8）** | 用冻结 `ESM-C 600M` 编码 *S. pombe* 全部蛋白 → 输入全蛋白质组 Transformer → **取第 8 层嵌入 + 全基因组 Z-score** | 原生捕获旁系备份与复合物共现，但无非编码调控区且无条件/环境信息；真核绝对分弱于原核 | L8 AUC `~0.93`（vs `ESM-C ~0.83`）；留出 *S. cerevisiae* 零样本 AUC `0.81`（召回 46%/NE 10%） | `P2` (最贴合旁系/复合物) |
| **DNA 基因组 LM：`Evo 2 7B`（Layer 26）** | **8 kb 上下文输入 → 仅取 ORF 区域平均池化（第 26 层，`4,096d`）**（`Liao & Thomas 2026` 真菌最佳配方；**禁用末层**） | 探针实锤高度可读 CDS 长（$\rho=0.961$）、`CAI`（`0.909`）、中位 TPM（`0.662`），但难还原酵母同源（`0.349`）、旁系合成致死（`0.356`）、SNP（`0.302`）与表达波动（`0.188`）；且深层存在压缩、人类剪接位点归因审计异常 | 白念珠菌单模态 `0.864/0.582`；**双线性多模态 `0.921/0.709`**；零样本仅 `0.645/0.270` | `P2` (真菌已验证 SOTA) |

### 单列：严格隔离的 `C0` 技术协变量与 `BAN` 禁用泄漏特征

- **`C0` 仅作技术协变量（必须放进 `Model 0`，用于量化伪影占比，禁止当成生物学机制特征）**：
  - `log(CDS_length)`、`log(n_insertions)`、`log(init_depth)`、插入位置相对 CDS 比例（区分核心域 vs C 端柔性截短逃逸）、`dist_to_adj_essential_TSS`（邻近必需基因串扰）。
- **`BAN` 严禁作为从头预测特征（循环/标签泄漏）**：
  - 目标 DIT-HAP 样本自身衍生的转座子统计（`Hits`、`Reads`、`NI`、`HFI`、`promoter Hits`）——**注意**：`Segal 2018`（AUC `0.997`）与 `Fu 2021`（AUC `0.92`）使用 Tn-seq 统计属于“实验判读/跨方法整合”，在 DIT-HAP 中它们只能用来拟合表型 $Y$，绝不可再作为预测 $Y$ 的输入 $X$！
  - 直接基于敲除/致死实验反向标注的**基因级 GO 术语**（如 *viable/inviable* 相关）及 PomBase `viability` 表型字段（若做纯特征预测须完全剥离）。
  - *特别提醒*：跨物种 *S. cerevisiae* 直系同源必需性（`L4`）**允许**进入有监督多模态/机制模型，但必须明确单列“无同源消融对照”，以评估模型对**物种特异必需基因 / 暗基因**的真实预测力。

---

## 模块 3：从统计基线到基础大模型的四级建模方法阶梯

本模块将项目 A 的 6 大方法家族与项目 B 的动力学统计框架融合成一套**循序渐进、每级均设有明确胜出判据的工程阶梯**。核心原则是：**只有当高复杂度模型在严格防泄漏验证集上稳定击败低一级强基线时，才保留其复杂度。**

```mermaid
flowchart TD
    S0["Step 0: 上游表型解耦与质控<br/>(Bosch 两段线性 Student-t + 深度加权似然)"] --> L1["Level 1: 嵌套统计基准 & 线性模型<br/>(Model 0/1/2 + 方差分解 + Elastic Net)"]
    L1 --> L2["Level 2: 传统表格 ML + 概率后验<br/>(RF / XGBoost / LightGBM / NGBoost + SHAP)"]
    L2 --> L3["Level 3: 图表示与多模态深度学习<br/>(node2vec+MLP / GraphSAGE / FlowGAT)"]
    L3 --> L4["Level 4: 生物基础大模型 & 双线性融合<br/>(ESM-C / ProteomeLM L8 / Evo 2 L26 + X光探针)"]
```

### Step 0：上游 DIT-HAP 时间序列动力学解耦与质控

在任何特征关联或预测开始之前，必须先把原始计数矩阵转为稳健、带不确定度的目标变量：

1. **深度加权两段线性贝叶斯模型（主推荐，`Bosch et al., 2021` 范式）**：对每个基因的时间序列 $\log_2 \text{FC}(t)$ 拟合“平台期 → 拐点 `γ`（`depletion lag`）→ 衰减斜率 `β_e`（`depletion rate`）”，采用 **Student-$t$ 似然** 抗离群翘尾（如晚期逃逸突变），并同步输出 **95% HDI 可信区间**。
2. **多层次贝叶斯纵向收缩（高噪声/低插入基因增强，`Stone & Behringer, 2026` 范式）**：对独立插入数少或计数跌至零点附近的短基因实施分层经验贝叶斯收缩，避免极端误差支配下游回归（模拟中区间覆盖率可从传统 $t$ 检验的 `23%` 提升至 `58%`）。
3. **非等权采样深度意识（`Limdi & Baym, 2023` 警示）**：对于强有害/必需基因，低深度下计数过早归零会导致斜率方差膨胀——务必按各时间点独立 reads 深度进行加权似然拟合，严禁直接套用等权 OLS。
4. **必须核查的两个上游诊断量**：① `depletion lag` 与 `depletion rate` 之间的总体 Spearman $\rho$（确认两者实际解耦度）；② 同步生成 `is_ribosome`（并区分单/双拷贝）、`is_mitochondrial`、`is_complex_member` 与 `has_paralog` 四个结构标签。

### Level 1：可解释统计基线与层级方差分解（必做基准）

1. **三层嵌套回归（对“全基因集”和“仅必需基因子集”各跑一遍）**：
   - **`Model 0`（纯技术伪影基线）**：`Y ~ log(CDS_length) + log(n_insertions) + log(init_depth) + rel_insert_pos + dist_to_adj_essential_TSS`。定量汇报多少表观 `lag`/`rate` 方差纯属测序覆盖与长度伪影。
   - **`Model 1`（核心混杂与大模块基线）**：`Y ~ Model 0 + log(protein_abundance) + log(mRNA_abundance) + is_complex_member + is_ribosome + is_mitochondrial`。锁住 E–R 中心混杂与三大强群聚类群。
   - **`Model 2`（单特征独立检验）**：`Y ~ Model 1 + X_candidate`。统一汇报 **增量解释度 $\Delta R^2 = R^2_2 - R^2_1$**、**偏 Spearman $\rho_{\text{partial}}$**、**Bootstrap 95% CI** 与 **BH-FDR $q$ 值**。
2. **VIF 诊断与六大特征块层级方差分解（Hierarchical Variance Partitioning / Commonality Analysis）**：对 `VIF > 5` 的高度共线变量（如 mRNA 丰度、CAI、CSC、蛋白丰度），不要硬看 OLS 单个系数 $p$ 值，而是按 `L1 DNA / L2 mRNA / L3 蛋白 / L4 演化 / L5 网络 / C0 技术` 六大块报告**独立贡献 $R^2$ vs 跨层共享 $R^2$**（直接量化 E–R 共线性占比）。
3. **线性预测基线（`Elastic Net` / `Ridge`）**：对标 `Ahlmann-Eltze et al. (2025)` 与 `Liao & Thomas (2026)` 的严苛基准要求——后续所有 RF、GNN 与大模型必须先证明能稳定超越调优后的线性回归基线。

### Level 2：传统表格机器学习与不确定性建模（策展特征性价比天花板）

参考 **`CLEARER (2021)`**（真核细胞系 AUC `0.955`）、**`Fu et al. (2021)`**（13 策展特征白念珠菌 AUC `0.921 / AP 0.676`）与 **`GeneBayes (2024)`**（NGBoost 概率后验），在策展表格特征上传统树模型通常是最具性价比的主力：

- **特征精简对照实验（防 `Campos 2019` 过拟合）**：对比 **① 精简高信噪比集（`P0`, ~25–40 维）** vs **② 全特征集（`P0+P1`, 含 `protr`/`rDNAse`/邻域 GO）+ 嵌套 CV 内特征筛选（LASSO / Boruta / `shap-hypetune`）**。
- **核心算法组合**：
  1. **`Random Forest` / `XGBoost` / `LightGBM` 回归器**：主损失 MSE 或 Huber（抗离群基因），按 `GroupKFold` 与 `MMseqs2` 双切分调参；若需辅助二分类/四象限分类，同步采用 `Rahimi (2026)` 派生法或带类权重损失。
  2. **`NGBoost` 概率梯度提升回归（`GeneBayes 2024` 范式）**：假设目标服从 `Normal(μ_i, σ_i)`（右偏 `lag` 可用 `LogNormal`），直接输出每个基因的**后验预测均值与 95% 预测区间**，并基于 `param0_importance`（均值）与 `param1_importance`（方差）区分“决定均值高低的特征”和“决定波动不确定性的特征”。
- **可解释归因（必做）**：使用 **SHAP Beeswarm + Dependence + Interaction Plot**，重点排查三类非线性/交互机制：① `t_half_prot` 在 $T_{\text{div}}$ 附近的稀释天花板拐点；② `expression × protein_half_life / essentiality` 的 **RLTO 非线性交互**；③ 旁系序列一致性在 30%–50% 区间的冗余缓冲阈值。

### Level 3：图表示学习与多模态深度学习（检验局部复合物组织信号）

当 Level 2 完成并建立强基线后，验证图拓扑与局部消息传递是否提供**超出标量特征的增量价值**：

- **路线 3A — `node2vec` 图嵌入 + 轻量 MLP（`DeepHE 2020` 范式）**：在 *S. pombe* STRING / BioGRID / GI / 复合物图上做有偏随机游走学出 `64` 或 `128` 维向量（可对照 `FlashPPI` 预测 PPI 图以消除文献研究偏倚），与 `P0` 标准化表格特征拼接后输入带 `LayerNorm` 与 `Dropout (0.2–0.3)` 的 2–3 层 MLP。
- **路线 3B — 归纳子图 GNN（`GraphSAGE` / `GAT`，`EPGAT 2021` / `EssSubgraph 2025` / `Rahimi 2026` 范式）**：使用 2–3 跳邻域采样（防止大图过平滑与内存溢出）和精简节点属性直接回归 `lag` / `rate`。**选型建议**：`Rahimi et al. (2026)` 已证明全局图 Transformer（`GraphGPS`）与局部消息传递（`GraphSAGE`）几乎打平，因此**优先跑简洁可靠的 `GraphSAGE` / `GAT`**，不必盲目堆叠复杂图 Transformer。
- **路线 3C — 代谢质量流图 GAT（`FlowGAT 2024` 范式，仅代谢酶子集）**：利用 `COBRApy` 对 *S. pombe* 基因组尺度代谢模型求解不同培养基（YES 富糖 vs EMM 基本培养基）稳态 FBA 通量，构建有向质量流图（MFG）运行半监督 GAT，验证是否优于纯拓扑或静默 FBA。
- **强制前提**：凡使用生物分子图的 Level 3 模型，**必须通过 25× 度保持重连零模型与 25× 随机网络检验**（详见模块 4）。

### Level 4：生物基础大模型与多模态双线性融合（2025–2026 前沿探索）

结合项目 A 核验过的 6 大基础模型演进规律，按**算力成本从低到高**推荐三条递进路线：

| 路线 | 预训练底座与精确抽取配置 | 融合与下游头 | 优势与最适合检验的问题 |
| :---: | :--- | :--- | :--- |
| **4A** *(首选起步)* | 冻结 **`ESM-C 600M`**（1,152d）或 **`ESM-2 650M`**（1,280d）末/中层残基向量 | Mean Pooling 或 `PIC` 式多头注意力池化 → Ridge / MLP 回归 `lag`/`rate`（可选 `Bingo` 接触图 GAT + FGM 对抗扰动） | 推理最快、显存门槛低；建立单蛋白序列大模型基准 |
| **4B** *(契合旁系/复合物)* | 冻结 `ESM-C 600M` 编码 *S. pombe* 全蛋白质组 → **`ProteomeLM-L` 第 8 层**（全基因组 Z-score） | 2 层 MLP（hidden 2048/256, Dropout 0.3–0.5）或 Ridge 回归 | 原生感知同物种旁系备份与复合物搭档；重点比较相对于 4A 在双拷贝核糖体与多亚基复合物上的误差降幅 |
| **4C** *(真菌已验证 SOTA)* | 冻结 **`Evo 2 7B` 第 26 层（8 kb 上下文，仅 ORF 平均池化，4,096d）** | 复现改造 **`Liao & Thomas (2026)` 双线性多模态架构**：DNA (4,096→16) + 酿酒酵母 `OrthoFinder` 同源特征 (N→16) + `FlashPPI`/`node2vec` PPI (128→16) [可选第 4 路：实测蛋白周转/丰度动态特征 → 16] → **两两 `Bilinear + tanh` 交互层** → 拼接 → Huber/MSE 回归头 | 同时捕获编码语法与调控侧翼；在白念珠菌上已证实 **Bilinear (`0.921/0.709`) > Cross-Attn (`0.915/0.690`) > Concat (`0.904/0.662`)**，且可做单核苷酸归因 |

#### Level 4 必备的两项配套诊断工具（来自 `Liao & Thomas 2026` 教科书范式）
1. **“X 光可还原度探针”（Table 3 范式）**：用冻结的 `ESM-C` / `ProteomeLM` / `Evo 2` 嵌入分别挂独立 MLP 回归每一项核心已知特征（CDS 长度、`CAI`、mRNA 丰度、mRNA 半衰期、蛋白丰度、蛋白半衰期、`dN/dS`、旁系、复合物内度、`lag`、`rate`），输出 Spearman $\rho$ 梯度柱状图。**这是诊断“基础模型到底读懂了哪些动力学机制、又把哪些当成了盲区”的最强工具。**
2. **基序与结构域归因对齐**：对 Q1 急性耗竭代表基因跑 `Captum` / Integrated Gradients 单核苷酸归因（Evo 2）或 `GNNExplainer` 残基接触归因（Bingo），**直接与 DIT-HAP 基因内部不同位置转座子插入的局域表型曲线做交叉印证**（例如定位必需催化结构域 vs 可耐受柔性区）。

---

## 模块 4：统一防泄漏验证协议、混杂控制与评价指标铁律

整合项目 A 的 **5 大 ML/FM 评估陷阱** 与项目 B 的 **8 大动力学混杂陷阱**，以下 **10 条铁律** 是接收项目跑实验与发文章的强制验收清单：

| 序号 | 强制铁律 | 解决的具体陷阱 / 风险 | 实操执行标准 |
| :---: | :--- | :--- | :--- |
| **1** | **双样本空间评估** | 把全基因混训的动力学回归误当成“动力学解释”（实际只学到静态 E/NE） | 任何模型必须同时汇报 **① 全部基因集** 与 **② 仅必需基因子集（Essential-only）** 的独立指标 |
| **2** | **MMseqs2 序列去冗余切分** | 同源/旁系序列泄漏（DeeplyEssential 聚类后 AUC 降 `7.12%`；Rafi 2025 记忆化） | 使用 `MMseqs2` 按 **30%–40% 序列一致性** 聚类，严禁同一基因簇跨训练集与测试集 |
| **3** | **按复合物/GO 分组的 GroupKFold** | 复合物亚基共享高度同步的 `(lag, rate)`，随机拆入训练/测试造成虚假高 $R^2$ | 平行跑一套 **GroupKFold（按 PomBase 蛋白复合物 / 同源家族分组）**，检验跨复合物真泛化 |
| **4** | **严禁只报单一 AUROC 或全局 $r$** | 不平衡 AUROC 虚高；DeepDEP 全局 $r=0.87$ 但逐基因均值仅 `0.18` | 回归报 **Spearman $\rho$ / Pearson $r$ / $R^2$ / $\Delta R^2$ / MAE / MSE**；概率报 **95% 区间覆盖率**；分类报 **AUPRC (AP) / MCC / Precision@$k$** |
| **5** | **多条件任务必拆 Between vs Within** | 混淆“基因间整体高低”与“同基因跨条件波动”（Rahimi 2026 逐基因 ≈ 0） | 若拓展到 YES vs EMM / 药物多条件，强制分报 **`between-gene`** 与 **`within-gene`（逐基因跨条件）** 相关性 |
| **6** | **低阳性率必校准决策阈值** | 烟曲霉（必需率 `5.92%`）默认 `0.50` 漏掉近八成靶点（F1 `0.354 → 0.631`） | 任何派生分类任务按验证集真实基率校准阈值（最大化 MCC/F1 或指定 Recall），绝不死守 `0.50` |
| **7** | **必跑 25× 度保持重连零模型** | 分辨 GNN/PPI 学到的是真实生物组织还是度数分布/文献热度（`r=0.52`） | 凡接入 PPI/GI 图的模型，对比 **25 张度保持重连网络 + 25 张完全随机网络**，并核查**移除显式拓扑节点特征**前后的差异（Rahimi 2026 `0/25` 范式） |
| **8** | **强制剥离技术与稀释天花板** | 基因长度/插入数伪影；蛋白半衰期长于 $T_{\text{div}}$ 被严重右截尾压扁 | 先跑 `Model 0`；同时测试原始 $t_{1/2}$、有效 $t_{1/2,\text{eff}}$ 与短寿命二值（$<2T_{\text{div}}$） |
| **9** | **模块剔除敏感性复核** | 核糖体（极端 E–R 锚点+双拷贝）与线粒体（晚耗竭+发酵缓冲）主导全局相关 | 所有核心相关性与 ML 结果均加跑 **① 剔除核糖体** 与 **② 剔除线粒体** 两份敏感性对照表 |
| **10** | **强制留一模态与融合方式消融** | 无法分辨新特征/大模型是否真的带来净增益 | 多模态模型必跑 `−特征组 / −FM / −同源 / −PPI` 留一消融 + `Concat vs Cross-Attn vs Bilinear` 对比 |

---

## 模块 5：面向 *S. pombe* DIT-HAP 的六阶段落地实施路线图

### 5.1 六阶段工程推进表（含核心依赖与 Go/No-Go 验收门槛）

| 阶段 | 核心任务与交付产物 | 推荐工具栈 | 验收门槛（Go / No-Go） |
| :---: | :--- | :--- | :--- |
| **Phase 1**<br/>*(第 1 周)*<br/>表型提取与质控 | 跑 Step 0 贝叶斯两段线性/收缩模型提取每个基因的 `lag`、`rate`、95% HDI；产出 `C0` 协变量；检查 `lag` vs `rate` 相关性与 **8 大 *S. pombe* 模块锚点**（见 5.3 节） | `pymc` / `numpyro` / `scipy` / `pandas` / `loguru` | `lag` 与 `rate` 重复性达标；明确 `Model 0` 解释的技术方差上限 |
| **Phase 2**<br/>*(第 1–2 周)*<br/>6 层特征宽表 | 从 PomBase、`Eser 2016`、`Sun 2012`、`Marguerat 2012`、`Christiano 2014`、`Harigaya 2016`、`Harnqvist 2021`、`Grech 2019`、`Koch 2012` 等抓取并拼接 `L1–L5`（`P0` 优先）；完成 `log1p`、$t_{1/2,\text{eff}}$ 与 `VIF` 聚类诊断 | `biopython`（序列解析）、`CodonW`、`MMseqs2`、`OrthoFinder`、`networkx` | 生成缺失率报表与 `feature_schema.json`；严格隔离 `C0` 与 `BAN` 列 |
| **Phase 3**<br/>*(第 2–3 周)*<br/>机制检验与假设验证 | 逐条检验 **H1–H12**（见 5.2 节）；跑 `Model 0/1/2` 偏相关 + **6 块层级方差分解**；独立复核“剔除核糖体/线粒体”与“低覆盖短基因”敏感性 | `statsmodels` / `pingouin` / `scikit-learn` | 锁定在控制 E–R 与长度后依然 FDR 显著的独立特征清单 |
| **Phase 4**<br/>*(第 3–4 周)*<br/>经典 ML 与概率建模 | 在 `MMseqs2` 与 `GroupKFold` 双切分下训练 `Elastic Net` → `RF/XGBoost/LightGBM` → `NGBoost`；对比 `P0` 精简集 vs 筛选后 `P0+P1`；输出 SHAP 交互与 RLTO 依赖图 | `scikit-learn` / `xgboost` / `lightgbm` / `ngboost` / `shap` | 确立必须被后续 DL/FM 超越的“诚实强基线”分数与 95% 区间覆盖率 |
| **Phase 5**<br/>*(第 4–6 周)*<br/>GNN 与基础大模型 | ① `node2vec+MLP` 与 `GraphSAGE` + **25× 度保持重连对照**；② 冻结 `ESM-C 600M` / `ProteomeLM-L L8` / `Evo 2 7B L26`（8 kb ORF 平均池化）提取嵌入；③ 跑 **X 光可还原度探针**与 **双线性多模态融合**；④ 对 Q1 代表基因跑单核苷酸/结构域归因 | `torch` / `torch-geometric` / `esm` / `transformers` / `captum` | 明确回答“FM 嵌入相对 `P0` 策展特征的净 $\Delta R^2 / \Delta\rho$ 在哪里”与“FM 盲区清单” |
| **Phase 6**<br/>*(实验闭环)*<br/>正交因果验证 | 从 Q1–Q4 精选 12–20 个代表基因开展：① **AID2 瞬时降解 vs DIT-HAP 对照**（区分蛋白池稀释滞后 vs 下游生理滞后）；② **单细胞延时显微**（区分全体一致滞后 vs 异步逃逸，区分抑菌 vs 裂解）；③ **旁系双扰动与复合物伙伴共降解监测** | `Kanke 2011` / `Yesbolatova 2020` AID2 体系、延时显微 | 将统计相关推进为可发表的因果机制闭环 |

### 5.2 面向 *S. pombe* DIT-HAP 的 12 条可直接检验假设矩阵（H1–H12）

| 编号 | 科学假设 | 目标 | 预期方向 | 核心依据与检验关键 |
| :---: | :--- | :---: | :---: | :--- |
| **H1** | 短寿命必需蛋白（$t_{1/2} \lesssim T_{\text{div}}$）具有显著更短 `lag` | `lag` | 负 | `Christiano 2014`；必须用 $t_{1/2,\text{eff}}$ 或二值指示规避右截尾 |
| **H2** | **RLTO 反直觉假说**：低表达必需基因可能因高安全过丰度而具更长 `lag` | `lag` | U 型 / 负交互 | `Choi 2024`；在 SHAP 中检验 `expr × essentiality/half-life` |
| **H3** | 过程排序遵循 **能源/dNTP/核糖体 > DNA 复制 > 转录 > 隔膜/细胞壁** | `lag` & `rate` | 递增 | `Gallagher 2020`；PomBase GO 模块置换检验 |
| **H4** | 线粒体核糖体与 OXPHOS 在富糖 YES 下呈显著**超长 `lag` / 晚耗竭** | `lag` | 强正 | `Rahman 2021`；标出 `is_mitochondrial` 并预留呼吸条件对照 |
| **H5** | 多亚基必需复合物成员比单体必需基因具有更陡峭 `rate` | `rate` | 正 | `Keren 2016`、`Messner 2023`；控丰度后比较 |
| **H6** | 高相似度旁系同源基因同时具有更长 `lag` 与更慢 `rate` | `lag` / `rate` | 正 / 负 | `Dede 2020`；按一致性分箱（`singleton / 30% / 50%`） |
| **H7** | 控制复合物内度后，PPI 总度对 `lag`/`rate` 的预测力显著衰减 | `rate` | 大幅衰减 | `Song 2013`、`Zotenko 2008`；直接绘制偏相关前后对照 |
| **H8** | 控制表达水平后，`dN/dS` 对 `rate` 仍具弱–中正相关，对 `lag` 近零 | `rate` / `lag` | 弱正 / 零 | `Xia 2009`、`Harnqvist 2021`；严格 E–R 偏相关 |
| **H9** | 高遗传互作度（GI degree）预测更高 `depletion rate` | `rate` | 正 | `Koch 2012`（*S. pombe* SGA/EMAP） |
| **H10** | **mRNA 半衰期**仅在极端稳定转录本或弱抑制下延长 `lag`（填补 `0/8` 空白！） | `lag` | 弱–中正 | 交叉对比 `Eser 2016` (12 min) 与 `Sun 2012` (59 min) |
| **H11** | 基因物理长度与 `lag`/`rate` 的表观相关在控 `n_insertions` 后基本归零 | `lag` / `rate` | → 零 | `Warringer 2006`、`Chao 2016` |
| **H12** | **同复合物亚基共享高度同步的 `(lag, rate)` 动力学指纹** | `(lag, rate)` | 类内方差显著低 | 检验类内欧氏/余弦距离 vs 随机匹配（可用于注释未知基因） |

### 5.3 裂殖酵母 *S. pombe* 八大功能模块先验预期锚点（Phase 1 快速体检标尺）

| 功能模块 | 预期象限 | 关键机制与 *S. pombe* 专属排查陷阱 |
| :--- | :---: | :--- |
| **1. 核糖体与翻译机器** | Q1（单拷贝）/ 偏 Q4（双拷贝） | 占蛋白质量高故 $o \approx 1$（`Gallagher`: 2.9 h）；***S. pombe* 大量成对旁系复制，必按单/双拷贝分层！** 又是极端 E–R 锚点 |
| **2. 线粒体翻译 / OXPHOS** | Q4（富糖发酵） | 多线粒体拷贝 + 膜蛋白高稳定性 + 葡萄糖发酵缓冲（`Rahman 2021`），需独立高亮 |
| **3. 氨酰 tRNA 合成酶 (aaRS)** | Q1–Q2（3.3 h） | 重点对照 **胞质 aaRS vs 线粒体 aaRS vs 双功能共用 aaRS** 的 `lag` 分化 |
| **4. 铁硫簇 (Fe-S) 生物发生** | Q1–Q2（3.4 h） | 上游支架（ISC/CIA）失活导致复制/修复/呼吸多通路级联崩溃（表观高 Hill 系数） |
| **5. DNA 复制 / 动粒 / 有丝分裂** | Q2（复制 3.7 h） / Q2–Q4（动粒） | 长 G2 期（~70% 2C）+ 低拷贝稳定着丝粒驻留池可能延迟耗竭，跌破阈值后发生有丝分裂灾难 |
| **6. RNA Pol II / 剪接体** | Q2（~4.4 h） | *S. pombe* >43% 基因含内含子，剪接体失活迅速阻断核心核糖体与生长基因成熟 mRNA |
| **7. 隔膜 / 细胞壁 (`cdc` 类)** | Q4（~6.9 h，最慢） | **高危“DNA 拷贝数与活细胞数解耦伪影”！** 丧失隔膜仍可核分裂/伸长维持 reads 信号，必辅以显微核查 |
| **8. 代谢生物合成通路** | 横跨 Q1 → Q4 | 消耗/库存比主导：**核苷酸（2.5–3.4 h）≫ 氨基酸（3.2–4.3 h）≫ 微量辅因子（4.5–6.3 h）**；留意 YES vs EMM 切换 |

---

## 模块 6：发表级可视化图件总蓝图（Fig. 1–Fig. 6）

融合项目 B 的 6 大相关性作图范式与项目 A 的建模评估图型，规划 **6 张互补无冗余的核心主图**：

| 图序 | 核心主题 | 推荐图型与坐标/分层设计 | 对标经典原图 | 核心统计标注要求 |
| :---: | :--- | :--- | :--- | :--- |
| **Fig. 1** | **双参数解耦与模块光谱** | 左：代表性基因两段线性贝叶斯拟合轨迹（含 95% HDI）；中：`lag × rate` 二维象限散点；右：30+ PomBase 过程排序箱线/抖动图 | `Bosch 2021 Fig.2–3` + `Gallagher 2020 Fig.3–4` | `lag` vs `rate` 总体 $\rho$、中位数与 IQR、Q1–Q4 占比 |
| **Fig. 2** | **全特征 × 表型全景扫描** | 多特征点阵气泡图（颜色=方向、点大小=中位 Z-score 或 $\log_2$ 富集）：X 轴 = `Fast vs Slow rate` / `Short vs Long lag` / `Ess vs NE` / `剔除核糖体-线粒体`，Y 轴 = `L1–L5` 核心特征 | **`Pons 2024 Fig. 1C`**（本领域信息密度最高范式） | `Mann–Whitney U` / `Fisher`，$p<0.05$ 且 `FDR<10%` |
| **Fig. 3** | **混杂剥离与独立驱动力** | 左：特征共线性聚类热图 + VIF；中：偏相关森林图（对比控制 `Model 0` / `Model 1` 前后 $\rho$ 与 `total_deg` vs `intra_complex_deg`）；右：6 大特征块层级方差分解堆叠/UpSet 图 | `Xia 2009 Fig. 4` + `Song 2013 Fig. 2` | `Bootstrap 95% CI`、$\Delta R^2$、共享 vs 独立方差比例 |
| **Fig. 4** | **周转天花板、RLTO 与 SHAP 机制** | 左：小提琴/散点回归（**蛋白半衰期 $t_{1/2,\text{eff}}$ vs mRNA 半衰期 `0/8` 空白突破 vs 丰度 vs `dN/dS`**）；中：分箱非线性曲线（按 `lag`/`rate` 排名分箱）；右：SHAP Beeswarm & `expr × t_half` 交互依赖图 | `Bosch 2021 S2I–J/S4A` + `Bertomeu 2018 Fig. S4` | 原始 vs 有效半衰期 $R^2$ 对比、短寿命分段检验 $p$ |
| **Fig. 5** | **四级模型阶梯与重连零模型** | 左：Level 1–4 在 `MMseqs2` 与 `GroupKFold` 双切分下的 `Spearman ρ / R² / AUPRC` 对比（全基因 vs 仅必需）；中：**25× 度保持重连 + 25× 随机网络零模型分布**；右：留一模态消融 & `Concat/Cross-Attn/Bilinear` 对比 | **`Rahimi 2026 Fig. 2–3`** + **`Liao 2026` 消融图** | Nadeau–Bengio 或配对检验 $z$ 值与 `x/25` 超越计数 |
| **Fig. 6** | **大模型 X 光透视与闭环验证** | 左：冻结 FM 嵌入回归各已知特征 + `lag`/`rate` 的 **Spearman $\rho$ 可还原度梯度图**；中：`RPC10` 等 Q1 基因的 **单核苷酸/结构域归因 vs DIT-HAP 内部插入轨迹对齐**；右：AID2 瞬时降解 vs DIT-HAP `lag` 对比与单细胞残余分裂分布 | **`Liao 2026 Table 3 & Fig. 4`** + `Kanke/Choi` 验证图 | 探针 $\rho$、基序富集 Fisher $p$、AID2 `Δlag` |

---

## 模块 7：两项目已核实的关键文献勘误与避坑备忘录

在将本报告传递至新项目时，请务必保留以下 **8 条已核实的原刊勘误**，避免二手摘要误差进入代码或手稿：

1. **`Pons & van Leeuwen (2024, LSA)` 的半衰期指标**：原文 Fig. 1C 中的 `half-life` 与 `degradation rate` 引自 `Belle 2006` 和 `Christiano 2014`，**均为蛋白层指标而非 mRNA 半衰期**；因此 `mRNA half-life × Essentiality` 仍为 **`0/8` 领域空白**。
2. **`Bosch et al. (2021, Cell)` 的丰度解释度**：Fig. S2I（mRNA vs VI）为 **`R² = 0.02`**，Fig. S2J（蛋白 vs VI）为 **`R² = 0.08`**。
3. **`Messner et al. (2023, Cell)` 的原刊图面/图注差异**：Fig. S3A 图面标注随机森林预测生长速率为 **`R² = 0.66`**，而对应图注正文写作 **`R² = 0.68`**，引用时宜并列说明。
4. **`Liao & Thomas (2026, PMC13622507)` 的“两个 `0.921` AUROC”**：白念珠菌 5 折 CV 中，**Fu et al. (2021) 13 策展特征 MLP** 是 `AUROC 0.921 / AUPRC 0.676`，而 **Evo 2 + 同源 + 预测 PPI 双线性多模态** 是 `AUROC 0.921 / AUPRC 0.709`——真正拉开差距的是 **`AUPRC`（`+0.033`）**；另单模态 `Evo 2-MLP` 在配对 $t$ 检验表中为 `0.864 / 0.582`，容量表 `256→16` 配置为 `0.865 / 0.581`。
5. **`Cheng / Xu et al. (2013, PMC3880044)` 特征维数**：部分早期简表误记为 28 维，经核对原文 Table 1 精确为 **`16` 维**。
6. **`DeepEP (2019, PMC6886168)` vs `MBIEP (2021, pmid:30736002)`**：`DeepEP` **不含**亚细胞定位（仅 64d `node2vec` + `1×3×12` 时序表达 CNN）；`11` 维亚细胞定位 one-hot + BiLSTM 出现在同一团队后续的 **`MBIEP`** 中。
7. **`Deng et al. (2011, PMC3035443)` Table 2 印刷笔误**：正文明确说明移除了与 `CAI`/`Fop` 高共线的 `CBI`、保留 `CAI` 与 `Nc`，但原文 Table 2 误印为 `CBI` 并把 `Nc` 误标为疏水性。
8. **`Rodríguez-López et al. (2023, PMC10547477)` 期刊名称**：项目 A `literature_catalog.csv`（`R088`）曾误标为 *Nature Genetics*，经核实 `PMC10547477` 实刊为 ***eLife*** (`12:RP88229`, `doi:10.7554/eLife.88229`)。

---

## 模块 8：去冗余统一核心参考文献索引

*(合并项目 A 与项目 B，按功能主题分组，严格去重；所有条目均保留已核验标识符。)*

### A. 概念框架、数据库与 *S. pombe* 专有组学资源
- **Giaever et al. (2002)**, *Nature* — 酿酒酵母 YKO 缺失库 [`doi:10.1038/nature00935`]
- **Baba et al. (2006)**, *Mol Syst Biol* — 大肠杆菌 Keio 缺失库 [`doi:10.1038/msb4100050`]
- **Lackner et al. (2007)**, *Mol Cell* — *S. pombe* 翻译与调控层定量图谱 [`doi:10.1016/j.molcel.2007.03.002`]
- **Kim et al. (2010)**, *Nat Biotechnol* — *S. pombe* 全基因组缺失库（26.1% 必需，内含子 33% vs 21%） [`doi:10.1038/nbt.1628` / `PMC3962850`]
- **Marguerat et al. (2012)**, *Cell* — *S. pombe* 增殖/静息期绝对定量转录组与蛋白质组 [`doi:10.1016/j.cell.2012.09.019`]
- **Sun et al. (2012)**, *Genome Res* — 双酵母 cDTA 动态转录组对比 [`doi:10.1101/gr.130161.111`]
- **Carpy et al. (2014)**, *Mol Cell Proteomics* — *S. pombe* 细胞周期绝对蛋白组与磷酸化组 [`doi:10.1074/mcp.M113.035824`]
- **Christiano et al. (2014)**, *Cell Rep* — 双酵母 SILAC 蛋白半衰期（*S.p.* 12.0 h / *S.c.* 8.8 h） [`doi:10.1016/j.celrep.2014.10.065` / `PMC4526151`]
- **Eser et al. (2016)**, *Mol Syst Biol* — *S. pombe* 4tU-Seq mRNA 代谢动力学（半衰期 12 min） [`PMC4770384`]
- **Harigaya & Parker (2016)**, *BMC Genomics* — *S. pombe* 密码子最优性与 mRNA 稳定性（CSC） [`doi:10.1186/s12864-016-3237-6` / `PMC5101800`]
- **Bartha et al. (2018)**, *Nat Rev Genet* — 人类基因必需性概念框架 [`doi:10.1038/nrg.2017.75`]
- **Rancati et al. (2018)**, *Nat Rev Genet* — 条件性与定量基因必需性理论框架 [`pmid:29033457`]
- **Grech et al. (2019)**, *Mol Biol Evol* — *S. pombe* Hermes 饱和转座子适应度景观 [`doi:10.1093/molbev/msz113`]
- **Takeda et al. (2019)**, *Cell Rep / bioRxiv* — *S. pombe* 15 个新可绕过必需基因 [`PMC6877344`]
- **Cacheiro et al. (2020)**, *Nat Commun* — 小鼠/人类 FUSIL 五档必需性谱 [`doi:10.1038/s41467-020-14284-2`]
- **Gurumayum et al. (2021)**, *Nucleic Acids Res* — OGEE v3 [`PMC7779042`]
- **Luo et al. (2021)**, *Nucleic Acids Res* — DEG 15 [`PMC7779065`]
- **Harnqvist et al. (2021)**, *J Mol Evol* — *S. pombe* 序列保守性多变量回归 [`doi:10.1007/s00239-021-10028-y`]
- **Dempster et al. (2021)**, *Genome Biol* — Chronos 群体动力学 CRISPR 评分 [`doi:10.1101/2021.02.25.432728`]
- **Cacheiro & Smedley (2023)**, *Mamm Genome* — 跨物种与多层级必需性视角 [`doi:10.1007/s00335-023-09984-1` / `PMC10382395`]
- **Rodríguez-López et al. (2023)**, *eLife* — *S. pombe* 3,509 非必需×98 条件表型组 [`doi:10.7554/eLife.88229` / `PMC10547477`]
- **Ishikawa et al. (2024)**, *J Cell Biol* — 覆盖 ~98% *S. pombe* 必需基因的阵列 CRISPRi 库 [`doi:10.1083/jcb.202404085`]
- **Carme et al. (2026)**, *Genetics* — PomBase 2026 数据库更新 [`doi:10.1093/genetics/iyag001`]

### B. 时间分辨动力学、剂量缓冲与因果验证标杆（E1 / E2）
- **Kanke et al. (2011)**, *BMC Cell Biol* — *S. pombe* AID 生长素诱导蛋白耗竭系统 (`12:8`)
- **Liu et al. (2015)**, *Cell* — 酵母 9% 必需基因可进化绕过与蛋白半衰期差异 [`doi:10.1016/j.cell.2015.10.069`]
- **Keren et al. (2016)**, *Cell* — 酵母表达–适合度曲率、噪声禁区与化学计量 [`doi:10.1016/j.cell.2016.07.024`]
- **Tzelepis et al. (2016)**, *Cell Rep* — 人类 AML 时间序列 CRISPR 早/晚掉线 [`doi:10.1016/j.celrep.2016.09.079` / `PMC5081405`]
- **Ishikawa et al. (2017)**, *Nat Commun* — 复合物亚基翻译后剂量补偿 [`PMC5266272`]
- **Quandt et al. (2018)**, *PeerJ* — 局部 GC 含量调控翻译速度与蛋白折叠适应度 [`doi:10.7717/peerj.4286` / `PMC5774297`]
- **Sun et al. (2018)**, *PLoS Biol* — 细菌有效多倍体与 3–4 代隐性表型延迟 [`doi:10.1371/journal.pbio.2004644` / `PMC5839593`]
- **Hausser et al. (2019)**, *Nat Commun* — 中心法则速率的经济—精确权衡 [`PMC6325141`]
- **Gallagher et al. (2020)**, *PNAS* — TFNseq 排序 45 个必需细菌过程耗竭时间 [`doi:10.1073/pnas.2001507117`]
- **Jost et al. (2020)**, *Nat Biotechnol* — 错配 sgRNA CRISPRi 连续滴定表达 [`doi:10.1038/s41587-019-0387-5`]
- **Dede et al. (2020)**, *Genome Biol* — 多重 enCas12a 旁系同源冗余缓冲 [`PMC7558751`]
- **Yesbolatova et al. (2020)**, *Nat Commun* — AID2 急性蛋白降解技术 [`doi:10.1038/s41467-020-19532-z`]
- **Bosch et al. (2021)**, *Cell* — 结核分枝杆菌 CRISPRi 脆弱性（`VI`、两段线性 Student-$t$、`dN/dS`） [`doi:10.1016/j.cell.2021.06.033` / `PMC8382161`]
- **Donati et al. (2021)**, *Cell Syst* — 代谢酶敲低后的底物积聚与数小时缓冲 [`doi:10.1016/j.cels.2020.10.011`]
- **Mathis et al. (2021)**, *eLife* — 细菌基因表达滴定曲线非线性与环境效应 [`PMC7797047`]
- **Rahman et al. (2021)**, *Mol Syst Biol* — 人类 CRISPR 线粒体晚掉线与蛋白稳定性偏差 [`doi:10.15252/msb.202010013` / `PMC8138267`]
- **Silvis et al. (2021)**, *mBio* — *E. coli* CRISPRi lag time 与核糖体操纵子长度 [`PMC8510551`]
- **Gonçalves et al. (2022)**, *Cancer Cell* — 949 株肿瘤蛋白质组与依赖性关联 [`PMC9387775`]
- **Limdi & Baym (2023)**, *J Mol Evol* — 有害 vs 近中性突变的混合测序采样权衡 [`doi:10.1007/s00239-023-10110-7`]
- **Messner et al. (2023)**, *Cell* — 全基因组敲除蛋白质组与 RF 预测生长率 [`PMC7615649`]
- **Choi et al. (2024)**, *PMC* — RLTO 模型与蛋白过丰度（中位 `7-fold`）驱动生长稳健性 [`PMC11383435` / `pmid:39253634`]
- **Pons & van Leeuwen (2024)**, *Life Sci Alliance* — 可豁免必需基因（DE/CE/NE）21 特征荟萃分析 [`doi:10.26508/lsa.202302192`]
- **Stone & Behringer (2026)**, *bioRxiv* — 贝叶斯纵向 RB-TnSeq 时间分辨适应度模型 [`doi:10.64898/2026.02.11.703069`]

### C. 经典特征工程与传统机器学习标杆
- **Papp et al. (2004)**, *Nature* — 酵母代谢网络同工酶与条件冗余 [`doi:10.1038/nature02636`]
- **Gustafson et al. (2006)**, *BMC Genomics* — 谱系保留率与朴素贝叶斯 [`PMC1624830`]
- **Seringhaus et al. (2006)**, *Genome Res* — 真菌 14 维纯序列特征预测 [`PMC1557763`]
- **Deng et al. (2011)**, *Nucleic Acids Res* — 4 远缘细菌 13 维跨物种预测（AUC 0.86–0.93） [`PMC3035443` / `doi:10.1093/nar/gkq784`]
- **Cheng / Xu et al. (2013)**, *BMC Genomics* — 21 物种 16 维加权 NB [`PMC3880044`]
- **Lloyd et al. (2015)**, *Plant Cell* — 拟南芥/水稻复制、表达与综合网络特征 [`PMC4568498` / `doi:10.1105/tpc.15.00051`]
- **Guo et al. (2017)**, *Bioinformatics* — `Pheg` 纯 DNA $k$-interval Z-curve [`PMC7110051` / `doi:10.1093/bioinformatics/btx055`]
- **Kabir et al. (2017)**, *PLoS One* — 小鼠发育必需基因 75 项特征 [`PMC5451031`]
- **Liu et al. (2017)**, *PLoS ONE* — 31 细菌 LASSO 特征筛选与 Hurst 指数 [`PMC5373589` / `doi:10.1371/journal.pone.0174638`]
- **Nigatu et al. (2017)**, *BMC Bioinformatics* — 91 维无对齐信息论纯序列特征 [`PMC5679510` / `doi:10.1186/s12859-017-1884-5`]
- **Azhagesan et al. (2018)**, *PLoS Comput Biol* — 27 物种 597 维（含 `ReFeX` 267d） [`PMC6292609`]
- **Bertomeu et al. (2018)**, *Mol Cell Biol* — CRISPR 连续排位分箱与泛谱系 `UE/LE/NE` [`doi:10.1128/MCB.00302-17`]
- **Segal et al. (2018)**, *mBio* — 白念珠菌 Tn-seq + RF（`NI`/`HFI`, AUC `0.997`） [`PMC6212825` / `doi:10.1128/mBio.02048-18`]
- **Campos et al. (2019)**, *Comput Struct Biotechnol J* — 6 真核 9,920 维 `protr` 特征基准 [`PMC6607062`]
- **Beder et al. (2021)**, *NAR Genom Bioinform* — `CLEARER`（41,635d，拆分 CEG/OEG，人 `0.955` / LOO `0.744`） [`PMC8634067` / `doi:10.1093/nargab/lqab110`]
- **Fu et al. (2021)**, *Nat Commun* — 白念珠菌 13 策展特征 RF 与 GRACEv2 湿实验闭环 [`doi:10.1038/s41467-021-26850-3`]

### D. 深度学习、GNN、定量癌症依赖与群体概率约束
- **Tsherniak et al. (2017)**, *Cell* — DepMap 癌细胞依赖图谱 [`PMC5667678`]
- **Zeng et al. (2019)**, *BMC Bioinformatics* — `DeepEP`（64d `node2vec` + 表达 CNN） [`PMC6886168`]
- **Hasan & Lonardi (2019/2020)**, *BMC Bioinformatics* — `DeeplyEssential`（89d 纯序列 DNN + OrthoMCL 泄漏量化） [`PMC7525945`]
- **Zhang, Xiao & Xiao (2020)**, *PLoS Comput Biol* — `DeepHE`（89d 序列 + 64d `node2vec` 加权 MLP） [`PMC7521708` / `doi:10.1371/journal.pcbi.1008229`]
- **Chiu et al. (2021)**, *Sci Adv* — `DeepDEP`（5 路编码器回归 CERES + CGP 指纹） [`PMC8378822` / `doi:10.1126/sciadv.abh1275`]
- **Dempster et al. (2020)**, *bioRxiv* 预印本 — 基因表达对癌细胞脆弱性预测力强于基因组变异 [`doi:10.1101/2020.02.21.959627`]
- **Schapke et al. (2021/2022)**, *IEEE/ACM TCBB* — `EPGAT`（PPI 图注意力网络） [`doi:10.1109/TCBB.2021.3054738`]
- **Zeng et al. (2021)**, *IEEE/ACM TCBB* — `MBIEP`（BiLSTM + 11d 亚细胞定位） [`doi:10.1109/TCBB.2020.2983958` / `pmid:30736002`]
- **Hasibi et al. (2024)**, *npj Syst Biol Appl* — `FlowGAT`（代谢质量流图 + GAT） [`doi:10.1038/s41540-024-00348-2` / `PMC10917767`]
- **Zeng et al. (2024)**, *Nat Genet* — `GeneBayes`（NGBoost 经验贝叶斯回归 $s_{\text{het}}$） [`doi:10.1038/s41588-024-01820-9` / `pmid:38977852`]
- **Wen et al. (2025)**, *GigaScience* — `EssSubgraph`（归纳 3 跳子图 GraphSAGE） [`doi:10.1093/gigascience/giaf136` / `PMC12690466`]

### E. 生物基础大模型（2023–2026）
- **Lin et al. (2023)**, *Science* — `ESM-2` 单蛋白语言模型底座 [`doi:10.1126/science.ade2574`]
- **Ma et al. (2023)**, *Brief Bioinform* — `Bingo`（ESM-2 + 接触图 GAT + 对抗训练） [`PMC10753293` / `doi:10.1093/bib/bbad472`]
- **Theodoris et al. (2023)**, *Nature* — `Geneformer` 单细胞排序基础模型 [`doi:10.1038/s41586-023-06139-9`]
- **EvolutionaryScale (2024/2026)**, Open-Weight / preprint — `ESM-C`（600M ≈ ESM-2 3B） [`doi:10.64898/2026.06.03.729735`]
- **Kang et al. (2025)**, *Nat Comput Sci* — `PIC`（解耦 `hPES`/`mPES`/`cPES` 三层级 PLM） [`doi:10.1038/s43588-024-00733-1` / `pmid:39604646`]
- **Malbranke, Zalaffi & Bitbol (2025)**, *PNAS* — `ProteomeLM`（全蛋白质组上下文 + Polar Loss） [`PMC13214046` / `doi:10.1073/pnas.2524201123`]
- **Brixi et al. (2026)**, *Nature* — `Evo 2`（OpenGenome2 >8.8T nt, StripedHyena 2 1M bp） [`PMC13128491` / `doi:10.1038/s41586-026-10176-5`]
- **Liao & Thomas (2026)**, *bioRxiv / PMC* — `Evo 2` 真菌层/窗消融、13 特征透视、双线性融合（`0.921/0.709`）与 *RPC10* 归因 [`PMC13622507` / `doi:10.64898/2026.09.03.749190`]

### F. 混杂、共线性、数据泄漏与零模型审计方法学
- **Warringer & Blomberg (2006)**, *BMC Evol Biol* — 酵母蛋白长度与表达/进化速率共线性 [`PMC1560397`]
- **Yu et al. (2008)**, *Science* — 无偏 Y2H vs 文献汇编 PPI 偏倚审计 [`doi:10.1126/science.1158684`]
- **Zotenko et al. (2008)**, *PLoS Comput Biol* — ECOBIMs 必需功能模块假说（Y2H `0.10` vs LC `0.37`） [`PMC2467474` / `doi:10.1371/journal.pcbi.1000140`]
- **Xia et al. (2009)**, *PLoS Comput Biol* — 酵母进化速率 16+ 基因组变量 E–R 混杂解析 [`PMC2688033`]
- **Gout et al. (2010)**, *PLoS Genet* — 表达水平、杂合子剂量敏感与蛋白进化速率 [`PMC2869310`]
- **Koch et al. (2012)**, *Genome Biol* — 双酵母遗传互作度（GI degree）跨物种保守规则 [`doi:10.1186/gb-2012-13-7-r57` / `PMC3491379`]
- **Song, Singh & Roth (2013)**, *PLoS Comput Biol* — 控制复合物内度后总度—必需性相关归零（`0.17 → −0.01`） [`PMC3578755` / `doi:10.1371/journal.pcbi.1002910`]
- **Bernett et al. (2024)**, *Nat Methods* — 生物机器学习防数据泄漏核查清单 [`pmid:39122953`]
- **Ahlmann-Eltze, Huber & Anders (2025)**, *Nat Methods* — 单细胞基础模型扰动预测基准（`0/7` 超线性/加和基线） [`PMC12328236` / `doi:10.1038/s41592-025-02772-6`]
- **Rafi et al. (2025)**, *bioRxiv* — 基因组语言模型同源记忆化审计 [`doi:10.1101/2025.01.22.634321`]
- **Rahimi et al. (2026)**, *Bioinform Adv* — 25× 度保持重连零模型审计与基因间/基因内泛化鸿沟 [`PMC13817455` / `doi:10.1093/bioadv/vbag344`]
