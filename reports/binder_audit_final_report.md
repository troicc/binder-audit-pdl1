# PD-L1 (`4ZQK`) De Novo Binder Design — 三范式端到端 `binder-audit` 终期科学审计报告 (v2.0)

> **靶点**：人源 PD-L1 胞外 IgV 结构域（PDB `4ZQK` Chain A，残基 `18–132`，`115 aa`，天然 PD-1 结合界面热点 `Ile54 (A54)` / `Tyr56 (A56)` / `Met115 (A115)`，分子内二硫键 `Cys40–Cys114` 全程 `2.03–2.04 Å` 完整）  
> **三范式流水线**：Stage 1A（`RFdiffusion + SolubleMPNN`）& Stage 1B（`BindCraft`）& Stage 1C（`NVIDIA BioNeMo Proteina-Complexa` 流匹配裸先验 `reward_model=null` + `SolubleMPNN` 因果消融，共评估 `505` 条序列）→ Stage 2A（`Boltz-2`，`n = 68`）→ Stage 2B（`AlphaFold3`，`n = 23`）→ Stage 3（`OpenMM 8+` `12 × 10 ns` 显式水 MD，27 邻格最小镜像 PBC 精确解包）  
> **数据完整性**：全量原始指标 CSV、结构、轨迹与渲染脚本均已 100% 开源同步至仓库 [`data/`](../data/) 与 Google Drive `MyDrive/binder_audit/runs/`。

---

## 一、全流程执行漏斗与三范式设计前提

```mermaid
flowchart LR
    T["Target: hPD-L1 4ZQK A18–132<br/>Hotspots: A54, A56, A115<br/>Cys40–Cys114 intact"] --> S1A["Stage 1A: RFdiffusion<br/>50 BBs × 4 SolubleMPNN<br/>= 200 seqs (~3.0 CU L4)"]
    T --> S1B["Stage 1B: BindCraft<br/>33 full trajs / 155 MPNN<br/>→ 18 Accepted (~35.0 CU A100)"]
    T --> S1C["Stage 1C: Proteina-Complexa FM<br/>50 Self + 100 MPNN Ablation<br/>= 150 seqs (~0.98 CU A100)"]
    S1A -->|"AF2 Top 25 (0 Cys)"| S2A["Stage 2A: Boltz-2 (n = 68)<br/>Target Full MSA + Diffusion<br/>Exact Dunbrack ipSAE_min"]
    S1B -->|"All 18 Accepted (0 Cys)"| S2A
    S1C -->|"Top 25 0-Cys Self"| S2A
    S2A -->|"Balanced Top 23 (8 RFD + 7 BC + 8 FM)"| S2B["Stage 2B: AF3 Server (n = 23)<br/>Dunbrack ipSAE_min<br/>+ AF3 ↔ Boltz-2 3D Pose RMSD"]
    S2B -->|"Balanced Top 12 (4 RFD + 4 BC + 4 FM)"| S3["Stage 3: OpenMM 8+ MD<br/>12 × 10 ns Explicit TIP3P<br/>27-Neighbor PBC Unwrap"]
    S3 -->|"11/12 Stable · 1 Unfolding Caught"| FIN["Wet-Lab Tier-1 Shortlist<br/>6 Diverse 3-Paradigm Leads<br/>(2 RFD + 3 BC + 1 Pareto FM)"]
```

> **受控实验前提说明**：Stage 1C 刻意在**零推理时奖励搜索（`reward_model=null`）**的单次前向模式下运行 `Proteina-Complexa`，以保持与 AlphaFold2 的绝对正交并量化裸流匹配先验的原生表现（`~0.98 CU` / 50 条）。此外需注意 Stage 2A 的筛选比例差异（RFD 为 `25/200 = Top 12.5%`，BindCraft 为 `18/155 = Top 11.6%`，FM-Self 为 `25/39 = Top 64.1%` 0-Cys），下文同时给出全池与 Top-8 匹配对标以确保统计严谨。

---

## 二、六大核心科学发现

1. **三范式冠军格局与帕累托互补**：
   - **综合冠军 `#1 rfd_bb49_seq1`**（RFdiffusion，60 aa，综合分 **`92.38`**，Pareto ★）：三模型亚埃级共识（AF2 `0.858` → Boltz-2 `ipSAE 0.897` → AF3 `ipSAE 0.793`，**`AF3↔B2 = 0.70 Å`**），10 ns MD Pose **`1.70 Å`**、全场最大界面埋藏面积 **`1007.8 Å²`**、三热点 `100/100/100%`。
   - **BindCraft 冠军 `#3 bc_PDL1_4zqk_l61_s608649_mpnn1`**（61 aa，综合分 **`86.23`**，Pareto ★）：全场最高界面氢键密度 **`13.54` 条/帧**、`f_nat = 88.3%`、Pose **`1.60 Å`**，极低丙氨酸（`4.9%`）且高溶解度（`GRAVY = -0.49`）。
   - **Flow Matching MD 冠军 `#8 fm_self_bb07`**（64 aa，综合分 **`78.47`**，Pareto ★）：仅耗 **`~0.98 CU`**，以紧致球状折叠（$R_g = 10.1\,\text{\AA}$）在 10 ns 显式水 MD 中创下**全场 12 条最低 Pose RMSD（`1.23 Å`）与最高原生接触保持率（`f_nat = 90.7%`）**（`Fold RMSD = 0.77 Å`, `Ala = 10.9%`, `9.06` 氢键/帧）。
2. **因果消融终结 Poly-Ala 悬案（`p = 2.36 × 10⁻³⁷`）**：
   - 对完全相同的 50 个 Flow Matching 骨架运行与 Stage 1A 完全同款的 `SolubleMPNN (T=0.1, rm_aa="C")`（`n = 100`），均值丙氨酸仅 **`12.1%`**，与 `Complexa-Self`（**`12.0%`**）无统计差异（**`p = 0.954`**，同骨架 Spearman `r = 0.823`），而与 `RFdiffusion + SolubleMPNN`（**`35.4%`**，`78.5% > 25%`）相差天文级别（Welch $t = 20.50$, **`p = 2.36 × 10⁻³⁷`**），铁证 **RFdiffusion 细长理想聚螺旋骨架几何（$R_g = 13.1–13.9\,\text{\AA}$，`88%` 螺旋）才是聚丙氨酸塌缩的根因**。
3. **正交审计精准拦截四大假阳性陷阱（并暴露混合池辛普森悖论）**：
   - **范式内 AF2 失灵与辛普森混杂**：尽管三范式合并 `n = 68` 时 AF2 vs Boltz-2 `ipSAE_min` 呈 `r = 0.585`，但在**每个生成器内部相关性全部很弱且不显著**（RFD `r = 0.323, p=0.115`；BC `r = 0.310, p=0.211`；FM `r = 0.292, p=0.156`），全局高相关是由 FM 池引入低 AF2 样本拉长横轴所致。BindCraft AF2 #1（`l65_s963251_mpnn4`, `AF2 = 0.860`）在 Boltz-2 跌至 `ipSAE = 0.482`，而低 AF2 样本 `#5 bc_l65`（`0.680`）和 `#8 fm_bb07`（`0.682`）均被正交体系逆袭救回。
   - **高分但 158.2° 翻面陷阱**：`bc_l71_s897918_mpnn2`（Boltz-2 `ipSAE = 0.903`, AF3 `ipTM = 0.84`）被三维 Kabsch 叠合检出 **`26.92 Å` 结合面上下翻转**。
   - **Flow Matching 的 Boltz-2 乐观陷阱**：Boltz-2 将 8 条 AF2 脱靶（`0.08–0.28`）的 FM 设计集体拉升 `+0.62` 至 `+0.80`，更将 **`fm_self_bb40`** 评为 FM 组第 1（`B2 ipTM = 0.948, ipSAE = 0.864`），但 AF3 瞬间识破其崩塌至 **`ipSAE = 0.095`、`21.09 Å` 翻面**（FM 组内 `B2↔AF3` Spearman 仅 `r = +0.024`）。
   - **静态完美但 10 ns 水相解折叠陷阱**：`#12 bc_l80_s126955_mpnn6` 通过 AF2/B2/AF3（`1.66 Å` 共识），但在 10 ns 显式水 MD 中 C 端螺旋解链（**`Fold RMSD = 4.04 Å`, `Pose = 5.39 Å`**, 氢键腰斩至 `4.62/帧`），已施加 `Fold RMSD ≤ 2.5 Å` 硬门槛取消其 Pareto 资格并降级 Tier 3。
4. **流匹配相变机制、32% 天然重复先验记忆与 `FM + MPNN` 隐藏宝藏**：
   - 纯 ODE（`vf`）路径曲折度 **`1.041`**（对比随机 `sc 8.226`），其“先锁骨架（`t_ca = 0.54`）、后结晶序列（`t_ca = 0.88–0.98`）”的物理本质源于错峰双时间表（`t_ca = 0.54` 时 `t_latent` 仅 `0.027`）。
   - 裸先验下 **`32%` (`16/50`)** FM 样本落入天然重复/Ig 域吸引子（7 Ankyrin + 6 TPR + 3 Ig，`AF2 ≥ 0.6` 命中率为 `0/16`），且 `22%` 含天然 Cys 淘汰了 FM-Self 最高分 `bb01 (0.849)`；但消融表揭示 **FM 骨架 + SolubleMPNN 高度互补**——不仅将骨架 `AF2 ≥ 0.6` 命中率由 `30%` 拉升至与 RFD 持平的 **`44%`**，更产出去 Cys 后的 **`fm_mpnn_bb01_seq1`（`AF2 = 0.8752, i_pAE = 3.73 Å, 0 Cys, Ala = 10.2%`）**，创全项目 `505` 条序列最高 AF2 纪录。
5. **AF3 低分 vs 10 ns MD 夺冠的物理机制与科学边界**：
   - FM 在 AF3 中 `0/8` 跨过 Overath 2025 的 `0.61` 阈值（均值 `0.381`，落差 `-0.406` 为竞品 2 倍），主因是其紧致球状小接口（`BSA 705 Å²`、`33.8` 原生接触、`6.07` 氢键/帧）在无 MSA 的 AF3 中 PAE 偏高；而在 10 ns 显式水 MD 中高刚性内核令其全部稳健（Fold `0.98 Å`）。须严谨区分：`10 ns` MD 验证的是**动力学局域亚稳态与折叠刚性**，不等价于热力学 $K_D$，因此 `#8 fm_self_bb07` 具有重要湿实验判据区分价值。
6. **PBC 27 邻格解包与数据/可视化工程避坑**：
   - 精确分数坐标 + 27 邻格最小镜像 PBC 解包彻底修复 OpenMM 原始 DCD 跨盒劈裂（表观质心距 `82–127 Å` 恢复为真实 `17.7–23.2 Å`）；全 12 条轨迹 `300.80–300.99 K`、`0 NaN`、二硫键完整；同时在 Blender 4.0 Cycles PBR 渲染中攻克了多帧变序列轨迹 PyMOL `discrete=0` 拓扑断键伪影并统一产出 2×2 三范式 10 ns MD 对比成片。

---

## 三、Stage 1–3 三范式全景定量对比

| 审计阶段与核心指标 | Stage 1A: RFdiffusion + SolubleMPNN | Stage 1B: BindCraft (Default) | Stage 1C: Proteina-Complexa FM (`reward=null`) |
| :--- | :---: | :---: | :---: |
| **云端算力与生成产出** | Colab L4 (~1.5 h / **`~3.0 CU`**)<br/>50 骨架 × 4 = **200 序列** | Colab A100 (~3.8 h / **`~35.0 CU`**)<br/>33 轨迹 / 155 MPNN → **18 Accepted** | Colab A100 (0.074 h / **`~0.98 CU`**)<br/>50 Self + 100 消融 = **150 序列** (`2.47 GiB`) |
| **同预算单序列命中 (`50×1`)** | `AF2 ≥ 0.6`: `8/50` (`16.0%`), `≥ 0.75`: `7/50` | N/A（反向传播迭代） | `AF2 ≥ 0.6`: **`15/50` (`30.0%`)**, `≥ 0.75`: `7/50` |
| **多序列并集命中 / 游离 Cys** | 4 seq/BB: `22/50` (`44%`) · `0%` Cys | 10 独立骨架 Accepted · `0%` Cys | 1 Self + 2 MPNN: **`22/50` (`44%`)** · `22%` 原始 Cys |
| **Stage 2A Boltz-2 (`n = 68`)** | `n=25`: `ipSAE = 0.808` (Top-8: `0.890`)<br/>`B2 ≥ 0.90`: **`88.0%`** | `n=18`: `ipSAE = 0.735` (Top-8: `0.865`)<br/>`B2 ≥ 0.90`: **`72.2%`** | `n=25` (64% 池): `ipSAE = 0.632` (Top-8: `0.787`)<br/>`B2 ≥ 0.90`: **`36.0%`** |
| **Stage 2B AF3 (`n = 23`)** | `n=8`: `ipSAE = 0.680` (`Δ = -0.193`)<br/>**`> 0.61`: `7/8`**, `B2↔AF3 = 1.79 Å` | `n=7`: `ipSAE = 0.671` (`Δ = -0.187`)<br/>**`> 0.61`: `7/7`**, `B2↔AF3 = 2.21 Å`* | `n=8`: `ipSAE = 0.381` (`Δ = -0.406`)<br/>**`> 0.61`: `0/8`** (max `0.594`), `B2↔AF3 = 3.08 Å`* |
| **Stage 3 10 ns MD (`n = 12`)** | `n=4`: Pose **`2.10 Å`**, Fold `1.05 Å`<br/>`f_nat = 83.6%`, BSA **`901.0 Å²`**, HB `9.40` | `n=4`: Pose `2.77 Å` (`1.90 Å`**), Fold `1.79 Å`<br/>`f_nat = 80.6%`, BSA `863.4 Å²`, HB **`10.17` (`12.03`**)** | `n=4`: Pose **`2.12 Å`**, Fold **`0.98 Å (#1)`**<br/>`f_nat = 82.3%`, BSA `704.5 Å²`, HB `6.07` |
| **拓扑几何 / Ala% / 多样性** | $R_g = 13.1–13.9\,\text{\AA}$, `Ala 35.4%`<br/>组内均一致 `28.7%`（最大 `39.2%`） | $R_g = 10.7–11.6\,\text{\AA}$, **`Ala 6.0%`**<br/>组内均一致 **`9.8%`**（最大 `14.6%`） | **$R_g = 10.1–10.8\,\text{\AA}$**, **`Ala 12.0%`**<br/>组内均一致 **`10.3%`**（最大 `18.0%`） |

> *剔除 `> 20 Å` 翻面异常值后的均值；**剔除 `#12` 折叠解链异常值后的 Top 3 稳定 BindCraft 均值。另注：`rfd_bb03_seq1` 在 AF3 Server 的独立双随机种子复现测试偏差仅 `0.01–0.02`（`ipTM 0.870 vs 0.860`, `ipSAE_min 0.6997 vs 0.6789`）。

---

## 四、Stage 3 最终 Top 12 全指标审计总榜（PBC 校正 10 ns 显式水 MD）

| 排名 | Design ID | 范式 | 长度 | 综合分 | Pareto | AF2 `ipTM` | B2 `ipSAE` | AF3 `ipSAE` | `AF3↔B2` RMSD | MD Pose (后5ns) | MD Fold (后5ns) | `f_nat` (后5ns) | 热点 `A54/56/115` | BSA (Å²) | 氢键/帧 | `GRAVY` / `Ala%` | 湿实验评级 |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **1** | `rfd_bb49_seq1` | RFD | 60 | **92.38** | ★ | 0.858 | **0.897** | **0.793** | **0.70 Å** | **1.70 Å** | 1.16 Å | 82.9% | **100/100/100%** | **1007.8** | 8.76 | -0.30 / 35.0% | **Tier 1 (首选)** |
| **2** | `rfd_bb38_seq1` | RFD | 57 | **88.77** | ★ | 0.791 | 0.849 | 0.750 | 1.08 Å | **1.36 Å** | **0.72 Å** | 87.2% | **100/100/100%** | 823.3 | 11.32 | -0.19 / 36.8% | **Tier 1 (首选)** |
| **3** | `bc_l61_s608649_mpnn1` | BC | 61 | **86.23** | ★ | 0.820 | 0.862 | 0.667 | 1.49 Å | **1.60 Å** | 1.37 Å | 88.3% | **100/100/100%** | 795.8 | **13.54** | -0.49 / **4.9%** | **Tier 1 (BC 首选)** |
| **4** | `bc_l74_s509981_mpnn5` | BC | 74 | **85.48** | — | 0.830 | 0.842 | **0.759** | 1.35 Å | 2.70 Å | 0.92 Å | 68.5% | **100/100/100%** | **949.7** | 12.10 | -0.79 / **5.4%** | **Tier 1 (高 BSA)** |
| **5** | `bc_l65_s810476_mpnn1` | BC | 65 | **84.93** | — | 0.680 | 0.866 | 0.697 | 2.27 Å | **1.39 Å** | **0.84 Å** | 77.4% | **100/100/100%** | 909.6 | 10.44 | **-1.58 / 0.0%** | **Tier 1 (AF2 逆袭)** |
| **6** | `rfd_bb40_seq1` | RFD | 72 | **80.60** | — | 0.776 | 0.884 | 0.706 | 1.94 Å | 2.85 Å | 1.01 Å | 80.1% | 100/100/99.5% | 850.3 | 8.00 | -0.35 / 30.6% | Tier 2 (备选) |
| **7** | `rfd_bb12_seq3` | RFD | 65 | **80.41** | — | 0.782 | 0.873 | 0.704 | 2.01 Å | 2.47 Å | 1.33 Å | 84.1% | 100/100/100% | 922.8 | 9.52 | **+0.49 / 52.3%** | Tier 2 (聚丙氨酸警示) |
| **8** | **`fm_self_bb07`** | **FM** | 64 | **78.47** | **★** | 0.682 | 0.854 | 0.482 | **1.11 Å** | **1.23 Å ★** | **0.77 Å** | **90.7% ★** | 99.5/100/99.5% | 742.8 | 9.06 | -0.34 / **10.9%** | **Tier 1 (FM Pareto · #1 MD)** |
| **9** | `fm_self_bb08` | **FM** | 71 | **76.33** | — | 0.781 | 0.747 | 0.541 | 7.23 Å | **1.67 Å** | 0.99 Å | 85.5% | **100/100/100%** | 837.5 | 7.12 | **-1.31 / 11.3%** | Tier 2 (FM 高亲水备选) |
| **10** | `fm_self_bb38` | **FM** | 58 | **74.95** | — | 0.822 | 0.784 | 0.594 | **1.01 Å** | 2.55 Å | 0.92 Å | 78.0% | **100/100/100%** | 621.0 | 2.00 | -0.72 / **12.1%** | Tier 2 (FM Top AF3) |
| **11** | `fm_self_bb24` | **FM** | 62 | **68.67** | — | 0.790 | 0.791 | 0.387 | **1.27 Å** | 3.05 Å | 1.26 Å | 75.2% | 100/99.5/100% | 616.8 | 6.10 | -0.39 / **11.3%** | Tier 2 (FM 紧致备选) |
| **12** | `bc_l80_s126955_mpnn6` | BC | 80 | **66.45** | ✕ | 0.830 | 0.808 | 0.686 | 1.66 Å | **5.39 Å** | **4.04 Å** | 88.2% | 100/100/100% | 798.4 | 4.62 | -1.08 / 6.2% | **Tier 3 (MD 失稳剔除)** |

---

## 五、湿实验基因合成推荐清单（Tier 1 精选 6 条，三范式覆盖，全部 0 Cys）

建议首批并行合成测试 **Tier 1 Top 6**（**2 RFdiffusion + 3 BindCraft + 1 Pareto Flow Matching**），跨范式平均序列一致性仅 `9.7%–13.6%`，pI 位于 `4.33–5.98`（pH 7.4 下带净负电 `-2.3 至 -10.7`，利于大肠杆菌可溶表达）：

```fasta
>Tier1_Rank1_rfd_bb49_seq1 | RFD | 60aa | MW=6.21kDa | pI=4.36 | Score=92.38 | AF3_ipSAE=0.793 | MD_Pose=1.70A | BSA=1008A2
SELKDDLEFAERALALAREALAEKEAGEATPENAAAAAALAEGAAELERKAAELKAQLEA
>Tier1_Rank2_rfd_bb38_seq1 | RFD | 57aa | MW=5.86kDa | pI=5.06 | Score=88.77 | AF3_ipSAE=0.750 | MD_Pose=1.36A | Fold=0.72A
TEELLAGARFARRAAENARRRAAELEAAGGSPELIAATRANAEALEALAAELEAKAA
>Tier1_Rank3_bc_PDL1_4zqk_l61_s608649_mpnn1 | BindCraft | 61aa | MW=7.19kDa | pI=5.07 | Score=86.23 | MD_Pose=1.60A | fnat=88.3% | HB=13.5
MSLEELLKKVEEEIKKFSGQEISKFDTEFKILFVRFLRHQSGALSEEEAELVIKKLKEEAE
>Tier1_Rank4_bc_PDL1_4zqk_l74_s509981_mpnn5 | BindCraft | 74aa | MW=8.95kDa | pI=4.39 | Score=85.48 | AF3_ipSAE=0.759 | BSA=950A2 | HB=12.1
SSDVEWFERLLRRLLRDIVEEDYESSLDLFRVLYEQLTGEKYSDEEMREIARELYGDEEAIREMAERFVARNGS
>Tier1_Rank5_bc_PDL1_4zqk_l65_s810476_mpnn1 | BindCraft | 65aa | MW=8.39kDa | pI=5.98 | Score=84.93 | MD_Pose=1.39A | GRAVY=-1.58 | Rescue
RRKSRMEMMFELYQYLKEKGYSHMERQEKVIELQRRLTSSEKRHDHEYREKVYKEFMEEVEEELE
>Tier1_Rank8_fm_self_bb07 | Proteina-Complexa Flow | 64aa | MW=6.96kDa | pI=4.33 | Score=78.47 | Pareto_MD_#1_1.23A | fnat=90.7%
SQDELEDRVAFVIQTGRNLGYNKAEILTAVRGESDDPVLDALGKLALSEGTEEEVLKQAEKLLA
```

> [!TIP]
> **湿实验前两项低成本干实验增值**：(1) 对 `#1 rfd_bb49_seq1`（`AAAAAA` 片段）与 `#2 rfd_bb38_seq1` 在锁定距 PD-L1 `< 5 Å` 界面残基与核心残基不变的前提下，用 `SolubleMPNN (T=0.2)` 做 1 轮非界面表面去丙氨酸微调并并行送测；(2) 将消融发现的 `fm_mpnn_bb01_seq1`（`AF2 = 0.8752, 0 Cys, Ala = 10.2%`）补送 Boltz-2 + AF3，验证“Flow 骨架 + SolubleMPNN”混血路线能否直接突破 `AF3 ipSAE > 0.61`。
