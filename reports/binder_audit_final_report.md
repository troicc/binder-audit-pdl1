# PD-L1 (`4ZQK`) De Novo Binder Design — End-to-End `binder-audit` 终期科学审计报告

> **靶点**：人源 PD-L1 胞外 IgV 结构域（PDB `4ZQK` Chain A，残基 `18–132`，`115 aa`，天然 PD-1 结合界面热点 `Ile54 (A54)` / `Tyr56 (A56)` / `Met115 (A115)`，分子内二硫键 `Cys40–Cys114` 全程完整）  
> **流水线**：Stage 1A（RFdiffusion + SolubleMPNN + AF2 Initial Guess）& Stage 1B（BindCraft） → Stage 2A（Boltz-2，n=43）→ Stage 2B（AlphaFold Server AF3，n=15）→ Stage 3（OpenMM 8+ 10 ns 显式水 MD，n=8）  
> **数据完整性**：全量原始统计 CSV、结构与轨迹已 100% 落盘至 Google Drive `MyDrive/binder_audit/runs/`，并完成本地 PBC 校正与跨模型正交审计。

---

## 一、全流程执行漏斗与核心结论

```mermaid
flowchart LR
    T["Target: PD-L1 4ZQK A18-132<br/>Hotspots: A54, A56, A115<br/>Cys40-Cys114 intact"] --> S1A["Stage 1A: RFdiffusion<br/>50 backbones x 4 SolubleMPNN<br/>= 200 seqs (0 Cys)"]
    T --> S1B["Stage 1B: BindCraft<br/>33 full trajs / 155 MPNN<br/>-> 18 Accepted (10 backbones)"]
    S1A -->|"AF2 Top 25"| S2A["Stage 2A: Boltz-2<br/>43/43 MSA+Diffusion<br/>Full PAE -> ipSAE_min"]
    S1B -->|"All 18 Accepted"| S2A
    S2A -->|"Diverse Top 15 (8 RFD + 7 BC)"| S2B["Stage 2B: AF3 Server<br/>15 unique + 1 seed rep<br/>Dunbrack ipSAE_min + Pose RMSD"]
    S2B -->|"Balanced Top 8 (4 RFD + 4 BC)"| S3["Stage 3: OpenMM 8+ MD<br/>8 x 10 ns Explicit Solvent<br/>PBC-Safe Unwrap + Barcodes"]
    S3 -->|"7/8 Stable, 1 Fold-Unfold Caught"| FIN["Wet-Lab Tier-1 Shortlist<br/>Top 5 Diverse Leads<br/>(2 RFD + 3 BindCraft)"]
```

### 四大核心科学发现

1. **冠亚军与跨模型亚埃级共识**：
   - 综合第一名 **`rfd_bb49_seq1`**（RFdiffusion + SolubleMPNN，60 aa，综合审计分 **`92.38/100`**，Pareto 最优）在三个独立结构模型中均表现统治级：AF2 `0.858` → Boltz-2 `0.963`（`ipSAE_min = 0.8973`）→ AF3 `0.930`（`ipSAE_min = 0.7929`），且 **AF3 与 Boltz-2 预测的结合构象仅差 `0.70 Å`**（亚埃级一致）；在 10 ns 显式水 MD 中后 5 ns Pose RMSD 仅为 **`1.70 Å`**、界面埋藏面积 **`1007.8 Å²`**（全部 8 条最大）、三大热点 `A54/A56/A115` 接触保持率均为 **`100.0%`**。
   - 综合第二名 **`rfd_bb38_seq1`**（57 aa，**`88.77/100`**，Pareto 最优）拥有全场最低的 MD 构象漂移（Pose RMSD **`1.36 Å`**）与折叠刚性（Binder Fold RMSD **`0.72 Å`**），原生接触保持率 `f_nat = 87.2%`，平均 `11.32` 条界面氢键。
   - 综合第三名 **`bc_PDL1_4zqk_l61_s608649_mpnn1`**（BindCraft 冠军，61 aa，**`86.23/100`**，Pareto 最优）凭借 10 ns MD 逆袭：拥有全场最高的原生接触保持率 **`f_nat = 88.3%`** 与界面氢键数 **`13.54/帧`**，Pose RMSD 仅 **`1.60 Å`**，且几乎无聚丙氨酸偏置（`Ala = 4.9%`，`GRAVY = -0.492`）。
2. **正交验证精准拦截三大「单模型假阳性陷阱」**：
   - **AF2 过优化陷阱**：BindCraft 的 AF2 排名第 1（`l65_s963251_mpnn4`，AF2 `i_pTM = 0.860`，Rosetta `dG = -54.66`）在 Boltz-2 复核中暴跌至 `0.833`（43 条中排第 40）；全池 AF2 与 Boltz-2 `ipTM` 的 Spearman 相关性仅 `r = 0.284`（`p = 0.065`）。
   - **高分但结合面翻转陷阱（`26.92 Å`）**：`bc_PDL1_4zqk_l71_s897918_mpnn2` 在 Boltz-2 高达 `0.957`（`ipSAE_min = 0.9025` 全场第 2）、AF3 也有 `0.84`，但跨模型叠合发现 **Boltz-2 与 AF3 把它对接到了 PD-L1 完全不同的两个表面（Pose RMSD = `26.92 Å`）**，已被 `AF3 ipSAE_min` 过滤剔除。
   - **静态高分但显式水 MD 失稳陷阱**：`bc_PDL1_4zqk_l80_s126955_mpnn6`（80 aa）顺利通过了 AF2（`0.83`）、Boltz-2（`0.934`）和 AF3（`0.85`，`ipSAE_min = 0.686`，模型间差 `1.66 Å`），但在 10 ns 显式水 MD 中 **Binder 自身折叠 RMSD 飙升至 `4.04 Å`**、**Pose RMSD 漂移至 `5.39 Å`**、氢键腰斩至 `4.62/帧`，明确提示水相结构松散，已被标记降级为 Tier 3。
   - **低 AF2 分「逆袭救回」案例**：`bc_PDL1_4zqk_l65_s810476_mpnn1` 的 AF2 `i_pTM` 仅 `0.680`（险被淘汰），但 Boltz-2（`0.952`）、AF3（`0.880`）与 10 ns MD（Pose RMSD **`1.39 Å`**、Fold RMSD **`0.84 Å`**、BSA **`909.6 Å²`**、最亲水 `GRAVY = -1.577`）证实它是极其稳健且可开发性极佳的候选（最终排名 #5）。
3. **MD 周期性边界条件（PBC）静态跨盒劈裂审计（关键工程避坑）**：
   - 在全部 8 条 OpenMM 原始 DCD 轨迹中，Chain B 从初始帧起就被 OpenMM `enforcePeriodicBox` 包裹到了相邻周期镜像盒内，导致未修复 PBC 时的表观 Target–Binder 质心距离高达 **`82.3–127.4 Å`**、表观 `rfd_bb49_seq1` Pose RMSD 误报 **`16.97 Å`**、BSA 误报 **`0.0 Å²`**。
   - 引入**精确分数坐标 + 27 邻格最小镜像 PBC 解包**后，全部 8 条轨迹恢复真实结合态质心距离 **`17.7–21.9 Å`（标准差仅 `±0.15–0.43 Å`）**，所有能量、温度（`300.8–301.0 K`）、以及 PD-L1 分子内二硫键 `Cys40–Cys114`（`2.03–2.04 Å`）100% 物理自洽、零 `NaN`。
4. **RFdiffusion vs BindCraft 生成器深度对比**：
   - **RFdiffusion + SolubleMPNN** 算力效率极高（L4 约 1.5 小时产出 200 条序列，其中 `51/200` 过 `AF2 ≥ 0.6`，`45/200 ≥ 0.7`，`15` 个独立骨架 `≥ 0.75`），在 Boltz-2 通过率（`88.0%` vs `72.2%`）与 MD 平均 Pose RMSD（`2.10 Å` vs `2.77 Å`）上略占优势；但 `SolubleMPNN (T=0.1)` 存在明显的**丙氨酸富集偏置**（Top 4 RFD 含 `30.6%–52.3% Ala`，尤其是 #7 `rfd_bb12_seq3` 含 `52.3% Ala`、`GRAVY = +0.485`，存在聚集风险）。
   - **BindCraft** 单卡 A100 跑完 33 条完整轨迹（均值 `4.83 min/条`，另 30 条早期熔断）评估 155 条 MPNN 序列产出 18 条 Accepted（10 个独立骨架，MPNN 接受率 `11.6%`），主要卡点在 `i_pAE`（370 次）、`i_pTM`（346 次）、`pLDDT`（106 次）与 `Surface_Hydrophobicity`（92 次）；但其产出的 Top 3 MD 候选（#3/#4/#5）**序列多样性极高（两两序列一致性 ≤ `14.6%`）**、**界面极性氢键更丰富（`10.4–13.5/帧`）**、**无聚丙氨酸偏置（`Ala 0.0%–5.4%`，`GRAVY -0.49 至 -1.58`）**，湿实验表达溶解度风险显著更低。

---

## 二、Stage 1–3 全链路定量对比（RFdiffusion vs BindCraft）

| 审计阶段与核心指标 | Stage 1A: RFdiffusion + SolubleMPNN | Stage 1B: BindCraft (Default) | 工程与科学解读 |
| :--- | :---: | :---: | :--- |
| **云端算力与生成产出** | Colab L4 (~1.5 h)<br/>50 骨架 × 4 = **200 序列** | Colab A100 (~3.5–4 h)<br/>33 轨迹 / 155 MPNN → **18 Accepted** | RFdiffusion 单位算力产出独立骨架数更高 |
| **Stage 1 AF2 初筛表现** | `51/200` (`ipTM ≥ 0.6`)<br/>`15` 独立骨架 `≥ 0.75`，`0` 游离 Cys | `18/155` 通过全套 Rosetta+AF2 过滤<br/>均值 `dG = -47.29`, `SC = 0.658`, `0` Cys | BindCraft 内置疏水性/氢键过滤显著压低 Ala 偏置 |
| **Stage 2A Boltz-2 (`n=43`)** | `n=25`: `ipTM = 0.9324`<br/>`ipSAE_min = 0.8083`, `≥0.90`: **`88.0%`** | `n=18`: `ipTM = 0.9108`<br/>`ipSAE_min = 0.7351`, `≥0.90`: **`72.2%`** | Boltz-2 识别出 BindCraft AF2 #1 的过优化掉点 |
| **Stage 2B AF3 (`n=15`)** | `n=8`: `ipTM = 0.8675`<br/>`ipSAE_min = 0.6797`, `B2↔AF3 = 1.79 Å` | `n=7`: `ipTM = 0.8686`<br/>`ipSAE_min = 0.6707`, `B2↔AF3 = 5.74 Å`* | *剔除 `26.92 Å` 翻面样本后 BindCraft 均值为 `2.21 Å` |
| **Stage 3 OpenMM 10 ns MD (`n=8`)** | `n=4`: Pose RMSD **`2.10 Å`**<br/>`f_nat = 0.836`, BSA **`901.0 Å²`** | `n=4`: Pose RMSD **`2.77 Å`** (`1.90 Å`**)<br/>`f_nat = 0.806`, BSA **`863.4 Å²`** | **剔除失稳 #8 后 Top 3 BindCraft 仅 `1.90 Å` |
| **界面氢键 / 亲水性 / 多样性** | `8.0–11.3` H-bonds/帧<br/>`Ala 30.6–52.3%`, 组内 Max SeqID `39.2%` | **`10.4–13.5`** H-bonds/帧（Top 3）<br/>**`Ala 0.0–5.4%`**, 组内 Max SeqID **`14.6%`** | **两条路线高度互补（跨路线 SeqID `< 19%`）** |

> **AF3 随机种子复现性验证（意外福利）**：`rfd_bb03_seq1` 在 AlphaFold Server 上提交了两次独立随机种子预测，结果为 `AF3 ipTM = 0.870 vs 0.860`、`Dunbrack ipSAE_min = 0.6997 vs 0.6789`（绝对偏差仅 `0.01–0.02`），证明 AF3 评分具有高重现性。

---

## 三、Stage 3 最终 Top 8 全指标审计总榜（PBC 校正 10 ns 显式水 MD）

| 排名 | Design ID | 生成器 | 长度 | 综合分 | Pareto | AF2 `ipTM` | Boltz-2 `ipSAE` | AF3 `ipSAE` | `AF3↔B2` RMSD | MD Pose RMSD (后5ns) | MD Fold RMSD (后5ns) | `f_nat` (后5ns) | 热点保持 `A54/56/115` | 界面 BSA (Å²) | 氢键/帧 | `GRAVY` / `Ala%` | 湿实验评级 |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | `rfd_bb49_seq1` | RFD | 60 | **92.38** | ★ | 0.858 | **0.897** | **0.793** | **0.70 Å** | **1.70 Å** | 1.16 Å | 82.9% | **100/100/100%** | **1007.8** | 8.76 | -0.30 / 35.0% | **Tier 1 (首选)** |
| **2** | `rfd_bb38_seq1` | RFD | 57 | **88.77** | ★ | 0.791 | 0.849 | 0.750 | 1.08 Å | **1.36 Å** | **0.72 Å** | 87.2% | **100/100/100%** | 823.3 | 11.32 | -0.19 / 36.8% | **Tier 1 (首选)** |
| **3** | `bc_PDL1_4zqk_l61_s608649_mpnn1` | BC | 61 | **86.23** | ★ | 0.820 | 0.862 | 0.667 | 1.49 Å | **1.60 Å** | 1.37 Å | **88.3%** | **100/100/100%** | 795.8 | **13.54** | -0.49 / **4.9%** | **Tier 1 (首选)** |
| **4** | `bc_PDL1_4zqk_l74_s509981_mpnn5` | BC | 74 | **85.48** | — | 0.830 | 0.842 | **0.759** | 1.35 Å | 2.70 Å | 0.92 Å | 68.5% | **100/100/100%** | **949.7** | 12.10 | -0.79 / **5.4%** | **Tier 1 (首选)** |
| **5** | `bc_PDL1_4zqk_l65_s810476_mpnn1` | BC | 65 | **84.93** | — | 0.680 | 0.866 | 0.697 | 2.27 Å | **1.39 Å** | **0.84 Å** | 77.4% | **100/100/100%** | 909.6 | 10.44 | **-1.58 / 0.0%** | **Tier 1 (逆袭推荐)** |
| **6** | `rfd_bb40_seq1` | RFD | 72 | **80.60** | — | 0.776 | 0.884 | 0.706 | 1.94 Å | 2.85 Å | 1.01 Å | 80.1% | 100/100/99.5% | 850.3 | 8.00 | -0.35 / 30.6% | **Tier 2 (备选)** |
| **7** | `rfd_bb12_seq3` | RFD | 65 | **80.41** | — | 0.782 | 0.873 | 0.704 | 2.01 Å | 2.47 Å | 1.33 Å | 84.1% | 100/100/100% | 922.8 | 9.52 | **+0.49 / 52.3%!** | **Tier 2 (聚丙氨酸警示)** |
| **8** | `bc_PDL1_4zqk_l80_s126955_mpnn6` | BC | 80 | **66.45** | ⚠️ | 0.830 | 0.808 | 0.686 | 1.66 Å | **5.39 Å!** | **4.04 Å!** | 88.2% | 100/100/100% | 798.4 | 4.62 | -1.08 / 6.2% | **Tier 3 (MD 失稳剔除)** |

> **MD 物理质检全员通过**：全部 8 条轨迹均为完整 `1000 帧 / 10.0 ns`（`2,500,000` 步 × `4 fs` HMR），平均温度 `300.80–300.96 K`，模拟速度 `416–681 ns/day`，`has_nan = False`，分子内二硫键 `Cys40–Cys114 Sγ–Sγ` 全程保持 `2.03–2.04 Å`，PBC 解包后无任何盒边界跳变伪影。

---

## 四、湿实验基因合成推荐清单（Tier 1 精选 5 条，零 Cys、高度多样）

建议首批直接合成测试 **Tier 1 Top 5**（**2 条 RFdiffusion + 3 条 BindCraft**），跨家族序列一致性均 `< 19%`、全部 0 游离半胱氨酸、pI 分布在 `4.36–5.98`（pH 7.4 下净负电荷 `-2.3 至 -10.7`，易于大肠杆菌可溶表达与纯化）：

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
```

> [!TIP]
> **进阶湿实验优化建议**：`rfd_bb49_seq1`（含 `AAAAAA` 片段）与 `rfd_bb38_seq1` 若担心大肠杆菌表达时局部 Ala-rich 表面疏水黏附，可在保留全部界面接触残基（`< 5 Å`）不变的前提下，用 SolubleMPNN（`T=0.2`）仅对非界面暴露表面位点做 1 轮极性微调，与原序列并行送测 SPR/BLI。

---

## 五、任务书第四节 Google Drive 落盘验收清单

已逐项核验 `MyDrive/binder_audit/runs/` 全部目录与文件完整落盘：

- [x] `01_rfdiffusion_pdl1_4zqk/`
  - `rfdiffusion_all_metrics.csv`（完整 **200/200** 条评估记录，0 游离 Cys）
  - `af2_models/`（**40** 个 AF2 复合物 PDB，超额满足 ≥30 要求）
  - `rfdiffusion_backbones/traj/`（**100** 个文件：`50` 条 `*_Xt-1_traj.pdb` + `50` 条 `*_pX0_traj.pdb`）
- [x] `02_bindcraft_pdl1_4zqk/`
  - `final_design_stats.csv`（**18** 条 Accepted 已按 `Average_i_pTM` 排序 Rank 1–18）、`trajectory_stats.csv`（33 条完整轨迹）、`mpnn_design_stats.csv`（155 条）、`failure_csv.csv`
  - `Accepted/` & `Accepted/Ranked/`（全部 18 条复合物 PDB）及 `Trajectory/`（7 个轨迹文件）
- [x] `03_boltz2/`
  - `candidates_top50.csv`、`boltz2_summary.csv`、`target_4zqk_A.csv`
  - `outputs/boltz_results_inputs_yaml/predictions/`（**43/43** 完整 `.cif` + `confidence_*_model_0.json` + `pae_*_model_0.npz`）
- [x] `03_af3/`
  - `af3_batch_top15.json`、`folds_2026_12_22_11_19.zip`（15 唯一设计 + 1 种子复现）、`triple_consensus_af3_top15.csv`
- [x] `04_md/`
  - `inputs/`（8 条对齐并校验二硫键完整的 AF3 复合物 PDB）
  - `outputs/`（**24** 个文件：8 × `*_protein_top.pdb` + 8 × `*_protein.dcd` + 8 × `*.log`，全部 10 ns / 1000 帧无 NaN）
- [x] `05_final_audit/`（本次最终审计全套产物已同步回写至 Drive，包含全部汇总 CSV、JSON、报告与离线交互式看板 HTML）
