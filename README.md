# Binder-Audit: End-to-End De Novo PD-L1 Binder Design & Three-Paradigm Orthogonal Audit

<p align="center">
  <a href="https://troicc.github.io/binder-audit-pdl1/"><img src="https://img.shields.io/badge/Live%20Dashboard-Interactive%203D%20Audit-0072B2?style=for-the-badge" alt="Live Dashboard" /></a>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Target-Human%20PD--L1%20(4ZQK%20A18--132)-0072B2?style=flat-square" alt="Target" />
  <img src="https://img.shields.io/badge/Generators-RFdiffusion%20%2B%20BindCraft%20%2B%20Flow%20Matching-009E73?style=flat-square" alt="Generators" />
  <img src="https://img.shields.io/badge/Orthogonal%20Audit-Boltz--2%20(n=68)%20%2B%20AF3%20(n=23)-E69F00?style=flat-square" alt="Orthogonal Audit" />
  <img src="https://img.shields.io/badge/Dynamics-OpenMM%208%2B%2012%20x%2010%20ns%20Explicit%20MD-D55E00?style=flat-square" alt="MD" />
  <img src="https://img.shields.io/badge/License-MIT-64748B?style=flat-square" alt="License" />
</p>

> **A fully open, reproducible dry-lab protein-binder design and adversarial biophysical audit benchmark targeting human PD-L1 (`4ZQK`, hotspots `Ile54 / Tyr56 / Met115`).**  
> Rather than trusting single-model AlphaFold2 confidence scores, this study benchmarks **three distinct generative paradigms head-to-head** — **SE(3) Backbone Diffusion (`RFdiffusion + SolubleMPNN`)**, **AF2 Gradient Backpropagation (`BindCraft`)**, and **Partially Latent All-Atom Flow Matching (`NVIDIA BioNeMo Proteina-Complexa`, bare prior `reward_model=null`)** (`505` sequences evaluated) — audits top 0-Cys candidates with **two independent diffusion refolders (`Boltz-2`, `n = 68` + `AlphaFold3`, `n = 23`)** via exact **Dunbrack `ipSAE_min`** and **3D Kabsch cross-model pose RMSD**, and stress-tests the balanced Top 12 (`4 RFD + 4 BC + 4 FM`) in **`12 × 10 ns` PBC-unwrapped explicit-solvent OpenMM 8+ molecular dynamics**.

### Three-Paradigm Wet-Lab Champions (4K Ray-Traced Studio Showcase)

<table>
  <tr>
    <td width="33%"><img src="assets/hero_rank1_rfd_bb49_seq1_4K.png" alt="Rank #1 rfd_bb49_seq1 4K Render" /></td>
    <td width="33%"><img src="assets/hero_rank3_bc_l61_s608649_4K.png" alt="Rank #3 bc_l61_s608649_mpnn1 4K Render" /></td>
    <td width="33%"><img src="assets/hero_rank8_fm_self_bb07_4K.png" alt="Rank #8 fm_self_bb07 4K Render" /></td>
  </tr>
  <tr>
    <td align="center"><b>#1 Overall (RFdiffusion) · <code>rfd_bb49_seq1</code></b><br/>Score <b>92.38</b> · AF3↔B2 <b>0.70 Å</b> · MD <b>1.70 Å</b> · BSA <b>1008 Å²</b></td>
    <td align="center"><b>#3 Overall / #1 BindCraft · <code>bc_l61_s608649</code></b><br/>Score <b>86.23</b> · MD <b>1.60 Å</b> · <b>f<sub>nat</sub> 88.3%</b> · <b>13.5 H-bonds</b></td>
    <td align="center"><b>#8 Pareto (Flow Matching) · <code>fm_self_bb07</code></b><br/><b>#1 MD 1.23 Å</b> · <b>#1 f<sub>nat</sub> 90.7%</b> · Ala <b>10.9%</b> · <b>~0.98 CU</b></td>
  </tr>
</table>

---

## 1 · Scientific Motivation & End-to-End Audit Architecture

High single-model AlphaFold2 scores routinely mask **reward hacking**, **158°–180° binding-orientation ambiguity**, **poly-Alanine aggregation risk**, and **aqueous unfolding**. To expose and quantify these failure modes under controlled compute, every candidate traverses a strict four-stage orthogonal funnel anchored on the flat β-sheet PD-1 binding face of human PD-L1 (`4ZQK` Chain A `18–132`, intramolecular disulfide `Cys40–Cys114` verified intact throughout):

```mermaid
flowchart LR
    T["Target: hPD-L1 4ZQK A18–132<br/>Hotspots: Ile54, Tyr56, Met115<br/>Cys40–Cys114 Disulfide Intact"] --> S1A["Stage 1A: RFdiffusion<br/>50 BBs × 4 SolubleMPNN<br/>= 200 Seqs (~3.0 CU L4)"]
    T --> S1B["Stage 1B: BindCraft<br/>33 Trajs / 155 MPNN<br/>→ 18 Accepted (~35.0 CU A100)"]
    T --> S1C["Stage 1C: Proteina-Complexa FM<br/>50 Self (reward=null) + 100 MPNN<br/>= 150 Seqs (~0.98 CU A100)"]
    S1A -->|"AF2 Top 25 (0 Cys)"| S2A["Stage 2A: Boltz-2 (n = 68)<br/>Target Full MSA + Diffusion<br/>Exact Dunbrack ipSAE_min"]
    S1B -->|"All 18 Accepted (0 Cys)"| S2A
    S1C -->|"Top 25 0-Cys Self"| S2A
    S2A -->|"Balanced Top 23 (8 RFD + 7 BC + 8 FM)"| S2B["Stage 2B: AlphaFold3 (n = 23)<br/>Dunbrack ipSAE_min<br/>+ AF3 ↔ Boltz-2 3D Pose RMSD"]
    S2B -->|"Balanced Top 12 (4 RFD + 4 BC + 4 FM)"| S3["Stage 3: OpenMM 8+ MD<br/>12 × 10 ns Explicit TIP3P<br/>27-Neighbor PBC Unwrap"]
    S3 -->|"11/12 Stable · 1 Unfolding Caught"| FIN["Tier-1 Wet-Lab Shortlist<br/>6 Diverse 3-Paradigm Leads<br/>(2 RFD + 3 BC + 1 Pareto FM)"]
```

> **Controlled Experimental Scope on Flow Matching**: Stage 1C intentionally evaluates `Proteina-Complexa` in **pure single-pass bare-prior mode (`reward_model=null`, `n = 50`)** without inference-time AF2/RF3 beam search. This guarantees strict orthogonality to AlphaFold2, measures the unguided generative prior at `~0.98 CU`, and explains both its extreme speed and its smaller unguided interface area (`705 Å²`).

---

## 2 · Stage 1: Generative Physics, Compute Yield & Poly-Ala Causal Proof

### 2.1 Quantitative Three-Paradigm Benchmark & Causal Ablation

**Figure 1** compares all three generators across Stage 1–3 scores, measured Colab compute cost (`~0.98 CU` FM vs `~3.0 CU` RFD vs `~35.0 CU` BindCraft), BindCraft's internal Rosetta/AF2 filter bottlenecks, and the Top 12 solubility vs. Alanine composition trade-off.

<p align="center">
  <img src="assets/fig1_generator_benchmark.png" alt="Figure 1: Three-Paradigm Generator Benchmark, Compute Cost, and Poly-Ala Trade-Off" width="98%" />
</p>

**Figure 5** dissects Flow Matching's internal mechanics and resolves a key causal question: *Does `SolubleMPNN (T=0.1)` cause RFdiffusion's `35.4%` poly-Alanine bias, or does RFdiffusion's idealized elongated helical backbone geometry drive it?* Applying the **exact same `SolubleMPNN (T=0.1, rm_aa="C")`** to all 50 Flow Matching backbones (`n = 100`) yields **`12.1%` mean Ala** — indistinguishable from `Complexa-Self` (`12.0%`, **`p = 0.954`**, per-backbone Spearman `r = 0.823`) and massively separated from `RFdiffusion + SolubleMPNN` (**`p = 2.36 × 10⁻³⁷`**), proving **backbone geometry drives poly-Ala collapse**.

<p align="center">
  <img src="assets/fig5_flow_matching_mechanics_ablation.png" alt="Figure 5: Flow Matching Phase Transition and Poly-Ala Causal Ablation Proof" width="98%" />
</p>

### 2.2 Generative Trajectory Physics: Curved SE(3) Reverse Diffusion vs. Straight-Line ODE Flow Matching

All molecular cinematography below is path-traced in **Blender 4.0 Cycles PBR** (`AgX` filmic tone mapping, deterministic `seed = 0`, zero flicker) with Fresnel blown-frosted-glass → alabaster porcelain PD-L1 solidification.

#### A. Stage 1A — RFdiffusion SE(3) Reverse Diffusion (`t = 50 → 00`, Curved Stochastic Extrusion)
240 poly-glycine backbone atoms extrude outward from inside the frosted-glass PD-L1 core (`CoM 0.69 Å → 16.5 Å`) onto the celadon-jade hotspot pocket, while one-step clean prediction `pX0` sketches the twin-helix blueprint as early as `t ≈ 38`. ([Download Dual HD MP4](assets/cycles_dual_Xt1_vs_pX0.mp4))

<p align="center">
  <img src="assets/cycles_storyboard_diffusion_nature.png" alt="Blender Cycles 6-Frame Reverse-Diffusion Storyboard" width="98%" />
</p>

<p align="center">
  <img src="assets/cycles_dual_Xt1_vs_pX0.gif" alt="Blender Cycles Dual Xt-1 vs pX0 Reverse Diffusion" width="94%" />
</p>

#### B. Stage 1C — Proteina-Complexa All-Atom Flow Matching (`t = 0.01 → 1.00`, Pure ODE Tortuosity `1.041`)
Unlike curved stochastic diffusion (`sc` tortuosity `8.226`), Pure ODE Flow Matching (`vf`) transports atoms along a nearly straight Euclidean line (**Path Tortuosity `= 1.041`**) using a **staggered dual time schedule**: Cα backbone topology $\hat{X}_1$ locks `< 2.0 Å` early (`t_ca = 0.54`, while `t_latent ≈ 0.03`), and full-atom α+β sequence/sidechains crystallize late (`t_ca = 0.88 → 0.98`, as `t_latent` ramps `0.20 → 0.66`). ([Download Dual Flow HD MP4](assets/cycles_flow_Xt_vs_X1hat.mp4))

<p align="center">
  <img src="assets/cycles_storyboard_flowmatching_nature.png" alt="Blender Cycles 6-Frame Flow Matching Phase Transition Storyboard" width="98%" />
</p>

<p align="center">
  <img src="assets/cycles_flow_Xt_vs_X1hat.gif" alt="Blender Cycles Flow Matching Dual Xt vs X1hat Animation" width="94%" />
</p>

---

## 3 · Stage 2: Orthogonal Structural Audit (`AF2 → Boltz-2 → AF3`) & Failure Interception

**Figure 2** exposes two major static-scoring pitfalls:
1. **Within-Paradigm Rank Decorrelation (Simpson's Paradox)**: Although pooled `n = 68` AF2 vs. Boltz-2 `ipSAE_min` yields Spearman `r = 0.585` (stretched by FM's wider AF2 range), **within every single generator the correlation collapses and is statistically non-significant** (`RFD r = 0.32`, `BC r = 0.31`, `FM r = 0.29`, all `p > 0.11`). BindCraft's AF2 #1 (`l65_s963251_mpnn4`, `AF2 = 0.860`) collapsed to `B2 ipSAE = 0.482`, whereas low-AF2 designs (`#5 bc_l65` and `#8 fm_bb07`, `AF2 = 0.68`) were rescued into top MD leads.
2. **Scalar Confidence ≠ Unique 3D Pose**: Even passing both Boltz-2 and AF3 scalar thresholds can hide catastrophic orientation flips (`26.92 Å` on BindCraft; `21.09 Å` on Flow Matching's Boltz-2 #1).

<p align="center">
  <img src="assets/fig2_orthogonal_validation.png" alt="Figure 2: Orthogonal Validation and Cross-Model 3D Pose Agreement" width="98%" />
</p>

### True 1:1 360° Cross-Model Turntables (AF3 vs. Boltz-2 on Identical PD-L1 Coordinates)

- **Trap A · Orientation Flip on High Dual Scores**: `#1 rfd_bb49_seq1` locks into **`0.70 Å`** sub-Angstrom agreement (left), while `bc_l71_s897918_mpnn2` (Boltz-2 `ipSAE = 0.903`, AF3 `ipTM = 0.84`) binds the same hotspot face yet **flips upside-down by `158.2°` (`26.92 Å`)** (right). ([Download HD MP4](assets/cycles_orthogonal_consensus_360.mp4))

<p align="center">
  <img src="assets/cycles_orthogonal_consensus_360.gif" alt="Blender Cycles 360 Orthogonal Audit: 0.70 A Consensus vs 26.92 A Pose-Flip" width="94%" />
</p>

- **Trap B · Flow Matching Boltz-2 "Optimism Trap"**: `#8 fm_self_bb07` achieves **`1.11 Å`** consensus and wins #1 MD stability (left), whereas Boltz-2's #1 FM candidate `fm_self_bb40` (`B2 ipTM = 0.948, ipSAE = 0.864`) **collapses completely in AF3 (`ipSAE = 0.095, 21.09 Å` flip)** (right). ([Download HD MP4](assets/cycles_flow_orthogonal_360.mp4))

<p align="center">
  <img src="assets/cycles_flow_orthogonal_360.gif" alt="Blender Cycles Flow Matching 360 Orthogonal Audit: 1.11 A Consensus vs 21.09 A Collapse" width="94%" />
</p>

---

## 4 · Stage 3: `12 × 10 ns` Explicit-Solvent OpenMM MD Stress Test (All Three Paradigms)

Passing AF2 + Boltz-2 + AF3 with `< 1.7 Å` agreement still does **not** guarantee aqueous fold integrity. All 12 balanced candidates (`4 RFD + 4 BC + 4 FM`) completed **`10.0 ns` explicit TIP3P solvent MD** (`AMBER14`, `300.9 K`, `4 fs` HMR, `0 NaN`, intact `Cys40–Cys114` at `2.04 Å`) with **exact fractional + 27-neighbor minimum-image PBC unwrapping** (fixing raw OpenMM periodic box splitting that otherwise misreports `#1 rfd_bb49` as `16.97 Å` / `0 Å²` BSA).

### 4.1 Quantitative 10 ns Trajectories & Hotspot Contact Barcodes
**Figure 3** contrasts all 12 PBC-corrected pose trajectories (highlighting the three paradigm champions + unfolding failure control) alongside continuous `0 → 10 ns` contact barcodes for `Ile54 / Tyr56 / Met115`.

<p align="center">
  <img src="assets/fig3_md_stability_barcodes.png" alt="Figure 3: 12 x 10 ns PBC-Corrected MD Stability Trajectories and Hotspot Barcodes" width="98%" />
</p>

### 4.2 Unified 2×2 Blender 4.0 Cycles PBR 10 ns MD Cinema (RFD · BC · FM Champions vs. Unfolding Control)
All four trajectories are aligned onto the identical canonical PD-L1 alabaster porcelain pocket with live synchronized Pose/Fold RMSD readouts: **`#1 rfd_bb49_seq1`** (`1.70 Å`), **`#3 bc_l61_s608649`** (`1.60 Å`, `13.5` H-bonds), and **`#8 fm_self_bb07`** (**#1 MD `1.23 Å`**, `0.77 Å` Fold, `90.7% f_nat`) stay locked across the full 10 ns, while triple-consensus false positive **`#12 bc_l80_s126955`** visibly unravels its C-terminal α-helix (`Fold RMSD = 4.04 Å`, `Pose = 5.39 Å`). ([Download Quad MD HD MP4](assets/cycles_md_10ns_3paradigm_quad.mp4))

<p align="center">
  <img src="assets/cycles_md_10ns_3paradigm_quad.gif" alt="Blender Cycles 2x2 Three-Paradigm 10 ns Explicit-Solvent MD Cinema" width="96%" />
</p>

> **Biophysical Interpretation of the AF3 vs. 10 ns MD Paradox**: Despite scoring `0/8` above Overath's `AF3 ipSAE_min > 0.61` line (mean `0.381`), Flow Matching achieved the tightest 10 ns internal fold rigidity (`0.98 Å` mean Fold RMSD, compact globular $R_g = 10.1–10.8\,\text{\AA}$) and `#1` overall MD Pose RMSD (`#8 fm_self_bb07`, `1.23 Å`). Mechanistically, FM's smaller spherical footprint (`BSA 705 Å²` vs. `901 Å²` RFD) elevates MSA-free AF3 inter-chain PAE while remaining kinetically well-packed over `10 ns`. Because `10 ns` unbiased MD probes **local kinetic stability** rather than equilibrium $K_D$, `#8 fm_self_bb07` is retained in Tier-1 as a high-value discriminating test case alongside static+MD consensus leads.

#### End-to-End Four-Act Physical Story (`#1 rfd_bb49_seq1`: Genesis → Sidechain Settling → 10 ns MD → 3D Pocket Orbit)
Continuous cinema linking **(I)** reverse-diffusion extrusion (`0.69 → 16.5 Å`), **(II)** smooth Kabsch full-ribbon relaxation (`4.01 Å` sidechain settling, `0.82 Å` fold conservation), **(III)** 10 ns explicit-solvent MD, and **(IV)** true 3D orbital pocket inspection. ([Download Hero HD MP4](assets/cycles_hero_genesis_to_md.mp4))

<p align="center">
  <img src="assets/cycles_hero_genesis_to_md.gif" alt="Blender Cycles Four-Act Genesis to 10 ns MD Cinema" width="84%" />
</p>

---

## 5 · Final Top 12 Leaderboard, Pareto Selection & Key Scientific Findings

### 5.1 Multi-Objective Pareto Frontier & 12×12 Sequence Diversity
**Figure 4** maps static `AF3 ipSAE_min` (with the Overath 2025 `0.61` F1 benchmark) against equilibrated `10 ns MD Pose RMSD` (bubble size = BSA; Pareto frontier gated on `Fold RMSD ≤ 2.5 Å`, cleanly excluding unfolded `#12 bc_l80`) alongside the `12 × 12` global sequence identity matrix (cross-paradigm mean identity `9.7%–13.6%`).

<p align="center">
  <img src="assets/fig4_pareto_wetlab_shortlist.png" alt="Figure 4: Multi-Objective Pareto Frontier and 12x12 Pairwise Sequence Diversity Matrix" width="98%" />
</p>

### 5.2 Final Top 12 Three-Paradigm MD-Audited Leaderboard

| Rank | Design ID | Paradigm | Len | Audit Score | Pareto | AF2 `ipTM` | B2 `ipSAE` | AF3 `ipSAE` | `AF3↔B2` RMSD | MD Pose (5–10 ns) | MD Fold (5–10 ns) | `f_nat` | Hotspots `I54/Y56/M115` | BSA (Å²) | H-bonds | GRAVY / Ala% | Verdict |
| :-: | :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| **1** | `rfd_bb49_seq1` | RFD | 60 | **92.38** | ★ | 0.858 | **0.897** | **0.793** | **0.70 Å** | **1.70 Å** | 1.16 Å | 82.9% | **100/100/100%** | **1007.8** | 8.8 | -0.30 / 35.0% | **Tier 1 (Lead · Pareto)** |
| **2** | `rfd_bb38_seq1` | RFD | 57 | **88.77** | ★ | 0.791 | 0.849 | 0.750 | 1.08 Å | **1.36 Å** | **0.72 Å** | 87.2% | **100/100/100%** | 823.3 | 11.3 | -0.19 / 36.8% | **Tier 1 (Pareto · Rigid)** |
| **3** | `bc_l61_s608649_mpnn1` | BC | 61 | **86.23** | ★ | 0.820 | 0.862 | 0.667 | 1.49 Å | **1.60 Å** | 1.37 Å | 88.3% | **100/100/100%** | 795.8 | **13.5** | -0.49 / **4.9%** | **Tier 1 (BC Lead · Pareto)** |
| **4** | `bc_l74_s509981_mpnn5` | BC | 74 | **85.48** | — | 0.830 | 0.842 | **0.759** | 1.35 Å | 2.70 Å | 0.92 Å | 68.5% | **100/100/100%** | **949.7** | 12.1 | -0.79 / **5.4%** | **Tier 1 (High BSA)** |
| **5** | `bc_l65_s810476_mpnn1` | BC | 65 | **84.93** | — | 0.680 | 0.866 | 0.697 | 2.27 Å | **1.39 Å** | **0.84 Å** | 77.4% | **100/100/100%** | 909.6 | 10.4 | **-1.58 / 0.0%** | **Tier 1 (AF2 Rescue)** |
| **6** | `rfd_bb40_seq1` | RFD | 72 | **80.60** | — | 0.776 | 0.884 | 0.706 | 1.94 Å | 2.85 Å | 1.01 Å | 80.1% | 100/100/99.5% | 850.3 | 8.0 | -0.35 / 30.6% | Tier 2 (Backup) |
| **7** | `rfd_bb12_seq3` | RFD | 65 | **80.41** | — | 0.782 | 0.873 | 0.704 | 2.01 Å | 2.47 Å | 1.33 Å | 84.1% | 100/100/100% | 922.8 | 9.5 | **+0.49 / 52.3%** | Tier 2 (Poly-Ala Risk) |
| **8** | **`fm_self_bb07`** | **FM** | 64 | **78.47** | **★** | 0.682 | 0.854 | 0.482 | **1.11 Å** | **1.23 Å ★** | **0.77 Å** | **90.7% ★** | 99.5/100/99.5% | 742.8 | 9.1 | -0.34 / **10.9%** | **Tier 1 (Pareto FM · #1 MD)** |
| **9** | `fm_self_bb08` | **FM** | 71 | **76.33** | — | 0.781 | 0.747 | 0.541 | 7.23 Å | **1.67 Å** | 0.99 Å | 85.5% | **100/100/100%** | 837.5 | 7.1 | **-1.31 / 11.3%** | Tier 2 (FM Soluble Backup) |
| **10** | `fm_self_bb38` | **FM** | 58 | **74.95** | — | 0.822 | 0.784 | 0.594 | **1.01 Å** | 2.55 Å | 0.92 Å | 78.0% | **100/100/100%** | 621.0 | 2.0 | -0.72 / **12.1%** | Tier 2 (FM Top AF3) |
| **11** | `fm_self_bb24` | **FM** | 62 | **68.67** | — | 0.790 | 0.791 | 0.387 | **1.27 Å** | 3.05 Å | 1.26 Å | 75.2% | 100/99.5/100% | 616.8 | 6.1 | -0.39 / **11.3%** | Tier 2 (FM Compact) |
| **12** | `bc_l80_s126955_mpnn6` | BC | 80 | **66.45** | ✕ | 0.830 | 0.808 | 0.686 | 1.66 Å | **5.39 Å** | **4.04 Å** | 88.2% | 100/100/100% | 798.4 | 4.6 | -1.08 / 6.2% | **Tier 3 (MD Unfold Caught)** |

> Per-paradigm 10 ns MD means (last 5 ns): **FM** Pose `2.12 Å` / Fold **`0.98 Å (#1)`** / BSA `704.5 Å²` · **RFD** Pose `2.10 Å` / Fold `1.05 Å` / BSA **`901.0 Å²`** · **BC** Pose `2.77 Å` (`1.90 Å` excl. `#12`) / Fold `1.79 Å` (`1.04 Å` excl. `#12`) / H-bonds **`10.17` (`12.03` excl. `#12`)**.

### 5.3 Six Core Scientific & Engineering Findings

| # | Scientific / Engineering Insight | Quantitative Proof from This Benchmark |
| :-: | :--- | :--- |
| **1** | **Within-Paradigm AF2 Decorrelation & Boltz-2 Optimism Trap** | Pooled AF2↔Boltz-2 `ipSAE_min` (`r = 0.585`, `n = 68`) masks a Simpson's paradox: within every generator `r = 0.29–0.32` (`p > 0.11`). Boltz-2 also inflated 8 AF2-failed FM designs by `+0.62` to `+0.80` and ranked `fm_self_bb40` #1 (`0.864`) before AF3 exposed a **`21.09 Å` collapse (`0.095`)**; similarly `bc_l71_s897918_mpnn2` hid a **`26.92 Å` (`158.2°`) flip** behind dual high scores. |
| **2** | **Causal Proof: Backbone Geometry — Not SolubleMPNN — Drives Poly-Ala** | Identical `SolubleMPNN (T=0.1)` yields **`35.4%`** Ala on elongated RFdiffusion helices ($R_g = 13.1–13.9\,\text{\AA}$) versus **`12.1%`** on compact Flow Matching backbones ($R_g = 10.1–10.8\,\text{\AA}$, **`p = 2.36 × 10⁻³⁷`**; `p = 0.954` vs. Complexa-Self `12.0%`). |
| **3** | **Natural Repeat Prior Attractor & Hybrid `FM + MPNN` Synergy** | In unguided bare-prior mode (`reward_model=null`), **`32%` (`16/50`)** of FM designs fell into natural Ankyrin/TPR/Ig repeat motifs (`0/16` passing `AF2 ≥ 0.6`), and `22%` carried native Cys (disqualifying `fm_self_bb01`, `AF2 = 0.849`). Pairing Flow backbones with `SolubleMPNN (rm_aa="C")` boosted backbone yield from `30% → 44%` and produced **`fm_mpnn_bb01_seq1` (`AF2 = 0.8752, 0 Cys, Ala = 10.2%`)** — the highest AF2 score across all 505 sequences! |
| **4** | **Straight-Line ODE Flow & Staggered Phase Transition** | Pure ODE (`vf`) achieves **Path Tortuosity `1.041`** (vs. `8.226` stochastic `sc`) at **`~0.98 CU / 50 designs` (`2.47 GiB` VRAM)**; heterogeneous schedulers lock Cα topology at `t_ca = 0.54` (`t_lat = 0.03`) before crystallizing sequence at `t_ca = 0.88–0.98` (`t_lat = 0.20–0.66`). |
| **5** | **Three-Paradigm Pareto Complementarity** | **RFdiffusion** leads static AF3 consensus & BSA (`#1 rfd_bb49`, `0.70 Å`, `1008 Å²`); **BindCraft** leads polar H-bond density (`10.4–13.5/frame`) and ultra-low Ala (`0–5.4%`) at 35× compute; **Flow Matching** hits minimal compute, natural sequence composition (`10.9% Ala`), and `#1` MD stability (`#8 fm_self_bb07`, `1.23 Å`, `90.7% f_nat`). |
| **6** | **Critical Engineering Pitfalls Caught & Fixed** | (a) Raw OpenMM `DCDReporter` periodic wrapping misreported `#1 rfd_bb49` as `16.97 Å` / `0 Å²` BSA until fixed via exact **27-neighbor minimum-image PBC unwrapping**; (b) PyMOL `discrete=0` multi-MODEL trajectory loading inherited `MODEL 1`'s broken noise bond graph (`0/63` bonds), breaking `dss` until standalone `MODEL 50` extraction + covalent-bound N/C/O filtering were enforced. |

<details>
<summary><b>Click to expand Tier-1 Three-Paradigm Wet-Lab FASTA Shortlist (6 Leads: 2 RFD + 3 BC + 1 Pareto FM, All 0 Cys)</b></summary>

```fasta
>Tier1_Rank1_rfd_bb49_seq1 | RFdiffusion | 60aa | MW=6.21kDa | pI=4.36 | Score=92.38 | Pareto
SELKDDLEFAERALALAREALAEKEAGEATPENAAAAAALAEGAAELERKAAELKAQLEA
>Tier1_Rank2_rfd_bb38_seq1 | RFdiffusion | 57aa | MW=5.86kDa | pI=5.06 | Score=88.77 | Pareto
TEELLAGARFARRAAENARRRAAELEAAGGSPELIAATRANAEALEALAAELEAKAA
>Tier1_Rank3_bc_PDL1_4zqk_l61_s608649_mpnn1 | BindCraft | 61aa | MW=7.19kDa | pI=5.07 | Score=86.23 | Pareto
MSLEELLKKVEEEIKKFSGQEISKFDTEFKILFVRFLRHQSGALSEEEAELVIKKLKEEAE
>Tier1_Rank4_bc_PDL1_4zqk_l74_s509981_mpnn5 | BindCraft | 74aa | MW=8.95kDa | pI=4.39 | Score=85.48
SSDVEWFERLLRRLLRDIVEEDYESSLDLFRVLYEQLTGEKYSDEEMREIARELYGDEEAIREMAERFVARNGS
>Tier1_Rank5_bc_PDL1_4zqk_l65_s810476_mpnn1 | BindCraft | 65aa | MW=8.39kDa | pI=5.98 | Score=84.93
RRKSRMEMMFELYQYLKEKGYSHMERQEKVIELQRRLTSSEKRHDHEYREKVYKEFMEEVEEELE
>Tier1_Rank8_fm_self_bb07 | Proteina-Complexa Flow | 64aa | MW=6.96kDa | pI=4.33 | Score=78.47 | Pareto_MD_#1_1.23A
SQDELEDRVAFVIQTGRNLGYNKAEILTAVRGESDDPVLDALGKLALSEGTEEEVLKQAEKLLA
```

</details>

---

## 6 · Interactive Dashboard, Repository Map & Scientific Scope

Launch the standalone 5-tab three-paradigm dashboard directly at **[troicc.github.io/binder-audit-pdl1](https://troicc.github.io/binder-audit-pdl1/)** (`docs/index.html`, featuring interactive `n = 68` scatter plots, `12 × 10 ns` MD trajectories, hotspot barcodes, self-hosted Blender Cycles MP4 cinema, an offline rotatable 3D viewer, and one-click FASTA export).

```text
binder-audit-pdl1/
├── README.md                                        # Narrative-aligned 3-paradigm overview, Figs 1–5 & Cycles PBR gallery
├── docs/index.html                                  # Standalone 5-tab interactive 3-paradigm dashboard (GitHub Pages)
├── assets/                                          # Unified Cycles PBR MP4/GIF/storyboards (incl. 2×2 10 ns MD) + Figs 1–5
├── figures/                                         # Publication-grade Figs 1–5 (300 DPI PNG + editable vector SVG)
├── data/                                            # Complete raw & audited CSVs/JSONs (505 S1 + 68 B2 + 23 AF3 + 12 MD)
│   ├── flow_traj/                                   # Flow Matching sc vs pure ODE vf convergence JSONs (400-step phase transition)
│   └── structures/                                  # Clean AF3 complex PDBs for Top RFD, BindCraft & Flow Matching leads
├── notebooks/                                       # Verified Colab Pro notebooks (Stage 1A RFD, 1B BC, 1C Complexa, 2 B2+AF3, 3 MD)
├── scripts/                                         # OpenMM 8+ MD protocol, PBC-safe audit, Figs 1–5 & Blender Cycles suite
│   └── blender_cycles/                              # Zero-offset PyMOL exporters, Cycles PBR renderers (incl. 2×2 MD) & compositors
└── reports/
    ├── binder_audit_final_report.md                 # Complete 3-paradigm Top 12 technical audit report (Chinese)
    └── LITERATURE_BENCHMARK_AND_COMPARISON_REPORT.md # 20-paper 2022–2026 PD-L1 & de novo binder benchmark
```

### Scope, Limitations & Recommended Next Steps
- **Dry-Lab Scope**: All findings are computational biophysical audits; wet-lab expression, SEC-MALS monomer verification, SPR/BLI kinetics ($K_D, k_{\text{on}}/k_{\text{off}}$), and PD-1/Atezolizumab competitive blockade remain future work.
- **Immediate High-ROI Dry-Lab Follow-Ups**: (1) Refold `fm_mpnn_bb01_seq1` (`AF2 = 0.8752, 0 Cys, Ala = 10.2%`) and top `FM + SolubleMPNN` hybrids in Boltz-2 + AF3 to test whether Flow backbones + SolubleMPNN overcome pure bare-prior FM's `AF3 ipSAE > 0.61` gap; (2) optionally apply surface-only (`> 5 Å` from PD-L1) `SolubleMPNN (T=0.2)` polish to `#1 rfd_bb49_seq1` (`AAAAAA` motif) prior to gene synthesis.
