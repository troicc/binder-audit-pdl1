# Binder-Audit: End-to-End De Novo PD-L1 Binder Design & Multi-Stage Orthogonal Audit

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

> **An open, fully reproducible computational protein-binder design & adversarial audit benchmark targeting human PD-L1 (`4ZQK`, hotspots `Ile54 / Tyr56 / Met115`).**  
> Rather than trusting single-model AlphaFold2 scores, this repository benchmarks **three generative paradigms head-to-head**: **Stage 1A (`RFdiffusion + SolubleMPNN`)**, **Stage 1B (`BindCraft`)**, and **Stage 1C (`NVIDIA BioNeMo Proteina-Complexa` Partially Latent All-Atom Flow Matching)** (`505` sequences evaluated), audits all top 0-Cys candidates with **two independent diffusion folding models (`Boltz-2`, `n = 68` + `AlphaFold3`, `n = 23`)** via exact **Dunbrack `ipSAE_min`** and **3D cross-model pose RMSD**, and stress-tests the balanced triple-paradigm Top 12 (`4 RFD + 4 BC + 4 FM`) in **12 × 10 ns explicit-solvent OpenMM 8+ molecular dynamics** with exact **PBC minimum-image unwrapping**.

---

## Visual Highlights: Blender 4.0 Cycles PBR Studio Showcase

> All molecular cinematography below is path-traced in **Blender 4.0 Cycles (AgX filmic tone mapping, deterministic `seed = 0`, zero flicker)** with Fresnel blown-frosted-glass → warm alabaster porcelain solidification, kiln-glazed celadon-jade hotspots (`Ile54 / Tyr56 / Met115`), and glossy sapphire-to-rose lacquered helices.

### 1. Reverse-Diffusion Genesis Storyboard (`t = 50 → 00`) & Quantitative Convergence Curve
Six keyframe milestones along the RFdiffusion SE(3) trajectory of `#1 rfd_bb49_seq1`, paired 1:1 with exact target–binder CoM extrusion (`0.69 Å → 16.5 Å`) and Cα backbone convergence to the final fold $X_0$.

<p align="center">
  <img src="assets/cycles_storyboard_diffusion_nature.png" alt="Blender Cycles 6-Frame Reverse-Diffusion Storyboard" width="98%" />
</p>

### 2. End-to-End Genesis → Full-Atom Settling → 10 ns Explicit-Solvent MD → 3D Pocket Inspection
Continuous four-act physical cinema of `#1 rfd_bb49_seq1`: **(I)** 240 noise atoms emerging from blown-glass PD-L1 as the receptor solidifies into alabaster porcelain; **(II)** smooth 3D Kabsch full-ribbon relaxation into the AF3 full-atom pose (`4.01 Å` sidechain settling, `0.82 Å` fold conservation); **(III)** 10 ns explicit-solvent OpenMM MD (`1.29 Å` Cα RMSD, `0` dissociation); **(IV)** true 1:1 3D orbital pocket inspection. ([Download HD MP4](assets/cycles_hero_genesis_to_md.mp4))

<p align="center">
  <img src="assets/cycles_hero_genesis_to_md.gif" alt="Blender Cycles Genesis to 10 ns MD Animation" width="84%" />
</p>

### 3. RFdiffusion Trajectory Mechanics — True Noisy State (`Xt-1`) vs. One-Step Clean Prediction (`pX0`)
Left shows the actual reverse-diffusion state emerging from the isotropic Gaussian prior $\mathcal{N}(0, I)$; right shows the neural network's single-step clean prediction $\hat{x}_0(x_t)$ snapping into the twin-helix blueprint right over the celadon-jade hotspot as early as `t ≈ 38`, before both converge (`Δ = 0.00 Å`) onto the docked complex. ([Download HD MP4](assets/cycles_dual_Xt1_vs_pX0.mp4))

<p align="center">
  <img src="assets/cycles_dual_Xt1_vs_pX0.gif" alt="Blender Cycles Dual Xt-1 vs pX0 Reverse Diffusion" width="96%" />
</p>

### 4. Orthogonal Cross-Model Structural Audit — 360° Turntable (`0.70 Å` Consensus vs. `26.92 Å` Pose-Flip)
True 1:1 3D 360° turntable (`6°/frame`) comparing **AlphaFold 3 (Cobalt Sapphire)** against **Boltz-2 (Burnished Gold)** on identical PD-L1 coordinates: `#1 rfd_bb49_seq1` locks into exact sub-Angstrom cross-model agreement (**`0.70 Å`**, left), whereas high-scoring false-positive `bc_l71_s897918_mpnn2` (Boltz-2 `ipSAE = 0.903`, AF3 `ipTM = 0.84`) binds the same hotspot face (`2.97–3.75 Å`) with an identical fold (`0.65 Å`) yet **flips upside-down by `158.2°`** (`N/C` termini swapped `37 Å`, **`26.92 Å` pose RMSD**, right) and is immediately intercepted. ([Download HD MP4](assets/cycles_orthogonal_consensus_360.mp4))

<p align="center">
  <img src="assets/cycles_orthogonal_consensus_360.gif" alt="Blender Cycles 360° Orthogonal Audit Consensus vs Pose-Flip" width="96%" />
</p>

### 5. Why Static Triple-Consensus Is Still Not Enough — 10 ns Explicit-Solvent MD Stress Test
Both designs passed **AF2 + Boltz-2 + AF3** with `<1.7 Å` inter-model agreement. Yet in 10 ns explicit TIP3P solvent (`300.9 K`, `4 fs` HMR, PBC-unwrapped), `#1 rfd_bb49_seq1` stays locked at **`1.70 Å`** (left) while `#8 bc_l80_mpnn6` visibly unravels its C-terminal α-helix (`Fold RMSD = 4.04 Å`, `Pose RMSD = 5.39 Å`, right).

<p align="center">
  <img src="assets/md_10ns_stable_vs_unfolding.gif" alt="10 ns Explicit Solvent MD Stability Comparison" width="92%" />
</p>

### 6. All-Atom Flow Matching Phase Transition (`t = 0.01 → 1.00`, Pure ODE Tortuosity `1.041`)
Six milestone frames along the **NVIDIA BioNeMo `Proteina-Complexa` Pure ODE Flow Matching** trajectory (`64 aa`, emerald-to-cerulean lacquer over frosted-glass → alabaster porcelain PD-L1 with terracotta-amber hotspots), paired 1:1 with quantitative convergence curves proving **straight-line ODE transport (`Path Tortuosity = 1.041` vs. stochastic `sc 8.226`)** and the **two-stage phase transition**: backbone topology $\hat{X}_1$ locks `< 2.0 Å` early (`t = 0.54`), while sequence crystallization surges late (`t = 0.88 → 0.98`).

<p align="center">
  <img src="assets/cycles_storyboard_flowmatching_nature.png" alt="Blender Cycles 6-Frame Flow Matching Phase Transition Storyboard" width="98%" />
</p>

### 7. Flow Matching Trajectory Mechanics — Live Pure-ODE `Xt` vs. One-Step Clean Prediction `X̂₁(Xt)`
Left shows the live ODE flow state $X_t$ gliding straight from isotropic Gaussian noise (`t = 0.01`) onto the PD-L1 hotspot pocket (`t = 1.00`); right shows the model's one-step clean prediction $\hat{X}_1(X_t)$ locking onto the docked fold early (`0.90 Å` at `t = 0.68`) before full-atom sidechain crystallization completes (`100%`). ([Download HD MP4](assets/cycles_flow_Xt_vs_X1hat.mp4))

<p align="center">
  <img src="assets/cycles_flow_Xt_vs_X1hat.gif" alt="Blender Cycles Flow Matching Dual Xt vs X1hat Animation" width="96%" />
</p>

### 8. Flow Matching 360° Orthogonal Audit — `#8 fm_self_bb07` (`1.11 Å` / `#1 MD 1.23 Å`) vs. `fm_self_bb40` (`21.09 Å` Boltz-2 Optimism Trap)
True 1:1 3D 360° turntable comparing **AlphaFold 3 (Emerald Jade)** against **Boltz-2 (Burnished Gold)** on Flow Matching candidates: `#8 fm_self_bb07` locks into **`1.11 Å` cross-model agreement** and goes on to set the **#1 lowest 10 ns MD Pose RMSD (`1.23 Å`) and #1 highest `f_nat` (`90.7%`) across all 12 complexes** (left), whereas Boltz-2's #1 FM candidate `fm_self_bb40` (`B2 ipSAE = 0.864`) collapses in AF3 (`ipSAE = 0.095`, **`21.09 Å` pose-flip**, right) and is immediately intercepted. ([Download HD MP4](assets/cycles_flow_orthogonal_360.mp4))

<p align="center">
  <img src="assets/cycles_flow_orthogonal_360.gif" alt="Blender Cycles Flow Matching 360° Orthogonal Audit Consensus vs Boltz-2 Optimism Trap" width="96%" />
</p>

---

## Six Key Scientific & Engineering Findings

| # | Audit Trap / Insight | Quantitative Evidence from This Study |
| :-: | :--- | :--- |
| **1** | **Single-Model AF2 Over-Optimization** | Across `n = 68` three-paradigm candidates, Stage 1 AF2 `ipTM` correlates only moderately with Boltz-2 `ipSAE_min` (Spearman **`r = 0.585`**; on RFD+BC alone **`r = 0.284`**). BindCraft's **AF2 Rank #1** (`l65_s963251_mpnn4`, AF2 `0.860`, Rosetta `dG = -54.66`) collapsed to Boltz-2 `ipSAE_min = 0.482`. Conversely, `l65_s810476_mpnn1` (AF2 `0.680`) and `fm_self_bb07` (AF2 `0.682`) were rescued into our top-performing MD leads (`1.39 Å` and **`1.23 Å`** pose RMSD!). |
| **2** | **High Scalar Confidence ≠ Unique Orientation (Boltz-2 "Optimism Trap")** | `bc_l71_s897918_mpnn2` scored **Boltz-2 `ipSAE_min = 0.903`** and AF3 `ipTM = 0.84`, yet 3D Kabsch superposition caught a **`158.2°` upside-down pose-flip (`26.92 Å`)**. Even more starkly on Flow Matching, **`fm_self_bb40`** ranked **#1 FM in Boltz-2** (`ipTM = 0.948`, `ipSAE_min = 0.864`) yet collapsed completely in AlphaFold3 (`ipTM = 0.450`, `ipSAE_min = 0.095`, **`21.09 Å` pose-flip**) — proving why AF3 + 3D pose consensus is mandatory. |
| **3** | **Causal Ablation Proof: Backbone Geometry Drives Poly-Ala, NOT SolubleMPNN** | **RFdiffusion + SolubleMPNN (`T=0.1`)** suffers severe **poly-Alanine bias (`35.4%` mean Ala**, `78.5% > 25%`, up to `52.3%` on `#7 rfd_bb12_seq3`). Running the **exact same SolubleMPNN (`T=0.1`, `rm_aa="C"`)** on **Proteina-Complexa Flow backbones** (`n = 100`) yields **`12.1%` mean Ala** — statistically identical to Complexa-Self (`12.0%`, **`p = 0.954`**) and massively separated from RFdiffusion+MPNN (**`p = 2.36 × 10⁻³⁷`**), proving RFdiffusion's idealized poly-helical backbone geometry (not SolubleMPNN itself) causes poly-Ala collapse. |
| **4** | **Flow Matching Speed, Phase Transition & 10 ns MD Stability Reversal** | **Proteina-Complexa** generates 50 all-atom designs in **`~0.98 Colab CU`** (`5.04 s/sample` on A100 — **3× cheaper than RFD, 35× cheaper than BindCraft**) with **100% (50/50)** triple-hotspot targeting (`3.21 / 2.85 / 3.04 Å`). Pure ODE (`vf`) achieves **Path Tortuosity = `1.041`** (vs `8.226` for stochastic `sc`), locking backbone topology early (`t = 0.54–0.62`) while sequence crystallizes late (`t = 0.79–0.98`). Despite stricter AF3 scores (`0.387–0.594`), in **10 ns explicit-solvent MD** Flow Matching matched/beat both rivals (`2.12 Å` Pose, best `0.99 Å` Fold): **`#8 fm_self_bb07`** earned **Pareto-optimal** status with the **#1 LOWEST Pose RMSD (`1.23 Å`) and #1 HIGHEST `f_nat` (`90.7%`) across all 12 complexes**! |
| **5** | **Three-Paradigm Developability Trade-Off** | **RFdiffusion** delivers our highest static triple-consensus leads (`#1 rfd_bb49`, `#2 rfd_bb38`, `AF3 ipSAE 0.75–0.79`) at the cost of `30.6%–52.3%` Ala. **BindCraft** (`~35 CU`) yields dense polar networks (`10.4–13.5` H-bonds/frame) and ultra-low Ala (`0.0%–6.2%`). **Proteina-Complexa Flow Matching** (`~0.98 CU`) hits the sweet spot of ultra-low compute, zero poly-Ala (`10.9%–12.1%`), natural hydrophilicity (`GRAVY -0.34` to `-1.31`), and rock-solid MD dynamics (`0.77–1.26 Å` Fold RMSD). |
| **6** | **Static PBC Wrapping Creates False Rejections** | In raw OpenMM `DCDReporter` trajectories, Chain B began wrapped into an adjacent periodic box across runs (apparent COM distance `82–127 Å`, misreporting `#1 rfd_bb49_seq1` as `16.97 Å` pose RMSD and `0 Å²` BSA). Exact **fractional + 27-neighbor minimum-image PBC unwrapping** recovered true bound states across all **12/12** runs (`300.8–301.0 K`, `0 NaN`, intact `Cys40–Cys114` disulfide at `2.04 Å`). |

---

## End-to-End Three-Paradigm Pipeline Architecture

```mermaid
flowchart LR
    T["Target: PD-L1 4ZQK A18-132<br/>Hotspots: A54, A56, A115<br/>Cys40-Cys114 Disulfide Intact"] --> S1A["Stage 1A: RFdiffusion<br/>50 BBs x 4 SolubleMPNN<br/>= 200 Seqs (~3 CU L4)"]
    T --> S1B["Stage 1B: BindCraft<br/>33 Trajs / 155 MPNN<br/>→ 18 Accepted (~35 CU A100)"]
    T --> S1C["Stage 1C: Proteina-Complexa Flow<br/>50 Self + 100 MPNN Ablation<br/>= 150 Seqs (~0.98 CU A100)"]
    S1A -->|"AF2 Top 25"| S2A["Stage 2A: Boltz-2 (n=68)<br/>Target Full MSA + Diffusion<br/>Exact Dunbrack ipSAE_min"]
    S1B -->|"All 18 Accepted"| S2A
    S1C -->|"Top 25 0-Cys Self"| S2A
    S2A -->|"Balanced Top 23 (8 RFD + 7 BC + 8 FM)"| S2B["Stage 2B: AlphaFold3 (n=23)<br/>Dunbrack ipSAE_min<br/>+ AF3 ↔ Boltz-2 3D Pose RMSD"]
    S2B -->|"Balanced Top 12 (4 RFD + 4 BC + 4 FM)"| S3["Stage 3: OpenMM 8+ MD<br/>12 x 10 ns Explicit TIP3P<br/>PBC Unwrap + Contact Barcodes"]
    S3 -->|"11/12 Stable, 1 Unfolding Caught"| FIN["Tier-1 Wet-Lab Shortlist<br/>6 Diverse 3-Paradigm Leads<br/>(2 RFD + 3 BC + 1 Pareto FM)"]
```

---

## Publication-Grade Quantitative Audit (3 Paradigms · 300 DPI + SVG)

### Figure 1 · Three-Paradigm Benchmark: Audit Scores, Measured Compute Cost & Poly-Ala Trade-Off
<p align="center">
  <img src="assets/fig1_generator_benchmark.png" alt="Three-Paradigm Generator Benchmark, Measured Compute Cost, and Solubility Trade-Off" width="98%" />
</p>

### Figure 2 · Orthogonal Structural Audit (`AF2 → Boltz-2 (n=68) → AF3 (n=23)`) & Pose-Flip Interception
<p align="center">
  <img src="assets/fig2_orthogonal_validation.png" alt="Orthogonal Validation and Pose Agreement across 3 Paradigms" width="96%" />
</p>

### Figure 3 · 12 × 10 ns PBC-Corrected OpenMM MD Trajectories & Hotspot Contact Barcodes
<p align="center">
  <img src="assets/fig3_md_stability_barcodes.png" alt="12 x 10 ns MD Stability and Hotspot Barcodes" width="98%" />
</p>

### Figure 4 · Multi-Objective Pareto Wet-Lab Selection & 12×12 Sequence Diversity Matrix
<p align="center">
  <img src="assets/fig4_pareto_wetlab_shortlist.png" alt="Pareto Frontier and 12x12 Sequence Diversity Matrix" width="96%" />
</p>

### Figure 5 · Flow Matching Phase Transition (`vf` ODE vs `sc`) & Poly-Ala Causal Ablation Proof (`p = 2.4×10⁻³⁷`)
<p align="center">
  <img src="assets/fig5_flow_matching_mechanics_ablation.png" alt="Flow Matching Phase Transition and Poly-Ala Causal Ablation Proof" width="96%" />
</p>

---

## 4K Ray-Traced Three-Paradigm Champions (`#1 RFdiffusion` · `#1 BindCraft` · `#1 Flow Matching MD`)

<table>
  <tr>
    <td width="33%"><img src="assets/hero_rank1_rfd_bb49_seq1_4K.png" alt="Rank #1 rfd_bb49_seq1 4K Render" /></td>
    <td width="33%"><img src="assets/hero_rank3_bc_l61_s608649_4K.png" alt="Rank #3 bc_l61_s608649_mpnn1 4K Render" /></td>
    <td width="33%"><img src="assets/hero_rank8_fm_self_bb07_4K.png" alt="Rank #8 fm_self_bb07 4K Render" /></td>
  </tr>
  <tr>
    <td align="center"><b>#1 Overall (RFdiffusion) · <code>rfd_bb49_seq1</code></b><br/>Score 92.38 · AF3↔B2 <b>0.70 Å</b> · MD <b>1.70 Å</b> · BSA <b>1002 Å²</b></td>
    <td align="center"><b>#3 Overall / #1 BindCraft · <code>bc_l61_s608649</code></b><br/>Score 86.23 · MD <b>1.60 Å</b> · <b>f<sub>nat</sub> 88.3%</b> · <b>13.5 H-bonds</b></td>
    <td align="center"><b>#8 Pareto (Flow Matching) · <code>fm_self_bb07</code></b><br/><b>#1 MD 1.23 Å</b> · <b>#1 f<sub>nat</sub> 90.7%</b> · Ala <b>10.9%</b> · <b>~0.98 CU</b></td>
  </tr>
</table>

---

## Final Top 12 Three-Paradigm MD-Audited Leaderboard

| Rank | Design ID | Paradigm | Len | Audit Score | AF2 `ipTM` | B2 `ipSAE` | AF3 `ipSAE` | `AF3↔B2` RMSD | MD Pose (5–10 ns) | MD Fold (5–10 ns) | `f_nat` | Hotspots `I54/Y56/M115` | BSA (Å²) | H-bonds | GRAVY / Ala% | Verdict |
| :-: | :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| **1** | `rfd_bb49_seq1` | RFD | 60 | **92.38** | 0.858 | **0.897** | **0.793** | **0.70 Å** | **1.70 Å** | 1.16 Å | 82.9% | **100/100/100%** | **1001.6** | 8.8 | -0.29 / 35.0% | **Tier 1 (Lead · Pareto)** |
| **2** | `rfd_bb38_seq1` | RFD | 57 | **88.77** | 0.791 | 0.849 | 0.750 | 1.08 Å | **1.36 Å** | **0.72 Å** | 87.2% | **100/100/100%** | 834.3 | 11.3 | -0.19 / 36.8% | **Tier 1 (Pareto · Rigid)** |
| **3** | `bc_l61_s608649_mpnn1` | BC | 61 | **86.23** | 0.820 | 0.862 | 0.667 | 1.49 Å | **1.60 Å** | 1.37 Å | 88.3% | **100/100/100%** | 798.5 | **13.5** | -0.49 / **4.9%** | **Tier 1 (BC Lead · Pareto)** |
| **4** | `bc_l74_s509981_mpnn5` | BC | 74 | **85.48** | 0.830 | 0.842 | **0.759** | 1.35 Å | 2.70 Å | 0.92 Å | 68.5% | **100/100/100%** | **950.8** | 12.1 | -0.79 / **5.4%** | **Tier 1 (High BSA)** |
| **5** | `bc_l65_s810476_mpnn1` | BC | 65 | **84.93** | 0.680 | 0.866 | 0.697 | 2.27 Å | **1.39 Å** | **0.84 Å** | 77.4% | **100/100/100%** | 909.5 | 10.4 | **-1.58 / 0.0%** | **Tier 1 (AF2 Rescue)** |
| **6** | `rfd_bb40_seq1` | RFD | 72 | **80.60** | 0.776 | 0.884 | 0.706 | 1.94 Å | 2.85 Å | 1.01 Å | 80.1% | 100/100/99.5% | 862.1 | 8.0 | -0.35 / 30.6% | Tier 2 (Backup) |
| **7** | `rfd_bb12_seq3` | RFD | 65 | **80.41** | 0.782 | 0.873 | 0.704 | 2.01 Å | 2.47 Å | 1.33 Å | 84.1% | 100/100/100% | 921.6 | 9.5 | **+0.48 / 52.3%** | Tier 2 (Poly-Ala Risk) |
| **8** | **`fm_self_bb07`** | **FM** | 64 | **78.47** | 0.682 | 0.854 | 0.482 | **1.11 Å** | **1.23 Å ★** | **0.77 Å** | **90.7% ★** | 99.5/100/99.5% | 745.8 | 9.1 | -0.34 / **10.9%** | **Tier 1 (Pareto FM · #1 MD!)** |
| **9** | `fm_self_bb08` | **FM** | 71 | **76.33** | 0.781 | 0.747 | 0.541 | 7.23 Å | **1.67 Å** | 0.99 Å | 85.5% | **100/100/100%** | 835.9 | 7.1 | **-1.31 / 11.3%** | Tier 2 (FM Soluble Backup) |
| **10** | `fm_self_bb38` | **FM** | 58 | **74.95** | 0.822 | 0.784 | 0.594 | **1.01 Å** | 2.55 Å | 0.92 Å | 78.0% | **100/100/100%** | 608.6 | 2.0 | -0.72 / **12.1%** | Tier 2 (FM Top AF3) |
| **11** | `fm_self_bb24` | **FM** | 62 | **68.67** | 0.790 | 0.791 | 0.387 | **1.27 Å** | 3.05 Å | 1.26 Å | 75.2% | 100/99.5/100% | 643.2 | 6.1 | -0.39 / **11.3%** | Tier 2 (FM Compact) |
| **12** | `bc_l80_s126955_mpnn6` | BC | 80 | **66.45** | 0.830 | 0.808 | 0.686 | 1.66 Å | **5.39 Å** | **4.04 Å** | 88.2% | 100/100/100% | 795.2 | 4.6 | -1.08 / 6.2% | **Tier 3 (MD Unfold)** |

> All **12/12** MD trajectories completed full `1000 frames / 10.0 ns` (`2.5M × 4 fs` HMR), `300.80–300.99 K`, `0 NaN`, with PD-L1 intramolecular disulfide `Cys40–Cys114` intact at `2.03–2.04 Å`. Per-paradigm MD means: **FM Pose `2.12 Å` / Fold `0.99 Å` (#1)** vs **RFD `2.10 Å` / `1.06 Å`** vs **BC `2.77 Å` / `1.79 Å`**.

<details>
<summary><b>Click to expand Tier-1 Three-Paradigm Wet-Lab FASTA Sequences (6 Leads: 2 RFD + 3 BC + 1 Pareto FM, 0 Cys)</b></summary>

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

## Interactive Dashboard & Repository Layout

Enable **GitHub Pages** (`Settings → Pages → Source: main / docs`) to launch the built-in 5-tab three-paradigm interactive dashboard (`docs/index.html`) directly in the browser (featuring hoverable `n=68` AF2↔Boltz-2 scatter plots, toggleable `12 × 10 ns` MD trajectories, hotspot barcodes, an offline 3D rotatable Canvas viewer covering RFdiffusion, BindCraft & Flow Matching AF3 complexes, and one-click FASTA export).

```text
binder-audit-pdl1/
├── README.md                                        # Three-paradigm overview, Blender Cycles gallery & Top 12 audit
├── docs/index.html                                  # Standalone 5-tab 3-paradigm interactive dashboard (GitHub Pages ready)
├── assets/                                          # Blender 4.0 Cycles PBR MP4/GIF/storyboard + 4K renders + 300-DPI Figs 1–5
├── figures/                                         # Publication-grade Figs 1–5 (300 DPI PNG + vector SVG)
├── data/                                            # Complete raw & audited CSVs/JSONs (505 S1 + 68 B2 + 23 AF3 + 12 MD)
│   ├── flow_traj/                                   # Flow Matching sc vs pure ODE vf convergence JSONs (400-step phase transition)
│   └── structures/                                  # Clean AF3 complex PDBs for Top RFD, BindCraft & Flow Matching leads
├── notebooks/                                       # Verified Colab Pro notebooks (Stage 1A RFD, 1B BC, 1C Complexa, 2 B2+AF3, 3 OpenMM MD)
├── scripts/                                         # OpenMM 8+ MD protocol, PBC-safe 3-paradigm audit, figure & Blender Cycles renderers
│   └── blender_cycles/                              # Zero-offset PyMOL mesh exporter, Cycles PBR studio engine & Swiss compositor
└── reports/
    ├── binder_audit_final_report.md                 # Full technical audit report (Chinese)
    └── LITERATURE_BENCHMARK_AND_COMPARISON_REPORT.md # 20-paper 2022–2026 PD-L1 & de novo binder benchmark
```

---

## Scope, Limitations & Next Steps

- **Dry-Lab Scope**: This repository presents a complete **computational design and orthogonal biophysical audit benchmark**. Wet-lab expression, SPR/BLI binding kinetics ($K_D$, $k_{\text{on}}/k_{\text{off}}$), and PD-1/PD-L1 competitive blockade assays have not yet been performed on these new candidates.
- **Recommended Pre-Synthesis Polish**: Before wet-lab gene synthesis, non-interface surface positions (`>5 Å` from PD-L1) on `#1 rfd_bb49_seq1` (`AAAAAA` motif) and `#2 rfd_bb38_seq1` can optionally undergo one round of surface-only SolubleMPNN redesign (`T=0.2`, fixed interface/core) and be tested in parallel with the zero-poly-Ala BindCraft leads (`#3`, `#4`, `#5`) and our Flow Matching Pareto MD champion (`#8 fm_self_bb07`, `1.23 Å` Pose RMSD, `90.7% f_nat`).
