# Binder-Audit: End-to-End De Novo PD-L1 Binder Design & Multi-Stage Orthogonal Audit

<p align="center">
  <a href="https://troicc.github.io/binder-audit-pdl1/"><img src="https://img.shields.io/badge/Live%20Dashboard-Interactive%203D%20Audit-0072B2?style=for-the-badge" alt="Live Dashboard" /></a>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Target-Human%20PD--L1%20(4ZQK%20A18--132)-0072B2?style=flat-square" alt="Target" />
  <img src="https://img.shields.io/badge/Generators-RFdiffusion%20%2B%20BindCraft-009E73?style=flat-square" alt="Generators" />
  <img src="https://img.shields.io/badge/Orthogonal%20Audit-Boltz--2%20%2B%20AF3%20(ipSAE__min)-E69F00?style=flat-square" alt="Orthogonal Audit" />
  <img src="https://img.shields.io/badge/Dynamics-OpenMM%208%2B%2010%20ns%20Explicit%20MD-D55E00?style=flat-square" alt="MD" />
  <img src="https://img.shields.io/badge/License-MIT-64748B?style=flat-square" alt="License" />
</p>

> **An open, fully reproducible computational protein-binder design & adversarial audit benchmark targeting human PD-L1 (`4ZQK`, hotspots `Ile54 / Tyr56 / Met115`).**  
> Rather than trusting single-model AlphaFold2 scores, this repository benchmarks **RFdiffusion + SolubleMPNN** head-to-head against **BindCraft**, audits all top candidates with **two independent diffusion folding models (Boltz-2 + AlphaFold3)** via exact **Dunbrack `ipSAE_min`** and **3D cross-model pose RMSD**, and stress-tests the balanced triple-consensus Top 8 in **10 ns explicit-solvent OpenMM 8+ molecular dynamics** with exact **PBC minimum-image unwrapping**.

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

---

## Four Key Scientific & Engineering Findings

| # | Audit Trap / Insight | Quantitative Evidence from This Study |
| :-: | :--- | :--- |
| **1** | **Single-Model AF2 Over-Optimization** | Across `n = 43` top candidates, Stage 1 AF2 `ipTM` correlates only weakly with independent Boltz-2 `ipTM` (Spearman **`r = 0.284`**, `p = 0.065`). BindCraft's **AF2 Rank #1** (`l65_s963251_mpnn4`, AF2 `0.860`, Rosetta `dG = -54.66`) collapsed to **`#40/43`** in Boltz-2 (`0.833`, `ipSAE_min = 0.48`). Conversely, `l65_s810476_mpnn1` (AF2 `0.680`, nearly discarded) was rescued by Boltz-2 (`0.952`), AF3 (`0.880`), and 10 ns MD (**`1.39 Å`** pose RMSD, `GRAVY = -1.58`). |
| **2** | **High Scalar Confidence ≠ Unique Binding Orientation** | `bc_l71_s897918_mpnn2` scored **#2 in Boltz-2** (`ipTM = 0.957`, `ipSAE_min = 0.903`) and `0.84` in AF3, yet 3D Kabsch superposition revealed that although both models dock the same fold (`0.65 Å`) onto the PD-L1 hotspot patch (`2.97–3.75 Å`), they **flip the binder nearly upside-down by `158.2°`** (`N/C` termini shifted `37 Å`, **`26.92 Å` pose RMSD**) — exposing degenerate/non-specific orientation ambiguity caught immediately by `AF3 ipSAE_min` (`0.620`) and cross-model pose RMSD auditing. |
| **3** | **RFdiffusion vs. BindCraft Developability Trade-Off** | **RFdiffusion + SolubleMPNN** delivers higher backbone yield per GPU-hour (`51/200` AF2 ≥ `0.6`, 15 unique backbones ≥ `0.75` in ~1.5 h L4) and our #1/#2 rigid leads, but low-temperature SolubleMPNN (`T=0.1`) introduces a pronounced **poly-Alanine bias (`30.6%–52.3% Ala`)** (`#7 rfd_bb12_seq3` reaches `52.3% Ala`, `GRAVY = +0.49`). **BindCraft** (`33` trajectories / `155` MPNN → `18` Accepted on A100) costs more compute, yet its top MD leads have **`0.0%–5.4% Ala`**, high sequence diversity (`≤14.6%` identity), dense H-bond networks (`10.4–13.5 / frame`), and strong hydrophilicity (`GRAVY -0.49` to `-1.58`). |
| **4** | **Static PBC Wrapping Creates False Rejections** | In raw OpenMM `DCDReporter` trajectories, Chain B began wrapped into an adjacent periodic box across all 8 runs (apparent COM distance **`82.3–127.4 Å`**, misreporting `#1 rfd_bb49_seq1` as `16.97 Å` pose RMSD and `0 Å²` BSA). Exact **fractional + 27-neighbor minimum-image PBC unwrapping** recovered true bound states (`17.7–21.9 ± 0.15–0.43 Å`), revealing `#1`'s true **`1.70 Å`** stability and intact `Cys40–Cys114` disulfide (`2.04 Å`). |

---

## End-to-End Pipeline Architecture

```mermaid
flowchart LR
    T["Target: PD-L1 4ZQK A18-132<br/>Hotspots: A54, A56, A115<br/>Cys40-Cys114 Disulfide Intact"] --> S1A["Stage 1A: RFdiffusion<br/>50 Backbones x 4 SolubleMPNN<br/>= 200 Seqs (0 Cys)"]
    T --> S1B["Stage 1B: BindCraft<br/>33 Trajs / 155 MPNN<br/>-> 18 Accepted (10 Backbones)"]
    S1A -->|"AF2 Top 25"| S2A["Stage 2A: Boltz-2 (n=43)<br/>Target Full MSA + Diffusion<br/>Exact Dunbrack ipSAE_min"]
    S1B -->|"All 18 Accepted"| S2A
    S2A -->|"Diverse Top 15 (8 RFD + 7 BC)"| S2B["Stage 2B: AlphaFold3 (n=15)<br/>Dunbrack ipSAE_min<br/>+ AF3<->Boltz-2 3D Pose RMSD"]
    S2B -->|"Balanced Top 8 (4 RFD + 4 BC)"| S3["Stage 3: OpenMM 8+ MD<br/>8 x 10 ns Explicit TIP3P<br/>PBC Unwrap + Contact Barcodes"]
    S3 -->|"7/8 Stable, 1 Unfolding Caught"| FIN["Tier-1 Wet-Lab Shortlist<br/>Top 5 Diverse Leads<br/>(2 RFD + 3 BindCraft)"]
```

---

## Publication-Grade Quantitative Audit

### Figure 1 · RFdiffusion vs. BindCraft: Stage Scores, Measured Compute Cost & Solubility Trade-Off
<p align="center">
  <img src="assets/fig1_generator_benchmark.png" alt="Generator Benchmark, Measured Compute Cost, and Solubility Trade-Off" width="98%" />
</p>

### Figure 2 · Orthogonal Structural Audit (`AF2 → Boltz-2 → AF3`) & Pose-Flip Interception
<p align="center">
  <img src="assets/fig2_orthogonal_validation.png" alt="Orthogonal Validation and Pose Agreement" width="96%" />
</p>

### Figure 3 · 10 ns PBC-Corrected OpenMM MD Trajectories & Hotspot Contact Barcodes
<p align="center">
  <img src="assets/fig3_md_stability_barcodes.png" alt="10 ns MD Stability and Hotspot Barcodes" width="98%" />
</p>

### Figure 4 · Multi-Objective Pareto Wet-Lab Selection & Sequence Diversity Matrix
<p align="center">
  <img src="assets/fig4_pareto_wetlab_shortlist.png" alt="Pareto Frontier and Sequence Diversity Matrix" width="96%" />
</p>

---

## 4K Ray-Traced Champion Structures (`#1 RFdiffusion` vs. `#1 BindCraft`)

<table>
  <tr>
    <td width="50%"><img src="assets/hero_rank1_rfd_bb49_seq1_4K.png" alt="Rank #1 rfd_bb49_seq1 4K Render" /></td>
    <td width="50%"><img src="assets/hero_rank3_bc_l61_s608649_4K.png" alt="Rank #3 bc_l61_s608649_mpnn1 4K Render" /></td>
  </tr>
  <tr>
    <td align="center"><b>#1 Overall (RFdiffusion) · <code>rfd_bb49_seq1</code></b><br/>Score 92.38 · AF3↔B2 <b>0.70 Å</b> · MD <b>1.70 Å</b> · BSA <b>1008 Å²</b></td>
    <td align="center"><b>#3 Overall / #1 BindCraft · <code>bc_l61_s608649_mpnn1</code></b><br/>Score 86.23 · MD <b>1.60 Å</b> · <b>f<sub>nat</sub> 88.3%</b> · <b>13.5 H-bonds/frame</b></td>
  </tr>
</table>

---

## Final Top 8 MD-Audited Leaderboard

| Rank | Design ID | Generator | Len | Audit Score | AF2 `ipTM` | B2 `ipSAE` | AF3 `ipSAE` | `AF3↔B2` RMSD | MD Pose (5–10 ns) | MD Fold (5–10 ns) | `f_nat` | Hotspots `I54/Y56/M115` | BSA (Å²) | H-bonds | GRAVY / Ala% | Verdict |
| :-: | :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| **1** | `rfd_bb49_seq1` | RFD | 60 | **92.38** | 0.858 | **0.897** | **0.793** | **0.70 Å** | **1.70 Å** | 1.16 Å | 82.9% | **100/100/100%** | **1007.8** | 8.8 | -0.30 / 35.0% | **Tier 1 (Lead)** |
| **2** | `rfd_bb38_seq1` | RFD | 57 | **88.77** | 0.791 | 0.849 | 0.750 | 1.08 Å | **1.36 Å** | **0.72 Å** | 87.2% | **100/100/100%** | 823.3 | 11.3 | -0.19 / 36.8% | **Tier 1 (Most Rigid)** |
| **3** | `bc_l61_s608649_mpnn1` | BC | 61 | **86.23** | 0.820 | 0.862 | 0.667 | 1.49 Å | **1.60 Å** | 1.37 Å | **88.3%** | **100/100/100%** | 795.8 | **13.5** | -0.49 / **4.9%** | **Tier 1 (BC Lead)** |
| **4** | `bc_l74_s509981_mpnn5` | BC | 74 | **85.48** | 0.830 | 0.842 | **0.759** | 1.35 Å | 2.70 Å | 0.92 Å | 68.5% | **100/100/100%** | **949.7** | 12.1 | -0.79 / **5.4%** | **Tier 1 (High BSA)** |
| **5** | `bc_l65_s810476_mpnn1` | BC | 65 | **84.93** | 0.680 | 0.866 | 0.697 | 2.27 Å | **1.39 Å** | **0.84 Å** | 77.4% | **100/100/100%** | 909.6 | 10.4 | **-1.58 / 0.0%** | **Tier 1 (AF2 Rescue)** |
| **6** | `rfd_bb40_seq1` | RFD | 72 | **80.60** | 0.776 | 0.884 | 0.706 | 1.94 Å | 2.85 Å | 1.01 Å | 80.1% | 100/100/99.5% | 850.3 | 8.0 | -0.35 / 30.6% | Tier 2 (Backup) |
| **7** | `rfd_bb12_seq3` | RFD | 65 | **80.41** | 0.782 | 0.873 | 0.704 | 2.01 Å | 2.47 Å | 1.33 Å | 84.1% | 100/100/100% | 922.8 | 9.5 | **+0.49 / 52.3%** | Tier 2 (Poly-Ala Risk) |
| **8** | `bc_l80_s126955_mpnn6` | BC | 80 | **66.45** | 0.830 | 0.808 | 0.686 | 1.66 Å | **5.39 Å** | **4.04 Å** | 88.2% | 100/100/100% | 798.4 | 4.6 | -1.08 / 6.2% | **Tier 3 (MD Unfold)** |

> All 8 MD trajectories completed full `1000 frames / 10.0 ns` (`2.5M × 4 fs` HMR), `300.80–300.96 K`, `0 NaN`, with PD-L1 intramolecular disulfide `Cys40–Cys114` intact at `2.03–2.04 Å`.

<details>
<summary><b>Click to expand Tier-1 Wet-Lab FASTA Sequences (Top 5, 0 Cys, &lt;19% Cross-Generator Identity)</b></summary>

```fasta
>Tier1_Rank1_rfd_bb49_seq1 | RFdiffusion | 60aa | MW=6.21kDa | pI=4.36 | Score=92.38
SELKDDLEFAERALALAREALAEKEAGEATPENAAAAAALAEGAAELERKAAELKAQLEA
>Tier1_Rank2_rfd_bb38_seq1 | RFdiffusion | 57aa | MW=5.86kDa | pI=5.06 | Score=88.77
TEELLAGARFARRAAENARRRAAELEAAGGSPELIAATRANAEALEALAAELEAKAA
>Tier1_Rank3_bc_PDL1_4zqk_l61_s608649_mpnn1 | BindCraft | 61aa | MW=7.19kDa | pI=5.07 | Score=86.23
MSLEELLKKVEEEIKKFSGQEISKFDTEFKILFVRFLRHQSGALSEEEAELVIKKLKEEAE
>Tier1_Rank4_bc_PDL1_4zqk_l74_s509981_mpnn5 | BindCraft | 74aa | MW=8.95kDa | pI=4.39 | Score=85.48
SSDVEWFERLLRRLLRDIVEEDYESSLDLFRVLYEQLTGEKYSDEEMREIARELYGDEEAIREMAERFVARNGS
>Tier1_Rank5_bc_PDL1_4zqk_l65_s810476_mpnn1 | BindCraft | 65aa | MW=8.39kDa | pI=5.98 | Score=84.93
RRKSRMEMMFELYQYLKEKGYSHMERQEKVIELQRRLTSSEKRHDHEYREKVYKEFMEEVEEELE
```

</details>

---

## Interactive Dashboard & Repository Layout

Enable **GitHub Pages** (`Settings → Pages → Source: main / docs`) to launch the built-in 5-tab interactive dashboard (`docs/index.html`) directly in the browser (featuring hoverable AF2↔Boltz-2 scatter plots, toggleable MD trajectories, hotspot barcodes, an offline 3D rotatable Canvas viewer, and one-click FASTA export).

```text
binder-audit-pdl1/
├── README.md                                        # Project overview & Blender Cycles PBR gallery
├── docs/index.html                                  # Standalone 5-tab interactive dashboard (GitHub Pages ready)
├── assets/                                          # Blender 4.0 Cycles PBR MP4/GIF/storyboard + 4K renders + 300-DPI figures
├── data/                                            # Complete raw & audited CSVs (200 RFD + 18 BC + 43 B2 + 15 AF3 + 8 MD)
│   └── structures/                                  # Clean Tier-1 Top 5 AF3 complex PDBs (Chain A 18-132, Chain B 1-L)
├── notebooks/                                       # Verified Colab Pro notebooks (micromamba Python 3.11 + auto-resume + auto-unassign)
├── scripts/                                         # OpenMM 8+ MD protocol, PBC-safe audit, figure & Blender Cycles PBR renderers
│   └── blender_cycles/                              # Zero-offset PyMOL mesh exporter, Cycles PBR studio engine & Swiss compositor
└── reports/
    ├── binder_audit_final_report.md                 # Full technical audit report (Chinese)
    └── LITERATURE_BENCHMARK_AND_COMPARISON_REPORT.md # 20-paper 2022–2026 PD-L1 & de novo binder benchmark
```

---

## Scope, Limitations & Next Steps

- **Dry-Lab Scope**: This repository presents a complete **computational design and orthogonal biophysical audit benchmark**. Wet-lab expression, SPR/BLI binding kinetics ($K_D$, $k_{\text{on}}/k_{\text{off}}$), and PD-1/PD-L1 competitive blockade assays have not yet been performed on these new candidates.
- **Recommended Pre-Synthesis Polish**: Before wet-lab gene synthesis, non-interface surface positions (`>5 Å` from PD-L1) on `#1 rfd_bb49_seq1` (`AAAAAA` motif) and `#2 rfd_bb38_seq1` can optionally undergo one round of surface-only SolubleMPNN redesign (`T=0.2`, fixed interface/core) to reduce poly-Ala surface hydrophobicity and be tested in parallel with the zero-poly-Ala BindCraft Tier-1 leads (`#3`, `#4`, `#5`).
