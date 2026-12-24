# De Novo PD-L1 蛋白结合子设计与正交审计：领域代表性文献深度综述与 `binder-audit-pdl1` 全面对标报告

> **撰写目的**：系统梳理 2022–2026 年间在 **PD-L1（PDB `4ZQK` 等）从头蛋白结合子设计** 与 **多模型正交筛选 / 评分基准 / 动力学审计** 两条主线上的代表性论文，逐篇拆解其方法学架构、关键数学指标与真实湿实验成果，并与本项目 [`binder-audit-pdl1`](https://github.com/troicc/binder-audit-pdl1) 进行逐维度、客观严谨的定量对标。  
> **数据核验原则**：本报告引用的所有文献命中率、解离常数 $K_D$、结构 RMSD、评分阈值与本项目指标均严格核对自原始论文（Nature / Nature Communications / PMC / bioRxiv / medRxiv / arXiv）及本项目终期审计数据 [`audit_master_summary.json`](file:///home/antigravity/binder_audit_analysis/final_audit/audit_master_summary.json)，绝不虚构实验结论或夸大干实验推论。

---

## 一、全局技术演进图谱（2022–2026）

从 2022 年纯物理能量驱动的 Rosetta 设计，到 2023–2025 年深度学习扩散/幻觉生成，再到 2025–2026 年全原子统一模型与正交审计范式，**PD-L1 胞外 IgV 结构域（天然 PD-1 结合界面为相对平坦的 β-折叠片，核心疏水热点 `Ile54 / Tyr56 / Met115`）** 始终是检验从头结合子设计能力的“黄金标准靶点（Benchmark Target）”。

```mermaid
flowchart LR
    G1["第一代 2022<br/>物理能量+海量展示<br/>Cao et al. Nature 2022<br/>Rosetta RifDock<br/>命中率 <0.1%"]
    G2["第二代 2023<br/>DL 过滤 + 骨架扩散<br/>Bennett 2023 / Watson 2023<br/>RFdiffusion + MPNN + AF2-IG<br/>命中率 ~19%"]
    G3["第三代 2024-2025<br/>AF2 反向传播 + 闭源SOTA<br/>AlphaProteo 2024 / BindCraft 2025<br/>PD-L1 命中率 15% - 77.8%"]
    G4["第四代 2025-2026<br/>全原子扩散 + 正交审计<br/>Latent-X / PXDesign / BoltzGen / RFD3<br/>Dunbrack ipSAE + Overath 3766<br/>PD-L1 命中率 49% - 82.4%, pM级"]
    OUR["本项目 binder-audit-pdl1<br/>RFD vs BindCraft 头对头<br/>+ Boltz-2 / AF3 ipSAE_min<br/>+ 跨模型RMSD + 10ns 显式水MD"]

    G1 --> G2 --> G3 --> G4
    G2 -. "Stage 1A 路线" .-> OUR
    G3 -. "Stage 1B 路线" .-> OUR
    G4 -. "Stage 2-3 正交审计范式" .-> OUR
```

---

## 二、主线 A：PD-L1 从头蛋白结合子设计代表性论文详解

### 2.1 第一代物理基准：Cao et al., *Nature* 2022
- **论文**：*Design of protein-binding proteins from the target structure alone*, *Nature* **605**, 551–560 (2022). [Nature / ResearchGate](https://www.researchgate.net/publication/359487264_Design_of_protein-binding_proteins_from_the_target_structure_alone)
- **核心方法**：
  1. **纯物理能量驱动**：以目标蛋白刚性晶体结构为唯一输入，先在目标表面生成海量离散氨基酸旋转异构体场（Rotamer Interaction Field, **RifGen**），再将数千个预构建的小蛋白骨架库（50–65 aa 螺旋束等）刚体对接到热点区域（**RifDock / PatchDock**）。
  2. **二级结构基序重采样（Motif Resampling）**：从首轮宽搜索设计中提取与靶点结合能最优的局部二级结构基序（Clustered Privileged Motifs），通过 `MotifGraft` 重新嫁接回骨架库，并进行 Rosetta `FastDesign`（允许有限骨架扭转角松弛）优化界面与内核。
  3. **超高通量湿实验筛选**：在 12 个治疗相关靶点（含 TrkA、EGFR、IGF1R、IL-7Rα、InsulinR、PDGFR、FGFR2、CD3 等）上通过寡核苷酸芯片合成 **15,000–100,000 条/靶点** 序列库，结合酵母表面展示（Yeast Surface Display, FACS 分选）筛选。
- **核心成果与局限**：
  - 首次证明仅凭靶点三维结构即可从头设计出覆盖多类蛋白界面的微蛋白结合子；未经亲和力成熟的初始结合子 $K_D$ 约 **`100 nM – 2 µM`**，经位点饱和突变（SSM）与组合文库亲和力成熟后可达 **`100 pM – 10 nM`**。
  - **核心瓶颈**：纯物理评分的实验原始命中率极低（普遍 **`< 0.1%`**，多数靶点在 0.01%–0.1% 区间），极度依赖数万级高通量酵母展示与多轮体外进化；且由于刚体骨架固定，难以适配平坦或带电界面。

---

### 2.2 深度学习过滤转折点：Bennett et al., *Nature Communications* 2023
- **论文**：*Improving de novo protein binder design with deep learning*, *Nature Communications* **14**, 2625 (2023). [综述引证 PMC12973395](https://pmc.ncbi.nlm.nih.gov/articles/PMC12973395/)
- **核心方法**：
  1. **ProteinMPNN 替代 Rosetta 序列设计**：保持 Rosetta 生成的结合子骨架不变，用逆向折叠神经网络 **ProteinMPNN** 重新设计氨基酸序列，大幅提升可折叠性与单表达率。
  2. **AlphaFold2 Initial Guess（AF2-IG）过滤**：提出里程碑式的 `initial_guess` 协议——将靶点结构作为固定模板输入，把设计好的结合子坐标作为 AF2 结构模块的初始坐标猜测，跳过昂贵的 MSA 构建，单序列预测复合物结构。
  3. **核心判据 `pae_interaction`（`i_pAE`）**：系统性回溯验证 Cao et al. (2022) 的大规模湿实验真/假阳性数据，发现 AF2 的链间预测对齐误差 **`pae_interaction < 10 Å`**（结合 `pLDDT > 80–90` 与 `RMSD < 2 Å`）能极强地区分真实结合子与假阳性。
- **核心成果与局限**：
  - 将实验结合成功率在物理方法基础上直接提升了 **约 10 倍（~10×）**，确立了此后两年全行业通用的“生成骨架 → ProteinMPNN → AF2-IG 过滤”三段式标准范式（即 `dl_binder_design` 流水线）。
  - **局限**：仍高度依赖 AF2 单一预测器评分；且刚性靶点模板导致后期出现针对 AF2 置信度的“过优化（Adversarial/Over-optimization）”风险。

---

### 2.3 骨架生成范式革命：Watson et al., *Nature* 2023（RFdiffusion）
- **论文**：*De novo design of protein structure and function with RFdiffusion*, *Nature* **620**, 1089–1100 (2023). [PMC 全文 PMC10468394](https://pmc.ncbi.nlm.nih.gov/articles/PMC10468394/)
- **核心方法**：
  1. **SE(3) 刚体帧去噪扩散模型**：基于预训练的 RoseTTAFold 结构预测网络微调，将每个残基表示为三维平移（$C_\alpha$ 高斯噪声）+ 旋转流形（$SO(3)$ 布朗运动）的刚体帧（`N–Cα–C`）。通过前向加噪 200 步与反向逐步去噪（支持 Self-Conditioning 与降低推理噪声尺度 `noise_scale`），直接从纯高斯噪声生成与靶点几何互补的新骨架。
  2. **热点条件控制（Hotspot Conditioning）**：在反向扩散中将靶点固定并标记指定热点残基，模型无需额外势函数调参即可围绕热点生成多样化拓扑骨架（100 aa 蛋白在单卡 RTX A4000 上仅需 **~11 秒**，较 RF Hallucination 的 ~8.5 分钟快近 50 倍）。
  3. **下游流水线**：结合子仅生成多甘氨酸主链（无侧链）→ ProteinMPNN 逆向设计序列 → AF2 Initial Guess (`pae_interaction < 10 Å`) 筛选。
- **核心成果（含 PD-L1 实测数据）**：
  - 针对 5 个极具挑战性的靶点（流感血凝素 HA、IL-7Rα、胰岛素受体 InsR、**PD-L1**、TrkA），**每个靶点仅需湿实验测试 95 条设计**，全部 5 个靶点均获得真实结合子。
  - **平均实验成功率达 ~19%**（跨靶点范围 `7.4%–34.7%`，较 Cao 2022 物理方法在同靶点上提升**约两个数量级 / ~100×**）；在 HA 靶点上电镜复合物结构与设计骨架 RMSD 仅 **`0.63 Å`**。
  - **PD-L1 专项实测**：在未经过任何体外亲和力成熟（One-shot）条件下，原版 RFdiffusion 获得的最佳 **PD-L1 结合子 $K_D = 1.4\,\mu\text{M}$**（5 靶点亲和力总体分布在 `27 nM – 1.4 µM`，BLI 测定；来源 [PMC13181443](https://pmc.ncbi.nlm.nih.gov/articles/PMC13181443/)、[ResearchGate 综述](https://www.researchgate.net/publication/395167677_Code_to_complex_AI-driven_de_novo_binder_design)）。
- **局限**：扩散阶段看不到侧链与氢键网络，靶点保持完全刚性，因此极易依赖下游 ProteinMPNN 填补界面，常需生成数千骨架筛选出 ~95 条送测，且面对 PD-L1 这类平坦 β-折叠表面时，未优化亲和力停留在微摩尔级（`1.4 µM`）。

---

### 2.4 闭源工业级突破：Zambaldi et al. / Google DeepMind, 2024（AlphaProteo）
- **论文**：*De novo design of high-affinity protein binders with AlphaProteo*, arXiv:2409.08022 (Sep 2024). [arXiv HTML](https://arxiv.org/html/2409.08022v1) / [PDF](https://storage.googleapis.com/deepmind-media/DeepMind.com/Blog/alphaproteo-generates-novel-proteins-for-biology-and-health-research/AlphaProteo2024.pdf)
- **核心方法**：
  - Google DeepMind 研发的端到端生成式蛋白结合子模型 + 内部高通量筛选器（闭源，未公开代码与权重），结合大量 PDB 与蒸馏结构数据训练，直接面向指定热点生成可表达的 5–15 kDa 微蛋白结合子，无需高通量酵母展示，单轮中通量测试（数十至百条）即可出高亲和力命中。
- **核心成果（含 PD-L1 实测数据）**：
  - 在 8 个靶点（BHRF1、SC2RBD、IL-7Rα、**PD-L1**、TrkA、IL-17A、VEGF-A、TNF-α）上进行湿实验验证，**7/8 靶点成功**（TNF-α 失败），实验命中率 **`9%–88%`**（较此前最佳方法高 5–100 倍），4 个靶点达到亚纳摩尔（`80–960 pM`），亲和力较此前未优化设计提升 **3–300 倍**。
  - **PD-L1 专项实测**：HTRF / BLI 筛选命中率为 **`15.0%`**，直接产出 **2 条亚纳摩尔（`< 1 nM`）PD-L1 结合子**，最佳亲和力较此前未优化设计提升约 **5 倍**（甚至超过部分经多轮体外突变的早期设计）。
- **局限**：完全闭源不可复现，学术界无法独立调用其权重或审计其筛选器细节；且在极端难靶点（TNF-α）上依然 0 命中。

---

### 2.5 开源反向传播里程碑：Pacesa et al., *Nature* 2025（BindCraft）
- **论文**：*One-shot design of functional protein binders with BindCraft*, *Nature* **646**(8084), 483–492 (Aug/Oct 2025; bioRxiv Sep 2024–Apr 2025). [PMC 全文 PMC12507698](https://pmc.ncbi.nlm.nih.gov/articles/PMC12507698/)
- **核心方法**：
  1. **AF2-Multimer 梯度反向传播（4 阶段连续→离散幻觉）**：利用 ColabDesign 将随机序列通过全部 5 个 **AF2-Multimer** 模型权重反向传播误差梯度，联合优化结合子序列、骨架与结合界面；与 RFdiffusion 固定靶点不同，BindCraft 每轮迭代重预测整个复合物，**允许靶点侧链与主链发生 `0.5–5.5 Å` 柔性诱导契合**。
  2. **SolubleMPNN（`MPNNsol`）界面锁定优化**：由于纯 AF2 幻觉序列常存在大肠杆菌表达率低的问题，BindCraft 锁定结合界面残基不动，仅用 `MPNNsol` 重设计结合子的内核与溶剂暴露表面。
  3. **独立 AF2-Monomer 重折叠 + PyRosetta 物理严筛**：改用仅在单体蛋白上训练的 **AF2-Monomer** 模型重新预测复合物以降低 PPI 预测偏置，随后叠加 PyRosetta 物理过滤（`dG`、`Shape Complementarity`、`Surface Hydrophobicity`、界面氢键、未满足极性原子数、`Clashes` 等）。
- **核心成果（含 PD-L1 精确数据）**：
  - 在 12 个高度多样化的靶点（PD-1、**PD-L1**、IFNAR2、CD45、CLDN1、BBF-14、SAS-6、过敏原 Der f7 / Der f21 / Bet v1、核酸酶 SpCas9 / CbAgo）上实现 **`10%–100%`** 实验成功率，每个靶点仅测试 ~6–16 条设计（PD-1 除外，测 53 条）即全部命中；解析多套 X-ray/Cryo-EM 复合物晶体结构（如 BBF-14 与 Der f7 结合子骨干 RMSD 仅 **`1.7 Å`**）。
  - **接口与折叠新颖性**：相比 PDB 已知结构，BindCraft 生成骨架平均 TM-score 为 `0.62`（序列一致性 `14.4%`），结合界面 PPIRef 平均 TM-score 仅 **`0.15`**（全新非自然结合界面）；且对比 RFdiffusion（Extended Data Fig. 1d），RFdiffusion 界面存在大体积氨基酸欠表达偏置。
  - **PD-L1 专项实测（PMC12507698 原文核验）**：共测试 **9 条**设计，其中 **7 条检测到 SPR 结合信号（`7/9 = 77.8%` 命中率）**；最佳候选 `PD-L1 binder4` 实测表观亲和力 **$K_D^* = 615\text{ nM}$**（CD 证实典型 α-螺旋折叠，竞争实验确认结合于 PD-1/DBL2_04 同一表位；值得警惕的是 **SEC-MALS 测得 `binder4` 在游离溶液中呈二聚体，但与 PD-L1 结合时解离为 1:1 复合物**）。
- **局限**：单条轨迹耗时较长（反向传播迭代），且由于其生成与初筛均强依赖 AF2 家族权重，存在 **AF2 权重过拟合风险**（这一点在本项目的 Stage 2 审计中被直接量化捕获）。

---

### 2.6 临床转化里程碑：超皮摩尔 PD-L1 微蛋白与首次人体试验（medRxiv, Aug 2025）
- **论文**：*De Novo Design of Ultrahigh-Affinity Miniproteins Targeting PD-L1 for Non-Invasive Imaging: Preclinical Validation and First-in-Human Study*, medRxiv `10.1101/2025.08.08.25333138v1` (Aug 2025, 预印本). [medRxiv 全文](https://www.medrxiv.org/content/10.1101/2025.08.08.25333138v1.full-text)
- **核心方法**：
  - 并非端到端黑盒生成，而是将经典 **Rosetta MotifGraft（提取 1,188 个最优二级结构界面基序）+ Rosetta FastDesign** 与深度学习质量评估模型 **DAN-Bert** 耦合，精选 **100,000 条** 设计合成 DNA 文库，通过 5 轮梯度降浓度（低至 `144 pM`）酵母表面展示 + **Atezolizumab（阿替利珠单抗）表位竞争分选** 直接捕获超高亲和力单克隆。
- **核心成果**：
  - 未经任何突变亲和力成熟，直接筛选出 4 条纯化可溶微蛋白（$T_m > 95^\circ\text{C}$），BLI 实测 $K_D$ 分别为 **`1.15 pM`（`PD-L1-3`）**、`817 pM`、`29.9 nM`、`275 nM`（其中 `PD-L1-3` 经 SPR 交叉验证）。
  - 解析 `PD-L1 / PD-L1-3` 共晶结构，与计算设计模型的叠加 **RMSD 仅 `0.564 Å`**（亚埃级原子精度）；且对鼠源 mPD-L1 亦具有亚纳摩尔交叉亲和力（$K_D = 0.858\text{ nM}$）。
  - 放射性标记 `[68Ga]Ga-THP-PD-L1-3`（分子量仅 9.43 kDa，血液清除极快：$t_{1/2,\text{fast}} = 1.02\text{ min}$，$t_{1/2,\text{slow}} = 15.09\text{ min}$）进入 **First-in-Human 临床 PET 显像试验**：肺腺癌（LUAC）高 PD-L1 患者（TPS 95%）肿瘤摄取高达 `SUVmax = 6.8`，低表达患者（TPS 1%）仅 `SUVmax = 1.4–1.8`，且注射后 5 分钟即显影、1–3 小时持续富集，无不良反应。
- **核心启示**：一个耐人寻味的科学细节——在该文的 4 条真实高亲和力结合子中，**`PD-L1-5`（实测 $K_D = 29.9\text{ nM}$、$T_m > 95^\circ\text{C}$）与 AF2 预测并不一致**！这说明 AF2 过滤不仅有假阳性，也会错杀部分真实结合子（假阴性）。

---

### 2.7 2025–2026 第四代全原子统一模型与智能体（Agentic）浪潮

2025 年下半年至 2026 年，领域迅速跨入 **全原子联合生成（All-Atom Co-Design）** 与 **自主科研智能体** 阶段，多个模型均把 **PD-L1** 作为核心基准靶点：

1. **Latent-X（Latent Labs, arXiv:2507.19375, Jul 2025）** — [arXiv HTML](https://arxiv.org/html/2507.19375v1)
   - **方法**：原子级序列–结构联合生成前沿模型（端到端建模非共价相互作用，速度较传统多步流水线快 10×），采用 Chai-1 / Boltz-2 正交过滤 + Foldseek 结构聚类去冗余 + 剔除半胱氨酸（`0 Cys`）。
   - **成果**：测试 100 条微蛋白/靶点，**PD-L1 实验命中率达 `49.0%`**（超 AlphaProteo 的 `15.0%` 逾 3 倍），**PD-L1 最佳微蛋白亲和力达 `0.27 nM`（270 pM）**；同时设计的 PD-L1 环肽大环命中率 **`> 90%`**（$K_D = 71.7\,\mu\text{M}$）。
2. **PXDesign + Protenix（ByteDance Seed, bioRxiv `10.1101/2025.08.15.670450v3`, Dec 2025）** — [bioRxiv 全文](https://www.biorxiv.org/content/10.1101/2025.08.15.670450v3.full-text)
   - **方法**：受 AF3 启发采用无昂贵 Triangle Update 的 **Diffusion Transformer（DiT）** 架构（`PXDesign-d`）进行多模态全原子生成，并用开源 AF3 级折叠模型 **Protenix** 替代 AF2-IG 做正交打分过滤（并证明仅用 Protenix 重排原版 RFdiffusion 95 条设计取 Top 10/15 即可显著拉升真实湿实验命中率）。
   - **成果**：在独立 CRO 盲测中，**PD-L1 命中率高达 `82.4%`（`14/17`）**，绝大多数命中亲和力 **$K_D < 100\text{ nM}$**（显著优于同条件下 BindCraft 的 `~615–1000 nM` 级别）。
3. **RFdiffusion3（Baker Lab / IPD, bioRxiv `10.1101/2025.09.18.676967v2`, Sep/Nov 2025）** — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.09.18.676967v2) / [PMC12458353](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458353/)
   - **方法**：从主链扩散全面升级为**显式全原子扩散模型**，直接将蛋白、核酸、小分子配体及酶催化原子几何约束纳入统一扩散空间。
   - **成果**：在大幅提高原子级约束任务（DNA 结合蛋白、半胱氨酸水解酶等）计算成功率的同时，**计算开销降至旧版架构的约 `1/10`**。
4. **BoltzGen（MIT Jameel Clinic, bioRxiv `10.1101/2025.11.20.689494`, Oct/Nov 2025）** — [PMC12697729](https://pmc.ncbi.nlm.nih.gov/articles/PMC12697729/) / [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.11.20.689494v1.full-text)
   - **方法**：将结合子设计与结构预测统一在同一个全原子扩散模型中（由 26 家药企与学术湿实验室联合验证），覆盖蛋白微结合子、纳米抗体（Nanobody）、线肽/环肽、无序区（IDR）靶点。
   - **成果**：在 **9 个 PDB 中无同源复合物（序列一致性 `< 30%`）的真正全新靶点** 上，每个靶点仅测 ≤15 条，微蛋白与纳米抗体均实现 **`66%`（`6/9` 靶点）纳摩尔级成功**（最佳 $K_D = 1.9\text{ nM}$）；在含 **PD-L1** 在内的 5 个经典基准靶点上实现 **`80%`（`4/5` 靶点）纳摩尔命中**，其中 **PD-L1 从头纳米抗体最佳 $K_D = 13\text{ nM}$**。
5. **2026 前沿补充（流匹配、蛋白世界模型与自主智能体）**：
   - **PPIFlow**（bioRxiv, Jan 2026, [全文](https://www.biorxiv.org/content/10.64898/2026.01.19.700484v2.full-text)）：SE(3) 连续流匹配 + 界面旋转异构体富集与局部流精修（Partial Flow Refinement）+ 无模板 AF3 验证，在含 PD-L1 在内的 **6/7 靶点直接产出皮摩尔（pM）结合子**。
   - **ESMC + ESMFold2**（EvolutionaryScale, bioRxiv, Jun 2026, [全文](https://www.biorxiv.org/content/10.64898/2026.06.03.729735v1.full)）：仅输入靶点序列（无需结构与微调），通过推理时搜索设计的 **PD-L1 微结合子在 Jurkat T 细胞功能阻断实验中达到 $\text{IC}_{50} = 1.6\text{ nM}$**，优于阿替利珠单抗 scFv 对照（`2.6 nM`）。
   - **Autonomous Protein Binder Design with Claude**（Anthropic, Aug 2026, [PDF](https://assets.claude.com/30bf50e22a01388bb29bf077ee3f244531594b7a.pdf)）与 **NVIDIA BindClaw**（Oct 2026, [PDF](https://research.nvidia.com/labs/dbr/assets/pages/bindclaw/assets/bindclaw-paper.pdf)）：前者由 AI 智能体自主调度开源工具在 15 靶点（含 PD-L1）上送测 1,320 条设计获 **`26.8%`** 综合命中率（单靶点 Mythos Preview 达 `35.1%`）；后者在 PD-L1 与 EGFR 的 6,480 次评估中证实**热点微调与生成器选择存在强烈的交互反转效应**——同一靶点上没有绝对通吃的单一生成器。

---

## 三、主线 B：正交验证指标（`ipSAE`）、大规模筛选审计与动力学过滤文献

本项目的核心特色并不只是“跑出设计”，而是构建了 **AF2 → Boltz-2 → AF3（`ipSAE_min` + 跨模型 Pose RMSD）→ 显式水 MD** 的对抗式正交审计流水线。以下 4 组关键文献直接构成了我们审计方法学的理论基石与行业参照：

### 3.1 Dunbrack (`ipSAE` / `ipSAE2`), bioRxiv 2025–2026
- **论文**：
  - *Rēs ipSAE loquuntur: What's wrong with AlphaFold's ipTM score and how to fix it*, bioRxiv `10.1101/2025.02.10.637595v1/v2` (Feb & Dec 2025). [PMC11844409](https://pmc.ncbi.nlm.nih.gov/articles/PMC11844409/) / [bioRxiv v2](https://www.biorxiv.org/content/10.1101/2025.02.10.637595v2)
  - 续篇 *Rēs ipSAE adhūc loquuntur* (Nov 2026, [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.11.02.763449v1.full-text)) 推广至蛋白–配体与蛋白–核酸界面。
- **科学痛点与数学修正**：
  - 原生 `ipTM` 对整条链的所有残基对求平均，并使用总长度 $L = L_A + L_B$ 计算尺度参数 $d_0(L)$。当蛋白含无序尾、非结合结构域或链长不对称时，非界面区的高 PAE 噪声与过大的 $d_0$ 会严重扭曲打分（导致数值挤在 `0.9–1.0` 或被无序区拉垮）。
  - **Dunbrack 提出的三步修正（`ipSAE`）**：
    1. 仅保留链间误差置信的残基对：$\text{PAE}_{ij} < c$（蛋白–蛋白默认阈值 $c = 10\,\text{\AA}$）；
    2. 对齐残基 $i \in A$ 时，令 $n_i = |\{j \in B : \text{PAE}_{ij} < c\}|$，按有效界面残基数动态计算尺度因子 $d_0(n_i) = \max\!\big(1.0,\; 1.24\,(n_i - 15)^{1/3} - 1.8\big)$，从而天然惩罚“极小但虚高”的伪界面；
    3. 直接基于 AF2/AF3 输出的 JSON 与 Boltz 输出的 NPZ 矩阵计算，无需修改模型源码：
       $$\text{ipSAE}(A \to B) = \max_{i \in A} \left( \frac{1}{n_i} \sum_{j \in B,\; \text{PAE}_{ij} < 10} \frac{1}{1 + \left(\frac{\text{PAE}_{ij}}{d_0(n_i)}\right)^2} \right)$$
  - **成果**：在真/假复合物区分基准上显著优于原生 `ipTM`，且动态范围更宽（例如在 2026 配体扩展基准中，`ipSAE` 阈值 `0.5`（AF3）/ `0.8`（Boltz-2）即可干净分离正确构象，而原生 `ipTM` 阈值被迫挤在 `0.910` / `0.969`）。

---

### 3.2 Overath et al.（3,766 条湿实验结合子元分析）, bioRxiv 2025
- **论文**：*Predicting Experimental Success in De Novo Binder Design: A Meta-Analysis of 3,766 Experimentally Characterised Binders*, Max D. Overath et al. (DTU & Univ. of Cambridge), bioRxiv `10.1101/2025.08.14.670059v2` (Aug/Sep 2025). [bioRxiv 全文](https://www.biorxiv.org/content/10.1101/2025.08.14.670059.full) / [GitHub](https://github.com/DigBioLab/de_novo_binder_scoring)
- **核心方法**：
  - 汇总历年公开论文中 **3,766 条经湿实验验证的从头设计结合子**（覆盖 15 个结构各异的靶点，总计 436 条真实结合子，整体实验阳性率 **`11.6%`**）。
  - 使用统一流水线调用 **4 个结构预测工具**（AF2 Initial Guess、ColabFold/AF2-Multimer、**AlphaFold3**、**Boltz-1**）全部重预测，提取每条设计 **> 200 项** 置信度、几何、能量与序列特征；采用嵌套留一靶点交叉验证（Nested Leave-One-Group-Out CV）评估跨靶点泛化平均精度（AP）。
  - 首次系统对比了不对称两个方向的聚合方式，提出取“木桶短板”的 **`ipSAE_min = min(ipSAE(A→B), ipSAE(B→A))`**。
- **核心科学结论（对行业具有决定性指导意义）**：
  1. **`AF3 ipSAE_min` 是全场跨靶点最强单一指标**：相比传统金标准 AF2 `ipAE`（`pae_interaction`），其平均精度（Average Precision, AP）显著提升 **`1.4 倍`**，且全面超越 `AF3 ipTM` 与 `Boltz-1` 单一指标（Boltz-1 中最强特征同样是 `ipSAE_min`）。
  2. **可跨靶点迁移的实操阈值**：`AF3 ipSAE_min` 在全数据集上的最大 F1 阈值稳定收敛在 **`> 0.61`**；仅靠 `AF3 ipSAE_min` 排序（或叠加界面形状互补性 `input_interface_shape_complementarity`），在全部 15 个靶点上**仅选 Top 10 即可 100% 至少召回 1 条真实结合子**。
  3. **正交物理描述符增值有效，但黑盒 ML 无效**：将 `AF3 ipSAE_min` 与 Rosetta `interface_ΔG/ΔSASA`（最大 F1 阈值 `< -1.5`）或 `AF3_LIS × Shape Complementarity`（中位 AP ≈ `0.58`，最大 F1 阈值 `> 0.42`）结合可进一步提升排序精度；**堆叠 200 个特征或使用 XGBoost 相比简洁可解释的线性/阈值规则没有任何跨靶点增益**。
  4. **极简 MSA 设置不降质**：跳过靶点冗余 JackHMMER MSA 将 AF3 耗时从 `1441 s` 降至 `29 s`（提速 98%），`ipAE` 与 `DockQ` 几乎无损。

---

### 3.3 Boltz-2（结构与亲和力联合基础模型）, bioRxiv 2025
- **论文**：*Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction*, Passaro et al. (MIT & Recursion), bioRxiv `10.1101/2025.06.14.659707` (Jun 2025). [PMC12262699](https://pmc.ncbi.nlm.nih.gov/articles/PMC12262699/)
- **核心方法与成果**：
  - 在开源 AF3 级模型 Boltz-1 基础上全面升级多模态结晶结构预测精度（尤其在困难复合体上显著提升），并首次在蛋白–小分子方向引入接近 FEP 自由能微扰精度但速度快 ~1000× 的亲和力预测头（Enamine 虚拟筛选中 Top 10 命中率 8/10 与 10/10，经 Boltz-ABFE 交叉验证）。
  - 在蛋白–蛋白结合子设计领域，由于其完全开源、支持可控 MSA/模板与完整 PAE 矩阵输出（`pae_*_model_0.npz`），成为与闭源 AlphaFold3 并列的最核心 **正交复折叠裁判（Orthogonal Refolder）**（例如 **Adaptyv Bio 2025 Nipah 病毒蛋白设计大赛直接采用 Boltz-2 `ipSAE` 作为官方排名初筛指标**，[Proteinbase](https://proteinbase.com/competitions/adaptyv-nipah-competition)）。

---

### 3.4 湿实验压力测试、多聚化陷阱与显式水 MD 审计（2025–2026）
- **Adaptyv Bio EGFR / Nipah 众包竞赛**（[bioRxiv `10.1101/2025.04.17.648362v2`](https://www.biorxiv.org/content/10.1101/2025.04.17.648362v2), Apr 2025；[Nipah 复盘](https://adaptyvbio.substack.com/p/what-happened-in-the-nipah-protein), Jan 2026）：
  - 证实大量在单一 AF2 / AF3 静态打分下极高的参赛设计在湿实验中完全失败（0 结合或无法可溶表达），直接推动社区放弃单模型打分、全面转向 **多模型正交 `ipSAE` + 物理动力学筛选**。
- **RFdiffusion 微蛋白非预期寡聚化警示**（[ResearchGate, Jul 2026](https://www.researchgate.net/publication/400625601_Experimental_analyses_of_RFdiffusion_designed_Miniproteins_for_binding_to_SARS-CoV-2_nucleocapsid_protein)）：
  - 针对 SARS-CoV-2 N 蛋白用 RFdiffusion 筛选 19 条微蛋白大肠杆菌表达，全部可溶（8–10 mg/L），但高达 **`13/19` 意外形成寡聚体**，最终仅 3 条真实结合（115 nM – 7.32 µM），且 **AF3 `ipTM` 与实验结合数据不对齐**——揭示出“单体溶解度/自聚集（Self-association）”是当前静态预测器普遍忽略的盲区。
- **结合强度 vs 自聚集权衡与 MD 稳定性过滤**（*J. Chem. Inf. Model.*, Oct 2026, [ACS JCIM](https://pubs.acs.org/jcisd8/article/66/21/14053/5458779/Design-Trade-Offs-between-Target-Binding-and-Self)；HER2 微结合子 *Biomolecules*, Nov 2025, [PMC12650588](https://pmc.ncbi.nlm.nih.gov/articles/PMC12650588/)）：
  - 明确指出真实活性结合子必须在 **Rosetta 界面能、跨模型对接质量、显式水 MD 界面稳定性** 与 **空间局域化疏水性（避免全局疏水导致的自聚集）** 之间取得帕累托平衡，而非把任何单一评分推向极端。

---

## 四、全景定量对比总表：领域代表性文献 vs 本项目 `binder-audit-pdl1`

### 4.1 生成范式与 PD-L1 专项成果横向对比

| 维度 | Cao et al. (*Nature* 2022) | Watson et al. (*Nature* 2023, RFdiffusion) | AlphaProteo (DeepMind 2024) | BindCraft (*Nature* 2025) | PD-L1-3 (medRxiv 2025, FIH) | Latent-X (2025) / PXDesign (2025) / BoltzGen (2025) | **本项目 `binder-audit-pdl1` (2026)** |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **核心生成范式** | 纯物理 RifDock + MotifGraft + FastDesign | SE(3) 主链扩散 + ProteinMPNN + AF2-IG | 闭源端到端深度生成 + 专有过滤器 | AF2-Multimer 反向传播 + MPNNsol + AF2-Mono + Rosetta | Rosetta MotifGraft + DAN-Bert + 竞争分选 | 全原子联合扩散（DiT / 统一折叠生成） | **双路头对头**：RFdiffusion + SolubleMPNN **vs** BindCraft |
| **靶点柔性** | 刚性靶点 | 刚性靶点 | 闭源未完全公开 | **柔性靶点**（0.5–5.5 Å 诱导契合） | 有限松弛 | 全原子联合柔性 | Stage 1A 刚性 vs Stage 1B 柔性 + **MD 全原子显式水柔性** |
| **正交评估体系** | Rosetta 能量 | AF2-IG (`i_pAE < 10`) | 内部多模型（含 AF3） | AF2-Mono + PyRosetta | Rosetta + DAN-Bert + AF2 | Chai-1 / Boltz-2 / Protenix | **AF2 → Boltz-2 (`ipSAE_min`) → AF3 (`ipSAE_min`) → 跨模型 Pose RMSD → 10 ns OpenMM MD** |
| **生成/计算规模** | 数万–十万级/靶点 | 数千骨架 → 测 95 条 | 工业级海量采样 | 约百级轨迹 → 测 ~10 条 | 100,000 条 DNA 文库 | 20,000 设计/靶点（Latent-X） | **轻量化云端预算（Colab L4+A100 约 6–8 GPUh）**：200 RFD + 155 BC MPNN |
| **PD-L1 实验命中率** | `< 0.1%`（典型物理水平） | ~19%（5 靶点均值；95 条/靶点） | **`15.0%`** | **`77.8%` (`7/9` SPR)** | 酵母 5 轮+竞争分选产出 4 克隆 | Latent-X **`49.0%`** / PXDesign **`82.4%` (`14/17`)** / BoltzGen 80% 靶点 | **干实验计算审计（尚未湿实验）**；计算漏斗筛选 5 条 Tier-1 候选 |
| **PD-L1 最佳未优化 $K_D$** | `100 nM – 2 µM`（SSM 后可达 sub-nM） | **`1.4 µM`**（BLI） | **`< 1 nM`**（2 条亚纳摩尔） | **`615 nM`**（`binder4`，SPR；游离态二聚体） | **`1.15 pM`**（BLI/SPR，直接临床 PET） | Latent-X **`0.27 nM`** / PXDesign **`< 100 nM`** / BoltzGen **`13 nM` (Nb)** | **待 SPR/BLI 实测**（已按 Overath 2025 `AF3 ipSAE_min > 0.61` 达标 `0.667–0.793`） |
| **开源与可复现性** | 开源 Rosetta 脚本（门槛高） | 开源 | **闭源** | 开源（高自动化） | 论文方法描述 | BoltzGen / Protenix 开源；Latent-X 平台闭源 | **100% 开源公开**（Colab 笔记本 + 审计脚本 + 全部数据 + 交互式看板 + 3D 渲染套件） |

---

### 4.2 正交审计与评分方法学对标（本项目 vs Overath 2025 / Dunbrack 2025 / Adaptyv）

| 审计要素 | 行业前沿标准（Dunbrack 2025 / Overath 2025 / JCIM 2026） | 本项目 `binder-audit-pdl1` 实际实现 | 一致性与创新评估 |
| :--- | :--- | :--- | :--- |
| **核心接口置信度指标** | Overath (3,766 条元分析) 确立 **`AF3 ipSAE_min > 0.61`** 为跨靶点最强单指标（1.4× AP 优于 `i_pAE`） | 完整复现 Dunbrack 精确公式，对全部 43 条 Boltz-2 与 15 条 AF3 独立计算 **`ipSAE_min`**；最终 Tier-1 Top 5 全部达到 **`AF3 ipSAE_min = 0.667–0.793`**、**`Boltz-2 ipSAE_min = 0.842–0.897`** | **高度对齐最新金标准**（直接落地 2025 下半年才确立的最佳指标，且全部候选远超 `0.61` 最佳 F1 线） |
| **多模型独立复折叠** | Overath 对比 AF2-IG / ColabFold / AF3 / Boltz-1；Adaptyv Nipah 采用 Boltz-2 | 同时串联 **AF2 → Boltz-2（含全 Target MSA，Binder 空 MSA）→ AlphaFold3（独立 Server + 种子复现性检验）**，并量化 AF2 vs Boltz-2 仅 `Spearman r = 0.284 (p = 0.065)` | **更进一步**：直接以 **Boltz-2（较 Boltz-1 更强）+ AF3** 双前沿模型做正交交叉验证 |
| **跨模型 3D 结合构象一致性** | 多数论文仅对比单模型置信度分数，或计算预测 vs 输入设计的单体 RMSD | 引入 **AF3 ↔ Boltz-2 刚体靶点对齐后的 Kabsch Binder Pose RMSD**，精准抓获 **`bc_l71_s897918_mpnn2`**（Boltz-2 `ipSAE_min = 0.903` 全场第 2，AF3 `ipTM = 0.84`，却在 PD-L1 **反面翻转 `26.92 Å`**） | **显著工程亮点**：捕捉到了单模型高分阈值（哪怕看 `ipSAE_min`）都会漏过的“双模型高分但结合面翻转”陷阱 |
| **全原子显式水动力学审计** | 常规高通量论文因算力昂贵普遍跳过 MD；仅少数 2025–2026 深度论文（如 JCIM 2026、HER2 2025）将其纳入精选过滤 | 对 Top 8 全部运行 **OpenMM 8+ `10 ns` 显式水 MD**（`AMBER14/TIP3P`, `4 fs` HMR, 维持 `Cys40–Cys114` 二硫键），精准淘汰静态全过关但水相解折叠的 **`#8 bc_l80_mpnn6`**（Fold RMSD `4.04 Å`, Pose `5.39 Å`, H-bonds 腰斩至 `4.62/帧`） | **填补静态折叠器盲区**，且发现了通用 MD 脚本的 **OpenMM 静态跨盒 PBC 劈裂 Bug**（原始质心距误报 `82.3–127.4 Å`），用 27 邻格最小镜像精确解包 |
| **可开发性与序列偏置审计** | BindCraft Extended Data Fig. 1d 指出 RFdiffusion 界面大体积氨基酸不足；2026 湿实验警告寡聚化与表面疏水自聚集 | 系统审计 `Cys = 0`、GRAVY、净电荷、pI、两两序列一致性与 **Ala 占比**：定量暴露 **`RFdiffusion + SolubleMPNN (T=0.1)` 的聚丙氨酸风险**（`30.6%–52.3% Ala`，如 `#7 rfd_bb12_seq3` `GRAVY = +0.49`）vs **BindCraft 的高多样性低 Ala 优势**（`0.0%–5.4% Ala`，`SeqID ≤ 14.6%`，`10.4–13.5` 氢键/帧） | **直接印证并深化文献观察**：给出具体的“保留界面 `<5 Å` 残基 + `SolubleMPNN T=0.2` 表面去聚丙氨酸微调”工程方案 |

---

## 五、深度剖析：我们项目的四大独特价值 vs 四大客观局限

> [!IMPORTANT]
> 科学汇报的核心在于 **“既不妄自菲薄，也绝不夸大干实验结论”**。将本项目的定位清晰界定为 **“低算力预算下的可复现计算蛋白设计对抗式审计基准（Reproducible Dry-Lab Adversarial Audit Benchmark）”**，能最大化其学术严谨性与求职/展示说服力。

### 5.1 我们的四大核心亮点（哪怕对标顶刊也站得住脚的硬核发现）

1. **在极低算力成本下，完整复现并定量剖析了 2025–2026 领域最核心的四大失败模式**：
   - **陷阱 1 — 单模型过优化（Reward Hacking）**：BindCraft 内部 AF2 排名第 1（`l65_s963251_mpnn4`, `AF2 i_pTM = 0.860`, Rosetta `dG = -54.66`）在 Boltz-2 复核中暴跌至第 40/43 名（`0.833`, `ipSAE_min = 0.48`）；而 AF2 仅 `0.680` 险遭淘汰的 `bc_l65_s810476_mpnn1` 被正交体系成功**逆袭救回**为 MD #5（Pose RMSD `1.39 Å`，最亲水 `GRAVY = -1.58`）——恰好呼应 medRxiv 2025 中 AF2 漏判 `PD-L1-5`（$29.9\text{ nM}$）的真实教训。
   - **陷阱 2 — 双高分结合面翻转（`26.92 Å` Pose Flip）**：证明仅看单模型 `ipSAE_min` 仍不够，必须加入跨模型三维叠合 RMSD 校验。
   - **陷阱 3 — 静态完美但水相解折叠（Dynamic Collapse）**：`#8 bc_l80_s126955_mpnn6` 在 AF2/Boltz-2/AF3 全部高分且模型间差仅 `1.66 Å`，却在 10 ns 显式水中 C 端螺旋解链（Fold RMSD `4.04 Å`）。
   - **陷阱 4 — 生成器结构–可开发性权衡**：通过受控头对头实验，清晰揭示 **RFdiffusion（高算力通量 + 极强几何贴合 `#1 rfd_bb49_seq1` 0.70 Å 亚埃共识 / `1007.8 Å²` BSA，但伴随 `SolubleMPNN T=0.1` 聚丙氨酸偏置）** 与 **BindCraft（低通量、存在 AF2 过优化风险，但通过正交审计后的 Top 3 极性氢键高达 `10.4–13.5/帧`、`Ala < 5.5%`、极佳水溶性）** 的互补关系，因此最终 Tier-1 推荐清单采用 **“2 RFD + 3 BindCraft”** 的跨家族帕累托组合（两两 SeqID `< 19%`）。
2. **直击工程痛点的关键避坑与可复现资产**：
   - 发现并修复了 OpenMM 轨迹分析中极易被忽略的 **初始帧 PBC 跨盒劈裂伪影**（若直接用常规 `mdtraj` 计算会把冠军 `#1 rfd_bb49_seq1` 误判为解离 `16.97 Å` / BSA `0.0 Å²`）；
   - 攻克了 Colab Python 3.13 与 DGL/PyTorch 的底层依赖冲突、Boltz-2 SSD 缓存加速与自动安全落盘；
   - 产出了完整的端到端开源仓库（[GitHub](https://github.com/troicc/binder-audit-pdl1)）、在线交互式 5 标签审计看板（[GitHub Pages](https://troicc.github.io/binder-audit-pdl1/)）以及 Nature 期刊白底手绘描边风格（`ray_trace_mode=1`）的双屏慢放扩散去噪与 10 ns MD 对比动画。

---

### 5.2 我们的四大客观局限（与已发表顶刊论文的真实差距）

> [!WARNING]
> 在论文讨论、简历陈述或技术面试中，主动、坦诚地指出以下局限，反而会显著提升专业可信度：

1. **缺乏湿实验（Wet-Lab）闭环验证（最大差距）**：
   - 目前全部结论均基于计算生物物理审计（Dry-Lab），尚未对 Tier-1 Top 5 序列进行基因合成、大肠杆菌表达纯化、**SPR / BLI 测定真实 $K_D$**、**SEC-MALS 测定单体/二聚体状态**、**圆二色（CD）测热稳定性 $T_m$**，以及 **PD-1 / Atezolizumab 竞争阻断实验**。
   - 特别是文献（BindCraft `PD-L1 binder4` 游离态二聚、Jul 2026 RFdiffusion 研究 `13/19` 意外寡聚）明确提示：**单体自聚集/寡聚化是静态复合物模型无法直接预测的主要湿实验失败原因**。
2. **单靶点与中等采样规模**：
   - 本项目聚焦 **1 个经典靶点（PD-L1 `4ZQK`）**，Stage 1 采样规模为 `200` 条 RFD 序列 + `155` 条 BindCraft MPNN（`43` 条 Boltz-2 / `15` 条 AF3 / `8` 条 MD）；而顶级方法学论文通常跨 **5–15 个不同界面类型靶点**（平坦、凸面、极性沟槽、无同源全新靶点）并生成 **1,000–20,000 个骨架/靶点**。因此，本项目结论属于**单靶点受控深度案例审计**，尚不能直接外推为跨所有蛋白家族的普适统计显著性结论。
3. **生成器版本代差（v1 vs 2025–2026 全原子一代）**：
   - 我们对比的是目前开源社区使用最广的两大基石路线（**RFdiffusion v1 + SolubleMPNN** 与 **BindCraft v1**），尚未纳入 2025 下半年至 2026 年的新一代全原子联合生成器（**BoltzGen**、**RFdiffusion3**、**PXDesign**、**PPIFlow**）。
4. **MD 模拟时长与自由能定量深度**：
   - 单次 `10 ns` 显式水 MD 足以快速暴露明显的结构失稳与松散对接（如成功拦截 `#8 bc_l80_mpnn6`），但无法观测 `100 ns – 1 µs` 尺度的慢速构象漂移，也不能直接给出绝对结合自由能 $\Delta G_{\text{bind}}$（需多重复 `3 × 100 ns` MD、MM/PBSA 或炼金术自由能微扰 ABFE/FEP），且尚未运行双拷贝单体 MD 来评估结合子自身的同源二聚化倾向。

---

## 六、从优秀作品集到可发表研究：三阶段进阶路线图

如果你想把这个项目继续推向 **正式投稿（如 *Bioinformatics* / *JCIM* / *Protein Science* / *Nature Communications* 级别）** 或 **真实湿实验转化**，建议按以下三个递进层级执行：

```mermaid
flowchart TD
    L1["阶段一：干实验立即可做（1-2 周，零湿实验成本）<br/>1. 对 #1 rfd_bb49 / #2 rfd_bb38 做表面去聚丙氨酸微调并复审<br/>2. 补齐单体可开发性指标（Aggrescan3D / CamSol / AF3 同源二聚体打分）<br/>3. 在 Overath 3,766 条公开湿实验数据集上验证「跨模型 Pose RMSD」是否提升 AP"]
    L2["阶段二：多靶点跨代计算基准论文（1 个月，纯计算可投 Bioinformatics/JCIM）<br/>1. 扩展至 4-5 个代表性靶点（PD-L1 + EGFR + TNF-α + 1个全新低同源靶点）<br/>2. 纳入 BoltzGen / RFdiffusion3 / PXDesign 与 RFD v1 / BindCraft 同台对比<br/>3. 3 x 50-100 ns 多重复 MD + MM/GBSA 结合能基准"]
    L3["阶段三：湿实验闭环验证（~2-3 个月，外包 CRO 约 $2k-$5k）<br/>1. 合成 Tier-1 Top 5（+ 2 条去 Ala 优化版），大肠杆菌表达纯化<br/>2. SEC-MALS（查单体性）+ CD（测 Tm）+ BLI/SPR（测精确 KD）<br/>3. Atezolizumab/PD-1 竞争阻断实验验证表位特异性"]

    L1 --> L2 --> L3
```

### 6.1 最高性价比的“立即可做”科研增值点（强烈推荐）
- **增值点 A（验证我们的原创发现）**：Overath et al. (2025) 已在 Zenodo (`doi:10.5281/zenodo.15722219`) 开源了全部 **3,766 条湿实验结合子的 AF3 + Boltz-1 预测结构**！如果你用我们已写好的 Kabsch 脚本，在这 3,766 条真实湿实验数据上检验 **“跨模型 Pose RMSD（`AF3 ↔ Boltz`）+ `AF3 ipSAE_min`”** 能否显著降低假阳性、进一步拉升真实湿实验平均精度（AP），这将是一个**零湿实验成本、直接基于 3,766 条真实实验数据的独立方法学发现**，具备直接撰写短篇方法论文（Application Note / Brief Communication）的潜力。
- **增值点 B（解决 #1/#2 聚丙氨酸隐患）**：对综合第一名 `rfd_bb49_seq1`（含 `AAAAAA` 片段、`Ala = 35.0%`）与第二名 `rfd_bb38_seq1`（`Ala = 36.8%`），锁定所有距离 PD-L1 `< 5 Å` 的结合界面残基及疏水内核残基不变，仅用 `SolubleMPNN (T=0.2)` 重设计暴露在溶剂表面的丙氨酸片段，再过一遍 Boltz-2 + AF3 + 10 ns MD 与 **AF3 同源二聚体预测（检测自聚集倾向）**，即可彻底补齐该短板。

---

## 七、核心参考文献索引（全部链接已核验）

### A. De Novo PD-L1 与蛋白结合子设计代表作
1. **Cao, L. et al.** *Design of protein-binding proteins from the target structure alone.* **Nature** 605, 551–560 (2022). [Link](https://www.researchgate.net/publication/359487264_Design_of_protein-binding_proteins_from_the_target_structure_alone)
2. **Bennett, N. R. et al.** *Improving de novo protein binder design with deep learning.* **Nature Communications** 14, 2625 (2023). (AF2 Initial Guess & `pae_interaction` 基准)
3. **Watson, J. L. et al.** *De novo design of protein structure and function with RFdiffusion.* **Nature** 620, 1089–1100 (2023). [PMC10468394](https://pmc.ncbi.nlm.nih.gov/articles/PMC10468394/)
4. **Zambaldi, V. et al. (Google DeepMind).** *De novo design of high-affinity protein binders with AlphaProteo.* **arXiv:2409.08022** (Sep 2024). [arXiv HTML](https://arxiv.org/html/2409.08022v1)
5. **Pacesa, M. et al.** *One-shot design of functional protein binders with BindCraft.* **Nature** 646(8084), 483–492 (Aug/Oct 2025). [PMC12507698](https://pmc.ncbi.nlm.nih.gov/articles/PMC12507698/)
6. **First-in-Human PD-L1-3 Study.** *De Novo Design of Ultrahigh-Affinity Miniproteins Targeting PD-L1 for Non-Invasive Imaging: Preclinical Validation and First-in-Human Study.* **medRxiv** `10.1101/2025.08.08.25333138v1` (Aug 2025). [medRxiv](https://www.medrxiv.org/content/10.1101/2025.08.08.25333138v1.full-text)
7. **Latent Labs.** *Latent-X: An Atom-level Frontier Model for De Novo Protein Binder Design.* **arXiv:2507.19375** (Jul 2025). [arXiv HTML](https://arxiv.org/html/2507.19375v1)
8. **PXDesign / Protenix Team.** *Fast, Modular, and Accurate De Novo Design of Protein Binders.* **bioRxiv** `10.1101/2025.08.15.670450v3` (Dec 2025). [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.15.670450v3.full-text)
9. **Baker Lab / IPD.** *De novo Design of All-atom Biomolecular Interactions with RFdiffusion3.* **bioRxiv** `10.1101/2025.09.18.676967v2` (Sep/Nov 2025). [PMC12458353](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458353/)
10. **Stärk, H. et al. (MIT).** *BoltzGen: Toward Universal Binder Design.* **bioRxiv** `10.1101/2025.11.20.689494v1` (Nov 2025). [PMC12697729](https://pmc.ncbi.nlm.nih.gov/articles/PMC12697729/)
11. **PPIFlow Team.** *High-Affinity Protein Binder Design via Flow Matching and In Silico Maturation.* **bioRxiv** `10.64898/2026.01.19.700484v2` (Jan 2026). [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.01.19.700484v2.full-text)
12. **EvolutionaryScale.** *Language Modeling Materializes a World Model of Protein Biology (ESMC & ESMFold2).* **bioRxiv** `10.64898/2026.06.03.729735v1` (Jun 2026). [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.06.03.729735v1.full)
13. **Anthropic.** *Autonomous de novo protein binder design with Claude.* (Aug 2026). [PDF](https://assets.claude.com/30bf50e22a01388bb29bf077ee3f244531594b7a.pdf)
14. **NVIDIA Research.** *Adapting biological mechanisms for agentic protein design (BindClaw).* (Oct 2026). [PDF](https://research.nvidia.com/labs/dbr/assets/pages/bindclaw/assets/bindclaw-paper.pdf)

### B. 正交评分、大规模元分析、众包基准与 MD 审计
15. **Dunbrack, R. L. Jr.** *Rēs ipSAE loquuntur: What's wrong with AlphaFold's ipTM score and how to fix it.* **bioRxiv** `10.1101/2025.02.10.637595v2` (Feb & Dec 2025) [PMC11844409](https://pmc.ncbi.nlm.nih.gov/articles/PMC11844409/)；续篇 *Rēs ipSAE adhūc loquuntur* (Nov 2026) [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.11.02.763449v1.full-text).
16. **Passaro, S. et al. (MIT / Recursion).** *Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction.* **bioRxiv** `10.1101/2025.06.14.659707v1` (Jun 2025). [PMC12262699](https://pmc.ncbi.nlm.nih.gov/articles/PMC12262699/)
17. **Overath, M. D. et al. (DTU / Cambridge).** *Predicting Experimental Success in De Novo Binder Design: A Meta-Analysis of 3,766 Experimentally Characterised Binders.* **bioRxiv** `10.1101/2025.08.14.670059v2` (Aug/Sep 2025). [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.14.670059.full) | [GitHub](https://github.com/DigBioLab/de_novo_binder_scoring)
18. **Adaptyv Bio.** *Crowdsourced Protein Design: Lessons From the Adaptyv EGFR Binder Competition.* **bioRxiv** `10.1101/2025.04.17.648362v2` (Apr 2025). [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.04.17.648362v2) | [Nipah Competition](https://proteinbase.com/competitions/adaptyv-nipah-competition)
19. **JCIM 2026.** *Design Trade-Offs between Target Binding and Self-Association in De Novo Protein Binders.* **J. Chem. Inf. Model.** 66(21), 14053 (Oct 2026). [ACS](https://pubs.acs.org/jcisd8/article/66/21/14053/5458779/Design-Trade-Offs-between-Target-Binding-and-Self)
20. **RFdiffusion Oligomerization Study.** *Experimental analyses of RFdiffusion designed Miniproteins for binding to SARS-CoV-2 nucleocapsid protein.* (Jul 2026). [ResearchGate](https://www.researchgate.net/publication/400625601_Experimental_analyses_of_RFdiffusion_designed_Miniproteins_for_binding_to_SARS-CoV-2_nucleocapsid_protein)
