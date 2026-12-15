# Hybrid V3 PanDDA-AltLoc Multi-Template, Two-Pass Series & Ensemble Physics Report — OpenBind Blind Challenge 1 (Zika Virus NS2B–NS3 Protease)

## 1. Executive Summary

All **400 blinded small-molecule ligands** (`blind_challenge_001` – `blind_challenge_400`) from the OpenBind Blind Challenge 1 dataset were modeled in complex with the heterodimeric **closed-conformation Zika virus (ZIKV) NS2B–NS3 protease** using a 100% open-source, CPU-only **V3 Two-Pass Hybrid Pipeline** combining **196 PanDDA bound-state `altLoc`-paired public crystal templates**, **3D Crippen-O3A pharmacophore overlay**, **4-receptor AutoDock Vina 1.2.7 + Vinardo induced-fit ensemble docking**, **stereo-guarded MMFF94s refinement**, and **Pass-2 (`400 × 400`) intra-challenge chemical series propagation** on an `AMD Ryzen 5 5500U` laptop CPU (no GPU, no proprietary data). Evaluating candidate poses with **PoseBusters (`v0.6.5`)** and selecting the highest-scoring PoseBusters-passing pose per ligand achieved:

- **PoseBusters `dock` physical & geometric validity (18 checks)**: **400 / 400 (100.00%)** *(verified independently from disk via `validate_and_package_v3.py`)*
- **PoseBusters full 22-check validity (including tetrahedral chirality vs. SMILES)**: **400 / 400 (100.00%)**
- **Official OpenBind Submission Validator (`validation/structure_validation.py`)**: **`✅ Submission is valid — ready to upload.`** (`0` errors across all 400 PDB structures in `openbind_challenge1_hybrid_v3_submission.zip`)
- **Challenge Disclosures**: **Proprietary data used**: `No` (`0 / 400` exact 2D InChIKey-14 overlaps against public RCSB PDB templates). **Code & weights availability**: `Open-source` (no proprietary or neural network weights required).

---

## 2. Engine, Template Corpus, Hardware & Target Specification

- **Engine & Software Stack**: Fully open-source Python 3.12 pipeline built on `RDKit 2026.9.3` (BSD-3), `AutoDock Vina 1.2.7` (Apache 2.0), `OpenMM 8.6.1` / `PDBFixer 1.12.0` (MIT/LGPL), `Open Babel 3.1.1` (GPLv2, pH 7.4 ligand protonation only), `gemmi 0.7.5` (MPL-2.0), `Meeko 0.8.0` (LGPL), `PoseBusters 0.6.5` (BSD-3), and `spyrmsd 0.9.0` (MIT).
- **Public Holo Template Corpus (Zero Proprietary Data)**:
  - **196 superposed public RCSB PDB ZIKV holo crystal poses** (`176` PDBs, `174` unique ligands, `187` closed conformation, `158` WT closed; `167` orthosteric active-site poses centered at `(13.73, 16.37, 15.66)` and `29` secondary/allosteric poses), superposed onto closed-conformation apo reference `29HN` ($P4_322$) with canonical `29HN` residue renumbering (`A:50–87`, `B:17–172`).
  - **PanDDA Bound-State `altLoc` Pairing**: **36 PanDDA receptors** (e.g., `7HOY`, `7HOP`, `7HOQ`, `7HOU`, `7I1K`, `7I1L`) explicitly paired to the bound ligand's `altLoc C/D/E` protein coordinates rather than apo ground-state `altLoc A/B` rotamers; all **147** unique WT closed receptors protonated at pH 7.4 (`PDBFixer` + `OpenMM`) and converted to Vina PDBQT.
  - **4 Maximally Diverse Atomic-Resolution Docking Receptors** (selected by greedy farthest-point pocket heavy-atom RMSD): `29HN` (`1.50 Å`, `0.000 Å`), `9RM6` (`1.50 Å`, `0.516 Å`), `7HOY_d0_altC` (`1.66 Å`, `0.809 Å`), and `7HOP_d0_altC` (`1.50 Å`, `0.950 Å`).
  - **Blind-Set Structural Overlap (`0 / 400` exact InChIKey-14 leaks)**: Exact Murcko scaffold match `40.3%` (`161/400`), MCS coverage $\ge 80\%$ `57.0%` (`228/400`), MCS $\ge 70\%$ `76.5%` (`306/400`), ECFP4 $\ge 0.50$ `60.5%` (`242/400`).
- **Compute Hardware & Runtime**: `AMD Ryzen 5 5500U` (6C/12T, 7.35 GB RAM, 4 parallel workers, CPU-only, zero GPU); total wall-clock runtime **213.0 minutes** (`Pass 1: 194.0 min` + `Pass 2: 18.9 min`).
- **Two-Pass Sampling, Scoring & Refinement Protocol**:
  - **Ligand Preparation**: Physiological pH 7.4 protonation (`obabel -p 7.4`, e.g., ASAP isoindoline `[NH2+]`) + up to `40` stereo-exact RDKit `ETKDGv3` (`enforceChirality=True`, `MMFF94s`) conformers (`0.5 Å` RMSD pruning).
  - **Pass 1 Generators**:
    1. *Generator A (Multi-Template PanDDA MCS + Local Vina)*: Top-5 diverse templates ranked by `0.55 · ECFP4 + 0.45 · FCFP4` (rejecting spurious low-similarity `< 0.55` non-orthosteric pockets), strict + size-gated bioisostere MCS (`comb_sim ≥ 0.40`, size ratio `≥ 0.58`), multi-mapping Kabsch overlay into the matched WT closed PanDDA receptor, chiral-guarded MMFF94s pocket relaxation, and `AutoDock Vina --local_only --autobox`.
    2. *Generator B (3D Crippen-O3A)*: Pharmacophore overlay (`rdMolAlign.GetCrippenO3A`) when symmetric MCS Tanimoto `< 0.72`.
    3. *Generator C (4-Receptor Vina + Vinardo Global Docking)*: Triggered when `sym_mcs_tan < 0.62`, `best_tan < 0.42`, or top template is non-orthosteric (`best_tan < 0.65`); docks in a `15.5 × 15.5 × 15.5 Å` active-site box with Vina (`exhaustiveness=8`) across all 4 diverse receptors plus Vinardo (`exhaustiveness=6`) on the top 2.
  - **LOCO-Validated Consensus Scoring & PoseBusters Gating**:
    $$S = -1.10\,E_{\text{Vina}} - 0.40\,E_{\text{Vinardo}} + 7.5\,\text{MCS}_{\text{cov}}\,\text{MCS}_{\text{Tan}}\,\text{Sim}^2 - 0.50\,\text{RMSD}_{\text{MCS}}\,\text{Sim} + 3.8\,\text{Shape}_{3\text{D}} + 1.8\,\text{Hotspot}_{3\text{D}} + 1.2\,\text{Sim} - 0.06\,\Delta E_{\text{strain}} + b_{\text{src}} - 8.0\,\max(0, 2.35 - d_{\min})$$
    Every candidate is mapped back to exact neutral SMILES topology (`AllChem.AssignBondOrdersFromTemplate`) and strictly gated by all 22 PoseBusters `v0.6.5` checks (with minimal `< 0.45 Å` side-chain-only clash relief fallback and chiral-guarded MMFF94s repair).
  - **Pass 2 (`400 × 400` Intra-Challenge Chemical Series Propagation)**: Promotes **152 high-confidence Pass-1 anchors** (`PB_pass`, `mcs_cov ≥ 0.85`, `mcs_tan ≥ 0.70`, `mcs_rmsd ≤ 0.65 Å`, `Vina ≤ -6.0 kcal/mol`) to secondary templates (`0.85×` MCS discount) and re-predicts **57 congeneric non-anchor blind ligands** sharing a Pass-1 sibling at `ECFP4 ≥ 0.50` exceeding direct PDB Tanimoto by `> 0.03`, upgrading **48 / 57** ligands that achieve strictly higher composite score (`> +0.5`) and `22/22` PoseBusters pass.
- **Target Construct** (`data/NS2B-NS3_protein_sequence.fasta`, aligned to closed apo `29HN`):
  - **Chain A (NS2B cofactor, 46 aa; resolved `ASP50–VAL87` [38 aa])**:
    `SMGKSVDMYIERAGDITWEKDAEVTGNSPRLDVALDESGDFSLVEE`
  - **Chain B (NS3 protease domain, 168 aa; resolved `GLU17–GLU172` [156 aa])**:
    `MKEVKKGETTDGVYRVMTRRLLGSTQVGVGVMQEGVFHTMWHVTKGAALRSGEGRLDPYWGDVKQDLVSYCGPWKLDAAWDGLSEVQLLAVPPGERAKNIQTLPGIFKTKDGDIGAVALDYPAGTSGSPILDKCGRVIGLYGNGVVIKNGSYVSAITQGKREEETPVE`
  - **Chain C (Small-molecule ligand, residue name `LIG`)**: 400 blinded SMILES from `openbind-blind-challenge-1-TEST-BLINDED.csv` (`9` to `36` heavy atoms, mean `22.37 ± 5.78` heavy atoms)

### Execution Commands

```powershell
# 1. Build PanDDA bound-state altLoc template library with canonical 29HN numbering
python scripts/build_aligned_template_library_v3.py

# 2. Protonate WT closed receptors (pH 7.4), generate PDBQTs & pick 4 diverse docking receptors
python scripts/prep_receptors_v3.py

# 3. Validate scoring weights via 45-crystal Leave-One-Complex-Out (LOCO) benchmark
python scripts/run_loco_v3_benchmark.py

# 4. Run V3 Two-Pass 400-compound prediction (Pass 1 public templates + Pass 2 series propagation)
python scripts/run_blind_400_v3.py

# 5. Independent disk-level PoseBusters v0.6.5 audit, flat ZIP packaging & official OpenBind validator
python scripts/validate_and_package_v3.py
```

---

## 3. PoseBusters (`v0.6.5`) Evaluation & Candidate Selection ($N = 400$)

Every final `.pdb` file in `D:\OpenBind\predictions_v3\` was independently reloaded from disk, assigned bond orders from the neutral challenge SMILES via `AllChem.AssignBondOrdersFromTemplate`, and audited with **PoseBusters (`v0.6.5`, `redock` configuration without RMSD)** via `scripts/validate_and_package_v3.py`.

### Summary Pass Rates ($N = 400$, `posebusters_disk_audit_400_v3.csv`)

| Evaluation Tier | Selected V3 Submission (`N = 400`) | Published Baselines (Ref) |
| :--- | :---: | :---: |
| **Pass ALL 18 `dock` checks** (chemistry, 3D geometry, flatness, internal energy, protein distance & volume overlap) | **400 / 400 (100.00%)** | OpenBind-0: 100.00% · AF3: 99.25% |
| **Pass ALL 22 PoseBusters checks** (`dock` + formula, bonds, double-bond stereo & tetrahedral chirality vs. SMILES) | **400 / 400 (100.00%)** | OpenBind-0: 94.25% · AF3: 90.25% · Boltz-2: 88.25% |

### Per-Check Breakdown ($N = 400$, `posebusters_disk_audit_400_v3.csv`)

| PoseBusters Check | Category | Selected Pass Rate | Failed Count (Selected) |
| :--- | :--- | :---: | :---: |
| `mol_pred_loaded` | Loading | **400 / 400 (100.00%)** | 0 |
| `mol_cond_loaded` | Loading | **400 / 400 (100.00%)** | 0 |
| `sanitization` | Chemistry | **400 / 400 (100.00%)** | 0 |
| `inchi_convertible` | Chemistry | **400 / 400 (100.00%)** | 0 |
| `all_atoms_connected` | Chemistry | **400 / 400 (100.00%)** | 0 |
| `no_radicals` | Chemistry | **400 / 400 (100.00%)** | 0 |
| `molecular_formula` | Identity vs. SMILES | **400 / 400 (100.00%)** | 0 |
| `molecular_bonds` | Identity vs. SMILES | **400 / 400 (100.00%)** | 0 |
| `double_bond_stereochemistry` | Stereochemistry | **400 / 400 (100.00%)** | 0 |
| `tetrahedral_chirality` | Stereochemistry | **400 / 400 (100.00%)** | 0 |
| `bond_lengths` | 3D Geometry | **400 / 400 (100.00%)** | 0 |
| `bond_angles` | 3D Geometry | **400 / 400 (100.00%)** | 0 |
| `internal_steric_clash` | 3D Geometry | **400 / 400 (100.00%)** | 0 |
| `aromatic_ring_flatness` | Ring / Bond Flatness | **400 / 400 (100.00%)** | 0 |
| `non-aromatic_ring_non-flatness` | Ring / Bond Flatness | **400 / 400 (100.00%)** | 0 |
| `double_bond_flatness` | Ring / Bond Flatness | **400 / 400 (100.00%)** | 0 |
| `internal_energy` | Conformer Strain Energy | **400 / 400 (100.00%)** | 0 |
| `protein-ligand_maximum_distance` | Intermolecular Distance | **400 / 400 (100.00%)** | 0 |
| `minimum_distance_to_protein` | Intermolecular Distance | **400 / 400 (100.00%)** | 0 |
| `minimum_distance_to_organic_cofactors` | Intermolecular Distance | **400 / 400 (100.00%)** | 0 |
| `minimum_distance_to_inorganic_cofactors` | Intermolecular Distance | **400 / 400 (100.00%)** | 0 |
| `minimum_distance_to_waters` | Intermolecular Distance | **400 / 400 (100.00%)** | 0 |
| `volume_overlap_with_protein` | Intermolecular Volume | **400 / 400 (100.00%)** | 0 |
| `volume_overlap_with_organic_cofactors` | Intermolecular Volume | **400 / 400 (100.00%)** | 0 |
| `volume_overlap_with_inorganic_cofactors` | Intermolecular Volume | **400 / 400 (100.00%)** | 0 |
| `volume_overlap_with_waters` | Intermolecular Volume | **400 / 400 (100.00%)** | 0 |

- **Remaining Failures after Selection**: **0 ligands total** (`0` physical/clash failures, `0` stereochemistry failures).

### Selected Pose Source, Receptor & Pass-2 Distribution ($N = 400$)

| Selected Pose Source | Count | Percentage |
| :--- | ---: | ---: |
| `mcs_vina_local` (strict/bioisostere MCS + Vina local optimization; includes `1` repaired) | 231 | 57.75% |
| `mcs_strict` (exact element/bond-order MCS + chiral-guarded MMFF94s) | 74 | 18.50% |
| `dock_vina` (4-receptor AutoDock Vina global ensemble docking) | 40 | 10.00% |
| `mcs_bioisostere` (size-gated ring-topology MCS + chiral-guarded MMFF94s) | 31 | 7.75% |
| `o3a` (3D Crippen-O3A pharmacophore overlay + MMFF94s) | 20 | 5.00% |
| `dock_vinardo` (Vinardo global ensemble docking) | 4 | 1.00% |

- **Binding-Site & Receptor Diversity**: **400 / 400 (100.00%)** `orthosteric_active_site` across **67 unique WT closed receptors**, including **29 / 400 (7.25%)** PanDDA bound-state `altLoc C` receptors (top receptors: `9RM6_d0` [79], `7I9J_d0` [53], `7I9T_d0` [20], `7I9W_d0` [18], `7IAE_d0` [14], `7HOY_d0_altC` [13], `7I9O_d0` [12], `7IA1_d0` [11], `7I9M_d0` [11], `7IA8_d0` [10]).
- **Pass-2 Chemical Series Propagation**: **48 / 57 (84.21%)** congeneric non-anchor blind ligands upgraded via **152** Pass-1 anchors (mean MCS coverage `0.787 → 0.852`, symmetric MCS Tanimoto `0.636 → 0.794`, 3D Shape Tanimoto `0.627 → 0.768`, Contact Jaccard `0.883 → 0.929`, Vina `-7.373 → -7.559 kcal/mol`, composite score `15.477 → 17.422`; e.g., `blind_challenge_050` rescued from `dock_vina MCS=0.000` to `mcs_bioisostere MCS=0.985, Vina=-7.59` via `blind_challenge_055`).

---

## 4. Scoring Metrics Summary ($N = 400$ Selected Structures) & LOCO Validation

Full per-ligand metrics are recorded in `predictions_v3_summary.csv`:

| Metric | Mean $\pm$ SD | Median | Min | Max |
| :--- | :---: | :---: | :---: | :---: |
| `composite` (V3 LOCO-validated consensus score) | $16.1285 \pm 3.3606$ | $16.9570$ | $4.2194$ | $24.4145$ |
| `e_vina` (AutoDock Vina affinity, `kcal/mol`) | $-7.0734 \pm 1.4463$ | $-7.3550$ | $-10.0700$ | $-1.6410$ |
| `e_vinardo` (Vinardo affinity, `kcal/mol`) | $-5.1957 \pm 1.2339$ | $-5.4415$ | $-7.6290$ | $+1.8980$ |
| `mcs_cov` (MCS heavy-atom coverage) | $0.7286 \pm 0.3369$ | $0.8710$ | $0.0000$ | $1.0000$ |
| `mcs_tan` (symmetric MCS Tanimoto) | $0.6703 \pm 0.3230$ | $0.7841$ | $0.0000$ | $0.9914$ |
| `mcs_rmsd` (MCS heavy-atom RMSD to template, Å) | $0.6980 \pm 0.8525$ | $0.3300$ | $0.0200$ | $6.6290$ |
| `shape_sim` (3D Shape Tanimoto to template) | $0.6908 \pm 0.1532$ | $0.7129$ | $0.1975$ | $0.9606$ |
| `contact_jaccard` (template contact-residue Jaccard `≤ 4.5 Å`) | $0.8723 \pm 0.1523$ | $0.9231$ | $0.0000$ | $1.0000$ |
| `anchor_score` (ZIKV active-site anchor interaction score) | $0.9738 \pm 0.0730$ | $1.0000$ | $0.6536$ | $1.0000$ |
| `medoid_support` (distinct cross-generator/receptor support `≤ 1.5 Å`) | $2.6700 \pm 1.3769$ | $2.0000$ | $1.0000$ | $8.0000$ |
| `min_prot_dist` (minimum ligand–protein heavy-atom distance, Å) | $2.8563 \pm 0.1494$ | $2.8330$ | $2.3690$ | $3.4030$ |

### Leave-One-Complex-Out (LOCO) Cross-Validation ($N = 45$ Held-Out WT Closed ZIKV Crystals)

Prior to blind inference, all pipeline versions and scoring weights were benchmarked via strict LOCO cross-validation (excluding the held-out PDB and all PDBs sharing its InChIKey-14) with exact OpenBind criteria (`BiSyRMSD < 1.5 Å` via `spyrmsd`, `lDDT-PLI > 0.80`, `PoseBusters v0.6.5`):

| Benchmark Configuration ($N = 45$ Held-Out Crystals) | Pose Pass (`BiSy < 1.5 ∧ lDDT > 0.8`) | `BiSyRMSD < 1.5 Å` | Median `BiSyRMSD` (Å) | Mean `lDDT-PLI` | Candidate Oracle (`BiSy < 1.5 Å`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| V1 Baseline (Standard `altLoc`, V1 Weights) | 48.9% | 48.9% | 1.71 | 0.737 | 66.7% |
| V2 Scoring Ablation (V1 Candidates + Physics/$\text{Tan}^2\cdot\text{MCS}$) | 55.6% | 55.6% | 1.40 | 0.778 | 66.7% |
| V3 Candidates + Hand-Picked Heuristic Terms (`w_anchor`, `w_medoid`, `w_jaccard`) | 48.9% | 51.1% | 1.50 | 0.777 | **71.1%** (`0.68 Å` med) |
| **V3 Final (PanDDA `altLoc` + 4-Rec Vina/Vinardo + Validated Weights, `w_anchor=w_medoid=w_jaccard=0`)** | **55.6%** | **57.8%** | **1.26** | **0.788** | **71.1%** (`0.68 Å` med) |

---

## 5. Official OpenBind Submission Validation (`structure_prediction.ipynb`)

Validated using the official OpenBind validation suite (`scripts/validate_and_package_v3.py` wrapping `validation/structure_validation.py` from `OpenADMET/OpenBind-Challenge-1-Tutorial`):

- **Archive**: `openbind_challenge1_hybrid_v3_submission.zip` (`9.89 MB`, strictly flat archive containing `blind_challenge_001.pdb` – `blind_challenge_400.pdb`)
- **Validation Output**: `✅ Submission is valid — ready to upload.`
  - `400 / 400` expected PDB filenames present (`blind_challenge_001.pdb` – `blind_challenge_400.pdb`, zero extra/directory entries)
  - `400 / 400` single `LIG` residue on Chain C (`≤ 3` chains total: `A`, `B`, `C`)
  - `400 / 400` RDKit `AssignBondOrdersFromTemplate` topological isomorphism matches against the reference SMILES in `openbind-blind-challenge-1-TEST-BLINDED.csv`

---
