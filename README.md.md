# Hybrid V4.1 Structure Prediction Report — OpenBind Blind Challenge 1 (Zika Virus NS2B–NS3 Protease)

## 1. Summary

This submission predicts protein–ligand complexes for all 400 blinded ligands (`blind_challenge_001` – `blind_challenge_400`) bound to the closed conformation of the Zika virus (ZIKV) NS2B–NS3 protease using an open-source, CPU-only template-guided docking and refinement workflow (`Hybrid V4.1`). No neural co-folding models, GPUs, or proprietary data were used.

Public ZIKV NS2B–NS3 holo crystal structures from the RCSB PDB were superposed onto the challenge apo structure (`29HN`, space group $P4_322$) with canonical residue numbering. Candidate poses for each blinded ligand were generated from three sources: (i) maximum common substructure (MCS) placement onto homologous orthosteric crystal ligands with conformer sampling and local AutoDock Vina minimization, (ii) 3D Crippen-O3A pharmacophore alignment, and (iii) ensemble docking with AutoDock Vina and Vinardo across closed-conformation receptors. Candidates were ranked using a linear scoring function calibrated by leave-one-complex-out (LOCO) cross-validation and Murcko-scaffold grouped cross-validation on 90 held-out public ZIKV crystals. Two post-processing steps were then applied: intra-dataset series propagation from high-confidence anchors, and a targeted refinement pass for ligands with polar oxygen contacts near anionic pocket acceptors, weakly basic heterocycles, or global-docking poses.

All 400 final PDB files were independently checked from disk after packaging:

- **PoseBusters v0.6.5 (`dock`, 18 checks)**: 400 / 400 (100.00%)
- **PoseBusters v0.6.5 (full 22 checks, including chirality and E/Z stereochemistry against input SMILES)**: 400 / 400 (100.00%)
- **Independent explicit-H 3D CIP and chiral-volume check (`>= 1.0 Å³`)**: 400 / 400 (100.00%) across all 81 chiral ligands (minimum chiral volume `7.467 Å³`, median `8.376 Å³`)
- **$P4_322$ (`29HN`) crystal symmetry-mate clearance (`>= 2.95 Å`)**: 400 / 400 (minimum distance `3.019 Å`, median `8.016 Å`)
- **Official OpenBind submission validator (`validation/structure_validation.py`)**: Pass (0 errors across 400 PDB files in `openbind_challenge1_hybrid_v4_1_submission.zip`)
- **Disclosures**: Proprietary data: No (0 / 400 exact 2D InChIKey-14 matches to public PDB templates). Code availability: Open-source dependencies only. Model weights: None (no trained or fine-tuned neural weights).

---

## 2. Methods, Data, Hardware & Target Specification

- **Software**: Python 3.12 with RDKit 2026.9.3, AutoDock Vina 1.2.7, OpenMM 8.6.1, PDBFixer 1.12.0, Open Babel 3.1.1, gemmi 0.7.5, Meeko 0.8.0, PoseBusters 0.6.5, and spyrmsd 0.9.0.
- **Public Crystal Templates**:
  - 196 public RCSB PDB ZIKV NS2B–NS3 ligand poses (176 PDB entries, 174 unique ligands) were aligned onto `29HN` ($P4_322$, unit cell `42.541 × 42.541 × 215.365 Å`) and renumbered to match `29HN` (`A:50–87`, `B:17–172`). Removing five remote allosteric ligands (`9IBY`, `8RS6`, `8RS7`, `9TPG`, `7H2I`, > 8.0 Å from the active-site centroid `(13.60, 16.71, 15.67)`) left 159 orthosteric poses (142 wild-type closed complexes across 141 PDB entries).
  - For 36 PanDDA structures (`7HOY`, `7HOP`, `7HOQ`, `7HOU`, `7HP7`, `7I1K`, `7I1L`, etc.), receptor coordinates were extracted using the ligand-associated alternate conformation (`altLoc C/D/E`) rather than the ground-state apo conformation (`altLoc A/B`). All 147 wild-type closed receptors were protonated at pH 7.4 with PDBFixer/OpenMM and converted to PDBQT with Meeko.
- **Crystal-Packing and Pocket Priors**:
  - **Crystal symmetry mates**: The 32 heavy atoms from neighboring $P4_322$ symmetry mates of `29HN` within 15 Å of the active site (`A:66 GLU`, `A:68 THR`, `B:104 GLU`, `B:107 LYS`) were precomputed. Because none of the 158 real $P4_322$ crystal ligands approach closer than 3.09 Å to these atoms, poses closer than 3.00 Å are penalized (`-6.0 · max(0, 3.00 - d_sym)`).
  - **Empirical pharmacophore density**: Five 3D Gaussian feature grids (`Aromatic`: 324, `Donor`: 350, `Acceptor`: 379, `PosIonizable`: 124, `Hydrophobe`: 579 features) were accumulated from the 159 orthosteric crystal poses, along with the conserved S1 water site `HOH 280` `[13.05, 16.42, 18.43]` (displaced in 156 / 167 orthosteric structures) and the three most frequently observed bridging water sites in `29HN` (`HOH 246` `[14.07, 19.47, 13.67]`, `HOH 118` `[15.50, 19.08, 10.14]`, and `HOH 284` `[16.54, 19.13, 13.90]`).
- **Ligand Preparation and Pose Generation**:
  - Ligands were protonated at pH 7.4 with Open Babel, and up to 96 conformers per ligand were embedded with RDKit `ETKDGv3` (`enforceChirality=True`, minimized with MMFF94s, pruned at 0.35 Å RMSD).
  - **MCS placement**: Up to 5 orthosteric templates per ligand were selected. Both exact (element/bond-order) and ring-topology bioisostere MCS matches were evaluated, including symmetry-distinct mappings to sample 180° terminal ring flips. Up to 5 R-group-diverse conformers plus a 6-step dihedral sweep on the primary exocyclic attachment bond were relaxed in the matched crystal receptor with MMFF94s. The candidate pool retained up to 6 relaxed poses (plus up to 4 refined with `vina --local_only --autobox`) and up to 3 tightly tethered poses (`tether_k = 30.0`) to avoid unnecessary drift when the scaffold match is close.
  - **3D pharmacophore alignment**: Crippen-O3A (`rdMolAlign.GetCrippenO3A`) was run whenever the best symmetric MCS Tanimoto was below 0.72.
  - **Ensemble docking**: Global docking (AutoDock Vina, `exhaustiveness=8`–`10`, and Vinardo, `exhaustiveness=6`) was run when the best symmetric MCS Tanimoto was below 0.62, using 4 receptors per size class: `29HN`, `9RM6`, `7HOY_d0_altC`, and `7HOP_d0_altC` (15.5 Å box) for compounds with > 18 heavy atoms, and `29HN`, `7H1X_d0`, `7HOY_d0_altC`, and `7HOP_d0_altC` (13.5 Å box centered on `(13.30, 16.50, 17.20)`) for fragments (`<= 18` heavy atoms).
- **Scoring, Series Propagation, and Targeted Refinement**:
  - Candidates were scored by:
    $$S_{\text{V4}} = -1.05\,E_{\text{Vina}} + 0.30\,E_{\text{Vinardo}} + \mathbf{1}_{\text{MCS}}\!\left(1.20\,\text{MCS}_{\text{cov}}\,\text{MCS}_{\text{Tan}}\,\text{Sim}^2 - 0.55\,\text{RMSD}_{\text{MCS}}\,\text{Sim} + 1.50\,\text{Sim} - 0.50\,\Delta_{\text{drift}}\right) + 1.60\,\text{SuCOS} + 0.80\,\text{Shape}_{3\text{D}} + 1.50\,\text{PharmHS}_{3\text{D}} - 0.035\,\Delta E_{\text{strain}} - 8.0\,\max(0, 2.35 - d_{\text{prot}}) - 6.0\,\max(0, 3.00 - d_{\text{sym}})$$
    where $\Delta_{\text{drift}} = \max(0, \text{RMSD}_{\text{MCS}} - 0.50)$ for high-MCS matches (`mcs_tan >= 0.60, Sim >= 0.45`). Selected ligands were mapped back onto neutral input SMILES bond orders and checked against all 22 PoseBusters criteria; clash-only failures were repaired with minimal side-chain shifts (`<= 0.48 Å`) or tethered MMFF94s relaxation.
  - **Pass-2 series propagation**: 95 high-confidence Pass-1 predictions (`mcs_cov >= 0.88`, `mcs_tan >= 0.78`, `mcs_rmsd <= 0.35 Å`, `SuCOS >= 0.70`, `Vina <= -6.0 kcal/mol`) were added as internal templates to re-evaluate 49 congeneric siblings; 6 poses improved by > 1.0 score units (`SuCOS` 0.79–0.99) and passed PoseBusters.
  - **V4.1 targeted refinement**: The 349 clean crystal-anchored predictions were left unchanged, and 51 ligands (8 with naked ligand oxygens within 3.05 Å of `B:Asp129 OD1/OD2`, `B:Tyr130=O`, `B:Gly151=O`, or `A:Asp83 OD1/OD2`; 10 neutral benzimidazoles/2-aminopyridines; and 38 docking/O3A predictions) were re-sampled with pocket-coupled `[nH+]` protonation for benzimidazoles/2-aminopyridines, 180° primary-amide flip candidates, and two extra scoring terms:
    $$S_{\text{V4.1}} = S_{\text{V4}} - 8.0\,\max(0, 3.05 - d_{\text{O,neg}}) + 0.35\,W_{3\text{w}}$$
    This reduced buried-oxygen contacts (`< 3.00 Å`) from 8 to 2 across the 400 compounds and moved 7 compounds from global docking/O3A to crystal-anchored MCS placements.
- **Hardware & Runtime**: AMD Ryzen 5 5500U laptop CPU (6C/12T, 7.35 GB RAM, 4 parallel workers, no GPU). Total runtime: 306.8 minutes (Pass 1: 227.5 min; Pass 2: 26.6 min; V4.1 refinement: 52.6 min).
- **Target Construct** (`data/NS2B-NS3_protein_sequence.fasta`, aligned to `29HN`):
  - **Chain A (NS2B, 46 aa; resolved `ASP50–VAL87` [38 aa])**: `SMGKSVDMYIERAGDITWEKDAEVTGNSPRLDVALDESGDFSLVEE`
  - **Chain B (NS3, 168 aa; resolved `GLU17–GLU172` [156 aa])**: `MKEVKKGETTDGVYRVMTRRLLGSTQVGVGVMQEGVFHTMWHVTKGAALRSGEGRLDPYWGDVKQDLVSYCGPWKLDAAWDGLSEVQLLAVPPGERAKNIQTLPGIFKTKDGDIGAVALDYPAGTSGSPILDKCGRVIGLYGNGVVIKNGSYVSAITQGKREEETPVE`
  - **Chain C (`LIG`)**: 400 blinded SMILES (`9–36` heavy atoms, mean `22.37 ± 5.78`; 83 fragments `<= 18`, 210 mid-sized `19–25`, 107 larger `>= 26`).

### Execution Commands

```powershell
# 1. Align public ZIKV holo structures onto 29HN with PanDDA altLoc pairing
python scripts/build_aligned_template_library_v3.py

# 2. Protonate WT closed receptors at pH 7.4 and build Vina PDBQT files
python scripts/prep_receptors_v3.py

# 3. Run 90-crystal LOCO benchmark and 10x5-fold Murcko-scaffold GroupKFold CV
python scripts/run_loco_v4_benchmark.py

# 4. Run V4 two-pass predictions across all 400 blinded ligands
python scripts/run_blind_400_v4.py

# 5. Run V4.1 targeted refinement, full PoseBusters/CIP audit, ZIP packaging & official validation
python scripts/run_v4_1_surgical_patch.py
```

---

## 3. PoseBusters (`v0.6.5`) & Stereochemistry Audit ($N = 400$)

Every final `.pdb` file in `D:\OpenBind\predictions_v4_1\` was reloaded from disk, assigned bond orders from the neutral challenge SMILES via `AllChem.AssignBondOrdersFromTemplate`, and evaluated with PoseBusters (`v0.6.5`, `redock` mode without RMSD), explicit-H 3D CIP chirality/volume checks, and the `29HN` $P4_322$ symmetry-mate check.

### Summary Pass Rates ($N = 400$, `posebusters_disk_audit_400_v4_1.csv`)

| Check Set | V4.1 Submission (`N = 400`) | Published Baselines (Ref) |
| :--- | :---: | :---: |
| **PoseBusters `dock` (18 checks)** | 400 / 400 (100.00%) | OpenBind-0: 100.00% · AF3: 99.25% |
| **PoseBusters full (22 checks, incl. stereo vs. SMILES)** | 400 / 400 (100.00%) | OpenBind-0: 94.25% · AF3: 90.25% · Boltz-2: 88.25% |
| **Explicit-H 3D CIP & Chiral Volume (`>= 1.0 Å³`)** | 400 / 400 (100.00%) *(min `7.467 Å³`)* | — |
| **$P4_322$ (`29HN`) Symmetry-Mate Distance (`>= 2.95 Å`)** | 400 / 400 (100.00%) *(min `3.019 Å`)* | — |

### Per-Check Breakdown ($N = 400$, `posebusters_disk_audit_400_v4_1.csv`)

| PoseBusters Check | Category | Pass Rate | Failed Count |
| :--- | :--- | :---: | :---: |
| `mol_pred_loaded` | Loading | 400 / 400 (100.00%) | 0 |
| `mol_cond_loaded` | Loading | 400 / 400 (100.00%) | 0 |
| `sanitization` | Chemistry | 400 / 400 (100.00%) | 0 |
| `inchi_convertible` | Chemistry | 400 / 400 (100.00%) | 0 |
| `all_atoms_connected` | Chemistry | 400 / 400 (100.00%) | 0 |
| `no_radicals` | Chemistry | 400 / 400 (100.00%) | 0 |
| `molecular_formula` | Identity vs. SMILES | 400 / 400 (100.00%) | 0 |
| `molecular_bonds` | Identity vs. SMILES | 400 / 400 (100.00%) | 0 |
| `double_bond_stereochemistry` | Stereochemistry | 400 / 400 (100.00%) | 0 |
| `tetrahedral_chirality` | Stereochemistry | 400 / 400 (100.00%) | 0 |
| `bond_lengths` | 3D Geometry | 400 / 400 (100.00%) | 0 |
| `bond_angles` | 3D Geometry | 400 / 400 (100.00%) | 0 |
| `internal_steric_clash` | 3D Geometry | 400 / 400 (100.00%) | 0 |
| `aromatic_ring_flatness` | Ring / Bond Flatness | 400 / 400 (100.00%) | 0 |
| `non-aromatic_ring_non-flatness` | Ring / Bond Flatness | 400 / 400 (100.00%) | 0 |
| `double_bond_flatness` | Ring / Bond Flatness | 400 / 400 (100.00%) | 0 |
| `internal_energy` | Conformer Strain Energy | 400 / 400 (100.00%) | 0 |
| `protein-ligand_maximum_distance` | Intermolecular Distance | 400 / 400 (100.00%) | 0 |
| `minimum_distance_to_protein` | Intermolecular Distance | 400 / 400 (100.00%) | 0 |
| `minimum_distance_to_organic_cofactors` | Intermolecular Distance | 400 / 400 (100.00%) | 0 |
| `minimum_distance_to_inorganic_cofactors` | Intermolecular Distance | 400 / 400 (100.00%) | 0 |
| `minimum_distance_to_waters` | Intermolecular Distance | 400 / 400 (100.00%) | 0 |
| `volume_overlap_with_protein` | Intermolecular Volume | 400 / 400 (100.00%) | 0 |
| `volume_overlap_with_organic_cofactors` | Intermolecular Volume | 400 / 400 (100.00%) | 0 |
| `volume_overlap_with_inorganic_cofactors` | Intermolecular Volume | 400 / 400 (100.00%) | 0 |
| `volume_overlap_with_waters` | Intermolecular Volume | 400 / 400 (100.00%) | 0 |

### Selected Pose Source Distribution ($N = 400$, V4.1)

| Pose Source | Count | Percentage |
| :--- | ---: | ---: |
| `mcs_vina_local` (MCS placement + local Vina refinement) | 145 | 36.25% |
| `mcs_strict` (exact MCS + MMFF94s relaxation) | 126 | 31.50% |
| `mcs_bioisostere` (ring-topology MCS + MMFF94s relaxation) | 55 | 13.75% |
| `mcs_strict_pinned` (tethered exact MCS, `tether_k = 30.0`) | 31 | 7.75% |
| `o3a` (3D Crippen-O3A pharmacophore alignment) | 17 | 4.25% |
| `dock_vina` (4-receptor AutoDock Vina global docking) | 14 | 3.50% |
| `mcs_bioisostere_pinned` (tethered bioisostere MCS) | 11 | 2.75% |
| `mcs_strict_pinned+amide180` (180° primary-amide flip on `blind_challenge_318`) | 1 | 0.25% |

All 400 ligands are placed in the orthosteric active site across 76 wild-type closed crystal receptors, with 369 / 400 (92.25%) anchored by MCS templates (most frequent receptors: `9RM6_d0` [56], `7I9J_d0` [47], `7I9S_d0` [26], `7I9M_d0` [18], `7I9W_d0` [15], `7H1I_d0` [12], `7I9O_d0` [12], `7IA2_d0` [11], `7I9U_d0` [10], `7IA8_d0` [9]).

---

## 4. Scoring Summary ($N = 400$) & Internal LOCO Validation

Per-ligand metrics are logged in `predictions_v4_summary.csv` and `predictions_v4_1_patch_log.csv`:

| Metric | Mean $\pm$ SD | Median | Min | Max |
| :--- | :---: | :---: | :---: | :---: |
| `e_vina` (AutoDock Vina score, V4.1, kcal/mol) | $-6.8429 \pm 1.5704$ | $-7.2190$ | $-10.1260$ | $-1.6410$ |
| `sucos` (3D pharmacophore + shape overlap, V4.1) | $0.7823 \pm 0.1656$ | $0.8220$ | $0.1347$ | $0.9985$ |
| `composite` (V4 base consensus score) | $9.6872 \pm 1.8336$ | $10.1159$ | $4.1471$ | $13.0827$ |
| `e_vinardo` (Vinardo score, V4 base, kcal/mol) | $-4.6906 \pm 1.2885$ | $-4.9170$ | $-7.1820$ | $+1.8980$ |
| `mcs_cov` (MCS heavy-atom coverage, V4 base) | $0.7628 \pm 0.2795$ | $0.8571$ | $0.0000$ | $1.0000$ |
| `mcs_tan` (symmetric MCS Tanimoto, V4 base) | $0.6728 \pm 0.2771$ | $0.7583$ | $0.0000$ | $0.9914$ |
| `mcs_rmsd` (MCS heavy-atom RMSD to template, Å) | $0.4886 \pm 0.6910$ | $0.2155$ | $0.0110$ | $4.5330$ |
| `pharm_hotspot` (3D pharmacophore density score) | $0.9774 \pm 0.0523$ | $1.0000$ | $0.5533$ | $1.0000$ |
| `hoh280_occ` (`29HN` S1 `HOH 280` site occupancy) | $0.9951 \pm 0.0588$ | $1.0000$ | $0.0823$ | $1.0000$ |
| `contact_jaccard` (template contact-residue Jaccard `<= 4.5 Å`) | $0.8662 \pm 0.1421$ | $0.9000$ | $0.0000$ | $1.0000$ |
| `min_prot_dist` (minimum ligand–protein heavy-atom distance, Å) | $2.8589 \pm 0.1434$ | $2.8305$ | $2.4200$ | $3.3720$ |
| `min_sym_dist` (minimum distance to `29HN` symmetry mate, V4.1, Å) | $7.44 \pm 1.81$ | $8.0160$ | $3.0190$ | $11.8980$ |

### 90-Crystal LOCO & Murcko-Scaffold Cross-Validation

Scoring weights were evaluated by leave-one-complex-out (LOCO) validation on 90 wild-type closed orthosteric public ZIKV crystals (1,313 candidates across 77 Murcko scaffolds: 36 fragments `<= 18` heavy atoms, 40 mid-sized `19–25`, 14 larger `>= 26`), excluding the test PDB and any entry sharing its InChIKey-14. Predictions were graded with the challenge criteria (`BiSyRMSD < 1.5 Å` via `spyrmsd`, `lDDT-PLI > 0.80`, and PoseBusters v0.6.5):

| Configuration (`N = 90` Public Crystals) | Pass (`BiSy < 1.5 ∧ lDDT > 0.8`) | `BiSyRMSD < 1.5 Å` | Median `BiSyRMSD` (Å) | Mean `lDDT-PLI` | Frag / Mid / Lead | McNemar vs. V3 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| V3 weights (`-1.10 Vina - 0.40 Vinardo + 7.5 eMCS`) | 50.0% | 51.1% | 1.45 | 0.773 | 33.3% / 70.0% / 35.7% | baseline |
| `pharm_hotspot` alone | 52.2% | 52.2% | 1.41 | 0.764 | 30.6% / 75.0% / 42.9% | — |
| `10 × 5`-fold Murcko-scaffold OOF ListNet ($\lambda = 5.0$) | 54.4 ± 1.6% | 55.7% | 1.31 | 0.787 | 33.9% / 76.0% / 45.7% | OOF |
| **V4 final weights** | **56.7%** | **57.8%** | **1.18** | **0.807** | **44.4% / 75.0% / 35.7%** | **+7 / −1 (`p = 0.070`)** |
| Candidate pool oracle | 68.9% | 71.1% | — | — | 55.6% / 87.5% / 50.0% | — |

On a separate 45-crystal candidate pool from V3, replacing `-0.40 · E_vinardo` with `+0.48 · E_vinardo` similarly raised the pass rate from 53.3% to 57.8% (`BiSyRMSD < 1.5 Å`: 60.0%).

**Limitations**: Performance remains weakest on low-homology chemotypes that fall back to global docking or Crippen-O3A (31 / 400 compounds), where no close public crystal template exists, and on flexible larger leads (`>= 26` heavy atoms) where peripheral substituent placement is weakly constrained by the shared core. Explicit water-mediated hydrogen-bond networks are approximated only through static water-site distance scoring rather than explicit-solvent dynamics or co-folding.

---

## 5. Official OpenBind Submission Validation (`structure_prediction.ipynb`)

Validated with `validation/structure_validation.py` from `OpenADMET/OpenBind-Challenge-1-Tutorial`:

- **Archive**: `openbind_challenge1_hybrid_v4_1_submission.zip` (`9.90 MB`, flat archive containing `blind_challenge_001.pdb` – `blind_challenge_400.pdb`)
- **Result**: `✅ Submission is valid — ready to upload.` (0 errors)
  - 400 / 400 expected filenames present, no subdirectories or extra entries
  - 400 / 400 single `LIG` residue on Chain C (`<= 3` chains: `A`, `B`, `C`; `1,388–1,472` protein heavy atoms; `9–36` ligand heavy atoms)
  - 400 / 400 RDKit topological isomorphism matches against the reference SMILES in `openbind-blind-challenge-1-TEST-BLINDED.csv`

---
