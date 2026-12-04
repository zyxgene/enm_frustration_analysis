# ENM Frustration

Analysis code relating **local energetic frustration** of residue–residue contacts to the
**dynamical covariance** predicted by elastic network models (ENMs) of protein structure: the
Gaussian Network Model (GNM) and, for the supplementary ANM analyses, the Anisotropic Network
Model (ANM). The notebooks reproduce panels of Figures 2–4 and Supplementary Figures 1–4 and 6–7;
`partial_gap_analysis_v2.py` produces Supplementary Figure 5, and
`esm_frustration_cluster.py` computes the sequence-based ESM-2 frustration scores used for
comparison.

## Method

### 1. Local frustration index (FI)

Per-contact frustration is read from Frustratometer output files (`.dat`, e.g.
`tertiary_frustration.dat`). Each line describes one residue pair `(i, j)`; the first two columns are
the 0-based residue indices and the last three columns are the native contact energy, the mean decoy
energy and the decoy standard deviation. The frustration index is the Z-score

$$
FI_{ij} = \frac{E^{N}_{ij} - \langle E^{D}_{ij} \rangle}{\sigma^{D}_{ij}}
$$

implemented as `z = (col[-3] - col[-2]) / col[-1]`. The values are stored symmetrically in an
`N x N` matrix `f_ij` (NaN where no contact is reported).

### 2. GNM covariance `C_ij`

Using ProDy on the C-alpha atoms:

1. Build the Kirchhoff (graph Laplacian) matrix `Γ` with a contact cutoff `R_c` (default 12 Å):
   `Γ_ij = -1` if `r_ij ≤ R_c`, `Γ_ii = -Σ_{j≠i} Γ_ij`.
2. Compute the `K = 50` slowest non-trivial modes (`λ_k`, `u_k`).
3. Reconstruct the covariance from the modes

$$
C_{ij} = \sum_{k=1}^{K} \frac{u_{k,i}\, u_{k,j}}{\lambda_k}
$$

For each contact listed in the `.dat` file, `C_ij` is paired with `FI_ij` and the Pearson (`r_p`)
and Spearman (`r_s`) correlations are computed. For plotting, `C_ij` is Z-scored (`Z(C_ij)`).

### 3. Mode-removed covariance `C^mis_ij`

The slowest modes describe global, collective (often inter-domain) motions that can mask the local
coupling between contacts. `C^mis` is the covariance rebuilt after dropping the `n_rm` slowest modes
(`gnm[n_rm:].getCovariance()` in ProDy):

$$
C^{mis}_{ij} = \sum_{k=n_{rm}+1}^{K} \frac{u_{k,i}\, u_{k,j}}{\lambda_k}
$$

The default is `n_rm = 2`. `n_rm = 0` recovers the full `C_ij`.

### 4. Modularity-adaptive covariance

The contact graph (edges where `Γ_ij < -0.9`) is partitioned with the Louvain algorithm
(`python-louvain`, `random_state=0`) to get the modularity `Q`. The adaptive scheme uses

- `C^mis_ij` (`n_rm = 2`) if `Q ≥ Q* = 0.51`
- `C_ij` (all modes) otherwise

`modularity_calculation.ipynb` generates the fixed GNM cutoff-12 and ANM cutoff-14 modularity
tables used by `figure_supp3.ipynb` and `figure_supp5.ipynb`. The ANM sweep uses the ANM table
and the GNM sweeps use the GNM table, even when the covariance cutoff changes. Other notebooks,
including Figures 3 and 4, calculate modularity in their own analysis functions.

For ANM, the Cartesian covariance is a `3N x 3N` matrix; the trace of each `3 x 3` block gives
the residue-pair covariance used for correlation with frustration.

### 5. Residue-level profiles

For Figure 4, the contact matrices are summed column-wise (NaN ignored) to give per-residue profiles:

- `FI^res_i = Σ_j FI_ij` (`f_ij_col_sum`)
- `MS^res_i = Σ_j Z(C_ij)` (`cov_new_col_sum`), using the modularity-adaptive covariance restricted to frustration contacts

These profiles are correlated with each other and compared against ESM and ProteinMPNN predictors.

### 6. Robustness checks (Supplementary Figures 1–7)

- **Alternative frustration indices** (Supp. Fig. 1): the contact-level correlation is repeated with frustration files from the `Function2` and `Packing` sets. Their Z-scores are also correlated directly with the reference set (`Enzyme_Survey`).
- **Cutoff and mode count** (Supp. Fig. 2): panel a sweeps the contact cutoff `R_c = 6…16 Å` with `n_rm = 0` and `n_rm = 2` requested for modular proteins; panel b shows `⟨r_p⟩` as a function of the number of modes `K = 10…200`.
- **Distance-weighted GNM** (Supp. Fig. 3): the cutoff Kirchhoff matrix is replaced by a fully connected one with `Γ_ij = -1 / r_ij^p` (`p = 1…6`) and `Γ_ii = -Σ_{j≠i} Γ_ij`. The covariance always uses `C^mis` (`n_rm = 2`); the modularity switch is disabled here.
- **Number of modes** (Supp. Fig. 4): the full correlation distribution of the modularity-adaptive covariance rebuilt from `K = 10…200` modes.
- **Burial controls and spectral separation** (Supp. Fig. 5, `partial_gap_analysis_v2.py`): partial correlations of `C^mis_ij` with `FI_ij` after regressing out burial and fluctuation magnitude, and the relation between the modularity `Q` and the spectral weight of the two shared modes.
- **ANM case studies** (Supp. Fig. 6): correlations for 1MEK and 1GDH at a 14 Å cutoff, with all modes and with two slow modes removed.
- **ANM and GNM cutoff comparison** (Supp. Fig. 7a): mean Pearson correlations across cutoffs of 6–18 Å, with zero or two slow modes requested for removal from modular proteins.

### 7. Partial correlations and spectral separation (Supplementary Figure 5)

`partial_gap_analysis_v2.py` is a standalone re-implementation of the contact-level pipeline (no
ProDy required; it falls back to parsing `CA` records directly) that asks two questions:

1. **Does the `C^mis` / `FI` association survive burial controls?** Two burial measures are built per
   residue — the contact number at the conventional GNM cutoff (7.3 Å) and the weighted contact
   number `WCN_i = Σ_j 1/r_ij^2` — together with the fluctuation magnitude `C_ii + C_jj` in the same
   mode band. For a contact `(i, j)` the control is the sum over both residues. The partial
   correlation regresses `C^mis_ij` and `FI_ij` on the controls and correlates the residuals.
2. **Is the modularity `Q` a proxy for spectral separation?** For each protein the script records the
   eigenvalue ratios `λ_2/λ_3` and `λ_3/λ_4` and the shared-mode weight
   `(Σ_{k≤2} 1/λ_k) / (Σ_{k≤K} 1/λ_k)`, i.e. the fraction of the resolved covariance carried by the
   two slowest modes, and correlates them with `Q` and with `Δr_p = r_p(n_rm=2) − r_p(n_rm=0)`.

The default settings are `R_c = 12 Å`, `K = 50`, `Q* = 0.51`, with two shared modes removed when
`Q ≥ Q*`. Proteins skipped by the script are listed with their reasons in `skipped.csv`.

```bash
python partial_gap_analysis_v2.py --root D:/protein_sets --out partial_gap_results_v2
python partial_gap_analysis_v2.py --out partial_gap_results_v2 --plot-only   # redraw from the CSV
```

`--sets` restricts the run to a subset of the eight protein sets. Outputs land in `--out`:

| Output | Content |
| --- | --- |
| `per_protein_partial_gap.csv` | one row per protein: `N`, `n_contacts`, `Q`, `q_used`, `lam2…lam4`, `gap_q1`, `gap_q2`, `shared_frac`, raw correlations (`r_full`, `r_q2`, `r_adapt`, `r_burial_cn`, `r_burial_wcn`, `r_fluct`), partial correlations (`pr_cn`, `pr_wcn`, `pr_burial`, `pr_fluct`, `pr_all`, `pr_full_burial`, `pr_q2_burial`, `pr_full_all`, `pr_q2_all`) and the residue-level values (`rres`, `rres_wcn`, `prres_wcn_deg`) |
| `skipped.csv` | proteins dropped, with the reason |
| `summary.txt` | printed summary of the three blocks (partial correlations, modularity vs. eigengap, masking beyond burial) |
| `FigS5_partial_gap.png` / `.pdf` | the four-panel figure |

Panels of `FigS5_partial_gap`:

- **(a)** `Q` vs. shared-mode weight, colour-split at `Q*`.
- **(b)** `Δr_p` (two modes removed) vs. shared-mode weight.
- **(c)** histograms of `r_p(C^mis, FI)` and of the partial correlation given burial.
- **(d)** change of the partial correlation given burial when the two shared modes are removed, vs. `Q`.

The current `partial_gap_results_v2/summary.txt` covers 1601 proteins: mean `r_p = 0.443`, mean
partial `r_p` given both burial measures `0.167` (positive for 91 % of proteins), `ρ(Q, shared-mode
weight) = 0.674`, and for `Q ≥ Q*` the partial correlation given burial rises from `0.053` to `0.233`
when the two shared modes are removed.

### 8. Residue-level ESM-2 frustration (`esm_frustration_cluster.py`)

A sequence-only analogue of the structural frustration index, used to produce the ESM inputs of
Figure 4 panel d. For every position `i` of a sequence, the residue is masked and the ESM-2 masked
language-model logits over the 20 standard amino acids are turned into pseudo-energies
`E_a = -log softmax(logits)_a`. The score is the gap between the native residue and the mean of the
19 decoys:

$$
F^{ESM}_i = E_{a^{nat}_i} - \frac{1}{19} \sum_{a \neq a^{nat}_i} E_{a}
$$

The script reads a CSV of sequences (`file_folder`, `protein_folder_name`, `chain`, `seq_length`,
`sequence`), runs one or more ESM-2 sizes (`8M`, `35M`, `150M`, `650M`, `3B`, or any HF name / local
path) and writes one JSON-encoded per-residue list per model into column `esm2_<size>`. Results are
checkpointed every `--save-every` proteins, existing columns are reused on restart, and sequences
longer than `--max-len` or containing non-standard residues are logged to `<output>_skipped.csv`.

## File structure

```
enm_frustration_analysis/
├── figure_2.ipynb        # Fig. 2: case studies (1MEK, 1GDH)
├── figure_3.ipynb        # Fig. 3: survey across protein sets, modularity and mode removal
├── figure_4.ipynb        # Fig. 4: residue-level profiles, comparison with ESM / ProteinMPNN
├── figure_supp.ipynb     # Supp. Fig. 1: alternative frustration indices
├── figure_supp2.ipynb    # Supp. Fig. 3: distance-weighted (1/r^p) GNM
├── figure_supp3.ipynb    # Supp. Figs. 2 and 4: cutoff sweep and number of GNM modes
├── figure_supp4.ipynb    # Supp. Fig. 6: ANM case studies
├── figure_supp5.ipynb    # Supp. Fig. 7a: ANM and GNM cutoff comparison
├── modularity_calculation.ipynb  # Generate fixed GNM and ANM modularity tables
├── partial_gap_analysis_v2.py  # Supp. Fig. 5: partial correlations and spectral separation (CLI)
├── esm_frustration_cluster.py  # residue-level ESM-2 frustration (CLI, GPU-friendly)
├── partial_gap_results_v2/  # Supp. Fig. 5 outputs
│   ├── per_protein_partial_gap.csv
│   ├── skipped.csv
│   ├── summary.txt
│   └── FigS5_partial_gap.png / .pdf
├── pdbs/                 # Example inputs for Figure 2
│   ├── 1mek.pdb / 1mek.dat
│   └── 1gdh.pdb / 1gdh.dat
├── data/                 # Cached intermediate results (CSV / HDF5)
│   ├── fig3a_b_pear_modularity.csv          # per-protein r_p (n_rm = 0, 2) and Q
│   ├── fig3c_pear_nmodes.csv                # r_p vs. number of removed modes (0–10)
│   ├── fig3d_pear_spr.csv                   # r_p and r_s with modularity-adaptive covariance
│   ├── fig4_fij_cov_sum_corr_df.csv         # per-protein residue profiles + correlations
│   ├── esm_correlation_enzyme_summary.csv   # ESM score vs. FI^res correlations (enzyme set)
│   ├── esm_correlation_monomer_summary.csv  # ESM score vs. FI^res correlations (monomer set)
│   ├── mpnn_energy.h5                       # ProteinMPNN energies + correlation attributes
│   ├── mpnn_energy_correlation_summary.csv  # correlations extracted from mpnn_energy.h5
│   ├── figsupp1_<set>_pear_spr.csv          # C vs. FI correlations, <set> = Function2 / Packing
│   ├── figsupp1_fru_comparing_<set>_pear_spr.csv  # FI(<set>) vs. FI(Enzyme_Survey) correlations
│   ├── figsupp2a_pear_cutoffs.csv           # r_p vs. cutoff R_c (6–16 Å), n_rm = 0 / 2
│   ├── figsupp3_corr_power_n.csv            # r_p, r_s per protein for each weight power p
│   ├── figsupp4_n_modes_pear_spr.csv        # r_p, r_s per protein for each n_modes
│   ├── figsupp7a_anm_pear_cutoffs.csv       # ANM r_p across cutoffs and mode settings
│   ├── figsupp7a_gnm_pear_cutoffs.csv       # GNM r_p across cutoffs and mode settings
│   ├── modularity_anm_cutoff_14.csv          # ANM Q values at 14 Å
│   └── modularity_gnm_cutoff_12.csv          # GNM Q values at 12 Å
└── figures/              # Output panels (PNG, 300 dpi)
```

Supplementary panels are not grouped by notebook: `figure_supp3.ipynb` produces both Supp. Fig. 2
(`figsupp2_a.png`, `figsupp2b_n_modes.png`) and Supp. Fig. 4 (`figsupp4_n_modes<n>.png`), while
`figure_supp2.ipynb` produces Supp. Fig. 3 (`figsupp3_<p>.png`). Supp. Fig. 5 comes from a script
and is written to `partial_gap_results_v2/`, not to `figures/`. `figure_supp4.ipynb` writes
the ANM case studies for Supp. Fig. 6, and `figure_supp5.ipynb` writes the ANM/GNM cutoff
comparison for Supp. Fig. 7a.

### External protein sets

The survey loops in `figure_3.ipynb`, `figure_4.ipynb`, `figure_supp.ipynb`,
`figure_supp2.ipynb`, `figure_supp3.ipynb`, `figure_supp5.ipynb`,
`modularity_calculation.ipynb` and
`partial_gap_analysis_v2.py` read raw structures and frustration files from `D:\protein_sets\`
(not included in this repository):

- **Drug-target sets** (`COX1_DRUG_PDB_Frust`, `COX2_DRUG_PDB_Frust`, `EGFR_DRUG`): one subfolder per protein, each containing `temp.pdb` and `tertiary_frustration.dat`
- **Survey sets** (`Monomer_Survey`, `Allostery_Survey`, `Enzyme_Survey`, `BenchMarkII_Monomer_Survey`, `BenchMarkII_Complex_Survey`): flat `<name>.pdb` / `<name>.dat` pairs
- **Alternative frustration sets** (`Function2`, `Packing`; Supp. Fig. 1 only): flat `<name>.pdb` / `<name>.dat` pairs. Their contacts must be listed in the same order as in `Enzyme_Survey`, because the comparison pairs them by line

The cached survey CSVs in `data/` can be used to redraw Figures 3 and 4 without the external
protein sets by skipping their compute cells and running the setup and plotting cells. Figure 4 also
uses the cached ESM summaries and `mpnn_energy.h5`; Figure 2 and the ANM case studies use the local
example files in `pdbs/`. The supplementary notebooks mix computation and plotting:

- **`figure_supp.ipynb`**: each run cell computes, then re-reads the `figsupp1_*` CSV before plotting. Comment out the `cal_corr_*` calls to plot from the cache alone.
- **`figure_supp2.ipynb` / `figure_supp3.ipynb`**: the loops plot from in-memory lists and only write the CSV at the end. Redrawing from cache means loading `figsupp3_corr_power_n.csv` / `figsupp4_n_modes_pear_spr.csv` and grouping by `power_n` / `n_modes`. The cutoff sweep in `figure_supp3.ipynb` is the exception: it re-reads `figsupp2a_pear_cutoffs.csv` before plotting.
- **`figure_supp5.ipynb`**: skip the two `calculate_cutoff_correlations` calls and run the subsequent CSV-loading and plotting cells to redraw from the two `figsupp7a_*_pear_cutoffs.csv` tables.
- **`modularity_calculation.ipynb`**: generates the modularity CSVs required to recompute the `figure_supp3.ipynb` and `figure_supp5.ipynb` surveys; it does not generate a figure.
- **`partial_gap_analysis_v2.py`** (Supp. Fig. 5): `--plot-only` rebuilds `summary.txt` and the figure from `partial_gap_results_v2/per_protein_partial_gap.csv`, so the protein sets are only needed for the compute pass.

## Notebooks

### `figure_2.ipynb` – GNM covariance vs. local frustration (case studies)

Single-protein analysis on `pdbs/1mek.*` and `pdbs/1gdh.*`.

- **`cal_relation`**: builds the GNM, reads the `.dat` file, returns the paired `C_ij` / `FI_ij` lists, the correlations, the masked Z-scored covariance matrix and `f_ij`. `mode_removal` sets `n_rm`.
- **`plot_frust_cov_scatter`**: scatter of `Z(C_ij)` vs. `FI_ij` with `r_p`, `r_s` and a linear fit.
- **`plot_combined_heatmap`**: dual-triangle heatmap, Z-scored covariance above the diagonal and frustration below.

| Output | Content |
| --- | --- |
| `fig2_b.png` | 1MEK scatter, all modes (`C_ij`) |
| `fig2_c.png` | 1MEK scatter, 2 slowest modes removed (`C^mis_ij`) |
| `fig2_d.png` | 1MEK dual-triangle heatmap |
| `fig2_f.png` | 1GDH scatter, all modes |
| `fig2_g.png` | 1GDH scatter, 2 slowest modes removed |
| `fig2_h.png` | 1GDH dual-triangle heatmap |

### `figure_3.ipynb` – frustration–covariance correlation across protein sets

Runs the contact-level correlation on every protein in the external sets.

- **Helpers**: `filter_valid_interactions` drops out-of-range contacts. `modularity_cal` computes the Louvain `Q`. `cal_relation` returns `(r_p, Q)` for a given `modes_remove`.
- **Panels a, b**: `r_p` vs. `Q` (`fig3_a.png`), and `Δr_p = r_p(n_rm=2) − r_p(n_rm=0)` vs. `Q` with the `Q* = 0.51` threshold (`fig3_b.png`). Data: `fig3a_b_pear_modularity.csv`.
- **Panel c**: `cal_relation_adjust` re-runs the survey for a given `n_rm` and cutoff. Sweeps `n_rm = 0…10` and plots `⟨Δr_p⟩` vs. `n_rm`, split at `Q*` (`fig3_c.png`). Data: `fig3c_pear_nmodes.csv`. The cutoff sweep that used to sit here now lives in `figure_supp3.ipynb` (Supp. Fig. 2a).
- **Panel d**: `cal_relation_modu_adjust` applies the modularity-adaptive covariance. Histogram of Pearson and Spearman correlations over all proteins (`fig3_d.png`). Data: `fig3d_pear_spr.csv`.

### `figure_4.ipynb` – residue-level frustration vs. covariance, and comparison with ESM / ProteinMPNN

- **Helpers**: same `filter_valid_interactions` / `modularity_cal`. `cal_relation` builds `f_ij` and the modularity-adaptive, Z-scored covariance on the same contacts, then returns the per-residue profiles `FI^res_i` and `MS^res_i` with their correlations.
- **Survey loop**: computes the profiles for every protein (skips `.dat` files containing `nan`) and saves them as JSON strings in `fig4_fij_cov_sum_corr_df.csv`.
- **Panel c**: Z-scored `MS^res_i` and `FI^res_i` along the sequence for one protein (default `1mek`) → `fig4_c.png`.
- **Panel b**: scatter of `Z(MS^res_i)` vs. `Z(FI^res_i)` with `r_p`, `r_s` and a linear fit → `fig4_b.png`.
- **Panel d**: reads ProteinMPNN correlation attributes from `mpnn_energy.h5` (conditional / unconditional), merges with the ESM summaries and the GNM profile correlations on proteins common to all sources, and plots a grouped histogram of Pearson correlations with `FI^res_i` for `MS^res_i`, ESM scores, MPNN conditional and MPNN unconditional → `fig4_d.png`.

The ESM and ProteinMPNN inputs (`esm_correlation_*_summary.csv`, `mpnn_energy.h5`) were produced
outside this repository.

### `figure_supp.ipynb` – Supplementary Figure 1: alternative frustration indices

- **Helpers**: `modularity_cal`. `cal_relation_modu_adjust` computes the contact-level `C` vs. `FI` correlation with the modularity-adaptive covariance. `cal_relation_fru_methods` correlates the Z-scores of two `.dat` files for the same protein.
- **`cal_corr_different_fru_methods` / `plot_corr_different_fru_methods`**: histogram of `r_p` / `r_s` between covariance and frustration for the `Function2` and `Packing` sets → `figsupp1_Function2.png`, `figsupp1_Packing.png`.
- **`cal_corr_different_fru_methods_comparing` / `plot_corr_different_fru_methods_comparing`**: histogram of the agreement between each alternative index and the `Enzyme_Survey` reference → `figsupp1_fru_comparing_Function2.png`, `figsupp1_fru_comparing_Packing.png`.

### `figure_supp2.ipynb` – Supplementary Figure 3: distance-weighted GNM

- **`cal_relation_modu_adjust`**: builds the `1 / r^p` Kirchhoff matrix, sets it with `gnm.setKirchhoff`, and correlates `C^mis_ij` (`n_rm = 2`) with `FI_ij`.
- **`calc_corr_different_powers`**: runs it over the drug-target and survey sets for a given `power_n`.
- **`plot_corr_different_powers`**: Pearson / Spearman histogram annotated with `p`.

| Output | Content |
| --- | --- |
| `figsupp3_1.png` … `figsupp3_6.png` | correlation histograms for `p = 1…6` (legend on `p = 1` only) |
| `data/figsupp3_corr_power_n.csv` | long-format table (`power_n`, `pearson`, `spearman`) |

### `figure_supp3.ipynb` – Supplementary Figures 2 and 4: cutoff and number of GNM modes

- **`cal_relation_modu_adjust`**: modularity-adaptive covariance with an explicit `n_modes_remove` (default 2); `n_modes_remove = 0` keeps all modes.
- **`calc_corr_different_n_modes`**: runs the analysis over all protein sets for a given `n_modes`, `cutoff_val` and `n_modes_remove`, using `data/modularity_gnm_cutoff_12.csv` for `Q`.
- **Supp. Fig. 4**: `plot_corr_different_n_modes` draws a Pearson / Spearman histogram → `figsupp4_n_modes<n>.png` for `n_modes` = 10, 20, 40, 50, 60, 80, 100, 150, 200. Per-protein results (NaN removed) → `data/figsupp4_n_modes_pear_spr.csv`.
- **Supp. Fig. 2b**: `⟨r_p⟩` vs. `n_modes` → `figsupp2b_n_modes.png`.
- **Supp. Fig. 2a**: cutoff sweep `R_c = 6…16 Å` (step 2), 50 calculated modes and `n_modes_remove = 0` and `2` → `data/figsupp2a_pear_cutoffs.csv` (rows `pear_nrm0_cutoff_*` / `pear_nrm2_cutoff_*`), plotted as `figsupp2_a.png`. The two-mode setting removes modes only when `Q ≥ 0.51`; proteins with missing Pearson correlations in any sweep row are dropped.

### `figure_supp4.ipynb` – Supplementary Figure 6: ANM case studies

Builds ANMs for the local 1MEK and 1GDH structures using a 14 Å cutoff and 50 modes, and
correlates frustration with residue-pair covariance. For each protein it saves scatter plots with
all modes and with two slow modes removed: `figsupp_6_1mek.png`,
`figsupp_6_1mek_mis.png`, `figsupp_6_1gdh.png`, and `figsupp_6_1gdh_mis.png`.

### `figure_supp5.ipynb` – Supplementary Figure 7a: ANM and GNM cutoff sweep

Runs both models across the eight protein sets for cutoffs `R_c = 6…18 Å` (step 2), using 50
calculated modes and comparing zero with two slow modes requested for removal. Removal occurs
only for proteins with `Q ≥ 0.51`, using `modularity_anm_cutoff_14.csv` for ANM and
`modularity_gnm_cutoff_12.csv` for GNM at every covariance cutoff.

For each model, proteins with missing Pearson correlations in any sweep row are dropped before
saving `data/figsupp7a_anm_pear_cutoffs.csv` or `data/figsupp7a_gnm_pear_cutoffs.csv`.
The retained proteins can therefore differ between models. The notebook reloads both tables,
averages each row, and saves the comparison as `figures/figsupp7_a.png`.

### `modularity_calculation.ipynb` – precompute modularity

Builds an unweighted residue contact graph from each protein's GNM or ANM Kirchhoff matrix,
then computes Louvain modularity with `random_state=0`. The final cell generates
`data/modularity_anm_cutoff_14.csv` and `data/modularity_gnm_cutoff_12.csv`. Each table contains
`file_folder`, `method`, `protein_name`, and `Q`; dataset folder names and protein names must
match those used by the supplementary surveys. Re-running the cell overwrites these tables.

### `partial_gap_analysis_v2.py` – Supplementary Figure 5: partial correlations and spectral separation

Standalone CLI (no notebook). Walks the same eight protein sets as the notebooks, computes the
modularity-adaptive covariance from its own Kirchhoff / eigendecomposition, and writes
`per_protein_partial_gap.csv`, `skipped.csv`, `summary.txt` and `FigS5_partial_gap.png/.pdf` into
`--out` (default `partial_gap_results_v2`).

- **`read_calpha` / `read_frustration`**: C-alpha coordinates (ProDy when available, otherwise a plain `ATOM`/`CA` parser) and the contact list with `FI_ij`.
- **`kirchhoff` / `modularity` / `band_cov`**: contact Kirchhoff matrix at `R_c = 12 Å`, Louvain `Q` (fixed `random_state`), and the covariance rebuilt from modes `q+2 … K+1`.
- **`partial_r`**: Pearson correlation of the residuals after regressing both variables on the controls (burial: contact number at 7.3 Å and `WCN`; fluctuation: `C_ii + C_jj`).
- **`summarise`**: the three blocks written to `summary.txt` — partial correlations (contact and residue level), modularity vs. eigengap, and masking beyond burial.
- **`figure`**: the four panels described in the Method section above.

See the Method section *Partial correlations and spectral separation* for the exact definitions, the
output columns and the current numbers.

### `esm_frustration_cluster.py` – residue-level ESM-2 frustration

Standalone CLI (no notebook) that produced the ESM inputs used in Figure 4 panel d. Runs on GPU when
available, otherwise CPU.

```bash
python esm_frustration_cluster.py \
    --input sequences.csv \
    --output data/residue_esm_frustration.csv \
    --models 8M 35M 150M 650M \
    --batch-size 16 --save-every 50
```

Useful options: `--model-dir` for pre-downloaded checkpoints (`<model-dir>/esm2_t33_650M_UR50D`),
`--fp16` for half precision on GPU, `--max-len` (default 1022) and `--legacy-model` to rename an old
`esm_frustration` column when extending an existing output file.

## Requirements

- Python 3
- `prody`
- `numpy`
- `scipy`
- `pandas`
- `matplotlib`
- `seaborn`
- `networkx`
- `python-louvain` (imported as `community`)
- `h5py` (Figure 4 only)
- `jupyter`

```bash
pip install prody numpy scipy pandas matplotlib seaborn networkx python-louvain h5py jupyter
```

`partial_gap_analysis_v2.py` needs only `numpy`, `scipy`, `pandas`, `networkx`, `matplotlib` and
(optionally) `python-louvain`; `prody` is used when importable but is not required.

`esm_frustration_cluster.py` additionally needs `torch` and `transformers` (plus `safetensors`
checkpoints); a CUDA GPU is recommended for the 650M / 3B models.

```bash
pip install torch transformers
```

## Usage

1. Set `project_root` in the paths cell of each notebook to your local clone. All notebooks currently point to `C:\Users\datkj\PycharmProjects\enm_frustration_analysis`.
2. To recompute the surveys, make the protein sets available and update the `D:\protein_sets\...` paths in the relevant notebooks. Otherwise, skip compute cells and use the cached files in `data/` where supported.
3. Before recomputing the surveys in `figure_supp3.ipynb` or `figure_supp5.ipynb`, run `modularity_calculation.ipynb` to regenerate the two modularity tables, or use matching existing tables. The figures' cutoff sweeps keep these reference `Q` values fixed.
4. Run the relevant notebook cells in order. Panels are written to `figures/`; the modularity notebook writes CSVs to `data/`.
5. For Supplementary Figure 5, run `partial_gap_analysis_v2.py` separately; it needs the protein sets for the compute pass, but `--plot-only` redraws the summary and the figure from the cached `partial_gap_results_v2/per_protein_partial_gap.csv`.
6. For the ESM scores, run `esm_frustration_cluster.py` separately (it writes its own CSV and is not called from the notebooks).
