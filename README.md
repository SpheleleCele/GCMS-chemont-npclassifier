# GC-MS ChemOnt & NPClassifier Hybrid Classifier and Visualization Tool

A standalone Python pipeline for resolving GC-MS compound names via **PubChem**, assigning chemical ontology hierarchies via **GNPS2 ClassyFire (ChemOnt)** and natural product pathways via **GNPS2 NPClassifier**, applying domain-specific metabolite/contaminant classification rules, and generating publication-ready summary plots.

---

## Repository Contents

1. `classify_gnps2_chemont_hybrid.py` — Standalone classification and plotting script.
2. `gnps2_chemont_cache.json` — Shared startup cache of resolved SMILES, InChIKeys, ChemOnt classes, and NPClassifier pathways.
3. `README.md` — Input formatting rules, tier definitions, usage instructions, and cache contribution guidelines.
4. `LICENSE`
5. `.gitignore`

---

## Dependencies & Requirements

* **Docker** (recommended for reproducible execution without installing local scientific Python stacks): Docker Engine / Docker Desktop (or Docker inside WSL2 on Windows) with internet access to query PubChem and GNPS2 APIs.
* **Python**: Python `3.10+`.
* **Git** (optional): For cloning or pulling updates from the repository.

---

## Getting the Repository

Clone the repository or download it directly into your working directory:

```bash
git clone https://github.com/SpheleleCele/GCMS-chemont-npclassifier
cd GCMS-chemont-npclassifier
```

If you already have a local copy, pull the latest changes before running:

```bash
git pull
```

---

## Input File Organization

The script automatically scans the current working directory for `.xlsx`, `.xls`, and `.csv` files (ignoring temporary Excel lock files `~$...` and previously generated `*_ChemOnt_Hybrid.*` outputs) and processes **every sheet** in every Excel workbook.

While the script resolves columns by header name (case-insensitive) and falls back to standard column positions, organizing your input columns in the following order ensures seamless compatibility:

| Col | Header Name | Requirement | Description & Example Values |
| :--- | :--- | :--- | :--- |
| **A (1)** | `Sample_sheet` | **Required** | Abbreviated sample or solvent code (e.g., `DCM`, `Hex`, `EtAc 1`, `MetOH+EtAc`). |
| **B (2)** | `Extract` | **Required** | Full or standardized extract/solvent label (e.g., `Dichloromethane`, `Hexane`, `Ethyl acetate`, `Methanol+ethyl acetate`). |
| **C (3)** | `NAME` | **Required** | Annotated compound name from library search (e.g., `Bradykinin (2-7)`, `2,4-Di-tert-butylphenol`). Common GC-MS derivatization suffixes (`TMS`, `TBDMS`) are automatically stripped during PubChem structure resolution. |
| **D (4)** | `RT_min` | Optional | Retention time in minutes (e.g., `7.27`). |
| **E (5)** | `SIMILARITY` | Recommended | Spectral match similarity score. Supports either `0–100` or `0–1000` scales (plotting filters retain hits $\ge 70$ or $\ge 700$ when this column is present). |
| **F (6)** | `AREA` *(or `AREA%`)* | Recommended | Peak area or relative abundance (`AREA%`, `Area_pct_retained`, `AREA`). Used to weight stacked bar plots and heatmaps; defaults to hit counts (`1.0` per hit) if omitted. |
| **G (7)** | `MW` | Optional | Molecular weight (e.g., `334`). |
| **H (8)** | `Formula` | Recommended | Molecular formula (e.g., `C13H26N4O6`). Used to flag siloxanes (`Si`), halogenated/organometallic artefacts, and contaminants. |
| **I (9)** | `Tier` | **Optional (Include if available)** | Confidence tier assigned during peak curation (`A`, `B`, or `C`). See **Annotation Tiers** below. |
| **J (10)** | `Tier_reason` | Optional | Explanation for the assigned tier (e.g., `Drug-like / non-bacterial name list`, `Silicon artefact`). |
| **K (11)** | `Review_flags` | Optional | Additional manual or rule-based QC notes (e.g., `MW>=450 at RT<15 min`).

### Example Input Layout

```text
Sample_sheet | Extract | NAME                                    | RT_min | SIMILARITY | AREA    | MW  | Formula     | Tier | Tier_reason                        | Review_flags
DCM          | DCM     | Bovine Pineal Antireproductive Peptide | 7.27   | 999        | 377761  | 334 | C13H26N4O6  | C    | Drug-like / non-bacterial name list|
DCM          | DCM     | Bradykinin (2-7)                        | 7.30   | 999        | 3199654 | 600 | C29H40N6O8  | C    | Drug-like / non-bacterial name list| MW>=450 at RT<15 min
```

---

## Annotation Tiers (`Tier` Column)

If you have pre-curated your GC-MS annotations into confidence tiers, include them in Column I (`Tier`) alongside `Tier_reason` (Column J). If your dataset does not have tiers, you can omit both columns—the classifier and plotting routines will still run normally.

* **Tier A (High-Confidence / Plausible Microbial Metabolites):** Strong spectral library match, chemically plausible structure/formula for GC-MS without derivatization/column artefacts, and consistent with expected biological origin.
* **Tier B (Moderate-Confidence / Putative Metabolites):** Acceptable spectral match requiring secondary verification (e.g., structural isomers, moderate similarity, or minor diagnostic flags) but not classified as obvious analytical contaminants.
* **Tier C (Low-Confidence / Implausible / Artefacts & Unknowns):** Features flagged due to non-microbial/synthetic origin (e.g., `Drug-like / non-bacterial name list`), column/reagent artefacts (siloxanes, phthalates, halogenated/isotopic anomalies), implausible volatility/MW at a given retention time, or unannotated `Unknown` peaks.

### How `Tier` Affects Classification & Plotting
1. **Metabolite Classification:** Rows marked `Tier = C` with `"unknown"` in `Tier_reason` (or `Unknown` compound names) are assigned to `Unannotated / Unknown`, while silicon/halogen/nitro artefacts are grouped under `Contaminant / Artefact` and excluded from biological plots.
2. **Tier-Filtered Plotting:** By default (`PLOT_ALLOWED_TIERS = None`), plots include all non-contaminant rows passing the similarity threshold. To restrict plots strictly to high-confidence tiers (e.g., Tier A only, or Tiers A & B), edit `PLOT_ALLOWED_TIERS` in `classify_gnps2_chemont_hybrid.py`:
   ```python
   PLOT_ALLOWED_TIERS = ["A"]       # Plot Tier A hits only
   PLOT_ALLOWED_TIERS = ["A", "B"]  # Plot Tier A and Tier B hits
   ```

---
## Usage

### Recommended: Run via Docker (Linux / macOS / WSL Bash)

Place your input spreadsheet(s) (`.xlsx`, `.xls`, or `.csv`) in the working directory and run:

```bash
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$(pwd):/app" -w /app community.wave.seqera.io/library/matplotlib_numpy_openpyxl_seaborn_pruned:042bb976ef140446 python classify_gnps2_chemont_hybrid.py
```

* **Why `--user "$(id -u):$(id -g)"` and `-e HOME=/tmp`?** Passing your host user and group IDs ensures generated files and folders are owned by your user account (avoiding `root`-owned permission errors when editing or deleting outputs later), while `-e HOME=/tmp` provides a writable home path for `matplotlib` inside the container.
* If you ever generated files earlier without `--user` and hit permission errors when deleting or modifying them, reclaim ownership on Linux/WSL with:
  ```bash
  sudo chown -R "$(id -u):$(id -g)" .
  ```

### Alternative: Run Directly with Local Python

If you have Python and the required packages installed locally:

```bash
python classify_gnps2_chemont_hybrid.py
```

### Generated Outputs
* `<input_filename>_ChemOnt_Hybrid.xlsx` — Annotated workbook preserving all sheets with `ChemOnt_SuperClass`, `ChemOnt_Class`, `ChemOnt_SubClass`, `NP_Pathway`, `NP_SuperClass`, `Compound_Class`, and `Metabolite_Class` columns inserted.
* `chemont_np_plots/` — High-resolution figures (`.png`, `.pdf`, `.svg`) covering stacked solvent distributions, horizontal hit-count bar charts, and annotated heatmaps across processed sheets.
* `gnps2_chemont_progress.log` — Timestamped execution log per file and sheet with structure resolution statistics.
* `gnps2_chemont_cache.json` — Updated local lookup cache with any newly queried compounds appended.

---

## References

- Djoumbou Feunang, Y., Eisner, R., Knox, C., Chepelev, L., Hastings, J., Owen, G., Fahy, E., Steinbeck, C., Subramanian, S., Bolton, E., Greiner, R., & Wishart, D. S. (2016). ClassyFire: automated chemical classification with a comprehensive, computable taxonomy. *Journal of Cheminformatics*, *8*(1), 61. https://doi.org/10.1186/s13321-016-0174-y
- Kim, H. W., Wang, M., Leber, C. A., Nothias, L.-F., Reher, R., Kang, K. B., van der Hooft, J. J. J., Dorrestein, P. C., Gerwick, W. H., & Cottrell, G. W. (2021). NPClassifier: A deep neural network-based structural classification tool for natural products. *Journal of Natural Products*, *84*(11), 2795–2807. https://doi.org/10.1021/acs.jnatprod.1c00399
- PubChem substance and compound databases. *Nucleic Acids Research*, *44*(D1), D1202–D1213. https://doi.org/10.1093/nar/gkv951
- 

---

## Please Share Your Updated `gnps2_chemont_cache.json`

Hi everyone every time you run this script, `gnps2_chemont_cache.json` is automatically updated with any newly resolved compound structures, ChemOnt classifications, and NPClassifier pathways without overwriting existing entries.

I would really appreciate it if you could **push your updated `gnps2_chemont_cache.json` to this repository (or open a pull request) or forward it directly to me** after running your data:

```bash
git add gnps2_chemont_cache.json
git commit -m "Update gnps2_chemont_cache.json with newly resolved compounds"
git push
```

Sharing your updated cache helps grow our collective reference library, cuts down external API lookup times for future runs, and makes the tool faster and more reliable for everyone using it. Thank you for contributing!

---

## References

- Djoumbou Feunang, Y., Eisner, R., Knox, C., Chepelev, L., Hastings, J., Owen, G., Fahy, E., Steinbeck, C., Subramanian, S., Bolton, E., Greiner, R., & Wishart, D. S. (2016). ClassyFire: automated chemical classification with a comprehensive, computable taxonomy. *Journal of Cheminformatics*, *8*(1), 61. https://doi.org/10.1186/s13321-016-0174-y
- Kim, H. W., Wang, M., Leber, C. A., Nothias, L.-F., Reher, R., Kang, K. B., van der Hooft, J. J. J., Dorrestein, P. C., Gerwick, W. H., & Cottrell, G. W. (2021). NPClassifier: A deep neural network-based structural classification tool for natural products. *Journal of Natural Products*, *84*(11), 2795–2807. https://doi.org/10.1021/acs.jnatprod.1c00399
- PubChem substance and compound databases. *Nucleic Acids Research*, *44*(D1), D1202–D1213. https://doi.org/10.1093/nar/gkv951
