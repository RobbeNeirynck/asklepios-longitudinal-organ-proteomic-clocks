# Organ Proteomic Aging Clocks

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22959864.svg)](https://doi.org/10.5281/zenodo.22959864)

This repository contains the key methodological scripts written for our manuscript "Longitudinal dynamics of organ-specific proteomic aging clocks over a decade of midlife"

A preprint is available at https://www.biorxiv.org/content/10.64898/2026.02.17.706320v1

Developed and tested on Windows 11 with Python 3.10. The R setup uses R 4.4.x (Bioconductor 3.20); pathway enrichment was verified with R 4.4.2.

### Apply the Published Aging Clocks
The trained organ aging clocks are provided in `Models/` for SomaScan 7K and SomaScan 5K input data. The 5K models were trained after converting the 7K proteins using the Plasma Scaler v4.1 7K to v4.0 5K conversion factors from [Canopy](https://github.com/SomaLogic/Canopy/blob/main/somadata/data/lift.zip). To apply the clocks to your own data, provide a CSV with one row per sample, a `SampleID` column, and raw RFU protein intensities as protein columns. Protein IDs should use the `6578-29` format.

```bash
git lfs install
git clone https://github.com/RobbeNeirynck/asklepios-longitudinal-organ-proteomic-clocks.git
cd asklepios-longitudinal-organ-proteomic-clocks
conda env create -f Setup/environment.yml
conda activate organ_clocks_env
python Scripts/Apply_Aging_Clocks.py --data path/to/raw_rfu_data.csv --platform 7k
```

Use `--platform 7k` for SomaScan 7K data or `--platform 5k` for SomaScan 5K data. By default, predictions are saved to `Results/organ_age_predictions_<platform>.csv`. Use `--id-col` if your sample identifier column has another name and `--out` to choose another output path.

### Python Environment Setup
Expected installation time: ~10-15 minutes.

```bash
# Create the environment from the provided file
conda env create -f Setup/environment.yml

# Activate the environment
conda activate organ_clocks_env
```

### R Environment Setup
Use R 4.4.x for the Bioconductor 3.20 dependencies. The pathway analysis uses `fgsea` 1.32.4 and `msigdbr` 24.1.0 (MSigDB 2024.1.Hs).

Expected installation time: ~15-20 minutes.
You can install the required R packages by running the provided setup script:
```bash
Rscript Setup/install_dependencies.R
```

### Data
Individual-level Asklepios data is not publicly available. To test scripts and verify data structure, a permuted subset of the original data is provided in the `Data/` folder.

The published protein-age association summary statistics from Supplementary Data 1, sheet S1, are provided in `Data/Supplementary_Data_1_S1.csv`. These are the original, unpermuted summary statistics and contain no individual-level measurements.

#### Using Your Own Data
To run these scripts on your own dataset, format your files to match the structure in `Data/`:
1. **Metadata.csv**: Must contain `SampleID`, `Age`, `Sex`, `ParticipantID`, and `Round`.
2. **Protein Dataset**: Columns should be `SampleID` followed by raw RFU protein abundances, with protein IDs formatted as `6578-29`.
3. **Organ Mapping**: A CSV file mapping proteins to organs (`SeqID` and `Organ` columns).

Ensure these files are placed in the `Data/` folder or update the file paths at the top of each script.


#### SomaScan QC
The SomaScan CV values used for QC (`SomaScanCVs.csv`) are derived from:
*Candia, J., et al. Assessment of Variability in the Plasma 7k SomaScan Proteomics Assay. Sci Rep 7, 14248 (2017).*

#### GTEx Enrichment Analysis
 The GTEx enrichment analysis requires raw GTEx GCT files not included here

Download the **GTEx v8 gene reads** (GCT format) from the [GTEx Portal](https://gtexportal.org/). Place the downloaded `.gct` files in `Data/GTEx/`.

### Usage
The manuscript analysis scripts are designed to be run from the `Scripts/` directory.

#### 1. Organ Clock Training
**Expected Runtime:** ~5-10 minutes (on demo data).
**Output:** Trained models and predictions in `Results/`.

To train the organ-specific aging clocks using the provided protein data and metadata:
```bash
cd Scripts
python Organ_Proteomic_Aging_Clocks.py
```

#### 2. Structural Equation Modeling (SEM)
The SEM analysis is a two-step process:

1. **Prepare Age Gaps:**
    *   **Goal:** Generate sex-adjusted age gaps from organ age predictions.
    *   **Runtime:** < 1 minute.
    *   **Output:** `Results/agegap_sex_adjusted.csv`. This file is the required input for the next step.

```bash
cd Scripts 
Rscript SEM_prepare_agegaps.R
```


2. **Run FGES Network:**
    *   **Goal:** Infer causal structure using the Fast Greedy Equivalence Search (FGES) algorithm.
    *   **Runtime:** ~1-5 minutes (depending on bootstrap iterations).
    *   **Output:** Network graph structure and edge tables in `Results/`.

```bash
python SEM_FGES_network.py
```

#### 3. GTEx Enrichment
**Expected Runtime:** ~5 minutes.
**Output:** Enrichment plots and tables in `Results/GTEx_Enrichment/`.

To run the tissue enrichment analysis:
```bash
cd Scripts 
Rscript GTEx_SomaScan_Enrichment_Analysis.R
```

#### 4. Protein-Age Pathway Enrichment
**Expected Runtime:** ~1-3 minutes.
**Input:** `Data/Supplementary_Data_1_S1.csv`.
**Output:** Full, collapsed and significant collapsed results in `Results/Pathway_Enrichment/`.

From the `Scripts/` directory, run:
```bash
Rscript Protein_Age_Pathway_Enrichment.R
```

This reproduces the 14 significant collapsed pathways reported in Fig. 1c, using the signed age t-statistics, the largest absolute t-statistic per gene label, seed 201, and four workers. GO biological process, cellular component and molecular function are tested separately; KEGG Legacy and KEGG Medicus are combined. Gene-set sizes are restricted to 15-500 genes present in the ranked list. Benjamini-Hochberg adjustment is applied within each collection before pathway collapsing and significance filtering.

The original analysis grouped unannotated aptamers under the shared `None` label in the ranked background. The script restores this label from the blank gene annotations in S1 to reproduce the original analysis. `all_results.csv` contains every tested pathway and a `retained` flag; `significant_collapsed_results.csv` contains the Fig. 1c results.

### License
This project is covered under the MIT License.

### Citation
If you use this code or data in your research, please cite our preprint:

```bibtex
@article{Neirynck2026,
  title={Longitudinal dynamics of organ-specific proteomic aging clocks over a decade of midlife},
  author={Neirynck, Robbe E. and Chirinos, Julio A. and Van Damme, Menno and Coussement, Louis and Segers, Patrick and De Buyzere, Marc L. and Rietzschel, Ernst R. and De Meyer, Tim},
  journal={bioRxiv},
  year={2026},
  doi={10.64898/2026.02.17.706320v1}
}
```

The version of the code used in the manuscript is archived on Zenodo:

Neirynck, R. E. et al. Longitudinal dynamics of organ-specific proteomic aging clocks over a decade of midlife. *asklepios-longitudinal-organ-proteomic-clocks*, version v1.0.0. Zenodo. https://doi.org/10.5281/zenodo.22959864 (2026).
