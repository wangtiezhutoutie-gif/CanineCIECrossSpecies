# Canine CIE–human Crohn cross-species single-cell analysis code

This repository is the curated code and environment-metadata package for a cross-species comparison of canine chronic inflammatory enteropathy (CIE) and human Crohn disease. It supports lineage- and program-specific analyses; it does not claim global disease equivalence.

## Repository scope

Included:

- `Code/`: 152 Python, R, PowerShell and JavaScript analysis scripts, plus four shared configuration modules, organized as Stage00–Stage16 plus human-subtype, matched-background and figure-generation extensions.
- `Environments/`: stage-specific environment records retained from the analysis. They are not presented as one universal environment.
- `MethodsCodeMapping.csv`: Methods-to-code, input, output, environment and display-item mapping.
- `FigureSourceMapping.csv`: figure-panel plotting and analysis provenance.
- `ReproductionGuide.md`: required inputs, execution order, expected outputs and verification limits.

Not included:

- the manuscript, internal audits, review drafts, logs, backups or invalidated runs;
- raw or complete expression matrices, H5AD/loom objects, pseudobulk result collections, model weights or full analysis outputs;
- journal Source Data files or frozen figure/table data. The public Source Data v1.1.0 archive is distributed separately at <https://doi.org/10.5281/zenodo.24678871>.

## Public datasets

The workflow uses public repository inputs, including:

- canine CIE: GEO `GSE254005`;
- human Crohn disease: GEO `GSE266616`;
- healthy anatomical-region evidence: GEO `GSE185224`;
- coeliac-disease context: GEO `GSE277276`;
- disease-context sensitivity: GEO `GSE190564`.

Download data from the authoritative repositories. Do not substitute normalized expression where a script requires raw counts, and preserve downloaded raw data read-only.

## Configuration

Set `CANINE_CIE_PROJECT_ROOT` to a writable analysis root containing the expected input layout before running scripts. The variable replaces the original workstation path without changing analysis algorithms.

Optional script-specific settings are:

- `CANINE_CIE_QA_ROOT`: output directory for the Phase 7 workbook visual QA artifacts;
- `CANINE_CIE_PHASE10_REVALIDATION`: optional cached Phase 9 revalidation CSV;
- `CANINE_CIE_PYTHON`: Python executable used by the PowerShell transfer wrapper.

Example in PowerShell:

```powershell
$env:CANINE_CIE_PROJECT_ROOT = 'D:\path\to\analysis-root'
```

The code expects the historical analysis-root layout described by script inputs and `MethodsCodeMapping.csv`; cloning this repository alone does not provide the scientific inputs.

## Figure 1 V3 workflow (v1.1.0)

Version `v1.1.0` adds the final Figure 1 V3 workflow under `Code/FigureGeneration/Figure1V3/`. The public workflow separates two reproducibility levels:

- Level 1 redraws Figure 1 from the archived, frozen species-specific coordinate tables and recovered-cell composition data. It does not recalculate either embedding.
- Level 2 documents extraction of the frozen canine `X_umap` and the fixed-seed human visualization-only UMAP from the original annotated H5AD inputs. Large H5AD files and figure Source Data are not redistributed in this code repository.

Configure `FIGURE1_SOURCE_DATA_DIR` and optionally `FIGURE1_OUTPUT_DIR` before running the Level 1 plotting script. See [`Code/FigureGeneration/Figure1V3/README.md`](Code/FigureGeneration/Figure1V3/README.md). The canine and human UMAPs are independent embedding spaces, and the donor/participant composition panel is descriptive rather than an inferential abundance test.

## Supplementary Figure 4 workflow (v1.1.1)

Version `v1.1.1` adds a standalone generator for Supplementary Figure 4:

[`Code/FigureGeneration/build_supplementary_figure4_corrected.py`](Code/FigureGeneration/build_supplementary_figure4_corrected.py)

The generator reads the five final tables from Source Data v1.1.0, verifies their SHA-256 digests and scientific structure, and exports editable SVG, vector PDF, PNG and LZW-compressed 300-dpi TIFF. It validates all 38 human Ileum Goblet omission estimates, the unchanged CD103-positive CD4 sensitivity series, the corrected broad-myeloid cohort-selection estimates and the final macrophage BH values before plotting. Historical Phase24 subtype tables are rejected by the hash gate and must not be used for the formal figure.

See [`Code/FigureGeneration/README_SupplementaryFigure4.md`](Code/FigureGeneration/README_SupplementaryFigure4.md) for cross-platform commands. This patch changes plotting reproducibility and provenance documentation only; it does not modify the statistical analyses or final numerical Source Data.

## Reproduction order

Follow [ReproductionGuide.md](ReproductionGuide.md). In summary: obtain the public inputs, select the stage-specific environment, configure the project root, then run Stage01–Stage16 in order. Stage00 is a documented preflight checkpoint, not a packaged executable. Run the human-subtype and matched-background extensions only where the mapping requires them, and generate figures only from authorized frozen source data.

## Verification scope

The release process performs static, low-cost checks only: Python compilation, R parsing when a compatible R executable is available, PowerShell/JavaScript syntax checks, environment-file parsing, mapping-path checks, secret scanning and Git inclusion checks. It does not rerun the full single-cell workflow, recompute the 25 frozen programs, retrain models or regenerate frozen statistics. For v1.1.0, the four Figure 1 V3 Python scripts were syntax-checked without rerunning UMAP or any biological analysis. For v1.1.1, Supplementary Figure 4 is independently redrawn from the archived Source Data after strict file-hash and numerical checks; pseudobulk, edgeR, ranking and enrichment are not rerun.

`PASS` values in the mapping and environment records describe the pre-existing project provenance checks named in those files. They do not mean that all 152 scripts were rerun in one environment for this repository release. Missing data, archived environments, GPU requirements and external services remain `NOT VERIFIED` unless explicitly tested.

## Scientific boundaries

- Donor, not cell, is the biological replicate.
- Canine biological replication is limited to 3 healthy and 4 CIE donors.
- Dog samples are primarily duodenum; the main human Crohn reference is terminal ileum.
- singIST human reference models were weak, and SATURN T-cell alignment was seed/representation sensitive.
- Myeloid correspondence can reflect generic mucosal inflammation rather than Crohn specificity.
- TNF is a translational benchmark, not a newly established canine CIE therapy.

## License and release status

The project-owned code in this repository is released under the [MIT License](LICENSE), copyright 2026 Baojie Wu. This license applies only to code and documentation that the project has the right to license. Third-party software dependencies, referenced repositories and external resources remain subject to their own licenses and terms.

Source Data and other research datasets are archived or distributed separately and are not licensed by this repository's MIT License. Their reuse is governed by the applicable journal, repository, data-owner and source-dataset terms. The code release does not modify the study conclusions, algorithms, statistical thresholds, random seeds or frozen results.
