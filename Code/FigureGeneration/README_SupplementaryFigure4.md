# Supplementary Figure 4 reproduction

Version 1.1.1 adds a standalone, portable generator for the final corrected Supplementary Figure 4.
It redraws the four panels from the archived numerical Source Data; it does not rerun pseudobulk,
edgeR, gene ranking or enrichment analysis.

## Input

Download and extract **Source Data v1.1.0** from:

<https://doi.org/10.5281/zenodo.24678871>

The archive SHA-256 is:

```text
6f766dc32c169379363eb13006a9076468efc686d910410e362227bab170a978
```

The generator accepts any of these as `--source-dir`:

- the directory containing the extracted `SourceData/` folder;
- the extracted `SourceData/` folder itself;
- the direct `SourceData/SupplementaryFigures/SupplementaryFigure4/` folder.

It requires the five archived CSV files for Supplementary Figure 4 and verifies their SHA-256
digests before reading them. A missing, modified or historical input causes a non-zero exit without
producing a formal figure.

## Environment

Python 3.10 or later is recommended. Install the small plotting environment with:

```bash
python -m venv .venv-figure4
# Linux/macOS
source .venv-figure4/bin/activate
# Windows PowerShell: .venv-figure4\Scripts\Activate.ps1
python -m pip install -r Code/FigureGeneration/requirements-supplementary-figure4.txt
```

## Run

```bash
python Code/FigureGeneration/build_supplementary_figure4_corrected.py \
  --source-dir /path/to/extracted/source-data \
  --output-dir /path/to/figure4-output
```

Windows PowerShell example:

```powershell
python Code/FigureGeneration/build_supplementary_figure4_corrected.py `
  --source-dir 'D:\path\to\extracted-source-data' `
  --output-dir 'D:\path\to\figure4-output'
```

The output directory receives editable SVG, vector PDF, 300-dpi PNG, LZW-compressed 300-dpi TIFF,
and a JSON validation record containing the input hashes and all 38 human Goblet omission estimates.
The TIFF encoder uses `tifffile` with `imagecodecs` so LZW compression is portable across supported
operating systems.

## Scientific scope

- Human Ileum Goblet estimates use the corrected full-index Phase30/31 source tables.
- Both Goblet programs contain 19 valid leave-one-participant-out estimates, all positive.
- The CD103-positive CD4 sensitivity series is retained unchanged.
- Recovered-19 broad-myeloid effects use the corrected positive estimates; the former negative
  reversal came from the historical indexing-defective workflow and is not an authorised input.
- Human macrophage BH q values are the final three-test HM3 values.

The script can produce non-scientific pixel differences when the requested Arial font is unavailable;
the numerical coordinates, panel contents and validation record remain fixed.
