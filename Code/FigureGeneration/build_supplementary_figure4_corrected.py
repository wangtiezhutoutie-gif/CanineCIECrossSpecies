#!/usr/bin/env python3
"""Reproduce Supplementary Figure 4 from the final v1.1.0 Source Data.

The script performs strict SHA-256 and scientific-value checks before plotting.
It intentionally refuses historical or modified input tables.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from PIL import Image


EXPECTED_SHA256 = {
    "S3a_canine_goblet_lodo.csv": "A0F73C80872811D911C2D2013A3A940F6C4D24565993D5A8FD864A75A245CD9F",
    "S3b_human_ileum_goblet_lodo.csv": "00572F0D1DD57FA505F4377673D938BB380B4CA5AA82F4B1990D101BDB44EC24",
    "S3b_human_CD103_CD4_lodo.csv": "DE596E181BFCB93766025600E3C49F3D990EB0700A87D355DA17D391B07ACB27",
    "S3c_human_myeloid_cohort_selection.csv": "C16137B2EBC73A228096F655C3410DA1AEA186D0C6FCA228474D275802713A7B",
    "S3d_macrophage_native_species_effects.csv": "B403F1BD637C230C198577614B3E6EE8526756E6C51351EA9DC6D766FAC6E98B",
}

EXPECTED_COLUMNS = {
    "S3a_canine_goblet_lodo.csv": {
        "program", "omitted_donor", "NES", "full_NES", "direction_match_full"
    },
    "S3b_human_ileum_goblet_lodo.csv": {
        "program", "omitted_or_filter", "NES", "full_NES", "direction_match_full"
    },
    "S3b_human_CD103_CD4_lodo.csv": {
        "omitted_participant", "valid_omission", "NES", "primary_NES", "sign_reversal"
    },
    "S3c_human_myeloid_cohort_selection.csv": {
        "program", "scenario", "NES", "direction", "analysis_status"
    },
    "S3d_macrophage_native_species_effects.csv": {
        "program", "species", "NES", "BH_q", "multiple_testing_family"
    },
}

EXPECTED_GOBLET_FULL = {
    "Mitochondrial respiration": 2.29988557168438,
    "Oxidative phosphorylation": 1.66304272051174,
}

EXPECTED_MYELOID = {
    ("Inflammatory response", "A_ORIGINAL_27_PARTICIPANT_BROAD_LINEAGE"): 1.945,
    ("Inflammatory response", "B_RECOVERED_PARTICIPANTS_ALL_BROAD_CELLS"): 2.01616136967632,
    ("Inflammatory response", "C_RECOVERED_PARTICIPANTS_AUTHOR_LABELLED_LINEAGE"): 2.00898699538432,
    ("TNF / NF-kappaB", "A_ORIGINAL_27_PARTICIPANT_BROAD_LINEAGE"): 2.612,
    ("TNF / NF-kappaB", "B_RECOVERED_PARTICIPANTS_ALL_BROAD_CELLS"): 2.31564756169048,
    ("TNF / NF-kappaB", "C_RECOVERED_PARTICIPANTS_AUTHOR_LABELLED_LINEAGE"): 2.22681764400156,
    ("TLR4", "A_ORIGINAL_27_PARTICIPANT_BROAD_LINEAGE"): 1.653,
    ("TLR4", "B_RECOVERED_PARTICIPANTS_ALL_BROAD_CELLS"): 1.59748910710586,
    ("TLR4", "C_RECOVERED_PARTICIPANTS_AUTHOR_LABELLED_LINEAGE"): 1.21470055278371,
}

DOG = "#4C566A"
HUMAN = "#A44A3F"
INK = "#20252B"
MID = "#6B7280"
LIGHT = "#D2D6DB"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Reproduce corrected Supplementary Figure 4 from Source Data v1.1.0."
    )
    parser.add_argument(
        "--source-dir",
        type=Path,
        required=True,
        help=(
            "Extracted Source Data root, SourceData directory, or the direct "
            "SupplementaryFigure4 directory."
        ),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory for SVG, PDF, PNG, TIFF and validation JSON outputs.",
    )
    parser.add_argument(
        "--prefix",
        default="Supplementary_Figure4",
        help="Output filename prefix (default: Supplementary_Figure4).",
    )
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def resolve_source_dir(root: Path) -> Path:
    root = root.expanduser().resolve()
    candidates = [
        root,
        root / "SourceData" / "SupplementaryFigures" / "SupplementaryFigure4",
        root / "SupplementaryFigures" / "SupplementaryFigure4",
    ]
    for candidate in candidates:
        if all((candidate / name).is_file() for name in EXPECTED_SHA256):
            return candidate
    searched = "\n  ".join(str(path) for path in candidates)
    raise FileNotFoundError(
        "Could not locate the five Supplementary Figure 4 Source Data files. "
        f"Searched:\n  {searched}"
    )


def load_and_verify(source_dir: Path) -> dict[str, pd.DataFrame]:
    frames: dict[str, pd.DataFrame] = {}
    for name, expected_hash in EXPECTED_SHA256.items():
        path = source_dir / name
        actual_hash = sha256(path)
        if actual_hash != expected_hash:
            raise RuntimeError(
                f"Input integrity failure for {name}: expected SHA-256 "
                f"{expected_hash}, found {actual_hash}. Historical or modified data "
                "must not be used for the formal figure."
            )
        frame = pd.read_csv(path)
        missing = EXPECTED_COLUMNS[name] - set(frame.columns)
        if missing:
            raise RuntimeError(f"Missing required columns in {name}: {sorted(missing)}")
        frames[name] = frame
    return frames


def assert_close(label: str, observed: float, expected: float, atol: float = 1e-12) -> None:
    if not np.isclose(observed, expected, rtol=0, atol=atol):
        raise RuntimeError(f"{label}: expected {expected!r}, found {observed!r}")


def validate_scientific_values(frames: dict[str, pd.DataFrame]) -> dict[str, object]:
    dog = frames["S3a_canine_goblet_lodo.csv"]
    goblet = frames["S3b_human_ileum_goblet_lodo.csv"]
    cd103 = frames["S3b_human_CD103_CD4_lodo.csv"]
    myeloid = frames["S3c_human_myeloid_cohort_selection.csv"]
    macrophage = frames["S3d_macrophage_native_species_effects.csv"]

    if len(dog) != 8:
        raise RuntimeError(f"Expected 8 canine Goblet omission rows, found {len(dog)}")

    goblet_rows: list[dict[str, object]] = []
    for program, expected_full in EXPECTED_GOBLET_FULL.items():
        subset = goblet.loc[goblet["program"] == program].copy()
        if len(subset) != 19:
            raise RuntimeError(f"Expected 19 valid omissions for {program}, found {len(subset)}")
        if subset["omitted_or_filter"].nunique() != 19:
            raise RuntimeError(f"Participant identifiers are not unique for {program}")
        full_values = subset["full_NES"].astype(float).drop_duplicates().to_numpy()
        if len(full_values) != 1:
            raise RuntimeError(f"Multiple full-cohort NES values found for {program}")
        assert_close(f"{program} full-cohort NES", float(full_values[0]), expected_full)
        if not (subset["NES"].astype(float) > 0).all():
            raise RuntimeError(f"A corrected Goblet omission is not positive for {program}")
        if not subset["direction_match_full"].astype(str).str.upper().eq("YES").all():
            raise RuntimeError(f"A Goblet omission does not match the full-cohort direction for {program}")
        for row in subset.sort_values("omitted_or_filter").itertuples(index=False):
            goblet_rows.append(
                {
                    "program": program,
                    "omitted_participant": str(row.omitted_or_filter),
                    "NES": float(row.NES),
                    "full_NES": float(row.full_NES),
                }
            )

    valid_cd103 = cd103.loc[cd103["valid_omission"].astype(str).str.upper() == "YES"].copy()
    if len(valid_cd103) != 14 or valid_cd103["omitted_participant"].nunique() != 14:
        raise RuntimeError("Expected 14 unique valid CD103-positive CD4 omissions")
    primary_values = valid_cd103["primary_NES"].astype(float).drop_duplicates().to_numpy()
    if len(primary_values) != 1:
        raise RuntimeError("Multiple CD103-positive CD4 full-cohort NES values found")
    assert_close("CD103-positive CD4 full-cohort NES", float(primary_values[0]), 1.46652782760121)
    ha49 = valid_cd103.loc[valid_cd103["omitted_participant"] == "HA49", "NES"]
    if len(ha49) != 1:
        raise RuntimeError("Expected exactly one valid HA49 omission")
    assert_close("CD103-positive CD4 HA49 omission NES", float(ha49.iloc[0]), -0.673262522778284)

    observed_myeloid = {
        (str(row.program), str(row.scenario)): float(row.NES)
        for row in myeloid.itertuples(index=False)
    }
    if set(observed_myeloid) != set(EXPECTED_MYELOID):
        raise RuntimeError("Unexpected program/scenario keys in broad-myeloid sensitivity table")
    for key, expected in EXPECTED_MYELOID.items():
        assert_close(f"Myeloid {key}", observed_myeloid[key], expected)

    human_macrophage = macrophage.loc[macrophage["species"] == "Human"].copy()
    if len(human_macrophage) != 3:
        raise RuntimeError("Expected three human macrophage program rows")
    if not np.allclose(
        human_macrophage["BH_q"].astype(float).to_numpy(),
        np.repeat(0.675182481751825, 3),
        rtol=0,
        atol=1e-12,
    ):
        raise RuntimeError("The three human macrophage BH q values are not the final HM3 values")

    return {
        "input_sha256": EXPECTED_SHA256,
        "goblet_omissions": goblet_rows,
        "goblet_omission_count": len(goblet_rows),
        "goblet_positive_count": sum(row["NES"] > 0 for row in goblet_rows),
        "cd103_valid_omission_count": len(valid_cd103),
        "cd103_full_NES": float(primary_values[0]),
        "cd103_HA49_NES": float(ha49.iloc[0]),
        "myeloid_NES": {f"{key[0]} | {key[1]}": value for key, value in observed_myeloid.items()},
        "human_macrophage_BH_q": human_macrophage[
            ["program", "NES", "BH_q"]
        ].to_dict(orient="records"),
    }


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.labelsize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.linewidth": 0.7,
            "axes.edgecolor": INK,
            "text.color": INK,
        }
    )


def tidy(axis: plt.Axes, grid: bool = False) -> None:
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    if grid:
        axis.grid(axis="x", color=LIGHT, linewidth=0.55, alpha=0.75, zorder=0)


def panel_label(axis: plt.Axes, label: str) -> None:
    axis.text(
        -0.13, 1.08, label, transform=axis.transAxes, fontsize=11,
        fontweight="bold", va="top"
    )


def display_label(value: str) -> str:
    return (
        str(value)
        .replace("TNF / NF-kappaB", "TNF / NF-κB")
        .replace("TNF / NF-kB", "TNF / NF-κB")
    )


def build_figure(frames: dict[str, pd.DataFrame], output_dir: Path, prefix: str) -> dict[str, str]:
    configure_style()
    dog_goblet = frames["S3a_canine_goblet_lodo.csv"]
    human_goblet = frames["S3b_human_ileum_goblet_lodo.csv"]
    human_cd103 = frames["S3b_human_CD103_CD4_lodo.csv"]
    human_myeloid = frames["S3c_human_myeloid_cohort_selection.csv"]
    macrophage = frames["S3d_macrophage_native_species_effects.csv"]

    figure, axes = plt.subplots(
        2, 2, figsize=(7.2, 6.6), gridspec_kw={"hspace": 0.56, "wspace": 0.60}
    )

    axis = axes[0, 0]
    panel_label(axis, "a")
    program_colors = {
        "Mitochondrial respiration": "#1f77b4",
        "Oxidative phosphorylation": "#ff7f0e",
    }
    for program, subset in dog_goblet.groupby("program"):
        x_values = np.arange(len(subset))
        color = program_colors[program]
        axis.scatter(x_values, subset["NES"], s=34, color=color, zorder=3)
        axis.axhline(float(subset["full_NES"].iloc[0]), color=color, linestyle="--", linewidth=0.9)
    handles = [
        mpl.lines.Line2D([0], [0], marker="o", linewidth=0,
                         color=program_colors["Mitochondrial respiration"],
                         label="Mito. respiration omissions"),
        mpl.lines.Line2D([0], [0], marker="o", linewidth=0,
                         color=program_colors["Oxidative phosphorylation"],
                         label="OXPHOS omissions"),
        mpl.lines.Line2D([0], [0], color=MID, linestyle="--", linewidth=0.9,
                         label="Full-cohort estimate"),
    ]
    axis.axhline(0, color=INK, linewidth=0.7)
    axis.set_xticks(range(4), ["CIE 2", "CIE 3", "CIE 4", "CIE 6"])
    axis.set_ylabel("NES after omission")
    axis.set_title("Canine Goblet LODO", loc="left", fontweight="bold")
    tidy(axis)
    axis.legend(handles=handles, frameon=False, fontsize=6.2, loc="center right")

    axis = axes[0, 1]
    panel_label(axis, "b")
    series = []
    for program, subset in human_goblet.groupby("program"):
        label = "Goblet / " + program.replace(
            "Mitochondrial respiration", "Mito. respiration"
        ).replace("Oxidative phosphorylation", "OXPHOS")
        series.append((label, subset["omitted_or_filter"], subset["NES"], float(subset["full_NES"].iloc[0])))
    series.append((
        "CD103+ CD4 / Respiration", human_cd103["omitted_participant"],
        human_cd103["NES"], float(human_cd103["primary_NES"].iloc[0])
    ))
    for index, (_label, identifiers, values, full_value) in enumerate(series):
        axis.scatter(values, np.full(len(values), index), s=17,
                     color=["#0072B2", "#56B4E9", "#D55E00"][index], alpha=0.72)
        axis.plot([full_value, full_value], [index - 0.28, index + 0.28], color=INK, linewidth=1.5)
        if index == 2 and "HA49" in list(identifiers):
            ha49_index = list(identifiers).index("HA49")
            axis.annotate("HA49", (float(values.iloc[ha49_index]), index), xytext=(5, 5),
                          textcoords="offset points", fontsize=6.5)
    axis.axvline(0, color=INK, linewidth=0.7)
    axis.set_yticks(range(len(series)), [display_label(item[0]) for item in series])
    axis.set_xlabel("NES after participant omission")
    axis.set_title("Human subtype leave-one-participant-out", loc="left", fontweight="bold")
    tidy(axis, True)
    axis.legend(
        handles=[
            mpl.lines.Line2D([0], [0], marker="o", linewidth=0, color=MID, label="Valid omission"),
            mpl.lines.Line2D([0], [0], marker="|", linewidth=0, color=INK, markersize=11,
                             markeredgewidth=1.5, label="Full-cohort estimate"),
        ],
        frameon=False, fontsize=6.2, loc="lower left", bbox_to_anchor=(0, -0.28), ncol=2,
    )

    axis = axes[1, 0]
    panel_label(axis, "c")
    scenarios = [
        "A_ORIGINAL_27_PARTICIPANT_BROAD_LINEAGE",
        "B_RECOVERED_PARTICIPANTS_ALL_BROAD_CELLS",
        "C_RECOVERED_PARTICIPANTS_AUTHOR_LABELLED_LINEAGE",
    ]
    scenario_labels = [
        "Original 27 / all broad myeloid",
        "Recovered 19 / all broad myeloid",
        "Recovered 19 / author-labelled myeloid",
    ]
    programs = list(dict.fromkeys(human_myeloid["program"]))
    y_base = np.arange(len(programs))
    for index, scenario in enumerate(scenarios):
        subset = human_myeloid.loc[human_myeloid["scenario"] == scenario].set_index("program").reindex(programs)
        axis.scatter(subset["NES"], y_base + [-0.22, 0, 0.22][index], s=30,
                     marker=["o", "s", "D"][index], color=[DOG, "#9E6A5B", HUMAN][index],
                     label=scenario_labels[index])
    axis.axvline(0, color=INK, linewidth=0.7)
    axis.set_yticks(y_base, [display_label(value) for value in programs])
    axis.invert_yaxis()
    axis.set_xlabel("NES")
    axis.set_title("Human broad-myeloid cohort-selection sensitivity", loc="left", fontweight="bold")
    tidy(axis, True)
    axis.legend(frameon=False, fontsize=6.2, loc="lower left", bbox_to_anchor=(0, -0.38))

    axis = axes[1, 1]
    panel_label(axis, "d")
    programs = list(dict.fromkeys(macrophage["program"]))
    x_values = np.arange(len(programs))
    for species, subset in macrophage.groupby("species", sort=False):
        ordered = subset.set_index("program").reindex(programs)
        axis.scatter(x_values + (-0.12 if species == "Dog" else 0.12), ordered["NES"], s=42,
                     marker="o" if species == "Dog" else "s",
                     color=DOG if species == "Dog" else HUMAN, label=species, zorder=3)
    axis.axhline(0, color=INK, linewidth=0.7)
    axis.set_xticks(x_values, [display_label(value) for value in programs], rotation=25, ha="right")
    axis.set_ylabel("Native-species NES")
    axis.set_title("Species-native macrophage NES", loc="left", fontweight="bold")
    tidy(axis)
    axis.legend(frameon=False, ncol=2)

    figure.suptitle(
        "Donor robustness and participant-selection sensitivity of subtype-resolved disease programs",
        x=0.02, y=0.995, ha="left", fontsize=11, fontweight="bold",
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {suffix: output_dir / f"{prefix}.{suffix}" for suffix in ("svg", "pdf", "png", "tiff")}
    figure.savefig(paths["svg"], bbox_inches="tight", facecolor="white")
    figure.savefig(paths["pdf"], bbox_inches="tight", facecolor="white")
    figure.savefig(paths["png"], dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(figure)

    with Image.open(paths["png"]) as raster:
        rgb = np.asarray(raster.convert("RGB"))
    tifffile.imwrite(
        paths["tiff"],
        rgb,
        compression="lzw",
        resolution=(300, 300),
        resolutionunit="INCH",
        photometric="rgb",
    )

    with Image.open(paths["tiff"]) as tiff:
        if tiff.format != "TIFF" or tuple(round(value) for value in tiff.info.get("dpi", (0, 0))) != (300, 300):
            raise RuntimeError("TIFF export is not a valid 300-dpi TIFF")
        if int(tiff.tag_v2.get(259, 0)) != 5:
            raise RuntimeError("TIFF export is not LZW compressed")

    return {suffix: str(path.resolve()) for suffix, path in paths.items()}


def main() -> int:
    args = parse_args()
    try:
        source_dir = resolve_source_dir(args.source_dir)
        frames = load_and_verify(source_dir)
        validation = validate_scientific_values(frames)
        outputs = build_figure(frames, args.output_dir.expanduser().resolve(), args.prefix)
        validation.update({
            "status": "PASS",
            "source_dir": str(source_dir),
            "outputs": outputs,
            "output_sha256": {suffix: sha256(Path(path)) for suffix, path in outputs.items()},
        })
        validation_path = args.output_dir.expanduser().resolve() / f"{args.prefix}_validation.json"
        validation_path.write_text(json.dumps(validation, indent=2, ensure_ascii=False), encoding="utf-8")
        print(json.dumps({"status": "PASS", "validation_report": str(validation_path), "outputs": outputs}, indent=2))
        return 0
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
