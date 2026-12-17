#!/usr/bin/env python3
"""Signature gene overlap analysis by cellName from Yao addendum marker database."""

from __future__ import annotations

import io
import itertools
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
XLSX_PATH = SCRIPT_DIR / "Yao_et_al_mouse_format_addendum.xlsx"
SHEET_NAME = "subsclass_immune_merged_v1"
OUTPUT_DIR = SCRIPT_DIR / "output" / "signature_overlap"


def parse_genes(value: object) -> list[str]:
    """Parse comma-separated geneSymbolmore1 values (matches R pipeline conventions)."""
    if pd.isna(value):
        return []
    text = str(value).replace("///", ",").replace(" ", "")
    return [gene for gene in text.split(",") if gene]


def load_marker_df() -> pd.DataFrame:
    """Load marker sheet, falling back to R readxl when openpyxl is unavailable."""
    try:
        return pd.read_excel(XLSX_PATH, sheet_name=SHEET_NAME)
    except ImportError:
        r_script = f"""
        suppressPackageStartupMessages(library(readxl))
        df <- read_excel("{XLSX_PATH}", sheet="{SHEET_NAME}")
        write.table(df, stdout(), sep="\\t", quote=FALSE, row.names=FALSE)
        """
        result = subprocess.run(
            ["Rscript", "-e", r_script],
            capture_output=True,
            text=True,
            check=True,
        )
        return pd.read_csv(io.StringIO(result.stdout), sep="\t")


def load_gene_sets() -> dict[str, set[str]]:
    """Aggregate primary marker genes into one set per cellName."""
    df = load_marker_df()
    tmp = df[["cellName", "geneSymbolmore1"]].copy()
    tmp["gene"] = tmp["geneSymbolmore1"].apply(parse_genes)
    tmp = tmp.explode("gene")
    tmp = tmp[tmp["gene"].notna() & (tmp["gene"] != "")]
    return {
        cell_name: set(group["gene"].unique())
        for cell_name, group in tmp.groupby("cellName")
    }


def compute_unique_genes(gene_sets: dict[str, set[str]]) -> dict[str, set[str]]:
    """Return genes that appear in exactly one cellName."""
    gene_to_classes: dict[str, set[str]] = {}
    for cell_name, genes in gene_sets.items():
        for gene in genes:
            gene_to_classes.setdefault(gene, set()).add(cell_name)
    return {
        cell_name: {gene for gene in genes if len(gene_to_classes[gene]) == 1}
        for cell_name, genes in gene_sets.items()
    }


def compute_shared_genes(gene_sets: dict[str, set[str]]) -> dict[str, set[str]]:
    """Return genes shared with at least one other cellName."""
    unique_genes = compute_unique_genes(gene_sets)
    return {
        cell_name: genes - unique_genes[cell_name]
        for cell_name, genes in gene_sets.items()
    }


def compute_pairwise_stats(gene_sets: dict[str, set[str]]) -> pd.DataFrame:
    """Compute pairwise intersection statistics for all cellName pairs."""
    classes = sorted(gene_sets)
    rows = []
    for class_a, class_b in itertools.combinations(classes, 2):
        set_a = gene_sets[class_a]
        set_b = gene_sets[class_b]
        intersection = set_a & set_b
        union = set_a | set_b
        rows.append(
            {
                "cellName_A": class_a,
                "cellName_B": class_b,
                "n_intersect": len(intersection),
                "n_A_only": len(set_a - set_b),
                "n_B_only": len(set_b - set_a),
                "n_union": len(union),
                "jaccard": len(intersection) / len(union) if union else 0.0,
                "intersection_genes": ",".join(sorted(intersection)),
            }
        )
    return pd.DataFrame(rows)


def build_intersection_matrix(gene_sets: dict[str, set[str]]) -> pd.DataFrame:
    """Build symmetric pairwise intersection count matrix."""
    classes = sorted(gene_sets)
    matrix = pd.DataFrame(0, index=classes, columns=classes, dtype=int)
    for class_a in classes:
        for class_b in classes:
            matrix.loc[class_a, class_b] = len(gene_sets[class_a] & gene_sets[class_b])
    return matrix


def export_tables(
    gene_sets: dict[str, set[str]],
    unique_genes: dict[str, set[str]],
    pairwise_stats: pd.DataFrame,
    output_dir: Path,
) -> None:
    """Write TSV summary tables."""
    output_dir.mkdir(parents=True, exist_ok=True)

    gene_sets_df = pd.DataFrame(
        {
            "cellName": sorted(gene_sets),
            "n_genes": [len(gene_sets[name]) for name in sorted(gene_sets)],
            "genes": [",".join(sorted(gene_sets[name])) for name in sorted(gene_sets)],
        }
    )
    gene_sets_df.to_csv(output_dir / "gene_sets_by_cellName.tsv", sep="\t", index=False)

    long_rows = [
        {"cellName": cell_name, "gene": gene}
        for cell_name in sorted(gene_sets)
        for gene in sorted(gene_sets[cell_name])
    ]
    pd.DataFrame(long_rows).to_csv(
        output_dir / "signature_genes_by_cellName.csv", index=False
    )
    gene_sets_df.to_csv(
        output_dir / "signature_genes_by_cellName_wide.csv", index=False
    )

    unique_rows = []
    for cell_name in sorted(unique_genes):
        genes = sorted(unique_genes[cell_name])
        unique_rows.append(
            {
                "cellName": cell_name,
                "n_unique_genes": len(genes),
                "unique_genes": ",".join(genes),
            }
        )
    pd.DataFrame(unique_rows).to_csv(
        output_dir / "unique_genes_by_cellName.tsv", sep="\t", index=False
    )

    unique_long_rows = [
        {"cellName": cell_name, "gene": gene}
        for cell_name in sorted(unique_genes)
        for gene in sorted(unique_genes[cell_name])
    ]
    pd.DataFrame(unique_long_rows).to_csv(
        output_dir / "unique_genes.csv", index=False
    )

    pairwise_stats.to_csv(output_dir / "pairwise_intersections.tsv", sep="\t", index=False)

    pairwise_stats[["cellName_A", "cellName_B", "intersection_genes"]].to_csv(
        output_dir / "pairwise_intersection_genes.tsv", sep="\t", index=False
    )

    pairwise_long_rows = []
    for _, row in pairwise_stats.iterrows():
        genes = [gene for gene in row["intersection_genes"].split(",") if gene]
        for gene in genes:
            pairwise_long_rows.append(
                {
                    "cellName_A": row["cellName_A"],
                    "cellName_B": row["cellName_B"],
                    "gene": gene,
                }
            )
    pd.DataFrame(pairwise_long_rows).to_csv(
        output_dir / "pairwise_intersection_genes.csv", index=False
    )


def filter_gene_string(
    cell_name: str,
    gene_string: object,
    unique_genes: dict[str, set[str]],
    allow_empty: bool = False,
) -> str | None:
    """Keep only genes unique to the given cellName."""
    allowed = unique_genes.get(cell_name, set())
    kept = [gene for gene in parse_genes(gene_string) if gene in allowed]
    if not kept:
        return "" if allow_empty else None
    return ",".join(kept)


def filter_subclass_table(
    output_dir: Path,
    unique_genes: dict[str, set[str]],
) -> None:
    """Filter subclass TSV to unique genes per cellName, dropping empty rows."""
    input_path = output_dir / "subclass_immune_merged_v1.tsv"
    if not input_path.exists():
        return

    gene_columns = [
        "geneSymbolmore1",
        "subclass.markers.combo",
        "subclass.tf.markers.combo",
    ]
    df = pd.read_csv(input_path, sep="\t")
    for column in gene_columns:
        if column not in df.columns:
            continue
        df[column] = df.apply(
            lambda row, col=column: filter_gene_string(
                row["cellName"],
                row[col],
                unique_genes,
                allow_empty=col != "geneSymbolmore1",
            ),
            axis=1,
        )
    df = df[df["geneSymbolmore1"].notna() & (df["geneSymbolmore1"] != "")]
    df.to_csv(
        output_dir / "subclass_immune_merged_v1_unique_only.tsv", sep="\t", index=False
    )


def plot_intersection_heatmap(matrix: pd.DataFrame, output_dir: Path) -> None:
    """Plot pairwise intersection heatmap."""
    fig, ax = plt.subplots(figsize=(10, 8))
    sns.heatmap(
        matrix,
        annot=True,
        fmt="d",
        cmap="YlOrRd",
        linewidths=0.5,
        cbar_kws={"label": "Shared genes"},
        ax=ax,
    )
    ax.set_title("Pairwise signature gene intersections by cellName")
    ax.set_xlabel("cellName")
    ax.set_ylabel("cellName")
    fig.tight_layout()
    fig.savefig(output_dir / "pairwise_intersection_heatmap.png", dpi=200)
    plt.close(fig)


def plot_unique_vs_shared(
    gene_sets: dict[str, set[str]],
    unique_genes: dict[str, set[str]],
    output_dir: Path,
) -> None:
    """Plot unique vs shared gene counts per cellName."""
    shared_genes = compute_shared_genes(gene_sets)
    classes = sorted(gene_sets, key=lambda name: len(gene_sets[name]), reverse=True)
    unique_counts = [len(unique_genes[name]) for name in classes]
    shared_counts = [len(shared_genes[name]) for name in classes]

    x = np.arange(len(classes))
    width = 0.6
    fig, ax = plt.subplots(figsize=(11, 6))
    ax.bar(x, unique_counts, width, label="Unique", color="#4C78A8")
    ax.bar(x, shared_counts, width, bottom=unique_counts, label="Shared", color="#F58518")
    ax.set_xticks(x)
    ax.set_xticklabels(classes, rotation=45, ha="right")
    ax.set_ylabel("Gene count")
    ax.set_title("Unique vs shared primary marker genes by cellName")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "unique_vs_shared_bars.png", dpi=200)
    plt.close(fig)


def compute_upset_counts(gene_sets: dict[str, set[str]], min_size: int = 1) -> pd.Series:
    """Count genes by exact membership pattern across cellName sets."""
    classes = sorted(gene_sets)
    pattern_counts: dict[tuple[bool, ...], int] = {}
    all_genes = set().union(*gene_sets.values())
    for gene in all_genes:
        pattern = tuple(gene in gene_sets[class_name] for class_name in classes)
        pattern_counts[pattern] = pattern_counts.get(pattern, 0) + 1
    filtered = {pattern: count for pattern, count in pattern_counts.items() if count >= min_size}
    index = pd.MultiIndex.from_arrays(
        list(zip(*filtered.keys(), strict=False)),
        names=classes,
    )
    return pd.Series(list(filtered.values()), index=index).sort_values(ascending=False)


def plot_upset(gene_sets: dict[str, set[str]], output_dir: Path) -> None:
    """Plot UpSet intersection sizes across cellName classes."""
    try:
        from upsetplot import UpSet, from_contents

        upset_data = from_contents({name: sorted(genes) for name, genes in gene_sets.items()})
        fig = plt.figure(figsize=(14, 7))
        upset = UpSet(upset_data, subset_size="count", show_counts=True, sort_by="degree")
        upset.plot(fig=fig)
        fig.suptitle("Primary marker gene intersections across cellName classes", y=1.02)
        fig.savefig(output_dir / "upset_plot.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        return
    except ImportError:
        pass

    upset_data = compute_upset_counts(gene_sets)
    classes = sorted(gene_sets)
    top_patterns = upset_data.head(20)

    fig, (ax_matrix, ax_bars) = plt.subplots(
        2,
        1,
        figsize=(14, 8),
        gridspec_kw={"height_ratios": [1, 2.5]},
    )

    x = np.arange(len(top_patterns))
    ax_bars.bar(x, top_patterns.values, color="#72B7B2")
    ax_bars.set_xticks(x)
    ax_bars.set_xticklabels([f"pattern_{idx + 1}" for idx in x], rotation=0)
    ax_bars.set_ylabel("Gene count")
    ax_bars.set_title("Top intersection patterns (UpSet-style fallback)")

    matrix = np.zeros((len(classes), len(top_patterns)), dtype=int)
    for idx, pattern in enumerate(top_patterns.index):
        matrix[:, idx] = [int(value) for value in pattern]
    ax_matrix.imshow(matrix, aspect="auto", cmap="Greys", vmin=0, vmax=1)
    ax_matrix.set_yticks(np.arange(len(classes)))
    ax_matrix.set_yticklabels(classes)
    ax_matrix.set_xticks(x)
    ax_matrix.set_xticklabels([])
    ax_matrix.set_title("Membership matrix")

    fig.suptitle("Primary marker gene intersections across cellName classes", y=1.02)
    fig.tight_layout()
    fig.savefig(output_dir / "upset_plot.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    gene_sets = load_gene_sets()
    unique_genes = compute_unique_genes(gene_sets)
    pairwise_stats = compute_pairwise_stats(gene_sets)
    intersection_matrix = build_intersection_matrix(gene_sets)

    export_tables(gene_sets, unique_genes, pairwise_stats, OUTPUT_DIR)
    filter_subclass_table(OUTPUT_DIR, unique_genes)
    plot_intersection_heatmap(intersection_matrix, OUTPUT_DIR)
    plot_unique_vs_shared(gene_sets, unique_genes, OUTPUT_DIR)
    plot_upset(gene_sets, OUTPUT_DIR)

    print(f"Wrote outputs to {OUTPUT_DIR}")
    print("\nGene set sizes:")
    for cell_name in sorted(gene_sets):
        print(
            f"  {cell_name}: total={len(gene_sets[cell_name])}, "
            f"unique={len(unique_genes[cell_name])}"
        )


if __name__ == "__main__":
    main()
