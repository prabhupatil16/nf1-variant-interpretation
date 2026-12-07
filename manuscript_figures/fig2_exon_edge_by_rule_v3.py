#!/usr/bin/env python3
"""Figure 2. Exon-edge splicing defects caught, by rule.

Every count in the figure is read from:
  data/secondary_calibration_20261206/splice_codes_per_variant.csv
  (rows with position = exon_edge and truth = changed)
and, for the Evans + AGEZ set only, from:
  data/two_of_three/two_of_three_scored.csv
  (keep rows whose name has status "fresh").

Percentages and exact (Clopper-Pearson) 95% intervals are computed from
those counts for plotting. No other analysis is run. The only hardcoded
numbers are the required check values; if those do not match the files
exactly, no figure is written.

Pangolin uses scored rows (a numeric pangolin value) as the denominator.
v3 presentation only (numbers unchanged from v1): no title or
"Total n = 170" inside the image; third x-axis group labelled
"Unseen ClinVar (clinical classification)"; legend key
"ClinGen panel PP3"; Pangolin denominator footnote kept; empty
bottom band removed; tight bounding box.

Outputs (300 dpi PNG and vector PDF) are written beside this script, or
to --outdir:
  fig2_exon_edge_by_rule_v3.png
  fig2_exon_edge_by_rule_v3.pdf
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import beta


STUDY_ROOT = Path(__file__).resolve().parents[1]  # repository root
SPLICE_REL = Path("data/secondary_calibration_20261206/splice_codes_per_variant.csv")
FRESH_REL = Path("data/two_of_three/two_of_three_scored.csv")

# Required checks from the task brief. Compared to the files; not used as plot data.
CHECKS = {
    "first_test": {
        "n": 37,
        "panel_PP3": 27,
        "spliceai_0.5": 33,
        "pangolin_flagged": 37,
        "pangolin_scored": 37,
    },
    "evans_agez": {
        "n": 44,
        "panel_PP3": 21,
        "spliceai_0.5": 26,
        "pangolin_flagged": 40,
        "pangolin_scored": 42,
    },
    "unseen_clinvar": {
        "n": 89,
        "panel_PP3": 72,
        "spliceai_0.5": 77,
        "pangolin_flagged": 89,
        "pangolin_scored": 89,
    },
}

SET_ORDER = ["first_test", "evans_agez", "unseen_clinvar"]
SET_LABELS = {
    "first_test": "First RNA set",
    "evans_agez": "Evans + AGEZ",
    "unseen_clinvar": "Unseen ClinVar\n(clinical classification)",
}

# Okabe–Ito colour-blind-safe palette (Okabe & Ito, 2008).
# Colours match Figure 3 for the same rules.
BAR_SPECS = [
    ("panel_PP3", "ClinGen panel PP3", "#E69F00"),
    ("spliceai_0.5", "SpliceAI 0.5", "#0072B2"),
    ("pangolin", "Pangolin 0.2", "#D55E00"),
]


def resolve_path(cli_path: str | None, relative: Path, extra: Path | None) -> Path:
    candidates = []
    if cli_path:
        candidates.append(Path(cli_path))
    if extra is not None:
        candidates.append(extra)
    # Script in manuscript/figures/ -> study root is parent.parent.parent
    script_root = Path(__file__).resolve().parent.parent.parent
    candidates.append(script_root / relative)
    candidates.append(STUDY_ROOT / relative)
    for path in candidates:
        if path.is_file():
            return path
    tried = "\n".join(f"  {p}" for p in candidates)
    raise SystemExit(f"not found: {relative}\nTried:\n{tried}")


def is_numeric(value: str) -> bool:
    text = (value or "").strip()
    if text == "":
        return False
    try:
        float(text)
        return True
    except ValueError:
        return False


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact (Clopper-Pearson) two-sided 95% interval for k successes in n trials."""
    if n <= 0:
        raise SystemExit(f"not found: non-positive n for interval ({k}/{n})")
    if k < 0 or k > n:
        raise SystemExit(f"not found: k out of range for interval ({k}/{n})")
    if k == 0:
        lo = 0.0
    else:
        lo = float(beta.ppf(alpha / 2.0, k, n - k + 1))
    if k == n:
        hi = 1.0
    else:
        hi = float(beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def load_fresh_names(path: Path) -> set[str]:
    names: set[str] = set()
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or "name" not in reader.fieldnames or "status" not in reader.fieldnames:
            raise SystemExit(
                f"not found: expected columns 'name' and 'status' in {path}"
            )
        for row in reader:
            if row["status"] == "fresh":
                names.add(row["name"])
    if not names:
        raise SystemExit(f"not found: no status='fresh' rows in {path}")
    return names


def load_sets(splice_path: Path, fresh_names: set[str]) -> dict[str, list[dict[str, str]]]:
    with splice_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {
            "set",
            "name",
            "truth",
            "position",
            "panel_code",
            "spliceai_0.5",
            "pangolin",
        }
        if reader.fieldnames is None or not required.issubset(set(reader.fieldnames)):
            raise SystemExit(
                f"not found: expected columns {sorted(required)} in {splice_path}"
            )
        rows = [
            row
            for row in reader
            if row["position"] == "exon_edge" and row["truth"] == "changed"
        ]

    by_set: dict[str, list[dict[str, str]]] = {key: [] for key in SET_ORDER}
    evans_missing_status: list[str] = []
    for row in rows:
        key = row["set"]
        if key == "evans_agez":
            if row["name"] not in fresh_names:
                # Not an error: non-fresh Evans rows are excluded by design.
                # But names that are absent from the status file are reported.
                continue
        if key in by_set:
            by_set[key].append(row)

    # Names in the Evans exon-edge/changed slice with no status row at all.
    evans_all = [
        row
        for row in rows
        if row["set"] == "evans_agez"
    ]
    status_file_names = fresh_names  # only fresh were loaded; re-check below
    return by_set, evans_all


def evans_name_coverage(evans_all: list[dict[str, str]], fresh_path: Path) -> None:
    """Fail if any Evans + AGEZ exon-edge changed name is absent from the status file."""
    with fresh_path.open(newline="", encoding="utf-8") as handle:
        all_status_names = {row["name"] for row in csv.DictReader(handle)}
    missing = sorted({row["name"] for row in evans_all if row["name"] not in all_status_names})
    if missing:
        raise SystemExit(
            "not found: Evans + AGEZ names absent from two_of_three_scored.csv: "
            + ", ".join(missing)
        )


def count_set(rows: list[dict[str, str]]) -> dict[str, int]:
    scored = [row for row in rows if is_numeric(row["pangolin"])]
    flagged = sum(1 for row in scored if float(row["pangolin"]) >= 0.2)
    return {
        "n": len(rows),
        "panel_PP3": sum(1 for row in rows if row["panel_code"] == "PP3"),
        "spliceai_0.5": sum(1 for row in rows if row["spliceai_0.5"] == "True"),
        "pangolin_flagged": flagged,
        "pangolin_scored": len(scored),
        "pangolin_unscored": len(rows) - len(scored),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--splice-csv", default=None, help="Path to splice_codes_per_variant.csv")
    parser.add_argument("--fresh-csv", default=None, help="Path to two_of_three_scored.csv")
    parser.add_argument(
        "--outdir",
        default=None,
        help="Directory for PNG, PDF and (if different) a copy of the script",
    )
    args = parser.parse_args()

    box_splice = Path("/workspace/nf1-figures/source/splice_codes_per_variant.csv")
    box_fresh = Path("/workspace/nf1-figures/source/two_of_three_scored.csv")

    splice_path = resolve_path(args.splice_csv, SPLICE_REL, box_splice if box_splice.is_file() else None)
    fresh_path = resolve_path(args.fresh_csv, FRESH_REL, box_fresh if box_fresh.is_file() else None)
    outdir = Path(args.outdir).resolve() if args.outdir else Path(__file__).resolve().parent
    outdir.mkdir(parents=True, exist_ok=True)
    png_path = outdir / "fig2_exon_edge_by_rule_v3.png"
    pdf_path = outdir / "fig2_exon_edge_by_rule_v3.pdf"

    fresh_names = load_fresh_names(fresh_path)
    by_set, evans_all = load_sets(splice_path, fresh_names)
    evans_name_coverage(evans_all, fresh_path)

    counts = {key: count_set(by_set[key]) for key in SET_ORDER}

    # CHECK FIRST. On mismatch, write no figure.
    mismatches = []
    for key in SET_ORDER:
        got = counts[key]
        exp = CHECKS[key]
        for field in ("n", "panel_PP3", "spliceai_0.5", "pangolin_flagged", "pangolin_scored"):
            if got[field] != exp[field]:
                mismatches.append(
                    f"{key} {field}: file has {got[field]}, expected {exp[field]}"
                )
    if mismatches:
        print("CHECK FAILED. No figure written. File values:", file=sys.stderr)
        for key in SET_ORDER:
            got = counts[key]
            print(
                f"  {key}: n={got['n']}; panel PP3={got['panel_PP3']}; "
                f"SpliceAI 0.5={got['spliceai_0.5']}; "
                f"Pangolin flagged {got['pangolin_flagged']} of "
                f"{got['pangolin_scored']} scored "
                f"(unscored {got['pangolin_unscored']}, set n {got['n']})",
                file=sys.stderr,
            )
        for line in mismatches:
            print("  " + line, file=sys.stderr)
        return 2

    # Percentages and exact CIs from the file counts (plotting only).
    plot = {}
    report_lines = [
        f"splice_source: {splice_path}",
        f"splice_bytes: {splice_path.stat().st_size}",
        f"fresh_source: {fresh_path}",
        f"fresh_bytes: {fresh_path.stat().st_size}",
        "pangolin_reading: flagged of scored (not scored of set n)",
    ]
    for key in SET_ORDER:
        rec = counts[key]
        bars = {}
        # panel PP3 and SpliceAI 0.5 use the set n as denominator.
        for field, label, k, n in (
            ("panel_PP3", "panel PP3", rec["panel_PP3"], rec["n"]),
            ("spliceai_0.5", "SpliceAI 0.5", rec["spliceai_0.5"], rec["n"]),
            ("pangolin", "Pangolin 0.2", rec["pangolin_flagged"], rec["pangolin_scored"]),
        ):
            if n <= 0:
                raise SystemExit(f"not found: non-positive denominator for {key} {label}")
            lo, hi = clopper_pearson(k, n)
            percent = 100.0 * k / n
            lo_pct = 100.0 * lo
            hi_pct = 100.0 * hi
            if lo_pct > percent or hi_pct < percent:
                raise SystemExit(
                    f"interval does not contain the point estimate for "
                    f"{key} {label}: {k}/{n} percent={percent} CI=[{lo_pct}, {hi_pct}]"
                )
            bars[field] = {
                "k": k,
                "n": n,
                "percent": percent,
                "lo": lo,
                "hi": hi,
                "lo_pct": lo_pct,
                "hi_pct": hi_pct,
            }
            report_lines.append(
                f"count\t{key}\t{label}\t{k}/{n}\tpercent={percent:.6f}\t"
                f"CI=[{lo:.6f}, {hi:.6f}]"
            )
        plot[key] = bars
        report_lines.append(
            f"set_n\t{key}\t{rec['n']}\tpangolin_unscored\t{rec['pangolin_unscored']}"
        )

    total_n = sum(counts[key]["n"] for key in SET_ORDER)
    # v3: total n is not drawn on the figure (manuscript legend).
    report_lines.append(f"total_n\t{total_n}")
    report_lines.append("total_label\tnot drawn")

    evans_unscored = counts["evans_agez"]["pangolin_unscored"]
    ev = plot["evans_agez"]["pangolin"]
    first_p = plot["first_test"]["pangolin"]
    unseen_p = plot["unseen_clinvar"]["pangolin"]
    note = (
        "Pangolin percentages use scored variants as the denominator "
        f"({first_p['k']}/{first_p['n']}, {ev['k']}/{ev['n']}, "
        f"{unseen_p['k']}/{unseen_p['n']}). "
        f"{evans_unscored} of {counts['evans_agez']['n']} Evans + AGEZ "
        "variants had no Pangolin score."
    )
    report_lines.append(f"note\t{note}")

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [
                "Arial",
                "Helvetica",
                "DejaVu Sans",
                "Liberation Sans",
                "sans-serif",
            ],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 9,
            "axes.linewidth": 0.8,
        }
    )

    fig, ax = plt.subplots(figsize=(7.8, 4.8), dpi=300)

    n_groups = len(SET_ORDER)
    n_bars = len(BAR_SPECS)
    group_centers = list(range(n_groups))
    bar_width = 0.22
    offsets = [((i - (n_bars - 1) / 2.0) * (bar_width + 0.03)) for i in range(n_bars)]

    max_hi = 0.0
    for bar_index, (field, display, color) in enumerate(BAR_SPECS):
        xs = [center + offsets[bar_index] for center in group_centers]
        ys = [plot[key][field]["percent"] for key in SET_ORDER]
        lo_err = [
            plot[key][field]["percent"] - plot[key][field]["lo_pct"]
            for key in SET_ORDER
        ]
        hi_err = [
            plot[key][field]["hi_pct"] - plot[key][field]["percent"]
            for key in SET_ORDER
        ]
        ax.bar(
            xs,
            ys,
            width=bar_width,
            color=color,
            edgecolor="black",
            linewidth=0.5,
            label=display,
            zorder=3,
        )
        ax.errorbar(
            xs,
            ys,
            yerr=[lo_err, hi_err],
            fmt="none",
            ecolor="black",
            elinewidth=1.0,
            capsize=3.0,
            capthick=1.0,
            zorder=4,
        )
        for x, y, hi, key in zip(xs, ys, hi_err, SET_ORDER):
            rec = plot[key][field]
            ax.text(
                x,
                y + hi + 1.8,
                f"{rec['k']}/{rec['n']}",
                ha="center",
                va="bottom",
                fontsize=7.5,
                color="#000000",
                zorder=5,
            )
        max_hi = max(max_hi, max(y + e for y, e in zip(ys, hi_err)))

    tick_labels = [
        f"{SET_LABELS[key]}\nn = {counts[key]['n']}" for key in SET_ORDER
    ]
    ax.set_xticks(group_centers)
    ax.set_xticklabels(tick_labels)
    ax.set_xlim(-0.55, n_groups - 0.45)
    ax.set_ylim(0, max(max_hi + 12, 108))
    ax.set_ylabel("Percent caught")
    ax.yaxis.grid(True, linestyle=":", linewidth=0.6, color="#888888", zorder=0)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    legend = ax.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.28),
        ncol=3,
        handlelength=1.2,
        columnspacing=1.4,
        borderaxespad=0.0,
    )
    # Place the footnote immediately under the legend (no reserved empty band).
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_bbox = legend.get_window_extent(renderer)
    axes_pts = ax.transAxes.inverted().transform(
        [(legend_bbox.x0, legend_bbox.y0), (legend_bbox.x1, legend_bbox.y1)]
    )
    note_y = float(axes_pts[0, 1]) - 0.03
    ax.text(
        0.5,
        note_y,
        note,
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=8,
    )
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

    report_lines.append(f"wrote: {png_path}")
    report_lines.append(f"wrote: {pdf_path}")
    print("\n".join(report_lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
