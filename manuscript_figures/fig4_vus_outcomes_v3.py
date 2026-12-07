#!/usr/bin/env python3
"""Figure 4 v3. What happened to NF1 VUS.

Presentation revision of fig4_vus_outcomes.py: the in-image figure title
is removed (Genome Medicine places titles and legends in the manuscript).
Panel labels, numbers, colours and layout otherwise stay the same.
fig4_legend.txt is not written or used.

Every number drawn on the figure is counted from the named source files
by this script. No plotted number is typed from memory. The only
hardcoded numbers are the required CHECK values; if those do not match
the files exactly, no figure is written.

Panel A source: data/time_travel/tt_set.csv
  All January 2022 VUS (window == 2022-01, every status).

Panel B source: data/time_travel/tt_scored.csv
  Resolved variants. If a status column is present, only status ==
  eligible is kept (variants used to choose rules are excluded). The
  released file has no status column and already contains only those
  eligible resolved rows.

Outputs (written beside this script unless --outdir is set):
  fig4_vus_outcomes_v3.png
  fig4_vus_outcomes_v3.pdf
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator


# Default locations on the study volume. Relative fallback is used when
# this script sits in manuscript/figures/.
STUDY_TIME_TRAVEL = Path(__file__).resolve().parents[1] / "data" / "time_travel"
RELATIVE_TIME_TRAVEL = Path(__file__).resolve().parent.parent.parent / "data" / "time_travel"

# Required CHECKs from the approved brief. Compared to file counts; not
# used as plot data.
PANEL_A_CHECK = {
    "total": 3012,
    "unresolved": 2870,
    "pathogenic": 72,
    "benign": 70,
}
# Pathogenic: n = PP3-or-PVS1 / no_code / BP4
# Benign:     n = BP4 / no_code / PP3
PANEL_B_CHECK = {
    ("2022-01", "pathogenic"): {
        "n": 58,
        "PP3_or_PVS1": 45,
        "no_code": 12,
        "BP4": 1,
    },
    ("2022-01", "benign"): {
        "n": 67,
        "BP4": 59,
        "no_code": 8,
        "PP3": 0,
    },
    ("2024-01", "pathogenic"): {
        "n": 21,
        "PP3_or_PVS1": 19,
        "no_code": 1,
        "BP4": 1,
    },
    ("2024-01", "benign"): {
        "n": 87,
        "BP4": 80,
        "no_code": 6,
        "PP3": 1,
    },
}

# Okabe–Ito colour-blind-safe palette (Okabe & Ito, 2008).
C_UNRESOLVED = "#0072B2"  # blue
C_PATHOGENIC = "#D55E00"  # vermillion
C_BENIGN = "#009E73"  # bluish green
C_PP3_PVS1 = "#D55E00"  # vermillion — pathogenic-direction codes
C_NO_CODE = "#56B4E9"  # sky blue
C_BP4 = "#009E73"  # bluish green — benign-direction code

WINDOW_LABEL = {
    "2022-01": "January 2022",
    "2024-01": "January 2024",
}

ALLOWED_DIRECTIONS = {"PP3", "PVS1", "no_code", "BP4"}
ALLOWED_A_OUTCOMES = {"unresolved", "pathogenic", "benign"}

def md5_of(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fmt_int(n: int) -> str:
    return f"{n:,}"


def fmt_pct(part: int, total: int) -> str:
    if total == 0:
        raise ValueError("cannot compute a percent with total 0")
    return f"{100.0 * part / total:.1f}%"


def resolve_source(cli_path: Path | None, filename: str) -> Path:
    if cli_path is not None:
        return cli_path
    study_path = STUDY_TIME_TRAVEL / filename
    if study_path.is_file():
        return study_path
    relative = RELATIVE_TIME_TRAVEL / filename
    if relative.is_file():
        return relative
    raise FileNotFoundError(
        f"not found: {filename} (tried {study_path} and {relative})"
    )


def count_panel_a(path: Path) -> dict:
    with path.open(newline="") as handle:
        rows = [row for row in csv.DictReader(handle) if row["window"] == "2022-01"]
    if not rows:
        raise ValueError(f"{path} has no rows with window == 2022-01")
    outcomes = Counter(row["outcome"] for row in rows)
    unexpected = {key: value for key, value in outcomes.items() if key not in ALLOWED_A_OUTCOMES}
    return {
        "total": len(rows),
        "unresolved": outcomes.get("unresolved", 0),
        "pathogenic": outcomes.get("pathogenic", 0),
        "benign": outcomes.get("benign", 0),
        "unexpected_outcomes": unexpected,
    }


def direction_counts(rows: list[dict]) -> dict:
    directions = Counter(row["panel_direction"] for row in rows)
    unexpected = {
        key: value for key, value in directions.items() if key not in ALLOWED_DIRECTIONS
    }
    return {
        "n": len(rows),
        "PP3": directions.get("PP3", 0),
        "PVS1": directions.get("PVS1", 0),
        "PP3_or_PVS1": directions.get("PP3", 0) + directions.get("PVS1", 0),
        "no_code": directions.get("no_code", 0),
        "BP4": directions.get("BP4", 0),
        "unexpected": unexpected,
        "raw": dict(directions),
    }


def count_panel_b(path: Path) -> dict:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        rows = list(reader)
    had_status = "status" in fields
    if had_status:
        rows = [row for row in rows if row["status"] == "eligible"]
    rows = [row for row in rows if row["outcome"] in {"pathogenic", "benign"}]
    out: dict = {"had_status_column": had_status, "windows": {}}
    for window in ("2022-01", "2024-01"):
        window_rows = [row for row in rows if row["window"] == window]
        out["windows"][window] = {
            "n": len(window_rows),
            "pathogenic": direction_counts(
                [row for row in window_rows if row["outcome"] == "pathogenic"]
            ),
            "benign": direction_counts(
                [row for row in window_rows if row["outcome"] == "benign"]
            ),
        }
    return out


def panel_a_mismatches(counts: dict) -> list[str]:
    mismatches = []
    if counts["unexpected_outcomes"]:
        mismatches.append(
            f"unexpected outcome values in 2022-01 rows: {counts['unexpected_outcomes']}"
        )
    summed = counts["unresolved"] + counts["pathogenic"] + counts["benign"]
    if summed != counts["total"]:
        mismatches.append(
            f"Panel A parts {summed} do not sum to total {counts['total']}"
        )
    for key, expected in PANEL_A_CHECK.items():
        got = counts[key]
        if got != expected:
            mismatches.append(f"Panel A {key}: file gives {got}, check expected {expected}")
    return mismatches


def panel_b_mismatches(counts: dict) -> list[str]:
    mismatches = []
    for (window, outcome), expected in PANEL_B_CHECK.items():
        got = counts["windows"][window][outcome]
        if got["unexpected"]:
            mismatches.append(
                f"Panel B {window} {outcome}: unexpected panel_direction values {got['unexpected']}"
            )
        for key, exp_value in expected.items():
            if got[key] != exp_value:
                mismatches.append(
                    f"Panel B {window} {outcome} {key}: file gives {got[key]}, "
                    f"check expected {exp_value} (file directions {got['raw']})"
                )
    return mismatches


def write_legend(path: Path, panel_a: dict, panel_b: dict, set_csv: Path, scored_csv: Path) -> int:
    b2022 = panel_b["windows"]["2022-01"]
    b2024 = panel_b["windows"]["2024-01"]
    status_note = (
        "The scored file includes a status column; only status eligible was kept."
        if panel_b["had_status_column"]
        else (
            "The scored file has no status column; every row is a resolved variant "
            "already limited to status eligible, so variants used to choose rules "
            "are excluded."
        )
    )
    text = (
        "Figure 4. What happened to NF1 VUS.\n\n"
        "Panel A counts all January 2022 NF1 VUS (window 2022-01, every status) "
        f"in {set_csv.name}. Outcomes come from the outcome column and show the "
        "class in the current file: still unresolved (still VUS, conflicting or "
        "other), later pathogenic, or later benign. The panel total is the number "
        f"of rows in that window (n = {fmt_int(panel_a['total'])}: "
        f"{fmt_int(panel_a['unresolved'])} unresolved, "
        f"{fmt_int(panel_a['pathogenic'])} later pathogenic, "
        f"{fmt_int(panel_a['benign'])} later benign).\n\n"
        "Panel B uses only resolved, eligible variants from "
        f"{scored_csv.name}. {status_note} "
        "Panel B therefore excludes variants used to choose rules. Bars show the "
        "panel_direction column (PP3 or PVS1; no code; BP4), split by later "
        "outcome, for both windows. Window totals are the number of scored rows "
        f"in each window (January 2022 n = {fmt_int(b2022['n'])}; "
        f"January 2024 n = {fmt_int(b2024['n'])}).\n\n"
        "All numbers on the figure were counted by fig4_vus_outcomes.py from "
        "those two files. No new scoring was performed.\n"
    )
    words = text.split()
    n_words = len(words)
    if n_words > 300:
        raise ValueError(f"legend has {n_words} words, over the 300-word limit")
    path.write_text(text)
    return n_words


def style_axes(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_axisbelow(True)


def draw_figure(panel_a: dict, panel_b: dict, png_path: Path, pdf_path: Path) -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [
                "Liberation Sans",
                "DejaVu Sans",
                "Arial",
                "Helvetica",
            ],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8.5,
            "axes.linewidth": 0.8,
            "text.antialiased": True,
        }
    )

    # No in-image figure title. Panel A/B labels and all numbers stay.
    fig, (ax_a, ax_b) = plt.subplots(
        2,
        1,
        figsize=(8.4, 7.4),
        dpi=300,
        gridspec_kw={"height_ratios": [1.05, 1.55], "hspace": 0.48},
    )

    # ----- Panel A: one horizontal stacked bar -----
    a_order = [
        ("unresolved", "still VUS", C_UNRESOLVED),
        ("pathogenic", "later pathogenic", C_PATHOGENIC),
        ("benign", "later benign", C_BENIGN),
    ]
    left = 0.0
    totals_a = panel_a["total"]
    segment_spans = []
    for key, _label, color in a_order:
        width = panel_a[key]
        ax_a.barh(
            0,
            width,
            left=left,
            height=0.55,
            color=color,
            edgecolor="white",
            linewidth=0.6,
            zorder=3,
        )
        segment_spans.append((key, left, width, color))
        left += width

    # Label the large unresolved segment inside the bar.
    unres_left, unres_width = segment_spans[0][1], segment_spans[0][2]
    ax_a.text(
        unres_left + unres_width / 2.0,
        0,
        f"{fmt_int(panel_a['unresolved'])} still VUS ({fmt_pct(panel_a['unresolved'], totals_a)})",
        ha="center",
        va="center",
        color="white",
        fontsize=9,
        zorder=4,
    )

    # Thin slices: callouts above the bar so 72 and 70 remain readable.
    y_callout = 0.42
    # Later pathogenic callout, slightly left of its sliver centre.
    path_left, path_width = segment_spans[1][1], segment_spans[1][2]
    path_x = path_left + path_width / 2.0
    ax_a.annotate(
        f"{fmt_int(panel_a['pathogenic'])} later\npathogenic ({fmt_pct(panel_a['pathogenic'], totals_a)})",
        xy=(path_x, 0.28),
        xytext=(path_x - 380, y_callout),
        ha="right",
        va="bottom",
        fontsize=8,
        color=C_PATHOGENIC,
        arrowprops={
            "arrowstyle": "-",
            "color": C_PATHOGENIC,
            "lw": 0.8,
            "shrinkA": 0,
            "shrinkB": 0,
        },
        zorder=5,
    )
    ben_left, ben_width = segment_spans[2][1], segment_spans[2][2]
    ben_x = ben_left + ben_width / 2.0
    ax_a.annotate(
        f"{fmt_int(panel_a['benign'])} later\nbenign ({fmt_pct(panel_a['benign'], totals_a)})",
        xy=(ben_x, 0.28),
        xytext=(ben_x + 80, y_callout),
        ha="left",
        va="bottom",
        fontsize=8,
        color=C_BENIGN,
        arrowprops={
            "arrowstyle": "-",
            "color": C_BENIGN,
            "lw": 0.8,
            "shrinkA": 0,
            "shrinkB": 0,
        },
        zorder=5,
    )

    ax_a.set_xlim(0, totals_a)
    ax_a.set_ylim(-0.55, 0.95)
    ax_a.set_yticks([])
    ax_a.set_xlabel("Number of January 2022 VUS")
    ax_a.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
    ax_a.set_title(
        f"A    January 2022 VUS by November 2026 outcome    n = {fmt_int(totals_a)}",
        loc="left",
        pad=8,
    )
    style_axes(ax_a)
    ax_a.spines["left"].set_visible(False)
    ax_a.legend(
        handles=[
            Patch(facecolor=color, edgecolor="none", label=label)
            for _key, label, color in a_order
        ],
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(0.0, -0.28),
        ncol=3,
        borderaxespad=0,
    )

    # ----- Panel B: stacked bars, both windows, split by outcome -----
    bar_specs = [
        ("2022-01", "pathogenic", "Later\npathogenic"),
        ("2022-01", "benign", "Later\nbenign"),
        ("2024-01", "pathogenic", "Later\npathogenic"),
        ("2024-01", "benign", "Later\nbenign"),
    ]
    x_positions = [0.0, 1.0, 2.6, 3.6]
    stack_order = [
        ("PP3_or_PVS1", "PP3 or PVS1", C_PP3_PVS1),
        ("no_code", "no code", C_NO_CODE),
        ("BP4", "BP4", C_BP4),
    ]

    max_height = 0
    for x, (window, outcome, _tick) in zip(x_positions, bar_specs):
        rec = panel_b["windows"][window][outcome]
        bottom = 0
        smalls = []
        for key, label, color in stack_order:
            height = rec[key]
            if height:
                ax_b.bar(
                    x,
                    height,
                    width=0.72,
                    bottom=bottom,
                    color=color,
                    edgecolor="white",
                    linewidth=0.6,
                    zorder=3,
                )
                mid = bottom + height / 2.0
                if height >= 6:
                    ax_b.text(
                        x,
                        mid,
                        fmt_int(height),
                        ha="center",
                        va="center",
                        color="white",
                        fontsize=8,
                        zorder=4,
                    )
                else:
                    smalls.append((bottom, height, mid, label, color))
            bottom += height
        stack_top = rec["n"]
        # Pull contiguous small slices from the top of the stack and label
        # them above the bar. Remaining small slices (e.g. a 1 at the base)
        # are labelled to the right. The vertical offset is in data units
        # and must clear the bar on a 0-115 scale.
        cap = []
        expected_top = stack_top
        for seg in reversed(smalls):
            seg_bottom, seg_height, _mid, _label, _color = seg
            if abs((seg_bottom + seg_height) - expected_top) < 1e-9:
                cap.append(seg)
                expected_top = seg_bottom
            else:
                break
        cap.reverse()
        beside = [seg for seg in smalls if seg not in cap]
        if cap:
            # Single line, left-to-right in stack order (bottom to top), so
            # a two-slice cap is not misread as a top-to-bottom list.
            cap_text = ", ".join(f"{fmt_int(s[1])} {s[3]}" for s in cap)
            ax_b.text(
                x,
                stack_top + 9.0,
                cap_text,
                ha="center",
                va="bottom",
                fontsize=7.5,
                color="#222222",
                zorder=5,
                clip_on=False,
            )
        for _bottom, height, mid, label, color in beside:
            ax_b.text(
                x + 0.44,
                max(mid, 3.2),
                f"{fmt_int(height)} {label}",
                ha="left",
                va="center",
                color=color,
                fontsize=7.5,
                zorder=5,
                clip_on=False,
            )
        max_height = max(max_height, rec["n"])

    tick_labels = []
    for window, outcome, tick in bar_specs:
        n_bar = panel_b["windows"][window][outcome]["n"]
        tick_labels.append(f"{tick}\nn = {fmt_int(n_bar)}")
    ax_b.set_xticks(x_positions)
    ax_b.set_xticklabels(tick_labels)
    ax_b.set_xlim(-0.7, 4.3)
    # Headroom above the tallest bar so the legend and "above-bar" labels
    # do not sit on the columns.
    ax_b.set_ylim(0, max_height + 28)
    ax_b.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax_b.set_ylabel("Number of resolved, eligible VUS")
    ax_b.yaxis.grid(True, linestyle=":", linewidth=0.6, color="#888888", zorder=0)

    # Window group labels, sitting just below the tick labels.
    n_2022 = panel_b["windows"]["2022-01"]["n"]
    n_2024 = panel_b["windows"]["2024-01"]["n"]
    ax_b.text(
        0.5,
        -0.28,
        f"January 2022 (n = {fmt_int(n_2022)})",
        ha="center",
        va="top",
        fontsize=10,
        transform=ax_b.get_xaxis_transform(),
        clip_on=False,
    )
    ax_b.text(
        3.1,
        -0.28,
        f"January 2024 (n = {fmt_int(n_2024)})",
        ha="center",
        va="top",
        fontsize=10,
        transform=ax_b.get_xaxis_transform(),
        clip_on=False,
    )

    ax_b.set_title(
        "B    Panel direction in resolved, eligible variants",
        loc="left",
        pad=8,
    )
    style_axes(ax_b)
    ax_b.legend(
        handles=[
            Patch(facecolor=color, edgecolor="none", label=label)
            for _key, label, color in stack_order
        ],
        frameon=False,
        loc="upper right",
        borderaxespad=0.2,
    )

    # Keep the original panel layout. With the figure title removed, the
    # leftover top band is empty and is cropped by bbox_inches="tight".
    fig.subplots_adjust(left=0.10, right=0.97, top=0.90, bottom=0.16)
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Draw Figure 4 from named time-travel CSVs.")
    parser.add_argument("--set-csv", type=Path, default=None, help="Path to tt_set.csv")
    parser.add_argument("--scored-csv", type=Path, default=None, help="Path to tt_scored.csv")
    parser.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help="Output directory (default: directory of this script)",
    )
    args = parser.parse_args()

    set_csv = resolve_source(args.set_csv, "tt_set.csv")
    scored_csv = resolve_source(args.scored_csv, "tt_scored.csv")
    outdir = args.outdir if args.outdir is not None else Path(__file__).resolve().parent
    outdir.mkdir(parents=True, exist_ok=True)

    png_path = outdir / "fig4_vus_outcomes_v3.png"
    pdf_path = outdir / "fig4_vus_outcomes_v3.pdf"

    for existing in (png_path, pdf_path):
        if existing.exists():
            print(f"refusing to overwrite existing file: {existing}", file=sys.stderr)
            return 3

    print(f"source Panel A: {set_csv} ({set_csv.stat().st_size} B, MD5 {md5_of(set_csv)})")
    print(f"source Panel B: {scored_csv} ({scored_csv.stat().st_size} B, MD5 {md5_of(scored_csv)})")

    panel_a = count_panel_a(set_csv)
    panel_b = count_panel_b(scored_csv)

    print(
        "Panel A counts: "
        f"total {panel_a['total']}, unresolved {panel_a['unresolved']}, "
        f"pathogenic {panel_a['pathogenic']}, benign {panel_a['benign']}"
    )
    for window in ("2022-01", "2024-01"):
        rec = panel_b["windows"][window]
        p, b = rec["pathogenic"], rec["benign"]
        print(
            f"Panel B {window}: n {rec['n']}; "
            f"pathogenic {p['n']} = {p['PP3_or_PVS1']} PP3 or PVS1 / {p['no_code']} no code / {p['BP4']} BP4; "
            f"benign {b['n']} = {b['BP4']} BP4 / {b['no_code']} no code / {b['PP3']} PP3"
        )

    mismatches = panel_a_mismatches(panel_a) + panel_b_mismatches(panel_b)
    if mismatches:
        print("CHECK FAILED — no figure written. File gives:", file=sys.stderr)
        for line in mismatches:
            print(f"  {line}", file=sys.stderr)
        return 2

    print("All CHECKs passed.")
    # fig4_legend.txt is kept but not written or used (legend is in the manuscript).
    draw_figure(panel_a, panel_b, png_path, pdf_path)
    print(f"wrote: {png_path} ({png_path.stat().st_size} B, MD5 {md5_of(png_path)})")
    print(f"wrote: {pdf_path} ({pdf_path.stat().st_size} B, MD5 {md5_of(pdf_path)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
