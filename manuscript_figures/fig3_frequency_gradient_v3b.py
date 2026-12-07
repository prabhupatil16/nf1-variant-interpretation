#!/usr/bin/env python3
"""Figure 3 v3b (t1519u presentation). Flags concentrate in rare variants.

Built from fig3_frequency_gradient_v3.py. Presentation fixes only; no new
analysis. Every count, interval and trend p is read from
data/edge_false_alarms/frequency/frequency_gradient_plan-literal.json.
No plotted number is typed from memory. Trend tests are not recomputed.
v3 files are not overwritten.

Changes from v3 (t1519u):
- Legend moved below the plot, two rows, centred (the v3 upper-right
  legend box touched the Pangolin error bar at allele count 3-9).
- Legend key written "Two of three" (capital T), to match the other figures.
Everything else is unchanged from v3 (data, p values, axis note, wording,
no in-image title, tight bounding box, 300 dpi PNG + PDF).
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


STUDY_SOURCE = (Path(__file__).resolve().parents[1]
                / "data/edge_false_alarms/frequency/frequency_gradient_plan-literal.json")
RELATIVE_SOURCE = (
    Path(__file__).resolve().parent.parent.parent
    / "data"
    / "edge_false_alarms"
    / "frequency"
    / "frequency_gradient_plan-literal.json"
)

# Required checks from the task brief. Compared to the file; not used as plot data.
PANGOLIN_CHECK = {
    "1": (61, 350),
    "2": (11, 90),
    "3-9": (21, 160),
    ">=10": (2, 98),
}
PANGOLIN_KEY = "Pangolin 0.2"
EXPECTED_FILE_N = 698

# Two-significant-figure legend values given by Prabhu (t1497u).
# Each must match half-up rounding of the source-file p_two_sided token.
EXPECTED_P_2SIG = {
    "SpliceAI 0.5": "0.0011",
    "ClinGen panel PP3": "0.0051",
    "Two of three": "0.00055",
    "Pangolin 0.2": "0.00035",
}

GROUP_ORDER = ["1", "2", "3-9", ">=10"]
GROUP_LABELS = {
    "1": "1",
    "2": "2",
    "3-9": "3-9",
    ">=10": "10 or more",
}

# File key -> display name (t1497u: write "ClinGen panel PP3", not "panel PP3")
RULES = [
    ("SpliceAI 0.5", "SpliceAI 0.5"),
    ("ClinGen panel PP3", "ClinGen panel PP3"),
    ("Two of three", "Two of three"),
    ("Pangolin 0.2", "Pangolin 0.2"),
]

# Okabe–Ito colour-blind-safe palette
STYLE = {
    "SpliceAI 0.5": {
        "color": "#0072B2",
        "marker": "o",
        "markersize": 8,
        "linestyle": "-",
        "markerfacecolor": "#0072B2",
        "markeredgecolor": "#0072B2",
    },
    "ClinGen panel PP3": {
        "color": "#E69F00",
        "marker": "s",
        "markersize": 7.5,
        "linestyle": "-",
        "markerfacecolor": "white",
        "markeredgecolor": "#E69F00",
    },
    "Two of three": {
        "color": "#009E73",
        "marker": "D",
        "markersize": 7,
        "linestyle": "-",
        "markerfacecolor": "#009E73",
        "markeredgecolor": "#009E73",
    },
    "Pangolin 0.2": {
        "color": "#D55E00",
        "marker": "^",
        "markersize": 8.5,
        "linestyle": "-",
        "markerfacecolor": "#D55E00",
        "markeredgecolor": "#D55E00",
    },
}

# Small horizontal offsets so overlapping intervals remain visible.
# Category positions stay at 0, 1, 2, 3; offsets are display-only.
DODGE = {
    "SpliceAI 0.5": -0.12,
    "ClinGen panel PP3": -0.04,
    "Two of three": 0.04,
    "Pangolin 0.2": 0.12,
}


def resolve_source(cli_source: str | None) -> Path:
    candidates = []
    if cli_source:
        candidates.append(Path(cli_source))
    candidates.append(RELATIVE_SOURCE)
    candidates.append(STUDY_SOURCE)
    for path in candidates:
        if path.is_file():
            return path
    tried = "\n".join(f"  {p}" for p in candidates)
    raise SystemExit("not found: frequency_gradient_plan-literal.json\nTried:\n" + tried)


def extract_trend_p_text(raw: str, rule: str) -> str | None:
    """Return the p_two_sided token exactly as written in the file, or None."""
    pattern = (
        r'"' + re.escape(rule) + r'"\s*:\s*\{[^{}]*?"p_two_sided"\s*:\s*([^,}\s]+)'
    )
    match = re.search(pattern, raw)
    if not match:
        return None
    return match.group(1)


def extract_n_text(raw: str) -> str | None:
    """Return the top-level n token exactly as written in the file, or None."""
    match = re.search(r'"n"\s*:\s*(-?\d+)', raw)
    if not match:
        return None
    return match.group(1)


def round_2sig_half_up(token: str) -> Decimal:
    """Two significant figures, round half up, from the exact file token."""
    d = Decimal(token)
    if d == 0:
        return d
    quant = Decimal("1e{}".format(d.adjusted() - 1))
    return d.quantize(quant, rounding=ROUND_HALF_UP)


def load_record(entry):
    if not isinstance(entry, list) or len(entry) < 3:
        raise SystemExit(f"not found: unexpected group record shape: {entry!r}")
    flagged, total, interval = entry[0], entry[1], entry[2]
    if not isinstance(interval, list) or len(interval) != 2:
        raise SystemExit(f"not found: unexpected interval shape: {interval!r}")
    return int(flagged), int(total), float(interval[0]), float(interval[1])


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", default=None, help="Path to the plan-literal JSON")
    parser.add_argument(
        "--outdir",
        default=None,
        help="Directory for PNG, PDF and (if different) a copy of the script",
    )
    args = parser.parse_args()

    source = resolve_source(args.source)
    outdir = Path(args.outdir).resolve() if args.outdir else Path(__file__).resolve().parent
    outdir.mkdir(parents=True, exist_ok=True)
    png_path = outdir / "fig3_frequency_gradient_v3b.png"
    pdf_path = outdir / "fig3_frequency_gradient_v3b.pdf"

    raw = source.read_text(encoding="utf-8")
    data = json.loads(raw)

    groups = data.get("groups")
    if not isinstance(groups, dict):
        raise SystemExit("not found: 'groups' in source JSON")
    if "n" not in data:
        raise SystemExit("not found: 'n' in source JSON")
    file_n = int(data["n"])
    n_text = extract_n_text(raw)
    if n_text is None:
        raise SystemExit("not found: raw 'n' token in source JSON")
    if int(n_text) != file_n:
        raise SystemExit(
            f"not found: raw n token {n_text!r} does not match parsed n {file_n}"
        )
    if file_n != EXPECTED_FILE_N:
        print("N CHECK FAIL. No figure written.", file=sys.stderr)
        print(f"  file n = {n_text}", file=sys.stderr)
        print(f"  expected {EXPECTED_FILE_N}", file=sys.stderr)
        return 2

    axis_note = f"{n_text} exon-edge single-nucleotide variants, gnomAD v4.1"

    # CHECK: Pangolin counts. On mismatch, write no figure.
    mismatches = []
    for group_key, (exp_flagged, exp_total) in PANGOLIN_CHECK.items():
        if group_key not in groups:
            mismatches.append(f"group {group_key}: not found in file")
            continue
        if PANGOLIN_KEY not in groups[group_key]:
            mismatches.append(
                f"group {group_key}: {PANGOLIN_KEY!r} not found in file"
            )
            continue
        flagged, total, _, _ = load_record(groups[group_key][PANGOLIN_KEY])
        if flagged != exp_flagged or total != exp_total:
            mismatches.append(
                f"group {group_key}: file has {flagged}/{total}, "
                f"expected {exp_flagged}/{exp_total}"
            )
    if mismatches:
        print("CHECK FAILED. No figure written. File values:", file=sys.stderr)
        for group_key in GROUP_ORDER:
            rec = groups.get(group_key, {})
            if PANGOLIN_KEY in rec:
                flagged, total, lo, hi = load_record(rec[PANGOLIN_KEY])
                print(
                    f"  Pangolin 0.2  {group_key}: {flagged}/{total}  "
                    f"CI [{lo}, {hi}]",
                    file=sys.stderr,
                )
            else:
                print(f"  Pangolin 0.2  {group_key}: not found", file=sys.stderr)
        for line in mismatches:
            print("  " + line, file=sys.stderr)
        return 2

    # Confirm each given 2-sig-fig p is half-up rounding of the file token.
    p_shown = {}
    p_fail = []
    for rule_key, _display in RULES:
        token = extract_trend_p_text(raw, rule_key)
        if token is None:
            p_fail.append(f"{rule_key}: p_two_sided not in file")
            continue
        rounded = round_2sig_half_up(token)
        expected = EXPECTED_P_2SIG[rule_key]
        if rounded != Decimal(expected):
            p_fail.append(
                f"{rule_key}: file {token} -> 2-sig-fig half-up {rounded} "
                f"does not match given {expected}"
            )
            continue
        p_shown[rule_key] = expected
    if p_fail:
        print("P-VALUE 2-SIG-FIG CHECK FAIL. No figure written.", file=sys.stderr)
        for line in p_fail:
            print("  " + line, file=sys.stderr)
        return 2

    # Read all rules, counts, intervals and trend p from the file.
    series = {}
    report_lines = [f"source: {source}", f"source_bytes: {source.stat().st_size}"]
    report_lines.append(f"file_n\t{n_text}")
    report_lines.append("n_check\tPASS")
    report_lines.append(f"axis_note\t{axis_note}")
    group_n = {}
    for rule_key, display in RULES:
        ys = []
        lo_err = []
        hi_err = []
        counts = []
        for group_key in GROUP_ORDER:
            if group_key not in groups or rule_key not in groups[group_key]:
                raise SystemExit(
                    f"not found: groups[{group_key!r}][{rule_key!r}]"
                )
            flagged, total, lo, hi = load_record(groups[group_key][rule_key])
            if total <= 0:
                raise SystemExit(
                    f"not found: non-positive n for {rule_key} group {group_key}"
                )
            if group_key not in group_n:
                group_n[group_key] = total
            elif group_n[group_key] != total:
                raise SystemExit(
                    f"not found: inconsistent n in group {group_key}: "
                    f"{group_n[group_key]} vs {total} ({rule_key})"
                )
            percent = 100.0 * flagged / total
            lo_pct = 100.0 * lo
            hi_pct = 100.0 * hi
            if lo_pct > percent or hi_pct < percent:
                raise SystemExit(
                    f"interval does not contain the point estimate for "
                    f"{rule_key} group {group_key}: {flagged}/{total} "
                    f"percent={percent} CI=[{lo_pct}, {hi_pct}]"
                )
            ys.append(percent)
            lo_err.append(percent - lo_pct)
            hi_err.append(hi_pct - percent)
            counts.append((flagged, total, lo, hi, percent, lo_pct, hi_pct))
            report_lines.append(
                f"count\t{rule_key}\t{group_key}\t{flagged}/{total}\t"
                f"percent={percent}\tCI=[{lo}, {hi}]"
            )
        token = extract_trend_p_text(raw, rule_key)
        report_lines.append(
            f"trend_p\t{rule_key}\tfile={token}\tshown={p_shown[rule_key]}"
        )
        series[rule_key] = {
            "display": display,
            "ys": ys,
            "yerr": [lo_err, hi_err],
            "counts": counts,
            "p_shown": p_shown[rule_key],
        }

    sum_group_n = sum(group_n[g] for g in GROUP_ORDER)
    group_n_detail = ", ".join(f"{g}={group_n[g]}" for g in GROUP_ORDER)
    report_lines.append(f"group_n_sum\t{sum_group_n}\t{group_n_detail}")
    if sum_group_n != file_n:
        print("N CHECK FAILED. No figure written.", file=sys.stderr)
        print(f"  file n = {n_text}", file=sys.stderr)
        print(f"  sum of group n = {sum_group_n} ({group_n_detail})", file=sys.stderr)
        return 2
    report_lines.append("group_n_check\tsum of group n equals file n")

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
            "legend.fontsize": 8.5,
            "axes.linewidth": 0.8,
        }
    )

    # Slightly shorter than v2: no title inside the image.
    fig, ax = plt.subplots(figsize=(7.6, 4.8), dpi=300)
    x = list(range(len(GROUP_ORDER)))
    max_hi = 0.0

    for rule_key, _display in RULES:
        rec = series[rule_key]
        style = STYLE[rule_key]
        xd = [i + DODGE[rule_key] for i in x]
        legend = f"{rec['display']} (trend p = {rec['p_shown']})"
        ax.errorbar(
            xd,
            rec["ys"],
            yerr=rec["yerr"],
            color=style["color"],
            marker=style["marker"],
            markersize=style["markersize"],
            linestyle=style["linestyle"],
            linewidth=1.7,
            markerfacecolor=style["markerfacecolor"],
            markeredgecolor=style["markeredgecolor"],
            markeredgewidth=1.4,
            capsize=3.5,
            capthick=1.1,
            elinewidth=1.1,
            label=legend,
            zorder=3,
        )
        max_hi = max(max_hi, max(y + e for y, e in zip(rec["ys"], rec["yerr"][1])))

    tick_labels = []
    for group_key in GROUP_ORDER:
        tick_labels.append(f"{GROUP_LABELS[group_key]}\nn = {group_n[group_key]}")

    ax.set_xticks(x)
    ax.set_xticklabels(tick_labels)
    ax.set_xlim(-0.4, len(GROUP_ORDER) - 0.6)
    # Small pad below 0 so markers at 0% are not clipped by the axis.
    ax.set_ylim(-0.8, max(max_hi * 1.18, max_hi + 2.5))
    ax.set_xlabel("gnomAD allele-count group")
    ax.set_ylabel("Percent flagged")
    # No title inside the image (Genome Medicine: titles in the manuscript).
    ax.yaxis.grid(True, linestyle=":", linewidth=0.6, color="#888888", zorder=0)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    # Legend below the plot, two rows, centred (t1519u). Avoids the v3
    # overlap of the upper-right legend box with the Pangolin error bar
    # at allele count 3-9. The axis note sits under the legend.
    ax.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.26),
        ncol=2,
        columnspacing=1.4,
        handletextpad=0.6,
        borderaxespad=0.0,
    )

    # Small note under the x-axis and under the legend (n token from the file).
    ax.text(
        0.5,
        -0.50,
        axis_note,
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=8,
        clip_on=False,
    )

    fig.tight_layout()
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

    report_lines.append(f"wrote: {png_path}")
    report_lines.append(f"wrote: {pdf_path}")
    print("\n".join(report_lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
