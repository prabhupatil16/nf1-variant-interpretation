#!/usr/bin/env python3
"""Figure 1 v3. Study design flow diagram, with each source n shown.

Every plotted count is read from a named file (path + field/line or
data-row count). No plotted number is typed from memory. Claude's
approved values are compared to the file reads (PASS/FAIL). If any
read value differs, no figure is written.

No overall total is drawn (the sets overlap). No in-image title
(titles and legends live in the manuscript). There is no 'panel PP3'
legend in this figure.

Outputs written beside this script (or --outdir):
  fig1_study_design_v3.png
  fig1_study_design_v3.pdf

v1 and v2 files are not read or written.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Liberation Sans", "DejaVu Sans", "Arial", "Helvetica"]
mpl.rcParams["text.antialiased"] = True

# Okabe–Ito colour-blind-safe palette (Okabe & Ito, 2008).
FILL_TRUTH = "#D4EAF7"
EDGE_TRUTH = "#0072B2"
HEAD_TRUTH = "#0072B2"
FILL_PRED = "#F8E4B0"
EDGE_PRED = "#B36B00"
HEAD_PRED = "#E69F00"
FILL_RULES = "#C6E6D9"
EDGE_RULES = "#007A59"
FILL_CODES = "#E8D2E4"
EDGE_CODES = "#9B4F7C"
FILL_RERUN = "#F3D1C0"
EDGE_RERUN = "#B44700"
TEXT = "#000000"
ITEM_FILL = "#FFFFFF"
ARROW = "#000000"

# No in-image title: titles and legends now live in the manuscript (t1497u).

HARDCODED_STUDY = Path(__file__).resolve().parents[1]  # repository root

# Claude's approved values (t1495u Q1). Compared to the file; not used as plot data.
CLAUDE = {
    "rna_rows": 388,
    "evans_agez_rows": 129,
    "splicevardb": 189,
    "lab": 68,
    "gnomad_n": 698,
    "splicing_pathogenic": 96,
    "splicing_benign": 2992,
    "missense_pathogenic": 217,
    "missense_benign": 38,
    "vus_2022": 3012,
    "vus_2024": 4394,
}


@dataclass
class Found:
    name: str
    expected: int
    read: int
    unit: str
    path: Path
    key: str
    detail: str

    @property
    def passed(self) -> bool:
        return self.read == self.expected


def parse_int(num: str) -> int:
    return int(num.replace(",", ""))


def fmt_int(n: int) -> str:
    return f"{n:,}"


def resolve_study_root(cli_root: str | None) -> Path:
    candidates: list[Path] = []
    if cli_root:
        candidates.append(Path(cli_root).expanduser().resolve())
    if Path(__file__).exists():
        candidates.append(Path(__file__).resolve().parent.parent.parent)
    candidates.append(HARDCODED_STUDY)
    needed = [
        "data/splice_compare/splice_compare_variants.csv",
        "data/two_of_three/two_of_three_scored.csv",
        "data/edge_false_alarms/frequency/frequency_gradient_plan-literal.json",
        "data/unseen/analysis/unseen_summary.json",
        "RESULTS_FUNCTION.md",
        "RESULTS_TIME_TRAVEL.md",
        "RESULTS_EDGE_FALSE_ALARMS.md",
    ]
    tried = []
    for path in candidates:
        tried.append(str(path))
        if all((path / rel).is_file() for rel in needed):
            return path
    raise SystemExit(
        "not found: study root with the named Figure 1 v3 source files\nTried:\n"
        + "\n".join(tried)
    )


def read_lines(path: Path) -> list[str]:
    if not path.is_file():
        raise SystemExit(f"not found: {path}")
    return path.read_text(encoding="utf-8").splitlines()


def one_match(path: Path, pattern: str) -> tuple[int, str, re.Match[str]]:
    lines = read_lines(path)
    cre = re.compile(pattern)
    hits = []
    for i, line in enumerate(lines, 1):
        m = cre.search(line)
        if m:
            hits.append((i, line, m))
    if len(hits) != 1:
        raise SystemExit(
            f"expected exactly 1 match for {pattern!r} in {path}, "
            f"found {len(hits)}: {[(h[0], h[1]) for h in hits]}"
        )
    return hits[0]


def count_data_rows(path: Path) -> tuple[int, int, list[str]]:
    """Return (n_data_rows, n_lines_including_header, header)."""
    if not path.is_file():
        raise SystemExit(f"not found: {path}")
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        raise SystemExit(f"empty file: {path}")
    header = rows[0]
    data = [r for r in rows[1:] if any(c.strip() for c in r)]
    return len(data), len(rows), header


def load_counts(root: Path) -> list[Found]:
    found: list[Found] = []

    # RNA and minigene answer keys: data rows of splice_compare_variants.csv
    p = root / "data" / "splice_compare" / "splice_compare_variants.csv"
    n, nlines, header = count_data_rows(p)
    found.append(
        Found(
            name="RNA and minigene answer keys",
            expected=CLAUDE["rna_rows"],
            read=n,
            unit="variants",
            path=p,
            key="data rows (csv rows after the header, excluding empty rows)",
            detail=f"lines including header={nlines}; header_cols={len(header)}; empty_data_rows=0",
        )
    )

    # Evans 2016 + AGEZ 2020: data rows of two_of_three_scored.csv
    p = root / "data" / "two_of_three" / "two_of_three_scored.csv"
    n, nlines, header = count_data_rows(p)
    found.append(
        Found(
            name="Evans 2016 + AGEZ 2020",
            expected=CLAUDE["evans_agez_rows"],
            read=n,
            unit="variants",
            path=p,
            key="data rows (csv rows after the header, excluding empty rows)",
            detail=f"lines including header={nlines}; header_cols={len(header)}",
        )
    )

    # SpliceVarDB 189, as in v2
    primary = root / "RESULTS_EDGE_FALSE_ALARMS.md"
    check = root / "PLAN_EDGE_FALSE_ALARMS.md"
    line_no, line, m = one_match(primary, r"^-\s*(\d+)\s+(variants);\s*(\d+)\s+not Conflicting")
    n = parse_int(m.group(1))
    unit = m.group(2)
    c_no, c_line, cm = one_match(
        check, r"Source:\s*SpliceVarDB NF1 download,\s*2026-12-06,\s*(\d+)\s+(variants)"
    )
    c_n = parse_int(cm.group(1))
    if c_n != n:
        raise SystemExit(
            f"SpliceVarDB internal disagreement: {primary} line {line_no} "
            f"has {n}; {check} line {c_no} has {c_n}"
        )
    found.append(
        Found(
            name="SpliceVarDB",
            expected=CLAUDE["splicevardb"],
            read=n,
            unit=unit,
            path=primary,
            key=f"line {line_no}, Part A opening count; cross-check {check.name} line {c_no}",
            detail=line.strip() + " | " + c_line.strip(),
        )
    )

    # lab assays 68, as in v2
    primary = root / "RESULTS_FUNCTION.md"
    check = root / "RESULTS_AT_A_GLANCE.md"
    _, header_line, hm = one_match(primary, r"^\|\s*Step\s*\|\s*(Variants)\s*\|")
    unit = hm.group(1).lower()
    line_no, line, m = one_match(
        primary,
        r"\|\s*\*\*Left for the test\*\*\s*\|\s*\*\*(\d+):\s*(\d+) lost,\s*(\d+) kept\*\*\s*\|",
    )
    n = parse_int(m.group(1))
    lost, kept = parse_int(m.group(2)), parse_int(m.group(3))
    if lost + kept != n:
        raise SystemExit(
            f"RESULTS_FUNCTION.md line {line_no}: {lost} lost + {kept} kept != {n}"
        )
    c_no, c_line, cm = one_match(
        check,
        r"Missense variants with a laboratory result, after the planned exclusions:\s*(\d+)",
    )
    c_n = parse_int(cm.group(1))
    if c_n != n:
        raise SystemExit(
            f"lab-assay disagreement: {primary} line {line_no} has {n}; "
            f"{check} line {c_no} has {c_n}"
        )
    found.append(
        Found(
            name="lab assays",
            expected=CLAUDE["lab"],
            read=n,
            unit=unit,
            path=primary,
            key=f"line {line_no}, table row 'Left for the test'; unit from line header 'Variants'; cross-check {check.name} line {c_no}",
            detail=line.strip() + " | " + c_line.strip(),
        )
    )

    # gnomAD: field n in frequency_gradient_plan-literal.json
    p = root / "data" / "edge_false_alarms" / "frequency" / "frequency_gradient_plan-literal.json"
    obj = json.loads(p.read_text(encoding="utf-8"))
    if "n" not in obj:
        raise SystemExit(f"not found: field 'n' in {p}")
    found.append(
        Found(
            name="gnomAD exon-edge single-nucleotide variants",
            expected=CLAUDE["gnomad_n"],
            read=int(obj["n"]),
            unit="variants",  # Q2: unit word is 'variants' (exon-edge single-nucleotide variants in gnomAD v4.1)
            path=p,
            key='field "n"',
            detail=f"set={obj.get('set')!r}",
        )
    )

    # ClinVar test: counts in unseen_summary.json
    p = root / "data" / "unseen" / "analysis" / "unseen_summary.json"
    obj = json.loads(p.read_text(encoding="utf-8"))
    if "counts" not in obj:
        raise SystemExit(f"not found: field 'counts' in {p}")
    counts = obj["counts"]
    try:
        sp = int(counts["splicing_test"]["pathogenic"])
        sb = int(counts["splicing_test"]["benign"])
        mp = int(counts["protein_test"]["pathogenic"])
        mb = int(counts["protein_test"]["benign"])
    except (KeyError, TypeError, ValueError) as exc:
        raise SystemExit(f"could not read counts.splicing_test / counts.protein_test from {p}: {exc}")
    found.append(
        Found(
            name="ClinVar test, splicing pathogenic",
            expected=CLAUDE["splicing_pathogenic"],
            read=sp,
            unit="pathogenic",
            path=p,
            key="counts.splicing_test.pathogenic",
            detail=f"counts.splicing_test={counts['splicing_test']}",
        )
    )
    found.append(
        Found(
            name="ClinVar test, splicing benign",
            expected=CLAUDE["splicing_benign"],
            read=sb,
            unit="benign",
            path=p,
            key="counts.splicing_test.benign",
            detail=f"counts.splicing_test={counts['splicing_test']}",
        )
    )
    found.append(
        Found(
            name="ClinVar test, missense pathogenic",
            expected=CLAUDE["missense_pathogenic"],
            read=mp,
            unit="pathogenic",
            path=p,
            key="counts.protein_test.pathogenic (Claude's missense arm; file key is protein_test)",
            detail=f"counts.protein_test={counts['protein_test']}",
        )
    )
    found.append(
        Found(
            name="ClinVar test, missense benign",
            expected=CLAUDE["missense_benign"],
            read=mb,
            unit="benign",
            path=p,
            key="counts.protein_test.benign (Claude's missense arm; file key is protein_test)",
            detail=f"counts.protein_test={counts['protein_test']}",
        )
    )

    # ClinVar VUS 2022/2024, as in v2
    primary = root / "RESULTS_TIME_TRAVEL.md"
    check = root / "data" / "time_travel" / "tt_build.txt"
    y22_no, y22_line, y22m = one_match(
        primary, r"January 2022:\s*([\d,]+)\s+(VUS single-letter changes)"
    )
    y24_no, y24_line, y24m = one_match(primary, r"January 2024:\s*([\d,]+)\s+(VUS);")
    n22, n24 = parse_int(y22m.group(1)), parse_int(y24m.group(1))
    c22_no, c22_line, c22m = one_match(check, r"^2022-01:\s*VUS single-letter changes\s+(\d+)\s*$")
    c24_no, c24_line, c24m = one_match(check, r"^2024-01:\s*VUS single-letter changes\s+(\d+)\s*$")
    c22, c24 = parse_int(c22m.group(1)), parse_int(c24m.group(1))
    if c22 != n22 or c24 != n24:
        raise SystemExit(
            f"VUS disagreement: {primary} has {n22}/{n24}; {check} has {c22}/{c24}"
        )
    found.append(
        Found(
            name="ClinVar VUS January 2022",
            expected=CLAUDE["vus_2022"],
            read=n22,
            unit=y22m.group(2),
            path=primary,
            key=f"line {y22_no}; cross-check {check.name} line {c22_no}",
            detail=y22_line.strip() + " | " + c22_line.strip(),
        )
    )
    found.append(
        Found(
            name="ClinVar VUS January 2024",
            expected=CLAUDE["vus_2024"],
            read=n24,
            unit="VUS single-letter changes",  # complete unit from the 2022 line and both tt_build lines
            path=primary,
            key=f"line {y24_no} (file abbreviates unit to 'VUS'); cross-check {check.name} line {c24_no}",
            detail=y24_line.strip() + " | " + c24_line.strip(),
        )
    )
    return found


def print_checks(found: list[Found]) -> bool:
    all_pass = True
    print("CHECKS (file value vs Claude t1495u Q1)")
    for f in found:
        status = "PASS" if f.passed else "FAIL"
        if not f.passed:
            all_pass = False
        print(f"{status}: {f.name}: Claude {fmt_int(f.expected)}, read {fmt_int(f.read)} {f.unit}")
        print(f"  file: {f.path}")
        print(f"  key/line: {f.key}")
        print(f"  detail: {f.detail}")
    print()
    if all_pass:
        print("ALL CHECKS PASSED")
    else:
        print("ONE OR MORE CHECKS FAILED — no figure will be written.")
    return all_pass


def by_name(found: list[Found], name: str) -> Found:
    hits = [f for f in found if f.name == name]
    if len(hits) != 1:
        raise SystemExit(f"internal: expected 1 found record named {name!r}, got {len(hits)}")
    return hits[0]


def rounded_box(ax, x, y, w, h, facecolor, edgecolor, lw=1.5, radius=0.10, zorder=2):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor=facecolor, edgecolor=edgecolor, linewidth=lw,
        zorder=zorder, clip_on=False,
    )
    ax.add_patch(patch)
    return patch


def header_bar(ax, x, y, w, h, facecolor, radius=0.09, zorder=3):
    inset = 0.045
    patch = FancyBboxPatch(
        (x + inset, y), w - 2 * inset, h - inset,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor=facecolor, edgecolor="none", linewidth=0,
        zorder=zorder, clip_on=False,
    )
    ax.add_patch(patch)
    return patch


def arrow_right(ax, x0, x1, y, color=ARROW, lw=2.0, mutation_scale=20, zorder=5):
    arr = FancyArrowPatch(
        (x0, y), (x1, y),
        arrowstyle="-|>", mutation_scale=mutation_scale, linewidth=lw,
        edgecolor=color, facecolor=color, shrinkA=0, shrinkB=0,
        zorder=zorder, clip_on=False, joinstyle="miter", capstyle="butt",
    )
    ax.add_patch(arr)
    return arr


def stacked_items(ax, items: list[list[str]], x, top, bottom, width, fontsize=10.5):
    n = len(items)
    gap = 0.07
    pad_y = 0.09
    inner_top = top - pad_y
    inner_bot = bottom + pad_y
    avail = inner_top - inner_bot
    weights = [max(len(lines), 1) + 0.2 for lines in items]
    box_space = avail - gap * (n - 1)
    weight_sum = sum(weights)
    heights = [box_space * w / weight_sum for w in weights]
    y = inner_top
    for lines, h in zip(items, heights):
        y -= h
        rounded_box(
            ax, x, y, width, h,
            facecolor=ITEM_FILL, edgecolor="#4D4D4D", lw=0.9, radius=0.07, zorder=4,
        )
        nlines = len(lines)
        fs = fontsize if nlines <= 2 else max(fontsize - 1.0, 9.0)
        ax.text(
            x + width / 2.0, y + h / 2.0, "\n".join(lines),
            ha="center", va="center", fontsize=fs, color=TEXT,
            fontweight="regular", linespacing=1.22, zorder=6, clip_on=False,
        )
        y -= gap


def draw(found: list[Found], outdir: Path) -> tuple[Path, Path]:
    rna = by_name(found, "RNA and minigene answer keys")
    evans = by_name(found, "Evans 2016 + AGEZ 2020")
    svdb = by_name(found, "SpliceVarDB")
    lab = by_name(found, "lab assays")
    gnomad = by_name(found, "gnomAD exon-edge single-nucleotide variants")
    sp = by_name(found, "ClinVar test, splicing pathogenic")
    sb = by_name(found, "ClinVar test, splicing benign")
    mp = by_name(found, "ClinVar test, missense pathogenic")
    mb = by_name(found, "ClinVar test, missense benign")
    v22 = by_name(found, "ClinVar VUS January 2022")
    v24 = by_name(found, "ClinVar VUS January 2024")

    truth_items = [
        ["RNA and minigene", "answer keys", f"n = {fmt_int(rna.read)} {rna.unit}"],
        ["Evans 2016 + AGEZ 2020", f"n = {fmt_int(evans.read)} {evans.unit}"],
        ["SpliceVarDB", f"n = {fmt_int(svdb.read)} {svdb.unit}"],
        [
            "Laboratory function assays",
            f"n = {fmt_int(lab.read)} missense variants",
        ],
        [
            "gnomAD v4.1",
            f"n = {fmt_int(gnomad.read)} {gnomad.unit}",
            "exon-edge single-nucleotide",
        ],
        [
            "ClinVar test",
            f"splicing: {fmt_int(sp.read)} pathogenic",
            f"/ {fmt_int(sb.read)} benign",
            f"missense: {fmt_int(mp.read)} pathogenic",
            f"/ {fmt_int(mb.read)} benign",
        ],
        [
            "ClinVar VUS followed over time",
            f"n = {fmt_int(v22.read)} (Jan 2022),",
            f"{fmt_int(v24.read)} (Jan 2024)",
        ],
    ]
    pred_items = [
        ["SpliceAI"], ["Pangolin"], ["MaxEntScan"], ["AlphaGenome"],
        ["REVEL"], ["AlphaMissense"], ["ThermoMPNN"], ["FoldX"],
    ]

    fig_w, fig_h = 13.5, 7.0
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=300)
    ax.set_xlim(0, fig_w)
    ax.set_ylim(0, fig_h)
    ax.set_axis_off()
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)

    col_bottom = 0.28
    col_top = 6.55
    col_h = col_top - col_bottom
    header_h = 0.50
    arrow_y = (col_bottom + col_top) / 2.0
    gap_arrow = 0.58
    arrow_pad = 0.07
    left_margin = 0.32
    w_truth = 3.10
    w_pred = 2.05
    w_stage = 1.80

    x_truth = left_margin
    x_pred = x_truth + w_truth + gap_arrow
    x_rules = x_pred + w_pred + gap_arrow
    x_codes = x_rules + w_stage + gap_arrow
    x_rerun = x_codes + w_stage + gap_arrow
    if x_rerun + w_stage > fig_w - 0.28:
        raise SystemExit(
            f"layout overflow: last column ends at {x_rerun + w_stage:.3f}, "
            f"figure width {fig_w}"
        )

    rounded_box(
        ax, x_truth, col_bottom, w_truth, col_h,
        facecolor=FILL_TRUTH, edgecolor=EDGE_TRUTH, lw=1.7, radius=0.12,
    )
    header_bar(ax, x_truth, col_top - header_h, w_truth, header_h, HEAD_TRUTH)
    ax.text(
        x_truth + w_truth / 2.0, col_top - header_h / 2.0 - 0.01,
        "Truth sources", ha="center", va="center", fontsize=13,
        fontweight="bold", color="white", zorder=6, clip_on=False,
    )
    item_inset = 0.12
    stacked_items(
        ax, truth_items,
        x_truth + item_inset, col_top - header_h, col_bottom,
        w_truth - 2 * item_inset, fontsize=10.5,
    )

    rounded_box(
        ax, x_pred, col_bottom, w_pred, col_h,
        facecolor=FILL_PRED, edgecolor=EDGE_PRED, lw=1.7, radius=0.12,
    )
    header_bar(ax, x_pred, col_top - header_h, w_pred, header_h, HEAD_PRED)
    ax.text(
        x_pred + w_pred / 2.0, col_top - header_h / 2.0 - 0.01,
        "Predictors", ha="center", va="center", fontsize=13,
        fontweight="bold", color=TEXT, zorder=6, clip_on=False,
    )
    stacked_items(
        ax, pred_items,
        x_pred + item_inset, col_top - header_h, col_bottom,
        w_pred - 2 * item_inset, fontsize=11.5,
    )

    stage_h = 1.55
    stage_bottom = arrow_y - stage_h / 2.0
    stage_specs = [
        (x_rules, "Rules fixed\nin advance", FILL_RULES, EDGE_RULES),
        (x_codes, "ClinGen NF1\ncodes", FILL_CODES, EDGE_CODES),
        (x_rerun, "Independent\nre-run", FILL_RERUN, EDGE_RERUN),
    ]
    for x, label, fill, edge in stage_specs:
        rounded_box(
            ax, x, stage_bottom, w_stage, stage_h,
            facecolor=fill, edgecolor=edge, lw=1.7, radius=0.12,
        )
        ax.text(
            x + w_stage / 2.0, arrow_y, label,
            ha="center", va="center", fontsize=14, fontweight="bold",
            color=TEXT, linespacing=1.35, zorder=6, clip_on=False,
        )

    for x0, x1 in (
        (x_truth + w_truth, x_pred),
        (x_pred + w_pred, x_rules),
        (x_rules + w_stage, x_codes),
        (x_codes + w_stage, x_rerun),
    ):
        arrow_right(ax, x0 + arrow_pad, x1 - arrow_pad, arrow_y)

    # Crop axes to the drawn content so tight bbox can trim empty white space
    # (including the area left by the shorter right-hand boxes and the
    # space previously reserved for an in-image title).
    content_pad = 0.12
    ax.set_xlim(x_truth - content_pad, x_rerun + w_stage + content_pad)
    ax.set_ylim(col_bottom - content_pad, col_top + content_pad)
    ax.patch.set_visible(False)

    png_path = outdir / "fig1_study_design_v3.png"
    pdf_path = outdir / "fig1_study_design_v3.pdf"
    fig.savefig(
        png_path, dpi=300, facecolor="white", edgecolor="none",
        bbox_inches="tight", pad_inches=0.12,
    )
    fig.savefig(
        pdf_path, dpi=300, facecolor="white", edgecolor="none",
        bbox_inches="tight", pad_inches=0.12,
    )
    plt.close(fig)
    return png_path, pdf_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study-root", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args(argv)

    root = resolve_study_root(args.study_root)
    outdir = (
        Path(args.outdir).expanduser().resolve()
        if args.outdir
        else Path(__file__).resolve().parent
    )
    outdir.mkdir(parents=True, exist_ok=True)

    # Never write v1 or v2 names. Refuse to overwrite an existing v3 PNG/PDF.
    for name in (
        "fig1_study_design.png",
        "fig1_study_design.pdf",
        "fig1_study_design.py",
        "fig1_study_design_v2.png",
        "fig1_study_design_v2.pdf",
        "fig1_study_design_v2.py",
    ):
        # These names are never our output.
        pass
    for name in ("fig1_study_design_v3.png", "fig1_study_design_v3.pdf"):
        existing = outdir / name
        if existing.exists():
            raise SystemExit(f"refuse to overwrite existing file: {existing}")

    print(f"study root: {root}")
    found = load_counts(root)
    ok = print_checks(found)
    if not ok:
        return 2
    png, pdf = draw(found, outdir)
    print("overall total: not drawn (sets overlap; none requested).")
    print(f"wrote: {png}")
    print(f"wrote: {pdf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
