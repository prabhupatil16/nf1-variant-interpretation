"""FoldX on a list of missense variants, on the structures already repaired for the 68 lab-tested variants.

Plan: PLAN_UNSEEN_TEST.md. Stability: the whole 7PGR chain (MANE numbering, 1 run). Binding: 6OB2 (GAP domain
with KRAS, chains A,B) and 6V65 (SPRED1 A,B and KRAS B,C), classic numbering, 3 runs; binding change =
interaction energy of the mutant model minus the matching wild-type model, mean over runs.
Positive = less stable / weaker binding, kcal/mol.

Each worker keeps its own folders with one copy of each repaired structure and runs one variant per FoldX call,
so every output belongs to exactly one variant. The mutant model is opened to confirm the swap. Results are
appended as they come, and a re-run skips variants already done.

Run on the Mac:  python run_foldx_list.py --list data/unseen/missense_for_foldx.csv --out data/unseen/foldx_unseen.csv
"""
import argparse
import csv
import os
import shutil
import statistics
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
FX_DIR = ROOT / "external" / "foldxproMacOsSilicon"
FX = FX_DIR / "foldxpro20261231"
W = ROOT / "data" / "stability" / "foldx" / "work"
STRUCTS = {
    "whole_chain": {"pdb": W / "whole_chain" / "nf1_7PGR_N_Repair.pdb", "chain": "A", "numbering": "mane_residue", "runs": 1, "pairs": []},
    "kras_6OB2": {"pdb": W / "gap_kras" / "6OB2_AB_Repair.pdb", "chain": "B", "numbering": "classic_residue", "runs": 3, "pairs": ["A,B"]},
    "spred1_kras_6V65": {"pdb": W / "gap_spred1" / "6V65_ABC_Repair.pdb", "chain": "B", "numbering": "classic_residue", "runs": 3, "pairs": ["A,B", "B,C"]},
}
THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
         "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
         "TYR": "Y", "VAL": "V"}
COLS = ["name", "arm", "hgvs_p", "structure", "foldx_code", "ddg", "n_runs", "model_has_swap", "binding_AB", "binding_BC", "error"]
LOCK = threading.Lock()


def residues(pdb, chain):
    out = {}
    with open(pdb) as f:
        for l in f:
            if l.startswith("ATOM") and l[21] == chain:
                out[int(l[22:26])] = THREE.get(l[17:20], "?")
    return out


def fxout(path):
    rows, head = [], None
    if not Path(path).exists():
        return rows
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f and f[0] == "Pdb":
            head = f
            continue
        if head and len(f) == len(head) and f[0].strip():
            rows.append(dict(zip(head, f)))
    return rows


def sh(cmd, cwd, log):
    with open(log, "a") as lf:
        return subprocess.run(cmd, cwd=str(cwd), stdout=lf, stderr=subprocess.STDOUT, timeout=7200).returncode


def clear(folder, stem):
    for f in folder.iterdir():
        n = f.name
        if f.is_file() and (n.startswith(("Dif_", "Average_", "Raw_", "PdbList_", "Interaction_", "Indiv_energies_", "Summary_", "WT_"))
                            or (n.startswith(stem + "_") and n.endswith(".pdb"))):
            f.unlink()


def one(job, folder):
    cfg = STRUCTS[job["structure"]]
    pdb = cfg["pdb"].name
    stem = pdb[:-4]
    log = folder / "foldx.log"
    clear(folder, stem)
    (folder / "individual_list.txt").write_text(job["foldx_code"] + ";\n")
    code = sh([str(FX), "--command=BuildModel", f"--pdb={pdb}", "--mutant-file=individual_list.txt",
               f"--numberOfRuns={cfg['runs']}"], folder, log)
    rows = fxout(folder / f"Dif_{stem}.fxout")
    if not rows:
        return {"error": f"BuildModel gave no result (exit {code})"}
    out = {"ddg": round(statistics.mean(float(r["total energy"]) for r in rows), 3), "n_runs": len(rows)}
    model = folder / (f"{stem}_1.pdb" if cfg["runs"] == 1 else f"{stem}_1_0.pdb")
    got = residues(model, cfg["chain"]).get(job["pos"]) if model.exists() else None
    out["model_has_swap"] = "" if got is None else int(got == job["alt"])
    for pair in cfg["pairs"]:
        diffs = []
        for r in range(cfg["runs"]):
            vals = []
            for prefix in ("", "WT_"):
                f = f"{prefix}{stem}_1_{r}.pdb"
                tag = f"{f[:-4]}_{pair.replace(',', '')}"
                sh([str(FX), "--command=AnalyseComplex", f"--pdb={f}", f"--analyseComplexChains={pair}", f"--output-file={tag}"], folder, log)
                t = fxout(folder / f"Interaction_{tag}_AC.fxout")
                vals.append(float(t[0]["Interaction Energy"]) if t else None)
            if None not in vals:
                diffs.append(vals[0] - vals[1])
        out["binding_" + pair.replace(",", "")] = round(statistics.mean(diffs), 3) if diffs else ""
        if not diffs:
            out["error"] = (out.get("error", "") + f" no interaction energy for {pair}").strip()
    return out


def jobs_from(list_path):
    res = {k: residues(v["pdb"], v["chain"]) for k, v in STRUCTS.items()}
    jobs, skipped = [], 0
    with open(list_path, newline="") as f:
        for r in csv.DictReader(f):
            for s, cfg in STRUCTS.items():
                pos = int(r[cfg["numbering"]])
                if res[s].get(pos) == r["ref_aa"]:
                    jobs.append({"name": r["name"], "arm": r["arm"], "hgvs_p": r["hgvs_p"], "structure": s, "pos": pos,
                                 "alt": r["alt_aa"], "foldx_code": f"{r['ref_aa']}{cfg['chain']}{pos}{r['alt_aa']}"})
                elif s == "whole_chain":
                    skipped += 1
    return jobs, skipped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=0)
    a = ap.parse_args()
    out_path = Path(a.out).resolve()
    jobs, skipped = jobs_from(Path(a.list).resolve())
    done = set()
    if out_path.exists():
        with open(out_path, newline="") as f:
            done = {(r["name"], r["structure"]) for r in csv.DictReader(f) if not r["error"]}
    todo = [j for j in jobs if (j["name"], j["structure"]) not in done]
    n = a.workers or max(2, min(12, (os.cpu_count() or 4) - 2))
    print(f"FoldX: {len(jobs)} jobs ({len(todo)} to do; {skipped} variants not in the whole-chain structure); {n} workers", flush=True)
    base = out_path.parent / "foldx_workers"
    folders = []
    for i in range(n):
        fs = {}
        for s, cfg in STRUCTS.items():
            d = base / f"w{i:02d}" / s
            d.mkdir(parents=True, exist_ok=True)
            for src in (cfg["pdb"], FX_DIR / "rotabase.txt"):
                if not (d / src.name).exists():
                    shutil.copy2(src, d / src.name)
            if (FX_DIR / "molecules").is_dir() and not (d / "molecules").exists():
                shutil.copytree(FX_DIR / "molecules", d / "molecules")
            fs[s] = d
        folders.append(fs)
    new = not out_path.exists()
    with open(out_path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        if new:
            w.writeheader()
    lists = [todo[i::n] for i in range(n)]
    t0, count = time.time(), [0]

    def worker(i):
        for job in lists[i]:
            try:
                res = one(job, folders[i][job["structure"]])
            except Exception as e:      # keep going; the row records the problem
                res = {"error": repr(e)[:200]}
            row = {k: job.get(k, "") for k in ("name", "arm", "hgvs_p", "structure", "foldx_code")}
            row.update({k: res.get(k, "") for k in ("ddg", "n_runs", "model_has_swap", "binding_AB", "binding_BC", "error")})
            with LOCK:
                with open(out_path, "a", newline="") as f:
                    csv.DictWriter(f, fieldnames=COLS).writerow(row)
                count[0] += 1
                if count[0] % 20 == 0 or count[0] == len(todo):
                    rate = count[0] / max(1e-9, time.time() - t0) * 60
                    print(f"  FoldX {count[0]}/{len(todo)} done, about {(len(todo) - count[0]) / max(rate, 1e-9):.0f} min left", flush=True)

    with ThreadPoolExecutor(max_workers=n) as ex:
        list(ex.map(worker, range(n)))
    print(f"FoldX finished: results in {out_path.name}", flush=True)


if __name__ == "__main__":
    main()
