"""Local molecular dynamics around one residue of neurofibromin: wild type against one change.

For each site this module
  1. cuts a 20-angstrom sphere of protein (both copies) around the residue out of the cryo-EM
     structure 7PGR;
  2. builds the wild type and the changed protein, adds hydrogens, water and salt;
  3. holds the outer shell in place (alpha carbons beyond 12 angstrom from the site), so the piece
     keeps the shape the rest of the protein gives it, and lets the core move freely;
  4. simulates both with the Amber14 force field in OpenMM, for a wall-clock budget;
  5. measures what moved: flexibility of the core, the helix hydrogen bond at the site, helix content.

Limits: nanoseconds of motion show early strain. They do not show unfolding or degradation.
One run per state is a pilot; conclusions need three repeats.

Run from the project folder:
  python -m nf1study.md_local --hours 8                      all three sites, wild type then changed
  python -m nf1study.md_local --test --sites Ser2132Pro      short check that everything works
"""
import argparse
import csv
import json
import math
import string
import time
import traceback
from pathlib import Path

import numpy as np

from .structure_context import dihedral, helical

ROOT = Path(__file__).resolve().parents[2]
SITES = {  # name: (residue in MANE numbering, wild-type residue, new residue, classic name)
    "Ser2132Pro": (2132, "SER", "PRO", "p.Ser2111Pro in classic numbering"),
    "Arg1276Gln": (1276, "ARG", "GLN", "p.Arg1276Gln"),
    "Leu847Pro": (847, "LEU", "PRO", "p.Leu847Pro"),
}
R_OUTER, R_MOBILE = 20.0, 12.0          # angstrom
DT_PS, CHUNK = 0.004, 2500              # 4 fs steps; one frame every 10 ps
SOLVENT = ("HOH", "NA", "CL")


def read_heavy_atoms(cif):
    lines = Path(cif).read_text(errors="replace").splitlines()
    atoms, i = [], 0
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].startswith("_atom_site."):
            j, cols = i + 1, []
            while j < len(lines) and lines[j].startswith("_atom_site."):
                cols.append(lines[j].strip().split(".", 1)[1]); j += 1
            ix = {c: n for n, c in enumerate(cols)}
            cc, sc = ix.get("auth_asym_id", ix.get("label_asym_id")), ix.get("auth_seq_id", ix.get("label_seq_id"))
            while j < len(lines) and not lines[j].startswith(("#", "loop_", "_")):
                f = lines[j].split(); j += 1
                if len(f) < len(cols) or f[ix["group_PDB"]] != "ATOM" or f[ix["type_symbol"]] in ("H", "D"):
                    continue
                if "label_alt_id" in ix and f[ix["label_alt_id"]] not in (".", "?", "A"):
                    continue
                if "pdbx_PDB_model_num" in ix and f[ix["pdbx_PDB_model_num"]] != "1":
                    continue
                atoms.append((f[cc], int(f[sc]), f[ix["label_comp_id"]], f[ix["label_atom_id"]].strip('"'),
                              f[ix["type_symbol"]], float(f[ix["Cartn_x"]]), float(f[ix["Cartn_y"]]), float(f[ix["Cartn_z"]])))
            i = j
            continue
        i += 1
    return atoms


def cut_fragment(atoms, pos, out_pdb, chain="F"):
    """Write the sphere around (chain, pos) as a PDB in which every unbroken stretch is its own chain."""
    res = {}
    for a in atoms:
        res.setdefault((a[0], a[1]), []).append(a)
    ca = {k: next((x[5:8] for x in v if x[3] == "CA"), None) for k, v in res.items()}
    centre = ca[(chain, pos)]
    picked = {k for k, c in ca.items() if c and math.dist(c, centre) <= R_OUTER}
    segments = []
    for c in sorted({k[0] for k in res}):
        nums = sorted(n for (cc, n) in res if cc == c)
        keep = [(c, n) in picked for n in nums]
        for a in range(len(nums)):                      # close holes of one or two residues
            if not keep[a]:
                left = any(keep[b] and nums[a] - nums[b] == a - b for b in range(max(0, a - 2), a))
                right = any(keep[b] and nums[b] - nums[a] == b - a for b in range(a + 1, min(len(nums), a + 3)))
                keep[a] = left and right
        run = []
        for a, n in enumerate(nums):
            if keep[a] and run and n == run[-1] + 1:
                run.append(n)
            else:
                if run: segments.append((c, run))
                run = [n] if keep[a] else []
        if run: segments.append((c, run))
    segments = [s for s in segments if len(s[1]) >= 4 or (s[0] == chain and pos in s[1])]
    ids = string.ascii_uppercase + string.ascii_lowercase + string.digits
    segments = sorted(segments, key=lambda s: -len(s[1]))[:len(ids)]
    target_id, serial, out = None, 0, []
    for cid, (c, run) in zip(ids, segments):
        if c == chain and pos in run:
            target_id = cid
        for n in run:
            for a in res[(c, n)]:
                serial += 1
                name = a[3] if len(a[3]) == 4 or len(a[4]) == 2 else " " + a[3]
                out.append("ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s" % (
                    serial, name, a[2], cid, n, a[5], a[6], a[7], a[4]))
        out.append("TER")
    Path(out_pdb).write_text("\n".join(out + ["END"]) + "\n")
    return target_id, sum(len(s[1]) for s in segments), len(segments)


def pick_platform(mm):
    names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    return [n for n in ("Metal", "OpenCL", "CUDA", "CPU") if n in names]


def run_one(name, state, cif, out_dir, prod_seconds, test=False, max_ns=50.0):
    import openmm as mm
    from openmm import app, unit
    from pdbfixer import PDBFixer

    pos, wt, new, _ = SITES[name]
    out_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    frag = out_dir / "fragment_heavy_atoms.pdb"
    target, n_res, n_seg = cut_fragment(read_heavy_atoms(cif), pos, frag)
    fixer = PDBFixer(filename=str(frag))
    if state == "changed":
        fixer.applyMutations([f"{wt}-{pos}-{new}"], target)
    fixer.findMissingResidues(); fixer.missingResidues = {}
    fixer.findNonstandardResidues(); fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms(); fixer.addMissingAtoms()
    ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
    mod = app.Modeller(fixer.topology, fixer.positions)
    mod.addHydrogens(ff, pH=7.0)
    mod.addSolvent(ff, padding=1.0 * unit.nanometer, ionicStrength=0.15 * unit.molar)
    top = mod.topology
    x0 = np.array(mod.positions.value_in_unit(unit.nanometer))

    atoms = list(top.atoms())
    prot = [a.index for a in atoms if a.residue.name not in SOLVENT]
    def atom(chain_id, num, nm):
        for a in atoms:
            if a.residue.chain.id == chain_id and a.residue.id == str(num) and a.name == nm:
                return a.index
        return None
    site_ca = atom(target, pos, "CA")
    cas = [a for a in atoms if a.name == "CA" and a.residue.name not in SOLVENT]
    d = {a.index: 10 * float(np.linalg.norm(x0[a.index] - x0[site_ca])) for a in cas}
    core = [a for a in cas if d[a.index] <= R_MOBILE]
    shell = [a.index for a in cas if d[a.index] > R_MOBILE]

    system = ff.createSystem(top, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
                             constraints=app.HBonds, hydrogenMass=4 * unit.amu)
    def restraint(kname, k, idx):
        f = mm.CustomExternalForce(f"0.5*{kname}*periodicdistance(x,y,z,x0,y0,z0)^2")
        f.addGlobalParameter(kname, k)
        for p in ("x0", "y0", "z0"): f.addPerParticleParameter(p)
        for i in idx: f.addParticle(i, [float(v) for v in x0[i]])
        system.addForce(f)
    restraint("k_shell", 1000.0, shell)
    restraint("k_eq", 1000.0, [i for i in prot if atoms[i].element is not None and atoms[i].element.symbol != "H"])
    system.addForce(mm.MonteCarloBarostat(1 * unit.bar, 300 * unit.kelvin))

    sim, platform_name = None, None
    for pname in pick_platform(mm):
        try:
            integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, DT_PS * unit.picoseconds)
            props = {"Precision": "single"} if pname in ("Metal", "OpenCL") else {}
            s = app.Simulation(top, system, integ, mm.Platform.getPlatformByName(pname), props)
            s.context.setPositions(mod.positions)
            s.minimizeEnergy(maxIterations=100 if test else 3000)
            s.context.setVelocitiesToTemperature(300 * unit.kelvin, 7)
            s.step(50 if test else 12500)                       # 50 ps with every heavy atom held
            e = s.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            if not math.isfinite(e):
                raise RuntimeError("energy is not finite")
            sim, platform_name = s, pname
            break
        except Exception as err:                                 # try the next platform
            print(f"   platform {pname} not usable: {str(err)[:120]}")
    if sim is None:
        raise RuntimeError("no usable OpenMM platform")
    sim.context.setParameter("k_eq", 0.0)
    bench = 20 if test else 2500
    t0 = time.time(); sim.step(bench); per_step = (time.time() - t0) / bench
    ns_per_day = DT_PS / 1000 / per_step * 86400
    chunk = 50 if test else CHUNK
    left = prod_seconds - (time.time() - t_start)
    n_chunks = 3 if test else int(max(20, min(left / (per_step * chunk), max_ns * 1000 / (DT_PS * chunk))))
    print(f"   {name} {state}: {n_res} residues in {n_seg} pieces, {len(atoms)} atoms, {platform_name}, "
          f"{ns_per_day:.0f} ns/day, planning {n_chunks * chunk * DT_PS / 1000:.2f} ns", flush=True)

    sub = app.Modeller(top, mod.positions)
    sub.delete([r for r in sub.topology.residues() if r.name in SOLVENT])
    with open(out_dir / "protein_start.pdb", "w") as f:
        app.PDBFile.writeFile(sub.topology, unit.Quantity(x0[prot], unit.nanometer), f, keepIds=True)
    dcd_file = open(out_dir / "protein_motion.dcd", "wb")
    dcd = app.DCDFile(dcd_file, sub.topology, DT_PS * unit.picoseconds, interval=chunk)

    win = [n for n in range(pos - 6, pos + 7)]
    bb = {n: tuple(atom(target, n, k) for k in ("N", "CA", "C")) for n in range(pos - 7, pos + 8)}
    n_site, o_back = atom(target, pos, "N"), atom(target, pos - 4, "O")
    core_idx = [a.index for a in core]
    frames, hb, hel, log = [], [], [], []
    for c in range(n_chunks):
        sim.step(chunk)
        st = sim.context.getState(getPositions=True, getEnergy=True)
        x = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        dcd.writeModel(unit.Quantity(x[prot], unit.nanometer))
        frames.append(x[core_idx].copy())
        if n_site is not None and o_back is not None:
            hb.append(10 * float(np.linalg.norm(x[n_site] - x[o_back])))
        flags = []
        for n in win:
            a, b, cc = bb.get(n - 1), bb.get(n), bb.get(n + 1)
            if a and b and cc and None not in a + b + cc:
                phi = dihedral(x[a[2]], x[b[0]], x[b[1]], x[b[2]]); psi = dihedral(x[b[0]], x[b[1]], x[b[2]], x[cc[0]])
                flags.append(helical(phi, psi))
        hel.append(sum(flags) / len(flags) if flags else float("nan"))
        log.append(((c + 1) * chunk * DT_PS / 1000, st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)))
    dcd_file.close()

    fr = np.array(frames); skip = len(fr) // 5 if len(fr) >= 10 else 0
    use = fr[skip:]
    rmsf = 10 * np.sqrt(((use - use.mean(axis=0)) ** 2).sum(axis=2).mean(axis=0))
    near = [k for k, a in enumerate(core) if a.residue.chain.id == target and abs(int(a.residue.id) - pos) <= 4]
    result = {
        "site": name, "state": state, "residue_at_site": atoms[site_ca].residue.name, "platform": platform_name,
        "atoms": len(atoms), "residues_in_fragment": n_res, "pieces": n_seg, "core_residues": len(core),
        "ns_per_day": round(ns_per_day, 1), "simulated_ns": round(n_chunks * chunk * DT_PS / 1000, 3),
        "frames": len(fr), "core_flexibility_A": round(float(rmsf.mean()), 3),
        "site_window_flexibility_A": round(float(rmsf[near].mean()), 3) if near else None,
        "core_drift_A": round(10 * float(np.sqrt(((fr[-1] - fr[0]) ** 2).sum(axis=1).mean())), 3),
        "helix_bond_mean_A": round(float(np.mean(hb[skip:])), 3) if hb else None,
        "helix_bond_kept_fraction": round(float(np.mean([v <= 3.5 for v in hb[skip:]])), 3) if hb else None,
        "helix_content_window": round(float(np.nanmean(hel[skip:])), 3),
        "minutes": round((time.time() - t_start) / 60, 1),
    }
    (out_dir / "analysis.json").write_text(json.dumps(result, indent=1))
    with open(out_dir / "energy_log.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["ns", "potential_energy_kJ_per_mol"]); w.writerows(log)
    return result


def write_summary(base):
    rows = [json.loads(p.read_text()) for p in sorted(base.glob("*/analysis.json"))]
    if rows:
        with open(base / "summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", nargs="+", default=list(SITES), choices=list(SITES))
    ap.add_argument("--hours", type=float, default=8.0)
    ap.add_argument("--cif", default=str(ROOT / "data" / "structures" / "7PGR.cif"))
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    base = ROOT / "data" / ("md_test" if a.test else "md")
    per_run = a.hours * 3600 / (2 * len(a.sites))
    print(f"{len(a.sites) * 2} runs, about {per_run / 60:.0f} minutes each. Results in {base}", flush=True)
    for name in a.sites:
        for state in ("wild_type", "changed"):
            out = base / f"{name}_{state}"
            if (out / "analysis.json").exists() and not a.test:
                print(f"   {name} {state}: already done, skipped"); continue
            try:
                r = run_one(name, state, a.cif, out, per_run, test=a.test)
                print(f"   done in {r['minutes']} min: flexibility at the site {r['site_window_flexibility_A']} A, "
                      f"helix bond kept {r['helix_bond_kept_fraction']}", flush=True)
            except Exception:
                out.mkdir(parents=True, exist_ok=True)
                (out / "error.txt").write_text(traceback.format_exc())
                print(f"   {name} {state}: FAILED, see {out / 'error.txt'}", flush=True)
            write_summary(base)
    print("All runs finished.")


if __name__ == "__main__":
    main()
