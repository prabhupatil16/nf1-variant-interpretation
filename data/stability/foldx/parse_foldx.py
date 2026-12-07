"""Collect FoldX results per variant (BuildModel Dif/Average total energy; AnalyseComplex interaction energy,
mutant minus wild type, mean of 3 runs). Positive = less stable / weaker binding (kcal/mol)."""
import csv, glob, os, statistics as st
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), "work")

def table(path):
    rows = []; head = None
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if f and f[0] == "Pdb": head = f; continue
        if head and len(f) == len(head) and f[0].strip(): rows.append(dict(zip(head, f)))
    return rows

def muts(path):
    return [m.strip().rstrip(";") for m in open(path) if m.strip()]

out = {}
# whole chain, 1 run: Dif rows in mutation order
ms = muts(f"{W}/whole_chain/individual_list_7PGR.txt")
dif = table(f"{W}/whole_chain/Dif_nf1_7PGR_N_Repair.fxout")
for i, m in enumerate(ms):
    assert dif[i]["Pdb"].endswith(f"_{i+1}.pdb"), (i, dif[i]["Pdb"])
    out.setdefault(("mane", int(m[2:-1]), m[-1]), {})["foldx_whole_chain"] = round(float(dif[i]["total energy"]), 3)

def complex_job(d, pdb, lst, pair, label):
    ms = muts(f"{W}/{d}/{lst}")
    avg = table(f"{W}/{d}/Average_{pdb}.fxout")
    for k, m in enumerate(ms, 1):
        key = ("classic", int(m[2:-1]), m[-1])
        rec = out.setdefault(key, {})
        a = [r for r in avg if r["Pdb"].endswith(f"_{k}.pdb")]
        if a and label.startswith("kras"):
            rec[f"foldx_in_{pdb.split('_')[0]}"] = round(float(a[0]["total energy"]), 3)
        diffs = []
        for r in range(3):
            mu = table(f"{W}/{d}/Interaction_{pdb}_{k}_{r}_{pair}_AC.fxout")
            wt = table(f"{W}/{d}/Interaction_WT_{pdb}_{k}_{r}_{pair}_AC.fxout")
            diffs.append(float(mu[0]["Interaction Energy"]) - float(wt[0]["Interaction Energy"]))
        rec[f"binding_{label}"] = round(st.mean(diffs), 3)
        rec[f"binding_{label}_sd"] = round(st.pstdev(diffs), 3)

complex_job("gap_kras", "6OB2_AB_Repair", "individual_list_6OB2.txt", "AB", "kras_6OB2")
complex_job("gap_spred1", "6V65_ABC_Repair", "individual_list_6V65.txt", "AB", "spred1_6V65")
complex_job("gap_kras_b", "6V65_ABC_Repair", "individual_list_6V65.txt", "BC", "kras_6V65")

cols = ["numbering", "residue", "mutation", "foldx_whole_chain", "foldx_in_6OB2", "binding_kras_6OB2", "binding_kras_6OB2_sd",
        "binding_spred1_6V65", "binding_spred1_6V65_sd", "binding_kras_6V65", "binding_kras_6V65_sd"]
with open(os.path.join(os.path.dirname(W), "foldx_results.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(cols)
    for (num, pos, mt), rec in sorted(out.items()):
        w.writerow([num, pos, mt] + [rec.get(c, "") for c in cols[3:]])
print("rows", len(out))
