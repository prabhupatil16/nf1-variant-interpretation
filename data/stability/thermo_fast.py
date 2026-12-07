"""ThermoMPNN default model, whole-chain saturation scan, results collected in lists (same model and
featurisation as analysis/custom_inference.py; only the table building is changed for speed)."""
import os, sys, csv, torch
from omegaconf import OmegaConf
from pathlib import Path
# ThermoMPNN checkout: THERMOMPNN_DIR, else the copy in the study folder
TD = os.environ.get("THERMOMPNN_DIR") or str(Path(__file__).resolve().parents[2] / "ThermoMPNN")
sys.path.insert(0, TD); sys.path.insert(0, TD + "/analysis")
from datasets import Mutation
from protein_mpnn_utils import alt_parse_PDB
from thermompnn_benchmarking import get_trained_model
from SSM import get_ssm_mutations

pdb, out = sys.argv[1], sys.argv[2]
config = {'training': {'num_workers': 8, 'learn_rate': 0.001, 'epochs': 100, 'lr_schedule': True},
          'model': {'hidden_dims': [64, 32], 'subtract_mut': True, 'num_final_layers': 2, 'freeze_weights': True,
                    'load_pretrained': True, 'lightattn': True, 'lr_schedule': True}}
cfg = OmegaConf.merge(OmegaConf.load(TD + "/local.yaml"), OmegaConf.create(config))
cfg.platform.thermompnn_dir = TD
model = get_trained_model(model_name=TD + "/models/thermoMPNN_default.pt", config=cfg, override_custom=True).eval()
p = alt_parse_PDB(pdb, "A")
muts = []
for m in get_ssm_mutations(p[0]):
    if m is None:
        muts.append(None); continue
    m = m.strip()
    muts.append(Mutation(position=int(m[1:-1]), wildtype=m[0], mutation=m[-1], ddG=None, pdb=p[0]['name']))
with torch.no_grad():
    pred, _ = model(p, muts)
# map sequence index -> residue number from the PDB (ThermoMPNN positions are 0-based along the parsed sequence)
nums = []
for l in open(pdb):
    if l.startswith("ATOM") and l[12:16].strip() == "CA":
        nums.append(int(l[22:26]))
with open(out, "w", newline="") as f:
    w = csv.writer(f); w.writerow(["position_index", "residue_number", "wildtype", "mutation", "ddG_pred"])
    for m, o in zip(muts, pred):
        if m is not None:
            w.writerow([m.position, nums[m.position] if m.position < len(nums) else "", m.wildtype, m.mutation, round(o["ddG"].item(), 4)])
print("rows written", sum(1 for x in muts if x is not None), "CA count", len(nums), "sequence length", len(p[0]['seq']))
