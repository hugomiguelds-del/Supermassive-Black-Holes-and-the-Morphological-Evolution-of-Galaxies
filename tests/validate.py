#!/usr/bin/env python3
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from generate_runs import make_runs, unit_axis

cfg=json.loads(Path("config/experiment.json").read_text())
runs=make_runs(cfg)
jet_runs=[r for r in runs if r["kind"]=="jet"]
assert len(jet_runs)==12
assert len([r for r in runs if r["kind"]=="control"])==1
for tier in cfg["jet"]["energy_erg"]:
    subset=[r for r in jet_runs if r["energy_tier"]==tier]
    energies={r["total_two_lobe_energy_erg"] for r in subset}
    powers={r["total_mean_power_erg_s"] for r in subset}
    assert len(energies)==1 and len(powers)==1
    for r in subset:
        v=r["jet_axis_unit_vector"]
        assert abs(sum(x*x for x in v)-1.0)<1e-12
        assert abs(r["energy_per_lobe_erg"]*2-r["total_two_lobe_energy_erg"])<1e-6*r["total_two_lobe_energy_erg"]
assert unit_axis(0)==[0.0,0.0,1.0]
assert abs(unit_axis(90)[0]-1.0)<1e-12
mg=cfg["initial_conditions"]["gas_disk_Msun"]*1.98847e33
vc=220.0e5
ebind=0.5*mg*vc*vc
print(f"Run manifests: {len(runs)} (12 jet cases + 1 shared no-jet control)")
print(f"Binding-energy proxy at 220 km/s: {ebind:.4e} erg")
print("All manifest consistency tests: PASS")
print("This validates configuration logic only, not GIZMO physics or numerical convergence.")
