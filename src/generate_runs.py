#!/usr/bin/env python3
"""Generate a reproducible ABEG-S1 run matrix.

This generates JSON run manifests only. It does NOT generate GIZMO ICs,
parameterfiles, compile GIZMO, or implement a hydrodynamic jet source.
"""
import argparse, json, math
from pathlib import Path

MSUN_G = 1.98847e33
KMS_TO_CMS = 1.0e5
MYR_S = 1.0e6 * 365.25 * 24.0 * 3600.0

def unit_axis(theta_deg):
    t = math.radians(theta_deg)
    # Galaxy angular momentum is +z. theta=0 is perpendicular to disk.
    return [math.sin(t), 0.0, math.cos(t)]

def make_runs(cfg):
    jet = cfg["jet"]
    duration_s = jet["duration_Myr"] * MYR_S
    runs = []
    for tier, energy in jet["energy_erg"].items():
        power = energy / duration_s
        for angle in jet["angles_deg"]:
            axis = unit_axis(angle)
            runs.append({
                "run_id": f"S1_{tier}_theta{angle:02d}",
                "kind": "jet",
                "energy_tier": tier,
                "theta_deg": angle,
                "jet_axis_unit_vector": axis,
                "counter_jet_axis_unit_vector": [-x for x in axis],
                "total_two_lobe_energy_erg": energy,
                "energy_per_lobe_erg": energy/2.0,
                "total_mean_power_erg_s": power,
                "mean_power_per_lobe_erg_s": power/2.0,
                "duration_Myr": jet["duration_Myr"],
                "bh_mass_Msun": cfg["black_hole"]["physical_mass_Msun"],
                "a_star": cfg["black_hole"]["spin_a_star"],
                "spin_fixed": True,
                "same_energy_profile_across_angles": True,
                "requires_gizmo_jet_hook": True
            })
    runs.append({
        "run_id":"S1_control_nojet",
        "kind":"control",
        "total_two_lobe_energy_erg":0.0,
        "duration_Myr":jet["duration_Myr"],
        "bh_mass_Msun":cfg["black_hole"]["physical_mass_Msun"],
        "a_star":cfg["black_hole"]["spin_a_star"],
        "spin_fixed":True,
        "requires_gizmo_jet_hook":False
    })
    return runs

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--config",default="config/experiment.json")
    ap.add_argument("--out",default="runs")
    args=ap.parse_args()
    cfg=json.loads(Path(args.config).read_text())
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    runs=make_runs(cfg)
    for r in runs:
        (out/(r["run_id"]+".json")).write_text(json.dumps(r,indent=2))
    (out/"run_matrix.json").write_text(json.dumps(runs,indent=2))
    print(f"Generated {len(runs)} run manifests in {out}")
    print("NOTE: these are not GIZMO parameterfiles or simulation outputs.")

if __name__=="__main__":
    main()
