"""Stage F (order of magnitude only): zero-point smearing of a collapse threshold versus PBH abundance.

Writes results/pbh_estimates.json.  Inputs that are assumptions, not results, are
listed under "assumptions"; N_width is read from the Choptuik calibration when it
exists (otherwise 1) and is only indicative for a matter-era collapse.
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ncc import pbh  # noqa: E402

n_width = 1.0
src = "placeholder N = 1"
for nres in (1600, 800, 400):
    f = ROOT / "results" / "choptuik" / f"G_width_s0.2_N{nres}.json"
    if f.exists():
        n_width = json.loads(f.read_text())["N_width"]
        src = f"Choptuik null-cone calibration, N = {nres} grid points"
        break

out = {"constants": {"l_P_m": pbh.L_PLANCK, "m_P_kg": pbh.M_PLANCK},
       "N_width": n_width, "N_width_source": src,
       "assumptions": [
           "L_0 is the Hubble radius at horizon entry of the region, R_H = 2 G M_H / c^2",
           "PBH mass M = f M_H with f in {0.15, 1}",
           "primordial rms amplitude sigma in {0.01, 0.03, 0.1}",
           "one-loop shift coefficient c_shift = 1 (order of magnitude)",
           "N_width from a massless-scalar type-II calibration; a massive oscillating field with m >> H is in the type-I regime",
       ]}

masses = {}
for m_g in (1e19, 1e20):
    m = m_g * 1e-3
    row = {"r_s_m": pbh.schwarzschild_radius(m), "lP_over_rs": pbh.L_PLANCK / pbh.schwarzschild_radius(m),
           "eps_hor": pbh.eps_horizon(m), "cases": []}
    for f in (0.15, 1.0):
        mh = m / f
        e0 = pbh.eps0(mh)
        h = pbh.hubble_from_horizon_mass(mh)
        case = {"f": f, "M_H_g": mh * 1e3, "H_per_s": h, "hbar_H_eV": pbh.HBAR * h / 1.602176634e-19,
                "R_H_m": pbh.schwarzschild_radius(mh), "eps0": e0, "width_in_delta": n_width * e0,
                "sigma": []}
        for sig in (0.01, 0.03, 0.1):
            entry = {"sigma": sig, "occupation_number": pbh.occupation_number(sig, n_width, e0)}
            for model in ("md_sigma5", "md_sigma13_2", "gaussian"):
                entry[model] = pbh.beta_relative_change(sig, n_width, e0, model)
            case["sigma"].append(entry)
        # type-II tail (radiation-like): fraction of the delta-distribution within the smeared layer
        gam = 0.36
        case["typeII_radiation_like"] = {
            "gamma": gam, "M_q_over_M_H": (n_width * e0) ** gam,
            "M_q_g": mh * 1e3 * (n_width * e0) ** gam,
            "fraction_of_collapsing_regions_in_layer_sigma0.03": n_width * e0 * 0.45 / 0.03 ** 2}
        row["cases"].append(case)
    masses[f"{m_g:.0e} g"] = row
out["pbh"] = masses

# generic table: where does fine tuning stop being meaningful?
tab = []
for name, l0 in (("1 fm", 1e-15), ("1e-10 m (R_H for M_H ~ 1e20 g)", 1.5e-10), ("1 mm", 1e-3), ("1 m", 1.0),
                 ("3 km (r_s of the Sun)", 2953.0), ("1 AU", 1.496e11)):
    for gam, label in ((0.374, "scalar field"), (0.3558, "radiation fluid"), (0.25, "vacuum, Teukolsky/Nakamura families (family dependent)")):
        q = pbh.quantum_scale(l0, gam, n_width)
        tab.append({"L0": name, "L0_m": l0, "gamma": gam, "system": label, **{k: float(v) for k, v in q.items()},
                    "echoes_before_smearing_scalar": float(q["tau_q"] / 3.4453) if gam == 0.374 else None,
                    "echoes_to_planck_scalar": float(q["tau_planck"] / 3.4453) if gam == 0.374 else None})
out["fine_tuning_limit"] = tab

(ROOT / "results" / "pbh_estimates.json").write_text(json.dumps(out, indent=1))
for k, v in masses.items():
    c = v["cases"][0]
    s = c["sigma"][1]
    print(k, "r_s = %.3e m, eps_hor = %.2e | f=0.15: eps0 = %.2e, width in delta = %.2e, n_occ = %.1e, "
             "dbeta/beta (sigma^5) = %.1e, gaussian: var %.1e shift %.1e"
          % (v["r_s_m"], v["eps_hor"], c["eps0"], c["width_in_delta"], s["occupation_number"],
             s["md_sigma5"]["variance"], s["gaussian"]["variance"], s["gaussian"]["shift"]))
for t in tab:
    if t["gamma"] == 0.374:
        print("L0 = %-32s L_q = %.2e m = %.1e l_P, M_q = %.2e kg, P(Planck) = %.1e, echoes %.1f of %.1f"
              % (t["L0"], t["L_q_m"], t["L_q_over_lP"], t["M_q_kg"], t["prob_reach_planck_scale"],
                 t["echoes_before_smearing_scalar"], t["echoes_to_planck_scalar"]))
