#!/usr/bin/env python3
"""Combine fe_analysis.py and structure_analysis.py outputs across compositions.

usage: python summarize.py ANALYSIS_DIR
   reads  ANALYSIS_DIR/fe_results.json and ANALYSIS_DIR/structure_results.json
   writes ANALYSIS_DIR/summary.csv, summary.md and ideal_mixing.json

Ideal-mixing test (README challenge): if the particle had no preference, the shell
composition would equal the bulk one (x_shell = x_bulk).  A preference that does
not depend on composition (ideal competitive adsorption of two species on the same
sites) gives x_shell = K x_b / (1 + (K - 1) x_b) with one constant selectivity K.
K is fitted over the mixtures; a composition trend in the per-point selectivity
S = [x_s/(1-x_s)] / [x_b/(1-x_b)] (slope of ln S vs x_b) signals non-ideal behaviour.
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import curve_fit

KJ = 4.184


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    d = sys.argv[1]
    fe = {r["comp"]: r for r in json.load(open(os.path.join(d, "fe_results.json")))}
    stp = os.path.join(d, "structure_results.json")
    st = {r["comp"]: r for r in json.load(open(stp))} if os.path.exists(stp) else {}
    comps = sorted(set(fe) | set(st))
    rows = []
    for c in comps:
        f, s = fe.get(c, {}), st.get(c, {})
        A = s.get("shell_A_proximal", {})
        B = s.get("shell_B_SiO_rdf", {})
        hb = s.get("hbonds_per_site", {})
        rows.append(dict(
            comp=c, x_EtOH=c / 10,
            dG_elec=f.get("dG_elec"), dG_elec_err=f.get("dG_elec_err"),
            dG_vdW=f.get("dG_vdW"), dG_vdW_err=f.get("dG_vdW_err"),
            dG_solv=f.get("dG_solv"), dG_solv_err=f.get("dG_solv_err"),
            dG_solv_BAR=f.get("dG_solv_BAR"), dG_solv_BAR_err=f.get("dG_solv_BAR_err"),
            E_coul_NS=f.get("E_coul_NS"), LR_ratio=f.get("LR_ratio"), E_LJ_NS_q0=f.get("E_LJ_NS_q0"),
            x_bulk=s.get("x_bulk"), x_shell_A=A.get("x_shell"), dx_A=A.get("dx"), dx_A_err=A.get("dx_err"),
            S_A=A.get("selectivity"), cut_A=A.get("cut"), nW_shell_A=A.get("nW"), nE_shell_A=A.get("nE"),
            x_shell_B=B.get("x_shell"), dx_B=B.get("dx"), dx_B_err=B.get("dx_err"), cut_B=B.get("cut"),
            KB_G_NW=s.get("KB_G_NW"), KB_G_NE=s.get("KB_G_NE"), KB_nu_EtOH=s.get("KB_nu_EtOH"),
            hb_don_W=hb.get("hb_don_W"), hb_don_E=hb.get("hb_don_E"),
            hb_acc_W=hb.get("hb_acc_W"), hb_acc_E=hb.get("hb_acc_E"),
            cn_Oh_W=s.get("cn_Oh_W"), cn_Oh_E=s.get("cn_Oh_E"),
            P1_water_shell=(s.get("orient_water") or {}).get("P1_shell"),
            P1_ethanol_shell=(s.get("orient_ethanol") or {}).get("P1_shell"),
            q_water_shell=s.get("q_water_shell"), q_water_bulk=s.get("q_water_bulk"),
            density_bulk=s.get("density_bulk_gcc"), eps_estimate=s.get("eps_estimate")))
    keys = list(rows[0].keys())
    with open(os.path.join(d, "summary.csv"), "w") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join("" if r[k] is None else (f"{r[k]:.5g}" if isinstance(r[k], float) else str(r[k]))
                              for k in keys) + "\n")

    # ---- ideal-mixing test
    mix = [r for r in rows if r["x_shell_A"] is not None and 0 < (r["x_bulk"] or 0) < 1]
    ideal = {}
    if len(mix) >= 3:
        xb = np.array([r["x_bulk"] for r in mix])
        for lab, key, ekey in (("A_proximal", "x_shell_A", "dx_A_err"), ("B_SiO_rdf", "x_shell_B", "dx_B_err")):
            xs = np.array([r[key] for r in mix])
            es = np.array([max(r[ekey] or 0.01, 0.005) for r in mix])
            model = lambda x, K: K * x / (1 + (K - 1) * x)
            (K,), cov = curve_fit(model, xb, xs, p0=[1.0], sigma=es, absolute_sigma=True)
            chi2 = float(np.sum(((xs - model(xb, K)) / es) ** 2))
            chi2_ideal = float(np.sum(((xs - xb) / es) ** 2))
            lnS = np.log(xs / (1 - xs) / (xb / (1 - xb)))
            slope, icpt = np.polyfit(xb, lnS, 1)
            ideal[lab] = dict(K=float(K), K_err=float(np.sqrt(cov[0, 0])), chi2_constK=chi2,
                              chi2_no_preference=chi2_ideal, dof=len(xb) - 1,
                              lnS_slope=float(slope), lnS_intercept=float(icpt))
        with open(os.path.join(d, "ideal_mixing.json"), "w") as fh:
            json.dump(ideal, fh, indent=1)

    # ---- markdown table
    def f(v, e=None, p=1):
        if v is None:
            return "–"
        return f"{v:.{p}f}" + (f" ± {e:.{p}f}" if e is not None else "")
    md = ["| x_EtOH | ΔG_elec | ΔG_vdW | ΔG_solv (TI) | ΔG_solv (BAR) | x_bulk | x_shell | Δx_EtOH | "
          "H-bonds/silanol W : E |", "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        md.append(f"| {r['x_EtOH']:.1f} | {f(r['dG_elec'], r['dG_elec_err'])} | {f(r['dG_vdW'], r['dG_vdW_err'])} | "
                  f"{f(r['dG_solv'], r['dG_solv_err'])} | {f(r['dG_solv_BAR'], r['dG_solv_BAR_err'])} | "
                  f"{f(r['x_bulk'], None, 3)} | {f(r['x_shell_A'], None, 3)} | {f(r['dx_A'], r['dx_A_err'], 3)} | "
                  f"{f((r['hb_don_W'] or 0) + (r['hb_acc_W'] or 0), None, 2)} : "
                  f"{f((r['hb_don_E'] or 0) + (r['hb_acc_E'] or 0), None, 2)} |")
    md.append("")
    md.append("Free energies in kcal/mol (gas → solution, rigid particle at a fixed position, 300 K). "
              "Multiply by 4.184 for kJ/mol. Errors are 1σ (autocorrelation corrected).")
    for lab, v in ideal.items():
        md.append(f"\nIdeal-mixing test ({lab}): constant selectivity K = {v['K']:.3f} ± {v['K_err']:.3f}; "
                  f"χ²(constant K) = {v['chi2_constK']:.1f}, χ²(no preference, K=1) = {v['chi2_no_preference']:.1f} "
                  f"for {v['dof']} dof; slope d ln S / d x_b = {v['lnS_slope']:+.2f}.")
    open(os.path.join(d, "summary.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))

    print(f"wrote {d}/summary.csv, summary.md, ideal_mixing.json (figures: make_figures.py)")


if __name__ == "__main__":
    main()
