#!/usr/bin/env python3
"""Combine fe_analysis.py and structure_analysis.py outputs across compositions.

usage: python summarize.py ANALYSIS_DIR
   reads  ANALYSIS_DIR/fe_results.json and ANALYSIS_DIR/structure_results.json
   writes ANALYSIS_DIR/summary.csv, summary.md, ideal_mixing.json and summary_*.png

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

    # ---- figures
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = np.array([r["x_EtOH"] for r in rows])
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
    a = ax[0, 0]
    for key, lab, mk in (("dG_solv", r"$\Delta G_{solv}$", "o"), ("dG_elec", r"$\Delta G_{elec}$", "s"),
                         ("dG_vdW", r"$\Delta G_{vdW}$", "^")):
        y = np.array([r[key] if r[key] is not None else np.nan for r in rows])
        e = np.array([r[key + "_err"] if r[key + "_err"] is not None else np.nan for r in rows])
        a.errorbar(x, y, yerr=e, marker=mk, capsize=3, label=lab)
    a.axhline(0, color="k", lw=0.5)
    a.set(xlabel=r"$x_{EtOH}$", ylabel="kcal/mol", title="solvation free energy and its decomposition")
    a.legend()
    a = ax[0, 1]
    if mix:
        xb = np.array([r["x_bulk"] for r in mix])
        for key, ekey, lab, mk in (("x_shell_A", "dx_A_err", "shell A (proximal)", "o"),
                                   ("x_shell_B", "dx_B_err", "shell B (Si-O RDF)", "s")):
            a.errorbar(xb, [r[key] for r in mix], yerr=[r[ekey] for r in mix], marker=mk, ls="", capsize=3, label=lab)
        xx = np.linspace(0, 1, 101)
        a.plot(xx, xx, "k--", lw=1, label="no preference")
        if "A_proximal" in ideal:
            K = ideal["A_proximal"]["K"]
            a.plot(xx, K * xx / (1 + (K - 1) * xx), "C0-", lw=1, label=f"constant K = {K:.2f}")
    a.set(xlabel=r"$x_{EtOH}^{bulk}$", ylabel=r"$x_{EtOH}^{shell}$", xlim=(0, 1), ylim=(0, 1),
          title="preferential solvation: ideal-mixing test")
    a.legend(fontsize=8)
    a = ax[1, 0]
    if mix:
        a.errorbar([r["x_bulk"] for r in mix], [r["dx_A"] for r in mix], yerr=[r["dx_A_err"] for r in mix],
                   marker="o", capsize=3, label=r"$\Delta x$ (shell A)")
        a.errorbar([r["x_bulk"] for r in mix], [r["dx_B"] for r in mix], yerr=[r["dx_B_err"] for r in mix],
                   marker="s", capsize=3, label=r"$\Delta x$ (shell B)")
        a.axhline(0, color="k", lw=0.5)
    a.set(xlabel=r"$x_{EtOH}^{bulk}$", ylabel=r"$x^{shell}-x^{bulk}$", title="ethanol enrichment (+) / depletion (−)")
    a.legend(fontsize=8)
    a = ax[1, 1]
    for key, lab in (("hb_don_W", "silanol → water"), ("hb_don_E", "silanol → ethanol"),
                     ("hb_acc_W", "water → silanol"), ("hb_acc_E", "ethanol → silanol")):
        a.plot(x, [r[key] if r[key] is not None else np.nan for r in rows], "-o", ms=4, label=lab)
    a.set(xlabel=r"$x_{EtOH}$", ylabel="H-bonds per silanol", title="silanol hydrogen bonding")
    a.legend(fontsize=8)
    for a in ax.ravel():
        a.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "summary_main.png"), dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    E = np.array([r["E_coul_NS"] if r["E_coul_NS"] is not None else np.nan for r in rows])
    G = np.array([r["dG_elec"] if r["dG_elec"] is not None else np.nan for r in rows])
    sc = ax[0].scatter(E, G, c=x, cmap="viridis")
    ee = np.linspace(np.nanmin(E) * 1.05, 0, 10)
    ax[0].plot(ee, 0.5 * ee, "k--", lw=1, label="linear response: ΔG = ½⟨E⟩")
    ax[0].set(xlabel=r"$\langle E_{coul}^{NP-solv}\rangle_{\lambda=1}$ (kcal/mol)", ylabel=r"$\Delta G_{elec}$ (kcal/mol)",
              title="electrostatics: polarity of the solvent response")
    ax[0].legend(fontsize=8)
    plt.colorbar(sc, ax=ax[0], label=r"$x_{EtOH}$")
    ax[1].plot(x, [r["KB_nu_EtOH"] if r["KB_nu_EtOH"] is not None else np.nan for r in rows], "-o")
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set(xlabel=r"$x_{EtOH}$", ylabel=r"$\nu = \rho_E(G_{NE}-G_{NW})$", title="Kirkwood-Buff preferential binding")
    ax[2].plot(x, [r["q_water_shell"] if r["q_water_shell"] is not None else np.nan for r in rows], "-o", label="water q, shell")
    ax[2].plot(x, [r["q_water_bulk"] if r["q_water_bulk"] is not None else np.nan for r in rows], "-s", label="water q, bulk")
    ax[2].plot(x, [r["P1_water_shell"] if r["P1_water_shell"] is not None else np.nan for r in rows], "-^", label="water dipole ⟨cos θ⟩, shell")
    ax[2].plot(x, [r["P1_ethanol_shell"] if r["P1_ethanol_shell"] is not None else np.nan for r in rows], "-v", label="ethanol O→CH3 ⟨cos θ⟩, shell")
    ax[2].axhline(0, color="k", lw=0.5)
    ax[2].set(xlabel=r"$x_{EtOH}$", title="order parameters")
    ax[2].legend(fontsize=7)
    for a in ax:
        a.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "summary_order.png"), dpi=160)
    plt.close(fig)
    print(f"wrote {d}/summary.csv, summary.md, ideal_mixing.json, summary_main.png, summary_order.png")


if __name__ == "__main__":
    main()
