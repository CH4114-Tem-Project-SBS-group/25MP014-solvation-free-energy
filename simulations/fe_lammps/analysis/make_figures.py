#!/usr/bin/env python3
"""Final figures and a multi-page PDF report for the 25MP014 free-energy campaign.

usage: python make_figures.py ANALYSIS_DIR
   reads   fe_results.json, structure_results.json, summary.csv, ideal_mixing.json and the
           per-composition condNN_rdf.csv / condNN_proximal.csv written by fe_analysis.py,
           structure_analysis.py and summarize.py
   writes  ANALYSIS_DIR/figures/fig1 ... fig8 (.png and .pdf) and ANALYSIS_DIR/report.pdf

Colour encoding (validated, colour-blind safe):
   categories   blue #257de0, orange #f47230, aqua #00b894, yellow #f2a600 (fixed order)
                water = blue, ethanol = orange in every figure
   composition  one-hue blue ordinal ramp, at most 5 compositions per panel
                (x = 0.0, 0.2, 0.5, 0.8, 1.0 or the mixtures 0.1, 0.3, 0.5, 0.7, 0.9);
                all 11 compositions are shown as small multiples
"""
import csv
import json
import os
import sys
import textwrap

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap

BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
RAMP5 = ["#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]           # ordinal, validated
SEQ = LinearSegmentedColormap.from_list("blue_seq", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd",
                                                     "#1757ac", "#0e3d7e"])
KJ = 4.184

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#b0b0b0",
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.6, "lines.markersize": 5, "legend.frameon": False,
    "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
})


def load(d):
    fe = {r["comp"]: r for r in json.load(open(os.path.join(d, "fe_results.json")))}
    sp = os.path.join(d, "structure_results.json")
    st = {r["comp"]: r for r in json.load(open(sp))} if os.path.exists(sp) else {}
    ip = os.path.join(d, "ideal_mixing.json")
    ideal = json.load(open(ip)) if os.path.exists(ip) else {}
    return fe, st, ideal


def csvcols(path):
    if not os.path.exists(path):
        return None
    a = np.genfromtxt(path, delimiter=",", names=True)
    return a


def pick(avail, wanted):
    """Up to 5 compositions: the wanted ones that exist, padded with the nearest others."""
    out = [c for c in wanted if c in avail]
    for c in sorted(avail, key=lambda c: min(abs(c - w) for w in wanted)):
        if len(out) >= min(5, len(avail)):
            break
        if c not in out:
            out.append(c)
    return sorted(out)[:5]


def ramp_for(comps):
    n = len(comps)
    idx = np.round(np.linspace(0, 4, n)).astype(int) if n > 1 else [2]
    return {c: RAMP5[i] for c, i in zip(comps, idx)}


def save(fig, figdir, name, pdf):
    fig.savefig(os.path.join(figdir, name + ".png"))
    fig.savefig(os.path.join(figdir, name + ".pdf"))
    pdf.savefig(fig)
    plt.close(fig)


def direct_label(ax, x, y, text, color):
    ax.annotate(text, (x, y), xytext=(6, 0), textcoords="offset points", va="center",
                fontsize=8, color=INK)
    ax.plot([], [], color=color)


# ------------------------------------------------------------------ figures
def fig_dG(fe, figdir, pdf):
    comps = sorted(fe)
    x = np.array([fe[c]["x_EtOH"] for c in comps])
    fig, ax = plt.subplots(figsize=(6.6, 4.3))
    for key, lab, col, mk in (("dG_solv", r"$\Delta G_{solv}$ (TI)", BLUE, "o"),
                              ("dG_elec", r"$\Delta G_{elec}$", ORANGE, "s"),
                              ("dG_vdW", r"$\Delta G_{vdW}$", AQUA, "^")):
        y = np.array([fe[c][key] for c in comps])
        e = np.array([fe[c][key + "_err"] for c in comps])
        ax.errorbar(x, y, yerr=e, color=col, marker=mk, capsize=2.5, label=lab)
        direct_label(ax, x[-1], y[-1], lab.split(" (")[0], col)
    yb = np.array([fe[c]["dG_solv_BAR"] for c in comps])
    eb = np.array([fe[c]["dG_solv_BAR_err"] for c in comps])
    ax.errorbar(x, yb, yerr=eb, color=BLUE, ls="--", lw=1.0, marker="o", mfc="white", capsize=2,
                label=r"$\Delta G_{solv}$ (BAR)")
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set(xlabel=r"bulk ethanol mole fraction $x_{EtOH}$", ylabel=r"free energy (kcal mol$^{-1}$)",
           title="Solvation free energy of the SiO$_2$ nanoparticle (300 K, 1 atm)", xlim=(-0.03, 1.12))
    ax.legend(loc="best", ncol=2)
    ax.annotate("1 kcal/mol = 4.184 kJ/mol (kJ values in fe_summary.csv)", (0.99, 0.01), xycoords="axes fraction",
                ha="right", va="bottom", fontsize=7, color=INK2)
    save(fig, figdir, "fig1_dG_vs_composition", pdf)


def fig_TI(fe, figdir, pdf):
    comps = pick(sorted(fe), [0, 2, 5, 8, 10])
    col = ramp_for(comps)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for c in comps:
        for leg, a in (("q", ax[0]), ("v", ax[1])):
            L = fe[c][leg]
            a.errorbar(L["lam"], L["dudl"], yerr=L["dudl_err"], color=col[c], marker="o", ms=3.5,
                       capsize=1.5, label=f"$x_{{EtOH}}$ = {c / 10:.1f}")
    ax[0].set(xlabel=r"$\lambda_q$ (particle charges scaled)", ylabel=r"$\langle\partial U/\partial\lambda\rangle$ (kcal mol$^{-1}$)",
              title=r"charge leg ($\lambda_{vdW}$ = 1)")
    ax[1].set(xlabel=r"$\lambda_{vdW}$ (soft-core LJ)", title=r"van der Waals leg ($\lambda_q$ = 0)")
    for a in ax:
        a.axhline(0, color=INK2, lw=0.6)
    ax[0].legend(title="composition", loc="lower left")
    fig.suptitle("Thermodynamic-integration integrands (areas = free-energy contributions)", y=1.02)
    save(fig, figdir, "fig2_TI_integrands", pdf)


def fig_TI_multiples(fe, figdir, pdf):
    comps = sorted(fe)
    for leg, title, lab in (("q", "charge leg", r"$\lambda_q$"), ("v", "van der Waals leg", r"$\lambda_{vdW}$")):
        n = len(comps)
        ncol = 4
        nrow = int(np.ceil(n / ncol))
        fig, ax = plt.subplots(nrow, ncol, figsize=(11, 2.5 * nrow), sharex=True, sharey=True)
        ax = np.atleast_2d(ax)
        for i, c in enumerate(comps):
            a = ax.flat[i]
            L = fe[c][leg]
            a.errorbar(L["lam"], L["dudl"], yerr=L["dudl_err"], color=BLUE, marker="o", ms=3, capsize=1.5)
            a.fill_between(L["lam"], L["dudl"], 0, color=BLUE, alpha=0.12, lw=0)
            a.axhline(0, color=INK2, lw=0.5)
            key = "dG_elec" if leg == "q" else "dG_vdW"
            a.set_title(f"$x_{{EtOH}}$ = {c / 10:.1f}:  {fe[c][key]:.1f} ± {fe[c][key + '_err']:.1f}", fontsize=9)
        for j in range(n, nrow * ncol):
            ax.flat[j].axis("off")
        for a in ax[-1]:
            a.set_xlabel(lab)
        for a in ax[:, 0]:
            a.set_ylabel(r"$\langle\partial U/\partial\lambda\rangle$")
        fig.suptitle(f"TI integrand per composition, {title} (kcal/mol; title: integral ± 1σ)", y=1.0)
        fig.tight_layout()
        save(fig, figdir, f"fig3{'a' if leg == 'q' else 'b'}_TI_{'charge' if leg == 'q' else 'vdW'}_all", pdf)


def fig_convergence(fe, figdir, pdf):
    comps = sorted(fe)
    x = np.array([c / 10 for c in comps])
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    d = np.array([fe[c]["dG_solv_BAR"] - fe[c]["dG_solv"] for c in comps])
    e = np.array([np.hypot(fe[c]["dG_solv_BAR_err"], fe[c]["dG_solv_err"]) for c in comps])
    ax[0].errorbar(x, d, yerr=e, color=BLUE, marker="o", capsize=2.5)
    ax[0].axhline(0, color=INK2, lw=0.6)
    ax[0].set(xlabel=r"$x_{EtOH}$", ylabel=r"$\Delta G^{BAR}_{solv}-\Delta G^{TI}_{solv}$ (kcal mol$^{-1}$)",
              title="estimator agreement (BAR vs TI)")

    def half(c, which):
        tot = 0.0
        for leg in ("q", "v"):
            cv = {round(k["frac"], 2): k for k in fe[c][leg]["convergence"]}
            k = cv.get(0.5) or cv.get(0.6)
            tot += k["TI_first"] if which == "first" else k["TI_last"]
        return tot - fe[c]["dG_solv"]
    for which, colr, mk, lab in (("first", BLUE, "o", "first half of every window"),
                                 ("last", ORANGE, "s", "second half of every window")):
        ax[1].plot(x, [half(c, which) for c in comps], color=colr, marker=mk, label=lab)
    ax[1].fill_between(x, -np.array([fe[c]["dG_solv_err"] for c in comps]),
                       np.array([fe[c]["dG_solv_err"] for c in comps]), color=INK2, alpha=0.12, lw=0,
                       label="±1σ of the full estimate")
    ax[1].axhline(0, color=INK2, lw=0.6)
    ax[1].set(xlabel=r"$x_{EtOH}$", ylabel=r"$\Delta G_{solv}$(half) $-$ $\Delta G_{solv}$(all) (kcal mol$^{-1}$)",
              title="sampling convergence (TI)")
    ax[1].legend()
    save(fig, figdir, "fig4_convergence", pdf)


def fig_prefsolv(st, ideal, d, figdir, pdf):
    comps = sorted(st)
    mix = [c for c in comps if 0 < st[c]["x_bulk"] < 1]
    if not mix:
        return
    fig, ax = plt.subplots(2, 2, figsize=(10, 8))
    a = ax[0, 0]
    xb = np.array([st[c]["x_bulk"] for c in mix])
    for key, colr, mk, lab in (("shell_A_proximal", BLUE, "o", "shell A: proximal minimum"),
                               ("shell_B_SiO_rdf", ORANGE, "s", "shell B: Si–O RDF minimum")):
        a.errorbar(xb, [st[c][key]["x_shell"] for c in mix], yerr=[st[c][key]["x_shell_err"] for c in mix],
                   color=colr, marker=mk, ls="", capsize=2.5, label=lab)
    xx = np.linspace(0, 1, 101)
    a.plot(xx, xx, color=INK2, ls="--", lw=1, label="no preference ($x_{shell}=x_{bulk}$)")
    if "A_proximal" in ideal:
        K = ideal["A_proximal"]["K"]
        a.plot(xx, K * xx / (1 + (K - 1) * xx), color=BLUE, lw=1, label=f"constant selectivity K = {K:.2f}")
    a.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$x_{EtOH}^{bulk}$", ylabel=r"$x_{EtOH}^{shell}$",
          title="(a) shell vs bulk composition: ideal-mixing test")
    a.legend(loc="upper left")
    a = ax[0, 1]
    for key, colr, mk, lab in (("shell_A_proximal", BLUE, "o", "shell A"), ("shell_B_SiO_rdf", ORANGE, "s", "shell B")):
        a.errorbar(xb, [st[c][key]["dx"] for c in mix], yerr=[st[c][key]["dx_err"] for c in mix],
                   color=colr, marker=mk, capsize=2.5, label=lab)
    a.axhline(0, color=INK2, lw=0.6)
    a.set(xlabel=r"$x_{EtOH}^{bulk}$", ylabel=r"$\Delta x_{EtOH}=x^{shell}-x^{bulk}$",
          title="(b) ethanol enrichment (+) / depletion (−) in the first shell")
    a.legend()
    a = ax[1, 0]
    sel = pick(mix, [1, 3, 5, 7, 9])
    col = ramp_for(sel)
    for c in sel:
        p = csvcols(os.path.join(d, f"cond{c:02d}_proximal.csv"))
        if p is None:
            continue
        occ = np.nan_to_num(p["g_prox_OW"]) + np.nan_to_num(p["g_prox_OE"])
        xl = np.where(occ > 0.3, p["x_EtOH_local"], np.nan)
        k = 5                                               # 0.5 A moving average
        xs = np.convolve(np.nan_to_num(xl), np.ones(k), "same") / np.maximum(
            np.convolve(np.isfinite(xl).astype(float), np.ones(k), "same"), 1e-9)
        xs[~np.isfinite(xl)] = np.nan
        m = (p["d_A"] > 2.0) & (p["d_A"] < 14)
        a.plot(p["d_A"][m], xs[m], color=col[c], label=f"$x_{{EtOH}}$ = {c / 10:.1f}")
        a.axhline(st[c]["x_bulk"], color=col[c], lw=0.6, ls=":")
    a.set(xlabel="distance to the nearest particle atom (Å)", ylabel=r"local $x_{EtOH}(d)$", ylim=(0, 1),
          title="(c) local composition, 0.5 Å moving average (dotted: bulk)")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=5, columnspacing=1.0, handlelength=1.5)
    a = ax[1, 1]
    nu = [(c / 10, st[c]["KB_nu_EtOH"]) for c in comps if st[c].get("KB_nu_EtOH") is not None]
    if nu:
        a.plot(*zip(*nu), color=BLUE, marker="o")
    a.axhline(0, color=INK2, lw=0.6)
    a.set(xlabel=r"$x_{EtOH}$", ylabel=r"$\nu_{EtOH}=\rho_E\,(G_{NE}-G_{NW})$",
          title="(d) Kirkwood–Buff preferential binding (indicative: 40 Å box)")
    fig.tight_layout()
    save(fig, figdir, "fig5_preferential_solvation", pdf)


def fig_rdf(st, d, figdir, pdf):
    comps = sorted(st)
    sel = pick([c for c in comps if 0 < c < 10] or comps, [1, 3, 5, 7, 9])
    col = ramp_for(sel)
    fig, ax = plt.subplots(2, 2, figsize=(10, 7.5), sharex="col")
    for c in sel:
        r = csvcols(os.path.join(d, f"cond{c:02d}_rdf.csv"))
        p = csvcols(os.path.join(d, f"cond{c:02d}_proximal.csv"))
        lab = f"$x_{{EtOH}}$ = {c / 10:.1f}"
        if r is not None:
            ax[0, 0].plot(r["r_A"], r["g_Si_OW"], color=col[c], label=lab)
            ax[0, 1].plot(r["r_A"], r["g_Si_OE"], color=col[c], label=lab)
        if p is not None:
            m = p["d_A"] < 12
            ax[1, 0].plot(p["d_A"][m], p["g_prox_OW"][m], color=col[c], label=lab)
            ax[1, 1].plot(p["d_A"][m], p["g_prox_OE"][m], color=col[c], label=lab)
    ax[0, 0].set(title="Si – O(water) RDF", ylabel="g(r)", xlim=(2, 12))
    ax[0, 1].set(title="Si – O(ethanol) RDF", xlim=(2, 12))
    ax[1, 0].set(title="water O: proximal distribution", ylabel="g(d)", xlabel="distance to nearest particle atom (Å)",
                 xlim=(1.5, 12))
    ax[1, 1].set(title="ethanol O: proximal distribution", xlabel="distance to nearest particle atom (Å)", xlim=(1.5, 12))
    ax[0, 1].legend(loc="lower right")
    for a in ax.ravel():
        a.axhline(1, color=INK2, lw=0.5, ls=":")
    fig.suptitle("Particle–solvent structure (Si is buried, so its RDF is the README's shell definition B)", y=1.0)
    fig.tight_layout()
    save(fig, figdir, "fig6_rdf_proximal", pdf)


def fig_hb_order(st, figdir, pdf):
    comps = sorted(st)
    x = np.array([c / 10 for c in comps])
    g = lambda c, *k: (st[c].get(k[0]) or {}).get(k[1]) if len(k) == 2 else st[c].get(k[0])
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    for key, colr, mk, lab in (("hb_don_W", BLUE, "o", "silanol → water"), ("hb_don_E", ORANGE, "s", "silanol → ethanol"),
                               ("hb_acc_W", AQUA, "^", "water → silanol"), ("hb_acc_E", YELLOW, "v", "ethanol → silanol")):
        ax[0].plot(x, [st[c]["hbonds_per_site"][key] for c in comps], color=colr, marker=mk, label=lab)
    ax[0].set(xlabel=r"$x_{EtOH}$", ylabel="H-bonds per silanol", title="silanol hydrogen bonding")
    ax[0].legend()
    qs = [g(c, "q_water_shell") for c in comps]
    qb = [g(c, "q_water_bulk") for c in comps]
    xm = [xx for xx, v in zip(x, qs) if v is not None]
    ax[1].plot(xm, [v for v in qs if v is not None], color=BLUE, marker="o", label="first shell")
    ax[1].plot([xx for xx, v in zip(x, qb) if v is not None], [v for v in qb if v is not None], color=ORANGE,
               marker="s", label="bulk")
    ax[1].set(xlabel=r"$x_{EtOH}$", ylabel="tetrahedral order q", title="water structure: shell vs bulk")
    ax[1].legend()
    pw = [(xx, g(c, "orient_water", "P1_shell")) for xx, c in zip(x, comps) if g(c, "orient_water", "P1_shell") is not None]
    pe = [(xx, g(c, "orient_ethanol", "P1_shell")) for xx, c in zip(x, comps) if g(c, "orient_ethanol", "P1_shell") is not None]
    if pw:
        ax[2].plot(*zip(*pw), color=BLUE, marker="o", label="water dipole")
    if pe:
        ax[2].plot(*zip(*pe), color=ORANGE, marker="s", label="ethanol O→CH$_3$ axis")
    ax[2].axhline(0, color=INK2, lw=0.6)
    ax[2].set(xlabel=r"$x_{EtOH}$", ylabel=r"$\langle\cos\theta\rangle$ to surface normal (shell)",
              title="orientation at the surface")
    ax[2].legend()
    fig.tight_layout()
    save(fig, figdir, "fig7_hbonds_order", pdf)


def fig_elec(fe, st, figdir, pdf):
    comps = sorted(fe)
    E = np.array([fe[c]["E_coul_NS"] for c in comps])
    G = np.array([fe[c]["dG_elec"] for c in comps])
    Ge = np.array([fe[c]["dG_elec_err"] for c in comps])
    x = np.array([c / 10 for c in comps])
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
    ax[0].errorbar(E, G, yerr=Ge, fmt="none", ecolor=INK2, elinewidth=0.8, capsize=2)
    sc = ax[0].scatter(E, G, c=x, cmap=SEQ, vmin=0, vmax=1, s=36, edgecolors=INK2, linewidths=0.5, zorder=3)
    ee = np.linspace(E.min() * 1.08, E.max() * 0.92, 10)
    ax[0].plot(ee, 0.5 * ee, color=INK2, ls="--", lw=1, label=r"linear response: $\Delta G=\frac{1}{2}\langle E\rangle$")
    ax[0].set(xlabel=r"$\langle E_{coul}^{NP\!-\!solvent}\rangle_{\lambda=1}$ (kcal mol$^{-1}$)",
              ylabel=r"$\Delta G_{elec}$ (kcal mol$^{-1}$)", title="electrostatic solvation vs coupling energy")
    ax[0].legend(loc="upper left")
    cb = plt.colorbar(sc, ax=ax[0])
    cb.set_label(r"$x_{EtOH}$")
    ax[1].plot(x, [fe[c]["LR_ratio"] for c in comps], color=BLUE, marker="o")
    ax[1].axhline(0.5, color=INK2, ls="--", lw=1)
    ax[1].annotate("linear response (0.5)", (0.02, 0.5), xytext=(0, 4), textcoords="offset points", fontsize=8, color=INK2)
    ax[1].set(xlabel=r"$x_{EtOH}$", ylabel=r"$\Delta G_{elec}/\langle E_{coul}\rangle$",
              title="non-linearity of the solvent response")
    fig.tight_layout()
    save(fig, figdir, "fig8_electrostatics", pdf)


# ------------------------------------------------------------------ text pages
def text_page(pdf, title, lines, mono=False):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.08, 0.95, title, fontsize=15, weight="bold", va="top")
    y = 0.91
    for ln in lines:
        wrapped = textwrap.wrap(ln, 125 if mono else 95) or [""]
        for w in wrapped:
            fig.text(0.05 if mono else 0.08, y, w, fontsize=6.6 if mono else 9.5, family="monospace" if mono else None, va="top")
            y -= 0.017 if mono else 0.02
        if y < 0.05:
            break
    pdf.savefig(fig)
    plt.close(fig)


def summary_lines(fe, st, ideal):
    L = ["Free energies (kcal/mol), gas -> solution at a fixed position, 300 K. TI +- 1 sigma; BAR for comparison.", "",
         f"{'x_EtOH':>6} {'dG_elec':>14} {'dG_vdW':>14} {'dG_solv(TI)':>15} {'dG_solv(BAR)':>15} {'x_bulk':>7} {'x_shell':>7} {'dx(A)':>14}"]
    for c in sorted(fe):
        f, s = fe[c], st.get(c, {})
        A = s.get("shell_A_proximal", {})
        L.append(f"{c / 10:6.1f} {f['dG_elec']:8.1f} ± {f['dG_elec_err']:3.1f} {f['dG_vdW']:8.1f} ± {f['dG_vdW_err']:3.1f} "
                 f"{f['dG_solv']:9.1f} ± {f['dG_solv_err']:3.1f} {f['dG_solv_BAR']:9.1f} ± {f['dG_solv_BAR_err']:3.1f} "
                 f"{s.get('x_bulk', float('nan')):7.3f} {A.get('x_shell', float('nan')):7.3f} "
                 f"{A.get('dx', float('nan')):+7.3f} ± {A.get('dx_err', float('nan')):.3f}")
    L.append("")
    for lab, v in ideal.items():
        L.append(f"Ideal-mixing test ({lab}): constant selectivity K = {v['K']:.3f} ± {v['K_err']:.3f};"
                 f" chi2(constant K) = {v['chi2_constK']:.1f}, chi2(K = 1, no preference) = {v['chi2_no_preference']:.1f}"
                 f" for {v['dof']} dof; d lnS/dx_b = {v['lnS_slope']:+.2f}.")
    L.append("")
    L.append(f"{'x_EtOH':>6} {'rho_bulk g/cc':>13} {'HB/silanol W':>13} {'HB/silanol E':>13} {'q shell':>8} {'q bulk':>8} {'E_coul':>9} {'LR':>6}")
    for c in sorted(fe):
        s, f = st.get(c, {}), fe[c]
        hb = s.get("hbonds_per_site", {})
        fmt = lambda v, w, p: f"{v:{w}.{p}f}" if isinstance(v, (int, float)) else f"{'–':>{w}}"
        L.append(f"{c / 10:6.1f} {fmt(s.get('density_bulk_gcc'), 13, 3)} "
                 f"{fmt((hb.get('hb_don_W') or 0) + (hb.get('hb_acc_W') or 0), 13, 2)} "
                 f"{fmt((hb.get('hb_don_E') or 0) + (hb.get('hb_acc_E') or 0), 13, 2)} "
                 f"{fmt(s.get('q_water_shell'), 8, 3)} {fmt(s.get('q_water_bulk'), 8, 3)} "
                 f"{fmt(f.get('E_coul_NS'), 9, 1)} {fmt(f.get('LR_ratio'), 6, 3)}")
    return L


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    d = sys.argv[1]
    fe, st, ideal = load(d)
    figdir = os.path.join(d, "figures")
    os.makedirs(figdir, exist_ok=True)
    with PdfPages(os.path.join(d, "report.pdf")) as pdf:
        text_page(pdf, "25MP014 — Solvation of a silica nanoparticle in water/ethanol", [
            "Hydroxylated amorphous SiO2 nanoparticle (Si58 O146 H60, radius 10.4 Å, 60 silanols) held rigid in "
            "SPC/E water + TraPPE-UA ethanol, x_EtOH = 0.0 ... 1.0. ClayFF charges/LJ, Lorentz–Berthelot mixing, "
            "PPPM, 10 Å cut-off with tail correction, 300 K.",
            "Method: one LAMMPS input per composition (fe_silica_solvation.lmp): solvent insertion, NPT at 1 atm "
            "(Berendsen barostat on the solvent, rigid-particle virial removed), then 33 alchemical windows at the "
            "NPT volume (3 coupled, 10 charge, 20 soft-core van der Waals), 80 ps each. Every window samples "
            "perturbations to its neighbours and to lambda +- 0.002, giving TI, BAR and FEP from the same run. "
            "The particle's own k-space energy (scales as lambda_q^2) is measured in vacuum and removed.",
            "dG_solv = dG_elec + dG_vdW is the Ben-Naim solvation free energy (particle at a fixed position). "
            "Negative = favourable. Structural analysis uses the 240-ps fully coupled trajectory of each composition.",
            "", "Contents: summary tables · fig1 dG vs composition · fig2 TI integrands · fig3 TI per composition · "
            "fig4 convergence · fig5 preferential solvation · fig6 RDF/proximal · fig7 H-bonds/order · fig8 electrostatics.",
        ])
        text_page(pdf, "Summary tables", summary_lines(fe, st, ideal), mono=True)
        fig_dG(fe, figdir, pdf)
        fig_TI(fe, figdir, pdf)
        fig_TI_multiples(fe, figdir, pdf)
        fig_convergence(fe, figdir, pdf)
        if st:
            fig_prefsolv(st, ideal, d, figdir, pdf)
            fig_rdf(st, d, figdir, pdf)
            fig_hb_order(st, figdir, pdf)
        fig_elec(fe, st, figdir, pdf)
    print(f"wrote {figdir}/fig*.png|pdf and {d}/report.pdf")


if __name__ == "__main__":
    main()
