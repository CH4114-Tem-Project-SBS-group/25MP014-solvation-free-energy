#!/usr/bin/env python3
"""Solvation free energy of the silica nanoparticle from the fe_silica_solvation.lmp windows.

For every composition directory (cond00 ... cond10) this reads
    fep_wNN.dat   one file per lambda window (written by the LAMMPS script)
    vacuum.dat    Cvac = E(lq=1) - E(lq=0) of the rigid particle alone
    log.lammps    PARAM lines (box, molecule numbers)
and computes, for the charge leg (lq: 0 -> 1 at lv = 1) and the van der Waals leg
(lv: 0 -> 1 at lq = 0):
    TI   : trapezoid and PCHIP-spline integration of <dU/dlambda> (central finite
           difference from the lq/lv +- dl perturbations)
    BAR  : Bennett acceptance ratio between neighbouring windows
    FEP  : Zwanzig exponential averages, forward and backward (hysteresis check)
    errors from the autocorrelation time of every time series (statistical
    inefficiency), BAR errors from a moving-block bootstrap
    convergence: estimates from the first / last fraction of every window
The particle-particle k-space energy (it scales as lq^2 because the particle is
rigid and its real-space self pairs are excluded) is removed with Cvac, so the
charge leg contains only particle-solvent interactions.

    dG_solv = dG_elec + dG_vdW      (gas -> solution, Ben-Naim standard state:
                                      particle at a fixed position)
Sign: negative = favourable solvation.  Units kcal/mol (kJ/mol also written).

usage:  python fe_analysis.py RUNS_DIR [OUT_DIR]
        RUNS_DIR holds cond00 ... cond10 (missing or unfinished ones are skipped)
"""
import glob
import json
import os
import re
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

KB = 0.0019872043  # kcal/mol/K
KJ = 4.184
COLS = ["step", "q_prev", "q_next", "q_hi", "q_lo", "v_prev", "v_next", "v_hi", "v_lo", "pe", "temp"]


# ----------------------------------------------------------------- statistics
def stat_ineff(x):
    """Statistical inefficiency g = 1 + 2 sum_t (1 - t/N) C(t) (Chodera 2007)."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 10 or x.std() == 0:
        return 1.0
    dx = x - x.mean()
    f = np.fft.rfft(dx, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n] / (dx.var() * np.arange(n, 0, -1))
    g = 1.0
    for t in range(1, n // 2):
        if acf[t] <= 0:
            break
        g += 2.0 * acf[t] * (1.0 - t / n)
    return max(g, 1.0)


def mean_err(x):
    g = stat_ineff(x)
    return float(np.mean(x)), float(np.std(x, ddof=1) * np.sqrt(g / len(x))), g


def logmeanexp(a):
    m = np.max(a)
    return m + np.log(np.mean(np.exp(a - m)))


def bar(wf, wr):
    """BAR free energy (kT units) of j relative to i.
    wf = beta*(U_j - U_i) sampled in i ; wr = beta*(U_i - U_j) sampled in j."""
    nf, nr = len(wf), len(wr)
    M = np.log(nf / nr)

    def fermi(x):
        return 0.5 * (1.0 - np.tanh(0.5 * x))  # 1/(1+exp(x)), overflow safe

    def h(df):
        return fermi(M + wf - df).sum() - fermi(-M + wr + df).sum()

    lo = min(wf.min(), -wr.max()) - 50.0
    hi = max(wf.max(), -wr.min()) + 50.0
    return brentq(h, lo, hi, xtol=1e-10)


def block_bootstrap(fun, a, b, nboot=200, seed=1):
    """Moving-block bootstrap of fun(a, b); block length from the autocorrelation."""
    rng = np.random.default_rng(seed)
    la = max(1, int(round(stat_ineff(a))))
    lb = max(1, int(round(stat_ineff(b))))

    def resample(x, L):
        n = len(x)
        nb = int(np.ceil(n / L))
        starts = rng.integers(0, max(1, n - L + 1), nb)
        return np.concatenate([x[s:s + L] for s in starts])[:n]

    vals = [fun(resample(a, la), resample(b, lb)) for _ in range(nboot)]
    return float(np.std(vals, ddof=1))


# ----------------------------------------------------------------- reading
def read_window(path):
    meta, rows = None, []
    for line in open(path):
        if line.startswith("# w "):
            t = line.split()[1:]
            meta = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif line.strip() and not line.startswith("#"):
            rows.append([float(v) for v in line.split()])
    if meta is None or not rows:
        return None
    a = np.array(rows)
    _, idx = np.unique(a[:, 0], return_index=True)  # guard against duplicates
    a = a[np.sort(idx)]
    return meta, {c: a[:, i] for i, c in enumerate(COLS)}


def read_params(logfile):
    out = {}
    if not os.path.exists(logfile):
        return out
    for line in open(logfile):
        m = re.match(r"PARAM nW = (\d+)\s+nE = (\d+)\s+natoms = (\d+)", line)
        if m:
            out.update(nW=int(m[1]), nE=int(m[2]), natoms=int(m[3]))
        m = re.match(r"PARAM Lbox = ([\d.]+)", line)
        if m:
            out["Lbox"] = float(m[1])
        m = re.match(r"STAGE A done: .* density = ([\d.]+)", line)
        if m:
            out["density_box"] = float(m[1])
        if line.startswith("DONE"):
            out["done"] = True
    return out


# ----------------------------------------------------------------- one leg
def leg_states(windows, leg, cvac):
    """Collect per-state samples for leg 'q' or 'v'; returns ordered list (lambda high->low)."""
    states = {}
    for meta, d in windows:
        if leg == "q" and abs(meta["lv"] - 1.0) > 1e-9:
            continue
        if leg == "v" and abs(meta["lq"]) > 1e-9:
            continue
        lam = meta["l" + leg]
        hi, lo = meta["l" + leg + "h"], meta["l" + leg + "l"]
        prev, nxt = meta["l" + leg + "p"], meta["l" + leg + "n"]
        dU = {k: d[f"{leg}_{k}"].copy() for k in ("prev", "next", "hi", "lo")}
        if leg == "q":  # remove the rigid particle's own k-space energy (scales as lq^2)
            for k, lt in (("prev", prev), ("next", nxt), ("hi", hi), ("lo", lo)):
                dU[k] -= cvac * (lt ** 2 - lam ** 2)
        dudl = (dU["hi"] - dU["lo"]) / (hi - lo)
        key = round(lam, 10)
        s = states.setdefault(key, dict(lam=lam, prev=prev, next=nxt, dudl=[], fwd=[], bwd=[],
                                        T=meta["T"], windows=[]))
        s["dudl"].append(dudl)
        s["fwd"].append(dU["next"])   # towards lower lambda
        s["bwd"].append(dU["prev"])   # towards higher lambda
        s["windows"].append(int(meta["w"]))
    out = []
    for key in sorted(states, reverse=True):
        s = states[key]
        for k in ("dudl", "fwd", "bwd"):
            s[k] = np.concatenate(s[k])
        out.append(s)
    return out


def analyse_leg(states, frac=(0.0, 1.0)):
    """TI, BAR and FEP for one leg; frac selects a fraction of every window's samples."""
    if len(states) < 2:
        return None
    T = states[0]["T"]
    beta = 1.0 / (KB * T)

    def cut(x):
        n = len(x)
        return x[int(frac[0] * n):max(int(frac[0] * n) + 2, int(frac[1] * n))]

    lam = np.array([s["lam"] for s in states])[::-1]            # ascending 0 -> 1
    mu, err, gs, sd = [], [], [], []
    for s in states[::-1]:
        m, e, g = mean_err(cut(s["dudl"]))
        mu.append(m), err.append(e), gs.append(g), sd.append(float(np.std(cut(s["dudl"]))))
    mu, err = np.array(mu), np.array(err)
    # trapezoid weights for the error
    w = np.zeros(len(lam))
    w[1:] += 0.5 * np.diff(lam)
    w[:-1] += 0.5 * np.diff(lam)
    ti_trap = float(np.sum(w * mu))
    ti_err = float(np.sqrt(np.sum((w * err) ** 2)))
    ti_spline = float(PchipInterpolator(lam, mu).integrate(0.0, 1.0)) if len(lam) > 2 else ti_trap

    # BAR / FEP between neighbours: states are ordered high -> low lambda
    pairs, bar_tot, bar_var, fwd_tot, bwd_tot = [], 0.0, 0.0, 0.0, 0.0
    for i in range(len(states) - 1):
        a, b = states[i], states[i + 1]            # a = higher lambda, b = lower
        if abs(a["next"] - b["lam"]) > 1e-6 or abs(b["prev"] - a["lam"]) > 1e-6:
            raise ValueError(f"neighbour mismatch {a['lam']} -> {b['lam']}")
        wf = beta * cut(a["fwd"])                   # U_b - U_a sampled in a
        wr = beta * cut(b["bwd"])                   # U_a - U_b sampled in b
        dfab = bar(wf, wr)                          # A_b - A_a  (kT)
        e = block_bootstrap(bar, wf, wr)
        f_fwd = -logmeanexp(-wf)                    # A_b - A_a from a
        f_bwd = logmeanexp(-wr)                     # A_b - A_a from b  (= -(A_a - A_b))
        pairs.append(dict(lam_from=a["lam"], lam_to=b["lam"],
                          bar_kcal=-dfab / beta, bar_err=e / beta,          # coupling direction b->a
                          fep_fwd_kcal=-f_fwd / beta, fep_bwd_kcal=-f_bwd / beta,
                          sd_fwd_kT=float(np.std(wf)), sd_bwd_kT=float(np.std(wr))))
        bar_tot += -dfab / beta
        bar_var += (e / beta) ** 2
        fwd_tot += -f_fwd / beta
        bwd_tot += -f_bwd / beta
    return dict(lam=lam.tolist(), dudl=mu.tolist(), dudl_err=err.tolist(), dudl_sd=sd,
                g=gs, n=[len(cut(s["dudl"])) for s in states[::-1]],
                TI_trap=ti_trap, TI_err=ti_err, TI_spline=ti_spline,
                BAR=bar_tot, BAR_err=float(np.sqrt(bar_var)),
                FEP_fwd=fwd_tot, FEP_bwd=bwd_tot, pairs=pairs)


def analyse_comp(d):
    """d = composition directory, flat (fep_w*.dat in d) or split into chain subdirectories (q, v1, v2 ...)."""
    subdirs = [d] + sorted(x for x in glob.glob(os.path.join(d, "*"))
                           if os.path.isdir(x) and not os.path.basename(x).startswith(("old", "_")))
    files = sorted({os.path.basename(f): f for s in subdirs
                    for f in glob.glob(os.path.join(s, "fep_w*.dat"))}.values())
    vacs = [os.path.join(s, "vacuum.dat") for s in subdirs if os.path.exists(os.path.join(s, "vacuum.dat"))]
    if not files or not vacs:
        return None
    cv = [float([l.split() for l in open(v) if not l.startswith("#")][-1][2]) for v in vacs]
    if max(cv) - min(cv) > 1e-3:
        raise ValueError(f"chains disagree on Cvac: {cv}")
    cvac = cv[0]
    windows = [w for w in (read_window(f) for f in files) if w]
    comp = int(windows[0][0]["comp"])
    logs = [os.path.join(s, "log.lammps") for s in subdirs if os.path.exists(os.path.join(s, "log.lammps"))]
    params = {}
    for lg in logs:
        for k, v in read_params(lg).items():
            params.setdefault(k, v)
    params["done"] = all(read_params(lg).get("done") for lg in logs)
    res = dict(comp=comp, x_EtOH=comp / 10.0, Cvac=cvac, n_windows=len(windows), params=params)
    temps = np.concatenate([w[1]["temp"] for w in windows])
    res["T_mean"], res["T_sd"] = float(temps.mean()), float(temps.std())
    for leg in ("q", "v"):
        st = leg_states(windows, leg, cvac)
        res[leg] = analyse_leg(st)
        # convergence: first / last fractions of every window
        conv = []
        for f in (0.2, 0.4, 0.6, 0.8, 1.0):
            a = analyse_leg(st, (0.0, f))
            b = analyse_leg(st, (1.0 - f, 1.0))
            conv.append(dict(frac=f, TI_first=a["TI_trap"], BAR_first=a["BAR"],
                             TI_last=b["TI_trap"], BAR_last=b["BAR"]))
        res[leg]["convergence"] = conv
        if leg == "q":  # coupled-state particle-solvent Coulomb energy (linear in lq)
            s1 = st[0]
            m, e, _ = mean_err(s1["dudl"])
            res["E_coul_NS"], res["E_coul_NS_err"] = m, e
        if leg == "v":  # LJ particle-solvent energy with the particle uncharged
            s1 = st[0]
            m, e, _ = mean_err(s1["dudl"])
            res["E_LJ_NS_q0"], res["E_LJ_NS_q0_err"] = m, e
    q, v = res["q"], res["v"]
    res["dG_elec"], res["dG_elec_err"] = q["TI_trap"], q["TI_err"]
    res["dG_vdW"], res["dG_vdW_err"] = v["TI_trap"], v["TI_err"]
    res["dG_solv"] = q["TI_trap"] + v["TI_trap"]
    res["dG_solv_err"] = float(np.hypot(q["TI_err"], v["TI_err"]))
    res["dG_solv_BAR"] = q["BAR"] + v["BAR"]
    res["dG_solv_BAR_err"] = float(np.hypot(q["BAR_err"], v["BAR_err"]))
    # linear-response check: dG_elec = 1/2 <E_coul>_1 for a purely linear solvent response
    res["LR_ratio"] = res["dG_elec"] / res["E_coul_NS"] if res["E_coul_NS"] else None
    return res


# ----------------------------------------------------------------- output
def plots(results, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cmap = plt.get_cmap("viridis")
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for r in results:
        c = cmap(r["x_EtOH"])
        for k, a in ((("q"), ax[0]), (("v"), ax[1])):
            L = r[k]
            a.errorbar(L["lam"], L["dudl"], yerr=L["dudl_err"], marker="o", ms=3, lw=1, color=c,
                       capsize=2, label=f"x={r['x_EtOH']:.1f}")
    ax[0].set(xlabel=r"$\lambda_q$ (particle charges)", ylabel=r"$\langle \partial U/\partial\lambda\rangle$ (kcal/mol)",
              title="charge leg ($\\lambda_{vdW}=1$)")
    ax[1].set(xlabel=r"$\lambda_{vdW}$ (soft-core LJ)", title="van der Waals leg ($\\lambda_q=0$)")
    ax[1].legend(fontsize=7, ncol=2)
    for a in ax:
        a.axhline(0, color="k", lw=0.5)
        a.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fe_TI_curves.png"), dpi=160)
    plt.close(fig)

    x = np.array([r["x_EtOH"] for r in results])
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for key, lab, mk in (("dG_solv", r"$\Delta G_{solv}$", "o"), ("dG_elec", r"$\Delta G_{elec}$", "s"),
                         ("dG_vdW", r"$\Delta G_{vdW}$", "^")):
        ax.errorbar(x, [r[key] for r in results], yerr=[r[key + "_err"] for r in results],
                    marker=mk, capsize=3, label=lab)
    ax.plot(x, [r["dG_solv_BAR"] for r in results], "k--", lw=1, label=r"$\Delta G_{solv}$ (BAR)")
    ax.set(xlabel=r"$x_{EtOH}$ (bulk mole fraction)", ylabel="free energy (kcal/mol)",
           title="SiO$_2$ nanoparticle solvation free energy, 300 K")
    ax.axhline(0, color="k", lw=0.5)
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fe_vs_composition.png"), dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for r in results:
        c = cmap(r["x_EtOH"])
        for k, a in (("q", ax[0]), ("v", ax[1])):
            cv = r[k]["convergence"]
            f = [c_["frac"] for c_ in cv]
            a.plot(f, [c_["TI_first"] - r[k]["TI_trap"] for c_ in cv], "-o", color=c, ms=3)
            a.plot(f, [c_["TI_last"] - r[k]["TI_trap"] for c_ in cv], "--s", color=c, ms=3)
    for a, t in zip(ax, ("charge leg", "vdW leg")):
        a.set(xlabel="fraction of each window used (solid: first, dashed: last)",
              ylabel=r"$\Delta G(f) - \Delta G(1)$ (kcal/mol)", title=f"TI convergence, {t}")
        a.axhline(0, color="k", lw=0.5)
        a.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fe_convergence.png"), dpi=160)
    plt.close(fig)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    runs = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(runs, "analysis")
    os.makedirs(out, exist_ok=True)
    results = []
    for d in sorted(glob.glob(os.path.join(runs, "cond*"))):
        if not os.path.isdir(d):
            continue
        try:
            r = analyse_comp(d)
        except Exception as e:  # report and continue with the other compositions
            print(f"{d}: skipped ({e})")
            continue
        if r is None:
            print(f"{d}: no finished data")
            continue
        if not r["params"].get("done"):
            print(f"{d}: WARNING run not finished (no DONE line); partial result")
        results.append(r)
        print(f"{os.path.basename(d)} x={r['x_EtOH']:.1f}  dG_elec {r['dG_elec']:8.2f} +- {r['dG_elec_err']:.2f}"
              f"  dG_vdW {r['dG_vdW']:8.2f} +- {r['dG_vdW_err']:.2f}  dG_solv {r['dG_solv']:8.2f} +- "
              f"{r['dG_solv_err']:.2f}  (BAR {r['dG_solv_BAR']:8.2f} +- {r['dG_solv_BAR_err']:.2f}) kcal/mol")
    if not results:
        sys.exit("no results")
    with open(os.path.join(out, "fe_results.json"), "w") as f:
        json.dump(results, f, indent=1)
    hdr = ("comp,x_EtOH,nW,nE,Lbox_A,T_mean_K,dG_elec,dG_elec_err,dG_vdW,dG_vdW_err,dG_solv,dG_solv_err,"
           "dG_elec_BAR,dG_vdW_BAR,dG_solv_BAR,dG_solv_BAR_err,dG_elec_spline,dG_vdW_spline,"
           "FEP_fwd_solv,FEP_bwd_solv,E_coul_NS,E_coul_NS_err,LR_ratio,E_LJ_NS_q0,Cvac,dG_solv_kJmol,dG_solv_err_kJmol\n")
    with open(os.path.join(out, "fe_summary.csv"), "w") as f:
        f.write(hdr)
        for r in results:
            p, q, v = r["params"], r["q"], r["v"]
            f.write(",".join(str(x) for x in [
                r["comp"], r["x_EtOH"], p.get("nW", ""), p.get("nE", ""), p.get("Lbox", ""),
                round(r["T_mean"], 2), *(round(x, 3) for x in (
                    r["dG_elec"], r["dG_elec_err"], r["dG_vdW"], r["dG_vdW_err"], r["dG_solv"], r["dG_solv_err"],
                    q["BAR"], v["BAR"], r["dG_solv_BAR"], r["dG_solv_BAR_err"], q["TI_spline"], v["TI_spline"],
                    q["FEP_fwd"] + v["FEP_fwd"], q["FEP_bwd"] + v["FEP_bwd"], r["E_coul_NS"], r["E_coul_NS_err"],
                    r["LR_ratio"], r["E_LJ_NS_q0"], r["Cvac"], r["dG_solv"] * KJ, r["dG_solv_err"] * KJ))]) + "\n")
    with open(os.path.join(out, "fe_windows.csv"), "w") as f:
        f.write("comp,leg,lambda,dUdl,dUdl_err,dUdl_sd,stat_ineff,n_samples\n")
        for r in results:
            for leg in ("q", "v"):
                L = r[leg]
                for i in range(len(L["lam"])):
                    f.write(f"{r['comp']},{leg},{L['lam'][i]:.6f},{L['dudl'][i]:.4f},{L['dudl_err'][i]:.4f},"
                            f"{L['dudl_sd'][i]:.4f},{L['g'][i]:.2f},{L['n'][i]}\n")
    with open(os.path.join(out, "fe_pairs.csv"), "w") as f:
        f.write("comp,leg,lam_from,lam_to,BAR,BAR_err,FEP_fwd,FEP_bwd,sd_fwd_kT,sd_bwd_kT\n")
        for r in results:
            for leg in ("q", "v"):
                for p in r[leg]["pairs"]:
                    f.write(f"{r['comp']},{leg},{p['lam_from']:.6f},{p['lam_to']:.6f},{p['bar_kcal']:.4f},"
                            f"{p['bar_err']:.4f},{p['fep_fwd_kcal']:.4f},{p['fep_bwd_kcal']:.4f},"
                            f"{p['sd_fwd_kT']:.3f},{p['sd_bwd_kT']:.3f}\n")
    plots(results, out)
    print(f"wrote {out}/fe_summary.csv, fe_windows.csv, fe_pairs.csv, fe_results.json and figures")


if __name__ == "__main__":
    main()
