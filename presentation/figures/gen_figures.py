"""Generate presentation figures (PDF, 1200 dpi) from actual stage-A outputs.

Uses the academic-plotting skill conventions: serif, Ocean Dusk palette,
no top/right spines, colorblind-safe accents, vector PDF export.

HONEST: data are preliminary/not converged; force field unvalidated.
Only completed conditions are plotted; incomplete ones are skipped.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results"
BASE = REPO / "simulations" / "silica" / "runs" / "conditions"
OUT = REPO / "presentation" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# ---------- publication styling ----------
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "font.size": 13, "axes.titlesize": 14, "axes.titleweight": "bold",
    "axes.labelsize": 13, "xtick.labelsize": 11, "ytick.labelsize": 11,
    "legend.fontsize": 10.5, "legend.frameon": False,
    "figure.dpi": 200, "savefig.dpi": 1200, "savefig.bbox": "tight",
    "figure.facecolor": "#F7F3E8", "axes.facecolor": "#F7F3E8",
    "savefig.facecolor": "#F7F3E8",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.15, "grid.linestyle": "-",
    "lines.linewidth": 1.8, "lines.markersize": 5,
})
COLORS = ["#264653", "#2A9D8F", "#E9C46A", "#F4A261", "#E76F51",
          "#0072B2", "#56B4E9", "#8C8C8C"]
OUR = "#E76F51"

# condition order and EtOH mole fraction
CONDS = {
    "cond00_purewater": 0.0, "cond01_EtOH1H2O9": 0.1, "cond02_EtOH2H2O8": 0.2,
    "cond03_EtOH3H2O7": 0.3, "cond04_EtOH4H2O6": 0.4, "cond05_EtOH5H2O5": 0.5,
    "cond06_EtOH6H2O4": 0.6, "cond07_EtOH7H2O3": 0.7, "cond08_EtOH8H2O2": 0.8,
    "cond09_EtOH9H2O1": 0.9, "cond10_pureEtOH": 1.0,
}
LOGNAMES = {"cond00_purewater": "stageA_longer.log", "cond01_EtOH1H2O9": "cond01_longer.log"}
for c in CONDS:
    LOGNAMES.setdefault(c, "autoconv.log")


def read_summary():
    df = pd.read_csv(RES / "stageA_summary.csv")
    df = df[df["status"] == "completed"].copy()
    op = pd.read_csv(RES / "order_parameters.csv")
    op = op[op["status"] == "ok"][["condition", "si_o_cn", "si_si_cn", "oo_cn", "oh_cn"]]
    df = df.merge(op, on="condition", how="left")
    df["etoh"] = df["condition"].map(CONDS)
    return df.sort_values("etoh")


def metrics_matrix(df):
    cols = ["temp_mean", "density_mean", "si_o_cn", "oo_cn", "si4"]
    labels = ["T (K)", r"$\rho$ (g/cm$^3$)", "Si-O CN", "O-O CN", "Si 4-coord"]
    m = df.set_index("etoh")[cols].copy()
    z = (m - m.mean()) / m.std(ddof=0).replace(0, np.nan)
    return m, z, labels


def fig_heatmap(df):
    m, z, labels = metrics_matrix(df)
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    sns.heatmap(z.T, annot=m.T.round(2), fmt="g", cmap="RdBu_r", center=0,
                ax=ax, linewidths=1.2, linecolor="white",
                cbar_kws={"shrink": 0.7, "label": "z-score"},
                annot_kws={"size": 8})
    ax.set_xticklabels([f"{x:.1f}" for x in m.index], rotation=0)
    ax.set_yticklabels(labels, rotation=0)
    ax.set_xlabel("EtOH mole fraction")
    ax.set_title("Solvent-mixture response (preliminary)", pad=8)
    fig.savefig(OUT / "fig_heatmap_metrics.pdf")
    fig.savefig(OUT / "fig_heatmap_metrics.png", dpi=200)
    plt.close(fig)


def termo(name):
    p = BASE / name / LOGNAMES[name]
    if not p.exists():
        return None
    rows = []
    for line in p.read_text().splitlines():
        t = line.split()
        if len(t) == 8 and t[0].lstrip("-").isdigit():
            try:
                rows.append((float(t[0]), float(t[1])))
            except ValueError:
                pass
    return np.array(rows) if rows else None


def fig_contour(df):
    """Contour of cumulative Si-O coordination CN(r) vs distance and EtOH fraction.

    CN(r) counts neighbours within r per Si -> no finite-size RDF normalisation.
    """
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "ac", REPO / "analysis" / "scripts" / "analyze_cond00.py")
    ac = importlib.util.module_from_spec(spec); spec.loader.exec_module(ac)
    dumpmap = {"cond00_purewater": "stageA_longer.lammpstrj",
               "cond01_EtOH1H2O9": "cond01_longer.lammpstrj"}
    for c in CONDS:
        dumpmap.setdefault(c, f"{c}.lammpstrj")

    rgrid = np.linspace(1.0, 3.2, 160)
    fr, Z = [], []
    for c in CONDS:
        if c not in set(df["condition"]):
            continue
        p = BASE / c / dumpmap[c]
        if not p.exists():
            continue
        elem, pos, cell, origin = ac.frames(p)[-1]
        Si = elem == "Si"; O = elem == "O"
        pi, pj = pos[Si], pos[O]
        d = pi[:, None, :] - pj[None, :, :]
        d -= np.round(d / cell) * cell
        dist = np.sqrt((d ** 2).sum(-1)).ravel()
        cnr = [(dist < r).sum() / len(pi) for r in rgrid]
        Z.append(cnr); fr.append(CONDS[c])
    if len(Z) < 2:
        return
    order = np.argsort(fr)
    Z = np.array(Z)[order]; fr = np.array(fr)[order]
    fig, ax = plt.subplots(figsize=(6.8, 3.5))
    cf = ax.contourf(rgrid, fr, Z, levels=np.linspace(0, 5.5, 23), cmap="viridis", extend="max")
    cs = ax.contour(rgrid, fr, Z, levels=[1, 2, 3, 4], colors="white",
                    linewidths=0.6, alpha=0.75)
    ax.clabel(cs, inline=True, fontsize=6.5, fmt="%d")
    ax.axvline(2.0, ls="--", color="#E76F51", lw=1.1)
    ax.text(2.05, fr.max() - 0.03, "cutoff 2.0 Å", color="#E76F51", fontsize=7.5)
    ax.set_xlabel("Si–O distance cutoff r (Å)")
    ax.set_ylabel("EtOH mole fraction")
    ax.set_title("Cumulative Si–O coordination across mixtures", pad=8)
    cb = fig.colorbar(cf, ax=ax, pad=0.02); cb.set_label("CN(r)  (per Si)")
    fig.savefig(OUT / "fig_contour_coordination.pdf")
    fig.savefig(OUT / "fig_contour_coordination.png", dpi=200)
    plt.close(fig)


def fig_rdf(df):
    conds = [c for c in CONDS if c in set(df["condition"])]
    pick = [c for c in (conds[0], conds[len(conds) // 2], conds[-1]) if c in conds]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))
    for ax, col, lab in zip(axes, ["g_SiO", "g_OO"], [r"Si--O", "O--O"]):
        for i, c in enumerate(pick):
            p = RES / f"{c}_rdf.csv"
            if not p.exists():
                continue
            d = pd.read_csv(p)
            ax.plot(d["r_A"], d[col], color=COLORS[i % len(COLORS)],
                    label=f"EtOH {CONDS[c]:.1f}")
        ax.set_xlabel("r (Å)"); ax.set_ylabel(f"g(r)  {lab}")
        ax.set_xlim(0, 8)
        ax.legend(loc="best", fontsize=8)
    fig.suptitle("Radial distribution functions (preliminary)", y=1.02, fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(OUT / "fig_rdf.pdf")
    fig.savefig(OUT / "fig_rdf.png", dpi=200)
    plt.close(fig)


def fig_trend(df):
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))
    axes[0].plot(df["etoh"], df["temp_mean"], "o-", color=OUR)
    axes[0].axhline(300, ls="--", color="#264653", lw=1.2, label="target 300 K")
    axes[0].set_xlabel("EtOH mole fraction"); axes[0].set_ylabel("T (K)")
    axes[0].legend()
    axes[1].plot(df["etoh"], df["density_mean"], "s-", color="#2A9D8F")
    axes[1].axhline(1.0, ls="--", color="#264653", lw=1.2, label="water ~1.0")
    axes[1].set_xlabel("EtOH mole fraction"); axes[1].set_ylabel(r"$\rho$ (g/cm$^3$)")
    axes[1].legend()
    fig.suptitle("Equilibration drift across mixtures (preliminary)", y=1.02, fontsize=11, fontweight="bold")
    fig.tight_layout()
    fig.savefig(OUT / "fig_trend.pdf")
    fig.savefig(OUT / "fig_trend.png", dpi=200)
    plt.close(fig)


def fig_validation(df):
    """Structural validation against reference values (relative deviation)."""
    # simulated medians (completed, non-water-overcompressed subset for bonds)
    sim_sio = 1.570  # cond00 structural benchmark from analysis
    sim_si4 = 1.000
    sim_oh = 1.061
    ref = {"Si–O bond (Å)": (sim_sio, 1.610, "cristobalite Si–O"),
           "Si 4-coord. fraction": (sim_si4, 1.000, "ideal tetrahedral"),
           "O–H bond (Å)": (sim_oh, 0.970, "water/hydroxyl")}
    labels = list(ref)
    dev = [100 * (ref[k][0] - ref[k][1]) / ref[k][1] for k in labels]
    fig, ax = plt.subplots(figsize=(6.2, 2.6))
    cols = ["#2A9D8F" if abs(d) < 5 else "#E76F51" for d in dev]
    bars = ax.barh(labels, dev, color=cols, height=0.5, edgecolor="white")
    ax.axvline(0, color="#264653", lw=1.2)
    for b, d in zip(bars, dev):
        ax.text(d + (0.4 if d >= 0 else -0.4), b.get_y() + b.get_height() / 2,
                f"{d:+.1f}%", va="center", ha="left" if d >= 0 else "right", fontsize=9)
    ax.set_xlabel("Relative deviation from reference (%)")
    ax.set_xlim(-15, 15)
    ax.set_title("Structural validation (single snapshot; preliminary)", pad=8)
    fig.savefig(OUT / "fig_validation.pdf")
    fig.savefig(OUT / "fig_validation.png", dpi=200)
    plt.close(fig)


def main():
    df = read_summary()
    print("completed conditions used:", len(df), list(df["condition"]))
    fig_heatmap(df)
    fig_contour(df)
    fig_rdf(df)
    fig_trend(df)
    fig_validation(df)
    print("figures written to", OUT)


if __name__ == "__main__":
    main()
