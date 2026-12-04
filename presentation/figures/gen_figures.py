"""Presentation figures (PDF, 1200 dpi) from Stage-A outputs.

Academic-plotting conventions: serif, colourblind-safe, cream slide background.
HONEST: preliminary; runs not converged; ReaxFF unvalidated; pure EtOH NaN.
"""
from pathlib import Path
import importlib.util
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

CREAM = "#F7F3E8"
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "font.size": 13, "axes.titlesize": 14, "axes.titleweight": "bold",
    "axes.labelsize": 13, "xtick.labelsize": 11, "ytick.labelsize": 11,
    "legend.fontsize": 10.5, "legend.frameon": False,
    "figure.dpi": 200, "savefig.dpi": 1200, "savefig.bbox": "tight",
    "figure.facecolor": CREAM, "axes.facecolor": CREAM, "savefig.facecolor": CREAM,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.15, "grid.linestyle": "-",
    "lines.linewidth": 1.8, "lines.markersize": 5,
})
COLORS = ["#264653", "#2A9D8F", "#E9C46A", "#F4A261", "#E76F51", "#0072B2"]
OUR = "#E76F51"

CONDS = {
    "cond00_purewater": 0.0, "cond01_EtOH1H2O9": 0.1, "cond02_EtOH2H2O8": 0.2,
    "cond03_EtOH3H2O7": 0.3, "cond04_EtOH4H2O6": 0.4, "cond05_EtOH5H2O5": 0.5,
    "cond06_EtOH6H2O4": 0.6, "cond07_EtOH7H2O3": 0.7, "cond08_EtOH8H2O2": 0.8,
    "cond09_EtOH9H2O1": 0.9, "cond10_pureEtOH": 1.0,
}
DUMPMAP = {"cond00_purewater": "stageA_longer.lammpstrj",
           "cond01_EtOH1H2O9": "cond01_longer.lammpstrj"}
for c in CONDS:
    DUMPMAP.setdefault(c, f"{c}.lammpstrj")
if (BASE / "cond10_pureEtOH" / "cond10_retry.lammpstrj").exists():
    DUMPMAP["cond10_pureEtOH"] = "cond10_retry.lammpstrj"

spec = importlib.util.spec_from_file_location(
    "ac", REPO / "analysis" / "scripts" / "analyze_cond00.py")
ac = importlib.util.module_from_spec(spec); spec.loader.exec_module(ac)


def read_summary():
    df = pd.read_csv(RES / "stageA_summary.csv")
    df = df[df["status"] == "completed"].copy()
    op = pd.read_csv(RES / "order_parameters.csv")
    op = op[op["status"] == "ok"][["condition", "si_o_cn", "si_si_cn", "oo_cn", "oh_cn"]]
    df = df.merge(op, on="condition", how="left")
    df["etoh"] = df["condition"].map(CONDS)
    return df.sort_values("etoh")


def frame(c):
    return ac.frames(BASE / c / DUMPMAP[c])[-1]


def fig_heatmap(df):
    """Structural metrics only; z-score per row; explicit NaN column for pure EtOH."""
    metrics = ["si_o_cn", "si4", "oo_cn", "oh_cn"]
    labels = ["Si–O CN\n(r=2.0 Å)", "Si 4-coord.\nfraction", "O–O CN\n(r=3.5 Å, per O)", "O–H CN\n(r=2.5 Å, per O)"]
    m = df.set_index("etoh")[metrics].astype(float)
    z = (m - m.mean()) / m.std(ddof=0).replace(0, np.nan)
    if 1.0 in m.index:
        cols = [f"{x:.1f}" for x in m.index]
        zz = z.T.copy(); ann = m.T.round(2).astype(object)
        nan_col = False
    else:
        cols = [f"{x:.1f}" for x in m.index] + ["1.0"]
        zz = z.T.copy(); zz["nan"] = np.nan
        ann = m.T.round(2).astype(object); ann["nan"] = "NaN"
        nan_col = True
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    sns.heatmap(zz, annot=ann, fmt="", cmap="RdBu_r", center=0, ax=ax,
                linewidths=1.0, linecolor="white",
                cbar_kws={"shrink": 0.7, "label": "row z-score"},
                annot_kws={"size": 8})
    ax.set_xticklabels(cols, rotation=0)
    ax.set_yticklabels(labels, rotation=0, fontsize=8.5)
    ax.set_xlabel("EtOH mole fraction")
    ax.set_title("Structural response (single final frame; preliminary)", pad=8)
    if nan_col:
        ax.add_patch(plt.Rectangle((10, 0), 1, 4, fill=True, color="#D9D9D9", alpha=0.55, lw=0))
    fig.savefig(OUT / "fig_heatmap_metrics.pdf"); fig.savefig(OUT / "fig_heatmap_metrics.png", dpi=200)
    plt.close(fig)


def fig_contour(df):
    """Cumulative CN(r) using SILICA oxygen only (O bonded to Si), not solvent O."""
    rgrid = np.linspace(1.2, 3.2, 160)
    fr, Z = [], []
    for c in CONDS:
        if c not in set(df["condition"]):
            continue
        elem, pos, cell, origin = frame(c)
        Si = elem == "Si"; O = elem == "O"
        # silica O = O with at least one Si neighbour < 2.2 A
        dSO = pos[O][:, None, :] - pos[Si][None, :, :]
        dSO -= np.round(dSO / cell) * cell
        dSO = np.sqrt((dSO ** 2).sum(-1))
        Osil = dSO.min(axis=1) < 2.2
        pi, pj = pos[Si], pos[O][Osil]
        d = pi[:, None, :] - pj[None, :, :]
        d -= np.round(d / cell) * cell
        dist = np.sqrt((d ** 2).sum(-1)).ravel()
        Z.append([(dist < r).sum() / len(pi) for r in rgrid]); fr.append(CONDS[c])
    order = np.argsort(fr); Z = np.array(Z)[order]; fr = np.array(fr)[order]
    fig, ax = plt.subplots(figsize=(6.8, 3.3))
    cf = ax.contourf(rgrid, fr, Z, levels=np.linspace(0, 5.0, 21), cmap="viridis", extend="max")
    cs = ax.contour(rgrid, fr, Z, levels=[1, 2, 3, 4], colors="white", linewidths=0.6, alpha=0.75)
    ax.clabel(cs, inline=True, fontsize=6.5, fmt="%d")
    ax.axvline(2.0, ls="--", color="#E76F51", lw=1.1)
    ax.set_xlabel("Si–O cutoff r (Å)")
    ax.set_ylabel("EtOH mole fraction")
    ax.set_ylim(0, 0.95)
    ax.set_yticks([0.0,0.2,0.4,0.6,0.8,0.9])
    ax.set_title("Si–O coordination (silica O only)", pad=8)
    cb = fig.colorbar(cf, ax=ax, pad=0.02); cb.set_label("CN(r) per Si")
    fig.savefig(OUT / "fig_contour_coordination.pdf"); fig.savefig(OUT / "fig_contour_coordination.png", dpi=200)
    plt.close(fig)


def fig_trend(df):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    axes[0].plot(df["etoh"], df["temp_mean"], "o-", color=OUR, label="mixtures")
    axes[0].axhline(300, ls="--", color="#264653", lw=1.2, label="target 300 K")
    axes[0].plot([1.0], [np.nan], "x", color="#8C8C8C")
    axes[0].text(0.98, 620, "pure EtOH\nNaN", ha="right", fontsize=7.5, color="#8C8C8C")
    axes[0].set_xlabel("EtOH mole fraction"); axes[0].set_ylabel("T (K)"); axes[0].legend(loc="upper left")
    axes[0].set_xlim(-0.03, 1.03)
    axes[1].plot(df["etoh"], df["density_mean"], "s-", color="#2A9D8F")
    axes[1].axhline(1.0, ls="--", color="#264653", lw=1.2, label="water ~1.0")
    axes[1].annotate("1.46", (0.0, 1.46), textcoords="offset points", xytext=(6, -2), fontsize=8, color=OUR)
    axes[1].set_xlabel("EtOH mole fraction"); axes[1].set_ylabel(r"$\rho$ (g/cm$^3$)"); axes[1].legend(loc="upper right")
    axes[1].set_xlim(-0.03, 1.03)
    fig.suptitle("Diagnostics: thermal drift and density mismatch", y=1.03, fontsize=11.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(OUT / "fig_trend.pdf"); fig.savefig(OUT / "fig_trend.png", dpi=200)
    plt.close(fig)


def fig_confound(df):
    """Key test: is the CN trend explained by temperature?"""
    x = df["temp_mean"].astype(float); y = df["si_o_cn"].astype(float)
    fig, ax = plt.subplots(figsize=(5.6, 3.1))
    sc = ax.scatter(x, y, c=df["etoh"], cmap="viridis", s=70, edgecolor="white", lw=0.7, zorder=3)
    r = np.corrcoef(x, y)[0, 1]
    ax.set_xlabel("Mean temperature (K)"); ax.set_ylabel("Si–O CN (r=2.0 Å)")
    ax.set_title(f"Confound test: r = {r:.2f}", pad=8)
    cb = fig.colorbar(sc, ax=ax, pad=0.02); cb.set_label("EtOH fraction")
    fig.savefig(OUT / "fig_confound.pdf"); fig.savefig(OUT / "fig_confound.png", dpi=200)
    plt.close(fig)


def fig_validation(df):
    """Recomputed from cond00 last frame; four independent metrics; ±10% band."""
    elem, pos, cell, origin = frame("cond00_purewater")
    Si = elem == "Si"; O = elem == "O"; H = elem == "H"
    siO = np.sqrt(((pos[Si][:, None, :] - pos[O][None, :, :]) ** 2).sum(-1))
    siSi = np.sqrt(((pos[Si][:, None, :] - pos[Si][None, :, :]) ** 2).sum(-1))
    siSi[siSi < 1e-6] = np.inf
    oH = np.sqrt(((pos[O][:, None, :] - pos[H][None, :, :]) ** 2).sum(-1)).min(1)
    # Si-O-Si angle for bridging O
    angles = []
    for j, o in enumerate(pos[O]):
        dvec = pos[Si] - o
        dd = np.sqrt((dvec ** 2).sum(1))
        near = np.where(dd < 2.0)[0]
        if len(near) == 2:
            v1, v2 = dvec[near[0]], dvec[near[1]]
            cang = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angles.append(np.degrees(np.arccos(np.clip(cang, -1, 1))))
    sim = {"Si–O (Å)": float(siO.min(1).mean()), "O–H (Å)": float(oH.mean()),
           "Si–Si (Å)": float(siSi.min(1).mean()), "Si–O–Si (°)": float(np.median(angles))}
    ref = {"Si–O (Å)": 1.610, "O–H (Å)": 0.970, "Si–Si (Å)": 3.100, "Si–O–Si (°)": 144.0}
    labels = list(ref); dev = [100 * (sim[k] - ref[k]) / ref[k] for k in labels]
    fig, ax = plt.subplots(figsize=(6.2, 2.7))
    ax.axvspan(-10, 10, color="#2A9D8F", alpha=0.10, label="±10% band")
    cols = ["#2A9D8F" if abs(d) <= 10 else "#E76F51" for d in dev]
    bars = ax.barh(labels, dev, color=cols, height=0.5, edgecolor="white")
    ax.axvline(0, color="#264653", lw=1.2)
    for b, d, k in zip(bars, dev, labels):
        ax.text(d + (0.4 if d >= 0 else -0.4), b.get_y() + b.get_height() / 2,
                f"{d:+.1f}%", va="center", ha="left" if d >= 0 else "right", fontsize=9)
    ax.set_xlim(-18, 18); ax.set_xlabel("Relative deviation from reference (%)")
    ax.set_title("Structural validation (cond00; single frame)", pad=8)
    ax.legend(loc="lower right", fontsize=8)
    fig.savefig(OUT / "fig_validation.pdf"); fig.savefig(OUT / "fig_validation.png", dpi=200)
    plt.close(fig)


def main():
    df = read_summary()
    print("valid conditions:", len(df), list(df["condition"]))
    fig_heatmap(df); fig_contour(df); fig_trend(df); fig_confound(df); fig_validation(df)
    print("figures written to", OUT)


if __name__ == "__main__":
    main()
