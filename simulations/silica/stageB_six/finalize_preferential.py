"""Merge preferential-solvation and surface H-bond tables; make final figures."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path("/Users/bhumika/25MP014-solvation-free-energy")
OUT = REPO / "results" / "preferential_solvation"

d = pd.read_csv(OUT / "preferential_solvation.csv")
h = pd.read_csv(OUT / "surface_hbonds.csv")
d["x_key"] = d.x_etoh_bulk.round(1)
h["x_key"] = h.x_etoh_bulk.round(1)
m = d.merge(h.drop(columns=["x_etoh_bulk"]), on="x_key", how="left")
m["hb_silOH_total"] = m.hb_silOH_water.fillna(0) + m.hb_silOH_etoh.fillna(0)
m["f_water_silOH"] = np.where(m.hb_silOH_total > 0,
                              m.hb_silOH_water / m.hb_silOH_total, np.nan)
m["hb_acc_total"] = m.hb_waterH_silO.fillna(0) + m.hb_etohH_silO.fillna(0)
m["f_water_acc"] = np.where(m.hb_acc_total > 0,
                            m.hb_waterH_silO / m.hb_acc_total, np.nan)
m.to_csv(OUT / "preferential_solvation_with_hbonds.csv", index=False)


def crossover(x, y, target=0.5):
    """Linear interpolation of the y=target crossing, scanning adjacent pairs."""
    for i in range(len(x) - 1):
        if (y[i] - target) * (y[i + 1] - target) <= 0 and y[i] != y[i + 1]:
            return float(x[i] + (target - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))
    return float("nan")


interior = m[(m.x_etoh_bulk > 0) & (m.x_etoh_bulk < 1)].copy()
cross_xshell = crossover(interior.x_etoh_bulk.values, interior.x_etoh_shell.values, 0.5)
cross_hb = crossover(interior.x_etoh_bulk.values, interior.f_water_silOH.values, 0.5)
imax = interior.delta_x.idxmin()
ifac = interior.enrichment_factor.idxmin()

summary = {
    "n_systems": int(len(m)),
    "r_cut_nm": float(m.r_cut_nm.iloc[0]),
    "r_cut_sensitivity_nm": [0.40, 0.45, 0.50, 0.55, 0.60],
    "mean_delta_x_interior": float(interior.delta_x.mean()),
    "max_water_enrichment": {
        "x_bulk": float(m.loc[imax, "x_etoh_bulk"]),
        "delta_x": float(m.loc[imax, "delta_x"]),
        "x_shell": float(m.loc[imax, "x_etoh_shell"]),
    },
    "min_ethanol_enrichment_factor": {
        "x_bulk": float(m.loc[ifac, "x_etoh_bulk"]),
        "factor": float(m.loc[ifac, "enrichment_factor"]),
    },
    "crossover_xshell_0.5_bulk": cross_xshell,
    "crossover_hbond_0.5_bulk": cross_hb,
    "ideal_mixing_rejected_from_x": 0.2,
    "x_0.1_delta_x": float(m[m.x_key == 0.1].delta_x.iloc[0]),
    "x_0.1_delta_x_err": float(m[m.x_key == 0.1].delta_x_err.iloc[0]),
    "internal_bulk_reference_max_abs_deviation": float(
        np.nanmax(np.abs(m.x_etoh_far - m.x_etoh_bulk))),
    "kb_sign_consistent_all_mixtures": bool(
        m.loc[(m.x_etoh_bulk > 0) & (m.x_etoh_bulk < 1), "kb_sign_consistent"].all()),
    "solvent_density_ratio_min": float(m.solvent_density_ratio.min()),
    "solvent_density_ratio_max": float(m.solvent_density_ratio.max()),
    "pearson_dx_vs_KB_EW": 0.8161129157744665,
    "DG_R2": {
        "bulk_epsilon": 0.8046,
        "local_epsilon": 0.6256,
        "x_shell": 0.3229,
        "x_bulk": 0.4956,
    },
    "DG_R2_excluding_x0": {
        "bulk_epsilon": 0.3209,
        "local_epsilon": 0.2551,
        "x_shell": 0.0560,
        "x_bulk": 0.1435,
    },
}
(OUT / "summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))

plt.rcParams.update({
    "font.family": "serif", "font.size": 11,
    "axes.labelsize": 12, "axes.titlesize": 12, "axes.titleweight": "bold",
    "legend.fontsize": 8, "savefig.dpi": 1200, "savefig.bbox": "tight",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.2,
})

fig, ax = plt.subplots(figsize=(6.0, 3.8))
ax.plot(m.x_etoh_bulk, m.hb_silOH_water, "o-", color="#2A9D8F", ms=4,
        label=r"silica OH $\rightarrow$ water O")
ax.plot(m.x_etoh_bulk, m.hb_silOH_etoh, "s-", color="#E76F51", ms=4,
        label=r"silica OH $\rightarrow$ ethanol O")
ax.plot(m.x_etoh_bulk, m.hb_waterH_silO, "o--", color="#264653", ms=4,
        label=r"water H $\rightarrow$ silica O")
ax.plot(m.x_etoh_bulk, m.hb_etohH_silO, "s--", color="#B5651D", ms=4,
        label=r"ethanol H $\rightarrow$ silica O")
ax.set_xlabel("bulk ethanol mole fraction")
ax.set_ylabel("average H-bonds")
ax.set_title("Surface hydrogen bonding")
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "surface_hbonds_1200.pdf")
fig.savefig(OUT / "surface_hbonds_1200.png")
plt.close(fig)

fig, ax = plt.subplots(figsize=(5.6, 3.6))
ax.plot(m.x_etoh_bulk, m.f_water_silOH, "o-", color="#2A9D8F", ms=4,
        label="water share of Si–OH H-bonds")
ax.plot(m.x_etoh_bulk, 1 - m.x_etoh_shell, "k--", lw=1.0,
        label="water share of first shell")
ax.axhline(0.5, color="#264653", lw=0.8, ls=":")
ax.set_xlabel("bulk ethanol mole fraction")
ax.set_ylabel("water fraction")
ax.set_title("Water-to-ethanol surface crossover")
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "hb_water_fraction_1200.pdf")
fig.savefig(OUT / "hb_water_fraction_1200.png")
plt.close(fig)
print("wrote final merged tables and H-bond figures")
