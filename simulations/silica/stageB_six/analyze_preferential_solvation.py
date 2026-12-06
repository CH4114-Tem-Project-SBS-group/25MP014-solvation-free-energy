"""Preferential solvation of the silica nanoparticle in water-ethanol mixtures.

For each composition:
  * compute Si-OW and Si-OA RDFs with GROMACS;
  * define the first shell from the first minimum of the total Si-O RDF
    (common cutoff, 0.45 nm; sensitivity 0.40-0.60 nm is also reported);
  * count water and ethanol oxygens within that shell directly from the
    trajectory (MDAnalysis, minimum image);
  * x_shell = N_EtOH / (N_EtOH + N_water);
  * Delta x = x_shell - x_bulk;
  * block-averaged statistical uncertainty;
  * KB-style running integral G_i = 4 pi int (g_i - 1) r^2 dr.

Outputs: results/preferential_solvation/
"""
from pathlib import Path
import subprocess, json, csv, math
import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
from scipy.signal import savgol_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path("/Users/bhumika/25MP014-solvation-free-energy")
BASE = REPO / "simulations" / "silica" / "stageB_classical_TI"
SIX = REPO / "simulations" / "silica" / "stageB_six"
OUT = REPO / "results" / "preferential_solvation"
OUT.mkdir(parents=True, exist_ok=True)
GMX = "/opt/homebrew/bin/gmx"

# x -> (directory, trajectory stem, tpr stem)
SYSTEMS = {
    0.0: (BASE / "mix_00_x0.0", "nvt", "nvt"),
    0.1: (BASE / "mix_01_x0.1", "nvt", "nvt"),
    0.2: (BASE / "mix_02_x0.2", "nvt", "nvt"),
    0.3: (BASE / "mix_03_x0.3", "nvt10", "nvt10"),
    0.4: (SIX / "final_x0.4", "nvt10", "nvt10"),
    0.5: (BASE / "mix_05_x0.5", "nvt", "nvt"),
    0.6: (SIX / "final_x0.6", "nvt10", "nvt10"),
    0.7: (BASE / "mix_07_x0.7", "nvt10", "nvt10"),
    0.8: (SIX / "final_x0.8", "nvt10", "nvt10"),
    0.9: (BASE / "mix_09_x0.9", "nvt10", "nvt10"),
    1.0: (SIX / "final_x1.0", "nvt10", "nvt10"),
}

R_CUT = 0.50      # nm, end of the first Si-O coordination shell (first RDF minimum)
R_FAR = 0.60      # nm, outside first + second shell, internal bulk reference
R_KB = 1.20       # nm, upper limit of the KB-style integral
RC_SENS = [0.40, 0.45, 0.50, 0.55, 0.60]


def run(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.DEVNULL,
                       stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(f"FAILED: {' '.join(cmd)}")


def read_xvg(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("#", "@")) or not line.strip():
            continue
        t = line.split()
        rows.append([float(t[0]), float(t[1])])
    a = np.asarray(rows)
    return a[:, 0], a[:, 1]


def rdf(d, traj, tpr, sel, tag):
    """Compute one RDF/CN pair; return None if the selection is empty."""
    out = d / f"ps_rdf_{tag}.xvg"
    cn = d / f"ps_cn_{tag}.xvg"
    cmd = [GMX, "rdf", "-f", traj, "-s", tpr, "-ref", "name SI",
           "-sel", sel, "-rmax", "1.5", "-bin", "0.005",
           "-o", out.name, "-cn", cn.name]
    p = subprocess.run(cmd, cwd=d, stdout=subprocess.DEVNULL,
                       stderr=subprocess.STDOUT)
    if p.returncode or not out.exists() or not cn.exists():
        return None
    r, g = read_xvg(out)
    _, c = read_xvg(cn)
    return r, g, c


def first_minimum(r, g, lo=0.32, hi=0.58):
    """First local minimum of a smoothed RDF after the first peak."""
    if len(r) < 15:
        return float("nan")
    win = min(11, len(g) // 2 * 2 - 1)
    gs = savgol_filter(g, win, 2)
    # first peak position
    ip = int(np.argmax((r >= 0.24) & (r <= 0.45) * gs if False else
                       np.where((r >= 0.24) & (r <= 0.45), gs, -np.inf)))
    # the expression above is replaced below for clarity
    mask_peak = (r >= 0.24) & (r <= 0.45)
    ip = np.where(mask_peak)[0][np.argmax(gs[mask_peak])]
    for i in range(ip + 2, len(r) - 2):
        if r[i] > hi:
            break
        if r[i] >= lo and gs[i] <= gs[i - 1] and gs[i] <= gs[i + 1]:
            return float(r[i])
    # fallback: global minimum in [lo, hi]
    m = (r >= lo) & (r <= hi)
    if not m.any():
        return float("nan")
    return float(r[m][np.argmin(gs[m])])


def block_error(x, nblocks=4):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return float("nan")
    if len(x) < 2 * nblocks:
        nblocks = max(2, len(x) // 2)
    blocks = np.array_split(x, nblocks)
    means = np.array([b.mean() for b in blocks if len(b)])
    if len(means) < 2:
        return float("nan")
    return float(means.std(ddof=1) / math.sqrt(len(means)))


def kb_integral(r, g, rmax=R_KB):
    """4 pi int_0^rmax (g-1) r^2 dr, nm^3."""
    m = r <= rmax
    rr, gg = r[m], g[m]
    integrand = (gg - 1.0) * rr ** 2
    return float(4.0 * math.pi * np.trapezoid(integrand, rr))


def eps_mix(x):
    """Volume-fraction dielectric mixing estimate used in results/six_fast."""
    vw = (1 - x) * 18.015 / 1.0
    ve = x * 46.068 / 0.789
    fe = ve / (vw + ve)
    return fe * 24.3 + (1 - fe) * 78.4


rows = []
sens_rows = []
kb_rows = []
rdf_store = {}

for x, (d, stem, tstem) in SYSTEMS.items():
    traj = d / f"{stem}.xtc"
    tpr = d / f"{tstem}.tpr"
    print(f"=== x={x:.1f}: {d.name} ({traj.name})", flush=True)
    if not traj.exists() or not tpr.exists():
        print("  MISSING", traj, tpr, flush=True)
        continue

    u = mda.Universe(str(d / f"{tstem}.gro"), str(traj))
    si = u.select_atoms("name SI")
    ow = u.select_atoms("name OW")
    oa = u.select_atoms("name OA")
    n_eth = len(u.select_atoms("resname ETH").residues)
    n_sol = len(u.select_atoms("resname SOL").residues)
    x_bulk = n_eth / (n_eth + n_sol)

    # RDFs
    rw = rdf(d, traj.name, tpr.name, "name OW", "OW") if len(ow) else None
    re = rdf(d, traj.name, tpr.name, "name OA", "OA") if len(oa) else None
    rt = rdf(d, traj.name, tpr.name, "name OW OA", "tot") if (len(ow) + len(oa)) else None
    # The per-composition first minimum is noisy (short trajectories), so use
    # one common cutoff for all mixtures.  The RDF-derived value is recorded
    # for transparency; cutoff sensitivity is reported separately.
    r_cut_rdf = float("nan")
    if rt is not None:
        r_cut_rdf = first_minimum(rt[0], rt[1])
    r_cut_local = R_CUT
    # store RDF curves for plotting
    rdf_store[x] = {"tot": rt, "OW": rw, "OA": re, "rcut": r_cut_local}

    # direct per-frame shell counts (MDAnalysis positions are in Angstrom)
    rc_A = r_cut_local * 10.0
    far_A = R_FAR * 10.0
    nw_frames, ne_frames, xs_frames, xfar_frames = [], [], [], []
    for ts in u.trajectory:
        dow = distance_array(ow.positions, si.positions, box=u.dimensions).min(axis=1) if len(ow) else np.array([])
        doe = distance_array(oa.positions, si.positions, box=u.dimensions).min(axis=1) if len(oa) else np.array([])
        nw = int((dow < rc_A).sum())
        ne = int((doe < rc_A).sum())
        nw_frames.append(nw)
        ne_frames.append(ne)
        xs_frames.append(ne / (ne + nw) if (ne + nw) else np.nan)
        # internal bulk reference: outside 0.6 nm
        nwf = int((dow > far_A).sum())
        nef = int((doe > far_A).sum())
        xfar_frames.append(nef / (nef + nwf) if (nef + nwf) else np.nan)

    nw_frames = np.asarray(nw_frames, float)
    ne_frames = np.asarray(ne_frames, float)
    xs_frames = np.asarray(xs_frames, float)
    xfar_frames = np.asarray(xfar_frames, float)

    cn_w = nw_frames.mean() / len(si) if len(si) else np.nan
    cn_e = ne_frames.mean() / len(si) if len(si) else np.nan
    cn_w_err = block_error(nw_frames / len(si)) if len(si) else np.nan
    cn_e_err = block_error(ne_frames / len(si)) if len(si) else np.nan

    x_shell = float(np.nanmean(xs_frames)) if len(xs_frames) else np.nan
    x_shell_err = block_error(xs_frames) if len(xs_frames) else np.nan
    dx = x_shell - x_bulk
    dx_err = x_shell_err
    x_far = float(np.nanmean(xfar_frames)) if len(xfar_frames) else np.nan
    dx_far = x_far - x_bulk

    # enrichment factor
    if 0 < x_shell < 1 and 0 < x_bulk < 1:
        enrich = (x_shell / (1 - x_shell)) / (x_bulk / (1 - x_bulk))
    else:
        enrich = np.nan

    # surface excess per Si
    excess = (ne_frames - x_bulk * (ne_frames + nw_frames)).mean() / len(si) if len(si) else np.nan

    # KB integrals
    gw = kb_integral(rw[0], rw[1]) if rw is not None else np.nan
    ge = kb_integral(re[0], re[1]) if re is not None else np.nan
    dgew = ge - gw

    # RDF first-peak height/position
    def rdf_peak(arr):
        if arr is None:
            return np.nan, np.nan
        m = (arr[0] >= 0.25) & (arr[0] <= 0.45)
        if not m.any():
            return np.nan, np.nan
        i = int(np.argmax(arr[1][m]))
        return float(arr[1][m][i]), float(arr[0][m][i])

    g_w_peak, r_w_peak = rdf_peak(rw)
    g_e_peak, r_e_peak = rdf_peak(re)

    # bulk solvent oxygen density (NP volume from its mass and 2.2 g/cm3)
    v_box = float(np.prod(u.dimensions[:3]) / 1000.0)  # nm3
    v_np = float(si.masses.sum() * 1.66054e-3 / 2.2)
    rho_o_bulk = (n_eth + n_sol) / (v_box - v_np) if v_box > v_np else np.nan

    msg = (f"x_bulk={x_bulk:.3f} rcut={r_cut_local:.3f} nm "
           f"CN_W={cn_w:.3f}+/-{cn_w_err:.3f} CN_E={cn_e:.3f}+/-{cn_e_err:.3f} "
           f"x_shell={x_shell:.4f}+/-{x_shell_err:.4f} dx={dx:+.4f} "
           f"x_far={x_far:.3f} enrich={enrich:.3f} dG_EW={dgew:+.3f} nm3")
    print("  " + msg, flush=True)

    rows.append({
        "x_etoh_bulk": x_bulk,
        "epsilon_mix": round(eps_mix(x), 2),
        "n_ETH": n_eth, "n_SOL": n_sol, "n_frames": len(u.trajectory),
        "r_cut_nm": round(r_cut_local, 3),
        "r_cut_rdf_first_min_nm": round(r_cut_rdf, 3) if np.isfinite(r_cut_rdf) else np.nan,
        "CN_OW": cn_w, "CN_OW_err": cn_w_err,
        "CN_OA": cn_e, "CN_OA_err": cn_e_err,
        "x_etoh_shell": x_shell, "x_etoh_shell_err": x_shell_err,
        "delta_x": dx, "delta_x_err": dx_err,
        "enrichment_factor": enrich,
        "x_etoh_far": x_far, "delta_x_far": dx_far,
        "surface_excess_E_per_Si": excess,
        "rho_O_bulk_nm3": rho_o_bulk,
        "g_SiOW_peak": g_w_peak, "r_SiOW_peak": r_w_peak,
        "g_SiOAA_peak": g_e_peak, "r_SiOAA_peak": r_e_peak,
        "G_W_nm3": gw, "G_E_nm3": ge, "G_E_minus_G_W_nm3": dgew,
    })

    # cutoff sensitivity
    for rc in RC_SENS:
        xs = []
        for ts in u.trajectory:
            dow = distance_array(ow.positions, si.positions, box=u.dimensions).min(axis=1) if len(ow) else np.array([])
            doe = distance_array(oa.positions, si.positions, box=u.dimensions).min(axis=1) if len(oa) else np.array([])
            nw = int((dow < rc * 10).sum())
            ne = int((doe < rc * 10).sum())
            xs.append(ne / (ne + nw) if (ne + nw) else np.nan)
        sens_rows.append({"x_etoh_bulk": x_bulk, "r_cut_nm": rc,
                          "x_etoh_shell": float(np.nanmean(xs)),
                          "delta_x": float(np.nanmean(xs)) - x_bulk,
                          "x_etoh_shell_err": block_error(xs)})

    # KB running integral at a few radii
    if rw is not None:
        for rr in [0.8, 1.0, 1.2, 1.5]:
            kb_rows.append({"x_etoh_bulk": x_bulk, "r_nm": rr,
                            "G_W": kb_integral(rw[0], rw[1], rr),
                            "G_E": kb_integral(re[0], re[1], rr) if re is not None else np.nan})
    else:
        for rr in [0.8, 1.0, 1.2, 1.5]:
            kb_rows.append({"x_etoh_bulk": x_bulk, "r_nm": rr,
                            "G_W": np.nan,
                            "G_E": kb_integral(re[0], re[1], rr) if re is not None else np.nan})

df = pd.DataFrame(rows).sort_values("x_etoh_bulk").reset_index(drop=True)
df["x_key"] = df.x_etoh_bulk.round(1)
df["z_score"] = np.where(df.delta_x_err > 0, df.delta_x / df.delta_x_err, np.nan)
df["ideal_mixing_consistent"] = np.where(np.isfinite(df.z_score), np.abs(df.z_score) < 2, np.nan)
df["kb_sign_consistent"] = np.where(
    np.isfinite(df.G_E_minus_G_W_nm3),
    np.sign(df.delta_x) == np.sign(df.G_E_minus_G_W_nm3), np.nan)
# total solvent coordination and normalized shell density
df["CN_total"] = df.CN_OW + df.CN_OA
i0 = df.x_etoh_bulk.idxmin()
v_shell = df.loc[i0, "CN_total"] / df.loc[i0, "rho_O_bulk_nm3"]
df["CN_total_expected"] = df.rho_O_bulk_nm3 * v_shell
df["solvent_density_ratio"] = df.CN_total / df.CN_total_expected
df.to_csv(OUT / "preferential_solvation.csv", index=False)
pd.DataFrame(sens_rows).to_csv(OUT / "cutoff_sensitivity.csv", index=False)
pd.DataFrame(kb_rows).to_csv(OUT / "kb_integrals.csv", index=False)

print("\n=== SUMMARY ===")
print(df[["x_etoh_bulk", "r_cut_nm", "CN_OW", "CN_OA", "x_etoh_shell",
          "delta_x", "delta_x_err", "enrichment_factor", "x_etoh_far",
          "G_E_minus_G_W_nm3"]].to_string(index=False))

# ---------------- correlations ----------------
corr = {}
interior = df[(df.x_etoh_bulk > 0) & (df.x_etoh_bulk < 1)].copy()
if len(interior) >= 3:
    for col in ["x_etoh_bulk", "epsilon_mix", "CN_OW", "CN_OA"]:
        corr[f"pearson_dx_vs_{col}"] = float(np.corrcoef(interior.delta_x, interior[col])[0, 1])
    m = interior.G_E_minus_G_W_nm3.notna()
    if m.sum() >= 3:
        corr["pearson_dx_vs_KB_EW"] = float(np.corrcoef(
            interior.loc[m, "delta_x"], interior.loc[m, "G_E_minus_G_W_nm3"])[0, 1])
        corr["spearman_dx_vs_KB_EW"] = float(
            pd.Series(interior.loc[m, "delta_x"].values).corr(
                pd.Series(interior.loc[m, "G_E_minus_G_W_nm3"].values), method="spearman"))
    # linear and quadratic fits
    for deg in (1, 2):
        p = np.polyfit(interior.x_etoh_bulk, interior.delta_x, deg)
        pred = np.polyval(p, interior.x_etoh_bulk)
        ss_res = float(np.sum((interior.delta_x - pred) ** 2))
        ss_tot = float(np.sum((interior.delta_x - interior.delta_x.mean()) ** 2))
        corr[f"fit_deg{deg}_coeffs"] = [float(v) for v in p]
        corr[f"fit_deg{deg}_R2"] = 1 - ss_res / ss_tot if ss_tot else np.nan

# merge Stage-A order parameters
op = pd.read_csv(REPO / "results" / "order_parameters.csv")
op["x_etoh_bulk"] = op["condition"].str.extract(r"cond(\d+)").astype(int) / 10.0
op["x_key"] = op["x_etoh_bulk"].round(1)
op = op.rename(columns={"si_o_cn": "stageA_si_o_cn", "si_si_cn": "stageA_si_si_cn",
                        "oo_cn": "stageA_oo_cn", "oh_cn": "stageA_oh_cn"})
df2 = df.merge(op[["x_key", "stageA_si_o_cn", "stageA_si_si_cn",
                   "stageA_oo_cn", "stageA_oh_cn"]], on="x_key", how="left")
df2.to_csv(OUT / "preferential_solvation_with_order_params.csv", index=False)
for col in ["stageA_si_o_cn", "stageA_si_si_cn", "stageA_oo_cn", "stageA_oh_cn"]:
    m = df2[col].notna() & df2.delta_x.notna()
    if m.sum() >= 3 and df2.loc[m, col].std() > 0:
        corr[f"pearson_dx_vs_{col}"] = float(np.corrcoef(df2.loc[m, "delta_x"], df2.loc[m, col])[0, 1])
        corr[f"spearman_dx_vs_{col}"] = float(pd.Series(df2.loc[m, "delta_x"]).corr(
            pd.Series(df2.loc[m, col]), method="spearman"))

# merge six-composition free energy
six = pd.read_csv(REPO / "results" / "six_fast" / "six_summary.csv")
six["x_key"] = six["x_etoh"].round(1)
df3 = df.merge(six[["x_key", "DG_solv_kJ", "DG_err_kJ"]],
               on="x_key", how="inner")
# local dielectric estimate from the first-shell composition
df3["epsilon_local"] = df3.x_etoh_shell.apply(eps_mix)
df3.to_csv(OUT / "preferential_solvation_with_dG.csv", index=False)
if len(df3) >= 3:
    for xcol in ["x_etoh_bulk", "x_etoh_shell", "epsilon_mix", "epsilon_local"]:
        corr[f"pearson_DGsolv_vs_{xcol}"] = float(np.corrcoef(df3[xcol], df3.DG_solv_kJ)[0, 1])
        p = np.polyfit(df3[xcol], df3.DG_solv_kJ, 1)
        pred = np.polyval(p, df3[xcol])
        ss_res = float(np.sum((df3.DG_solv_kJ - pred) ** 2))
        ss_tot = float(np.sum((df3.DG_solv_kJ - df3.DG_solv_kJ.mean()) ** 2))
        corr[f"R2_DGsolv_vs_{xcol}"] = 1 - ss_res / ss_tot if ss_tot else np.nan
    # same, excluding the known x=0 outlier
    dg = df3[df3.x_etoh_bulk > 0.01]
    if len(dg) >= 3:
        for xcol in ["x_etoh_bulk", "x_etoh_shell", "epsilon_mix", "epsilon_local"]:
            corr[f"excl0_pearson_DGsolv_vs_{xcol}"] = float(np.corrcoef(dg[xcol], dg.DG_solv_kJ)[0, 1])
            p = np.polyfit(dg[xcol], dg.DG_solv_kJ, 1)
            pred = np.polyval(p, dg[xcol])
            ss_res = float(np.sum((dg.DG_solv_kJ - pred) ** 2))
            ss_tot = float(np.sum((dg.DG_solv_kJ - dg.DG_solv_kJ.mean()) ** 2))
            corr[f"excl0_R2_DGsolv_vs_{xcol}"] = 1 - ss_res / ss_tot if ss_tot else np.nan

(OUT / "correlations.json").write_text(json.dumps(corr, indent=2))
print("\n=== CORRELATIONS ===")
print(json.dumps(corr, indent=2))

# ---------------- plots ----------------
plt.rcParams.update({
    "font.family": "serif", "font.size": 11,
    "axes.labelsize": 12, "axes.titlesize": 12, "axes.titleweight": "bold",
    "legend.fontsize": 8, "savefig.dpi": 1200, "savefig.bbox": "tight",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.2,
})

# 1. Delta x vs bulk
fig, ax = plt.subplots(figsize=(5.6, 3.6))
ax.axhline(0, color="#264653", lw=1.0, ls="--", label="ideal mixing")
ax.axhspan(-0.02, 0.02, color="#264653", alpha=0.08)
ax.errorbar(df.x_etoh_bulk, df.delta_x, yerr=df.delta_x_err,
            fmt="o-", color="#E76F51", capsize=3, ms=5, label=r"$\Delta x$")
if "fit_deg2_coeffs" in corr:
    xf = np.linspace(0.05, 0.95, 100)
    yf = np.polyval(corr["fit_deg2_coeffs"], xf)
    ax.plot(xf, yf, "--", color="#264653", lw=1.0,
            label=f"quadratic fit (R$^2$={corr['fit_deg2_R2']:.2f})")
ax.set_xlabel(r"bulk ethanol mole fraction $x_{\mathrm{EtOH}}$")
ax.set_ylabel(r"$\Delta x = x_{\mathrm{EtOH}}^{\mathrm{shell}} - x_{\mathrm{EtOH}}^{\mathrm{bulk}}$")
ax.set_title("Preferential solvation of the silica surface")
ax.set_xlim(-0.02, 1.02)
ax.legend(loc="lower left")
fig.tight_layout()
fig.savefig(OUT / "delta_x_vs_bulk_1200.pdf")
fig.savefig(OUT / "delta_x_vs_bulk_1200.png")
plt.close(fig)

# 2. x_shell vs x_bulk
fig, ax = plt.subplots(figsize=(5.2, 3.6))
ax.plot([0, 1], [0, 1], "--", color="#264653", lw=1.0, label="ideal (y=x)")
ax.errorbar(df.x_etoh_bulk, df.x_etoh_shell, yerr=df.x_etoh_shell_err,
            fmt="o-", color="#2A9D8F", capsize=3, ms=5, label="simulation")
ax.set_xlabel(r"bulk $x_{\mathrm{EtOH}}$")
ax.set_ylabel(r"first-shell $x_{\mathrm{EtOH}}$")
ax.set_title("Local vs bulk composition")
ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
ax.legend(loc="upper left")
fig.tight_layout()
fig.savefig(OUT / "xshell_vs_bulk_1200.pdf")
fig.savefig(OUT / "xshell_vs_bulk_1200.png")
plt.close(fig)

# 3. CNs vs x
fig, ax = plt.subplots(figsize=(5.6, 3.6))
ax.errorbar(df.x_etoh_bulk, df.CN_OW, yerr=df.CN_OW_err, fmt="o-",
            color="#2A9D8F", capsize=3, ms=5, label=r"water O ($r<r_c$)")
ax.errorbar(df.x_etoh_bulk, df.CN_OA, yerr=df.CN_OA_err, fmt="s-",
            color="#E76F51", capsize=3, ms=5, label=r"ethanol O ($r<r_c$)")
ax.set_xlabel(r"bulk $x_{\mathrm{EtOH}}$")
ax.set_ylabel(r"coordination number per Si")
ax.set_title("First-shell coordination")
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "cn_vs_composition_1200.pdf")
fig.savefig(OUT / "cn_vs_composition_1200.png")
plt.close(fig)

# 4. RDFs with cutoff, selected compositions
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.4), sharex=True)
for x in [0.1, 0.2, 0.5, 0.8]:
    if x not in rdf_store:
        continue
    st = rdf_store[x]
    if st["OW"] is not None:
        axes[0].plot(st["OW"][0], st["OW"][1], lw=1.2, label=f"x={x:.1f}")
    if st["OA"] is not None:
        axes[1].plot(st["OA"][0], st["OA"][1], lw=1.2, label=f"x={x:.1f}")
for ax, title in zip(axes, [r"Si–O$_{\mathrm{water}}$", r"Si–O$_{\mathrm{ethanol}}$"]):
    ax.axvline(R_CUT, color="#264653", ls=":", lw=1.0)
    ax.set_xlim(0.2, 0.8)
    ax.set_xlabel("r (nm)")
    ax.set_ylabel("g(r)")
    ax.set_title(title)
axes[0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(OUT / "rdf_first_shell_1200.pdf")
fig.savefig(OUT / "rdf_first_shell_1200.png")
plt.close(fig)

# 5. KB running integrals
fig, ax = plt.subplots(figsize=(5.6, 3.6))
kall = pd.DataFrame(kb_rows)
for x in [0.2, 0.5, 0.8]:
    k = kall[np.isclose(kall.x_etoh_bulk, x, atol=0.01)]
    if len(k):
        ax.plot(k.r_nm, k.G_E - k.G_W, "o-", ms=4, label=f"x={x:.1f}")
ax.axhline(0, color="#264653", lw=1.0, ls="--")
ax.set_xlabel(r"$R$ (nm)")
ax.set_ylabel(r"$G_E(R) - G_W(R)$ (nm$^3$)")
ax.set_title("KB-style consistency check")
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "kb_running_1200.pdf")
fig.savefig(OUT / "kb_running_1200.png")
plt.close(fig)

# 6. Delta x vs free energy (six compositions)
if len(df3) >= 3:
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    ax.errorbar(df3.delta_x, df3.DG_solv_kJ, xerr=df3.delta_x_err,
                yerr=df3.DG_err_kJ, fmt="o", color="#E76F51", capsize=3, ms=5)
    for _, r in df3.iterrows():
        ax.annotate(f"{r.x_etoh_bulk:.1f}", (r.delta_x, r.DG_solv_kJ),
                    textcoords="offset points", xytext=(5, 4), fontsize=7)
    ax.axhline(0, color="#264653", lw=0.8, ls="--")
    ax.set_xlabel(r"$\Delta x$")
    ax.set_ylabel(r"$\Delta G_{\mathrm{solv}}$ (kJ/mol)")
    ax.set_title("Local composition vs solvation free energy")
    fig.tight_layout()
    fig.savefig(OUT / "delta_x_vs_dGsolv_1200.pdf")
    fig.savefig(OUT / "delta_x_vs_dGsolv_1200.png")
    plt.close(fig)

print("\nWROTE", OUT)
