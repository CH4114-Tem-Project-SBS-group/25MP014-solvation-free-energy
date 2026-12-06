#!/usr/bin/env python3
"""Interfacial structure and preferential solvation of the silica nanoparticle.

Reads the coupled-state trajectory written by fe_silica_solvation.lmp
(condNN/q/traj.lammpstrj, also .xz/.gz; the particle is rigid at the origin) and
computes, per composition:
  * Si-O(water) and Si-O(ethanol) radial distribution functions (README challenge),
    silanol-site RDFs (Oh-O, Hh-O) and first-shell coordination numbers
  * proximal distribution of solvent O around the particle surface (distance to the
    nearest particle heavy atom), shell volume from a grid
  * first-shell composition x_EtOH^shell versus the bulk composition x_EtOH^bulk
    (bulk = molecules farther than 10 A from the surface):  dx = x_shell - x_bulk,
    with two shell definitions (A: proximal minimum, B: Si-O RDF minimum)
  * local mole fraction x_EtOH(d) as a function of distance from the surface
  * Kirkwood-Buff integrals G_NP,W and G_NP,E from radial densities about the particle
    centre, finite-size corrected (Ganguly & van der Vegt, JCTC 9, 1347 (2013)),
    and the preferential binding coefficient nu = rho_E (G_NE - G_NW)
  * silanol-solvent hydrogen bonds (donor / acceptor, water / ethanol)
  * orientation of shell water dipoles and ethanol O->CH3 axes relative to the
    local surface normal, water tetrahedral order q (shell vs bulk)
  * bulk solvent density (force-field check) and a rough dielectric constant from
    solvent dipole fluctuations (short trajectory: indicative only)

usage: python structure_analysis.py RUNS_DIR [OUT_DIR] [--skip PS]
"""
import glob
import gzip
import io
import json
import lzma
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

T = 300.0
KB = 0.0019872043
COULOMB = 332.06371          # kcal mol^-1 A e^-2
NA = 6.02214076e23
Q = {5: -0.8476, 6: 0.4238, 7: 0.0, 8: 0.265, 9: -0.700, 10: 0.435}
MASS = {5: 15.9994, 6: 1.008, 7: 15.035, 8: 14.027, 9: 15.999, 10: 1.008}
NP_HEAVY = (1, 2, 3)
D_BULK = 10.0                # A from the surface: bulk region


def opener(path):
    if path.endswith(".xz"):
        return lzma.open(path, "rt")
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def find_traj(cdir):
    for base in ("q/traj.lammpstrj", "traj.lammpstrj"):
        for ext in ("", ".xz", ".gz"):
            p = os.path.join(cdir, base + ext)
            if os.path.exists(p):
                return p
    return None


def frames(path):
    """Yield (step, L, ids, mol, type, xyz) for every frame (box assumed cubic, fixed)."""
    with opener(path) as fh:
        while True:
            line = fh.readline()
            if not line:
                return
            if not line.startswith("ITEM: TIMESTEP"):
                continue
            step = int(fh.readline())
            fh.readline()
            n = int(fh.readline())
            fh.readline()
            lo, hi = map(float, fh.readline().split()[:2])
            fh.readline(), fh.readline()
            fh.readline()  # ITEM: ATOMS id mol type x y z
            block = "".join(fh.readline() for _ in range(n))
            a = np.loadtxt(io.StringIO(block))
            yield step, hi - lo, a[:, 0].astype(int), a[:, 1].astype(int), a[:, 2].astype(int), a[:, 3:6]


def mic(v, L):
    return v - L * np.round(v / L)


def first_min(r, g, rlo, rhi):
    """Position of the first minimum after the first maximum within [rlo, rhi]."""
    m = (r >= rlo) & (r <= rhi)
    rr, gg = r[m], np.convolve(g[m], np.ones(3) / 3, mode="same")
    if len(gg) < 5:
        return None
    imax = int(np.argmax(gg[: len(gg) // 2 + 1]))
    imin = imax + int(np.argmin(gg[imax:]))
    return float(rr[imin])


def blocks_err(x, nb=5):
    x = np.asarray(x, float)
    if len(x) < nb:
        return float("nan")
    b = np.array([c.mean() for c in np.array_split(x, nb)])
    return float(b.std(ddof=1) / np.sqrt(nb))


def analyse(cdir, out, skip_ps=20.0):
    path = find_traj(cdir)
    if path is None:
        return None
    comp = int(os.path.basename(os.path.normpath(cdir))[4:6])
    it = frames(path)
    step0, L, ids, mol, typ, x0 = next(it)
    order = np.argsort(ids)
    mol, typ = mol[order], typ[order]
    np_heavy = np.isin(typ, NP_HEAVY)
    si, ob, oh, hh = (np.where(typ == t)[0] for t in (1, 2, 3, 4))
    # pair every silanol O with its own H (nearest Hh, ~0.97 A)
    x0s = mic(x0[order], L)
    hh = hh[np.argmin(np.linalg.norm(x0s[oh][:, None] - x0s[hh][None], axis=-1), axis=1)]
    ow, oe, c2, c3 = (np.where(typ == t)[0] for t in (5, 9, 8, 7))
    # molecule bookkeeping (atoms of a molecule are consecutive: water O H H, ethanol CH3 CH2 O H)
    hw1, hw2 = ow + 1, ow + 2
    he = oe + 1
    assert (typ[hw1] == 6).all() and (typ[hw2] == 6).all(), "unexpected water layout"
    if len(oe):
        assert (typ[c3] == 7).all() and (typ[oe - 1] == 8).all() and (typ[he] == 10).all(), "unexpected ethanol layout"
    solv = np.where(typ >= 5)[0]
    nW, nE = len(ow), len(oe)
    xb_global = nE / max(nW + nE, 1)
    rnp = x0[order][np_heavy]
    rnp = mic(rnp, L)
    tree_np = cKDTree(rnp)
    # shell-volume function V(d): grid points vs distance to the nearest particle heavy atom
    ng = int(round(L / 0.5))
    hg = L / ng
    g = -L / 2 + hg * (np.arange(ng) + 0.5)
    G = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    dgrid, _ = tree_np.query(G)
    vox = hg ** 3
    dd = 0.1
    dbins = np.arange(0.0, L / 2 + dd, dd)
    vol_d = np.histogram(dgrid, dbins)[0] * vox
    V_bulk = (dgrid > D_BULK).sum() * vox
    rbins = np.arange(0.0, L / 2 + 0.2, 0.2)
    rc = 0.5 * (rbins[1:] + rbins[:-1])
    shell_vol_r = 4.0 / 3.0 * np.pi * (rbins[1:] ** 3 - rbins[:-1] ** 3)
    rdf_bins = np.arange(0.0, 12.0 + 0.05, 0.05)
    rdf_c = 0.5 * (rdf_bins[1:] + rdf_bins[:-1])

    acc = dict(rad_W=0, rad_E=0, prox_W=0, prox_E=0, rdf_SiW=0, rdf_SiE=0, rdf_OhW=0, rdf_OhE=0,
               rdf_HhW=0, rdf_HhE=0, xloc_E=0, xloc_W=0)
    per = dict(step=[], nW_bulk=[], nE_bulk=[], hb_don_W=[], hb_don_E=[], hb_acc_W=[], hb_acc_E=[],
               hb_ob_W=[], hb_ob_E=[], M=[], d_minW=[], d_minE=[], si_dW=[], si_dE=[])
    orient_W, orient_E, q_shell, q_bulk = [], [], [], []
    shell_store = []           # per frame: proximal distance of every solvent O, and min Si distance
    nfr = 0
    for k, (step, Lf, ids_, _, _, x) in enumerate(_chain([(step0, L, ids, None, None, x0)], it)):
        if (step - step0) * 2.0e-3 < skip_ps:
            continue
        x = mic(x[np.argsort(ids_)], L)
        nfr += 1
        xow, xoe = x[ow], x[oe]
        # whole molecules relative to their O
        vh1, vh2 = mic(x[hw1] - xow, L), mic(x[hw2] - xow, L)
        # radial densities about the particle centre
        acc["rad_W"] += np.histogram(np.linalg.norm(xow, axis=1), rbins)[0]
        acc["rad_E"] += np.histogram(np.linalg.norm(xoe, axis=1), rbins)[0] if nE else 0
        # proximal distances to the surface
        dW, iW = tree_np.query(xow) if nW else (np.zeros(0), np.zeros(0, int))
        dE, iE = tree_np.query(xoe) if nE else (np.zeros(0), np.zeros(0, int))
        acc["prox_W"] += np.histogram(dW, dbins)[0]
        acc["prox_E"] += np.histogram(dE, dbins)[0] if nE else 0
        # Si-O(solvent) RDF and minimum Si distance of every solvent O
        xsi = x[si]
        for key, xs in (("W", xow), ("E", xoe)):
            if not len(xs):
                per["si_d" + key].append(np.zeros(0))
                continue
            dmat = np.linalg.norm(xs[:, None, :] - xsi[None, :, :], axis=-1)
            acc["rdf_Si" + key] += np.histogram(dmat.ravel(), rdf_bins)[0]
            per["si_d" + key].append(dmat.min(1))
            for site, idx in (("Oh", oh), ("Hh", hh)):
                dm = np.linalg.norm(xs[:, None, :] - x[idx][None, :, :], axis=-1)
                acc[f"rdf_{site}{key}"] += np.histogram(dm.ravel(), rdf_bins)[0]
        per["d_minW"].append(dW)
        per["d_minE"].append(dE)
        per["step"].append(step)
        per["nW_bulk"].append(int((dW > D_BULK).sum()))
        per["nE_bulk"].append(int((dE > D_BULK).sum()))
        # hydrogen bonds  (O...O < 3.5 A, angle < 30 deg)
        def hb_count(don_O, don_H, acc_O):
            if not len(don_O) or not len(acc_O):
                return 0
            t = cKDTree(acc_O)
            n = 0
            for i, lst in enumerate(t.query_ball_point(don_O, 3.5)):
                if not lst:
                    continue
                v1 = don_H[i] - don_O[i]
                v1 /= np.linalg.norm(v1)
                v2 = acc_O[lst] - don_O[i]
                c = (v2 @ v1) / np.linalg.norm(v2, axis=1)
                n += int((c > np.cos(np.radians(30))).sum())
            return n
        xoh, xhh, xob = x[oh], x[hh], x[ob]
        per["hb_don_W"].append(hb_count(xoh, xhh, xow))
        per["hb_don_E"].append(hb_count(xoh, xhh, xoe))
        # solvent donors to silanol O and to bridging O (only shell molecules matter)
        nearW, nearE = dW < 4.0, dE < 4.0
        hwW = np.concatenate([xow[nearW] + vh1[nearW], xow[nearW] + vh2[nearW]])
        owW = np.concatenate([xow[nearW], xow[nearW]])
        xheE = xoe[nearE] + mic(x[he][nearE] - xoe[nearE], L) if nE else np.zeros((0, 3))
        per["hb_acc_W"].append(hb_count(owW, hwW, xoh))
        per["hb_acc_E"].append(hb_count(xoe[nearE], xheE, xoh) if nE else 0)
        per["hb_ob_W"].append(hb_count(owW, hwW, xob))
        per["hb_ob_E"].append(hb_count(xoe[nearE], xheE, xob) if nE else 0)
        # orientation relative to the local surface normal (nearest heavy atom -> solvent O)
        if nW:
            nrm = xow - rnp[iW]
            nrm /= np.linalg.norm(nrm, axis=1)[:, None]
            dip = 0.5 * (vh1 + vh2)
            dip /= np.linalg.norm(dip, axis=1)[:, None]
            orient_W.append(np.stack([dW, np.sum(dip * nrm, axis=1)], 1))
        if nE:
            nrm = xoe - rnp[iE]
            nrm /= np.linalg.norm(nrm, axis=1)[:, None]
            ax = mic(x[c3] - xoe, L)
            ax /= np.linalg.norm(ax, axis=1)[:, None]
            orient_E.append(np.stack([dE, np.sum(ax * nrm, axis=1)], 1))
        # tetrahedral order of water (4 nearest O of any kind, periodic)
        if nW >= 5:
            allO = np.concatenate([xow, xoe, x[oh], x[ob]]) + L / 2
            allO = np.mod(allO, L)
            tq = cKDTree(allO, boxsize=L)
            _, nb = tq.query(np.mod(xow + L / 2, L), k=5)
            vecs = mic(allO[nb[:, 1:]] - np.mod(xow + L / 2, L)[:, None, :], L)
            vecs /= np.linalg.norm(vecs, axis=2)[:, :, None]
            s = 0.0
            for a in range(3):
                for b in range(a + 1, 4):
                    s = s + (np.sum(vecs[:, a] * vecs[:, b], axis=1) + 1.0 / 3.0) ** 2
            q = 1.0 - 3.0 / 8.0 * s
            q_shell.append(q[dW < 3.6])
            q_bulk.append(q[dW > D_BULK])
        # solvent dipole (whole molecules)
        M = (Q[5] * xow + Q[6] * (2 * xow + vh1 + vh2)).sum(0) if nW else np.zeros(3)
        if nE:
            for idx, qq in ((c2, Q[8]), (he, Q[10])):
                M = M + qq * (xoe + mic(x[idx] - xoe, L)).sum(0)
            M = M + Q[9] * xoe.sum(0)
        per["M"].append(M)
    if nfr == 0:
        return None

    # ---------------------------------------------------------------- densities
    rhoW_b = np.mean(per["nW_bulk"]) / V_bulk
    rhoE_b = np.mean(per["nE_bulk"]) / V_bulk
    mass_b = (np.mean(per["nW_bulk"]) * 18.0154 + np.mean(per["nE_bulk"]) * 46.069) / V_bulk / NA * 1e24
    dc_ = 0.5 * (dbins[1:] + dbins[:-1])
    with np.errstate(divide="ignore", invalid="ignore"):
        gpW = np.where(vol_d > 0, acc["prox_W"] / (vol_d * nfr) / rhoW_b, np.nan) if nW else np.zeros_like(dc_)
        gpE = np.where(vol_d > 0, acc["prox_E"] / (vol_d * nfr) / rhoE_b, np.nan) if nE else np.zeros_like(dc_)
        rho_rW = acc["rad_W"] / (shell_vol_r * nfr)
        rho_rE = acc["rad_E"] / (shell_vol_r * nfr) if nE else np.zeros_like(rc)
    # shell definitions: A = first minimum of the proximal distribution of all solvent O
    gp_all = np.nan_to_num((np.asarray(acc["prox_W"]) + np.asarray(acc["prox_E"]) if nE else acc["prox_W"])
                           / np.maximum(vol_d * nfr, 1e-9))
    dA = first_min(dc_, gp_all, 2.0, 5.5) or 3.6
    # B = first minimum of the Si-O(solvent) RDF (water and ethanol O pooled)
    shell_rdf = 4 * np.pi * rdf_c ** 2 * 0.05
    rdf_SiW = acc["rdf_SiW"] / (len(si) * nfr * shell_rdf * max(rhoW_b, 1e-12)) if nW else np.zeros_like(rdf_c)
    rdf_SiE = acc["rdf_SiE"] / (len(si) * nfr * shell_rdf * max(rhoE_b, 1e-12)) if nE else np.zeros_like(rdf_c)
    rho_tot = rhoW_b + rhoE_b
    rdf_SiO = (np.asarray(acc["rdf_SiW"]) + (np.asarray(acc["rdf_SiE"]) if nE else 0)) / (len(si) * nfr * shell_rdf * rho_tot)
    dB = first_min(rdf_c, rdf_SiO, 2.8, 6.5) or 4.6

    def shell_stats(dlist_W, dlist_E, cut):
        nw = np.array([(d < cut).sum() for d in dlist_W])
        ne = np.array([(d < cut).sum() for d in dlist_E]) if nE else np.zeros_like(nw)
        xs = ne.sum() / max(ne.sum() + nw.sum(), 1)
        xs_t = ne / np.maximum(ne + nw, 1)
        return dict(cut=cut, nW=float(nw.mean()), nE=float(ne.mean()), x_shell=float(xs),
                    x_shell_err=blocks_err(xs_t))

    nWb, nEb = np.array(per["nW_bulk"]), np.array(per["nE_bulk"])
    xb_t = nEb / np.maximum(nWb + nEb, 1)
    x_bulk = float(nEb.sum() / max((nWb + nEb).sum(), 1))
    shA = shell_stats(per["d_minW"], per["d_minE"], dA)
    shB = shell_stats(per["si_dW"], per["si_dE"], dB)
    for sh in (shA, shB):
        sh["dx"] = sh["x_shell"] - x_bulk
        sh["dx_err"] = float(np.hypot(sh["x_shell_err"], blocks_err(xb_t)))
        xs = sh["x_shell"]
        sh["selectivity"] = (float(xs / (1 - xs) / (x_bulk / (1 - x_bulk)))
                             if 0 < x_bulk < 1 and 0 < xs < 1 else None)
    # local mole fraction profile x_E(d)
    with np.errstate(divide="ignore", invalid="ignore"):
        xloc = np.asarray(acc["prox_E"]) / (np.asarray(acc["prox_E"]) + np.asarray(acc["prox_W"])) if nE else np.zeros_like(dc_)

    # ---------------------------------------------------------------- Kirkwood-Buff
    V = L ** 3
    kb = {}
    for key, rho_r, rho_b, N in (("W", rho_rW, rhoW_b, nW), ("E", rho_rE, rhoE_b, nE)):
        if N == 0 or rho_b <= 0:
            kb[key] = None
            continue
        gr = rho_r / rho_b
        dN = np.cumsum(4 * np.pi * rc ** 2 * 0.2 * rho_b * (gr - 1.0))      # excess number within r
        Vr = 4.0 / 3.0 * np.pi * rbins[1:] ** 3
        corr = N * (1 - Vr / V) / (N * (1 - Vr / V) - dN)                    # Ganguly-van der Vegt
        gc = gr * corr
        G = np.cumsum(4 * np.pi * rc ** 2 * 0.2 * (gc - 1.0))               # A^3
        m = (rc >= 14.0) & (rc <= L / 2 - 1.0)
        kb[key] = dict(G_plateau=float(G[m].mean()) if m.any() else float(G[-1]),
                       G_sd=float(G[m].std()) if m.any() else float("nan"), G=G.tolist())
    nu = (rhoE_b * (kb["E"]["G_plateau"] - kb["W"]["G_plateau"])
          if kb.get("E") and kb.get("W") else None)

    # ---------------------------------------------------------------- order parameters
    def orient_stats(lst, cut):
        if not lst:
            return None
        a = np.concatenate(lst)
        sh = a[a[:, 0] < cut, 1]
        bk = a[a[:, 0] > D_BULK, 1]
        return dict(P1_shell=float(sh.mean()), P2_shell=float(np.mean(1.5 * sh ** 2 - 0.5)),
                    P1_bulk=float(bk.mean()) if len(bk) else None,
                    hist_shell=np.histogram(sh, np.linspace(-1, 1, 21), density=True)[0].tolist())
    oW, oE = orient_stats(orient_W, dA), orient_stats(orient_E, dA)
    q_sh = np.concatenate(q_shell) if q_shell else np.zeros(0)
    q_bk = np.concatenate(q_bulk) if q_bulk else np.zeros(0)
    M = np.array(per["M"])
    kT_e = KB * T / COULOMB
    eps = 1.0 + 4 * np.pi * (np.mean(np.sum(M ** 2, 1)) - np.sum(M.mean(0) ** 2)) / (3 * V * kT_e)
    hb = {k: float(np.mean(per[k])) / len(oh) for k in
          ("hb_don_W", "hb_don_E", "hb_acc_W", "hb_acc_E")}
    hb.update({k: float(np.mean(per[k])) / len(ob) for k in ("hb_ob_W", "hb_ob_E")})

    # coordination numbers of solvent O around silanol O (first minimum of Oh-O RDF)
    def rdf_norm(h, nsite, rho):
        return h / (nsite * nfr * shell_rdf * rho) if rho > 0 else np.zeros_like(rdf_c)
    rOhW = rdf_norm(np.asarray(acc["rdf_OhW"], float), len(oh), rhoW_b)
    rOhE = rdf_norm(np.asarray(acc["rdf_OhE"], float), len(oh), rhoE_b)
    rHhW = rdf_norm(np.asarray(acc["rdf_HhW"], float), len(hh), rhoW_b)
    rHhE = rdf_norm(np.asarray(acc["rdf_HhE"], float), len(hh), rhoE_b)
    rOh_all = (np.asarray(acc["rdf_OhW"], float) + np.asarray(acc["rdf_OhE"], float)) / (len(oh) * nfr * shell_rdf * rho_tot)
    rcOh = first_min(rdf_c, rOh_all, 2.3, 4.2) or 3.3
    mOh = rdf_c <= rcOh
    cn_OhW = float(np.sum(acc["rdf_OhW"] * mOh) / (len(oh) * nfr)) if nW else 0.0
    cn_OhE = float(np.sum(acc["rdf_OhE"] * mOh) / (len(oh) * nfr)) if nE else 0.0

    res = dict(comp=comp, x_EtOH_nominal=comp / 10, nW=nW, nE=nE, L=L, frames=nfr,
               x_global=xb_global, x_bulk=x_bulk, x_bulk_err=blocks_err(xb_t),
               rho_bulk_W=rhoW_b, rho_bulk_E=rhoE_b, density_bulk_gcc=mass_b,
               shell_A_proximal=shA, shell_B_SiO_rdf=shB,
               KB_G_NW=kb["W"]["G_plateau"] if kb.get("W") else None,
               KB_G_NE=kb["E"]["G_plateau"] if kb.get("E") else None,
               KB_nu_EtOH=nu, hbonds_per_site=hb, cn_Oh_W=cn_OhW, cn_Oh_E=cn_OhE, rc_Oh=rcOh,
               orient_water=oW, orient_ethanol=oE,
               q_water_shell=float(q_sh.mean()) if len(q_sh) else None,
               q_water_bulk=float(q_bk.mean()) if len(q_bk) else None,
               eps_estimate=float(eps), V_bulk_fraction=V_bulk / V)
    os.makedirs(out, exist_ok=True)
    tag = f"cond{comp:02d}"
    with open(os.path.join(out, f"{tag}_structure.json"), "w") as f:
        json.dump(res, f, indent=1)
    np.savetxt(os.path.join(out, f"{tag}_rdf.csv"),
               np.column_stack([rdf_c, rdf_SiW, rdf_SiE, rOhW, rOhE, rHhW, rHhE]), delimiter=",",
               header="r_A,g_Si_OW,g_Si_OE,g_Oh_OW,g_Oh_OE,g_Hh_OW,g_Hh_OE", comments="", fmt="%.5g")
    np.savetxt(os.path.join(out, f"{tag}_proximal.csv"),
               np.column_stack([dc_, vol_d, gpW, gpE, np.nan_to_num(xloc)]), delimiter=",",
               header="d_A,shell_volume_A3,g_prox_OW,g_prox_OE,x_EtOH_local", comments="", fmt="%.5g")
    np.savetxt(os.path.join(out, f"{tag}_radial.csv"),
               np.column_stack([rc, rho_rW, rho_rE,
                                kb["W"]["G"] if kb.get("W") else np.zeros_like(rc),
                                kb["E"]["G"] if kb.get("E") else np.zeros_like(rc)]),
               delimiter=",", header="r_A,rho_OW_A-3,rho_OE_A-3,G_NW_running_A3,G_NE_running_A3",
               comments="", fmt="%.6g")
    figure(tag, res, rdf_c, rdf_SiW, rdf_SiE, rOhW, rOhE, dc_, gpW, gpE, xloc, rc, kb, out, dA, dB)
    return res


def _chain(first, rest):
    for f in first:
        yield f
    for f in rest:
        yield f


def figure(tag, res, r, gSiW, gSiE, gOhW, gOhE, d, gpW, gpE, xloc, rc, kb, out, dA, dB):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(10, 7.5))
    a = ax[0, 0]
    if res["nW"]:
        a.plot(r, gSiW, color="#257de0", label="Si-O(water)")
        a.plot(r, gOhW, "--", color="#257de0", lw=1, label="Oh-O(water)")
    if res["nE"]:
        a.plot(r, gSiE, color="#f47230", label="Si-O(ethanol)")
        a.plot(r, gOhE, "--", color="#f47230", lw=1, label="Oh-O(ethanol)")
    a.axvline(dB, color="gray", lw=0.8, ls=":")
    a.set(xlabel="r (A)", ylabel="g(r)", title="particle-solvent RDFs", xlim=(1.5, 12))
    a.legend(fontsize=8)
    a = ax[0, 1]
    if res["nW"]:
        a.plot(d, gpW, color="#257de0", label="water O")
    if res["nE"]:
        a.plot(d, gpE, color="#f47230", label="ethanol O")
    a.axvline(dA, color="gray", lw=0.8, ls=":")
    a.set(xlabel="distance to nearest particle atom (A)", ylabel="proximal g(d)", xlim=(1.5, 12),
          title="proximal distribution")
    a.legend(fontsize=8)
    a = ax[1, 0]
    if res["nW"] and res["nE"]:
        a.plot(d, xloc, color="#257de0", label="local $x_{EtOH}(d)$")
        a.axhline(res["x_bulk"], color="#666666", ls="--", lw=0.8, label="bulk")
        a.set(xlim=(2, 14), ylim=(0, 1))
    a.set(xlabel="distance to nearest particle atom (A)", ylabel="$x_{EtOH}$", title="local composition")
    a.legend(fontsize=8)
    a = ax[1, 1]
    for key, lab, colr in (("W", "$G_{NP,W}$", "#257de0"), ("E", "$G_{NP,E}$", "#f47230")):
        if kb.get(key):
            a.plot(rc, kb[key]["G"], color=colr, label=lab)
    a.set(xlabel="R (A)", ylabel="G(R) (A$^3$)", title="Kirkwood-Buff running integrals (corrected)")
    if a.get_legend_handles_labels()[0]:
        a.legend(fontsize=8)
    for a in ax.ravel():
        a.grid(alpha=0.25)
    fig.suptitle(f"{tag}: x_EtOH = {res['x_EtOH_nominal']:.1f}")
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"{tag}_structure.png"), dpi=140)
    plt.close(fig)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    skip = 20.0
    if "--skip" in sys.argv:
        skip = float(sys.argv[sys.argv.index("--skip") + 1])
        args = [a for a in args if a != sys.argv[sys.argv.index("--skip") + 1]]
    if not args:
        sys.exit(__doc__)
    runs = args[0]
    out = args[1] if len(args) > 1 else os.path.join(runs, "analysis")
    allres = []
    for d in sorted(glob.glob(os.path.join(runs, "cond*"))):
        if not os.path.isdir(d):
            continue
        r = analyse(d, out, skip)
        if r is None:
            print(f"{d}: no trajectory")
            continue
        allres.append(r)
        A = r["shell_A_proximal"]
        print(f"cond{r['comp']:02d} frames {r['frames']:4d}  x_bulk {r['x_bulk']:.3f}  x_shell(A) {A['x_shell']:.3f}"
              f"  dx {A['dx']:+.3f} +- {A['dx_err']:.3f}  rho_bulk {r['density_bulk_gcc']:.3f} g/cc"
              f"  HB don W/E {r['hbonds_per_site']['hb_don_W']:.2f}/{r['hbonds_per_site']['hb_don_E']:.2f}")
    with open(os.path.join(out, "structure_results.json"), "w") as f:
        json.dump(allres, f, indent=1)


if __name__ == "__main__":
    main()
