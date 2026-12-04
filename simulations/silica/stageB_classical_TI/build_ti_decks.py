"""Generate 11 x 21 = 231 classical-FF TI decks (UNVALIDATED scaffold).

Solvation TI for silica NP in 11 water/EtOH mixtures. NOT runnable until a
validated combined classical force field (FF_COMBINED) and converged per-mixture
data files are supplied. No free-energy numbers are produced by this script.

lambda-scaling contract: scale solute<->solvent coupling only (both electrostatic
and vdW); solute-solute and solvent-solvent left unscaled.

NOTE on LAMMPS mechanics (must be confirmed against your LAMMPS version + FF):
  Lambda scaling for classical TI in LAMMPS is typically done with `fix adapt`
  scaling pair coefficients for specific pair types, e.g. for `lj/cut/coul/long`
  scaling `epsilon` (vdW) and separately scaling charges / Coulomb on the solute,
  applied only to solute-solvent pairs. The exact `fix adapt` keyword and whether
  Coulomb scaling needs `pair_coeff` re-issue or a `compute`-based approach
  DEPENDS ON YOUR PAIR STYLE. VERIFY before production. See LAMMPS `fix adapt`
  and `compute dU/dlambda`-style recipes; there is no single hard-coded switch.
"""
import argparse
from pathlib import Path

LAMBDAS = [i / 20.0 for i in range(21)]            # 0.0 .. 1.0 step 0.05
MIXTURES = ["cond%02d" % i for i in range(11)]      # cond00 pure water .. cond10 pure EtOH


def deck(mixture, lam, data, ffield, solute_group, out):
    # scaling FACTOR applied to solute<->solvent coupling = lambda
    return f"""# Stage B classical TI  mixture={mixture}  lambda={lam:.2f}  (UNVALIDATED scaffold)
units real
atom_style full
boundary p p p
read_data {data}
# --- classical combined force field (SUPPLY validated FF) ---
pair_style lj/cut/coul/long 10.0        # adjust to your validated FF
kspace_style pppm 1.0e-4
# pair_coeff ... set from {ffield}
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
timestep 1.0

group solute id <SOLUTE_IDS>            # set from {solute_group}
group solvent subtract all solute

# --- lambda-scaling of SOLUTE<->SOLVENT only (both elec + vdW) ---
# CONFIRM exact `fix adapt` keys for YOUR pair_style + LAMMPS version.
# Example skeleton (NOT guaranteed): scale vdW epsilon and Coulomb on solute-solvent:
# fix adapt all adapt 1 pair lj/cut/coul/long epsilon solute solvent scale {lam:.4f}
# Coulomb scaling for solute-solvent requires separate handling; verify.
# (No validated scaling emitted; provide FF + confirm mechanics.)

thermo 1000
thermo_style custom step temp press pe ke etotal
# production + dU/dlambda dump goes here once scaling is confirmed
run 0
print "TI_SCAFFOLD mixture={mixture} lambda={lam:.2f} (not production)"
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ffield", required=True, help="validated combined classical FF file")
    ap.add_argument("--data-root", required=True, help="dir with converged <mixture>.data")
    ap.add_argument("--solute-group", default="silica NP atom ids")
    ap.add_argument("--out", default="ti_decks")
    ap.add_argument("--dry-run", action="store_true", default=True, help="only print count; never run LAMMPS")
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    n = 0
    for m in MIXTURES:
        for lam in LAMBDAS:
            data = str(Path(a.data_root) / f"{m}.data")
            d = out / m / f"lam_{lam:.2f}"
            d.mkdir(parents=True, exist_ok=True)
            (d / "in.ti").write_text(deck(m, lam, data, a.ffield, a.solute_group, str(d)))
            n += 1
    print(f"Wrote {n} scaffold decks under {out} (11 mixtures x 21 lambda).")
    print("NOT production. Requires validated FF + converged data + confirmed LAMMPS lambda-scaling. No runs launched.")


if __name__ == "__main__":
    main()
