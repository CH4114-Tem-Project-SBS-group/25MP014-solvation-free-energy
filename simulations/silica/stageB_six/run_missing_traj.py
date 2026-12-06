"""Complete 10 ps NVT trajectories for the missing / short classical compositions.

- x = 0.3, 0.7, 0.9: energy-minimize conf.gro, then 10 ps NVT.
- x = 0.4, 0.6, 0.8, 1.0: restart from the existing 5 ps nvt.gro, run 10 ps NVT.
Existing 10 ps trajectories (0.0, 0.1, 0.2, 0.5) are left untouched.
"""
from pathlib import Path
import subprocess, shutil, sys

REPO = Path("/Users/bhumika/25MP014-solvation-free-energy")
BASE = REPO / "simulations" / "silica" / "stageB_classical_TI"
SIX = REPO / "simulations" / "silica" / "stageB_six"
GMX = "/opt/homebrew/bin/gmx"


def run(cmd, cwd):
    print("RUN", " ".join(cmd), flush=True)
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.DEVNULL,
                       stderr=subprocess.STDOUT)
    if p.returncode:
        raise SystemExit(f"FAILED rc={p.returncode}: {' '.join(cmd)}")


def mdp_text(src, continuation, nsteps=10000):
    s = src.read_text()
    s = s.replace("nsteps          = 10000", f"nsteps          = {nsteps}")
    s = s.replace("nstxout-compressed = 500", "nstxout-compressed = 500")
    if continuation:
        s = s.replace("continuation    = no", "continuation    = yes")
        s = s.replace("gen-vel         = yes", "gen-vel         = no")
    return s


# ---- missing compositions: EM then 10 ps NVT ----
for x in (0.3, 0.7, 0.9):
    tag = f"x{x:.1f}"
    d = BASE / f"mix_{int(round(x*10)):02d}_{tag}"
    print(f"=== {d.name} (EM + 10 ps)", flush=True)
    (d / "nvt10.mdp").write_text(mdp_text(d / "nvt.mdp", continuation=False))
    run([GMX, "grompp", "-f", "em.mdp", "-c", "conf.gro", "-p", "topol.top",
         "-o", "em.tpr", "-maxwarn", "2"], d)
    run([GMX, "mdrun", "-deffnm", "em", "-ntmpi", "1", "-ntomp", "10", "-nb", "cpu"], d)
    run([GMX, "grompp", "-f", "nvt10.mdp", "-c", "em.gro", "-p", "topol.top",
         "-o", "nvt10.tpr", "-maxwarn", "2"], d)
    run([GMX, "mdrun", "-deffnm", "nvt10", "-ntmpi", "1", "-ntomp", "10", "-nb", "cpu"], d)

# ---- short compositions: 10 ps restart from the 5 ps nvt.gro ----
for x in (0.4, 0.6, 0.8, 1.0):
    tag = f"x{x:.1f}"
    d = SIX / f"final_{tag}"
    print(f"=== {d.name} (10 ps restart)", flush=True)
    (d / "nvt10.mdp").write_text(mdp_text(d / "nvt.mdp", continuation=True))
    run([GMX, "grompp", "-f", "nvt10.mdp", "-c", "nvt.gro", "-p", "topol.top",
         "-o", "nvt10.tpr", "-maxwarn", "2"], d)
    run([GMX, "mdrun", "-deffnm", "nvt10", "-ntmpi", "1", "-ntomp", "10", "-nb", "cpu"], d)

print("ALL TRAJECTORIES DONE", flush=True)
