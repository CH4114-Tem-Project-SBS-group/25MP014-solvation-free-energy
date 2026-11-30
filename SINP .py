"""Two-stage SiO2 nanoparticle builder (starting workflow; validate before research use).

Author: Bhumika Chakraborty

Stage 1: CIF -> periodic supercell -> LAMMPS ReaxFF melt/quench input.
Stage 2: amorphous bulk -> spherical cut -> limited surface OH passivation -> relax input.
Requires ASE, NumPy, LAMMPS ReaxFF and a validated Si/O/H ReaxFF parameter file.

Default particle: radius 8.5 A (1.7 nm diameter) from a 4x4x4 cristobalite
supercell. For a larger particle, rebuild the bulk with a larger --repeat so
that 2*radius is smaller than every bulk cell edge; otherwise periodic images
would be wrapped into the sphere.
"""
import argparse, sys
from pathlib import Path
import numpy as np
from ase.io import read, write
from ase import Atom
from ase.neighborlist import neighbor_list


def write_data(atoms, path, order):
    a = atoms.copy()
    # ASE keeps the LAMMPS 'type' array when reading a data file; appended atoms
    # would otherwise be written as type 0. Drop it so specorder assigns types.
    if 'type' in a.arrays:
        del a.arrays['type']
    a.set_initial_charges(np.zeros(len(a)))
    write(str(path), a, format='lammps-data', atom_style='charge', specorder=order, masses=True)


def prepare_bulk(a):
    crystal = read(a.cif)
    elems = set(crystal.get_chemical_symbols())
    if elems != {'Si', 'O'}:
        raise ValueError(f'CIF must contain only Si and O; found {sorted(elems)}')
    crystal = crystal.repeat((a.repeat, a.repeat, a.repeat))
    write_data(crystal, a.seed, ['Si', 'O'])
    inp = f'''# Periodic SiO2 ReaxFF melt/quench -- validate parameters and schedule
units real
atom_style charge
boundary p p p
read_data {Path(a.seed).name}
pair_style reaxff NULL
pair_coeff * * {a.reaxff} Si O
neighbor 2.0 bin
neigh_modify every 10 delay 0 check yes
fix qeq all qeq/reaxff 1 0.0 10.0 1.0e-6 reaxff
timestep 0.1
thermo 1000
thermo_style custom step temp press pe ke etotal density
min_style cg
minimize 1.0e-6 1.0e-8 5000 20000
velocity all create 4000.0 {a.seed_value} mom yes rot yes dist gaussian
fix melt all npt temp 4000.0 4000.0 100.0 iso 0.0 0.0 1000.0
run {a.melt_steps}
unfix melt
fix quench all npt temp 4000.0 300.0 100.0 iso 0.0 0.0 1000.0
run {a.quench_steps}
unfix quench
fix equil all npt temp 300.0 300.0 100.0 iso 0.0 0.0 1000.0
run {a.equil_steps}
unfix equil
write_data {Path(a.bulk_out).name}
write_restart amorphous_silica_bulk.restart
'''
    Path(a.bulk_input).write_text(inp)
    print(f'Created {a.seed} and {a.bulk_input}. Run: lmp_serial -in {Path(a.bulk_input).name}')


def unit(v):
    n = np.linalg.norm(v)
    if n < 1e-10: raise ValueError('Cannot normalize zero vector while building surface groups.')
    return v/n


def missing_tetrahedral(directions):
    """Return the missing tetrahedral bond directions for 0-3 existing bonds."""
    m = len(directions)
    if m == 0:
        return [unit(v) for v in ([1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1])]
    v = [unit(x) for x in directions]
    if m == 3:
        return [unit(-np.sum(v, axis=0))]
    if m == 2:
        v1, v2 = v
        b = unit(v1 + v2)
        e3 = unit(np.cross(v1, v2))
        a = -1.0 / (3.0 * np.dot(v1, b))
        c = np.sqrt(max(0.0, 1.0 - a * a))
        return [unit(a * b + c * e3), unit(a * b - c * e3)]
    if m == 1:
        v1 = v[0]
        trial = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(trial, v1)) > 0.9:
            trial = np.array([0.0, 1.0, 0.0])
        e2 = unit(trial - np.dot(trial, v1) * v1)
        e3 = unit(np.cross(v1, e2))
        out = []
        for phi in (0.0, 2.0 * np.pi / 3.0, 4.0 * np.pi / 3.0):
            d = -v1 / 3.0 + np.sqrt(8.0 / 9.0) * (np.cos(phi) * e2 + np.sin(phi) * e3)
            out.append(unit(d))
        return out
    raise ValueError(f'Unexpected coordination {m}')


def make_np(a):
    bulk = read(a.bulk, format='lammps-data', atom_style='charge')
    if not np.allclose(bulk.cell.array, np.diag(np.diag(bulk.cell.array)), atol=1e-6):
        raise ValueError('Bulk cell must be orthorhombic for this simple periodic sphere cutter.')
    L = np.diag(bulk.cell.array)
    if 2.0 * a.radius >= float(L.min()):
        raise ValueError(
            f'Bulk cell {L.round(2)} is too small for a sphere of radius {a.radius} A '
            f'(need 2*radius < {float(L.min()):.2f} A). '
            'Rebuild the bulk with a larger --repeat, or reduce --radius.'
        )
    center = L/2
    delta = bulk.positions-center
    delta -= np.round(delta/L)*L
    keep = np.linalg.norm(delta, axis=1) <= a.radius
    p = bulk[keep]
    p.positions = delta[keep] + a.radius + a.vacuum
    box = 2*(a.radius+a.vacuum)
    p.set_cell([box, box, box]); p.set_pbc(False)

    ii, jj, dd = neighbor_list('ijd', p, a.cutoff)
    neigh = {i: [] for i in range(len(p))}
    for i,j,d in zip(ii,jj,dd): neigh[int(i)].append((int(j),float(d)))
    symbols = p.get_chemical_symbols()
    si_ids = [i for i,s in enumerate(symbols) if s=='Si']
    o_ids = [i for i,s in enumerate(symbols) if s=='O']
    additions, errors = [], []

    # Passivate surface Si by completing its tetrahedral coordination with OH groups.
    for i in si_ids:
        bonded = [j for j,d in neigh[i] if symbols[j]=='O' and d <= a.si_o_cut]
        if len(bonded) > 4:
            errors.append(f'Si index {i}: {len(bonded)} Si-O neighbours (>4)')
            continue
        if len(bonded) == 4:
            continue
        directions = [unit(p.positions[j]-p.positions[i]) for j in bonded]
        for outward in missing_tetrahedral(directions):
            opos = p.positions[i] + a.si_o_bond*outward
            trial = np.array([1.,0.,0.])
            if abs(np.dot(trial,outward)) > .85: trial=np.array([0.,1.,0.])
            tangent = unit(trial-np.dot(trial,outward)*outward)
            th = np.deg2rad(a.sioh_angle)
            hdir = unit(np.cos(th)*(-outward)+np.sin(th)*tangent)
            additions.extend([Atom('O',opos), Atom('H',opos+a.oh_bond*hdir)])

    # One-coordinate surface O gets H; two-coordinate bridging O stays as O.
    # A zero-coordinate O is a detached surface species and is removed.
    remove_o = set()
    for i in o_ids:
        bonded = [j for j,d in neigh[i] if symbols[j]=='Si' and d <= a.si_o_cut]
        if len(bonded)==1:
            hdir = unit(p.positions[i]-p.positions[bonded[0]])
            additions.append(Atom('H',p.positions[i]+a.oh_bond*hdir))
        elif len(bonded)==2:
            continue
        elif len(bonded)==0:
            remove_o.add(i)
        else:
            errors.append(f'O index {i}: {len(bonded)} Si neighbours')

    if remove_o:
        p = p[[i for i in range(len(p)) if i not in remove_o]]

    if errors:
        raise RuntimeError('Unsupported surface coordination detected; no NP file written.\n'+'\n'.join(errors[:30])+('\n... more omitted' if len(errors)>30 else '')+'\nDo not add random atoms; use a surface-specific passivation protocol.')
    for atom in additions: p.append(atom)
    p.set_pbc(False); p.center(vacuum=a.vacuum)
    write_data(p, a.np_data, ['Si','O','H'])
    inp = f'''# ReaxFF relaxation of hydroxylated silica nanoparticle
units real
atom_style charge
boundary f f f
read_data {Path(a.np_data).name}
pair_style reaxff NULL
pair_coeff * * {a.reaxff} Si O H
neighbor 2.0 bin
neigh_modify every 10 delay 0 check yes
fix qeq all qeq/reaxff 1 0.0 10.0 1.0e-6 reaxff
timestep 0.1
thermo 500
thermo_style custom step temp pe ke etotal
min_style cg
minimize 1.0e-6 1.0e-8 10000 50000
velocity all create 300.0 {a.seed_value} mom yes rot yes dist gaussian
fix nvt all nvt temp 300.0 300.0 100.0
run {a.relax_steps}
unfix nvt
minimize 1.0e-7 1.0e-9 10000 50000
write_data {Path(a.relaxed_out).name}
write_restart silica_np_relaxed.restart
'''
    Path(a.relax_input).write_text(inp)
    print(f'Created {a.np_data} ({len(p)} atoms; {len(additions)} added surface atoms) and {a.relax_input}.')
    print(f'Run: lmp_serial -in {Path(a.relax_input).name}')


def main():
    parser=argparse.ArgumentParser(description='Build amorphous hydroxylated silica nanoparticle in two stages.')
    sub=parser.add_subparsers(dest='stage',required=True)
    b=sub.add_parser('prepare-bulk')
    b.add_argument('--cif',required=True); b.add_argument('--reaxff',required=True)
    b.add_argument('--repeat',type=int,default=4,help='repeat the CIF cell n times per axis; increase for a larger particle')
    b.add_argument('--seed',default='silica_crystal_seed.data')
    b.add_argument('--bulk-input',default='01_melt_quench_silica.in'); b.add_argument('--bulk-out',default='amorphous_silica_bulk.data')
    b.add_argument('--melt-steps',type=int,default=100000); b.add_argument('--quench-steps',type=int,default=500000)
    b.add_argument('--equil-steps',type=int,default=100000); b.add_argument('--seed-value',type=int,default=20261129)
    b.set_defaults(func=prepare_bulk)
    n=sub.add_parser('make-np')
    n.add_argument('--bulk',default='amorphous_silica_bulk.data'); n.add_argument('--reaxff',required=True)
    n.add_argument('--radius',type=float,default=8.5,help='particle radius in A; must satisfy 2*radius < bulk cell edge')
    n.add_argument('--vacuum',type=float,default=15.0)
    n.add_argument('--cutoff',type=float,default=3.0); n.add_argument('--si-o-cut',type=float,default=2.0)
    n.add_argument('--si-o-bond',type=float,default=1.62); n.add_argument('--oh-bond',type=float,default=.98)
    n.add_argument('--sioh-angle',type=float,default=110.0); n.add_argument('--np-data',default='silica_np_hydroxylated.data')
    n.add_argument('--relax-input',default='02_relax_silica_np.in'); n.add_argument('--relaxed-out',default='silica_np_relaxed.data')
    n.add_argument('--relax-steps',type=int,default=50000); n.add_argument('--seed-value',type=int,default=20261129)
    n.set_defaults(func=make_np)
    args=parser.parse_args()
    try: args.func(args)
    except Exception as e: print(f'ERROR: {e}',file=sys.stderr); sys.exit(1)

if __name__=='__main__': main()
