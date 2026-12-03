# Molecular Origin of the Oil-Phase Viscosity Plateau during Flue-Gas Flooding

Simulation input files and analysis scripts for the manuscript

> **Molecular Origin of the Oil-Phase Viscosity Plateau during Flue-Gas Flooding: CO2/N2 Solubility Limits and Inert Self-Enrichment in an Oil–Water–Gas System**

Fan Li, Dechun Chen — School of Petroleum Engineering, China University of Petroleum (East China), Qingdao 266580, Shandong, China.

## Contents

### `forcefield/`
`ff_params.md` — the complete force-field parameter table (TraPPE-UA four-component oil n-C5/n-C10/n-C16/toluene, TraPPE CO2 and N2, TIP4P/2005 water, ClayFF quartz). Units are `real` (kcal/mol, Å, K, atm, e); Lorentz–Berthelot mixing.

### `cases/`
LAMMPS input (`.in`) and run (`.sh`) scripts, one directory per phase:

| Directory | Manuscript section | System |
|---|---|---|
| `dead_oil_visc/` | §3.1 | Dead-oil viscosity (NEMD SLLOD), `in.shear` |
| `phase1_gas_oil/` | §3.2 | Gas–oil CO2/N2 solubility (Henry law), `production_berendsen.in` |
| `phase2_visc/` | §3.3 | Oil–CO2 viscosity vs loading (Green–Kubo), `in.gk` |
| `phase3_waterfilm/` | §3.5 | CO2 self-diffusion in bulk water, `phase3_bulkwater.in` |
| `phase4_wallgas/` | §3.6 | Mineral-surface CO2/N2 adsorption selectivity, `phase4_wallgas.in` |

`cases/common/settings.mod` and `cases/common/coeff.mod` hold the shared pair/bond/angle/dihedral coefficients used by all cases.

### `data/`
Initial structures (`read_data` / `read_restart` inputs):

- `dead_oil_npt.data` — equilibrated four-component dead oil (350 K, 15 MPa).
- `phase1/gas_*.restart` — Stage-A relaxed gas–oil slabs for y_CO2 = 0, 0.15, 0.30, 0.50, 1.00.
- `phase2/data_x*.bulk` — homogeneous oil + CO2 at x_CO2 = 0, 0.2, 0.4, 0.6, 0.8 (two seeds each).
- `phase3/data.bulk_water_co2` — bulk water + 11 CO2 (356 water molecules).
- `phase4/data.wall_gas` — quartz wall + 15% CO2 / 85% N2 supercritical gas.

### `post/` and `analysis/`
Python post-processing scripts: solubility per-frame recentering (`recenter_solubility.py`, `extract_solubility.py`), Green–Kubo viscosity (`gk_analyze.py`, `analyze_phase2_gk.py`), self-enrichment (`analyze_phase3_selfenrich.py`), water-film CO2 MSD (`analyze_bulkwater_msd_ctraj.py`), and mineral adsorption selectivity (`analyze_wallgas_adsorption.py`).

## Reproducing the results

All runs use LAMMPS 2024.08.29 (units `real`). Example — Phase 2 Green–Kubo viscosity:

```bash
lmp -in cases/phase2_visc/in.gk -var data_file data/phase2/data_x02_r1.bulk \
    -var prefix x02_r1 -var seed 1001 -var has_charge 1
```

Phase 1 production (reads a Stage-A relaxed restart):

```bash
lmp -in cases/phase1_gas_oil/production_berendsen.in \
    -var prefix gas_CO2_15_r1 -var nsteps 16000000 -log log.lammps
```

(Place the corresponding `data/phase1/gas_CO2_15.restart` as `gate_v4_relax.restart` in the run directory.)
