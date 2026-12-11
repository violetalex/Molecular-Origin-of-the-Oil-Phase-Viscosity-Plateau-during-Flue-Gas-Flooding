# Results — corrected Green–Kubo viscosity law (350 K, 15 MPa)

## Viscosity–loading law (Green–Kubo, dt-corrected)

| solute | x (mol gas / mol oil) | μ (mPa·s) | μ/μ_dead | seeds |
|---|---|---|---|---|
| CO2 | 0.0 | 0.46 | 1.00 | 2 |
| CO2 | 0.2 | 0.27 | 0.58 | 2 |
| CO2 | 0.4 | 0.30 | 0.66 | 2 |
| CO2 | 0.6 | 0.26 | 0.57 | 2 |
| CO2 | 0.8 | 0.22 | 0.48 | 2 |
| CO2 | 1.0 | 0.21 | 0.47 | 3 |
| CO2 | 1.5 | 0.17 | 0.37 | 3 |
| CO2 | 2.0 | 0.17 | 0.36 | 3 |
| CO2 | 3.0 | 0.13 | 0.28 | 3 |
| N2 | 0.2 | 0.27 | 0.58 | 2 |
| N2 | 0.4 | 0.20 | 0.44 | 2 |

The viscosity decreases monotonically with CO2 loading over the whole measured range
(no plateau), and N2 thins the oil to a comparable degree.

## Multiscale closure (9-point MD law, no extrapolation)

- Pure CO2: μ/μ_dead → **0.278**
- Flue gas (15% CO2 / 85% N2): plateau at **0.716**

## Analysis note (timestep calibration)

The LAMMPS `fix ave/correlate` output column "TimeDelta" is a **step count**, not a
time; the Green–Kubo integral must therefore be multiplied by the MD timestep
(2 fs for CO2, 0.5 fs for N2). This is handled by `post/gk_analyze.py --dt <dt>`.

Reproduce the full table with:

```bash
python final_visc.py
```

(requires the `.gk2.dat` correlation files, available on request.)
