# ADEPT

**A**utomated molecular **D**ynamics **E**ngine for **P**olymer simula**T**ions

[![Python](https://img.shields.io/badge/python-3.10-blue.svg)](#)
[![Conda](https://img.shields.io/badge/env-conda-44A833.svg)](#)
[![LAMMPS](https://img.shields.io/badge/MD-LAMMPS-orange.svg)](#)
[![Psi4](https://img.shields.io/badge/DFT-Psi4-8A2BE2.svg)](#)
[![OSPool](https://img.shields.io/badge/HPC-OSPool%20%2F%20HTCondor-red.svg)](#)

ADEPT turns polymer **SMILES** into tabulated physical/chemical properties: amorphous structure generation → LAMMPS MD → Psi4 monomer DFT → analysis CSVs. It is built for **high-throughput array jobs** on OSPool (HTCondor container universe), with step-level and TC mid-run checkpointing so long simulations survive the ~40 h wall-time limit.

> Working repository for the Luo group's ADEPT development: OSPool packaging, exit-85 checkpointing, resumable equilibration and NEMD thermal conductivity, RESP/ESP charges and the LJ tail correction. The original workflow is [sobinalosious/ADEPT](https://github.com/sobinalosious/ADEPT); changes made here are sent there periodically as pull requests.

---

## Table of contents

- [Features](#features)
- [Computed properties](#computed-properties)
- [Repository layout](#repository-layout)
- [What is *not* in this repo](#what-is-not-in-this-repo)
- [Requirements](#requirements)
- [Quick start (OSPool)](#quick-start-ospool)
- [Container runtime](#container-runtime)
- [Configuration](#configuration)
- [Checkpointing](#checkpointing)
- [Thermal conductivity (TC) job](#thermal-conductivity-tc-job)
- [Outputs](#outputs)
- [ADEPT2 framework (in progress)](#adept2-framework-in-progress)
- [Legacy / local HPC](#legacy--local-hpc)
- [Citation](#citation)

---

## Features

- Amorphous polymer generation from SMILES (PySIMM / GAFF2; Gasteiger or RESP charges)
- LAMMPS equilibration and property MD (dielectric, Tg, viscosity, EMD/moduli, …)
- Psi4 monomer electronic properties (HOMO/LUMO, gap, polarizability, …)
- Per-property toggles via environment variables in the HTCondor submit file
- ML Tg guess (`Files/model_mlp_tg.pkl`) fed into the Tg MD protocol
- **OSPool-ready**: Singularity/Apptainer image on OSDF; no `module load lammps` on the AP
- **Checkpoint / resume**: HTCondor `checkpoint_exit_code = 85` after each major step; TC uses LAMMPS restart chunks + heat-flux tally offsets

## Computed properties

| Category | Properties |
| --- | --- |
| Structural | Density, radius of gyration, end-to-end distance, characteristic ratio, persistence length, RDF and X-ray structure factor, fractional free volume and accessible volume |
| Monomer DFT | HOMO, LUMO, band gap, dipole, polarizability, energies, monomer dielectric / RI |
| Dielectric (MD) | Dielectric constant and related components |
| Thermal | Thermal conductivity (NEMD), Tg, Cp, expansion coefficients |
| Transport | Viscosity (and related) |
| Mechanical | Bulk / shear / Young’s moduli, Poisson’s ratio (from EMD); bulk modulus from volume fluctuations |

## Repository layout

```text
ADEPT/
├── 1.AmorphousGeneration/   # APG (Gasteiger/RESP) + Psi4 monomer DFT
├── 2.Simulations/           # LAMMPS inputs (eq, DC, TC, Tg, visc, EMD, modulus)
├── 3.Analysis/              # Post-process + CSV updaters + predict_tg.py + ADEPT2 statistics and collector
├── Files/
│   ├── files.sh             # Per-PID workflow
│   ├── checkpoint.sh        # step_done_*, exit-85 barrier, TC resume helpers
│   ├── config.sh            # ADEPT2 run settings, replica map, run record
│   ├── prepare_submit.sh    # Run before every condor_submit (writes VERSION, checks the inputs)
│   ├── backfill_results.sh  # ADEPT2 result files for finished runs, without a job
│   └── model_mlp_tg.pkl     # Pretrained Tg model
├── container/               # Image definition + build scripts (not the .sqsh itself)
├── docs/verification/       # Verification records and saved test output
├── examples/                # Small demo SMILES / task lists
├── tests/                   # ADEPT2 statistics, tools, pipeline-glue and TC resume checks
├── legacy/                  # Older SGE-style submit helpers
├── run_adept.sh             # HTCondor executable entrypoint
├── setup_env.sh             # Activate container / conda / conda-pack env
├── submit_full.sub          # Main pipeline (16 CPUs; TC off)
├── submit_TC.sub            # Dedicated TC (32 CPUs; resumable chunks)
├── merge_tc_results.sh      # Merge POLYMER_DATA_TC → POLYMER_DATA_full
├── tasks_full.txt           # HTCondor queue task indices
├── SMILES.csv               # Input table: PID,SMILES
├── adept2.conf              # ADEPT2 run settings (engine, force field, charges, replica map)
├── replicas.csv             # Replica map; shipped with only its header line
├── polymer-workflow.yml     # Conda env recipe (for rebuilding the image)
└── README.md
```

## What is *not* in this repo

Do **not** expect these in Git (they are local / OSDF artifacts):

| Artifact | Why excluded |
| --- | --- |
| `POLYMER_DATA*`, `Log_Files/` | Simulation outputs |
| `adept-*.sqsh`, `*.sandbox/`, `.adept_env/` | Multi‑GB runtime images / unpacked envs |
| `container/polymer-workflow.tar.gz`, `container/libint-2.9-lib/` | Large build intermediates |
| Job manifests / checkpoint status files | Ephemeral HTCondor sidecars |
| `VERSION` | Written by `Files/prepare_submit.sh` before every submission (the commit of the checkout); ignored by Git |

Share the **squashfs image** separately (OSDF copy or download link). See [Container runtime](#container-runtime).

## Requirements

- OSPool (or similar) access with **Singularity/Apptainer** and OSDF
- An ADEPT container image published under your `osdf:///.../containers/`
- A PATh / OSG project name for `+ProjectName`
- Input `SMILES.csv` (`PID,SMILES`) and a `tasks_*.txt` list of 1-based CSV row indices (see `tasks_full.txt`)

Optional for **building** the image yourself: conda/mamba, `conda-pack`, Apptainer, `mksquashfs`.

## Quick start (OSPool)

1. **Clone**

   ```bash
   git clone https://github.com/tengfeiluo/ADEPT.git
   cd ADEPT
   mkdir -p Log_Files POLYMER_DATA_full
   ```

2. **Get the runtime image** (do not rebuild unless you must)

   - Copy a known-good `adept-v2.sqsh` into your OSDF data directory, e.g.  
     `/ospool/<ap>/data/$USER/containers/adept-v2.sqsh`  
   - Or build with `./container/build_sif.sh` (see `container/README.md`)

3. **Edit submit files** (`submit_full.sub`, `submit_TC.sub`)

   - `container_image = osdf:///...`
   - `initialdir = /home/$USER/ADEPT`
   - `+ProjectName = "..."`

4. **Prepare inputs**

   ```bash
   # Demo (5 polymers): copy examples into place, or edit SMILES.csv / tasks_full.txt
   cp examples/SMILES_demo.csv SMILES.csv   # optional small demo
   cp examples/tasks_demo.txt tasks_full.txt
   ```

5. **Submit**

   ```bash
   bash Files/prepare_submit.sh submit_full.sub   # before every condor_submit: writes VERSION, checks the inputs
   condor_submit submit_full.sub   # APG → opt → DFT → DC → Tg → visc → EMD
   bash Files/prepare_submit.sh submit_TC.sub
   condor_submit submit_TC.sub     # TC only (32 CPUs), parallel to main
   condor_q
   ```

   Both submit files transfer `adept2.conf`, `replicas.csv` and `VERSION`, and every file on
   `transfer_input_files` has to exist. `Files/prepare_submit.sh` writes `VERSION` and stops with
   `[ERROR]` lines when something is missing (see [ADEPT2 framework](#adept2-framework-in-progress)).

6. **After TC finishes**

   ```bash
   ./merge_tc_results.sh
   ```

Results land under `POLYMER_DATA_full/<task>/POLYMER_DATA/` (and `POLYMER_DATA_TC/` for TC until merged).

## Container runtime

OSG access points typically **do not** provide LAMMPS/Psi4 modules. ADEPT ships dependencies inside an Apptainer/Singularity image:

- Image recipe: `container/adept.def` / `adept-packed.def`
- Build helper: `container/build_sif.sh`
- At job start, `setup_env.sh` activates `/opt/conda/envs/polymer-workflow` inside the image (`lmp`, `python`, `mpirun`, Psi4, …)

**Collaborators:** prefer sharing one published `.sqsh` on OSDF (same versions) rather than each person rebuilding conda. Put **code on GitHub**; put the **image on OSDF**.

## Configuration

Environment variables (set in the submit `environment = "..."` string):

| Variable | Role |
| --- | --- |
| `CHARGE_METHOD` | `GASTEIGER`, `RESP` or `ESP`. RESP (HF/6-31G*, restrained) and ESP (ωB97X-D/def2-TZVP, unrestrained) are fit with Psi4 on the H-capped monomer; each removed cap-H charge is folded onto its head/tail atom so the repeat unit stays neutral. |
| `DO_APG` / `DO_OPT` / `DO_MONO_ELECTRONIC` / `DO_DC` / `DO_TC` / `DO_TG` / `DO_VISC` / `DO_EMD` | Stage toggles (`0`/`1`) |
| `DO_STRUCT` | Structure analysis of the EMD output (no simulation, about a minute). Follows `DO_EMD` unless set. Set `DO_STRUCT=1` with the other toggles at `0` to add these properties to a finished dataset. When the structure analysis of a dataset is already complete, only the ADEPT2 result files that are missing or not usable are written and nothing else is redone. The step counts as done only when the result files are usable. |
| `DO_RESULT_BACKFILL` | `1` rewrites the ADEPT2 result files of the structure step from the saved NPT record even when they are usable (default `0`). `bash Files/backfill_results.sh [--force] POLYMER_DATA_DIR [PID ...]` does the same on the access point, without a job. |
| `ADEPT_META_MISMATCH` | `stop` (default) or `keep`. What a restart does when its settings differ from the structure that is already built: stop with exit status 3, or continue with the as-built values (see [ADEPT2 framework](#adept2-framework-in-progress)). |
| `ADEPT_CHARGES_FROM` | Folder (or file) with RESP/ESP charges fitted once per polymer; the replicas read them instead of running their own fit (see [Shared QM charges](#shared-qm-charges-for-the-replicas-of-one-polymer)). Not set: every build fits its own charges, as before. |
| `ADEPT_FIT_CKPT_SEC` | Seconds of RESP/ESP fit time after which the build saves its geometry and exits 85 for an HTCondor checkpoint (default `14400`; only with `ADEPT_CHECKPOINT_MODE=exit85`). See [Checkpoint and restart of the charge fit](#checkpoint-and-restart-of-the-charge-fit). |
| `ADEPT_FIT_MAX_STEPS` | Geometry-optimization steps of the charge fit over all stages and restarts (default `400`). |
| `ADEPT_FIT_RESTART` | `0` ignores a saved geometry of the charge fit and starts from the built conformer (default `1`). |
| `ADEPT_CHECKPOINT_MODE` | `exit85` enables self-checkpoint barriers |
| `ADEPT_CKPT_BUDGET_SEC` | `0` = checkpoint after every completed step |
| `ADEPT_TC_TOTAL_STEPS` | TC production length (default `20000000`) |
| `ADEPT_TC_CHUNK_STEPS` | TC chunk size between restarts (default `4000000`) |
| `NSLOTS` | MPI ranks (usually `=$(request_cpus)`) |

`ADEPT_ENGINE`, `ADEPT_FORCE_FIELD`, `CHARGE_METHOD` and `ADEPT_REPLICAS_MAP` can also be set in
`adept2.conf`; a value in the environment line wins over the file.

## Checkpointing

- **Main pipeline:** after each finished stage, the job exits **85**; HTCondor stores `POLYMER_DATA` and requeues. Resume uses `step_done_*` markers (result CSVs / success files).
- **Exit status 3 is not a checkpoint.** A restart whose settings differ from the structure that is already built stops with exit status 3 (see [Run settings and the frozen run identity](#run-settings-and-the-frozen-run-identity)). HTCondor does not requeue it: the job leaves the queue as a finished job and the reason is only in `Log_Files/full.<task>.out`.
- **Charge fit (RESP/ESP):** the geometry optimization of the capped repeat unit saves its geometry after every step and, under `exit85`, exits 85 after `ADEPT_FIT_CKPT_SEC` of fit time; the next execution continues from the saved geometry (see [Checkpoint and restart of the charge fit](#checkpoint-and-restart-of-the-charge-fit)).
- **Do not enable** `stream_output` / `stream_error` on APs where StreamHandler Holds jobs (`Invalid argument` on `*.err`).
- **TC:** cannot rely on a single uninterrupted 20M-step run under a 40 h wall. `submit_TC.sub` runs **chunks**, writes LAMMPS restart files, offset-corrects Langevin tallies for `calc_TC.py`, and exit-85 checkpoints between chunks.

## Thermal conductivity (TC) job

TC is **split** from `submit_full.sub` (`DO_TC=0`) because the NEMD cell is `replicate 3 1 1` and needs more wall time / CPUs. Use `submit_TC.sub` (32 CPUs). Outputs go to `POLYMER_DATA_TC/`; merge with `./merge_tc_results.sh`.

## Outputs

Per task, under `POLYMER_DATA_full/<task>/POLYMER_DATA/`:

- `MODEL/`, `OPTIMIZATION/`, `MONOMER_ELECTRONIC/`, `DIELECTRIC_CONSTANT/`, …
- `RESULTS/*.csv` — tabulated properties keyed by PID

Logs: `Log_Files/full.<task>.{out,err}`, `Log_Files/tc.<task>.{out,err}`.

### Result files and units

Each property step writes per-polymer working files under a dedicated subfolder in `POLYMER_DATA/` (e.g. `POLYMER_DATA/OPTIMIZATION/<PID>/`) and appends a summary row to a CSV in `POLYMER_DATA/RESULTS/`:

```text
POLYMER_DATA/
├── MODEL/<PID>/          # built structure, <PID>_builder_meta.json (what the builder applied), <PID>_monomer_charges.json (RESP/ESP builds)
├── OPTIMIZATION/<PID>/
├── MONOMER_ELECTRONIC/<PID>/
├── DIELECTRIC_CONSTANT/<PID>/
├── THERMAL_CONDUCTIVITY/<PID>/
├── GLASS_TRANSITION/<PID>/
├── VISCOSITY/<PID>/
├── EMD/<PID>/
├── STRUCTURE/<PID>/      # <PID>_rdf.dat, <PID>_sq.dat, <PID>_structure.json, <PID>_ffv.json, <PID>_kfluct.json, <PID>_kfluct_window.dat,
│                         # and the ADEPT2 result files <PID>_KFLUCT.result.json, <PID>_DENSITY.result.json
└── RESULTS/
    ├── run_meta.<PID>.json   # ADEPT2 run record: settings, replica labels, seed and code commit of the run
    ├── RHO_MD.csv        # Density from the eq2 stage [g/cm^3]
    ├── RG_MD.csv         # Radius of gyration [Å]
    ├── HOMO_DFT.csv      # HOMO (monomer DFT) [eV]
    ├── LUMO_DFT.csv      # LUMO (monomer DFT) [eV]
    ├── BANDGAP_DFT.csv   # HOMO-LUMO gap, LUMO - HOMO (monomer DFT) [eV]
    ├── MU_DFT.csv        # Dipole moment (monomer DFT) [Debye]
    ├── ALPHA_DFT.csv     # Isotropic dipole polarizability (monomer DFT) [Å^3]
    ├── ETOTAL_DFT.csv    # Total energy (monomer DFT) [kcal/mol]
    ├── EDCMONO_DFT.csv   # Dielectric constant, electronic component (monomer estimate) [-]
    ├── ERIMONO_DFT.csv   # Refractive index (monomer estimate) [-]
    ├── EPERMONO_DFT.csv  # Absolute permittivity, electronic (monomer estimate) [F/m]
    ├── DCD_MD.csv        # Dielectric constant, dipole component (polymer) [-]
    ├── DCE_MD.csv        # Dielectric constant, electronic component (polymer) [-]
    ├── DC_MD.csv         # Relative dielectric constant, total (polymer) [-]
    ├── RI_MD.csv         # Refractive index (polymer) [-]
    ├── PE_MD.csv         # Absolute permittivity, total, ε = DC × ε0 (polymer) [pF/m]
    ├── TC_MD.csv         # Thermal conductivity, NEMD, 320/280 K reservoirs (mean 300 K) [W/(m·K)]
    ├── TG_MD.csv         # Glass transition temperature [K]
    ├── VISC_MD.csv       # Viscosity, Green-Kubo at T = Tg + 50 K (TEMP column) [Pa·s]
    ├── D_MD.csv          # Self-diffusion coefficient at T = Tg + 50 K (TEMP column) [cm^2/s]
    ├── CP_MD.csv         # Specific heat capacity Cp [J/(kg·K)]
    ├── ALPHAT_MD.csv     # Thermal diffusivity, κ/(ρ·Cp) [m^2/s]
    ├── ALPHAP_MD.csv     # Volumetric thermal expansion coefficient [1/K]
    ├── ALPHAL_MD.csv     # Linear thermal expansion coefficient, ALPHAP/3 [1/K]
    ├── K_MD.csv          # Bulk modulus [GPa]
    ├── G_MD.csv          # Shear modulus [GPa]
    ├── E_MD.csv          # Young's modulus [GPa]
    ├── NU_MD.csv         # Poisson's ratio [-]
    ├── KFLUCT_MD.csv     # Bulk modulus from NPT volume fluctuations, kB T <V>/<dV^2> [GPa]: KFLUCT (1.4 ns windows), KFLUCT_SHORT (0.36 ns windows), KFLUCT_FIT (fitted long-window limit)
    ├── QPEAK_MD.csv      # Position of the main X-ray S(q) peak below 3 1/Å [1/Å]
    ├── REE_MD.csv        # Root-mean-square end-to-end distance of the chains [Å]
    ├── CN_MD.csv         # Characteristic ratio <R^2>/(n <l^2>) [-]
    ├── LP_MD.csv         # Persistence length (C_n + 1) l / 2 [Å]
    ├── FFV_MD.csv        # Fractional free volume: FFV_BONDI = 1 - 1.3 Vw/V, FFV_GEOM = grid [-]
    ├── FAV_<GAS>_MD.csv  # Accessible volume fraction for a probe of that gas (HE, CO2, O2, N2, CH4) [-]
    └── CAVR_MD.csv       # Mean cavity radius at a 1.30 Å probe [Å]
```

The `RESULTS/` CSVs are keyed by `PID`, so results from many array tasks collect into a single table per property.

### Notes on property definitions

- **Units.** Values are written in the units shown in brackets above, with no scaling. Derived datasets may rescale or rename columns. For example, the ADEPT-PolyGraphMT training data store thermal diffusivity as `TD_MD.csv` in units of 10⁻⁷ m²/s (this is the same quantity as `ALPHAT_MD.csv`). Check the units of any derived file before use.
- **Two densities.** `RHO_MD.csv` holds the density of the eq2 (21-step equilibration) stage: the mean of the last 25% of `<PID>_density.dat` (`3.Analysis/calc_density.py`). The ADEPT2 result file `<PID>_DENSITY.result.json` is the time average of the density column of the EMD NPT record (`EMD/<PID>/<PID>_npt_properties.dat`) after the first 10% is dropped, with an error bar and a convergence status. The two come from different stretches of the simulation and need not agree. The result file names the file, column and rows it averaged.
- **`BANDGAP_DFT`** is the HOMO-LUMO gap of the isolated monomer (repeat unit) from Psi4 DFT, not the band gap of a polymer chain or solid. It is typically larger than measured optical band gaps.
- **`DC_MD` vs `PE_MD`.** `DC_MD` is the relative (dimensionless) static dielectric constant, ε = ε_el + ε_dip − 1, where ε_el = n² comes from the DFT polarizability via Lorentz-Lorenz and ε_dip comes from MD dipole fluctuations. `PE_MD` is the absolute permittivity, DC × ε0, in pF/m; it is not a relative permittivity.
- **Glass transition temperature.** `TG_MD` comes from stepwise NPT cooling over Tg_ML ± 150 K (lower bound 50 K) in 10 K steps of 0.5 ns equilibration + 0.5 ns production (about 10 K/ns), followed by a bilinear fit of density vs temperature. The 1000 → 300 K cool-down in the equilibration step (about 140 K/ns) is part of structure preparation and is not the Tg protocol.
- **Structure analysis** (`DO_STRUCT`) uses only what the EMD step already saves: 100 snapshots over its 8 ns NPT run at 300 K and the volume record. `KFLUCT_MD` is a second, independent bulk modulus next to `K_MD`: it comes from the volume fluctuations of the same NPT run and reads lower than `K_MD`, which comes from a 0.25 ps strain step. It is given at two window lengths, `KFLUCT` (mean over 5 blocks of about 1.4 ns, the main value) and `KFLUCT_SHORT` (mean over 20 blocks of about 0.36 ns). The value falls as the window grows, because slower volume relaxation contributes; when the two differ by more than about 5%, the glass is still relaxing on the nanosecond scale and `KFLUCT` is an upper bound on the relaxed bulk modulus. The whole dependence, K at 19 window lengths from about 0.045 to 3.6 ns, is in `STRUCTURE/<PID>/<PID>_kfluct_window.dat` with a fitted curve K = K_inf + A exp(-window/t0); K_inf is `KFLUCT_FIT`. Use `KFLUCT_FIT` with care: the form assumes a plateau, other forms that fit equally well give a different limit, and on the pilot polymers the fitted limit was a few percent above the longest-window points unless the curve was already flat. `<PID>_kfluct.json` gives the change in K per tenfold longer window as a convergence check. The ADEPT2 result file `<PID>_KFLUCT.result.json` holds `KFLUCT` (the mean over the 5 blocks) with the standard error of the 5 block values (4 degrees of freedom), the K of the whole record with a jackknife error (in `details`), a convergence status from the trend of K through the 20 short windows (tolerance 5%) and a convergence curve at a fixed window length. A result whose status is "drifting" is never marked "error bar reliable". `calc_Kfluct.py` ends with exit status 1 when this result file cannot be written or holds no finite value; the older files are written first and are not changed by it. `QPEAK_MD` uses atomic numbers as X-ray weights (no q-dependent form factors) and an RDF cut at half the box, so q below about 0.55 1/Å is not reported. `REE_MD`, `CN_MD` and `LP_MD` follow the longest path through the non-hydrogen bond graph of each chain; a cell holds only a few chains, which do not rearrange at 300 K, so expect an uncertainty of about 30% on these three (it is written to `<PID>_structure.json`). `FFV_MD` and the accessible volumes are from `calc_FFV.py` (Bondi radii; Zhao et al. group-additivity Vw for `FFV_BONDI`).
- **Limitations of the free-volume, cavity and chain values** (checked against independent calculations on PP, PMMA, PS and PC):
  - *`FFV_BONDI` is not always the literature Bondi value.* The van der Waals volume comes from the Zhao et al. atom-and-bond formula, which differs from Bondi's group increments by a group-dependent amount: +1.8% for PP, +2.7% for PS, +8.8% for PMMA and -2.4% for polycarbonate. Each 1% in Vw moves the free volume by about 0.008, so PMMA reads 0.066 lower than with Bondi's Vw. Esters are the worst case found. `<PID>_ffv.json` also holds `Vw_grid`, the union-of-spheres volume on the snapshot, for comparison.
  - *`FFV_GEOM` and the accessible volumes (`FAV_*`) are grid-converged* and agree with a Monte Carlo calculation to 3e-4.
  - *`CAVR_MD` depends on the grid spacing.* The mean cavity radius falls when the grid is refined (PP 0.60 A at 0.5 A spacing, 0.47 A at 0.25 A), because a finer grid resolves more very small cavities. Compare values only at the same spacing; the largest cavity radius in `<PID>_ffv.json` is stable.
  - *`REE_MD`, `CN_MD` and `LP_MD` describe the chains in the cell, not the polymer.* The calculation is exact for the given structure, but a cell holds a few chains that keep the shape the builder gave them. For PP the six chains gave C_n = 2.6 and <R^2>/<Rg^2> = 4.1, against about 6 for both in ideal chains.
  - *`QPEAK_MD` has a resolution of about pi/rmax (0.2 1/A for a 34 A box).* The reported peak sits 0.02 to 0.08 1/A above a direct reciprocal-space sum, and close second peaks are merged (PMMA near 1.16 1/A, PS near 0.68 1/A).
- **Limitations of the fluctuation bulk modulus** (`KFLUCT_MD`):
  - *It depends on the window.* K falls as the window grows, by about 0.1 to 0.3 GPa (3% to 11%) per tenfold longer window on the pilot polymers. Only polystyrene reached a plateau within the 8 ns record.
  - *The fitted limit depends on the fitting form.* `KFLUCT_FIT` assumes an exponential approach to a plateau. A form linear in 1/window gave a higher limit and a power law left the limit undetermined, all with a similar fit quality. Where the curve is still falling, `KFLUCT_FIT` lies above the longest-window points and is not a lower bound.
  - *The standard error of the fit is too small.* All windows are cut from one record, so the points are correlated and the standard error of the fit understates the uncertainty.
  - *The error bar of `KFLUCT` is the error of the K of a 1.4 ns window, not of the long-time K.* On stationary test records with one fast time scale the interval of one error bar (for 4 degrees of freedom) covers the true K as often as it should. With a slow volume mode it does not: in test records of 7.2 ns the mean value was 1.033 times the true K with a 100 ps mode and 1.113 times with a 500 ps mode, and the nominal 68% and 95% intervals covered the true K in a fraction 0.468 and 0.860 of the records (100 ps mode) and 0.090 and 0.385 (500 ps mode). The result file gives the whole-record K and `window_dependence_sigma` so that the difference can be seen; the value is not corrected.
  - *Long windows are the least reliable.* They have few blocks (standard error 0.1 to 0.2 GPa at 1.4 ns) and they pick up any residual volume drift, which lowers K for a reason that is not a material property. Check `volume_drift_fraction` in `<PID>_kfluct.json`.
  - *One run, one cell.* The value comes from a single 8 ns trajectory of a small cell; there is no average over independent samples.
  - *Bulk modulus only.* The method gives no shear or Young's modulus, so the strain-step results (`K_MD`, `G_MD`, `E_MD`, `NU_MD`) are still needed.
  - *How it compares with the strain step.* With the default 0.25 ps hold the strain step reads about 1.5 times higher than `KFLUCT`. With holds of 1 to 2 ns it comes down to `KFLUCT` (tested on polystyrene and PMMA). Treat `KFLUCT` as a cross-check on `K_MD`, good to about 10%, and do not use it to rank polymers whose K differ by less than that.
- **Viscosity and diffusion** are computed at T = Tg + 50 K, using MD Tg when available and the ML-predicted Tg otherwise; the temperature is recorded in the `TEMP` column.

## ADEPT2 framework (in progress)

Common tools for error bars, convergence checks and ensembles, shared by every property:

- `3.Analysis/adept_stats.py`: single-run error bar (standard error of 10 block means, with a flag
  for slow modes), convergence status (converged, drifting or undetermined against a tolerance;
  the test allows for correlated blocks and slow modes, and every "undetermined" carries a reason),
  ensemble statistics, and the result-file format `<PID>_<PROPERTY>.result.json`.
- `3.Analysis/calc_series.py`: time average of one column of a record, written as a result file.
  It prints `[OK]` (exit status 0), `[FAIL]` (exit status 1; the kept rows hold a value that is not
  a finite number, and the result file is written with `"valid": false`) or `[ERROR]` (exit status 1,
  no file; bad arguments or record). `--skip` must be at least 0 and below 1, and at least 200 rows
  must be left. A result file of the same name from an earlier run is removed first.
- `3.Analysis/calc_Kfluct.py`: next to its older files it writes `<PID>_KFLUCT.result.json` (see
  [Notes on property definitions](#notes-on-property-definitions)).
- `3.Analysis/make_replicas.py BASE_LIST.csv N`: N replicas per polymer (`<PID>R<k>`), written as
  `SMILES.csv`, and a replica map `replicas.csv` (see [Replicas and seeds](#replicas-and-seeds)).
- `3.Analysis/collect_results.py ROOT...`: `ADEPT2_results.csv` (one row per run),
  `ADEPT2_ensemble.csv` (mean, scatter, standard error and 95% interval per group of runs) and
  `ADEPT2_skipped.csv` (see [Collecting results](#collecting-results)).
- `adept2.conf` and `Files/config.sh`: engine, force field, charge scheme and replica map. Only
  LAMMPS with GAFF2 is connected; other choices stop the run at the start.
- `Files/prepare_submit.sh`: run on the access point before every `condor_submit`.
- `Files/backfill_results.sh`: result files for runs that are already finished.

The structure step writes result files for density and the fluctuation bulk modulus; the other
properties still write only their CSV columns. How each part was checked, and what it cannot do,
is in [docs/verification](docs/verification/README.md).

### Result files

`<PID>_<PROPERTY>.result.json` (schema `adept2-result-1`) holds `value`, `units`, `err_single`,
`err_method`, `err_dof` (degrees of freedom of the error: 9 for the 10 block means of a time
average, 4 for the 5 windows of `KFLUCT`), `err_reliable`, `converged` with the full `convergence`
block, `method`, `details` and the run labels in `meta`.

- `valid` is `false` and `value` is `null` when there is no finite value. Such a run is listed by
  the collector and left out of the mean.
- `meta` holds the settings of the run record (`engine`, `force_field`, `charge_method`, `replica`,
  `seed`, `base_pid`, `code_commit`), three fields of the builder record (`force_field_used`,
  `seed_applied`, `charge_method_applied`) and `meta_source`: `env` (run record named by
  `ADEPT_RUN_META`), `found` (run record found in `RESULTS/` of the data set) or `none`.
- The run record is used only when it names the same PID, compared as text. When none is found,
  the labels are empty, `meta_source` is `none` and one WARNING line goes to standard error. The
  collector keeps such runs in a group of their own.
- Result files written before `valid`, `err_dof` and `charge_method_applied` existed are still read.

Convergence status. The record is cut into blocks (10 for a time average), the property is
computed in each block, and a straight line is fitted through the block values. "drifting" means the drift
is statistically significant and larger than the tolerance, "converged" means the drift and its
95% uncertainty fit inside the tolerance, and "undetermined" is everything else, with the reason
in `convergence.reason`. The uncertainty allows for correlation between neighboring blocks. When
that correlation is above 0.4 (`slow_mode`), the record holds a mode as slow as its blocks: it is
called "converged" only when the drift fits inside the tolerance with the largest correlation
factor the test uses, and "drifting" only when the fitted change with its plain 95% interval lies
wholly outside the tolerance. Many glass density records are therefore "undetermined" at a tight
tolerance. "Converged" means no drift inside one run, not agreement between replicas.

### Replicas and seeds

The pipeline reads its polymer list from `SMILES.csv` and from no other file, so the replica list
is written under that name and the base list is kept under another:

```bash
mv SMILES.csv SMILES_base.csv
python 3.Analysis/make_replicas.py SMILES_base.csv 5   # writes SMILES.csv and replicas.csv
# list the rows of the new SMILES.csv in tasks_full.txt, then:
bash Files/prepare_submit.sh submit_full.sub
condor_submit submit_full.sub
```

- `make_replicas.py SMILES.csv N` is refused (the output would overwrite the input). Also refused,
  each with a one-line message: a row without a SMILES, a duplicate PID, a list that is already
  expanded (PIDs of the form `<name>R<number>`; `--allow-replica-names` accepts them) and an
  existing `SMILES.csv` that is not a replica list (`--force` overwrites it).
- The seed of a replica is fixed by its base PID and replica number. `Files/config.sh` exports it
  as `ADEPT_SEED` and the structure builder seeds its random numbers with it. The seed makes the
  replicas independent builds. It does not make a build repeatable: the same seed on two machines
  did not give identical structures. The LAMMPS thermostat and velocity seeds in `2.Simulations`
  are the same for every replica.
- Replica map rules: the columns are found by the names in the first line (`PID`, `BASE_PID`,
  `REPLICA`, `SEED`); PIDs are compared as exact text (`0012` and `12` are different PIDs); a PID
  listed twice with different values, a map without the header line and a seed that is not a
  positive integer stop the run. An `ADEPT_SEED` set in the environment is used only when the map
  has no seed for the PID; when both exist the map wins, with a WARNING if they differ.
- `replicas.csv` is shipped with only its header line (no replicas). A PID that looks like a
  replica and is not in the map gets no replica label and an unseeded build, with a WARNING in the
  job log. A map named in `ADEPT_REPLICAS_MAP` under another name must exist.
- The builder writes `<PID>_builder_meta.json`: the force field it actually applied (GAFF2, or
  Dreiding when GAFF2 does not cover an element), the charge scheme it actually applied
  (`charge_method_applied`, for example `zero` after a fallback to zero charges), the seed, and
  where QM charges came from (`charge_source`). Force field, charge scheme and seed are copied
  into every result file.

### Shared QM charges for the replicas of one polymer

Two RESP fits of the same repeat unit differed by about 0.04 e on backbone atoms (build test of
December 6, 2026), because each build fits on its own conformer. Replicas that each fit their own
charges would then differ in the force field, not only in the starting structure. With
`CHARGE_METHOD=RESP` or `ESP` the charges can be fitted once per polymer and read by its replicas:

1. Run one build per polymer without `ADEPT_CHARGES_FROM`, under the base PID. The builder
   (`APG_qm.py`) fits the charges as before and writes `<PID>_monomer_charges.json` next to the
   built structure.
2. Collect the fits into one folder:
   `python 1.AmorphousGeneration/apg_charges.py collect <folder with the fit runs> <charges folder>`
3. Build the replicas with `ADEPT_CHARGES_FROM=<charges folder>` in the `environment` line. The
   builder reads `<BASE_PID>_monomer_charges.json` (base PID from the replica map) and runs no QM.
   The folder must travel with the job: add it to `transfer_input_files`.

- A file that was asked for and is missing, or does not match the build (SMILES text, charge
  scheme, elements atom by atom), stops the build. There is no silent new fit.
- Each replica keeps its own seeded conformer and builds with its own seed, so the replicas are
  still independent builds.
- A relative `ADEPT_CHARGES_FROM` is taken from the top folder of the job (the folder that holds
  `1.AmorphousGeneration`). The replicas look for the file of their base PID first, which is why
  the fit build runs under the base PID. `Files/prepare_submit.sh` does not check this setting.
- The builder record gains `charge_source` (`fit` or `file`) and, for `file`, `charge_file`,
  `charge_file_sha256` and `charge_fit_pid`. These are in the builder record only. They are not
  copied into result files, and the collector does not check that all replicas of a group used the
  same charge file.
- Tested with stand-ins for pysimm, RDKit and Psi4 (`tests/builder_fakes`) and, on December 6, 2026,
  with the real builder in the OSPool container for two small polymers (polyethylene and
  poly(vinyl chloride): one fit build and three replicas each; see the verification record). Not
  yet used in a production run or for a large repeat unit.

### Checkpoint and restart of the charge fit

The RESP/ESP fit first optimizes the hydrogen-capped repeat unit (ωB97M-D3BJ/6-31G(d,p)). For a
large repeat unit this takes hours, and it used to be one uninterrupted Psi4 call: an evicted job
started from zero, and an optimizer that got stuck used up its 200 steps and failed. Both happened
to polysulfone and polyetherimide in the build test of December 6, 2026. The optimizer was stuck,
not slow: for polysulfone every step from step 5 on raised "Back transformation failed" and Psi4
recomputed the gradient at the same geometry 195 times; for polyetherimide the geometry moved by
less than 0.0007 Å per step from step 10 on while the forces stayed above the limit.

`1.AmorphousGeneration/apg_fit.py` now runs the optimization one step at a time, with the same
optking calls as `psi4.optimize()`:

- **Checkpoint.** After every step the geometry, the stage and the step history are written to
  `POLYMER_DATA/MODEL/<PID>/<PID>_fit_checkpoint.json`. A later start of the same build continues
  from that geometry. Only the geometry is restored; the optimizer rebuilds its coordinates and
  model Hessian. A checkpoint for another SMILES, element list or method is not used, and neither
  is one of a fit that failed in every stage.
- **Self-checkpoint under HTCondor.** With `ADEPT_CHECKPOINT_MODE=exit85` the build exits 85 after
  `ADEPT_FIT_CKPT_SEC` seconds of fit time (default 4 hours), so HTCondor stores `POLYMER_DATA` and
  an eviction loses at most that much. On other systems the build never exits by itself; a
  resubmitted job finds the checkpoint in `POLYMER_DATA`.
- **Stuck optimizer.** A stage is given up when the optimizer raises two coordinate errors in a
  row, when three steps in a row leave the geometry unchanged, when eight steps in a row move no atom by 0.001 Å, or when 20 steps lower the energy by less
  than 1e-4 hartree. The next stage starts from the current geometry in other coordinates:
  redundant internals (the optking default, as before), then internals plus Cartesians
  (`opt_coordinates both`), then Cartesians. These are the remedies the Psi4 manual gives for
  this failure.
- **What is not changed.** The convergence criteria are optking's defaults, and a geometry is
  accepted only when optking reports convergence. When no stage converges within
  `ADEPT_FIT_MAX_STEPS` steps the fit fails as before, with a FAIL marker. A fit that converges in
  the first stage takes the same steps as with `psi4.optimize()`.
- **Record.** The charge file gains `opt_coordinates` (the stage that converged), `opt_steps`,
  `opt_stage_changes` (with the reason for each) and `opt_resumes` in its `qm` block, so a fit that
  needed another coordinate system or was restarted can be told from the others.

Limits: each restart (checkpoint exit or eviction) starts the optimizer with a new model Hessian,
which costs some extra steps; the RESP step after the optimization has no checkpoint of its own
(it takes minutes); a different coordinate system can end in a different nearby minimum of a
floppy molecule, exactly as a different starting conformer can.

Cost and sensitivity, from the real runs of December 23, 2026 (`docs/verification/00_common_statistics.md`):
polysulfone and polyetherimide converged in 174 and 79 steps (19 and 17 hours on 16 cores). RESP
charges fitted at earlier geometries of the same runs, with forces already near the limit, differ
from the converged ones by up to 0.16 e (polysulfone) and 0.04 e (polyetherimide), so the
criteria are not loosened. With a checkpoint exit every hour the same fits had not converged
after 26 hours; keep `ADEPT_FIT_CKPT_SEC` at hours, or run large repeat units where a job can
run for a day.

### Run settings and the frozen run identity

`adept2.conf` holds one `KEY=VALUE` per line (`ADEPT_ENGINE`, `ADEPT_FORCE_FIELD`, `CHARGE_METHOD`,
`ADEPT_REPLICAS_MAP`):

- A variable that is set and not empty in the environment (for example in the submit file's
  `environment` line) wins over the file. A variable that is set but empty counts as not set.
- A key given twice: the last line wins, with a WARNING.
- One pair of quotes around a value is removed. `#` starts a comment, so a value cannot contain
  `#` or a quote.
- `KEY=` with nothing after it means the default.

Every start writes or checks the run record `POLYMER_DATA/RESULTS/run_meta.<PID>.json`: `pid`,
`base_pid`, `replica`, `seed`, `seed_source` (`map`, `env`, `as_built` or empty), `engine`,
`force_field`, `charge_method`, `code_commit` (the commit the structure was built with),
`code_commit_resumed` (commits of later starts), `record_written` (`start` or `after_build`) and
`emd_total_steps` (added when the NPT record of the EMD stage is complete).

Once the structure of a PID is built, its base polymer, replica number, seed, engine, force field
and charge method are fixed. A restart or resubmission whose environment line, `adept2.conf` or
replica map give other values (or whose map is gone) stops with exit status 3 and a table of the
differences, because the structure is not rebuilt and its results would carry labels it was not
built with. `ADEPT_META_MISMATCH=keep` continues with the as-built values. Limits:

- Exit status 3 is not a checkpoint. Under HTCondor the job leaves the queue as a finished job;
  the message is only in the job's standard output (`Log_Files/full.<task>.out`).
- A structure that has no run record (built before the record existed) cannot be checked. The
  labels of the current start are recorded with `"record_written": "after_build"`, an empty
  `code_commit` and a WARNING.
- A build with zero charges after a fallback counts as `GASTEIGER` for this check. Only the
  collector separates it, through `charge_method_applied`.

### Before every submission

```bash
bash Files/prepare_submit.sh submit_full.sub    # or submit_TC.sub
```

It writes `VERSION` (the short commit of the checkout, with `+modified` when tracked code differs
from it; the job sandbox has no `.git`, so this file is how a result file learns which code wrote
it), checks `adept2.conf`, writes a header-only replica map when there is none, checks that
`transfer_input_files` names `adept2.conf`, the replica map and `VERSION` and that every listed
file exists, creates missing `POLYMER_DATA_full/<task>` folders, and checks every queued task
against `SMILES.csv` and the replica map. Exit status 1 means: fix the `[ERROR]` lines first.

`VERSION` is read before Git is asked. A `VERSION` left from an earlier preparation labels later
runs with that older commit, and nothing enforces a new run of the helper, so run it before every
`condor_submit`. Without `VERSION`, `ADEPT_CODE_COMMIT` or a Git checkout the job log prints a
WARNING and the result files carry no commit.

### Result files for finished runs

- Inside a job: `DO_STRUCT=1` with the other toggles at `0` writes the result files that are
  missing or not usable; the structure analysis, the older KFLUCT files and the `RESULTS` tables
  are not touched. `DO_RESULT_BACKFILL=1` rewrites usable result files too.
- On the access point, without a job:
  `bash Files/backfill_results.sh [--force] POLYMER_DATA_DIR [PID ...]` (needs Python with numpy
  and scipy; `ADEPT_PYTHON` chooses one). It uses the run record of the data set for the labels.
  A run without a run record gets one from the current settings, marked
  `"record_written": "after_build"`, with a WARNING: those labels cannot be checked against the build.
- The structure step counts as done only when both result files are usable (`Files/check_result.py`).
  An older result file is removed before its producer runs. When a producer fails, the log says
  which file is not usable and why, and the step is tried again at the next start of that task.
  The job itself still ends with exit status 0.
- Runs built before the builder recorded `charge_method_applied` have that field blank, also after
  a rewrite of their result files. The collector puts them in a group of their own, apart from
  runs built with the current code.

### Collecting results

```bash
python 3.Analysis/collect_results.py POLYMER_DATA_full [--replicas replicas.csv] [--out DIR] [--strict] [--allow-duplicates]
```

- `replicas.csv` in the current folder is used when `--replicas` is not given.
- Runs are averaged only within one group: same base polymer, property, engine, force field
  actually applied, charge method, applied charge scheme and units. Runs without run labels form
  a group of their own. A polymer and property split over several groups gets a WARNING.
- `mean`, `std`, `sem` and `ci95` belong to the plain mean of the valid runs. `chi2_red` and
  `chi2_p` ask whether the scatter between runs is explained by the single-run errors; they refer
  to the inverse-variance weighted mean (`weighted_mean`) and allow for the single-run errors being
  estimates from a few blocks (`err_dof`). Compare `chi2_red` with `chi2_red_expected`.
- With estimated errors `chi2_p` comes from 20,000 fixed-seed draws and cannot be below 1/20001.
  When no draw reaches the observed chi-square, `chi2_p_method` ends with "no draw reached the
  observed chi-square, so chi2_p is an upper bound (p < 5e-05)". Read such a value as "below 5e-05".
- `n_err_reliable` counts the runs whose error bar is marked reliable and whose status is not
  "drifting". `n_invalid` counts the runs without a finite value (listed, not averaged). With a
  replica map, `n_expected`, `n_missing` and `n_elsewhere` count the replicas the map lists for the
  polymer, those without a result file, and those whose result is in another group.
- The same run found in two files: identical copies are counted once with a WARNING; copies that
  disagree stop the collector (exit status 1, no table) unless `--allow-duplicates` is given, which
  uses the newest file by modification time.
- Files that cannot be read as result files are skipped with a WARNING and listed in
  `ADEPT2_skipped.csv`.
- Other WARNINGs: a ROOT that does not exist or holds no result file, replicas of the map without
  a result, PIDs that are not in the map, a seed the builder record does not confirm, and record
  lengths that differ by more than 10% inside one group (such runs are still averaged). Every
  warning is also named in the column `flags`.
- Exit status: 0, also when warnings were printed; 1 for no usable result, an unusable replica map
  or duplicates that disagree; 2 with `--strict` when any warning was printed (the tables are
  still written).
- The first columns of both tables are those of the first version, in the same order; new columns
  follow them. Run table: `charge_method_applied`, `valid`, `err_dof`, `meta_source`, `record_ps`,
  `seed_check`, `duplicate`. Ensemble table: `charge_method_applied`, `labeled`, `n_invalid`,
  `n_expected`, `n_missing`, `n_elsewhere`, `weighted_mean`, `chi2_red_expected`, `chi2_p_method`,
  `flags`.

### Tests

```bash
python3 -B -W ignore tests/test_adept_stats.py     # statistics, known-answer series (about a minute)
python3 -B -W ignore tests/test_adept2_tools.py    # calculators, replica tool, collector, full chain
python3 -B tests/test_shared_charges.py            # shared QM charges
python3 -B tests/test_fit_checkpoint.py            # checkpoint and restart of the charge fit (stand-in optimizer)
python3 -B tests/test_fit_psi4.py 4                # the same with real Psi4; skips itself outside the container
bash tests/test_config.sh                          # adept2.conf, replica map, run record
bash tests/test_pipeline_glue.sh                   # run_adept.sh and Files/*.sh with the real builder scripts
bash tests/test_seed_handoff_mutations.sh          # do the tests notice a broken seed hand-off?
bash tests/test_tc_resume.sh                       # TC resume helpers
```

They need python3 with numpy and scipy and no LAMMPS, pysimm, RDKit, Psi4 or HTCondor: the NPT
records are synthetic, and the builder scripts run with the stand-ins in `tests/builder_fakes`
(two conformer checks of the tools test run only where RDKit is installed). The whole set takes
about two minutes on a Mac. `ADEPT_TEST_SEED=<n>` moves every random generator of
the two Python statistics and tools tests, to check that no result depends on the shipped seeds.
What has and has not been tested in the container, with the real builders and with a real HTCondor
submission is listed in the verification record.

## Legacy / local HPC

`legacy/submit_sge.sh` is an older Grid Engine–style driver (`module load` LAMMPS). Prefer the OSPool container path above for portability.

Runs started through `legacy/submit_sge.sh` or `container/run_adept_container.sh` read `adept2.conf` and the replica map through `Files/files.sh` and write the run record, so they can also stop on an unsupported engine or force field or on a settings mismatch. They do not set `DO_STRUCT`; set `DO_STRUCT=1` to get the structure step and its ADEPT2 result files. The two scripts themselves were not run in the tests.

## Citation

If you use ADEPT, please cite the original ADEPT project and relevant method papers (LAMMPS, Psi4, PySIMM, etc.). See the upstream repository: [sobinalosious/ADEPT](https://github.com/sobinalosious/ADEPT).

## License

Follow the license of the upstream ADEPT project unless otherwise noted in this repository.
