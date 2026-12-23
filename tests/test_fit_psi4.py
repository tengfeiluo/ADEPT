#!/usr/bin/env python3
"""Tests of apg_fit.py with real Psi4 and optking (needs the ADEPT container; a few minutes on
4 cores). Without Psi4 the script says so and ends with code 0.

What is checked, on the hydrogen-capped repeat unit of poly(vinyl alcohol)-like size (ethanol,
HF/6-31G(d), 9 atoms):

1. the step-by-step optimizer gives the same steps as psi4.optimize(): same number of gradients,
   same final energy and geometry;
2. the stages 'both' and 'cartesian' are accepted by optking and reach the same minimum
   (within what the convergence criteria leave open);
3. a fit that leaves with code 85 after every step (ADEPT_CHECKPOINT_MODE=exit85,
   ADEPT_FIT_CKPT_SEC=0), restarted in a new process each time, reaches the same minimum;
4. a geometry that Psi4 has reoriented is read back from the checkpoint without a jump.

Run:  python tests/test_fit_psi4.py [threads]
"""
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "1.AmorphousGeneration"))
import apg_fit as F  # noqa: E402

try:
    import psi4
except ImportError:
    print("SKIP  Psi4 is not installed here; run this test in the ADEPT container")
    sys.exit(0)

FAILS = []
LEVEL = "hf/6-31G(d)"
ELEMENTS = ["C", "C", "O", "H", "H", "H", "H", "H", "H"]
START = [(-1.20, -0.25, 0.05), (0.10, 0.55, -0.03), (1.20, -0.35, 0.10), (-1.25, -0.90, 0.95),
         (-2.10, 0.40, 0.00), (-1.25, -0.95, -0.80), (0.15, 1.20, -0.92), (0.15, 1.25, 0.83), (2.00, 0.20, 0.00)]
IDENT = F.FitCheckpoint.make_identity("CCO", ELEMENTS, "hf", "6-31G(d)")


def check(name, cond, info=""):
    if not cond:
        FAILS.append(name)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {'' if cond else info}", flush=True)


def xyz_text(rows):
    return f"{len(rows)}\n\n" + "\n".join(f"{e} {x:.10f} {y:.10f} {z:.10f}" for e, (x, y, z) in zip(ELEMENTS, rows)) + "\n"


def setup(threads):
    psi4.core.set_output_file("psi4_test.out", False)
    psi4.set_num_threads(threads)
    psi4.set_memory("2 GB")
    psi4.set_options({"reference": "rhf", "scf_type": "df", "maxiter": 200, "guess": "sad"})


def molecule(rows):
    mol = psi4.geometry(xyz_text(rows))
    mol.set_molecular_charge(0)
    mol.set_multiplicity(1)
    return mol


def distances(rows):
    return [math.dist(a, b) for i, a in enumerate(rows) for b in rows[i + 1:]]


def worker(path):
    """One execution of a fit that checkpoints after every step (child process of test 3)."""
    setup(int(os.environ.get("TEST_THREADS", "2")))
    ck = F.FitCheckpoint.open(path, IDENT)
    mol = molecule(ck.geometry if ck.resumed else START)
    F.optimize_geometry(F.Psi4Backend(psi4, mol, LEVEL), ck)
    energy = psi4.energy(LEVEL, molecule=mol)
    print(f"WORKER_DONE {energy:.10f}")


def main():
    threads = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    os.environ["TEST_THREADS"] = str(threads)
    for k in ("ADEPT_FIT_CKPT_SEC", "ADEPT_FIT_MAX_STEPS", "ADEPT_FIT_RESTART", "ADEPT_CHECKPOINT_MODE"):
        os.environ.pop(k, None)
    import optking
    print(f"Psi4 {psi4.__version__}, optking {optking.__version__}, {threads} threads")
    tmp = Path(tempfile.mkdtemp(prefix="fit_psi4_"))
    os.chdir(tmp)
    setup(threads)

    # --- reference: psi4.optimize, as the builder called it before
    ref = molecule(START)
    psi4.set_options({"geom_maxiter": 200})
    e_ref, hist = psi4.optimize(LEVEL, molecule=ref, return_history=True)
    n_ref = len(hist["energy"])
    g_ref = (ref.geometry().np * F.BOHR_TO_ANGSTROM).tolist()
    psi4.core.clean()
    print(f"psi4.optimize: {n_ref} gradients, E = {e_ref:.10f}")

    # --- 1. the same optimization, step by step
    ck = F.FitCheckpoint.open(tmp / "one_fit_checkpoint.json", IDENT)
    mol = molecule(START)
    F.optimize_geometry(F.Psi4Backend(psi4, mol, LEVEL), ck)
    e1 = ck.steps[-1]["E"]
    g1 = (mol.geometry().np * F.BOHR_TO_ANGSTROM).tolist()
    dmax = max(abs(a - b) for a, b in zip(distances(g1), distances(g_ref)))
    check("step by step: converged in the first stage", ck.status == "optimized" and ck.summary()["opt_coordinates"] == "internal" and not ck.restarts)
    check(f"step by step: same number of gradients as psi4.optimize ({n_ref})", len(ck.steps) == n_ref, f"{len(ck.steps)}")
    check("step by step: every step energy equals psi4.optimize's to 1e-8 hartree",
          len(ck.steps) == n_ref and max(abs(s["E"] - e) for s, e in zip(ck.steps, hist["energy"])) < 1e-8,
          str([s["E"] for s in ck.steps]) + " vs " + str(list(hist["energy"])))
    check("step by step: final energy equals psi4.optimize's to 1e-8 hartree", abs(e1 - e_ref) < 1e-8, f"{e1} vs {e_ref}")
    check("step by step: final interatomic distances equal to 1e-6 Angstrom", dmax < 1e-6, f"{dmax:.2e}")
    check("step by step: checkpoint geometry is the final geometry of the molecule",
          max(abs(a - b) for ra, rb in zip(ck.geometry, g1) for a, b in zip(ra, rb)) < 1e-10)
    check("step by step: the SCF guess option is given back", psi4.core.get_option("SCF", "GUESS") == "SAD", psi4.core.get_option("SCF", "GUESS"))

    # --- 4. the checkpoint geometry read into a new molecule: no jump
    again = molecule(ck.geometry)
    e_again = psi4.energy(LEVEL, molecule=again)
    check("checkpoint geometry in a new molecule: same energy to 1e-8 hartree", abs(e_again - e1) < 1e-8, f"{e_again} vs {e1}")
    psi4.core.clean()

    # --- 2. the other coordinate systems
    for stage, name in ((1, "both"), (2, "cartesian")):
        ck = F.FitCheckpoint(tmp / f"{name}_fit_checkpoint.json", IDENT)
        ck.stage = stage
        mol = molecule(START)
        F.optimize_geometry(F.Psi4Backend(psi4, mol, LEVEL), ck)
        g = (mol.geometry().np * F.BOHR_TO_ANGSTROM).tolist()
        dmax = max(abs(a - b) for a, b in zip(distances(g), distances(g_ref)))
        check(f"stage '{name}': optking accepts it and converges ({len(ck.steps)} steps)", ck.status == "optimized" and ck.summary()["opt_coordinates"] == name)
        # Two optimizations that both meet optking's default criteria (largest force 3e-4 hartree/bohr)
        # can stop at slightly different points of a soft coordinate, here the C-C-O-H torsion; in the
        # container 'cartesian' ended 1.8e-6 hartree and 0.006 Angstrom from the reference.
        check(f"stage '{name}': same minimum (energy within 1e-5 hartree, distances within 0.02 Angstrom)",
              abs(ck.steps[-1]["E"] - e_ref) < 1e-5 and dmax < 2e-2, f"dE {ck.steps[-1]['E'] - e_ref:.2e}, dmax {dmax:.2e}")
        print(f"stage '{name}': {len(ck.steps)} steps, dE = {ck.steps[-1]['E'] - e_ref:+.2e} hartree, largest distance difference {dmax:.1e} Angstrom")
        psi4.core.clean()

    # --- 3. exit 85 after every step, a new process each time
    path = tmp / "exit_fit_checkpoint.json"
    env = dict(os.environ, ADEPT_CHECKPOINT_MODE="exit85", ADEPT_FIT_CKPT_SEC="0")
    codes, out = [], ""
    for _ in range(60):
        r = subprocess.run([sys.executable, "-B", __file__, "--worker", str(path)], env=env, cwd=tmp, capture_output=True, text=True)
        codes.append(r.returncode)
        out = r.stdout
        if r.returncode != 85:
            break
    rec = json.load(open(path)) if path.exists() else {}
    e3 = float(out.split("WORKER_DONE")[1].split()[0]) if "WORKER_DONE" in out else float("nan")
    check("restart after every step: every execution but the last ends with code 85", len(codes) > 2 and set(codes[:-1]) == {85} and codes[-1] == 0, f"{codes} {out[-400:]}")
    check("restart after every step: one step per execution", rec.get("n_steps") == len(codes), f"{rec.get('n_steps')} steps, {len(codes)} executions")
    check("restart after every step: converged, resumes recorded", rec.get("status") == "optimized" and len([x for x in rec.get("restarts", []) if "resumed" in x]) == len(codes) - 1)
    check("restart after every step: same minimum as the uninterrupted fit (energy within 1e-5 hartree)", abs(e3 - e_ref) < 1e-5, f"{e3} vs {e_ref}")
    print(f"restart after every step: dE = {e3 - e_ref:+.2e} hartree")
    print(f"restart after every step: {len(codes)} executions for {n_ref} steps uninterrupted")

    print(f"\n{'ALL PASS' if not FAILS else 'FAILED: ' + '; '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--worker":
        worker(sys.argv[2])
    else:
        main()
