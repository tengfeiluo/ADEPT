#!/usr/bin/env python3
"""ADEPT2: geometry optimization of the capped repeat unit before the charge fit, with a
checkpoint after every step and a restart in other coordinates when the optimizer stalls.

Why this file exists (December 2026). The RESP fits of polysulfone and polyetherimide failed with
"Could not converge geometry optimization in 200 iterations". The step tables of the two jobs show
that the optimizer was not slow but stuck:

- polysulfone: from step 5 on, every step raised "Back transformation failed" inside optking; Psi4
  then repeats the gradient at the same geometry, so 195 of the 200 steps recomputed one point;
- polyetherimide: 154 steps ended with "Previous geometry is closer to target in internal
  coordinates"; the geometry crept by less than the printed precision per step while the largest
  force stayed four times above the convergence limit.

The Psi4 manual names the remedies: restart from the most recent geometry, or leave redundant
internal coordinates (opt_coordinates both, then cartesian). This module does that automatically.
It also saves the geometry after every step, because a fit of a large repeat unit runs for hours
and an evicted OSPool job otherwise starts from zero.

What it does:

1. The optimization runs the same optking sequence as psi4.optimize() (Psi4 1.11, optking 0.5),
   one step at a time, so a fit that converges in the first stage takes the same steps as before.
2. After every step the geometry, the stage and the step history go to
   <PID>_fit_checkpoint.json (written atomically). A later start of the same build reads it and
   continues from that geometry. Only the geometry is restored: the optimizer rebuilds its
   coordinates and its model Hessian, which is what "restart from the most recent geometry" means.
3. A stage ends early when the optimizer is stuck (see stall_reason); the next stage starts from
   the current geometry: redundant internals -> internals plus Cartesians -> Cartesians.
4. The convergence criteria are NOT changed. A geometry is accepted only when optking reports
   convergence. When all stages are used up, the fit fails as before.
5. Under HTCondor self-checkpointing (ADEPT_CHECKPOINT_MODE=exit85) the build exits with code 85
   after ADEPT_FIT_CKPT_SEC seconds of fit time (default 4 hours), so the checkpoint is stored on
   the access point and an eviction loses at most that much.

Settings (environment):
    ADEPT_FIT_CKPT_SEC      seconds between self-checkpoint exits under exit85 (default 14400)
    ADEPT_FIT_MAX_STEPS     optimization steps over all stages and restarts (default 400)
    ADEPT_FIT_RESTART=0     ignore an existing checkpoint and start from the built conformer
"""
import json
import math
import os
import sys
import time

SCHEMA = "adept2-fit-checkpoint-1"
SUFFIX = "_fit_checkpoint.json"
EXIT_CHECKPOINT = 85                 # same code as Files/checkpoint.sh (checkpoint_exit_code in the submit files)
BOHR_TO_ANGSTROM = 0.529177210903    # CODATA 2018, as in Psi4 1.11 (qcel.constants.bohr2angstroms)

# Stages, in order. The first one is what the pipeline always used (optking defaults).
STAGES = (
    {"name": "internal", "params": {}},
    {"name": "both", "params": {"opt_coordinates": "both"}},
    {"name": "cartesian", "params": {"opt_coordinates": "cartesian"}},
)
STAGE_MAX_STEPS = 200                # the old geom_maxiter, now per stage
DEFAULT_MAX_STEPS = 400              # over all stages and restarts
DEFAULT_BUDGET_SEC = 14400

# Stall rules (each one means "not converged and not getting there"; see stall_reason)
STALL_ALG_ERRORS = 2                 # optking internal-coordinate errors in a row
STALL_FROZEN_STEPS = 3               # steps in a row that left the geometry unchanged (STALL_FROZEN_DISP)
STALL_FROZEN_DISP = 1.0e-8           # Angstrom
STALL_SMALL_STEPS = 8                # steps in a row that moved no atom by STALL_SMALL_DISP
STALL_SMALL_DISP = 1.0e-3            # Angstrom
STALL_ENERGY_WINDOW = 20             # steps
STALL_ENERGY_GAIN = 1.0e-4           # hartree gained over the window


class FitError(RuntimeError):
    """The geometry optimization did not converge in any stage."""


def file_name(pid):
    return f"{pid}{SUFFIX}"


def _env_number(name, default, cast):
    text = os.environ.get(name, "").strip()
    if not text:
        return default
    try:
        value = cast(text)
    except ValueError:
        raise ValueError(f"{name}={text!r} is not a number")
    if value < 0:
        raise ValueError(f"{name}={text!r} must not be negative")
    return value


def budget_seconds():
    return _env_number("ADEPT_FIT_CKPT_SEC", DEFAULT_BUDGET_SEC, float)


def max_steps():
    return _env_number("ADEPT_FIT_MAX_STEPS", DEFAULT_MAX_STEPS, int)


def restart_allowed():
    return os.environ.get("ADEPT_FIT_RESTART", "1").strip().lower() not in ("0", "no", "false", "off")


def exit85_mode():
    return os.environ.get("ADEPT_CHECKPOINT_MODE", "off").strip() == "exit85"


# ---------------------------------------------------------------------------------------------
# stall detection
# ---------------------------------------------------------------------------------------------
def stall_reason(steps):
    """Why the current stage should be given up, or "" to go on.

    `steps` are the records of this stage only, oldest first, none of them converged. Each record
    has "E" (hartree), "max_disp" (Angstrom moved by the step that followed the gradient) and
    "status" ("UNFINISHED", "ALGERROR", ...). The rules:

    1. STALL_ALG_ERRORS optking coordinate errors in a row, or STALL_FROZEN_STEPS steps in a row
       that left the geometry unchanged (under STALL_FROZEN_DISP). After a failed
       back-transformation the gradient is computed again at the same geometry, so the failure
       repeats for the rest of the run. optking 0.5.0 handles the error inside take_step(), so the
       caller sees an unfinished step with no displacement, not an exception; the real polysulfone
       fit of December 23, 2026 showed exactly that (steps 6 to 13, displacement 8e-17 Angstrom).
    2. STALL_SMALL_STEPS steps in a row that moved no atom by more than STALL_SMALL_DISP. A step
       that small with forces above the limit means the step is not being taken.
    3. Less than STALL_ENERGY_GAIN gained over the last STALL_ENERGY_WINDOW steps. At that rate
       the convergence limit on the force is not reached in a useful time.

    A false alarm costs a restart from the current geometry in other coordinates, nothing else:
    the acceptance test stays optking's convergence check.
    """
    if not steps:
        return ""
    tail = steps[-STALL_ALG_ERRORS:]
    if len(tail) == STALL_ALG_ERRORS and all(s.get("status") == "ALGERROR" for s in tail):
        return f"{STALL_ALG_ERRORS} coordinate errors in a row (back-transformation failed)"
    tail = steps[-STALL_FROZEN_STEPS:]
    if len(tail) == STALL_FROZEN_STEPS and all(float(s.get("max_disp", 1.0)) < STALL_FROZEN_DISP for s in tail):
        return (f"{STALL_FROZEN_STEPS} steps in a row left the geometry unchanged while the forces are "
                f"above the limit (the optimizer cannot take its step)")
    tail = steps[-STALL_SMALL_STEPS:]
    if len(tail) == STALL_SMALL_STEPS and all(float(s.get("max_disp", 0.0)) < STALL_SMALL_DISP for s in tail):
        return (f"{STALL_SMALL_STEPS} steps in a row moved no atom by {STALL_SMALL_DISP:g} Angstrom "
                f"while the forces are above the limit")
    if len(steps) > STALL_ENERGY_WINDOW:
        gain = float(steps[-1 - STALL_ENERGY_WINDOW]["E"]) - float(steps[-1]["E"])
        if gain < STALL_ENERGY_GAIN:
            return (f"energy lowered by only {gain:.2e} hartree over the last {STALL_ENERGY_WINDOW} steps "
                    f"without convergence")
    return ""


# ---------------------------------------------------------------------------------------------
# checkpoint file
# ---------------------------------------------------------------------------------------------
class FitCheckpoint:
    """State of one geometry optimization. status: "new" (nothing done), "optimizing",
    "optimized" (converged; the geometry is final) or "failed"."""

    def __init__(self, path, identity):
        self.path = str(path) if path else ""
        self.identity = dict(identity or {})
        self.status = "new"
        self.stage = 0
        self.steps = []          # one record per optimization step, all stages
        self.restarts = []       # {"at_step", "from", "to", "reason"} and {"at_step", "resumed": ...}
        self.geometry = None     # Angstrom, list of [x, y, z]
        self.note = ""           # what open() found, for the log

    # -- identity: the checkpoint belongs to one molecule at one level of theory
    @staticmethod
    def make_identity(smiles, elements, opt_method, opt_basis, total_charge=0, multiplicity=1):
        return {"smiles": str(smiles or "").strip(), "elements": [str(e) for e in elements],
                "opt_method": str(opt_method).lower(), "opt_basis": str(opt_basis).lower(),
                "total_charge": int(total_charge), "multiplicity": int(multiplicity)}

    @classmethod
    def open(cls, path, identity):
        """The checkpoint at `path` if it fits `identity` and can be continued, else a new one.
        Never raises for a bad file: a checkpoint that cannot be used is not a reason to stop a
        build that can start from the conformer. ck.note says what was decided."""
        ck = cls(path, identity)
        if not path or not os.path.isfile(path):
            return ck
        if not restart_allowed():
            ck.note = f"{path} ignored (ADEPT_FIT_RESTART=0)"
            return ck
        try:
            with open(path) as fh:
                rec = json.load(fh)
        except (OSError, ValueError) as exc:
            ck.note = f"{path} unreadable ({exc}); starting from the built conformer"
            return ck
        if rec.get("schema") != SCHEMA:
            ck.note = f"{path} has schema {rec.get('schema')!r}, not {SCHEMA!r}; starting from the built conformer"
            return ck
        if rec.get("identity") != ck.identity:
            keys = sorted(k for k in set(ck.identity) | set(rec.get("identity") or {})
                          if (rec.get("identity") or {}).get(k) != ck.identity.get(k))
            ck.note = f"{path} is for another molecule or method (differs in: {', '.join(keys)}); starting from the built conformer"
            return ck
        geom = rec.get("geometry_angstrom")
        ok = (isinstance(geom, list) and len(geom) == len(ck.identity.get("elements", []))
              and all(isinstance(r, list) and len(r) == 3 and all(isinstance(v, (int, float)) and math.isfinite(v) for v in r) for r in geom))
        if not ok:
            ck.note = f"{path} holds no usable geometry; starting from the built conformer"
            return ck
        status = rec.get("status")
        if status == "failed":
            ck.note = f"{path} is from an optimization that failed in every stage; starting from the built conformer"
            return ck
        if status not in ("optimizing", "optimized"):
            ck.note = f"{path} has status {status!r}; starting from the built conformer"
            return ck
        stage = rec.get("stage", 0)
        if not isinstance(stage, int) or not 0 <= stage < len(STAGES):
            ck.note = f"{path} names stage {stage!r}; starting from the built conformer"
            return ck
        ck.status, ck.stage, ck.geometry = status, stage, geom
        ck.steps = list(rec.get("steps") or [])
        ck.restarts = list(rec.get("restarts") or [])
        ck.note = (f"{path}: geometry optimization already converged ({len(ck.steps)} steps); not repeated"
                   if status == "optimized" else
                   f"{path}: continuing after step {len(ck.steps)} in stage '{STAGES[stage]['name']}'")
        return ck

    @property
    def resumed(self):
        return self.status in ("optimizing", "optimized")

    def save(self):
        if not self.path:
            return
        rec = {"schema": SCHEMA, "identity": self.identity, "status": self.status, "stage": self.stage,
               "stage_name": STAGES[self.stage]["name"], "n_steps": len(self.steps),
               "geometry_angstrom": self.geometry, "restarts": self.restarts, "steps": self.steps,
               "code_commit": os.environ.get("ADEPT_CODE_COMMIT", ""),
               "written": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
        tmp = f"{self.path}.tmp"
        with open(tmp, "w") as fh:
            json.dump(rec, fh, indent=1)
            fh.write("\n")
        os.replace(tmp, self.path)

    def summary(self):
        """What the charge file records about the optimization."""
        return {"opt_coordinates": STAGES[self.stage]["name"], "opt_steps": len(self.steps),
                "opt_stage_changes": [r for r in self.restarts if "to" in r],
                "opt_resumes": sum(1 for r in self.restarts if "resumed" in r)}


# ---------------------------------------------------------------------------------------------
# the optimization
# ---------------------------------------------------------------------------------------------
def _max_displacement(before, after):
    return max(math.sqrt(sum((a - b) ** 2 for a, b in zip(ra, rb))) for ra, rb in zip(after, before))


def optimize_geometry(backend, ck, log=print, clock=time.time, started=None):
    """Optimize the molecule held by `backend`, recording every step in the checkpoint `ck`.

    Returns normally only when optking reports convergence (ck.status == "optimized"). Raises
    FitError when no stage converges, and SystemExit(85) when a self-checkpoint exit is due.
    `backend` does the chemistry (Psi4Backend below; the tests use a stand-in):
        backend.gradient()          -> (energy in hartree, gradient as rows of [gx, gy, gz] in hartree/bohr)
        backend.geometry()          -> rows of [x, y, z] in Angstrom
        backend.new_optimizer(params)
        backend.step(energy, gradient) -> "CONVERGED", "UNFINISHED", "ALGERROR" or "FAILED"
        backend.finish()            (after convergence) / backend.abandon() (stage given up)
        backend.close()             (when the optimization ends without convergence)
    """
    started = clock() if started is None else started
    limit = max_steps()
    budget = budget_seconds()
    if ck.status == "optimized":
        return ck
    if ck.status == "optimizing":
        ck.restarts.append({"at_step": len(ck.steps), "resumed": STAGES[ck.stage]["name"]})
    ck.status = "optimizing"

    while True:
        stage = STAGES[ck.stage]
        params = {"geom_maxiter": STAGE_MAX_STEPS}
        params.update(stage["params"])
        backend.new_optimizer(params)
        log(f"[fit] geometry optimization, stage '{stage['name']}' ({params}), from step {len(ck.steps) + 1}")
        stage_steps = []
        reason = ""
        while True:
            if len(ck.steps) >= limit:
                reason = f"step limit of {limit} reached"
                break
            if len(stage_steps) >= STAGE_MAX_STEPS:
                reason = f"no convergence in {STAGE_MAX_STEPS} steps of this stage"
                break
            energy, grad = backend.gradient()
            before = backend.geometry()
            status = backend.step(energy, grad)
            after = backend.geometry()
            flat = [abs(v) for row in grad for v in row]
            rec = {"n": len(ck.steps) + 1, "stage": stage["name"], "E": float(energy),
                   "max_force": max(flat), "rms_force": math.sqrt(sum(v * v for v in flat) / len(flat)),
                   "max_disp": _max_displacement(before, after), "status": status,
                   "t": round(clock() - started, 1)}
            ck.steps.append(rec)
            stage_steps.append(rec)
            ck.geometry = [[float(v) for v in row] for row in after]
            log(f"[fit] step {rec['n']:3d} {stage['name']:9s} E = {rec['E']:.8f}  max force = {rec['max_force']:.2e}"
                f"  max step = {rec['max_disp']:.2e} A  {status}")
            if status == "CONVERGED":
                backend.finish()
                ck.geometry = [[float(v) for v in row] for row in backend.geometry()]
                ck.status = "optimized"
                ck.save()
                log(f"[fit] geometry optimization converged in stage '{stage['name']}' after {len(ck.steps)} steps in all")
                return ck
            if status == "FAILED":
                reason = "the optimizer reported an unrecoverable error"
            else:
                reason = stall_reason(stage_steps)
            ck.save()
            if reason:
                break
            if exit85_mode() and clock() - started >= budget:
                log(f"[fit] {clock() - started:.0f} s of fit time (limit {budget:.0f} s): geometry saved after step {len(ck.steps)}; "
                    f"exit {EXIT_CHECKPOINT} for an HTCondor checkpoint and restart")
                sys.stdout.flush()
                raise SystemExit(EXIT_CHECKPOINT)

        backend.abandon()
        if len(ck.steps) >= limit or ck.stage + 1 >= len(STAGES):
            ck.status = "failed"
            ck.save()
            tried = ", ".join(s["name"] for s in STAGES[:ck.stage + 1])
            raise FitError(f"Could not converge geometry optimization: {reason} in stage '{stage['name']}' "
                           f"after {len(ck.steps)} steps in all (stages tried: {tried}). "
                           f"The last geometry is in {ck.path or 'memory only'}.")
        nxt = STAGES[ck.stage + 1]["name"]
        log(f"[fit] stage '{stage['name']}' given up at step {len(ck.steps)}: {reason}. Restarting from the current geometry in stage '{nxt}'.")
        ck.restarts.append({"at_step": len(ck.steps), "from": stage["name"], "to": nxt, "reason": reason})
        ck.stage += 1
        ck.save()


class Psi4Backend:
    """The optking sequence of psi4.driver.optimize (Psi4 1.11), one step per call."""

    def __init__(self, psi4, molecule, level):
        import optking
        self.psi4 = psi4
        self.optking = optking
        self.mol = molecule
        self.level = level
        self.helper = None
        self.have_orbitals = False
        self._guess_stash = psi4.driver.p4util.OptionsState(['SCF', 'GUESS'])

    def new_optimizer(self, params):
        self.mol.update_geometry()
        self.helper = self.optking.opt_helper.CustomHelper(self.mol, params=dict(params), dtype=2)

    def geometry(self):
        return (self.mol.geometry().np * BOHR_TO_ANGSTROM).tolist()

    def gradient(self):
        core = self.psi4.core
        if self.have_orbitals and not core.get_option('SCF', 'GUESS_PERSIST'):
            core.set_local_option('SCF', 'GUESS', 'READ')      # as psi4.optimize does from its second step on
        grad, _wfn = self.psi4.gradient(self.level, return_wfn=True, molecule=self.mol)
        self.have_orbitals = True
        return core.variable('CURRENT ENERGY'), grad.np.tolist()

    def step(self, energy, gradient):
        import numpy as np
        core = self.psi4.core
        helper = self.helper
        helper.E = energy
        helper.gX = np.array(gradient)
        helper.molsys.geom = self.mol.geometry().np
        core.print_out(helper.pre_step_str())
        helper.compute()
        try:
            helper.take_step()
        except self.optking.exceptions.AlgError:
            return "ALGERROR"          # psi4.optimize goes to the next iteration at the same geometry
        core.print_out(helper.post_step_str())
        self.mol.set_geometry(core.Matrix.from_array(helper.molsys.geom))
        self.mol.update_geometry()
        status = helper.status(psi4=True)
        if status == "CONVERGED":
            return "CONVERGED"
        if status == "FAILED":
            return "FAILED"
        return "UNFINISHED"

    def finish(self):
        core = self.psi4.core
        _energy, final_geom = self.helper.summarize_result()
        self.mol.set_geometry(core.Matrix.from_array(final_geom))
        self.mol.update_geometry()
        print('Optimizer: Optimization complete!')
        core.print_out('\n    Final optimized geometry and variables:\n')
        self.mol.print_in_input_format()
        core.clean()                    # as psi4.optimize does: the charge fit starts from clean scratch files
        self.helper.close()
        self.helper = None
        self.close()

    def close(self):
        """Give the SCF guess option back (the gradients after the first one read the last orbitals)."""
        self._guess_stash.restore()

    def abandon(self):
        if self.helper is not None:
            try:
                self.helper.close()
            except Exception:           # a helper that failed inside optking may not close cleanly
                pass
            self.helper = None
