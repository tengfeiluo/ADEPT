#!/usr/bin/env python3
"""Tests of the checkpointed geometry optimization before the charge fit
(1.AmorphousGeneration/apg_fit.py). The chemistry is a stand-in (FakeBackend), so no Psi4 is
needed; the stall rules are also run on the step histories of the two real fits that failed on
December 6, 2026 (tests/data/fit_failures_2026-12-06.json).
Run:  python tests/test_fit_checkpoint.py     (a second)"""
import json
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "1.AmorphousGeneration"))
import apg_fit as F  # noqa: E402

FAILS = []
ENV_KEYS = ("ADEPT_FIT_CKPT_SEC", "ADEPT_FIT_MAX_STEPS", "ADEPT_FIT_RESTART", "ADEPT_CHECKPOINT_MODE")


def check(name, cond, info=""):
    if not cond:
        FAILS.append(name)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {'' if cond else info}")


def env(**kw):
    for k in ENV_KEYS:
        os.environ.pop(k, None)
    for k, v in kw.items():
        os.environ[k] = str(v)


class FakeBackend:
    """A molecule of three atoms on a line whose "energy" is a script per stage.

    behavior[stage name] is one of
        ("converge", n)   n steps that each lower the energy and move the atoms, then CONVERGED
        ("algerror",)     two moving steps, then a coordinate error at every step (polysulfone)
        ("creep",)        every step moves by 5e-4 Angstrom and gains 2e-6 hartree (polyetherimide)
        ("slow",)         every step moves by 0.01 Angstrom but gains only 1e-6 hartree
        ("never",)        every step moves and gains 1e-3 hartree, never converges
        ("failed",)       the optimizer reports FAILED at the second step
    """

    def __init__(self, behavior, geometry=None):
        self.behavior = behavior
        self.x = [list(r) for r in (geometry or [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]])]
        self.E = -100.0
        self.stage = None
        self.k = 0
        self.gradients = 0
        self.optimizers = []
        self.finished = self.closed = self.abandoned = 0

    def new_optimizer(self, params):
        self.optimizers.append(dict(params))
        self.stage = params.get("opt_coordinates", "internal")
        self.k = 0

    def geometry(self):
        return [list(r) for r in self.x]

    def gradient(self):
        self.gradients += 1
        return self.E, [[1e-2, 0.0, 0.0], [0.0, -2e-2, 0.0], [0.0, 0.0, 5e-3]]

    def _move(self, d, gain):
        self.x[1][0] += d
        self.E -= gain

    def step(self, energy, gradient):
        self.k += 1
        kind = self.behavior[self.stage]
        if kind[0] == "converge":
            self._move(0.05, 1e-3)
            return "CONVERGED" if self.k >= kind[1] else "UNFINISHED"
        if kind[0] == "algerror":
            if self.k <= 2:
                self._move(0.3, 1e-2)
                return "UNFINISHED"
            return "ALGERROR"
        if kind[0] == "creep":
            self._move(5e-4, 2e-6)
            return "UNFINISHED"
        if kind[0] == "slow":
            self._move(1e-2, 1e-6)
            return "UNFINISHED"
        if kind[0] == "never":
            self._move(1e-2, 1e-3)
            return "UNFINISHED"
        if kind[0] == "failed":
            self._move(1e-2, 1e-3)
            return "FAILED" if self.k >= 2 else "UNFINISHED"
        raise AssertionError(kind)

    def finish(self):
        self.finished += 1

    def close(self):
        self.closed += 1

    def abandon(self):
        self.abandoned += 1


IDENT = F.FitCheckpoint.make_identity(" *CC* ", ["C", "C", "H"], "wB97M-D3BJ", "6-31G(d,p)")


def quiet(_text):
    pass


def stall_rule_tests():
    def recs(e, d, status="UNFINISHED"):
        return [{"E": ei, "max_disp": di, "status": status} for ei, di in zip(e, d)]

    check("stall: no steps -> go on", F.stall_reason([]) == "")
    good = recs([-1.0 - 1e-3 * i for i in range(40)], [0.05] * 40)
    check("stall: steps that move and gain 1e-3 hartree each -> go on", F.stall_reason(good) == "")
    one = good + [{"E": -2.0, "max_disp": 0.0, "status": "ALGERROR"}]
    check("stall: one coordinate error -> go on", F.stall_reason(one) == "")
    two = one + [{"E": -2.0, "max_disp": 0.0, "status": "ALGERROR"}]
    check("stall: two coordinate errors in a row -> stop the stage", "coordinate errors in a row" in F.stall_reason(two))
    apart = one + good[:3] + [{"E": -2.0, "max_disp": 0.0, "status": "ALGERROR"}]
    check("stall: two coordinate errors that are not in a row -> go on", F.stall_reason(apart) == "")
    frozen2 = good[:5] + recs([-2.0, -2.0], [0.0, 0.0])
    check("stall: 2 steps that left the geometry unchanged -> go on", F.stall_reason(frozen2) == "")
    frozen3 = good[:5] + recs([-2.0] * 3, [0.0, 7.85e-17, 0.0])
    check("stall: 3 steps in a row that left the geometry unchanged -> stop the stage", "left the geometry unchanged" in F.stall_reason(frozen3))
    moved = good[:5] + recs([-2.0] * 3, [0.0, 2e-8, 0.0])
    check("stall: a step of 2e-8 Angstrom between two frozen ones -> go on", F.stall_reason(moved) == "")
    small7 = good[:5] + recs([-2.0 - 1e-3 * i for i in range(7)], [5e-4] * 7)
    check("stall: 7 small steps -> go on", F.stall_reason(small7) == "")
    small8 = good[:5] + recs([-2.0 - 1e-3 * i for i in range(8)], [5e-4] * 8)
    check("stall: 8 small steps in a row -> stop the stage", "moved no atom" in F.stall_reason(small8))
    edge = good[:5] + recs([-2.0 - 1e-3 * i for i in range(8)], [5e-4] * 7 + [1.0e-3])
    check("stall: a step of exactly 1e-3 Angstrom is not small", F.stall_reason(edge) == "")
    flat20 = recs([-1.0 - 4e-6 * i for i in range(20)], [0.01] * 20)
    check("stall: flat energy, only 20 steps (no full window yet) -> go on", F.stall_reason(flat20) == "")
    flat21 = recs([-1.0 - 4e-6 * i for i in range(21)], [0.01] * 21)
    check("stall: 8e-5 hartree gained over 20 steps -> stop the stage", "energy lowered by only" in F.stall_reason(flat21))
    gain21 = recs([-1.0 - 6e-6 * i for i in range(21)], [0.01] * 21)
    check("stall: 1.2e-4 hartree gained over 20 steps -> go on", F.stall_reason(gain21) == "")
    rising = recs([-1.0 + 1e-5 * i for i in range(21)], [0.01] * 21)
    check("stall: energy going up over 20 steps -> stop the stage", "energy lowered by only" in F.stall_reason(rising))

    # the two fits that failed on OSPool: when would each rule have stopped them?
    fx = json.load(open(ROOT / "tests" / "data" / "fit_failures_2026-12-06.json"))
    first = {}
    e, d = fx["PSF"]["E"], fx["PSF"]["max_disp"] + [0.0]
    n_frozen = next(n for n in range(1, 201) if F.stall_reason([{"E": ei, "max_disp": di, "status": "UNFINISHED"} for ei, di in zip(e[:n], d[:n])]))
    why_frozen = F.stall_reason([{"E": ei, "max_disp": di, "status": "UNFINISHED"} for ei, di in zip(e[:n_frozen], d[:n_frozen])])
    check("polysulfone history as optking 0.5.0 reports it (unfinished steps, no error): stopped at step 8 by the frozen-geometry rule",
          n_frozen == 8 and "left the geometry unchanged" in why_frozen, f"{n_frozen} {why_frozen}")
    for name in ("PSF", "PEI"):
        e, d = fx[name]["E"], fx[name]["max_disp"] + [0.0]
        check(f"fixture {name}: 200 energies and 199 displacements", len(fx[name]["E"]) == 200 and len(fx[name]["max_disp"]) == 199)
        for n in range(1, 201):
            status = ["ALGERROR" if (name == "PSF" and di == 0.0) else "UNFINISHED" for di in d[:n]]
            steps = [{"E": ei, "max_disp": di, "status": si} for ei, di, si in zip(e[:n], d[:n], status)]
            why = F.stall_reason(steps)
            if why:
                first[name] = (n, why)
                break
    check("polysulfone history with the error passed on to the caller (other optking versions): stopped at step 7 by the coordinate-error rule",
          first.get("PSF", (0, ""))[0] == 7 and "coordinate errors" in first["PSF"][1], str(first.get("PSF")))
    check("polyetherimide history (creeping from step 10): stopped at step 17 by the small-step rule",
          first.get("PEI", (0, ""))[0] == 17 and "moved no atom" in first["PEI"][1], str(first.get("PEI")))
    # without the displacement rule the energy rule alone still stops polyetherimide
    e = fx["PEI"]["E"]
    n_energy = next(n for n in range(1, 201) if F.stall_reason([{"E": ei, "max_disp": 1.0, "status": "UNFINISHED"} for ei in e[:n]]))
    check("polyetherimide history: the energy rule alone stops it by step 45 (200 steps were run)", n_energy <= 45, str(n_energy))


def optimization_tests(tmp):
    env()
    # --- a fit that converges in the first stage: one optimizer, no restart, checkpoint says optimized
    p = tmp / "A_fit_checkpoint.json"
    ck = F.FitCheckpoint.open(p, IDENT)
    b = FakeBackend({"internal": ("converge", 6)})
    F.optimize_geometry(b, ck, log=quiet)
    rec = json.load(open(p))
    check("normal fit: converged, 6 steps, 6 gradients, one optimizer", ck.status == "optimized" and len(ck.steps) == 6 and b.gradients == 6 and len(b.optimizers) == 1)
    check("normal fit: first stage uses the optking defaults (only geom_maxiter set)", b.optimizers[0] == {"geom_maxiter": 200})
    check("normal fit: finish() called once, nothing abandoned", b.finished == 1 and b.abandoned == 0)
    check("normal fit: file says optimized, stage internal, holds the final geometry",
          rec["status"] == "optimized" and rec["stage_name"] == "internal" and rec["geometry_angstrom"] == b.geometry() and rec["n_steps"] == 6)
    check("normal fit: no temporary file left", not Path(str(p) + ".tmp").exists())
    check("normal fit: summary for the charge file", ck.summary() == {"opt_coordinates": "internal", "opt_steps": 6, "opt_stage_changes": [], "opt_resumes": 0})
    check("step record: number, stage, energy, forces, displacement, status",
          ck.steps[0]["n"] == 1 and ck.steps[0]["stage"] == "internal" and abs(ck.steps[0]["max_force"] - 2e-2) < 1e-15
          and abs(ck.steps[0]["max_disp"] - 0.05) < 1e-12 and ck.steps[-1]["status"] == "CONVERGED")

    # --- an optimized checkpoint is not optimized again
    ck2 = F.FitCheckpoint.open(p, IDENT)
    b2 = FakeBackend({"internal": ("never",)})
    F.optimize_geometry(b2, ck2, log=quiet)
    check("optimized checkpoint: reopened as optimized with the saved geometry", ck2.status == "optimized" and ck2.geometry == rec["geometry_angstrom"] and "already converged" in ck2.note)
    check("optimized checkpoint: no gradient is computed", b2.gradients == 0 and len(b2.optimizers) == 0)

    # --- polysulfone-like: coordinate errors in stage 1, converges in stage 2
    p = tmp / "B_fit_checkpoint.json"
    ck = F.FitCheckpoint.open(p, IDENT)
    b = FakeBackend({"internal": ("algerror",), "both": ("converge", 5)})
    F.optimize_geometry(b, ck, log=quiet)
    check("coordinate errors: stage 1 given up after 4 steps (2 good, 2 errors), converged in 'both' after 9 in all",
          ck.status == "optimized" and len(ck.steps) == 9 and [s["stage"] for s in ck.steps] == ["internal"] * 4 + ["both"] * 5)
    check("coordinate errors: second optimizer asked for opt_coordinates both", b.optimizers[1] == {"geom_maxiter": 200, "opt_coordinates": "both"})
    check("coordinate errors: the stage change is recorded with its reason",
          len(ck.restarts) == 1 and ck.restarts[0]["from"] == "internal" and ck.restarts[0]["to"] == "both" and ck.restarts[0]["at_step"] == 4 and "coordinate errors" in ck.restarts[0]["reason"])
    check("coordinate errors: summary names the coordinates that converged", ck.summary()["opt_coordinates"] == "both" and len(ck.summary()["opt_stage_changes"]) == 1)
    check("coordinate errors: the abandoned optimizer was closed", b.abandoned == 1 and b.finished == 1)

    # --- polyetherimide-like: creeping in stages 1 and 2, converges in Cartesians
    ck = F.FitCheckpoint.open(tmp / "C_fit_checkpoint.json", IDENT)
    b = FakeBackend({"internal": ("creep",), "both": ("creep",), "cartesian": ("converge", 3)})
    F.optimize_geometry(b, ck, log=quiet)
    check("creeping: 8 steps in each of two stages, then converged in 'cartesian' (19 steps)",
          ck.status == "optimized" and len(ck.steps) == 19 and [r["to"] for r in ck.restarts] == ["both", "cartesian"])
    check("creeping: third optimizer asked for opt_coordinates cartesian", b.optimizers[2] == {"geom_maxiter": 200, "opt_coordinates": "cartesian"})

    # --- slow energy: the energy rule ends a stage after 21 steps
    ck = F.FitCheckpoint.open(tmp / "D_fit_checkpoint.json", IDENT)
    b = FakeBackend({"internal": ("slow",), "both": ("converge", 2)})
    F.optimize_geometry(b, ck, log=quiet)
    check("slow energy: stage 1 given up at step 21 by the energy rule", ck.restarts[0]["at_step"] == 21 and "energy lowered" in ck.restarts[0]["reason"] and ck.status == "optimized")

    # --- nothing converges: the fit fails, as before, and says where the geometry is
    p = tmp / "E_fit_checkpoint.json"
    ck = F.FitCheckpoint.open(p, IDENT)
    b = FakeBackend({"internal": ("algerror",), "both": ("creep",), "cartesian": ("creep",)})
    msg = ""
    try:
        F.optimize_geometry(b, ck, log=quiet)
    except F.FitError as exc:
        msg = str(exc)
    check("no stage converges: FitError that names the stages tried and the file",
          "Could not converge geometry optimization" in msg and "internal, both, cartesian" in msg and str(p) in msg, msg)
    check("no stage converges: checkpoint says failed", json.load(open(p))["status"] == "failed" and ck.status == "failed")
    ck3 = F.FitCheckpoint.open(p, IDENT)
    check("failed checkpoint: the next build starts from the built conformer", ck3.status == "new" and not ck3.resumed and "failed in every stage" in ck3.note)

    # --- an unrecoverable optimizer error ends the stage, too
    ck = F.FitCheckpoint.open(tmp / "F_fit_checkpoint.json", IDENT)
    b = FakeBackend({"internal": ("failed",), "both": ("converge", 2)})
    F.optimize_geometry(b, ck, log=quiet)
    check("optimizer reports FAILED: next stage is tried", ck.status == "optimized" and "unrecoverable" in ck.restarts[0]["reason"] and len(ck.steps) == 4)

    # --- step limits
    env(ADEPT_FIT_MAX_STEPS=30)
    ck = F.FitCheckpoint.open(tmp / "G_fit_checkpoint.json", IDENT)
    b = FakeBackend({"internal": ("never",)})
    msg = ""
    try:
        F.optimize_geometry(b, ck, log=quiet)
    except F.FitError as exc:
        msg = str(exc)
    check("ADEPT_FIT_MAX_STEPS=30: fails after exactly 30 gradients", b.gradients == 30 and "step limit of 30" in msg, msg)
    env()
    ck = F.FitCheckpoint.open(tmp / "H_fit_checkpoint.json", IDENT)
    b = FakeBackend({"internal": ("never",), "both": ("never",)})
    msg = ""
    try:
        F.optimize_geometry(b, ck, log=quiet)
    except F.FitError as exc:
        msg = str(exc)
    check("default limits: 200 steps per stage, 400 in all", b.gradients == 400 and [r["at_step"] for r in ck.restarts] == [200] and "step limit of 400" in msg, msg)


def restart_tests(tmp):
    # --- self-checkpoint exit under exit85, then a second start that continues
    env(ADEPT_CHECKPOINT_MODE="exit85", ADEPT_FIT_CKPT_SEC=100)
    p = tmp / "R_fit_checkpoint.json"
    ck = F.FitCheckpoint.open(p, IDENT)
    b = FakeBackend({"internal": ("converge", 10)})
    t = [0.0]

    def clock():
        t[0] += 30.0          # every look at the clock is 30 s later
        return t[0]

    code = None
    try:
        F.optimize_geometry(b, ck, log=quiet, clock=clock)
    except SystemExit as exc:
        code = exc.code
    done = len(ck.steps)
    rec = json.load(open(p))
    check("exit85: the build exits with code 85 when the fit time is used up", code == 85 and 0 < done < 10, f"code {code}, steps {done}")
    check("exit85: the checkpoint on disk is complete to the last step", rec["status"] == "optimizing" and rec["n_steps"] == done and rec["geometry_angstrom"] == b.geometry())
    check("exit85: SystemExit is not an Exception (the builder's 'except Exception' lets it through)", not issubclass(SystemExit, Exception))

    env(ADEPT_CHECKPOINT_MODE="exit85", ADEPT_FIT_CKPT_SEC=1e9)
    ck2 = F.FitCheckpoint.open(p, IDENT)
    check("second start: checkpoint accepted, geometry of the last step", ck2.resumed and ck2.status == "optimizing" and ck2.geometry == rec["geometry_angstrom"] and "continuing after step" in ck2.note)
    b2 = FakeBackend({"internal": ("converge", 4)}, geometry=ck2.geometry)
    F.optimize_geometry(b2, ck2, log=quiet)
    check("second start: goes on from the saved step count and converges", ck2.status == "optimized" and len(ck2.steps) == done + 4 and ck2.steps[done]["n"] == done + 1)
    check("second start: the resume is recorded", ck2.summary()["opt_resumes"] == 1 and {"at_step": done, "resumed": "internal"} in ck2.restarts)

    # --- the mode matters: without exit85 the fit never exits by itself
    env(ADEPT_FIT_CKPT_SEC=0)
    ck = F.FitCheckpoint.open(tmp / "S_fit_checkpoint.json", IDENT)
    b = FakeBackend({"internal": ("converge", 5)})
    F.optimize_geometry(b, ck, log=quiet)
    check("ADEPT_CHECKPOINT_MODE unset: no exit even with a zero time limit", ck.status == "optimized" and len(ck.steps) == 5)
    env(ADEPT_CHECKPOINT_MODE="exit85", ADEPT_FIT_CKPT_SEC=0)
    ck = F.FitCheckpoint.open(tmp / "T_fit_checkpoint.json", IDENT)
    b = FakeBackend({"internal": ("converge", 1)})
    F.optimize_geometry(b, ck, log=quiet)
    check("exit85 with a zero limit: a fit that converges at this step finishes, it does not exit", ck.status == "optimized")

    # --- a resume inside a later stage stays in that stage
    env()
    p = tmp / "U_fit_checkpoint.json"
    ck = F.FitCheckpoint.open(p, IDENT)
    b = FakeBackend({"internal": ("algerror",), "both": ("never",)})
    env(ADEPT_FIT_MAX_STEPS=10)
    try:
        F.optimize_geometry(b, ck, log=quiet)
    except F.FitError:
        pass
    rec = json.load(open(p))
    rec["status"] = "optimizing"                         # as if the job had been evicted in stage 'both'
    json.dump(rec, open(p, "w"))
    env()
    ck2 = F.FitCheckpoint.open(p, IDENT)
    b2 = FakeBackend({"both": ("converge", 2)}, geometry=ck2.geometry)
    F.optimize_geometry(b2, ck2, log=quiet)
    check("resume in stage 'both': the first optimizer after the restart uses 'both' again",
          b2.optimizers[0].get("opt_coordinates") == "both" and ck2.status == "optimized")

    # --- checkpoints that must not be used
    good = json.load(open(tmp / "R_fit_checkpoint.json"))

    def opened(change, identity=IDENT):
        q = tmp / "X_fit_checkpoint.json"
        rec = json.loads(json.dumps(good))
        change(rec)
        json.dump(rec, open(q, "w"))
        return F.FitCheckpoint.open(q, identity)

    other = F.FitCheckpoint.make_identity("*CC(C)*", ["C", "C", "H"], "wB97M-D3BJ", "6-31G(d,p)")
    c = opened(lambda r: None, other)
    check("other SMILES: checkpoint refused, and the note says which field differs", c.status == "new" and "smiles" in c.note)
    c = opened(lambda r: None, F.FitCheckpoint.make_identity("*CC*", ["C", "O", "H"], "wB97M-D3BJ", "6-31G(d,p)"))
    check("other elements: refused", c.status == "new" and "elements" in c.note)
    c = opened(lambda r: None, F.FitCheckpoint.make_identity("*CC*", ["C", "C", "H"], "b3lyp", "6-31G(d,p)"))
    check("other optimization method: refused", c.status == "new" and "opt_method" in c.note)
    c = opened(lambda r: r.update(schema="adept2-fit-checkpoint-0"))
    check("other schema: refused", c.status == "new" and "schema" in c.note)
    c = opened(lambda r: r.update(geometry_angstrom=r["geometry_angstrom"][:2]))
    check("geometry with a missing atom: refused", c.status == "new" and "no usable geometry" in c.note)
    c = opened(lambda r: r["geometry_angstrom"][0].__setitem__(0, float("nan")))
    check("geometry with NaN: refused", c.status == "new" and "no usable geometry" in c.note)
    c = opened(lambda r: r.update(stage=7))
    check("stage out of range: refused", c.status == "new" and "stage" in c.note)
    (tmp / "Y_fit_checkpoint.json").write_text("{ not json")
    c = F.FitCheckpoint.open(tmp / "Y_fit_checkpoint.json", IDENT)
    check("unreadable file: refused, no exception", c.status == "new" and "unreadable" in c.note)
    env(ADEPT_FIT_RESTART=0)
    c = F.FitCheckpoint.open(tmp / "R_fit_checkpoint.json", IDENT)
    check("ADEPT_FIT_RESTART=0: a good checkpoint is ignored", c.status == "new" and "ignored" in c.note)
    env()
    c = F.FitCheckpoint.open(tmp / "none_fit_checkpoint.json", IDENT)
    check("no file: a new checkpoint, no note", c.status == "new" and c.note == "")
    c = F.FitCheckpoint.open(None, IDENT)
    b = FakeBackend({"internal": ("converge", 2)})
    F.optimize_geometry(b, c, log=quiet)
    check("no checkpoint path: the optimization still runs and nothing is written", c.status == "optimized" and not list(tmp.glob("None*")))
    check("identity: SMILES stripped, method and basis in lower case", IDENT["smiles"] == "*CC*" and IDENT["opt_method"] == "wb97m-d3bj" and IDENT["opt_basis"] == "6-31g(d,p)")

    # --- settings
    env(ADEPT_FIT_CKPT_SEC="abc")
    try:
        F.budget_seconds()
        bad = False
    except ValueError as exc:
        bad = "not a number" in str(exc)
    check("ADEPT_FIT_CKPT_SEC=abc is an error, not a silent default", bad)
    env(ADEPT_FIT_MAX_STEPS=-5)
    try:
        F.max_steps()
        bad = False
    except ValueError as exc:
        bad = "must not be negative" in str(exc)
    check("ADEPT_FIT_MAX_STEPS=-5 is an error", bad)
    env()
    check("defaults: 4 hours between checkpoint exits, 400 steps, restart allowed, exit85 off",
          F.budget_seconds() == 14400 and F.max_steps() == 400 and F.restart_allowed() and not F.exit85_mode())
    check("file name", F.file_name("P1R2") == "P1R2_fit_checkpoint.json")


def builder_text_tests():
    """The builder must call the checkpointed optimizer and no longer psi4.optimize."""
    src = (ROOT / "1.AmorphousGeneration" / "APG_qm.py").read_text()
    check("APG_qm.py: psi4.optimize is no longer called", "psi4.optimize(" not in src)
    check("APG_qm.py: the optimization goes through apg_fit.optimize_geometry", "apg_fit.optimize_geometry(backend, fit_ck" in src)
    check("APG_qm.py: the fit is given the checkpoint file of its PID and the SMILES text",
          'checkpoint=apg_fit.file_name(pid or "monomer"), smiles=smiles_text' in src)
    check("APG_qm.py: the charge file records how the geometry was optimized", "**getattr(s, '_fit_summary', {})" in src)


def main():
    saved = {k: os.environ.get(k) for k in ENV_KEYS}
    try:
        stall_rule_tests()
        with tempfile.TemporaryDirectory() as tmp:
            optimization_tests(Path(tmp))
            restart_tests(Path(tmp))
        builder_text_tests()
    finally:
        for k, v in saved.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v
    print(f"\n{'ALL PASS' if not FAILS else 'FAILED: ' + '; '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
