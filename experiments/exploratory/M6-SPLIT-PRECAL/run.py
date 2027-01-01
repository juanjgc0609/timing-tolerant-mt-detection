"""M6-SPLIT-PRECAL (ARM-S-EGF card, "D4-D6", D6; rule 44): the pre-calibrated S splitting of M6-SPLIT3 run again
with the fixes found after it, on the same scenes (seeds of M6-SPLIT3, spent: descriptive, paired with its
registered result). Simulation only.

Arms:
  fixfixed  : M6-SPLIT3's "fixed" arm with the splitting estimator fixed (joint_ts: EST/EST2 joint S-time search
              and re-acquisition, ``estimate_iso_split``), the one-event start fix (free_atom_start, 23 Nov audit)
              and the exact-delay generator (M6-SPLIT2c ``gen_fix``).
  fixoracle : the same, with the TRUE splitting held fixed (``fixed_split``): separates estimator error from design.
  fixfixed0 : negative control (review addendum 24): as fixfixed on data WITHOUT splitting; its control scenes split
              must stay at arm i's level (registered 1/200), since an estimated splitting of ~0 should change nothing.
Reference: M6-SPLIT3's registered arms i (1/200, pooled 0.906, AUC 0.962) and fixed (57/200, 0.806, 0.873).

    ARMS=fixfixed,fixoracle python run.py [NCTRL] [NPAIR] [PROCS] >> run_out.txt
"""
import importlib.util
import os
import sys
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
HERE = Path(__file__).resolve().parent
_argv = list(sys.argv)
os.environ.setdefault("ARMS", "fixfixed0,fixfixed,fixoracle")
spec = importlib.util.spec_from_file_location("s3", HERE.parent / "M6-SPLIT3" / "run.py")
S3 = importlib.util.module_from_spec(spec)
sys.modules["s3"] = S3
spec.loader.exec_module(S3)
spec2 = importlib.util.spec_from_file_location("gen_fix", HERE.parent / "M6-SPLIT2c" / "gen_fix.py")
GF = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(GF)
GF.install(S3)

import numpy as np  # noqa: E402

for a in ("fixfixed", "fixoracle", "fixed", "fixfixed0"):
    S3.SPLIT_ARM[a] = a != "fixfixed0"
    S3.MISMATCH[a] = True
_scene0, _loops0 = S3.scene, S3.loops


def scene(key, kind, arm, dtau=None):
    if arm == "fixfixed0":             # negative control (review addendum 24): data WITHOUT splitting (scenes and
        keep = S3.SPLIT_ARM["fixed"]   # isolated windows), model with the splitting estimated from them, held fixed
        S3.SPLIT_ARM["fixed"] = False
        try:
            return _scene0(key, kind, "fixed", dtau)
        finally:
            S3.SPLIT_ARM["fixed"] = keep
    return _scene0(key, kind, "fixed" if arm == "fixfixed" else arm, dtau)


def loops(arm, Y, q, thr, iso):
    if arm in ("fixfixed", "fixfixed0"):
        return S3.m6split.adcg_loop(S3.R.E, Y, q, S3.R.KMAX, S3.R.LAG, thr=thr, near_km=S3.R.NEAR_KM, mode="fixed",
                                    iso_windows=iso, joint_ts=True, free_atom_start=True)
    if arm == "fixoracle":
        fs = (np.asarray(S3.SPLIT["phi"], float).copy(), np.asarray(S3.SPLIT["dt"], float) / S3.K.dt)
        return S3.m6split.adcg_loop(S3.R.E, Y, q, S3.R.KMAX, S3.R.LAG, thr=thr, near_km=S3.R.NEAR_KM, mode="fixed",
                                    fixed_split=fs, free_atom_start=True)
    return _loops0(arm, Y, q, thr, iso)


S3.scene, S3.loops = scene, loops

CKPT = Path(__file__).resolve().parent / "ckpt"        # checkpoint per scene (container cuts of 26-27 Dec): a
_job_ctrl0, _job_pair0 = S3.job_ctrl, S3.job_pair     # resumed run reuses finished scenes and repeats none


def _cached(fn, tag, args):
    import pickle
    CKPT.mkdir(exist_ok=True)
    f = CKPT / ("_".join(str(a) for a in (tag,) + tuple(args)) + ".pkl")
    if f.exists():
        return pickle.loads(f.read_bytes())
    r = fn(args)
    tmp = f.with_suffix(".tmp")
    tmp.write_bytes(pickle.dumps(r))
    tmp.replace(f)
    return r


def job_ctrl_ck(args):
    return _cached(_job_ctrl0, "ctrl", args)


def job_pair_ck(args):
    return _cached(_job_pair0, "pair", args)


S3.job_ctrl, S3.job_pair = job_ctrl_ck, job_pair_ck
S3.ARMS = tuple(os.environ["ARMS"].split(","))
if len(_argv) > 1:
    S3.NCTRL = int(_argv[1])
if len(_argv) > 2:
    S3.NPAIR = int(_argv[2])
if len(_argv) > 3:
    S3.PROCS = int(_argv[3])

if __name__ == "__main__":
    print(f"checkpoint: {len(list(CKPT.glob('*.pkl'))) if CKPT.exists() else 0} scenes reused from ckpt/ "
          "(delete ckpt/ whenever the computing code changes)", flush=True)
    S3.main()
