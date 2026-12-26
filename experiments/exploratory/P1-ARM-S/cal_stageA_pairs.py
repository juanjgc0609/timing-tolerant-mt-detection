"""ARM-S-CAL stage A, descriptive follow-up (written after cal_stageA_out.txt was read): pair gain and hit of each
pair (split forced, thr = -inf), so the pair recall of a variant can be read at any threshold. Same exploration
scenes as cal_stageA.py. Not a selection rule; see cal_card.md.

    VARIANTS=A0,A2 python cal_stageA_pairs.py > cal_stageA_pairs_out.txt
"""
import dataclasses
import json
import multiprocessing as mp
import os

import numpy as np

import cal_stageA as SA
from ttmt.p1.arm_s import split_one
from ttmt.v2 import m6

C, RC = SA.C, SA.RC


def job(args):
    v, s, c, d = args
    srcs, Y, q = C._scene((s, int(100 * d), c), "pair", True, d, C.J.STRATA["near"])
    seed = ((np.asarray(srcs[0][0]) + np.asarray(srcs[1][0])) / 2, (srcs[0][1] + srcs[1][1]) / 2)
    r = split_one(C.E, Y, q, C.LAG, [seed], 0, dataclasses.replace(SA.cfg(v), thr=-np.inf))
    return d, (r["gain"] if r["gain"] is not None else -np.inf), bool(r["atoms"] and len(m6.hits_loctv(r["atoms"], srcs)) == 2)


if __name__ == "__main__":
    out = {}
    with mp.Pool(4) as pool:
        for v in os.environ.get("VARIANTS", "A0,A2").split(","):
            out[v] = pool.map(job, [(v, s, c, d) for d in RC.DTAUS for s in SA.SEEDS for c in range(SA.NPR)], chunksize=1)
    print(json.dumps(out))
