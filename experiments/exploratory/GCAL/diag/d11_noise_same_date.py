"""Card 18.1 (descriptive, declared before running): the primary ratio of confirm_ext with the noise reference taken
from the pre-origin windows [t-30, t-1] s of the same 550 events instead of the 4 July tune noise. Run from the
repository root with TTMT_WORK_ROOT, TTMT_DATA_ROOT and the confirm_ext --work folder as argv[1]."""
import importlib.util, json, sys, warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
warnings.filterwarnings("ignore")
sys.argv, WORK = ["x"], Path(sys.argv[1])
sys.path.insert(0, "experiments/exploratory/GCAL")
import run as G
from ttmt import datasets as DS
from ttmt.radiation import basis
N, R1 = G.n1(), G.ray1d()
res = json.load(open("experiments/exploratory/GCAL/confirm_ext.json"))
rows = res["rows"]; summ = res["summary"]
cfc, rfc = summ["cand_fc"], summ["ray_fc"]
S = {fc: G._kstate(fc, "C4t") for fc in sorted({cfc, rfc})}
rd, STA, model = S[cfc]["rd"], S[cfc]["STA"], S[cfc]["model"]
names = list(rd.man["stations"]); centre = DS.RIDGECREST.frame()
_s, sens = DS.RIDGECREST.stations(names, centre)
spec = importlib.util.spec_from_file_location("ri", "tools/data/ridgecrest_isolated.py")
RI = importlib.util.module_from_spec(spec); spec.loader.exec_module(RI)
ev = {e["scsn_id"]: e for e in G._tsv(G.D3 / "isolated_events.tsv")}
Vn = {fc: [] for fc in S}
for r in rows:
    te = r["t"]; a0 = te - 30.0
    d = datetime.fromtimestamp(te, timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)
    seg = np.zeros((len(names), 3, 2900))
    for i, s in enumerate(names):
        x = RI.load_station(WORK, d, s, a0, te - 1.0)
        if x is not None:
            seg[i] = x / sens[i][:, None]
    p16 = N.pre16(seg)
    for fc, st in S.items():
        Vn[fc].append(N.peak_vectors(st["mf"](p16) / st["sd"][:, None, None])[:, 32:-32])
Vn = {fc: np.concatenate(v, axis=1) for fc, v in Vn.items()}
rng = np.random.default_rng(20261230)
o_n = np.sort(rng.choice(Vn[cfc].shape[1] - 240, 10000, replace=False)).astype(float)
out = []
for r in rows:
    e = ev[r["scsn_id"]]
    X, Y = DS.RIDGECREST.to_xy(float(e["lat"]), float(e["lon"]), centre)
    x = np.array([float(X), float(Y), float(e["depth_km"])]); tt = G._tt(model, x, STA)
    Sc, Sr = S[cfc], S[rfc]
    Gv, ttv, _ = G._variant("C4t", Sc["cal_t"], Sc["cal_e"], Sc["F"], x, tt)
    _g, _t, ttr = G._variant("C4t", Sr["cal_t"], Sr["cal_e"], Sr["F"], x, tt)
    Gr = Sr["cal_t"].ops(x, Sr["F"]["t"])["ray"]
    q = lambda G_, V, off: max(float(np.quantile(R1._smt(V, o_n, off, basis(G_), True), G.QNOISE)), 1e-300)
    # S_mt of the event = m * q_old; q_old recomputed with the tune noise reference as in confirm_ext
    qo = lambda G_, st, off: max(float(np.quantile(R1._smt(st["Vn"], st["o_n"], off, basis(G_), True), G.QNOISE)), 1e-300)
    s_c = r["cand"] * qo(Gv, S[cfc], ttv); s_r = r["ray"] * qo(Gr, Sr, tt); s_d = r["ray_d"] * qo(Gr, Sr, ttr)
    out.append({"scsn_id": r["scsn_id"], "cand": s_c / q(Gv, Vn[cfc], ttv), "ray": s_r / q(Gr, Vn[rfc], tt),
                "ray_d": s_d / q(Gr, Vn[rfc], ttr)})
b = G._boot(out, ("cand",), "scsn_id", G.SEED_BOOT, base={"cand": ("ray", "ray_d")})["cand"]
print(f"same-date noise reference ({Vn[cfc].shape[1]} noise samples, 10000 origins): C4t {cfc} Hz vs best 1-D ray "
      f"{rfc} Hz {b['gain']:+.1%} [95 % {b['ci95'][0]:+.1%}, {b['ci95'][1]:+.1%}], improved in "
      f"{b['share_improved']:.0%}; medians cand {b['median']:.3f}, ray {np.median([o['ray'] for o in out]):.3f}, "
      f"ray_d {np.median([o['ray_d'] for o in out]):.3f} (descriptive; registered: {summ['primary']['gain']:+.1%})")
json.dump({"rows": out, "summary": b}, open("experiments/exploratory/GCAL/diag/d11_noise_same_date.json", "w"), indent=1)
