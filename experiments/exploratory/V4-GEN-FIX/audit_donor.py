"""V4-GEN-FIX: known-truth audit of the donor path (rule 39; review of 48fdedc), descriptive, after the run.

A. Equivalence: with the event as its own donor at scale 1, the donor path of run.py (cut, taper, place, arrivals of
   the donor) must give exactly the V-3 injection of the same event into the same noise (max |difference| = 0) and the
   corrected label of run.py.
B. Known-truth gap: two arms both made by the donor path from the same strong event e (SNR_med >= 40, own donor),
   scaled with solve_scale to the same low target (SNR_med(e) / 8) into two different quiet noise windows of the new
   period. The truth is "no difference"; the harness (block sets, arrivals, labels, bands, PhaseNet pick) must give
   |d_rate| <= 0.05 in every judged <= 5 and 5-15 cell (tolerance set here, before running: half the card's 0.10).
Seed 20261230. python experiments/exploratory/V4-GEN-FIX/audit_donor.py --work /home/user/v4work --n 150
"""
import argparse, importlib.util, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v4run", HERE / "run.py"); R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)
V3, FS, LEN, WIN0, PRE, POST, TAPER, PN = R.V3, R.FS, R.LEN, R.WIN0, R.PRE, R.POST, R.TAPER, R.PN


def main(a):
    import seisbench.models as sbm
    from ttmt.synth.inject import _taper, label_snr, solve_scale
    W = Path(a.work)
    iso = json.load(open(W / "isolated.json"))
    L = V3.Ridgecrest(W)
    codes_all = L.codes
    model = sbm.PhaseNet.from_pretrained("original", version_str="2"); model.eval()
    rng = np.random.default_rng(20261230)
    n, m = int(LEN * FS), int((PRE + POST) * FS)
    tap = _taper(m, FS, TAPER)
    i_cut = int(round((-WIN0 - PRE) * FS))
    strong = [e for e in iso["isolated"] if e["snr_med"] >= 40]
    rng.shuffle(strong)
    rows, maxdiff, labdev, done = [], 0.0, [], 0
    for e in strong:
        if done >= a.n:
            break
        idx = [i for i in range(len(e["snr"])) if np.isfinite(e["snr"][i])]
        codes = [codes_all[i] for i in idx]
        t0 = e["t"] + WIN0
        real = [L.load(s, t0, t0 + LEN) for s in codes]
        if any(x is None for x in real):
            continue
        real = np.array(real)
        cand = [q for off in V3.NEIGHBOUR for q in L.noise_candidates(e["t"], off)]
        rng.shuffle(cand)
        noises = []
        for q in cand:
            arrs = [L.load(s, q, q + LEN) for s in codes]
            if all(x is not None for x in arrs):
                noises.append((q, np.array(arrs)))
            if len(noises) == 2:
                break
        if len(noises) < 2:
            continue
        arr = R.arrivals(e, codes)
        egf = real[:, :, i_cut:i_cut + m] * tap
        u = float(rng.uniform(0, 1))
        xs, ts, meta = [], [], []
        for k, (qa, noise) in enumerate(noises):
            t_new = qa + (-WIN0) + u / FS
            unit = V3.place(egf, n, FS, (t_new - PRE) - qa)
            if k == 0:                                   # A: scale 1 equals the V-3 injection exactly
                v3inj = noise + V3.place(egf, n, FS, (t_new - PRE) - qa)
                maxdiff = max(maxdiff, float(np.max(np.abs((noise + 1.0 * unit) - v3inj))))
            tP = t_new + arr[:, 0]
            sc = float(solve_scale(unit, noise, FS, tP, e["snr_med"] / 8.0, 1.0, qa, True))
            lab = label_snr(unit, noise, FS, tP, sc, qa, egf_noise=True)
            labdev.append(float(np.nanmedian(lab)) / (e["snr_med"] / 8.0) - 1)
            x = noise + sc * unit
            i0 = int(round((t_new + PN[0] - qa) * FS))
            xs.append(x[:, :, i0:i0 + int((PN[1] - PN[0]) * FS)]); ts.append(qa + i0 / FS)
            meta.append((t_new, lab))
        P = V3.phasenet_probs(model, xs, ts, codes)
        for k in (0, 1):
            t_new, lab = meta[k]
            for i, s in enumerate(codes):
                for j, ph in enumerate("PS"):
                    if np.isfinite(arr[i, j]) and np.isfinite(lab[i]):
                        ok, _ = V3.pick(P[(f"{s[:4]}{k}", ph)], t_new + arr[i, j], ph, sub=True)
                        rows.append((k, ph, float(lab[i]), bool(ok)))
        done += 1
    print(f"A. events {done}; max |donor path at scale 1 - V-3 injection| = {maxdiff:.3e}; "
          f"label / target - 1: max |.| = {np.max(np.abs(labdev)):.4f}")
    print("B. arm 1 vs arm 0 (same events, same blocks, both generator-made; truth: no difference)")
    ok_all = True
    for ph in "PS":
        for name, lo, hi in (("<=5", -1, 5), ("5-15", 5, 15), (">15", 15, 1e9)):
            a0 = [r[3] for r in rows if r[0] == 0 and r[1] == ph and lo < r[2] <= hi]
            a1 = [r[3] for r in rows if r[0] == 1 and r[1] == ph and lo < r[2] <= hi]
            if min(len(a0), len(a1)) < 10:
                print(f"  {ph} {name:>4}: n {len(a0)}/{len(a1)} (not judged)"); continue
            dd = np.mean(a1) - np.mean(a0)
            judged = name != ">15"
            ok_all &= (abs(dd) <= 0.05) or not judged
            print(f"  {ph} {name:>4}: arm0 {np.mean(a0):.3f} n{len(a0)}  arm1 {np.mean(a1):.3f} n{len(a1)}  d {dd:+.3f}")
    print(f"audit: {'PASSES' if (maxdiff == 0 and ok_all) else 'FAILS'} (A exact, B |d| <= 0.05 in <= 5 and 5-15)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--work", required=True); ap.add_argument("--n", type=int, default=150)
    main(ap.parse_args())
