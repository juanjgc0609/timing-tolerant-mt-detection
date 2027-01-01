"""Read-only digest of the tuning-partition files of the two EGF sets (rule 29; checksum mismatch found by the P1
dead-station count, 2027-01-01; review of 6ec570a: digest every array and report the largest difference per field).

Per file it writes the byte sha256, the manifest sha256, and a per-field content summary:
  .npz   every array: shape, dtype, sha256 of the little-endian values, and float64 sums (sum, sum |x|, sum x^2).
  truth  exact fields (id, t, xyz, mag, arr_t, arr_t_obs, target, pair, t0, t1, kmec): sha256 of their JSON;
         float fields (snr and every numeric leaf of meta, by path): count and the same three float64 sums, plus the
         sha256 of the values written with repr, so an exact match is visible too.
Compare two machines with diag/synth_tune_digest_compare.py A.json B.json (largest relative difference per field).
    python experiments/exploratory/GCAL/diag/synth_tune_digest.py > digest_<machine>.json   (same TTMT_WORK_ROOT as the reader)
"""
import hashlib, json, re, sys
import numpy as np
from ttmt.synth import sets as S

EXACT = ("id", "t", "xyz", "mag", "arr_t", "arr_t_obs", "target", "pair", "t0", "t1", "kmec")


def sums(v):
    v = np.asarray(v, dtype=np.float64).ravel()
    f = v[np.isfinite(v)]
    return {"n": int(v.size), "n_nonfinite": int(v.size - f.size), "sum": float(f.sum()),
            "sum_abs": float(np.abs(f).sum()), "sum_sq": float((f * f).sum())}


def leaves(x, path, acc):
    """numeric leaves of meta grouped by path with list indices removed"""
    if isinstance(x, dict):
        for k, v in x.items():
            leaves(v, f"{path}/{k}", acc)
    elif isinstance(x, (list, tuple)):
        for v in x:
            leaves(v, path, acc)
    elif isinstance(x, (int, float)) and not isinstance(x, bool):
        acc.setdefault(path, []).append(float(x))
    elif x is not None:
        acc.setdefault(path + "#text", []).append(str(x))


def npz_digest(p):
    z = np.load(p); out = {}
    for k in z.files:
        a = z[k]; le = np.ascontiguousarray(a, dtype=a.dtype.newbyteorder("<"))
        out[k] = {"shape": list(a.shape), "dtype": str(a.dtype),
                  "sha256_values": hashlib.sha256(le.tobytes()).hexdigest(), **sums(a)}
    return out


def truth_digest(raw):
    d = json.loads(raw); out = {}
    for k in EXACT:
        out[k] = {"sha256_exact": hashlib.sha256(json.dumps(d.get(k), sort_keys=True).encode()).hexdigest()}
    out["snr"] = {"sha256_repr": hashlib.sha256(repr(d["snr"]).encode()).hexdigest(), **sums(
        [np.nan if v is None else v for v in np.ravel(np.array(d["snr"], dtype=object))])}
    acc = {}
    leaves(d["meta"], "meta", acc)
    for path, vals in sorted(acc.items()):
        if path.endswith("#text"):
            out[path] = {"sha256_exact": hashlib.sha256(json.dumps(vals).encode()).hexdigest()}
        else:
            out[path] = {"sha256_repr": hashlib.sha256(repr(vals).encode()).hexdigest(), **sums(vals)}
    out["other_keys"] = sorted(set(d) - set(EXACT) - {"snr", "meta"})
    return out


def main():
    out = {}
    for sid in ("ss_ridgecrest_2019_egf_v1", "ss_hinet_2012_egf_v1"):
        man = json.loads((S.MANIFEST_DIR / f"{sid}.json").read_text()); root = S.set_root(sid)
        names = sorted({r[k] for r in man["realisations"] if r["partition"] == "tune" for k in ("noise", "sig", "truth")})
        for n in names:
            p = root / n
            if not p.exists():
                out[f"{sid}/{n}"] = {"missing": True, "manifest_sha256": man["files"][n]["sha256"]}; continue
            raw = p.read_bytes()
            out[f"{sid}/{n}"] = {"sha256": hashlib.sha256(raw).hexdigest(), "manifest_sha256": man["files"][n]["sha256"],
                                 "fields": npz_digest(p) if n.endswith(".npz") else truth_digest(raw)}
    json.dump(out, sys.stdout, indent=1)


if __name__ == "__main__":
    main()
