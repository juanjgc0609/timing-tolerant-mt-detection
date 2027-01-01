"""Read-only digest of the tuning-partition files of the two EGF sets (rule 29; checksum mismatch found by the P1
dead-station count, 2027-01-01). Per file: sha256 of the bytes, the manifest's sha256, and for every file a CONTENT
digest that ignores byte layout: .npz -> sha256 of the shape and the float32 values (little-endian, C order), independent of the npz container; truth_*.json ->
sha256 of the canonical JSON of truth_to_dict(truth_from_dict(...)) with floats as %.9g. Run with the same
TTMT_WORK_ROOT as the reader:  python experiments/exploratory/GCAL/diag/synth_tune_digest.py > digest_<machine>.json
Two machines hold the same content if every content digest agrees, whatever the byte sha256 says."""
import hashlib, json, sys
import numpy as np
from ttmt.synth import sets as S


def canon(x):
    if isinstance(x, dict):
        return {k: canon(v) for k, v in sorted(x.items())}
    if isinstance(x, (list, tuple)):
        return [canon(v) for v in x]
    if isinstance(x, float):
        return "nan" if x != x else format(x, ".9g")
    return x


out = {}
for sid in ("ss_ridgecrest_2019_egf_v1", "ss_hinet_2012_egf_v1"):
    man = json.loads((S.MANIFEST_DIR / f"{sid}.json").read_text()); root = S.set_root(sid)
    names = sorted({r[k] for r in man["realisations"] if r["partition"] == "tune" for k in ("noise", "sig", "truth")})
    for n in names:
        p = root / n
        if not p.exists():
            out[f"{sid}/{n}"] = {"missing": True, "manifest_sha256": man["files"][n]["sha256"]}; continue
        raw = p.read_bytes()
        if n.endswith(".npz"):
            z = np.load(p); a = np.ascontiguousarray(z[z.files[0]], dtype="<f4")    # the stored float32 values
            c = hashlib.sha256(str(a.shape).encode() + a.tobytes()).hexdigest()
        else:
            t = S.truth_to_dict(S.truth_from_dict(json.loads(raw)))
            c = hashlib.sha256(json.dumps(canon(S._clean(t)), sort_keys=True).encode()).hexdigest()
        out[f"{sid}/{n}"] = {"sha256": hashlib.sha256(raw).hexdigest(), "manifest_sha256": man["files"][n]["sha256"],
                             "content": c}
json.dump(out, sys.stdout, indent=1)
