"""Write the content reference of one partition of a semi-synthetic set, read by ``SetReader(verify="content")``:
data/manifests/synth/<set id>.content_ref.json.gz (p1_cal_card 17.17.4-17.17.5, rule 29).

Per file of the partition: the truth as stored (json.loads) and the array summaries of the noise and signal npz
(``sets.array_summary``). Before it writes, every npz must match the manifest fingerprint (rtol 1e-6); the truth has
no content entry in the manifest, so the provenance note must say how the copy was verified (for the EGF tuning
partitions: byte-identical on the laptop and in the cloud, Ridgecrest truths rebuilt from their seeds at e79c024).
    TTMT_WORK_ROOT=... python tools/synth_content_reference.py --set ss_ridgecrest_2019_egf_v1 --partition tune \\
        --provenance "..."
"""
import argparse
import gzip
import hashlib
import json

import numpy as np

from ttmt.synth import sets as S


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True)
    ap.add_argument("--partition", required=True, choices=("tune", "read"))
    ap.add_argument("--provenance", required=True)
    a = ap.parse_args()
    man_path = S.MANIFEST_DIR / f"{a.set}.json"
    man = json.loads(man_path.read_text()); root = S.set_root(a.set)
    files = {}
    for r in (x for x in man["realisations"] if x["partition"] == a.partition):
        for key, arr_name in (("noise", "noise"), ("sig", "sig")):
            n = r[key]
            if n in files:
                continue
            arr = np.load(root / n)[arr_name]
            if not np.allclose(S.fingerprint(arr), man["files"][n]["fingerprint"], rtol=1e-6, atol=0):
                raise SystemExit(f"{n}: fingerprint does not match the manifest; no reference written")
            files[n] = {"array": S.array_summary(arr)}
        files[r["truth"]] = {"truth": json.loads((root / r["truth"]).read_text())}
    out = {"set_id": a.set, "partition": a.partition, "manifest_sha256": hashlib.sha256(man_path.read_bytes()).hexdigest(),
           "provenance": a.provenance, "rtol": {"score": S.RTOL_SCORE, "rest": S.RTOL_REST, "array": S.RTOL_ARRAY},
           "files": files}
    p = S.content_ref_path(man_path)
    p.write_bytes(gzip.compress(json.dumps(out, sort_keys=True).encode(), mtime=0))
    print(p.name, len(files), "files", p.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
