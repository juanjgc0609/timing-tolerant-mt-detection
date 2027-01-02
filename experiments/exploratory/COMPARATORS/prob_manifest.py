"""Manifest of the stored picker probabilities (rule proposed 2 January 2027 after the pick digests: every method, P1
included, reads one recorded set): sha256 and size of every prob_*.npz under the tuning directory, the environment
that writes this manifest, and the device the files were computed on as given (it was not recorded for the files of
30 October 2026, so the caller states it as such).

    python prob_manifest.py <tune dir> --device-note "not recorded, probably GPU" --out PATH
"""
import argparse
import hashlib
import json
import pathlib
import platform
import sys


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tune")
    ap.add_argument("--device-note", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    vers = {}
    for mod in ("torch", "seisbench", "numpy"):
        try:
            vers[mod] = __import__(mod).__version__
        except ImportError:
            vers[mod] = None
    files = {}
    for p in sorted(pathlib.Path(a.tune).glob("*/prob_*.npz")):
        files[f"{p.parent.name}/{p.name}"] = {"sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
                                              "bytes": p.stat().st_size}
    out = {"device_of_files": a.device_note, "environment_now": {"python": platform.python_version(), **vers,
                                                                 "platform": platform.platform()},
           "n_files": len(files), "files": files}
    pathlib.Path(a.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(f"{len(files)} probability files; manifest {a.out}")
    return 0 if files else 1


if __name__ == "__main__":
    sys.exit(main())
