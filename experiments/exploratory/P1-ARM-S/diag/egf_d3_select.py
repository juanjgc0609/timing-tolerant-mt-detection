"""D3 final selection over V0-V5 (review addendum 28): reads the D3 development outputs (the run cut on 26 Dec for
V0-V1 and the resumed run for V2-V5) and applies egf_d3.py's declared rule unchanged: among variants whose
synthetic control passed, the highest detected fraction in [0.3, 1] on real development scenes; ties -> smaller r,
then smaller K. Also prints the egf_card D2b bar (>= 75 % separates, 50-74 % near, < 50 % fails).

    python diag/egf_d3_select.py diag/egf_d3_near_out_cut1.txt diag/egf_d3_near_out.txt
"""
import re
import sys

sys.argv[0:1] = []
from pathlib import Path  # noqa: E402

VARIANTS = {"V0": (1, 1, 3.0), "V1": (5, 1, 3.0), "V2": (5, 3, 3.0), "V3": (10, 3, 3.0), "V4": (10, 5, 3.0),
            "V5": (10, 3, 5.0)}


def main(files):
    ctrl, dev, src = {}, {}, {}
    for f in files:
        for ln in Path(f).read_text().splitlines():
            m = re.match(r"(V\d) control: (PASS|FAIL)", ln)
            if m and m.group(1) not in ctrl:
                ctrl[m.group(1)] = m.group(2) == "PASS"; src[m.group(1)] = f
            m = re.match(r"(V\d) control \(\+\): fewer than", ln)
            if m and m.group(1) not in ctrl:
                ctrl[m.group(1)] = None; src[m.group(1)] = f
            m = re.match(r"(V\d) real development: .*?\[0\.3, 1\]: (\d+)/(\d+)", ln)
            if m and m.group(1) not in dev:
                dev[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    for v in VARIANTS:
        c = ctrl.get(v, "not read")
        c = {True: "PASS", False: "FAIL", None: "no reading (too few nulls)"}.get(c, c)
        d = dev.get(v)
        print(f"{v} {VARIANTS[v]}: control {c}; real development [0.3, 1] "
              f"{'-' if d is None else f'{d[0]}/{d[1]}'}; source {src.get(v, '-')}")
    passed = {v: dev[v][0] / dev[v][1] for v in VARIANTS if ctrl.get(v) is True and v in dev and dev[v][1] > 0}
    if not passed:
        print("no variant passed its control: nothing to select")
        return
    best = sorted(passed, key=lambda v: (-passed[v], VARIANTS[v][1], VARIANTS[v][0]))[0]
    f = passed[best]
    zone = "separates" if f >= 0.75 else ("near" if f >= 0.50 else "fails")
    print(f"selected: {best} (development fraction in [0.3, 1] {f:.2f}, {dev[best][0]}/{dev[best][1]}) -> {zone}; "
          f"variants compared {len(VARIANTS)}, with a passing control {len(passed)}")


if __name__ == "__main__":
    main(sys.argv)
