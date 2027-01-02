"""card 19.9: the Hi-net fallback procedure (owner 2026-12-26 18:35 Bogota: "Sí, prueba 2 primero y si no pasa 4 o
5. Dos primero."). Reads the two registered Hi-net outputs (C4t at 2 Hz and at 4.5 Hz, both vs the best 1-D ray at
3 Hz) and applies, fixed before any Hi-net event is read:
  T1 (2 Hz): one-sided level 0.020 -> its bootstrap lower 2 % bound > 0;
  T2 (4.5 Hz): level 0.025 if T1 rejected, else 0.005 -> lower 2.5 % / 0.5 % bound > 0.
Family-wise error <= 0.025 (fallback procedure, Wiens 2003). A test "passes" (section 6) only if it rejects AND
its point gain >= +20 % AND both controls pass AND n >= N_MIN; "near" if it rejects or the gain is >= +20 % but not
both; else "fails"; "invalid" if n < N_MIN or a control fails.
Usage: python diag/hinet_fallback.py OUT_2HZ.json OUT_45HZ.json [--selftest]"""
import json
import sys

A1, A2_FULL, A2_REST, GOAL, N_MIN = 0.020, 0.025, 0.005, 0.20, 15


def zone(summ, level):
    q, c = summ["primary"], summ["controls"]
    if summ["n"] < N_MIN or not (c["positive_passes"] and c["negative_passes"]):
        return False, "invalid"
    rej = q["lower"][f"{level:g}"] > 0.0
    big = q["gain"] >= GOAL
    return rej, ("passes" if rej and big else "near" if rej or big else "fails")


def decide(s2, s45):
    r1, z1 = zone(s2, A1)
    lv2 = A2_FULL if r1 else A2_REST
    r2, z2 = zone(s45, lv2)
    return {"T1_2Hz": {"level": A1, "rejects": r1, "zone": z1, "gain": s2["primary"]["gain"]},
            "T2_4.5Hz": {"level": lv2, "rejects": r2, "zone": z2, "gain": s45["primary"]["gain"]}}


def _fake(gain, lo005, lo02, lo025, n=80, cp=True, cn=True):
    return {"n": n, "primary": {"gain": gain, "lower": {"0.005": lo005, "0.02": lo02, "0.025": lo025}},
            "controls": {"positive_passes": cp, "negative_passes": cn}}


def selftest():
    # T1 rejects -> T2 at 0.025: a bound > 0 only at 2.5 % rejects
    d = decide(_fake(0.30, 0.01, 0.05, 0.06), _fake(0.25, -0.01, 0.01, 0.02))
    assert d["T1_2Hz"]["zone"] == "passes" and d["T2_4.5Hz"]["level"] == 0.025 and d["T2_4.5Hz"]["rejects"]
    # T1 fails -> T2 at 0.005: the same T2 no longer rejects (negative case)
    d = decide(_fake(0.05, -0.2, -0.1, -0.09), _fake(0.25, -0.01, 0.01, 0.02))
    assert d["T1_2Hz"]["zone"] == "fails" and d["T2_4.5Hz"]["level"] == 0.005 and not d["T2_4.5Hz"]["rejects"]
    # T1 fails, T2 strong -> T2 passes at 0.005
    d = decide(_fake(0.05, -0.2, -0.1, -0.09), _fake(0.40, 0.05, 0.1, 0.12))
    assert d["T2_4.5Hz"]["zone"] == "passes"
    # T1 rejects at 2.5 % but not at 2 % -> does not reject (the split costs T1 something)
    d = decide(_fake(0.30, -0.02, -0.001, 0.01), _fake(0.0, -1, -1, -1))
    assert not d["T1_2Hz"]["rejects"] and d["T1_2Hz"]["zone"] == "near"
    # a failed control or n < 15 -> invalid
    assert decide(_fake(0.5, 1, 1, 1, cn=False), _fake(0.5, 1, 1, 1))["T1_2Hz"]["zone"] == "invalid"
    assert decide(_fake(0.5, 1, 1, 1), _fake(0.5, 1, 1, 1, n=14))["T2_4.5Hz"]["zone"] == "invalid"
    print("fallback selftest passes")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
        sys.exit(0)
    s2, s45 = (json.load(open(p))["summary"] for p in sys.argv[1:3])
    print(json.dumps(decide(s2, s45), indent=1))
