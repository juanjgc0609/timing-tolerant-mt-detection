"""Known-truth tests of the pure-Python Hi-net win32 reader and nm/s conversion (tools/data/hinet_win32.py)."""
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "data"))
import hinet_win32 as H  # noqa: E402


def _bcd(v):
    return ((v // 10) << 4) | (v % 10)


def _encode_channel(ch, x, code):
    d = np.diff(x)
    head = bytes([0x01, 0x01, int(ch[:2], 16), int(ch[2:], 16)]) + ((code << 12) | len(x)).to_bytes(2, "big")
    body = int(x[0]).to_bytes(4, "big", signed=True)
    if code == 0:
        nib = [(v + 16) % 16 for v in d] + ([0] if len(d) % 2 else [])
        body += bytes((nib[i] << 4) | nib[i + 1] for i in range(0, len(nib), 2))
    else:
        body += b"".join(int(v).to_bytes(code, "big", signed=True) for v in d)
    return head + body


def _encode(path, t, chans):
    """chans: {chid: (samples (nsec * fs), code)} at 100 Hz from t (JST datetime)."""
    out = bytearray(b"\x0a\x02\x00\x00")
    nsec = len(next(iter(chans.values()))[0]) // 100
    for k in range(nsec):
        tt = datetime.fromtimestamp(t.timestamp() + k, H.JST)
        rec = b"".join(_encode_channel(ch, x[k * 100:(k + 1) * 100], c) for ch, (x, c) in chans.items())
        hdr = bytes([_bcd(tt.year // 100), _bcd(tt.year % 100), _bcd(tt.month), _bcd(tt.day), _bcd(tt.hour),
                     _bcd(tt.minute), _bcd(tt.second), 0]) + (10000).to_bytes(4, "big") + len(rec).to_bytes(4, "big")
        out += hdr + rec
    Path(path).write_bytes(bytes(out))


T0 = datetime(2012, 9, 2, 3, 47, tzinfo=H.JST)


@pytest.mark.parametrize("code,amp", [(0, 3), (1, 100), (2, 20000), (3, 4_000_000), (4, 5_000_000)])
def test_reader_recovers_known_samples(tmp_path, code, amp):
    rng = np.random.default_rng(code)
    x = np.cumsum(rng.integers(-amp, amp + 1, 300)) + 12345        # differences fit the sample-size code
    if code == 4:
        x[50] += 100_000_000                                         # differences that need 4 bytes
    _encode(tmp_path / "a.cnt", T0, {"2A1B": (x, code)})
    got = H.read_win32(tmp_path / "a.cnt")
    ts, fs, y = got["2A1B"]
    assert ts == T0.timestamp() and fs == 100.0 and np.array_equal(y, x)


def test_wrong_layout_is_detected(tmp_path):
    # negative control: a record with a corrupted sample-size code does not give back the samples
    x = np.cumsum(np.random.default_rng(1).integers(-20000, 20000, 100))
    _encode(tmp_path / "b.cnt", T0, {"2A1B": (x, 2)})
    b = bytearray((tmp_path / "b.cnt").read_bytes()); b[4 + 16 + 4] = (1 << 4) | (b[4 + 16 + 4] & 0x0F)
    (tmp_path / "b.cnt").write_bytes(bytes(b))
    try:
        y = H.read_win32(tmp_path / "b.cnt")["2A1B"][2]
        assert not np.array_equal(y, x)
    except Exception:
        pass


def test_ctable_factor_and_units(tmp_path):
    line = "2A1B 1 0 N.ATKH U 6 27 1.70E+02 m/s 1.00 0.700 54.0 1.023E-07 35.0 136.0 100 0.0 0.0 ATKH\n"
    (tmp_path / "c.ch").write_text("# comment\n" + line)
    ct = H.read_ctable(tmp_path / "c.ch")["2A1B"]
    f = 1.023e-07 / (170.0 * 10 ** (54.0 / 20)) * 1e9
    assert ct["station"] == "N.ATKH" and ct["component"] == "U" and np.isclose(ct["factor_nm_s"], f)
    assert np.allclose(H.to_nm_s([0, 1000], ct), [0, 1000 * f])
    with pytest.raises(ValueError):
        H.to_nm_s([1], dict(ct, unit="m/s/s"))


def test_window_array_is_in_nm_s_and_placed_in_time(tmp_path):
    import hinet_isolated_fetch as F
    x = np.cumsum(np.random.default_rng(3).integers(-20000, 20000, 600))
    _encode(tmp_path / "d.cnt", T0, {"2A1B": (x, 2)})
    line = "2A1B 1 0 N.ATKH U 6 27 1.70E+02 m/s 1.00 0.700 54.0 1.023E-07 35.0 136.0 100 0.0 0.0 ATKH\n"
    (tmp_path / "c.ch").write_text(line)
    ct = H.read_ctable(tmp_path / "c.ch")
    arr = F._to_array([tmp_path / "d.cnt"], ct, T0.timestamp() + 1.5, 200, F.STATIONS)
    i = F.STATIONS.index("ATKH")
    assert np.allclose(arr[i, 2], x[150:350] * ct["2A1B"]["factor_nm_s"])
    assert np.isnan(arr[i, 0]).all() and np.isnan(arr[F.STATIONS.index("INWH")]).all()


def _ref_case(seed=5, n=6000, pad=20):
    from scipy.signal import butter, sosfiltfilt
    x = np.random.default_rng(seed).standard_normal(n + 2 * pad) * 1e3
    ref = sosfiltfilt(butter(4, [2.0, 8.0], "bandpass", fs=100.0, output="sos"), x)   # like the reference SAC
    return x[pad:pad + n], ref


def test_unit_gain_is_one_against_an_already_filtered_reference():
    import hinet_isolated_fetch as F
    ours, ref = _ref_case()
    lag, g, cc = F.unit_gain(ours, ref)
    assert lag == 0 and abs(g - 1) < 0.005 and cc > 0.9


def test_unit_gain_detects_a_wrong_factor_and_a_shift():
    import hinet_isolated_fetch as F
    ours, ref = _ref_case()
    assert abs(F.unit_gain(1.1 * ours, ref)[1] - 1.1) < 0.006         # negative control: 10 % factor error seen
    lag, g, _ = F.unit_gain(ours, np.roll(ref, 3))
    assert lag == 3 and abs(g - 1) < 0.01                              # a 3-sample offset is reported, not absorbed


# JMA arrival-time records: the first lines of measure_20120903_7.txt (downloaded 2026-12-26 on the laptop)
J1 = "J2012090300022240 017 235775 053 1225503 081 136840613V   511   7290NEAR ISHIGAKIJIMA ISLAND  8K"
PH1 = "_YONAGK5793 N 3EP  00023200S   023853  891 01  8  572 05  7  448 02  8J                12 9QQ  1"
PH2 = "_N.IGKF4251 w 3P   00024476ES  030139                                                  12 9NN  1"
PH3 = "_HATERS 697 N 3EP  00023777                                                            12 9N   1"


def test_jma_hypo_and_phase_layout():
    from hinet_isolated_fetch import parse_hypo, parse_phase
    h = parse_hypo(J1)
    assert abs(h["lat"] - (23 + 57.75 / 60)) < 1e-9 and abs(h["lon"] - (122 + 55.03 / 60)) < 1e-9
    assert abs(h["dep"] - 13.68) < 1e-9 and abs(h["mag"] - 1.3) < 1e-9
    code, ph = parse_phase(PH1, h["t"])
    assert code == "YONAGK"
    assert abs(ph["P"] - (32.00 - 22.40)) < 1e-6 and abs(ph["S"] - (38.53 - 22.40)) < 1e-6
    code, ph = parse_phase(PH2, h["t"])                       # Hi-net style code; S in the next minute
    assert code == "N.IGKF" and code.endswith("IGKF")
    assert abs(ph["P"] - (44.76 - 22.40)) < 1e-6 and abs(ph["S"] - (60 + 1.39 - 22.40)) < 1e-6
    code, ph = parse_phase(PH3, h["t"])                       # P only
    assert set(ph) == {"P"}


def test_jma_phase_hour_and_month_rollover():
    from datetime import datetime
    from hinet_isolated_fetch import JST, parse_phase
    t0 = datetime(2012, 9, 30, 23, 59, 50, tzinfo=JST).timestamp()
    ln = "_N.ATKH1234 h 1EP  00000100ES  000500"                # day 1 of October, 00:00:01 and 00:00:05
    code, ph = parse_phase(ln, t0)
    assert abs(ph["P"] - 11.0) < 1e-6 and abs(ph["S"] - 15.0) < 1e-6
    ln = "_N.ATKH1234 h30EP  23595000ES  000300"                # S minute 00 < 59: next hour (negative control of a wrap)
    code, ph = parse_phase(ln, datetime(2012, 9, 30, 23, 59, 40, tzinfo=JST).timestamp())
    assert abs(ph["P"] - 10.0) < 1e-6 and abs(ph["S"] - 23.0) < 1e-6


def test_merge_win32_drops_later_headers(tmp_path):
    from hinet_isolated_fetch import _merge_win32
    a, b = tmp_path / "a.cnt", tmp_path / "b.cnt"
    a.write_bytes(b"HDR1" + b"block-a"); b.write_bytes(b"HDR2" + b"block-b")
    out = tmp_path / "o" / "all.cnt"
    _merge_win32([a, b], str(out))
    assert out.read_bytes() == b"HDR1block-ablock-b"


def test_parse_skips_far_field_and_its_phases(tmp_path):
    import types
    from hinet_isolated_fetch import stage_parse
    far = "J2012090302581238                                          8    8400FAR FIELD                  F"
    ph_atkh = "_N.ATKH2105 h 3IP  00402533S   402700"
    J2 = "J2012090300402283 017 235775 053 1225503 081 136840613V   511   7290SOUTHERN YAMAGATA         8K"
    (tmp_path / "jma").mkdir()
    (tmp_path / "jma" / "measure_20120903_7.txt").write_text("\n".join([far, ph_atkh, "E", J2, ph_atkh, "E"]) + "\n")
    stage_parse(tmp_path, types.SimpleNamespace(confirmed=True))
    ev = json.load(open(tmp_path / "events.json"))
    assert len(ev) == 1 and ev[0]["id"] == "jma:2012090300402283"       # far-field record left out
    assert abs(ev[0]["picks"]["ATKH"]["P"] - 2.50) < 1e-6 and abs(ev[0]["picks"]["ATKH"]["S"] - 4.17) < 1e-6


def test_selection_restores_previous_even_on_error():
    import pytest as _pt
    from hinet_isolated_fetch import STATIONS, selection

    class FakeClient:
        def __init__(self):
            self.sel = []
            self.calls = []

        def get_selected_stations(self, code):
            return list(self.sel)

        def select_stations(self, code, stations=None):
            self.calls.append(stations)
            self.sel = list(stations) if stations else []

    c = FakeClient()
    with _pt.raises(RuntimeError):
        with selection(c, True) as sel:
            assert sel.startswith("7:") and len(c.sel) == len(STATIONS)
            raise RuntimeError("cut")
    assert c.sel == [] and c.calls[-1] is None              # back to all stations
    c2 = FakeClient()
    with selection(c2, False) as sel:                       # negative control: nothing touched
        assert sel == "all"
    assert c2.calls == []
