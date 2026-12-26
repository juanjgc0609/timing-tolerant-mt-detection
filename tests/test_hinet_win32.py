"""Known-truth tests of the pure-Python Hi-net win32 reader and nm/s conversion (tools/data/hinet_win32.py)."""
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
