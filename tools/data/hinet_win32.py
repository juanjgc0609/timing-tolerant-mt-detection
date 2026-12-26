"""Hi-net win32 in pure Python (the laptop has no win32tools: harpa-eqnet2 notes, 2026-11-23).

read_win32    win32 file -> {channel id (4 hex digits, as in the channel table): (start epoch s, fs, int32 samples)}
read_ctable   NIED channel table (.ch) -> {channel id: dict(station, component, factor_nm_s, ...)}
              factor = LSB / (S * 10^(G/20)) * 1e9: counts -> nm/s (S sensitivity in V/(m/s), G pre-amplification in
              dB, LSB in V); the same conversion as win2sac_32, checked on 2012-09-02 03:47 JST: gain 1.000, lag 0,
              21/21 channels (laptop, C:/Users/juanj/ttmt/hinet_units).
to_nm_s       counts -> nm/s with the channel's factor.

WIN32 layout (NIED): a 4-byte file header, then one block per second: 8 bytes BCD time (YYYY MM DD hh mm ss, then one
byte), 4 bytes frame length (0.1 ms), 4 bytes data length; inside it one record per channel: organisation id (1),
network id (1), channel id (2), 4-bit sample-size code + 12-bit sampling rate (2), first sample int32, then rate - 1
differences of 0.5 (code 0), 1, 2, 3 or 4 bytes, big-endian, signed. Times are JST.
"""
from datetime import datetime, timedelta, timezone

import numpy as np

JST = timezone(timedelta(hours=9))


def _bcd(b):
    return (b >> 4) * 10 + (b & 0x0F)


def _diffs(buf, code, n):
    if n <= 0:
        return np.zeros(0, np.int64)
    if code == 0:                                         # 4-bit signed, high nibble first
        raw = np.frombuffer(buf, np.uint8)
        nib = np.empty(raw.size * 2, np.int64)
        nib[0::2] = raw >> 4
        nib[1::2] = raw & 0x0F
        nib = nib[:n]
        return np.where(nib >= 8, nib - 16, nib)
    if code == 3:                                         # 24-bit signed
        raw = np.frombuffer(buf, np.uint8).reshape(n, 3).astype(np.int64)
        v = (raw[:, 0] << 16) | (raw[:, 1] << 8) | raw[:, 2]
        return np.where(v >= 1 << 23, v - (1 << 24), v)
    dt = {1: ">i1", 2: ">i2", 4: ">i4"}[code]
    return np.frombuffer(buf, dt, n).astype(np.int64)


def _nbytes(code, n):
    return (n + 1) // 2 if code == 0 else code * n


def read_win32(path):
    """{chid: (t_start epoch s, fs, int64 samples)}; seconds are concatenated in time order (gaps raise)."""
    data = open(path, "rb").read()
    pos, sec = 4, {}
    while pos + 16 <= len(data):
        b = data[pos:pos + 8]
        t = datetime(_bcd(b[0]) * 100 + _bcd(b[1]), _bcd(b[2]), _bcd(b[3]), _bcd(b[4]), _bcd(b[5]), _bcd(b[6]),
                     tzinfo=JST).timestamp()
        size = int.from_bytes(data[pos + 12:pos + 16], "big")
        p, end = pos + 16, pos + 16 + size
        while p < end:
            ch = f"{data[p + 2]:02X}{data[p + 3]:02X}"
            w = int.from_bytes(data[p + 4:p + 6], "big")
            code, fs = w >> 12, w & 0x0FFF
            first = int.from_bytes(data[p + 6:p + 10], "big", signed=True)
            nb = _nbytes(code, fs - 1)
            d = _diffs(data[p + 10:p + 10 + nb], code, fs - 1)
            x = np.empty(fs, np.int64)
            x[0] = first
            x[1:] = first + np.cumsum(d)
            sec.setdefault(ch, []).append((t, fs, x))
            p += 10 + nb
        pos = end
    out = {}
    for ch, rows in sec.items():
        rows.sort(key=lambda r: r[0])
        fs = rows[0][1]
        for a, b in zip(rows, rows[1:]):
            if abs(b[0] - a[0] - 1.0) > 1e-6 or b[1] != fs:
                raise ValueError(f"channel {ch}: gap or rate change at {b[0]}")
        out[ch] = (rows[0][0], float(fs), np.concatenate([r[2] for r in rows]))
    return out


def read_ctable(path):
    """{chid: dict(station, component, sensitivity, unit, preamp_db, lsb, lat, lon, factor_nm_s)}; column order as in
    HinetPy.win32.read_ctable (0 id, 3 station, 4 component, 7 sensitivity, 8 unit, 11 pre-amplification dB, 12 LSB,
    13 latitude, 14 longitude)."""
    out = {}
    with open(path, encoding="utf8", errors="replace") as f:
        for ln in f:
            if not ln.strip() or ln.strip().startswith("#"):
                continue
            it = ln.split()
            try:
                S, G, lsb = float(it[7]), float(it[11]), float(it[12])
                out[it[0].upper()] = dict(station=it[3], component=it[4], sensitivity=S, unit=it[8], preamp_db=G,
                                          lsb=lsb, lat=float(it[13]), lon=float(it[14]),
                                          factor_nm_s=lsb / (S * 10 ** (G / 20.0)) * 1e9)
            except (ValueError, IndexError):
                continue
    return out


def to_nm_s(counts, ch):
    """counts -> nm/s; the channel's unit must be velocity (m/s)."""
    if ch["unit"] != "m/s":
        raise ValueError(f"{ch['station']}.{ch['component']}: unit {ch['unit']}, not m/s")
    return np.asarray(counts, float) * ch["factor_nm_s"]
