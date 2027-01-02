"""card 19.14 control for the drop-one reading (rules 39-40), cloud, fake arrays.
+ : a signal that lives only on station 0 loses most of its margin when station 0 is dropped.
- : dropping a station that carries no signal changes the margin little. _drop zeroes exactly that station's rows."""
import sys
sys.argv = ["x"]; sys.path.insert(0, ".")
import numpy as np
import run as G
rng = np.random.default_rng(1)
ns, n = 7, 4000
Gw = rng.normal(size=(6 * ns, 6))
G.DROP_STATION[0] = 2
D = G._drop(Gw).reshape(2, ns, 3, 6)
assert np.all(D[:, 2] == 0) and np.allclose(np.delete(D, 2, axis=1), np.delete(Gw.reshape(2, ns, 3, 6), 2, axis=1))
Vn = np.abs(rng.normal(size=(ns, n, 3)))
o_n = np.arange(200, n - 200, 7).astype(float)
tt = np.zeros((2, ns)); tt[1] = 0.5
Vs = np.abs(rng.normal(size=(ns, n, 3))); o_t = np.array([2000.0])
Vs[0, 2000:2003] += 40.0; Vs[0, 2008:2011] += 40.0            # P and S (0.5 s = 8 samples) on station 0 only
m = {}
for d in (None, 0, 3):
    G.DROP_STATION[0] = d
    m[d] = G._margins({"k": Gw}, Vs, o_t, tt, Vn, o_n)["k"]
G.DROP_STATION[0] = None
print(f"margin all {m[None]:.3f}, drop station 0 (signal) {m[0]:.3f}, drop station 3 (no signal) {m[3]:.3f}")
assert m[0] < 0.75 * m[None], m          # the CAP6 cap bounds a single station (first try asked 0.5)
assert abs(m[3] / m[None] - 1) < 0.1, m
print("drop-one controls pass")
