"""Predict the oxygen field period by period from the first M periods of a looped replay (K-period map).

Data: fields/snap_*.bin (f, cs, c_oxy once per period). The loop repeats every K periods, so d_n = x_{n+K} - x_n
obeys d_{n+K} = A d_n with one operator A. A is fitted by least squares in the leading r POD modes of the d_n known
after M periods, and the later fields follow. Liquid mean C* = sum(liquid oxygen)/sum(liquid volume) (cs weights)."""
import glob
import numpy as np

D = "/oscar/scratch/eaguerov/replay_gate/mpi_runs/fld_l8_rpm32.5_th7/fields/"
K, ALPHA = 4, 1.0 / 30
files = sorted(glob.glob(D + "snap_*.bin"))
F, C, T = [], [], []
for fn in files:
    with open(fn, "rb") as fh:
        n, npl = np.fromfile(fh, "<i4", 2); t = np.fromfile(fh, "<f8", 1)[0]
        a = np.fromfile(fh, "<f4").reshape(npl, n, n)
    f, cs, c = (np.nan_to_num(a[i]).astype(float) for i in range(3))
    liq = np.where((cs > 0) & (cs < 1e30), cs, 0.0)
    f = np.clip(f, 0, 1) * liq
    act = c / (np.clip(a[0], 0, 1) * ALPHA + 1 - np.clip(a[0], 0, 1))     # one activity per cell
    F.append(f.ravel()); C.append((act * ALPHA * f).ravel()); T.append(t)
F, C = np.array(F), np.array(C)                  # C: liquid oxygen per cell
star = C.sum(1) / (F.sum(1) * ALPHA)
print("periods", len(files), "C*", " ".join(f"{v:.3f}" for v in star[::4]))

def cross(series, level):
    i = int(np.argmax(series >= level))
    return i if series[i] >= level else None

def rate(series, i):                              # ln(1 - C*) slope per period over K periods around i
    lo = max(i - K // 2, 0); hi = lo + K
    return -np.log((1 - series[hi]) / (1 - series[lo])) / K if hi < len(series) and series[hi] < 1 else np.nan

i50 = cross(star, 0.5)
print("periods to C*=0.5:", i50)
for M in (12, 16, 24, 32):
    for r in (2, 4, 8):
        d = C[K:M] - C[:M - K]                    # d_n, n = 0..M-K-1
        U, S, Vt = np.linalg.svd(d, full_matrices=False)
        r_ = min(r, len(S))
        V = Vt[:r_].T
        z = d @ V
        if len(z) <= K + 1:
            continue
        A = np.linalg.lstsq(z[:-K], z[K:], rcond=None)[0]
        X = list(C[:M]); Z = list(z)
        for n in range(M, len(C)):
            Z.append(Z[-K] @ A)
            X.append(X[n - K] + Z[n - K] @ V.T)
        X = np.array(X)
        vol = np.array([F[n] if n < M else F[M - K + (n - M) % K] for n in range(len(C))])
        pred = X.sum(1) / (vol.sum(1) * ALPHA)
        j = cross(pred, 0.5)
        out = f"M={M:2d} r={r}: "
        if j is None:
            print(out + "C*=0.5 not reached"); continue
        out += f"periods to 0.5 {j:3d} (true {i50}) | rate at 0.5: {100 * (rate(pred, j) / rate(star, i50) - 1):+6.1f} %"
        print(out + f" | max |C* error| {np.nanmax(np.abs(pred - star)):.4f}")
