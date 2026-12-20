"""Unit tests for the flux-record ROM test (synthetic divergence-free fields, no solver)."""

import numpy as np

from scripts.replay_gate_f3.flux_rom import cell_divergence, svd_report


def _snapshots(m=40, nx=16, dx=1.0):
    """Streamfunction flux fields on an nx*nx grid: face flux = difference of psi, so every cell is div free."""
    rng = np.random.default_rng(0)
    modes = rng.standard_normal((3, nx + 1, nx + 1))
    ph = np.linspace(0, 2 * np.pi, m, endpoint=False)
    rows = []
    for p in ph:
        psi = modes[0] * np.cos(p) + modes[1] * np.sin(p) + 0.1 * modes[2] * np.cos(2 * p)
        # x-face flux = psi[j+1]-psi[j] (vertical difference), y-face flux = -(psi[i+1]-psi[i])
        fx = psi[:, 1:] - psi[:, :-1]                    # (nx+1, nx): faces at x index i, row j
        fy = -(psi[1:, :] - psi[:-1, :])                 # (nx, nx+1)
        c = np.zeros((nx, nx, 4))
        c[..., 0] = fx[:-1, :]; c[..., 1] = fx[1:, :]
        c[..., 2] = fy[:, :-1]; c[..., 3] = fy[:, 1:]
        rows.append(c.reshape(-1))
    return np.stack(rows)


def test_synthetic_record_is_div_free():
    snap = _snapshots()
    assert np.max(np.abs(cell_divergence(snap, 1.0))) < 1e-12


def test_truncation_keeps_div_free_and_rank_is_small():
    rep = svd_report(_snapshots(), 1.0, [1, 2, 4, 8])
    assert rep["rank_for"]["0.0001"] <= 5          # 3 streamfunction fields, one with a 2nd harmonic
    for row in rep["by_rank"]:
        assert row["div_rel"] < 1e-12
