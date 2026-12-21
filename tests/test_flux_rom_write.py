"""The truncated-record writer: same format back, full rank reproduces the record, low rank keeps the flow."""

import numpy as np

from scripts.replay_gate import FILE_HEADER_BYTES, MAGIC, STEP_HEADER, read_record, step_flux
from scripts.replay_gate_f3.flux_rom_write import load_steps, modes_from_gram, write_projected, write_truncated


def _make_record(dirp, npe=2, n=4, m=12):
    rng = np.random.default_rng(1)
    base = rng.standard_normal((2, 4 * n * npe))
    for pid in range(npe):
        with open(dirp / f"flux_rec.{pid}.bin", "wb") as fh:
            fh.write(MAGIC + np.array([pid, npe], "<i4").tobytes())
            for k in range(m):
                hd = np.zeros(1, STEP_HEADER)
                hd["i"], hd["t"], hd["dt"], hd["n"] = k, 1.0 + 0.1 * k, 0.1, n
                q = (np.cos(k) * base[0] + np.sin(k) * base[1])[pid * 4 * n:(pid + 1) * 4 * n]
                fh.write(hd.tobytes() + q.astype("<f8").tobytes())


def test_roundtrip_rank_two_is_exact(tmp_path):
    src, out = tmp_path / "src", tmp_path / "out"
    src.mkdir()
    _make_record(src)
    snap, heads, n = load_steps(src, 2, 99.0)
    ur = modes_from_gram(snap, 4)
    write_truncated(src, out, snap, heads, n, 2, ur, 2)          # the record has rank 2
    assert FILE_HEADER_BYTES == 16
    h2, mm, n2 = read_record(out, 1)
    h1, mm1, _ = read_record(src, 1)
    assert (h2["t"] == h1["t"]).all() and n2 == n
    for k in range(len(h1)):
        assert np.allclose(step_flux(mm, k, n2), step_flux(mm1, k, n), atol=1e-10)


def test_window_keeps_only_steps_before_t_end(tmp_path):
    _make_record(tmp_path)
    snap, heads, n = load_steps(tmp_path, 2, 1.55)              # steps with t = 1.0 .. 1.5
    assert len(heads) == 6 and snap.shape == (6, 2 * 4 * n)


def test_projected_equals_truncated_for_in_sample_basis(tmp_path):
    src, a, b = tmp_path / "src", tmp_path / "a", tmp_path / "b"
    src.mkdir()
    _make_record(src)
    snap, heads, n = load_steps(src, 2, 99.0)
    ur = modes_from_gram(snap, 3)
    write_truncated(src, a, snap, heads, n, 2, ur, 3)
    write_projected(src, b, ur, 3, 2, len(heads), block=5)
    for pid in range(2):
        ha, ma, na = read_record(a, pid)
        hb, mb, nb = read_record(b, pid)
        assert (ha == hb).all()
        for k in range(len(ha)):
            assert np.allclose(step_flux(ma, k, na), step_flux(mb, k, nb), atol=1e-10)
