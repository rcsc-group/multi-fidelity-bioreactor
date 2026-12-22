"""The compact ROM format: packed files read back (as src/replay.h reads them) give the projected record."""

import numpy as np

from scripts.replay_gate import read_record, step_flux
from scripts.replay_gate_f3.flux_rom_pack import HEAD, binned_modes, pack, phase_bins, read_rom
from tests.test_flux_rom_write import _make_record


def _flux(src, pid):
    heads, mm, n = read_record(src, pid)
    return heads, np.stack([step_flux(mm, k, n) for k in range(len(heads))])


def test_phase_bins_repeat_every_period():
    t = 5.0 + 0.25 * np.arange(9)
    assert list(phase_bins(t, 1.0, 4)) == [0, 1, 2, 3, 0, 1, 2, 3, 0]


def test_pack_equals_the_projection_on_the_basis_of_each_bin(tmp_path):
    src, out = tmp_path / "src", tmp_path / "out"
    src.mkdir()
    _make_record(src)
    heads = read_record(src, 0)[0]
    bins = np.arange(len(heads)) % 2
    bases = binned_modes(src, 2, bins, 1, 2)
    pack(src, {2: out / "r2", 1: out / "r1"}, bases, bins, 2, block=5)
    assert HEAD.itemsize == 20
    full = np.concatenate([_flux(src, 0)[1], _flux(src, 1)[1]], axis=1)
    for r in (1, 2):
        want = np.empty_like(full)
        for k in range(2):
            u = bases[k][:, :r]
            want[bins == k] = full[bins == k] @ u @ u.T
        got = []
        for pid in range(2):
            h, q = read_rom(out / f"r{r}", pid)
            assert (h["i"] == heads["i"]).all() and np.allclose(h["t"], heads["t"]) and np.allclose(h["dt"], heads["dt"])
            got.append(q)
        assert np.allclose(np.concatenate(got, axis=1), want, atol=1e-6 * np.abs(full).max())


def test_pack_is_much_smaller_than_the_record(tmp_path):
    src, out = tmp_path / "src", tmp_path / "out"
    src.mkdir()
    _make_record(src, n=64, m=40)
    heads = read_record(src, 0)[0]
    bins = np.arange(len(heads)) % 2
    pack(src, {2: out}, binned_modes(src, 2, bins, 1, 2), bins, 2)
    full = sum(p.stat().st_size for p in src.glob("flux_rec.*.bin"))
    assert sum(p.stat().st_size for p in out.glob("flux_rom.*")) < full / 4
