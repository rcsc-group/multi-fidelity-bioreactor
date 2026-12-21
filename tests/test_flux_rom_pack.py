"""The compact ROM format: packed files read back (as src/replay.h reads them) give the projected record."""

import numpy as np

from scripts.replay_gate import read_record, step_flux
from scripts.replay_gate_f3.flux_rom_pack import HEAD, pack, read_rom
from scripts.replay_gate_f3.flux_rom_write import load_steps, modes_from_gram, write_projected
from tests.test_flux_rom_write import _make_record


def test_pack_equals_projected_record(tmp_path):
    src, a, b = tmp_path / "src", tmp_path / "a", tmp_path / "b"
    src.mkdir()
    _make_record(src)
    snap, heads, n = load_steps(src, 2, 99.0)
    ur = modes_from_gram(snap, 3)
    write_projected(src, a, ur, 3, 2, len(heads), block=5)
    pack(src, b, ur, 3, 2, len(heads), block=5)
    assert HEAD.itemsize == 20
    for pid in range(2):
        ha, ma, na = read_record(a, pid)
        hb, q = read_rom(b, pid)
        assert (hb["i"] == ha["i"]).all() and np.allclose(hb["t"], ha["t"]) and np.allclose(hb["dt"], ha["dt"])
        for k in range(len(ha)):
            assert np.allclose(q[k], step_flux(ma, k, na), atol=1e-12)


def test_pack_is_much_smaller_than_the_record(tmp_path):
    src, b = tmp_path / "src", tmp_path / "b"
    src.mkdir()
    _make_record(src, n=64, m=40)
    snap, heads, n = load_steps(src, 2, 99.0)
    ur = modes_from_gram(snap, 2)
    pack(src, b, ur, 2, 2, len(heads))
    full = sum(p.stat().st_size for p in src.glob("flux_rec.*.bin"))
    rom = sum(p.stat().st_size for p in b.glob("flux_rom.*"))
    assert rom < full / 4
