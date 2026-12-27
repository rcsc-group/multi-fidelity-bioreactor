"""Parameters and guards of scripts/replay.py; no solver, no Slurm."""
import json

import numpy as np
import pytest

from scripts import postprocess as pp
from scripts import replay as rp

SOURCE = {"run_id": "src", "fidelity": 8, "geometry": {"a": 0.25, "b": 0.03575, "n": 8.0}, "fill_level": 0.5,
          "n_harmonics": 1, "theta_max": [7.0, 0.0, 0.0], "phi_angular": [0.0, 0.0, 0.0], "omega_b": 3.4,
          "omega_h": 0.0, "amplitude_h": [0.0, 0.0, 0.0], "phi_horizontal": [0.0, 0.0, 0.0], "n_mix_cycles": 80,
          "t_end": 140.0, "next_run_id": "src_seg2", "_run_key": "abc", "_binary": "/old"}


def source_run(tmp_path):
    d = tmp_path / "src"
    d.mkdir()
    (d / "params.json").write_text(json.dumps(SOURCE))
    np.array([50.0]).tofile(d / "checkpoint.dump")
    (d / "checkpoint.phase").write_text(json.dumps({"t": 50.0}))
    return d


def test_record_and_replay_params(tmp_path):
    _, period = pp._t_scales(SOURCE)
    rec = rp.record_params(SOURCE, "x_record", 50.0, tmp_path, 4)
    assert rec["n_rec_periods"] == 4 and rec["n_mix_cycles"] == 1
    assert rec["t_end"] == pytest.approx(5 * period, rel=1e-5)
    assert rec["omega_b_prev"] == SOURCE["omega_b"] and rec["theta_max_prev"] == SOURCE["theta_max"]
    # nothing of the source's bookkeeping: a chain link would submit the source's next segment
    assert "next_run_id" not in rec and "_run_key" not in rec and "restart_continue" not in rec
    rep = rp.replay_params(rec, "x_replay", 30, tmp_path / "pack")
    assert rep["t_checkpoint"] == pytest.approx(50.0 + period)
    assert rep["replay_loop"] == 1 and rep["restart_continue"] == 1 and rep["n_mix_cycles"] == 0
    assert rep["t_end"] == pytest.approx(30 * period) and rep["replay_scalar_level"] == 8
    assert rep["n_rec_periods"] == 4 and rep["rec_dir"] == str(tmp_path / "pack")
    assert rep["replay_merge"] == rp.MERGE and rep["replay_cfl"] == 0.5


def test_dry_run_with_cycles_submits_nothing(tmp_path):
    info = rp.submit(source_run(tmp_path), "x", cycles=12, dry=True)
    assert info["cycles"] == 12 and info["periods"] == 4 and "job_record" not in info


def test_low_angle_warns(tmp_path):
    d = source_run(tmp_path)
    (d / "params.json").write_text(json.dumps({**SOURCE, "theta_max": [2.0, 0.0, 0.0]}))
    with pytest.warns(UserWarning, match="below 2.38"):
        rp.submit(d, "x", cycles=12, dry=True)


def test_length_needs_an_oxygen_curve(tmp_path):
    with pytest.raises(ValueError, match="--cycles"):
        rp.submit(source_run(tmp_path), "x", dry=True)


def test_pack_script_deletes_the_full_record_last(tmp_path):
    s = rp.pack_script(tmp_path / "rec", tmp_path / "pack", tmp_path / "start.dump", 16, 1.5, 4, "64G", "01:00:00",
                       "node1")
    lines = s.strip().splitlines()
    assert "set -euo pipefail" in lines and "#SBATCH --exclude=node1" in lines
    assert lines[-1] == f"rm {tmp_path / 'rec'}/flux_rec.*.bin"
    assert str(rp.PACKER) in lines[-3] and rp.PACKER.exists()


def test_clean_deletes_only_a_record(tmp_path, monkeypatch):
    monkeypatch.setattr(rp, "REC_ROOT", tmp_path)
    (tmp_path / "other").mkdir()
    for name in ("", "other", "..", "missing"):
        with pytest.raises(ValueError):
            rp.clean(name)
    (tmp_path / "x").mkdir()
    (tmp_path / "x" / "flux_rec.0.bin").write_bytes(b"0")
    rp.clean("x")
    assert not (tmp_path / "x").exists() and (tmp_path / "other").exists()
    (tmp_path / "y" / "pack" / "b32_r32").mkdir(parents=True)
    (tmp_path / "y" / "pack" / "b32_r32" / "flux_rom.coef").write_bytes(b"0")
    rp.clean("y")
    assert not (tmp_path / "y").exists()


def test_a_shifted_release_runs_that_much_longer(tmp_path):
    _, period = pp._t_scales(SOURCE)
    rec = rp.record_params(SOURCE, "x_record", 50.0, tmp_path, 4)
    rep = rp.replay_params(rec, "x_replay_r2", 30, tmp_path, release=2)
    assert rep["replay_release"] == 1 and rep["n_mix_cycles"] == 2
    assert rep["t_end"] == pytest.approx(32 * period)
    assert "replay_release" not in rp.replay_params(rec, "x_replay", 30, tmp_path)


def test_combine_is_the_mean_of_the_releases(tmp_path):
    for m, (kla, dtmix) in enumerate([(1.0, 3.0), (3.0, float("nan"))]):
        d = tmp_path / f"x_replay_r{m}"
        d.mkdir()
        (d / "results.json").write_text(json.dumps({"kLa_1T_10": kla, "dtmix_0.50": dtmix}))
    out = rp.combine(tmp_path, "x")
    assert out["kLa_1T_10"] == 2.0 and "dtmix_0.50" not in out          # not all releases have it
    assert json.loads((tmp_path / "x_replay" / "results.json").read_text())["kLa_1T_10"] == 2.0
    with pytest.raises(FileNotFoundError):
        rp.combine(tmp_path, "y")


def test_a_label_with_the_forcing_is_the_only_source(tmp_path):
    old = dict(SOURCE, omega_b_prev=1.0)                      # the source was itself a restart
    rec = rp.record_params(old, "x_record", 50.0, tmp_path, 4, label={"t": 50.0, "omega_b": 3.4})
    assert not [k for k in rec if k.endswith("_prev")]
    assert rp.record_params(old, "x_record", 50.0, tmp_path, 4, label={"t": 50.0})["omega_b_prev"] == SOURCE["omega_b"]


def test_a_source_without_a_label_is_refused_before_anything_is_submitted(tmp_path):
    d = source_run(tmp_path)
    (d / "checkpoint.phase").unlink()
    with pytest.raises(ValueError, match="checkpoint.phase"):
        rp.submit(d, "x", cycles=12, dry=True)
