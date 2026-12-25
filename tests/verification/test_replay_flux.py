"""Record/pack/replay on a real level-5 flow (scripts/replay.py uses the same two builds, with MPI).

The exact replay must give the scalars of the coupled run; a looped replay must start every pass from the same
volume fraction (the reset in src/replay.h), and a replay of the packed record with merged steps must stay close
to the replay of the full record.
"""
import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

from scripts import paths
from scripts import replay as rp
from scripts import replay_gate as rg

from tests.conftest import CANONICAL_PARAMS, PROJECT_ROOT

pytestmark = pytest.mark.medium
FLAGS = {"record": ["-DRECORD_FLUX=1"], "replay": ["-DREPLAY_FLUX=1", "-DREC_CHECKSUM=1"]}


def build(tmp, name):
    src = tmp / f"build_{name}"
    shutil.copytree(PROJECT_ROOT / "src", src)
    qcc = shutil.which("qcc") or f"{paths.BASILISK}/qcc"
    out = src / "BioReactor"
    r = subprocess.run([qcc, "-O2", "-w", "-autolink", "-DEXTRA_TRACERS=0", *FLAGS[name], "BioReactor.c", "-o", str(out),
                        f"-L{paths.BASILISK}/gl", "-lglutils", "-lfb_tiny", "-lGL", "-lm"],
                       cwd=src, capture_output=True, text=True, env={**os.environ, "BASILISK": str(paths.BASILISK)})
    assert r.returncode == 0, r.stderr[-3000:]
    return out


def run(binary, folder, params, restart=None):
    folder.mkdir()
    if restart and (restart.parent / "checkpoint.phase").exists():
        shutil.copy(restart.parent / "checkpoint.phase", folder / "checkpoint.phase")
    (folder / "params.json").write_text(json.dumps(params))
    cmd = [str(binary), "params.json"] + ([str(restart)] if restart else [])
    r = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, r.stderr[-3000:]


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("replay")
    record, replay = build(tmp, "record"), build(tmp, "replay")
    period = rg.t_period(CANONICAL_PARAMS)
    base = {**CANONICAL_PARAMS, "fidelity": 5, "n_mix_cycles": 1}
    run(record, tmp / "rec", {**base, "run_id": "rec", "t_end": 2 * period, "n_rec_periods": 1, "rec_dir": "."})
    again = {**base, "t_checkpoint": period, "restart_continue": 1, "n_mix_cycles": 0, "n_rec_periods": 1,
             "replay_scalar_level": 5, "rec_dir": str(tmp / "rec")}
    start = tmp / "rec" / "replay_start.dump"
    run(replay, tmp / "exact", {**again, "run_id": "exact", "t_end": period}, start)
    run(replay, tmp / "loop", {**again, "run_id": "loop", "t_end": 3 * period, "replay_loop": 1}, start)
    subprocess.run([sys.executable, str(PROJECT_ROOT / "scripts" / "rom_pack.py"), str(tmp / "rec"), "1",
                    f"{period:.15f}", "1", "1", "8", "16", str(tmp / "pack")], check=True)
    run(replay, tmp / "rom", {**again, "run_id": "rom", "t_end": 3 * period, "replay_loop": 1,
                              "rec_dir": str(tmp / "pack" / "b8_r16"), "replay_merge": 2}, start)
    run(replay, tmp / "capped", {**again, "run_id": "capped", "t_end": 3 * period, "replay_loop": 1,
                                 "replay_merge": 2, "replay_cfl": 1e-9}, start)
    run(replay, tmp / "released", {**again, "run_id": "released", "t_end": 3 * period, "replay_loop": 1,
                                   "replay_release": 1}, start)
    return tmp


def test_exact_replay_reproduces_the_coupled_scalars(runs):
    a, b = (rg.load_tr_oxy(runs / n / "tr_oxy.dat") for n in ("rec", "exact"))
    d = rg.rel_diff_by_time(a, b, list(range(2, a.shape[1])))
    assert d["n_common"] > 10
    assert max(d["max"].values()) < 1e-6, d["max"]


def test_each_pass_of_the_loop_starts_from_the_same_interface(runs):
    steps = len(rg.read_record(runs / "rec")[0])
    weighted_f = np.loadtxt(runs / "loop" / "rec_checksum.txt")[:, 2]
    assert len(weighted_f) >= 2 * steps
    # not to round-off: vof.h picks the sweep order from the iteration number, and a pass of an odd number of
    # steps starts with the other one. Without the reset the passes differ by far more.
    assert weighted_f[steps] == pytest.approx(weighted_f[0], rel=1e-10)
    np.testing.assert_allclose(weighted_f[steps:2 * steps], weighted_f[:steps], rtol=1e-4)


def test_packed_record_with_merged_steps_stays_close(runs):
    a, b = (rg.load_tr_oxy(runs / n / "tr_oxy.dat") for n in ("loop", "rom"))
    assert b[-1, 1] == pytest.approx(a[-1, 1], rel=1e-2)          # the run ends at the same time
    cols = list(range(2, a.shape[1]))
    np.testing.assert_allclose(b[-1, cols], a[-1, cols], rtol=0.05, atol=0.02 * np.abs(a[:, cols]).max())


def test_a_cfl_limit_below_every_step_stops_all_merging(runs):
    a, b = (rg.load_tr_oxy(runs / n / "tr_oxy.dat") for n in ("loop", "capped"))
    d = rg.rel_diff_by_time(a, b, list(range(2, a.shape[1])))
    assert d["n_common"] > 10
    assert max(d["max"].values()) < 1e-10, d["max"]


def test_a_release_at_the_start_gives_the_dumped_release_back(runs):
    """replay_release drops the scalars of the dump and releases them again: at period 0 nothing may change."""
    a, b = (rg.load_tr_oxy(runs / n / "tr_oxy.dat") for n in ("loop", "released"))
    d = rg.rel_diff_by_time(a, b, [2, 3])
    assert d["n_common"] > 10
    assert max(d["max"].values()) < 1e-6, d["max"]


def test_record_params_restart_from_a_dump_of_the_current_solver(runs):
    """The label of a fresh dump names the forcing; record_params must then add no *_prev keys (the solver refuses
    two sources)."""
    source = json.loads((runs / "rec" / "params.json").read_text())
    label = rp.checkpoint_label(runs / "rec")
    assert "omega_b" in label
    t_ck = rp.checkpoint_time(runs / "rec" / "checkpoint.dump")
    params = rp.record_params(source, "again", t_ck, runs / "again", 1, runs / "build_record" / "BioReactor", label)
    params["rec_dir"] = "."
    run(runs / "build_record" / "BioReactor", runs / "again", params, runs / "rec" / "checkpoint.dump")
