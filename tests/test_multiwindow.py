"""inamd tasks map / inamd pool: multi-window bookkeeping."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from namd_launcher.errors import ConfigurationError, SafetyError
from namd_launcher.multiwindow import pool_tau, task_to_window_step, window_step_to_task

from ._helpers import run_cli


def test_task_map_matches_pd045() -> None:
    kw = {"windows": 15, "block": 10, "extra": 2}
    assert task_to_window_step(0, **kw) == (0, 0)
    assert task_to_window_step(37, **kw) == (3, 7)
    assert task_to_window_step(149, **kw) == (14, 9)
    assert task_to_window_step(150, **kw) == (0, 10)
    assert task_to_window_step(164, **kw) == (14, 10)
    assert task_to_window_step(165, **kw) == (0, 11)
    assert task_to_window_step(179, **kw) == (14, 11)
    with pytest.raises(ConfigurationError, match="0-179"):
        task_to_window_step(180, **kw)
    for task in range(180):
        assert window_step_to_task(*task_to_window_step(task, **kw), **kw) == task
    with pytest.raises(ConfigurationError):
        window_step_to_task(0, 12, **kw)


def test_task_map_cli(tmp_path: Path) -> None:
    code, payload, _ = run_cli(["tasks", "map", "--windows", "4", "--extra", "2", "--task", "45"], cwd=tmp_path)
    assert code == 0 and payload == {"task": 45, "window": 1, "step": 11}
    code, payload, _ = run_cli(["tasks", "map", "--windows", "4", "--window", "2", "--step", "9"], cwd=tmp_path)
    assert payload["task"] == 29


def _fit(root: Path, name: str, tau: float, r2: float = 0.99, unit: str = "ns", skipped: int = 0) -> Path:
    d = root / name / "namd"
    d.mkdir(parents=True)
    data = {"tau": tau, "tau_unit": unit, "r_squared": r2, "skipped_incomplete": [{}] * skipped}
    (d / "shprop_fit.json").write_text(json.dumps(data), encoding="utf-8")
    return root / name


def test_pool_tau(tmp_path: Path) -> None:
    dirs = [_fit(tmp_path, f"w{i}", tau) for i, tau in enumerate((1000.0, 2000.0, 3000.0))]
    r = pool_tau(dirs)
    assert r["windows"] == 3 and r["tau_unit"] == "ns" and r["tau_mean"] == 2000.0
    assert r["tau_sd"] == 1000.0 and r["tau_se"] == round(1000 / math.sqrt(3), 6)
    assert r["status"] == "PASS" and len(r["per_window"]) == 3


def test_pool_warns_and_refuses(tmp_path: Path) -> None:
    a = _fit(tmp_path, "a", 1.0, r2=0.8)
    b = _fit(tmp_path, "b", 2.0, skipped=2)
    r = pool_tau([a, b / "namd" / "shprop_fit.json"])
    assert r["status"] == "WARN" and len(r["notes"]) == 2
    with pytest.raises(SafetyError, match="at least two"):
        pool_tau([a])
    c = _fit(tmp_path, "c", 3.0, unit="ps")
    with pytest.raises(SafetyError, match="units"):
        pool_tau([a, c])
    with pytest.raises(SafetyError, match="missing"):
        pool_tau([a, tmp_path / "nope"])


def test_pool_cli(tmp_path: Path) -> None:
    _fit(tmp_path, "w1", 10.0)
    _fit(tmp_path, "w2", 30.0)
    code, payload, _ = run_cli(["pool", "w1", "w2", "--out", "pooled.json"], cwd=tmp_path)
    assert code == 0 and payload["tau_mean"] == 20.0
    code, _, err = run_cli(["pool", "w1", "w2", "--out", "pooled.json"], cwd=tmp_path)
    assert code == 2 and "never overwritten" in err
