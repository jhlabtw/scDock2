"""Integration test: does `run_pipeline` wire module0~3 together correctly.

Mocks every module's `run()` so this stays fast and GPU-free — it checks
the plumbing in pipeline.py, not any module's actual algorithm (that's
what test_module0..3.py are for).
"""

from scdock2 import pipeline
from scdock2.config import Config


def test_dry_run_skips_modules_but_validates_config(tmp_path, monkeypatch):
    input_file = tmp_path / "input.h5ad"
    input_file.touch()
    output_dir = tmp_path / "out"

    config = Config(input_path=input_file, output_dir=output_dir)

    result = pipeline.run_pipeline(config, dry_run=True)

    assert result is None
    assert output_dir.exists()  # ensure_dir ran before the dry-run short-circuit


def test_full_run_calls_modules_in_order(tmp_path, monkeypatch):
    input_file = tmp_path / "input.h5ad"
    input_file.touch()
    output_dir = tmp_path / "out"
    config = Config(input_path=input_file, output_dir=output_dir)

    call_order = []

    monkeypatch.setattr(
        pipeline, "run_module0", lambda cfg: call_order.append("module0") or "adata"
    )
    monkeypatch.setattr(
        pipeline, "run_module1", lambda adata, cfg: call_order.append("module1") or ["job"]
    )
    monkeypatch.setattr(
        pipeline, "run_module2", lambda jobs, cfg: call_order.append("module2") or ["result"]
    )
    monkeypatch.setattr(
        pipeline, "run_module3", lambda results, cfg: call_order.append("module3") or "ranked"
    )

    result = pipeline.run_pipeline(config, dry_run=False)

    assert call_order == ["module0", "module1", "module2", "module3"]
    assert result == "ranked"
