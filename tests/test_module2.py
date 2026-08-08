"""Unit tests for module2 (GRN inference + RegVelo pipeline orchestration).

Everything that would need flashscenic/regvelo/scvi (or a GPU) runs as a
subprocess in real usage (see `run_pipeline.py`'s module docstring for
why), so these tests mock at the subprocess boundary (`run_step`) and the
file-I/O boundary (`anndata.read_h5ad`) rather than exercising the actual
scientific pipeline.
"""

from pathlib import Path

import pytest

from scdock2.module2_RNAvelocity import core
from scdock2.module2_RNAvelocity import run_pipeline as rp


def test_run_full_pipeline_chains_three_steps_in_order(tmp_path, monkeypatch):
    calls = []

    def fake_run_step(name, cmd):
        calls.append((name, cmd))
        return 1.0

    monkeypatch.setattr(rp, "run_step", fake_run_step)

    result = rp.run_full_pipeline(
        adata="raw.h5ad",
        tf_list_path="tf_list.txt",
        feathers_path=["db1.feather", "db2.feather"],
        motif_path="motifs.tbl",
        species="human",
        output_dir=str(tmp_path),
    )

    step_names = [name for name, _ in calls]
    assert step_names == ["1/3 GRNinference", "2/3 processDataAddGRN", "3/3 RegVelo_analysis"]

    grn_cmd = calls[0][1]
    assert "--feathers_path" in grn_cmd
    assert "db1.feather" in grn_cmd and "db2.feather" in grn_cmd

    process_cmd = calls[1][1]
    assert "--processing" in process_cmd  # default processing=True

    regvelo_cmd = calls[2][1]
    assert "--class_key" in regvelo_cmd and "CellClass" in regvelo_cmd  # default class_key

    assert result["grn_parquet"].endswith("regulon_mat_processed_all_regulons.parquet")
    assert result["processed_adata"].endswith("adata_processed_velo.h5ad")
    assert result["output_adata"].endswith("adata_regvelo_output.h5ad")
    assert set(result["timings"]) == {"GRNinference", "processDataAddGRN", "RegVelo_analysis"}
    assert result["total_elapsed"] >= 0


def test_run_full_pipeline_passes_through_no_processing_flag(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(rp, "run_step", lambda name, cmd: calls.append(cmd) or 0.0)

    rp.run_full_pipeline(
        adata="raw.h5ad",
        tf_list_path="tf_list.txt",
        feathers_path=["db1.feather"],
        motif_path="motifs.tbl",
        species="human",
        output_dir=str(tmp_path),
        processing=False,
    )

    assert "--no-processing" in calls[1]


def test_run_step_raises_instead_of_exiting_process(monkeypatch):
    class FakeCompletedProcess:
        returncode = 1

    monkeypatch.setattr(rp.subprocess, "run", lambda cmd: FakeCompletedProcess())

    with pytest.raises(RuntimeError):
        rp.run_step("some step", ["false"])


def test_identify_candidate_targets_not_implemented_yet():
    with pytest.raises(NotImplementedError):
        core.identify_candidate_targets(adata=None, config={})


def test_run_falls_back_to_empty_list_and_logs_warning(tmp_path, monkeypatch, caplog):
    class FakeAdata:
        def write_h5ad(self, path):
            Path(path).touch()

    class FakeAD:
        @staticmethod
        def read_h5ad(path):
            return object()

    fake_result = {
        "grn_parquet": "grn.parquet",
        "processed_adata": "processed.h5ad",
        "output_adata": str(tmp_path / "adata_regvelo_output.h5ad"),
        "timings": {},
        "total_elapsed": 0.0,
    }
    monkeypatch.setattr(core, "run_full_pipeline", lambda **kwargs: fake_result)
    monkeypatch.setattr(core, "ad", FakeAD())

    config = {
        "output_dir": str(tmp_path),
        "grn": {
            "tf_list_path": "tf_list.txt",
            "feathers_path": ["db1.feather"],
            "motif_path": "motifs.tbl",
            "species": "human",
        },
    }

    with caplog.at_level("WARNING"):
        result = core.run(FakeAdata(), config)

    assert result == []
    assert "not implemented yet" in caplog.text
