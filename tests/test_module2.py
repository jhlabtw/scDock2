"""Unit tests for module2 (GRN inference + RegVelo pipeline orchestration).

Everything that would need flashscenic/regvelo/scvi (or a GPU) runs as a
subprocess in real usage (see `run_pipeline.py`'s module docstring for
why), so these tests mock at the subprocess boundary (`run_step`) rather
than exercising the actual scientific pipeline. `identify_candidate_targets`
just reads a CSV, so it's exercised directly against a real temp file
instead of being mocked.
"""

from pathlib import Path

import pytest

from scdock2.module2_RNAvelocity import core
from scdock2.module2_RNAvelocity import run_pipeline as rp


def test_run_full_pipeline_chains_four_steps_in_order(tmp_path, monkeypatch):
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
    assert step_names == [
        "1/4 GRNinference",
        "2/4 processDataAddGRN",
        "3/4 RegVelo_analysis",
        "4/4 KeyTFidentification",
    ]

    grn_cmd = calls[0][1]
    assert "--feathers_path" in grn_cmd
    assert "db1.feather" in grn_cmd and "db2.feather" in grn_cmd

    process_cmd = calls[1][1]
    assert "--processing" in process_cmd  # default processing=True

    regvelo_cmd = calls[2][1]
    assert "--class_key" in regvelo_cmd and "CellClass" in regvelo_cmd  # default class_key

    key_tf_cmd = calls[3][1]
    assert "--GRN" in key_tf_cmd and "--adata" in key_tf_cmd
    assert "--top_n" not in key_tf_cmd  # default top_n_tfs=None keeps all identified TFs

    assert result["grn_parquet"].endswith("regulon_mat_processed_all_regulons.parquet")
    assert result["processed_adata"].endswith("adata_processed_velo.h5ad")
    assert result["output_adata"].endswith("adata_regvelo_output.h5ad")
    assert result["key_tf_table"].endswith("key_TF_table.csv")
    assert set(result["timings"]) == {
        "GRNinference", "processDataAddGRN", "RegVelo_analysis", "KeyTFidentification",
    }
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


def test_identify_candidate_targets_loads_key_tf_table(tmp_path):
    key_tf_csv = tmp_path / "key_TF_table.csv"
    key_tf_csv.write_text(
        "gene_name,out_degree,degrees,average_expression\n"
        "TF1,10,15,2.5\n"
        "TF2,8,12,1.1\n"
    )

    candidates = core.identify_candidate_targets(key_tf_csv)

    assert candidates == [
        {"gene_name": "TF1", "out_degree": 10, "degrees": 15, "average_expression": 2.5},
        {"gene_name": "TF2", "out_degree": 8, "degrees": 12, "average_expression": 1.1},
    ]


def test_run_returns_ranked_candidates_and_logs_info(tmp_path, monkeypatch, caplog):
    class FakeAdata:
        def write_h5ad(self, path):
            Path(path).touch()

    key_tf_csv = tmp_path / "key_TF_table.csv"
    key_tf_csv.write_text(
        "gene_name,out_degree,degrees,average_expression\n"
        "TF1,10,15,2.5\n"
    )

    fake_result = {
        "grn_parquet": "grn.parquet",
        "processed_adata": "processed.h5ad",
        "output_adata": str(tmp_path / "adata_regvelo_output.h5ad"),
        "key_tf_table": str(key_tf_csv),
        "timings": {},
        "total_elapsed": 0.0,
    }
    monkeypatch.setattr(core, "run_full_pipeline", lambda **kwargs: fake_result)

    config = {
        "output_dir": str(tmp_path),
        "grn": {
            "tf_list_path": "tf_list.txt",
            "feathers_path": ["db1.feather"],
            "motif_path": "motifs.tbl",
            "species": "human",
        },
    }

    with caplog.at_level("INFO"):
        result = core.run(FakeAdata(), config)

    assert result == [
        {"gene_name": "TF1", "out_degree": 10, "degrees": 15, "average_expression": 2.5},
    ]
    assert "module2 identified 1 candidate TFs" in caplog.text
