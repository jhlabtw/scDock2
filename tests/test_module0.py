"""Unit tests for module0 (fastq -> spliced/unspliced-quantified AnnData
via kb-python). Scope is quantification only — QC/normalize/cluster live
in module1.

`build_reference_index` / `run_kb_count` shell out to the `kb` CLI, so
they're tested by mocking `core._run` rather than actually invoking
kb-python — these tests check the orchestration/argv-building, not
kb-python itself.
"""

from pathlib import Path

import pytest

from scdock2.module0_RNAquantification import core


def test_p_expands_user_home():
    assert str(core._p("~/foo")).startswith(str(Path.home()))


def test_build_reference_index_skips_if_exists(tmp_path, monkeypatch):
    index_path = tmp_path / "nac_index.idx"
    index_path.touch()

    called = False

    def fake_run(cmd, **kwargs):
        nonlocal called
        called = True

    monkeypatch.setattr(core, "_run", fake_run)

    result = core.build_reference_index({"index_path": str(index_path)})

    assert result == index_path
    assert called is False


def test_build_reference_index_runs_kb_ref_when_missing(tmp_path, monkeypatch):
    index_path = tmp_path / "nac_index.idx"
    captured_cmd = {}

    def fake_run(cmd, **kwargs):
        captured_cmd["cmd"] = cmd

    monkeypatch.setattr(core, "_run", fake_run)

    core.build_reference_index(
        {
            "index_path": str(index_path),
            "t2g_path": "t2g.txt",
            "cdna_fa": "cdna.fa",
            "nascent_fa": "nascent.fa",
            "t2c_cdna": "t2c_cdna.txt",
            "t2c_nascent": "t2c_nascent.txt",
            "genome_fasta": "genome.fa",
            "gtf": "genes.gtf",
        }
    )

    cmd = captured_cmd["cmd"]
    assert cmd[:2] == ["kb", "ref"]
    assert "--workflow" in cmd and "nac" in cmd
    assert str(index_path) in cmd


def test_run_kb_count_builds_expected_argv(tmp_path, monkeypatch):
    captured_cmd = {}

    def fake_run(cmd, **kwargs):
        captured_cmd["cmd"] = cmd

    monkeypatch.setattr(core, "_run", fake_run)
    monkeypatch.setattr(core, "find_h5ad_output", lambda output_dir, filtered: Path("adata.h5ad"))

    sample = {
        "name": "SRR000",
        "output_dir": str(tmp_path / "SRR000"),
        "fastqs": ["r1.fastq.gz", "r2.fastq.gz"],
    }
    reference = {
        "index_path": "nac_index.idx",
        "t2g_path": "t2g.txt",
        "t2c_cdna": "t2c_cdna.txt",
        "t2c_nascent": "t2c_nascent.txt",
    }

    core.run_kb_count(sample, reference, {"technology": "10xv2", "filter": "bustools"})

    cmd = captured_cmd["cmd"]
    assert cmd[:2] == ["kb", "count"]
    assert "-x" in cmd and "10xv2" in cmd
    assert "--filter" in cmd and "bustools" in cmd
    assert "r1.fastq.gz" in cmd and "r2.fastq.gz" in cmd


def test_find_h5ad_output_prefers_filtered(tmp_path):
    unfiltered = tmp_path / "counts_unfiltered" / "adata.h5ad"
    unfiltered.parent.mkdir(parents=True)
    unfiltered.touch()

    assert core.find_h5ad_output(tmp_path, filtered=False) == unfiltered

    filtered = tmp_path / "counts_filtered" / "adata.h5ad"
    filtered.parent.mkdir(parents=True)
    filtered.touch()

    assert core.find_h5ad_output(tmp_path, filtered=True) == filtered


def test_find_h5ad_output_raises_when_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        core.find_h5ad_output(tmp_path, filtered=False)


def test_run_requires_reference_key():
    with pytest.raises(KeyError):
        core.quantifyRNA({})
