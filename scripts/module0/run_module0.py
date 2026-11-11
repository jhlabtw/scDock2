#!/usr/bin/env python
"""module0: fastq -> kb-python quantification (spliced/unspliced AnnData).

Scope is deliberately narrow — module0 is *only* the kb-python
quantification step. QC/normalize/clustering live in module1
(`run_module1.py`), which does the actual single-cell analysis on the
AnnData this produces.

Mirrors the manually-verified workflow this was built from:

  1. `kb ref --workflow nac ...`   — build the kallisto|bustools "nac"
     (nascent + cDNA) index once from a genome FASTA + GTF (e.g. the 10x
     Cell Ranger ARC GRCh38-2020-A reference). Skipped if the index
     already exists.
  2. `kb count --workflow nac --h5ad --cellranger ...` per sample — quantify
     spliced ("cdna")/unspliced ("nascent") reads straight from raw
     `fastq.gz` into an AnnData with spliced/unspliced layers, which is
     what scVelo/RegVelo need downstream (module2).
  3. Load + concatenate each sample's `.h5ad` into one AnnData tagged by
     `.obs["sample"]`.

Steps 1-2 shell out to the `kb` CLI (from the `kb-python` package) instead
of calling its internal Python API, so the exact commands stay identical
to the ones that were manually run and confirmed to work — see the repo
root `README.md` for the one-time reference/example-data download steps
that need to happen before this runs.

Example:
    python run_module0.py --config configs/module0_config.yaml -o module0_raw.h5ad
"""

from __future__ import annotations

import argparse
import logging
import subprocess
from pathlib import Path
from typing import Any

import anndata as ad
import yaml

logger = logging.getLogger(__name__)


def _p(path: str | Path) -> Path:
    """Resolve a config path: expand `~` and env vars.

    Needed because commands are built as argv lists (no shell involved),
    so `~/scDock2/...` in a YAML config would otherwise be passed to `kb`
    literally instead of being expanded to the user's home directory.
    """
    return Path(str(path)).expanduser()


def _run(cmd: list[str], *, log_path: Path | None = None) -> None:
    """Run a subprocess, streaming its combined stdout/stderr to the logger
    (and optionally teeing it to a log file, like the original `tee` calls).
    """
    logger.info("Running: %s", " ".join(cmd))
    lines: list[str] = []
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
        assert proc.stdout is not None
        for line in proc.stdout:
            logger.debug(line.rstrip())
            lines.append(line)
        returncode = proc.wait()

    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text("".join(lines))

    if returncode != 0:
        raise RuntimeError(f"Command failed (exit {returncode}): {' '.join(cmd)}")


def build_reference_index(config: dict[str, Any]) -> Path:
    """`kb ref --workflow nac ...` — build the kallisto|bustools nac index.

    Skipped (by default) if `index_path` already exists, so re-running the
    pipeline doesn't rebuild a multi-hour index every time.

    Expected `config` keys: `genome_fasta`, `gtf`, `index_path`, `t2g_path`,
    `cdna_fa`, `nascent_fa`, `t2c_cdna`, `t2c_nascent`; optional:
    `workflow` (default "nac"), `tmp_dir`, `keep_tmp`, `verbose`,
    `skip_if_index_exists` (default True), `log_path`.
    """
    index_path = _p(config["index_path"])
    if index_path.exists() and config.get("skip_if_index_exists", True):
        logger.info("Reference index already exists at %s, skipping `kb ref`.", index_path)
        return index_path

    cmd = [
        "kb",
        "ref",
        "--tmp",
        str(_p(config.get("tmp_dir", "./tmp_kb_ref"))),
        *(["--keep-tmp"] if config.get("keep_tmp", False) else []),
        *(["--verbose"] if config.get("verbose", True) else []),
        "--workflow",
        config.get("workflow", "nac"),
        "-i",
        str(index_path),
        "-g",
        str(_p(config["t2g_path"])),
        "-f1",
        str(_p(config["cdna_fa"])),
        "-f2",
        str(_p(config["nascent_fa"])),
        "-c1",
        str(_p(config["t2c_cdna"])),
        "-c2",
        str(_p(config["t2c_nascent"])),
        str(_p(config["genome_fasta"])),
        str(_p(config["gtf"])),
    ]
    log_path = _p(config["log_path"]) if "log_path" in config else None
    _run(cmd, log_path=log_path)
    return index_path


def run_kb_count(
    sample: dict[str, Any], reference: dict[str, Any], config: dict[str, Any]
) -> Path:
    """`kb count --workflow nac --h5ad --cellranger ...` for one sample.

    Parameters
    ----------
    sample    : `{"name": str, "fastqs": [R1, R2, ...], "output_dir": str}`.
                `fastqs` must already be in the order `kb count` expects
                (R1/R2 pairs, one pair per lane, e.g.
                `[L001_R1, L001_R2, L002_R1, L002_R2]`).
    reference : the `reference` config (for `index_path`, `t2g_path`,
                `t2c_cdna`, `t2c_nascent`).
    config    : the `kb_count` config (technology, filter, threads, memory,
                workflow, h5ad/cellranger flags, ...).

    Returns
    -------
    Path to the `.h5ad` file `kb count` produced for this sample.
    """
    output_dir = _p(sample["output_dir"])
    cmd = [
        "kb",
        "count",
        "--tmp",
        str(output_dir / "tmp_kb_count"),
        *(["--keep-tmp"] if config.get("keep_tmp", False) else []),
        *(["--verbose"] if config.get("verbose", False) else []),
        "--workflow",
        config.get("workflow", "nac"),
        *(["--h5ad"] if config.get("h5ad", True) else []),
        *(["--cellranger"] if config.get("cellranger", True) else []),
        "--sum",
        config.get("sum", "total"),
        "-i",
        str(_p(reference["index_path"])),
        "-g",
        str(_p(reference["t2g_path"])),
        "-x",
        config.get("technology", "10xv2"),
        "-c1",
        str(_p(reference["t2c_cdna"])),
        "-c2",
        str(_p(reference["t2c_nascent"])),
        "-o",
        str(output_dir),
        *(["--filter", config["filter"]] if config.get("filter") else []),
        "-t",
        str(config.get("threads", 8)),
        "-m",
        str(config.get("memory", "16G")),
        *[str(_p(f)) for f in sample["fastqs"]],
    ]
    log_path = (
        _p(config["log_dir"]) / f"kb_count_{sample['name']}.log"
        if "log_dir" in config
        else None
    )
    _run(cmd, log_path=log_path)
    return find_h5ad_output(output_dir, filtered=bool(config.get("filter")))


def find_h5ad_output(output_dir: Path, *, filtered: bool) -> Path:
    """Locate the `.h5ad` `kb count --h5ad` writes.

    The exact filename depends on the `--filter`/`--h5ad` combination and
    kb-python version, so check the known candidate locations rather than
    hardcoding one.
    """
    candidates = [output_dir / "counts_filtered" / "adata.h5ad"] if filtered else []
    candidates += [
        output_dir / "counts_unfiltered" / "adata.h5ad",
        output_dir / "adata.h5ad",
    ]
    for path in candidates:
        if path.exists():
            return path
    raise FileNotFoundError(
        f"Could not find kb count's .h5ad output under {output_dir}; "
        f"checked: {[str(c) for c in candidates]}"
    )


def load_raw_data(h5ad_path: Path) -> Any:
    """Read one sample's quantified AnnData."""
    return ad.read_h5ad(h5ad_path)


def concat_samples(sample_adatas: dict[str, Any]) -> Any:
    """Concatenate one AnnData per sample into one, tagging `.obs['sample']`."""
    return ad.concat(sample_adatas, label="sample", index_unique="-")


def attach_gene_symbols(adata: Any, t2g_path: str | Path) -> Any:
    """Promote gene symbols to `adata.var_names`, keeping the Ensembl ID in `adata.var["gene_id"]`.

    `kb count --h5ad` indexes `.var` by the bare (versioned) Ensembl gene ID, e.g.
    "ENSG00000243485.5", with no other `.var` columns — fine for kb-python itself, but
    every real downstream consumer works on gene symbols: module1's scType annotation
    matches marker genes by symbol (an Ensembl ID matches nothing, silently zeroing every
    cell type's score rather than raising), and module2's GRNinference.py already has to
    detect and convert Ensembl IDs itself (`if "ENSG" in adata.var_names[0]:`, via a
    `mygene` web lookup) because it can't assume this was done upstream.

    `reference.t2g_path` (transcript -> gene ID -> gene symbol, written by `kb ref`) already
    has this mapping on disk, in the same ID format `kb count` used to build `.var_names` —
    no version-stripping or network call needed, unlike module2's `mygene` fallback for
    inputs that skip this step. A gene with no symbol in `t2g_path` keeps its Ensembl ID
    rather than being dropped, so nothing here can shrink `adata.n_vars`.
    """
    gene_id_to_symbol: dict[str, str] = {}
    with open(_p(t2g_path)) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 3:
                gene_id_to_symbol.setdefault(fields[1], fields[2])

    adata.var["gene_id"] = adata.var_names.astype(str)
    adata.var_names = [gene_id_to_symbol.get(g, g) for g in adata.var["gene_id"]]
    adata.var_names_make_unique()

    n_mapped = sum(1 for g in adata.var["gene_id"] if g in gene_id_to_symbol)
    logger.info(
        "Mapped %d/%d genes to symbols via %s (unmapped genes keep their Ensembl ID).",
        n_mapped, adata.n_vars, t2g_path,
    )
    return adata


def quantifyRNA(config: dict[str, Any]) -> Any:
    """module0's entry point.

    Expected `config`: `reference` (kb ref params) + `kb_count` (kb count
    params + a `samples` list) — see `configs/module0_config.yaml`.

    Returns
    -------
    The raw, concatenated (spliced/unspliced-quantified, un-QC'd) AnnData
    to hand off to module1 (`run_module1.py`) for the actual single-cell
    analysis. `var_names` are gene symbols (see `attach_gene_symbols`), not
    the raw Ensembl IDs `kb count` itself writes.
    """
    reference_cfg = config["reference"]
    build_reference_index(reference_cfg)

    kb_count_cfg = config["kb_count"]
    sample_adatas = {}
    for sample in kb_count_cfg["samples"]:
        h5ad_path = run_kb_count(sample, reference_cfg, kb_count_cfg)
        sample_adatas[sample["name"]] = load_raw_data(h5ad_path)

    adata = concat_samples(sample_adatas)
    return attach_gene_symbols(adata, reference_cfg["t2g_path"])


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="module0: fastq -> kb-python quantification (spliced/unspliced AnnData)."
    )
    parser.add_argument(
        "--config", required=True,
        help="Path to module0's config YAML (`reference` + `kb_count` sections, "
        "see configs/module0_config.yaml).",
    )
    parser.add_argument(
        "-o", "--output", required=True,
        help="Path to write the concatenated output .h5ad to.",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable debug-level logging.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    with open(args.config) as f:
        config = yaml.safe_load(f) or {}

    adata = quantifyRNA(config)

    output_path = _p(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(output_path)
    logger.info(
        "module0 done. Wrote %s (%d cells x %d genes; obs['sample'] = %s)",
        output_path, adata.n_obs, adata.n_vars, sorted(adata.obs["sample"].unique()),
    )


if __name__ == "__main__":
    main()
