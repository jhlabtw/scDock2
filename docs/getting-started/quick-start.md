# Quick Start

## Running a single module

For example, running only module1:

```bash
python scripts/module1/run_module1.py -i module0_raw.h5ad -o module1_processed.h5ad \
    --config configs/module1_config.yaml
```

Full flags for every script are in `--help` (e.g. `python scripts/module0/run_module0.py --help`).

## Running module0~3 in one go with run_pipeline.py

module3 needs an NGC API key — fill in `NGC_API_KEY`/`DRUG_FOLDER` in
`configs/module3_config.yaml`, or just `export NGC_API_KEY=<your key>` (see
[Installation](installation.md)).

```bash
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

## Stopping partway through

To stop after module2 (getting `key_TF_table.csv`), select only `0,1,2` with
`--module` and skip `--module3_config`:

```bash
python scripts/run_pipeline.py \
    --module 0,1,2 \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --output_dir outputs/run1
```

`--module` controls which modules run (space- and/or comma-separated, e.g.
`--module 0 1 2 3` or `--module 1,2`; omit it to run all four, chained the
same way as before). Selected modules always run in 0→1→2→3 order. If the
first selected module isn't immediately preceded by the previous one (e.g.
running only `--module 1,2` or `--module 3`), its input is **not**
auto-wired from the previous step's output — instead it reads from that
module's own `--moduleN_config` (the same as running it standalone). module3
is a special case: what it actually consumes is module1's output, not the
module right before it (module2), so whenever `--module` doesn't include
module1, you must set `PROJECT_FOLDER` in `--module3_config` yourself
(`NGC_API_KEY`/`DRUG_FOLDER` are always required regardless of module1):

```bash
# Continuing from an existing module1_processed.h5ad into module2 and module3:
# First point configs/module2_config.yaml's `adata` at that file, and set
# configs/module3_config.yaml's `PROJECT_FOLDER` to a folder that already has
# protein_list.txt in it (since module1 isn't in this selection, it won't be
# built for you), then run:
python scripts/run_pipeline.py \
    --module 2,3 \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

| First selected module | What to set in its config |
| ------ | ---- |
| module1 | `Load_QC_input_files` (+ `Load_QC_input_type`, which must now be set explicitly to one of `h5ad`/`10x`/`multi10x`/`h5`/`txt` — omitting it raises an error instead of silently defaulting to `multi10x`), see the [Configuration Reference](../configuration.md) |
| module2 | `adata`, see the [Configuration Reference](../configuration.md) |
| module3 (and module1 isn't in this `--module` selection) | `PROJECT_FOLDER`, see the [Configuration Reference](../configuration.md) |

## One-time setup module0 needs (reference + example data)

module0 uses [kb-python](https://www.kallistobus.tools/) (`kb ref` / `kb count`,
`--workflow nac`) to quantify raw fastq files. Before running the pipeline you
need to download the reference and (if using the example paths built into
`configs/module0_config.yaml`) the example dataset — these are one-time
downloads that the pipeline doesn't repeat on every run. Full steps are in the
[Module 0 Tutorial](../tutorials/module0.md).

## Next

- To understand what each module actually does: read the
  [Pipeline Overview](../pipeline-overview.md) or the matching Tutorial.
- To see what files a run produces: check the [Output Layout](../outputs.md).
