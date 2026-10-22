# Example: Run the Full Pipeline

This example runs all four modules in one command, from raw fastq files to
docking. module3 docks the proteins found by module1.

<!-- TODO: add a sentence about the example dataset (what it is, which tissue, which species). -->

## What you need

- **The example fastq files and the reference.** See the one-time setup in the
  [Module 0 Tutorial](module0.md#one-time-setup-reference--example-data).
- **Everything the other modules need**, listed in
  [Before you start](../getting-started/quick-start.md#before-you-start):
  Docker and a GPU for module1, the GRN inference files for module2, and an
  NGC API key and a folder of ligands for module3.

## Step 1: Set the configs

The example data uses the human GRCh38 reference, but the module1 defaults are
for mouse kidney data. Set these in the configs under `configs/`:

| Module | What to set |
|---|---|
| module0 | The paths of the reference and your fastq files, in `reference` and `kb_count.samples`. |
| module1 | `Load_QC_species: "human"`, `Run_LIANA_resource: "consensus"`, and `Markers_Annotation_tissue_type` for your tissue. |
| module2 | `species: human`, and the paths of the three GRN inference files. |
| module3 | `DRUG_FOLDER`, and `NGC_API_KEY` (or export it as an environment variable). |

<!-- TODO: say which tissue to use for Markers_Annotation_tissue_type, and which ligand folder to use for DRUG_FOLDER. -->

See the [Configuration Reference](../configuration.md) for what each setting
does.

## Step 2: Run the pipeline

```bash
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

## Check the results

Everything is saved under `outputs/run1`. For the full list of files, see the
[Output Layout](../getting-started/quick-start.md#output-layout).

<!-- TODO: walk through the module1 output, file by file. -->
<!-- TODO: module0, module2 and module3 outputs. -->

## Next

To run only module1 and module3, see
[Example: Run Module 1 and Module 3 Only](example-module1-module3.md).
