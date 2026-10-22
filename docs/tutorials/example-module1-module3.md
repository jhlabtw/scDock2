# Example: Run Module 1 and Module 3 Only

This example starts from a raw count matrix you already have. module1
analyzes it and finds the candidate proteins, and module3 docks them. module0
and module2 are skipped.

<!-- TODO: add a sentence about the example data (what it is, which tissue, which species). -->

## What you need

- **A raw count matrix.** module1 reads several formats, see
  [What you need](module1.md#what-you-need) in the Module 1 Tutorial.
- **Docker and a GPU** for module1.
- **An NGC API key and a folder of ligands** for module3, see
  [Before you start](../getting-started/quick-start.md#before-you-start).

## Step 1: Set the configs

module0 doesn't run, so module1 reads its input from its own config. The
module1 defaults are for mouse kidney data, so set them for your data too.

| Module | What to set |
|---|---|
| module1 | `Load_QC_input_files` and `Load_QC_input_type` for your data, and `Load_QC_species`, `Run_LIANA_resource` and `Markers_Annotation_tissue_type` to match it. |
| module3 | `DRUG_FOLDER`, and `NGC_API_KEY` (or export it as an environment variable). You don't need `PROJECT_FOLDER`, because it is built from module1's results. |

See the [Configuration Reference](../configuration.md) for what each setting
does.

## Step 2: Run module1 and module3

```bash
python scripts/run_pipeline.py \
    --module 1,3 \
    --module1_config configs/module1_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run2
```

module3 docks the proteins in module1's `docking_protein_list.txt`. The
pipeline copies it into module3's project folder for you.

## Check the results

Everything is saved under `outputs/run2`. For the full list of files, see the
[Output Layout](../getting-started/quick-start.md#output-layout).

<!-- TODO: module1 output. Link to the full-pipeline example's walkthrough instead of repeating it, and cover only what is different here. -->
<!-- TODO: module3 output. -->

## Next

To run all four modules, see
[Example: Run the Full Pipeline](example-full-pipeline.md).
