# scDock2

GPU-accelerated drug candidate prediction from single-cell RNA-seq data.

scDock2 rebuilds [scDock](https://github.com/Andrewneteye4343/scDock) for the
GPU. Starting from raw fastq files, it quantifies and analyzes the cells, finds
the ligands and receptors that cell types use to communicate, and docks a drug
library against those proteins, ending with a ranked list of drug candidates
for each protein.

What is new in scDock2 is module2: it infers a gene regulatory network,
computes GRN-informed RNA velocity and ranks the key transcription factors,
which you can also dock. Key TFs are found either from how active each TF's
regulon is in the cells, or by knocking each TF out in silico and measuring
how the cells' fates change.

**Full documentation (installation, tutorials, configuration): [scdock2.readthedocs.io](https://scdock2.readthedocs.io/en/latest/)**

## Pipeline

![scDock2 pipeline overview](docs/_static/scdock2_flowchart.png)

The pipeline has four modules. Each one reads files and writes files, so you
can run any module on its own or chain them with `scripts/run_pipeline.py`.

| Module | What it does | Main tools |
|---|---|---|
| module0 | Quantifies raw fastq files into spliced and unspliced counts | [kb-python](https://www.kallistobus.tools/) |
| module1 | QC, clustering, cell type annotation and cell-cell communication, with the compute-heavy steps on the GPU; the candidate proteins for docking come from here | [rapids-singlecell](https://rapids-singlecell.scverse.org/en/latest/), [scType](https://sctype.app), [LIANA](https://github.com/saezlab/liana) |
| module2 | Infers a gene regulatory network, computes GRN-informed RNA velocity and ranks key transcription factors | [flashSCENIC](https://github.com/haozhu233/flashscenic), [RegVelo](https://github.com/theislab/regvelo) |
| module3 | Docks the drugs against each candidate protein (global docking) and refines the best poses (local pose refinement) | [DiffDock NIM](https://docs.nvidia.com/nim/bionemo/diffdock/latest/), [Uni-Dock](https://github.com/dptech-corp/Uni-Dock) |

Which modules to run depends on what you start from and what you want:

| You have | You want | Run | Example |
|---|---|---|---|
| fastq files | Drug candidates, plus the GRN and RNA velocity | module0 to 3 | [Forebrain development (M0 to M3)](https://scdock2.readthedocs.io/en/latest/tutorials/forebrain-m0-m3.html) |
| A count matrix | Drug candidates | module1 and 3 | [Neuroblastoma drug discovery (M1+M3)](https://scdock2.readthedocs.io/en/latest/tutorials/nb-m1-m3.html) |

## Requirements

- An NVIDIA GPU, Docker, and the
  [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html).
  module1 and module3 start their own containers for part of their work.
- conda.
- An [NGC API key](https://build.nvidia.com/settings/api-keys), which module3
  uses to run DiffDock.

The GPU driver version you need depends on the GPU, see
[Installation](https://scdock2.readthedocs.io/en/latest/getting-started/installation.html).

## Quick start

There is no package to install: clone the repository and create the conda
environment.

```bash
git clone https://github.com/jhlabtw/scDock2.git
cd scDock2
conda env create -f environment.yml
conda activate scdock2
```

`configs/` has a template config for each module. Fill in the paths to your
data, then run the whole pipeline in one command. Replace `<your key>` with
your own NGC API key first:

```bash
export NGC_API_KEY=<your key>
python scripts/run_pipeline.py \
    --module0_config configs/module0_config.yaml \
    --module1_config configs/module1_config.yaml \
    --module2_config configs/module2_config.yaml \
    --module3_config configs/module3_config.yaml \
    --output_dir outputs/run1
```

The [Quick start](https://scdock2.readthedocs.io/en/latest/getting-started/quick-start.html)
page explains how to run only some of the modules, and what each run writes.

## Documentation

| Page | Read it for |
|---|---|
| [Installation](https://scdock2.readthedocs.io/en/latest/getting-started/installation.html) | The conda environment, the GPU host requirements, and the files module0 and module2 need |
| [Quick start](https://scdock2.readthedocs.io/en/latest/getting-started/quick-start.html) | Choosing which modules to run, and the output layout |
| [Configuration](https://scdock2.readthedocs.io/en/latest/configuration.html) | The settings of each module |
| Module tutorials: [0](https://scdock2.readthedocs.io/en/latest/tutorials/module0.html), [1](https://scdock2.readthedocs.io/en/latest/tutorials/module1.html), [2](https://scdock2.readthedocs.io/en/latest/tutorials/module2.html), [3](https://scdock2.readthedocs.io/en/latest/tutorials/module3.html) | What each module needs, does and writes |
| [Forebrain development (M0 to M3)](https://scdock2.readthedocs.io/en/latest/tutorials/forebrain-m0-m3.html), [Neuroblastoma drug discovery (M1+M3)](https://scdock2.readthedocs.io/en/latest/tutorials/nb-m1-m3.html) | Two complete runs on public data, with their expected results |

The configs of the two examples, the 43-drug and FDA drug lists, and the TF
lists for module2 are in [`examples/`](examples/).

## How to cite

A citation for scDock2 will be added here. scDock2 rebuilds
[scDock](https://github.com/Andrewneteye4343/scDock), so please also cite it:
Huang C-H, Oyang Y-J, Huang H-C, Juan H-F. scDock: streamlining drug discovery
targeting cell–cell communication via scRNA-seq analysis and molecular docking.
*Bioinformatics* 42(3), btag103 (2026).
[doi:10.1093/bioinformatics/btag103](https://doi.org/10.1093/bioinformatics/btag103).

scDock2 also builds on many other published tools. Please cite the ones behind
the modules you ran, listed in
[References](https://scdock2.readthedocs.io/en/latest/references.html).

Questions and bug reports are welcome in
[GitHub Issues](https://github.com/jhlabtw/scDock2/issues).

## License

MIT, see [LICENSE](LICENSE).
