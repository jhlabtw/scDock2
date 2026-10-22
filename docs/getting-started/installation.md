# Installation

Everything under `scripts/` is plain source, so there is nothing to
`pip install`. Clone the repository, install the dependencies, and run the
`.py` files directly.

```bash
git clone https://github.com/jhlabtw/scDock2.git
cd scDock2
```

## Main environment (module0 / module1 wrapper / module2 / module3)

```bash
conda env create -f environment.yml
conda activate scdock2
```

This is the only supported way to install this environment. Every package
version in it is pinned to a combination that has been verified to work, because
regvelo, scvi-tools and torch constrain each other tightly and loosening one
pin can make the whole set unresolvable (see the comments inside the file).

## The module1 exception: the GPU analysis container

module1's analysis runs in a separate environment (see
[GPU_ENVIRONMENT.md](https://github.com/jhlabtw/scDock2/blob/main/scripts/module1/GPU_ENVIRONMENT.md)),
because its RAPIDS packages conflict with module2's pins. Besides the conda
env above, it needs `docker` (with the compose plugin) and a usable GPU on the
host. `run_module1.py` starts the `docker-compose.gpu.yaml` container for you,
so you don't need to run `docker compose up` yourself.

The container is **not** shut down when module1 finishes. It stays running
and idle, so the next run can skip the
roughly five minute package install. To shut it down and release its
resources:

```bash
docker compose -f docker-compose.gpu.yaml down
```

## Files module2 needs for GRN inference

module2 needs three kinds of files for GRN inference, downloaded ahead of
time: a TF list, cisTarget ranking databases (`.feather`) and a motif
annotation (`.tbl`). Write their paths into `tf_list_path`, `feathers_path`
and `motif_path` in `configs/module2_config.yaml`, and set `species` to
`human` or `mouse` to match. The TF lists are in `./examples/scenic_dataset`
(`allTFs_hg38.txt` and `allTFs_mm.txt`), or you can download one from
[SCENICprotocol](https://github.com/aertslab/SCENICprotocol). Download the
other two from the cisTarget resources, choosing your species:

::::{tab-set}

:::{tab-item} Human (hg38)
```bash
# Feather files (the cisTarget ranking databases)
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
# Checksums, to verify the downloads
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt

# Motif annotation (.tbl)
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
```
:::

:::{tab-item} Mouse (mm10)
```bash
# Feather files (the cisTarget ranking databases)
wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
# Checksums, to verify the downloads
wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt

# Motif annotation (.tbl)
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
```
:::

::::

## The NGC API key module3 needs

module3 starts NVIDIA's DiffDock NIM container, which needs an NGC API key to
`docker login` and pull the image. Get a key from the
[NGC API key page](https://org.ngc.nvidia.com/account/api-key), then supply
it in one of two ways:

- **Environment variable (recommended, so the key never lands in a file):**
  run `export NGC_API_KEY=<your key>` and leave `NGC_API_KEY` in
  `configs/module3_config.yaml` as the default empty string `""`.
- **In the config file:** set `NGC_API_KEY: "<your key>"`. The key is then
  stored in plain text, so don't commit or share the edited file.

An empty string `""` or the placeholder text `<Your API Key>` in the config
counts as unset, and module3 falls back to the environment variable.

## Hosts without Docker (HPC / Slurm)

Everything above assumes Docker is available. On a cluster where jobs already
run inside a container (e.g. Slurm + Pyxis) and there is no `docker` CLI,
module1 and module3 can run without Docker by setting these environment
variables. Without them, the pipeline behaves as described above.

| Variable | Module | Effect |
|---|---|---|
| `SCDOCK_MODULE1_CONDA_ENV` | 1 | Run module1's GPU analysis in this pre-installed conda env instead of the Docker container. |
| `SCDOCK_MODULE3_EXTERNAL_NIM` | 3 | Use a DiffDock NIM you started yourself on the same node, instead of starting one with Docker. |
| `SCDOCK_DIFFDOCK_NIM_BASE_URL` | 3 | Address of that NIM (default `http://localhost:8000`). |
| `SCDOCK_M3_PREFETCH` | 3 | `1` overlaps DiffDock with Uni-Dock across genes. Leave it off on a single GPU. |

See the "Running without Docker" sections of the
[Module 1](../tutorials/module1.md) and [Module 3](../tutorials/module3.md)
tutorials for details.

## Next

Once the environment is installed, head to the [Quick Start](quick-start.md).
