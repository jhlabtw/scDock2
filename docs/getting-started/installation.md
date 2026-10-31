# Installation

Everything under `scripts/` is plain source, so there is nothing to
`pip install`. Clone the repository, install the dependencies, and run the
`.py` files directly.

```bash
git clone https://github.com/jhlabtw/scDock2.git
cd scDock2
```

scDock2 uses two environments:

- **The `scdock2` conda env.** You install it below. It runs
  `run_pipeline.py` and every module, except module1's analysis.
- **module1's GPU container.** You don't install anything for it: module1
  pulls and starts it for you. You only need to prepare the
  host, see [Host requirements for module1](#host-requirements-for-module1).
  It is separate because module1's RAPIDS packages (rapids-singlecell, cuML,
  cuGraph) only ship as a container and conflict with module2's pins.

## Main environment (module0 / module1 wrapper / module2 / module3)

```bash
conda env create -f environment.yml
conda activate scdock2
```

## Host requirements for module1

There is nothing to install in the conda env for module1's GPU container
(it is defined in
[`docker-compose.gpu.yaml`](https://github.com/jhlabtw/scDock2/blob/main/docker-compose.gpu.yaml)).
The host just needs:

- `docker` with the compose plugin.
- An NVIDIA GPU with a recent enough driver:
  - **GeForce cards:** driver **575 or newer**.
  - **Data-center or professional GPUs** (for example H100, A100, L40S or
    RTX A6000): driver 575 or newer, or a 535, 550, 560, 565 or 570 driver.
- The [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html),
  which lets Docker give the container access to the GPU.

You don't need to install the CUDA Toolkit on the host, because the container
already includes CUDA. The container uses CUDA 12.9, which needs driver 575 or
newer. Data-center and professional GPUs can also run it on the older drivers
listed above, through CUDA forward compatibility, but GeForce cards can't. It
was verified with driver 565.57.01 on H100 and L40S GPUs. If your driver is
too old, module1 stops when it starts the container, with an error like
`unsatisfied condition: cuda>=12.9`.

module1 starts the `docker-compose.gpu.yaml` container for you, so you don't
need to run `docker compose up` yourself.

The container is **not** shut down when module1 finishes. It stays running
and idle, so the next run can skip the
roughly five minute package install. To shut it down and release its
resources:

```bash
docker compose -f docker-compose.gpu.yaml down
```

### Check your host

Run these four commands before your first module1 run.

1. The NVIDIA driver can see your GPU:

   ```bash
   nvidia-smi
   ```

   Your GPU should be listed, with a Driver Version that meets the
   requirement above: 575 or newer for GeForce cards.

2. Docker is running and you have permission to use it:

   ```bash
   docker info
   ```

   It should print a `Server:` section without errors.

3. The compose plugin is installed:

   ```bash
   docker compose version
   ```

   It should print `Docker Compose version v2...`. The old standalone
   `docker-compose` (v1) doesn't count.

4. Docker can give a container access to the GPU (the NVIDIA Container
   Toolkit works):

   ```bash
   docker run --rm --gpus all ubuntu:22.04 nvidia-smi
   ```

   It should print the same GPU table as step 1, this time from inside a
   container. The first run pulls the small `ubuntu:22.04` image.

## Files module2 needs for GRN inference

module2 needs three kinds of files for GRN inference, downloaded ahead of
time: a TF list, cisTarget ranking databases (`.feather`) and a motif
annotation (`.tbl`). Write their paths into `tf_list_path`, `feathers_path`
and `motif_path` in `configs/module2_config.yaml`, and set `species` to
`human` or `mouse` to match. The TF lists are in `./examples/scenic_dataset`
(`allTFs_hg38.txt` and `allTFs_mm.txt`), or you can download one from
[SCENICprotocol](https://github.com/aertslab/SCENICprotocol). Download the
other two from the cisTarget resources, choosing your species. For the human
files with checksum verification, see
[Forebrain_M0toM3](../tutorials/forebrain-m0-m3.md#step-3-download-the-grn-files-module2).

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

module3 also runs on the GPU. NVIDIA's DiffDock NIM needs driver 535.104.05
or newer, and NVIDIA only lists data-center and professional GPUs as tested
(see its [support matrix](https://docs.nvidia.com/nim/bionemo/diffdock/latest/support-matrix.html)).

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

## Next

Once the environment is installed, head to the [Quick Start](quick-start.md).
