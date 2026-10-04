# Installation

Everything under `scripts/` is plain source — no `pip install` needed. Just
install the dependencies and run the `.py` files directly.

## Main environment (module0 / module1 wrapper / module2 / module3)

```bash
conda env create -f environment.yml
conda activate scdock2
```

`conda env create -f environment.yml` is the only supported way to install
the environment for module0/1(wrapper)/2/3. Every package version is pinned
to a combination that has actually been verified to work (regvelo/scvi-tools/torch
constrain each other tightly, and loosening any one of them can make the
whole set unresolvable — see the comments inside the file).

## The module1 exception: the GPU analysis container

module1's analysis itself runs in a separate environment (see
[GPU_ENVIRONMENT.md](https://github.com/jhlabtw/scDock2/blob/main/scripts/module1/GPU_ENVIRONMENT.md)).
Besides the conda env above, it also needs `docker` (with the compose plugin)
and a usable GPU on the host; `run_module1.py` starts the
`docker-compose.gpu.yaml` container automatically when it runs — there's no
need to `docker compose up` by hand first.

This container is **not** shut down automatically once module1 finishes — it
stays running, idle (`sleep infinity`). That's intentional: an idle container
doesn't keep holding GPU VRAM, and leaving it running lets the next run skip
the ~5 minute package-install step. To shut it down manually and release its
resources:

```bash
docker compose -f docker-compose.gpu.yaml down
```

## Files module2 needs for GRN inference

module2 needs a few GRN-inference files downloaded ahead of time, with their
paths written into module2's config file. The TF list can be downloaded from
[SCENICprotocol](https://github.com/aertslab/SCENICprotocol), or you can use
the example copy already downloaded under `./examples/scenic_dataset`.

```bash
# Get the GRN inference requirement files
## Feather file download
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
# Check the file content
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
wget https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt

# .tbl file
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
```

## The NGC API key module3 needs

module3 also needs some prep beforehand: it starts NVIDIA's DiffDock NIM
container, which needs an NGC API key to `docker login`/pull the image.
Before running module3, get a key from the
[NGC API key page](https://org.ngc.nvidia.com/account/api-key), then pick one
of two ways to supply it:

- **Environment variable (recommended — the key never lands in a file):**
  `export NGC_API_KEY=<your key>` before running, and leave
  `configs/module3_config.yaml`'s `NGC_API_KEY` at its default empty string
  `""`. `run_module3.py` will read the environment variable automatically.
- **In the config file:** change `NGC_API_KEY: ""` to
  `NGC_API_KEY: "<your key>"`. The key then lives in the file in plain text —
  if this repo is version-controlled or shared, remember not to commit/upload
  the edited file.

`NGC_API_KEY` only overrides the environment variable when the config
actually **has a value set**. An empty string `""` (the default) or the
placeholder text `<Your API Key>` shown in the comment are both treated as
unset and fall back to the environment variable.

## Hosts without Docker (HPC / Slurm)

Everything above assumes Docker is available. On a cluster where jobs
already run inside a container (e.g. Slurm + Pyxis) and there is no `docker`
CLI, module1 and module3 can run without Docker by setting environment
variables. Without them, the pipeline behaves exactly as described above.

| Variable | Module | Effect |
|---|---|---|
| `SCDOCK_MODULE1_CONDA_ENV` | 1 | Run module1's GPU analysis in this pre-installed conda env instead of the Docker container. |
| `SCDOCK_MODULE3_EXTERNAL_NIM` | 3 | Use a DiffDock NIM you started yourself on the same node, instead of starting one with Docker. |
| `SCDOCK_DIFFDOCK_NIM_BASE_URL` | 3 | Address of that NIM (default `http://localhost:8000`). |
| `SCDOCK_M3_PREFETCH` | 3 | `1` overlaps DiffDock with Uni-Dock across genes. Leave off on a single GPU. |

See the "Running without Docker" sections of the
[Module 1](../tutorials/module1.md) and [Module 3](../tutorials/module3.md)
tutorials for details.

## Next

Once the environment is installed, head to [Quick Start](quick-start.md).
