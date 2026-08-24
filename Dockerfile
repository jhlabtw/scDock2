# scDock2 - single, integrated runtime environment.
# Base on an NVIDIA CUDA image so the GPU docking module has what it needs;
# swap the tag to match whatever CUDA/cuDNN version the docking engine requires.
FROM nvidia/cuda:12.4.1-runtime-ubuntu22.04

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

# --- system deps -------------------------------------------------------
# `python3.11` used to be installed here too, but nothing in this image
# actually calls it: apt's `python3-pip`/`pip3` and the `python3` used in
# ENTRYPOINT are both tied to Ubuntu 22.04's default system Python (3.10),
# which is also what the pinned versions in requirements.txt were verified
# against — so dropping the unused 3.11 install changes nothing at runtime.
RUN apt-get update && apt-get install -y --no-install-recommends \
        python3-pip git \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# --- python deps (cache-friendly: copy requirements first) -------------
COPY requirements.txt .
RUN pip3 install --no-cache-dir -r requirements.txt

# --- app code ------------------------------------------------------------
# Not pip-installed — `scripts/` is a plain directory of standalone
# scripts (run_module0.py ~ run_module3.py, chained by run_pipeline.py),
# not a packaged library. Nothing needs installing to run them.
COPY . .

# CMD's paths are placeholders (mirroring the shape of configs/module0~3),
# same as before — `docker run scdock2 --module0_config ... --ligand_library
# your/real/path.sdf ...` overrides them with real ones.
ENTRYPOINT ["python3", "scripts/run_pipeline.py"]
CMD ["--module0_config", "configs/module0_config.yaml", \
     "--module1_config", "configs/module1_config.yaml", \
     "--module2_config", "configs/module2_config.yaml", \
     "--ligand_library", "/data/ligands/library.sdf", \
     "--module3_config", "configs/module3_config.yaml", \
     "--output_dir", "/app/outputs"]
