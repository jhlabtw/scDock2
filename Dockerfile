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

# Ubuntu 22.04's apt-shipped pip (22.0.2) + setuptools (59.6.0) predate PEP 660
# and cannot build editable installs ("missing the 'build_editable' hook"),
# which is what was breaking `pip3 install -e .` below. Upgrade both before
# installing anything else.
RUN pip3 install --no-cache-dir --upgrade pip setuptools wheel

WORKDIR /app

# --- python deps (cache-friendly: copy requirements first) -------------
COPY requirements.txt .
RUN pip3 install --no-cache-dir -r requirements.txt

# --- app code ------------------------------------------------------------
COPY . .
RUN pip3 install --no-cache-dir -e .

ENTRYPOINT ["python3", "-m", "scdock2.cli"]
CMD ["--config", "configs/default_config.yaml"]
