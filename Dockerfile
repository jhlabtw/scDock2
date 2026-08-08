# scDock2 - single, integrated runtime environment.
# Base on an NVIDIA CUDA image so the GPU docking module has what it needs;
# swap the tag to match whatever CUDA/cuDNN version the docking engine requires.
FROM nvidia/cuda:12.4.1-runtime-ubuntu22.04

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

# --- system deps -------------------------------------------------------
RUN apt-get update && apt-get install -y --no-install-recommends \
        python3.11 python3-pip git \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# --- python deps (cache-friendly: copy requirements first) -------------
COPY requirements.txt .
RUN pip3 install --no-cache-dir -r requirements.txt

# --- app code ------------------------------------------------------------
COPY . .
RUN pip3 install --no-cache-dir -e .

ENTRYPOINT ["python3", "-m", "scdock2.cli"]
CMD ["--config", "configs/default_config.yaml"]
