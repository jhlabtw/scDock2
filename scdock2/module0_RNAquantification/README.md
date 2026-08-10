# 20260810_test_module0

在**一台全新的機器**（沒有裝過任何 conda env，甚至沒 clone 過這個 repo）上，
把 [scDock2](https://github.com/ChingYaLin/scDock2) clone 下來，**只跑
module0**（fastq → kb-python 定量 → spliced/unspliced AnnData），不跑
module1~3。全部指令從頭列出，照順序貼上執行即可。

這版直接沿用 repo 自帶、[`docs/usage.md`](https://github.com/ChingYaLin/scDock2/blob/main/docs/usage.md)
本來就預期的路徑慣例（reference 在 `~/scDock2/reference/...`、fastq 在
`~/kb_python/data/...`），這樣可以**直接用 repo 裡的
`configs/example_config.yaml`**，不用另外寫一份自訂 config、以後也不用
擔心兩份 config 路徑對不上。

> 目前只有寫指令，**沒有幫你先跑任何一步**——包含 clone、下載、裝
> 環境都還沒執行，你確認過路徑/資源設定沒問題後再自己動手。

## 目錄

1. [前置需求](#1-前置需求)
2. [Clone repo](#2-clone-repo)
3. [建立最小的 module0 專用環境](#3-建立最小的-module0-專用環境)
4. [下載 10x ARC GRCh38 reference](#4-下載-10x-arc-grch38-reference)
5. [下載 toy fastq](#5-下載-toy-fastq)
6. [準備執行腳本](#6-準備執行腳本)
7. [執行 module0](#7-執行-module0)
8. [檢查輸出](#8-檢查輸出)
9. [注意事項](#9-注意事項)

## 1. 前置需求

- **git**：clone repo 用。`git --version` 確認有裝；沒有的話 Ubuntu/Debian
  用 `sudo apt install git`。
- **conda（miniconda 即可）**：管理 Python 環境用。`conda --version`
  確認有裝；如果這台機器連 conda 都沒有：
  ```bash
  wget https://repo.anaconda.com/miniconda3/latest-Linux-x86_64.sh
  bash Miniconda3-latest-Linux-x86_64.sh
  # 照提示裝完後重開一個 shell，讓 `conda` 指令生效
  ```
- **硬碟空間**：10x ARC GRCh38 reference（含 `kb ref` 建出來的 cDNA/nascent
  FASTA + kallisto index）+ 2 個 toy 樣本的 fastq，大約數 GB～十幾 GB，
  跑之前用 `df -h ~` 確認家目錄所在的檔案系統空間足夠。
- **時間**：`kb ref` 建 index 是第一次跑最花時間的步驟（人類全基因組等
  級，抓 1~2 小時，視機器而定）；`skip_if_index_exists: true`（
  `example_config.yaml` 裡已經是這樣設）讓之後重跑不用重建。`kb count`
  兩個樣本每個大概數分鐘～數十分鐘。

## 2. Clone repo

```bash
cd ~
git clone https://github.com/ChingYaLin/scDock2.git
cd ~/scDock2
```

以下步驟都假設 repo 在 `~/scDock2`——這也是
[`configs/example_config.yaml`](https://github.com/ChingYaLin/scDock2/blob/main/configs/example_config.yaml)
裡路徑寫死假設的位置。

## 3. 建立最小的 module0 專用環境

repo 的 [`environment.yml`](https://github.com/ChingYaLin/scDock2/blob/main/environment.yml)
是給**整條 pipeline**（含 module2 的 torch/scvi-tools/regvelo/flashscenic
這些又大又慢的套件）用的，只跑 module0 用不到那些，所以這裡建一個小很多、
裝很快的專用環境即可：

```bash
conda create -n scdock2-module0 python=3.10 -y
conda activate scdock2-module0

# pip/setuptools 太舊會讓下面的 `pip install -e .`（PEP 660 editable
# install）失敗，先升級一次（Dockerfile 也是同樣的理由這樣做）
pip install --upgrade pip setuptools wheel

# module0 實際只需要這三個：
#   kb-python — kb ref / kb count 的 CLI（也會一併裝好 anndata 等它自己的依賴）
#   anndata   — module0_RNAquantification/core.py 直接 import 讀寫 h5ad
#   pyyaml    — scdock2/config.py 讀 configs/*.yaml
pip install kb-python anndata pyyaml
```

之後把 `scdock2` 這個套件本身裝成 editable（讓 `import scdock2` 不管在哪
個目錄執行都找得到，跟 `Dockerfile` 裡 `pip install -e .` 是同一件事）：

```bash
pip install -e ~/scDock2
```

> 之後如果想跑完整 pipeline（module1~3），再用
> `conda env create -f ~/scDock2/environment.yml` 建完整環境，跟這個
> module0 專用環境分開，不會互相干擾。

## 4. 下載 10x ARC GRCh38 reference

```bash
mkdir -p ~/scDock2/reference
cd ~/scDock2/reference

wget https://cf.10xgenomics.com/supp/cell-atac/refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
tar zxvf refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz

mkdir -p 10x_arc_grch38_2020_a_2_0_0
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz 10x_arc_grch38_2020_a_2_0_0/
cd 10x_arc_grch38_2020_a_2_0_0 && gunzip genes.gtf.gz
```

跑完後應該要有 `~/scDock2/reference/10x_arc_grch38_2020_a_2_0_0/genome.fa`
和 `.../genes.gtf` ——正好對上 `example_config.yaml` 的
`module0.reference.genome_fasta`/`gtf`。其餘檔案（`nac_index.idx`、
`t2g.txt`、`cdna.fa`、`nascent.fa`、`t2c_cdna.txt`、`t2c_nascent.txt`）
**不用下載**——它們是 `kb ref` 從這兩個檔案算出來的輸出，Step 7 執行時
會自動產生在同一個資料夾。

> `reference/` 沒有被這個 repo 的 `.gitignore` 排除，下載完記得別把它
> `git add` 進去（`git status` 確認一下），這幾 GB 的資料不該進版控。

## 5. 下載 toy fastq

```bash
mkdir -p ~/kb_python/data
cd ~/kb_python/data

cat > download_dataset.sh <<'EOF'
#!/bin/bash
wget https://caltech.box.com/shared/static/8w79k2ydhqigkb4cfhosc6k32zycizdq.txt -O checksums.txt
# SRR6470906
wget https://caltech.box.com/shared/static/nvzqphhklk1yx938l6omursw7sr68y43.gz -O SRR6470906_S1_L001_R1_001.fastq.gz
wget https://caltech.box.com/shared/static/63fh2xa5t82x7s74rqa0e2u2ur59y5ox.gz -O SRR6470906_S1_L001_R2_001.fastq.gz
wget https://caltech.box.com/shared/static/zqi3durukillaw1pbns1kd1lowyfg5qk.gz -O SRR6470906_S1_L002_R1_001.fastq.gz
wget https://caltech.box.com/shared/static/i56qojfz41ns1kw9z86sla0vawsch96t.gz -O SRR6470906_S1_L002_R2_001.fastq.gz
# SRR6470907
wget https://caltech.box.com/shared/static/vrditbbk38tw3f61fwpg504vcc5x09ci.gz -O SRR6470907_S1_L001_R1_001.fastq.gz
wget https://caltech.box.com/shared/static/8ud3otwztjeqlmjctbu1fw7hg3k56ejr.gz -O SRR6470907_S1_L001_R2_001.fastq.gz
wget https://caltech.box.com/shared/static/ln14jjd4tz3hvgxf8zj2kmokof7f1nrf.gz -O SRR6470907_S1_L002_R1_001.fastq.gz
wget https://caltech.box.com/shared/static/o5bwf9u2g7egi02by3e3hbvov8fgwbb3.gz -O SRR6470907_S1_L002_R2_001.fastq.gz
EOF
bash download_dataset.sh
md5sum -c checksums.txt --ignore-missing
```

`md5sum -c` 印出的每個檔案都要是 `OK`；有 `FAILED` 就代表下載損毀，重新
`wget` 那個檔案。這個位置（`~/kb_python/data/`）正好對上
`example_config.yaml` 的 `module0.kb_count.samples[*].fastqs`。

## 6. 準備執行腳本

不用另外寫 config——直接用 repo 裡的
`~/scDock2/configs/example_config.yaml`（它的 `module0` 路徑就是
Step 4/5 下載的位置）。只需要一支腳本，直接呼叫 `quantifyRNA()`、跳過
`scdock2.pipeline`，只跑 module0：

```bash
cat > ~/scDock2/run_module0.py <<'EOF'
"""Run module0 alone (fastq -> spliced/unspliced-quantified AnnData) and
inspect the result — bypasses scdock2.pipeline entirely, calls module0's
public entry point (`quantifyRNA`) directly.

Uses the repo's own `configs/example_config.yaml` as-is (its `module0`
paths already match this README's download locations) instead of a
separate ad hoc config, so there is exactly one config to keep in sync
with. See README.md for the full setup (env, reference/fastq download)
this script assumes.

Run from the repo root, so example_config.yaml's relative
`tmp_dir: ./tmp_kb_ref_20260728` lands under ~/scDock2/ — same as how
`python -m scdock2.cli --config configs/example_config.yaml` is normally
invoked:

    cd ~/scDock2
    python run_module0.py
"""

from __future__ import annotations

import logging
from pathlib import Path

from scdock2.config import Config
from scdock2.module0_RNAquantification import quantifyRNA

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)

CONFIG_PATH = Path.home() / "scDock2" / "configs" / "example_config.yaml"

# example_config.yaml's kb_count.threads/memory (12 / 64G) assume a fairly
# beefy machine. Overridden here (rather than editing the tracked config
# file) since we don't know this machine's specs — check `nproc`/`free -h`
# and raise these (or delete the override to fall back to the config's
# values) once you know what the machine can handle.
KB_COUNT_OVERRIDES = {"threads": 4, "memory": "16G"}


def main() -> None:
    config = Config.from_yaml(CONFIG_PATH)
    config.module0["kb_count"].update(KB_COUNT_OVERRIDES)

    adata = quantifyRNA(config.module0)

    print("\n" + "=" * 80)
    print("module0 output")
    print("=" * 80)
    print(adata)
    print("\nobs columns :", list(adata.obs.columns))
    print("layers      :", list(adata.layers.keys()))
    print("\nadata.obs.head():")
    print(adata.obs.head())

    config.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = config.output_dir / "module0_raw.h5ad"
    adata.write_h5ad(out_path)
    print(f"\nSaved to {out_path}")


if __name__ == "__main__":
    main()
EOF
```

> `run_module0.py` 放在 `~/scDock2` 底下但**不會被 git 追蹤**（沒
> `git add` 就不會進版控），純粹是為了讓 cwd 對上
> `example_config.yaml` 裡那個相對路徑的 `tmp_dir`。想放在別的地方也
> 可以，只要記得執行時 `cd ~/scDock2` 再跑。

## 7. 執行 module0

```bash
conda activate scdock2-module0   # 如果 Step 3 之後還沒 activate
cd ~/scDock2
python run_module0.py
```

腳本做的事（對應 `scdock2/module0_RNAquantification/core.py` 的
`quantifyRNA()`）：

1. 讀 `configs/example_config.yaml`，把 `kb_count.threads`/`memory`
   覆寫成保守值（4 / 16G）
2. `kb ref --workflow nac ...` 建 index（`reference/` 底下已經有
   `nac_index.idx` 就跳過）
3. 對 `SRR6470906`、`SRR6470907` 各跑一次
   `kb count --workflow nac --h5ad --cellranger ...`
4. 把兩個樣本的 `.h5ad` 讀進來、concat 成一個 AnnData
   （`.obs["sample"]` 標記樣本來源）
5. 印出這個 AnnData 的摘要（shape、`obs` 欄位、`layers`、`obs.head()`）
6. 存成 `~/kb_python/outputs/example_run/module0_raw.h5ad`
   （`example_config.yaml` 的 `output_dir`）

## 8. 檢查輸出

```bash
python -c "
from pathlib import Path
import anndata as ad
a = ad.read_h5ad(Path.home() / 'kb_python/outputs/example_run/module0_raw.h5ad')
print(a)
print(a.obs['sample'].value_counts())
print(list(a.layers.keys()))   # 預期: mature / nascent / ambiguous
"
```

`kb count` 各樣本自己的原生輸出（`counts_filtered/`、`counts_unfiltered/`、
`inspect.json` 等）在 `~/kb_python/SRR6470906/`、`~/kb_python/SRR6470907/`；
`kb count` 的 log 在 `~/logs/kb_count_<sample>.log`。

## 9. 注意事項

- **`.layers` 是 `mature`/`nascent`/`ambiguous`**（`kb count --workflow
  nac` 的原始命名），**不是** `spliced`/`unspliced`——那個改名是
  module2 的 `processDataAddGRN.py` 做的事，module0 本身不碰。
- **`.X` 是這三個 layer 加總的結果**，不是只有 spliced 的計數——這是
  `kb-python` 內部 `overlay_anndatas()`（`nucleus=False` 時的預設路徑）
  的行為：`X = mature + nascent + ambiguous`，`layers` 才各自保留原始
  值。這也是為什麼 module2 的 `processDataAddGRN.py` 之後會明確把
  `adata.X` 重設成 `layers["spliced"]`——module0 給的 `.X` 還不能直接
  拿去做 QC/normalize。
- module0 只做定量，**不做**任何 QC/過濾/normalize——這裡看到的 AnnData
  是完全原始的，低品質 cell、極低表現量基因都還在，QC 是 module1 的工作。
- 重跑 `run_module0.py`：`kb ref` 因為 `skip_if_index_exists: true` 不會
  重建，但 `kb count` 每次都會重跑（覆蓋 `~/kb_python/SRR6470906/`、
  `~/kb_python/SRR6470907/` 底下的結果）；想跳過已經跑過的樣本，要自己
  改 `run_module0.py` 或編輯讀進來的 `config.module0["kb_count"]["samples"]`。
- 這個 `scdock2-module0` 環境是刻意精簡過的（只有 `kb-python` +
  `anndata` + `pyyaml`），**跑不了 module1~3**（缺 scanpy/torch/regvelo
  等）——那些需要另外用 `environment.yml` 建完整環境。
