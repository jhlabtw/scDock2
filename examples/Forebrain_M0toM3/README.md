# Human embryo forebrain (SRR6470906/07)：完整跑 module0 → module3

從原始 fastq 開始，四個 module 全部跑一次：

- **module0**：kb-python 定量，同時產生 mature（spliced）和 nascent（unspliced）計數。
- **module1**：QC、分群、scType 註解，再用 LIANA 找出候選蛋白。
- **module2**：建 GRN，跑 RegVelo，找出 key TF。
- **module3**：用 43 個藥物對候選蛋白做 docking。

module0–2 的預期結果，來自用這幾份 config 實際跑過的一次參考執行（單張 GPU）。參考執行的
module3 用的是 1,591 個藥物，這份範例改用 43 個藥物，所以 module3 沒有實測數字，細節見
「預期結果」。

## 資料

| 項目 | 內容 |
| --- | --- |
| 來源 | SRA [PRJNA429950](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA429950)（SRP129388）— *Single cell RNA-seq of human 10 week embryo forebrain tissue* |
| 樣本 | SRR6470906（10X_17_029）、SRR6470907（10X_17_028），同一個第 10 週胚胎的前腦組織 |
| 物種 / 平台 | Human / 10x Genomics v2，Illumina HiSeq 2500 |
| 細胞數 | module0 定量後 13,154 個，QC 後 12,984 個 |

這組資料就是 velocyto（RNA velocity）論文用的 human forebrain 資料，也是 kb-python 教學用的範例
資料。資料裡有分化的方向，適合用 module2 的 RegVelo 分析。

## 這個資料夾

```
Forebrain_M0toM3/
├── README.md
└── configs/
    ├── module0_config.yaml   # reference + kb count 設定（兩個樣本）
    ├── module1_config.yaml   # human / brain / LIANA 單組
    ├── module2_config.yaml   # hg38 SCENIC 資源檔
    └── module3_config.yaml   # DRUG_FOLDER 指向 43 個藥物
```

config 裡的路徑都是相對於 repo 根目錄：

| 放什麼 | 位置 |
| --- | --- |
| reference | `data/reference/10x_arc_grch38_2020_a_2_0_0/` |
| fastq | `data/forebrain/fastq/` |
| GRN 資源檔 | `data/scenic/` |
| 藥物 | `data/drugs/sdf43/` |
| 輸出 | `outputs/Forebrain_M0toM3/` |

`data/` 和 `outputs/` 都已經列在 `.gitignore` 裡。

## Step 0：環境

需要準備：

| 項目 | 說明 |
| --- | --- |
| GPU | 一張 NVIDIA GPU；module1 的分析和 module3 的 DiffDock 都跑在 GPU 上 |
| Docker | 含 compose plugin，以及 [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html)（讓 Docker 容器用得到 GPU） |
| conda | 用來建立 `scdock2` 環境 |
| NGC API key | module3 要用來下載 DiffDock 容器，到 https://org.ngc.nvidia.com/account/api-key 免費申請 |
| 磁碟 | reference 壓縮檔約 15 GB；GRN 資源檔約 0.7 GB；`kb count` 保留中間檔，兩個樣本合計約 50 GB；最後的 h5ad 共約 3 GB |
| 記憶體 | `kb count` 設定用 64 GB（`kb_count.memory`） |

取得程式碼、建立環境：

```bash
git clone https://github.com/jhlabtw/scDock2.git
cd scDock2
conda env create -f environment.yml
conda activate scdock2
```

確認 Docker 用得到 GPU。這行要印出 GPU 資訊；如果出現 `could not select device driver`，代表
NVIDIA Container Toolkit 還沒裝好：

```bash
docker run --rm --gpus all ubuntu nvidia-smi
```

以下指令（包括最後的 `run_pipeline.py`）都要在 repo 根目錄 `scDock2/` 執行，config 裡的
相對路徑才會對。

## Step 1：下載 reference（module0）

用 10x Cell Ranger ARC GRCh38-2020-A。module0 只需要 genome FASTA 和 GTF，其餘的
index 檔第一次執行時由 `kb ref` 產生：

```bash
mkdir -p data/reference && cd data/reference
wget https://cf.10xgenomics.com/supp/cell-atac/refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
tar zxvf refdata-cellranger-arc-GRCh38-2020-A-2.0.0.tar.gz
mkdir 10x_arc_grch38_2020_a_2_0_0
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa 10x_arc_grch38_2020_a_2_0_0/
cp refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz 10x_arc_grch38_2020_a_2_0_0/
gunzip 10x_arc_grch38_2020_a_2_0_0/genes.gtf.gz
cd -
```

`kb ref --workflow nac` 建 index 要好幾個小時，但只需要做一次。建好後
`10x_arc_grch38_2020_a_2_0_0/` 底下會多出 `nac_index.idx`、`t2g.txt`、`cdna.fa`、
`nascent.fa`、`t2c_cdna.txt` 和 `t2c_nascent.txt`。之後再跑時，因為
`skip_if_index_exists: true`，就會跳過 `kb ref`。

## Step 2：下載 fastq（module0）

兩個樣本，每個各兩條 lane，總共 8 個 fastq。檔案放在 Caltech Box（kb-python 教學用的
連結），附有 md5 checksum：

```bash
mkdir -p data/forebrain/fastq && cd data/forebrain/fastq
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
md5sum -c checksums.txt     # 8 個都要是 OK
cd -
```

（同一組下載指令也在 [examples/toy_dataset/README.md](../toy_dataset/README.md)。）

## Step 3：下載 GRN 資源檔（module2）

module2 的第一步用 flashSCENIC 推論基因調控網路（GRN），需要三種 human（hg38）資源檔。這些都是
[Aerts lab](https://resources.aertslab.org/cistarget/) 為 SCENIC 提供的公開檔案，config 裡對應
`tf_list_path`、`feathers_path` 和 `motif_path` 三個欄位：

| 檔案 | 用途 | 大小 | 來源 |
| --- | --- | --- | --- |
| `allTFs_hg38.txt` | 人類轉錄因子（TF）清單，一行一個基因名稱，共 1,797 個 | 約 10 KB | repo 內附（`examples/scenic_dataset/`），原始出處是 [SCENICprotocol](https://github.com/aertslab/SCENICprotocol) |
| `hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather` | cisTarget ranking 資料庫：每個 motif 對每個基因的排名，範圍是轉錄起始點上游 500 bp 到下游 100 bp | 約 313 MB | Aerts lab |
| `hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather` | 同上，範圍是轉錄起始點上下游各 10 kb | 約 311 MB | Aerts lab |
| `motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl` | motif 對應到哪些 TF 的註解表 | 約 99 MB | Aerts lab |

兩個 feather 檔用的是同一版（v10 clust），兩個都要下載。module2 會用它們檢查 GRN 裡每個 TF
的目標基因，附近是否真的有該 TF 的 motif，留下有證據支持的調控關係（regulon）。

先建立資料夾，並複製 TF 清單：

```bash
mkdir -p data/scenic/human
cp examples/scenic_dataset/allTFs_hg38.txt data/scenic/
```

下載兩個 feather 檔，連同各自的 checksum 檔一起下載並檢查：

```bash
cd data/scenic/human
BASE=https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based

wget $BASE/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget $BASE/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
wget $BASE/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
wget $BASE/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt

sha1sum -c hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
sha1sum -c hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
```

兩個檢查都要印出 `OK`。如果出現 `FAILED`，代表下載不完整，刪掉該 feather 檔重新下載。

下載 motif 註解表，然後回到 repo 根目錄：

```bash
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
cd -
```

完成後 `data/scenic/` 應該長這樣：

```
data/scenic/
├── allTFs_hg38.txt
└── human/
    ├── hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
    ├── hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
    ├── hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
    ├── hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather.sha1sum.txt
    └── motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
```

這些檔案下載一次就好，之後跑其他人類資料集也能沿用。

## Step 4：下載 43 個藥物（module3）

這 43 個藥物和原版 scDock 的教學藥單相同，CAS 號碼放在
[`examples/drug_dataset/cas.txt`](../drug_dataset/cas.txt)。用下面的指令從 PubChem 下載每個藥物的
3D 結構（SDF）：

```bash
python examples/drug_dataset/download_sdf.py \
    --cas examples/drug_dataset/cas.txt \
    --out data/drugs/sdf43 \
    --info data/drugs/sdf43/drug_info.csv
```

最後一行要是 `43/43 downloaded`。產生的檔案：

- `data/drugs/sdf43/<CAS>.sdf`：每個藥物一個檔案，就是 module3 config 的 `DRUG_FOLDER`。
- `data/drugs/sdf43/drug_info.csv`：`cas,cid,name` 對照表。docking 結果的檔名用的是 PubChem
  **CID**（例如 `1983_rank1.sdf`），用這張表對回藥名。

43 個藥物的完整清單、腳本怎麼處理下載不到 3D 結構的藥物，以及怎麼換成自己的藥單，見
[examples/drug_dataset/README.md](../drug_dataset/README.md)。

## Step 5：確認 config

照上面的位置下載的話，config 不用改。路徑欄位：

| Config | 欄位 | 值 |
| --- | --- | --- |
| module0 | `reference.*`（genome、GTF、index …） | `./data/reference/10x_arc_grch38_2020_a_2_0_0/...` |
| module0 | `reference.tmp_dir`、`kb_count.log_dir` | `./outputs/Forebrain_M0toM3/tmp_kb_ref`、`./outputs/Forebrain_M0toM3/logs` |
| module0 | `kb_count.samples[].fastqs` | `./data/forebrain/fastq/SRR647090*_S1_L00*_R*_001.fastq.gz` |
| module0 | `kb_count.samples[].output_dir` | `./outputs/Forebrain_M0toM3/module0_kb_count/<SRR>` |
| module2 | `tf_list_path` | `./data/scenic/allTFs_hg38.txt` |
| module2 | `feathers_path`、`motif_path` | `./data/scenic/human/...` |
| module3 | `DRUG_FOLDER` | `./data/drugs/sdf43` |

資料想放在別的地方，就改這些欄位。module0 的輸出位置（`tmp_dir`、`log_dir`、`output_dir`）
要和 Step 6 的 `--output_dir` 一致。

module1 不用改路徑：前面有接 module0，`run_pipeline.py` 會直接把 `module0_raw.h5ad` 傳給它，
config 裡的 `Load_QC_input_files` 和 `output_dir` 都會被蓋掉。module3 的 `PROJECT_FOLDER`
也會從 module1 的結果自動建立。

`kb_count.threads` 是 24，請依你的機器調整。

各 module 的主要設定：

| Module | 設定 |
| --- | --- |
| module0 | `kb count --workflow nac`，`technology: 10xv2`，`filter: bustools`，`sum: total` |
| module1 | `Load_QC_species: human`，`Markers_Annotation_tissue_type: brain`，HVG 2000，Leiden resolution 1.0、PC 50，不做 Harmony |
| module1 | LIANA 單組（`Run_LIANA_multigroup: false`），`resource: consensus`，top 20 L-R pair |
| module2 | `species: human`，`processing: true`，`class_key: cell_type`，保留全部 TF |

## Step 6：執行

```bash
export NGC_API_KEY=<your key>

python scripts/run_pipeline.py \
    --module0_config examples/Forebrain_M0toM3/configs/module0_config.yaml \
    --module1_config examples/Forebrain_M0toM3/configs/module1_config.yaml \
    --module2_config examples/Forebrain_M0toM3/configs/module2_config.yaml \
    --module3_config examples/Forebrain_M0toM3/configs/module3_config.yaml \
    --output_dir outputs/Forebrain_M0toM3
```

沒有傳 `--module`，就會依序跑 0 → 1 → 2 → 3。

參考執行（單張 GPU；module0 的 index 已事先建好，module3 用 1,591 個藥物）的時間：

| Module | 時間 |
| --- | --- |
| module0（2 個樣本的 `kb count`） | 48 分 |
| module1 | 2 分 |
| module2 | 15 分（GRNinference 4 分、processDataAddGRN 0.5 分、RegVelo 10 分、KeyTF 0.2 分） |
| module3（9 個蛋白 × 1,591 個藥物） | 6 小時 15 分 |

用 43 個藥物時，module3 的時間會短很多。這個設定**沒有實際跑過**；可以參考
[Neuroblastoma_M1andM3](../Neuroblastoma_M1andM3/README.md) 用同樣 43 個藥物的結果：
11 個蛋白共 18 分鐘。

## 預期結果

以下是參考執行的結果。你的數字可能會有些微不同：GPU 上的 Leiden 分群、RegVelo 和 DiffDock 都有
隨機性，cluster 數、各細胞型別的數量、選出的蛋白、key TF 的排序，以及藥物的排名都可能略有差異，
這是正常的。module0 的細胞數和基因數不受影響，應該完全相同，可以用來確認資料有沒有準備對。

### module0

兩個樣本定量後合併成 `module0_raw.h5ad`：13,154 個細胞 × 36,601 個基因。基因名稱用
`t2g.txt` 轉成 gene symbol，`obs["sample"]` 是 `SRR6470906` / `SRR6470907`。

### module1

| 項目 | 結果 |
| --- | --- |
| QC 前 → 後 | 13,154 → 12,984 個細胞；36,601 → 27,692 個基因 |
| 分群 | Leiden → 33 個 cluster |
| scType 細胞型別（前幾名） | Bergmann glial cell 2,426、Pan-gabaergic 2,095、GABAergic neuron 1,274、Neural stem cell 1,166、Neuroblast 1,109、Ganglion cell 823、Glutamatergic neuron 720 …（共 18 類，含 Unknown 404） |
| LIANA | 109,397 個 interaction，其中 6,310 個顯著 |
| 候選蛋白 | top 20 L-R pair 去重後是 8 組 pair、9 個蛋白 |

`top20_LR_singleGroup.csv` 裡的 8 組 L-R pair：

| source → target | ligand → receptor |
| --- | --- |
| Oligodendrocyte precursor cell → Neuroblast | NLGN1 → NRXN3 |
| Neuroblast → Oligodendrocyte precursor cell | NRXN3 → NLGN1 |
| GABAergic neuron → Pyramidal cell | DSCAM → DCC |
| Olfactory ensheathing glia → Oligodendrocyte precursor cell | PTN → PTPRZ1 |
| Oligodendrocyte precursor cell → Neuroblast | NXPH1 → NRXN3 |
| Olfactory ensheathing glia → Pyramidal cell | PTN → PTPRS |
| Purkinje neuron → Oligodendrocyte precursor cell | NRXN1 → NLGN1 |
| Oligodendrocyte precursor cell → Purkinje neuron | NLGN1 → NRXN1 |

`docking_protein_list.txt`（module3 的輸入）：
`NLGN1, NRXN3, NRXN1, PTN, DCC, DSCAM, NXPH1, PTPRS, PTPRZ1`

執行時 log 會出現一行警告：`Markers_Annotation_margin_warn` 這個 key 沒有被讀取。這個 key 是舊版
config 留下來的，不影響結果。

### module2

`04_key_tf_identification/key_TF_table.csv` 有 338 個 TF，依 GRN out-degree 排序。前 5 名是
SREBF2、JUN、ZNF148、FOS、TFDP2。

### module3

受體結構：PTN 用的是 PDB 實驗結構（2N6F，NMR），其他 8 個蛋白用 AlphaFold 預測結構。完整清單
寫在 `protein/download_summary.csv`。

每個蛋白都做一樣的流程：

1. 43 個藥物全部用 DiffDock 做 blind docking。失敗的藥物記在 `dropout.csv`。
2. 依 DiffDock confidence 取前 20%（無條件進位），寫進 `top20_rank1/`。這個名稱指的是
   「前 20%」，不是「前 20 名」。
3. 這些 pose 再用 Uni-Dock 在 pose 附近做 local refinement，算出結合親和力（kcal/mol）。

43 個藥物的結果數字（每個蛋白選出幾個、哪些藥失敗）沒有實際跑過，所以這裡不列。
在 Neuroblastoma 範例裡，Sitagliptin 在每個蛋白上都失敗，所以每個蛋白選出 9 個藥物。

最後要看的結果：

- DiffDock 排名：`diffdock_results/<GENE>/top20_rank1/selected_ligands.csv`
- Uni-Dock 親和力：`unidock_results/<GENE>/local_refined/<CID>_rank1_score.txt`
- 最終 pose：`unidock_results/<GENE>/local_refined/<CID>_rank1_out.sdf`

## Step 7：整理成一張藥物排名表

module3 的結果分散在每個蛋白、每個藥物各自的檔案裡，檔名用的是 CID。下面這支腳本把它們整理成
一張表，並對回藥名（和 [Neuroblastoma_M1andM3](../Neuroblastoma_M1andM3/README.md) 用的是同一支）：

```bash
cat > data/drugs/summarize_docking.py <<'EOF'
"""Collect module3's per-protein docking results into one table, sorted by Uni-Dock affinity."""
import csv
import glob
import os
import re
import sys

module3_dir, drugs_csv, out_csv = sys.argv[1], sys.argv[2], sys.argv[3]

drugs = {row["cid"]: row for row in csv.DictReader(open(drugs_csv))}

rows = []
for gene_dir in sorted(glob.glob(os.path.join(module3_dir, "unidock_results", "*"))):
    gene = os.path.basename(gene_dir)

    # DiffDock rank / confidence of the ligands that were passed on to Uni-Dock
    selected = os.path.join(module3_dir, "diffdock_results", gene, "top20_rank1", "selected_ligands.csv")
    diffdock = {row["ligand_id"]: row for row in csv.DictReader(open(selected))} if os.path.exists(selected) else {}

    for score_file in sorted(glob.glob(os.path.join(gene_dir, "local_refined", "*_score.txt"))):
        cid = os.path.basename(score_file).split("_")[0]  # 1983_rank1_score.txt -> 1983
        # one line per pose: affinity(kcal/mol)[0]=-4.73907 -- keep the best (most negative)
        values = [float(v) for v in re.findall(r"=\s*(-?[\d.]+)", open(score_file).read())]
        if not values:
            continue
        drug = drugs.get(cid, {})
        dd = diffdock.get(cid, {})
        rows.append({
            "gene": gene,
            "cid": cid,
            "cas": drug.get("cas", ""),
            "drug": drug.get("name", ""),
            "diffdock_rank": dd.get("rank", ""),
            "diffdock_confidence": dd.get("confidence", ""),
            "unidock_affinity_kcal_mol": min(values),
        })

rows.sort(key=lambda r: r["unidock_affinity_kcal_mol"])
with open(out_csv, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)

print(f"{len(rows)} protein-drug pairs -> {out_csv}")
print("Top 10 (most negative affinity = strongest predicted binding):")
for r in rows[:10]:
    print(f"  {r['gene']:<8} {r['drug']:<22} {r['unidock_affinity_kcal_mol']:>8.2f} kcal/mol")
EOF

python data/drugs/summarize_docking.py \
    outputs/Forebrain_M0toM3/module3 \
    data/drugs/sdf43/drug_info.csv \
    outputs/Forebrain_M0toM3/docking_summary.csv
```

`docking_summary.csv` 每一列是一組「蛋白 × 藥物」，欄位如下：

| 欄位 | 意思 |
| --- | --- |
| `gene` | 蛋白（基因名稱） |
| `cid` / `cas` / `drug` | 藥物的 PubChem CID、CAS 號碼和名稱 |
| `diffdock_rank` | 這個藥物在該蛋白的 DiffDock 排名（1 = confidence 最高） |
| `diffdock_confidence` | DiffDock 對這個 pose 的信心分數，越高（越接近 0 或正值）越可信 |
| `unidock_affinity_kcal_mol` | Uni-Dock 估計的結合親和力，**越負代表預測的結合越強** |

表格依 `unidock_affinity_kcal_mol` 由小到大排序。可以優先看 affinity 比較負、DiffDock 排名也在
前面的組合。這些都只是計算預測，要再用實驗驗證。

## 輸出結構

`outputs/Forebrain_M0toM3/` 底下（module0 以 SRR6470906 為例；module3 以 DCC 為例，9 個蛋白資料夾結構都一樣）：

```
outputs/Forebrain_M0toM3/
├── tmp_kb_ref/                            # 第一次建 reference index 時才會出現，建好後可以刪掉
├── logs/
│   ├── kb_count_SRR6470906.log
│   └── kb_count_SRR6470907.log
├── module0_kb_count/
│   ├── SRR6470906/                        # 約 23 GB（保留 kb count 中間檔）
│   │   ├── counts_filtered/
│   │   │   ├── adata.h5ad                 # bustools 過濾後的細胞
│   │   │   ├── cells_x_genes.{mature,nascent,ambiguous,cell,nucleus,total}.mtx
│   │   │   ├── cells_x_genes.barcodes.txt
│   │   │   ├── cells_x_genes.genes.txt
│   │   │   ├── cellranger_{cell,nucleus,total,ambiguous}/
│   │   │   ├── spliced/
│   │   │   └── unspliced/
│   │   ├── counts_unfiltered/             # 同上，未過濾
│   │   ├── output.bus
│   │   ├── matrix.ec
│   │   ├── 10x_version2_whitelist.txt
│   │   ├── filter_barcodes.txt
│   │   ├── inspect.json
│   │   └── kb_info.json
│   └── SRR6470907/                        # 約 28 GB
├── module0_raw.h5ad                       # 約 1 GB；13,154 cells × 36,601 genes，layers：mature / nascent / ambiguous
├── module1_processed.h5ad                 # 約 1.1 GB；.X 是 raw counts、完整基因，.obs 有 cell_type / leiden
├── module1_processed_hvg.h5ad             # 約 0.8 GB；log1p + HVG + scaled，PCA / UMAP 已算好
├── module1_processed_gpu_extras/
│   ├── config_resolved.yaml               # 實際生效的 module1 設定（含預設值）
│   ├── adata_annotated_sctype.h5ad        # 同 module1_processed_hvg.h5ad
│   ├── obs_annotated.csv.gz               # 每個細胞的 metadata + UMAP 座標
│   ├── qc_violin_preQC.png
│   ├── qc_violin_postQC.png
│   ├── ElbowPlot.{pdf,png}
│   ├── ElbowPlot_cumvar.{pdf,png}
│   ├── umap_clusters.png
│   ├── umap_samples.png
│   ├── umap_celltype_sctype.png
│   ├── markers.csv                        # 每個 cluster 的 marker genes
│   ├── sctype_scores.csv                  # 每個 cluster × 細胞型別的 scType 分數
│   ├── liana_results.csv                  # LIANA 全部結果
│   ├── singleGroup_significant_LR.csv     # 顯著的 interaction
│   ├── top20_LR_singleGroup.csv           # 排名前 20 的 L-R pair
│   ├── Bubble_singleGroup_all.{pdf,png}
│   ├── Bubble_singleGroup_top20.{pdf,png}
│   ├── Circle_plot_all.{pdf,png}
│   ├── Signaling_strength_heatmap.{pdf,png}
│   ├── docking_protein_list.csv           # 9 個蛋白，含 ligand/receptor 角色與對應的 L-R pair
│   ├── docking_protein_list.txt           # 同上，只有基因名稱，一行一個
│   ├── gpu_step_timing.json
│   └── pipeline_timing.json
├── module2/
│   ├── 01_grn_inference/
│   │   ├── GRN_TF_list.txt
│   │   ├── regulon_mat_all_regulons.csv
│   │   └── regulon_mat_processed_all_regulons.parquet
│   ├── 02_process_add_grn/
│   │   ├── adata_processed_velo.h5ad
│   │   └── umap_leiden.png
│   ├── 03_regvelo_analysis/
│   │   ├── adata_regvelo_output.h5ad
│   │   ├── regvelo_model/
│   │   │   └── model.pt
│   │   └── figures/
│   │       ├── umap_cluster.png
│   │       ├── umap_latent_time.png
│   │       ├── scatter_latent_time.png
│   │       ├── velocity_embedding_stream_class.png
│   │       └── velocity_embedding_stream_cluster.png
│   ├── 04_key_tf_identification/
│   │   └── key_TF_table.csv               # module2 的最終結果
│   └── pipeline_timing.txt
├── module3/
│   ├── protein_list.txt                   # 從 docking_protein_list.txt 複製過來
│   ├── protein/
│   │   ├── download_summary.csv           # 每個蛋白的 UniProt ID 與結構來源
│   │   └── DCC/
│   │       ├── P43146.pdb                 # AlphaFold 結構
│   │       └── info.json
│   ├── diffdock_results/
│   │   └── DCC/
│   │       ├── run.log
│   │       ├── batch/
│   │       │   ├── batch_000001.json      # 藥物 1–30 的 DiffDock 原始輸出
│   │       │   └── batch_000002.json      # 藥物 31–43
│   │       └── top20_rank1/
│   │           ├── selected_ligands.csv   # 前 20% 的藥物，依 confidence 排序
│   │           ├── dropout.csv            # DiffDock 失敗的藥物
│   │           ├── ligand_index.txt
│   │           └── sdf/
│   │               └── <CID>_rank1.sdf
│   ├── unidock_results/
│   │   └── DCC/
│   │       ├── receptor/
│   │       │   └── P43146.pdbqt
│   │       ├── prepared/
│   │       │   └── <CID>_rank1.sdf        # Uni-Dock 的輸入
│   │       ├── paired_grids/
│   │       │   └── <CID>_rank1_grid.json  # 以 DiffDock pose 為中心的搜尋範圍
│   │       ├── paired_batch.json
│   │       └── local_refined/
│   │           ├── <CID>_rank1_out.sdf    # refine 後的 pose
│   │           └── <CID>_rank1_score.txt  # affinity (kcal/mol)
│   └── module3_timing.txt                 # 每個蛋白各步驟的時間
├── docking_summary.csv                    # Step 7 產生的藥物排名表
└── pipeline_timing.txt
```

`module0_kb_count/` 只有 module0 自己會用到。跑完後如果不需要重新定量，可以刪掉，騰出約 50 GB。
