"""Download one 3D SDF per CAS number from PubChem, for module3's DRUG_FOLDER.

Same input as the original scDock (a cas.txt with one CAS number per line), plus a
fallback for CAS numbers that PubChem maps to a salt or hydrate without a 3D conformer
(e.g. Lisinopril 83915-83-7 -> Lisinopril dihydrate): the parent compound is tried instead.

    python examples/drug_dataset/download_sdf.py \
        --cas examples/drug_dataset/cas.txt \
        --out data/drugs/sdf43 \
        --info data/drugs/sdf43/drug_info.csv

Writes <out>/<CAS>.sdf for every CAS that has a 3D conformer, and --info as a
cas,cid,name table -- module3's results are named by CID, so this maps them back.
"""
import argparse
import csv
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"


def fetch(url: str) -> bytes | None:
    """GET url, returning None on 404 and retrying when PubChem is busy."""
    for attempt in range(5):
        time.sleep(0.25)  # PubChem allows at most 5 requests per second
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code not in (500, 503, 504):
                raise
        except urllib.error.URLError:
            pass
        time.sleep(2 ** attempt)
    raise RuntimeError(f"PubChem did not respond: {url}")


def cids_for_name(name: str) -> list[str]:
    body = fetch(f"{PUG}/compound/name/{urllib.parse.quote(name)}/cids/TXT")
    return body.decode().split() if body else []


def parent_cid(cid: str) -> str | None:
    body = fetch(f"{PUG}/compound/cid/{cid}/cids/TXT?cids_type=parent")
    return body.decode().split()[0] if body else None


def sdf_3d(cid: str) -> bytes | None:
    return fetch(f"{PUG}/compound/cid/{cid}/SDF?record_type=3d")


def title(cid: str) -> str:
    body = fetch(f"{PUG}/compound/cid/{cid}/property/Title/TXT")
    return body.decode().strip() if body else ""


def resolve(cas: str) -> tuple[str, bytes] | None:
    """Return (cid, 3D SDF) for a CAS number, falling back to the parent compound."""
    for cid in cids_for_name(cas):
        sdf = sdf_3d(cid)
        if sdf:
            return cid, sdf
        parent = parent_cid(cid)
        if parent and parent != cid:
            sdf = sdf_3d(parent)
            if sdf:
                return parent, sdf
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cas", required=True, help="Text file with one CAS number per line.")
    parser.add_argument("--out", required=True, help="Directory to write <CAS>.sdf files to.")
    parser.add_argument("--info", required=True, help="CSV to write the cas,cid,name table to.")
    args = parser.parse_args()

    with open(args.cas) as f:
        cas_numbers = [line.strip() for line in f if line.strip()]
    os.makedirs(args.out, exist_ok=True)

    rows, failed = [], []
    for cas in cas_numbers:
        hit = resolve(cas)
        if hit is None:
            print(f"[FAIL] {cas}: no 3D conformer in PubChem")
            failed.append(cas)
            continue
        cid, sdf = hit
        with open(os.path.join(args.out, f"{cas}.sdf"), "wb") as f:
            f.write(sdf)
        name = title(cid)
        rows.append({"cas": cas, "cid": cid, "name": name})
        print(f"[OK]   {cas}  CID {cid}  {name}")

    with open(args.info, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["cas", "cid", "name"])
        writer.writeheader()
        writer.writerows(rows)

    print(f"{len(rows)}/{len(cas_numbers)} downloaded to {args.out}; table -> {args.info}")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
