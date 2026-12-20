#!/usr/bin/env python3

import argparse
import csv
import json
import re
from pathlib import Path

import requests


# ============================================================
# Configuration
# ============================================================

MIN_COVERAGE = 0.80
ORGANISM_ID = 9606

# The 20 standard amino acids, as in scDock v1
# (functions/prepare_receptor.py:keep_protein_only).
STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS",
    "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
}

session = requests.Session()
session.headers.update({
    "User-Agent": "scDock2-receptor-downloader/2.1"
})


# ============================================================
# Arguments
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Download receptor structures from experimental PDB "
            "or AlphaFold DB using a Gene Symbol list."
        )
    )

    parser.add_argument(
        "project_dir",
        type=Path,
        help="Project directory containing protein_list.txt"
    )

    return parser.parse_args()


# ============================================================
# Gene list
# ============================================================

def read_gene_list(input_file):

    with open(input_file) as f:

        genes = {
            line.strip()
            for line in f
            if line.strip()
        }

    return sorted(genes)


# ============================================================
# UniProt
# ============================================================

def get_uniprot(gene):

    search_url = (
        "https://rest.uniprot.org/uniprotkb/search"
    )

    params = {
        "query": (
            f"gene_exact:{gene} "
            f"AND organism_id:{ORGANISM_ID} "
            f"AND reviewed:true"
        ),
        "fields": "accession",
        "format": "json",
        "size": 1,
    }

    r = session.get(
        search_url,
        params=params,
        timeout=30
    )

    r.raise_for_status()

    results = r.json().get(
        "results",
        []
    )

    if not results:
        return None

    accession = (
        results[0]["primaryAccession"]
    )

    # Full UniProt entry
    entry_url = (
        "https://rest.uniprot.org/"
        f"uniprotkb/{accession}.json"
    )

    r = session.get(
        entry_url,
        timeout=30
    )

    r.raise_for_status()

    entry = r.json()

    protein_length = (
        entry["sequence"]["length"]
    )

    protein_name = (
        entry
        .get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value", "")
    )

    return {
        "accession": accession,
        "length": protein_length,
        "protein_name": protein_name,
        "entry": entry,
    }


# ============================================================
# Parse PDB chain mapping
# ============================================================

def parse_chain_mapping(chain_string):

    mappings = []

    if not chain_string:
        return mappings

    groups = chain_string.split(",")

    for group in groups:

        group = group.strip()

        if "=" not in group:
            continue

        chains_part, range_part = (
            group.split("=", 1)
        )

        chains_part = (
            chains_part.strip()
        )

        range_part = (
            range_part.strip()
        )

        match = re.search(
            r"(\d+)\s*-\s*(\d+)",
            range_part
        )

        if not match:
            continue

        start = int(
            match.group(1)
        )

        end = int(
            match.group(2)
        )

        if end < start:
            continue

        chain_ids = re.split(
            r"[/\s]+",
            chains_part
        )

        for chain_id in chain_ids:

            chain_id = (
                chain_id.strip()
            )

            if not chain_id:
                continue

            mappings.append({
                "chain_id": chain_id,
                "start": start,
                "end": end,
            })

    return mappings


# ============================================================
# Experimental PDB candidates
# ============================================================

def get_pdb_candidates(
    uniprot_entry,
    protein_length
):

    candidates = []

    cross_refs = (
        uniprot_entry.get(
            "uniProtKBCrossReferences",
            []
        )
    )

    pdb_refs = [
        ref
        for ref in cross_refs
        if ref.get("database") == "PDB"
    ]

    for ref in pdb_refs:

        pdb_id = (
            ref.get("id", "")
            .upper()
        )

        properties = {}

        for prop in ref.get(
            "properties",
            []
        ):

            key = prop.get("key")
            value = prop.get("value")

            if key:
                properties[key] = value

        method = (
            properties
            .get("Method", "")
            .strip()
        )

        resolution_text = (
            properties
            .get("Resolution", "")
            .strip()
        )

        chains_text = (
            properties
            .get("Chains", "")
            .strip()
        )

        # X-ray / NMR only
        method_upper = (
            method.upper()
        )

        is_xray = (
            "X-RAY" in method_upper
        )

        is_nmr = (
            "NMR" in method_upper
        )

        if not (
            is_xray
            or is_nmr
        ):
            continue

        # Resolution
        resolution = None

        if resolution_text:

            match = re.search(
                r"([0-9]+(?:\.[0-9]+)?)",
                resolution_text
            )

            if match:

                resolution = float(
                    match.group(1)
                )

        # Chain mapping
        chain_mappings = (
            parse_chain_mapping(
                chains_text
            )
        )

        for mapping in chain_mappings:

            covered_residues = (
                mapping["end"]
                - mapping["start"]
                + 1
            )

            coverage = (
                covered_residues
                / protein_length
            )

            candidates.append({
                "pdb_id": pdb_id,
                "chain_id":
                    mapping["chain_id"],
                "start":
                    mapping["start"],
                "end":
                    mapping["end"],
                "covered_residues":
                    covered_residues,
                "coverage":
                    coverage,
                "method":
                    method,
                "resolution":
                    resolution,
                "chains_raw":
                    chains_text,
            })

    return {
        "total_pdb_refs":
            len(pdb_refs),
        "candidates":
            candidates,
    }


# ============================================================
# Select best PDB
# ============================================================

def select_best_pdb(
    uniprot_entry,
    protein_length
):

    result = get_pdb_candidates(
        uniprot_entry,
        protein_length
    )

    total_pdb_refs = (
        result["total_pdb_refs"]
    )

    candidates = (
        result["candidates"]
    )

    qualified = [
        candidate
        for candidate in candidates
        if (
            candidate["coverage"]
            >= MIN_COVERAGE
        )
    ]

    unique_experimental = {
        x["pdb_id"]
        for x in candidates
    }

    unique_qualified = {
        x["pdb_id"]
        for x in qualified
    }

    print(
        f"PDB references found : "
        f"{total_pdb_refs}"
    )

    print(
        f"X-ray/NMR entries    : "
        f"{len(unique_experimental)}"
    )

    print(
        f">=80% chain coverage : "
        f"{len(unique_qualified)}"
    )

    if not qualified:
        return None

    # 1. Highest coverage
    # 2. Resolution available
    # 3. Lowest resolution
    # 4. PDB ID / chain

    def sort_key(x):

        coverage_key = (
            -x["coverage"]
        )

        no_resolution = (
            1
            if x["resolution"] is None
            else 0
        )

        resolution_key = (
            x["resolution"]
            if x["resolution"] is not None
            else float("inf")
        )

        return (
            coverage_key,
            no_resolution,
            resolution_key,
            x["pdb_id"],
            x["chain_id"],
        )

    qualified.sort(
        key=sort_key
    )

    return qualified[0]


# ============================================================
# Download experimental PDB
# ============================================================

def protein_chains_in_pdb(
    pdb_text
):
    """Chain IDs carrying ATOM records in the first model."""

    chains = set()
    model_index = 0

    for line in pdb_text.splitlines():

        tag = line[:6]

        if tag == "MODEL ":
            model_index += 1
            continue

        if model_index > 1:
            continue

        if tag == "ATOM  ":
            chains.add(
                line[21:22]
            )

    return chains


def filter_pdb_chain(
    pdb_text,
    chain_id
):
    """Reduce a PDB entry to one chain's protein atoms.

    Mirrors scDock v1 (functions/download_pdb_chains_from_csv.py
    ChainSelect + prepare_receptor.keep_protein_only):

      - first MODEL only           (NMR ensembles)
      - the target chain only      (drops antibodies, partners, copies)
      - altLoc blank or "A"        (single side-chain conformer)
      - standard amino acids only  (drops HETATM: ligands, glycans,
                                    ions, waters, modified residues)

    Returns (lines, stats). Empty lines means nothing survived, which
    the caller must treat as a failed PDB so AlphaFold is used instead.
    """

    kept = []
    residues = set()
    removed_het = {}
    removed_altloc = 0
    model_index = 0

    chains_present = (
        protein_chains_in_pdb(
            pdb_text
        )
    )

    for line in pdb_text.splitlines():

        tag = line[:6]

        if tag == "MODEL ":
            model_index += 1
            continue

        if model_index > 1:
            continue

        if tag not in ("ATOM  ", "HETATM"):
            continue

        if line[21:22] != chain_id:
            continue

        resname = (
            line[17:20].strip()
        )

        if (
            tag == "HETATM"
            or resname not in STANDARD_AA
        ):

            removed_het[resname] = (
                removed_het.get(resname, 0)
                + 1
            )

            continue

        altloc = line[16:17]

        if altloc not in (" ", "A"):
            removed_altloc += 1
            continue

        kept.append(line)

        residues.add(
            line[22:27]
        )

    stats = {
        "chains_in_entry":
            sorted(chains_present),

        "chains_removed":
            sorted(
                chains_present
                - {chain_id}
            ),

        "atoms_kept":
            len(kept),

        "residues_kept":
            len(residues),

        "hetatm_removed":
            dict(
                sorted(
                    removed_het.items()
                )
            ),

        "altloc_atoms_removed":
            removed_altloc,
    }

    return kept, stats


def download_pdb(
    pdb_id,
    outfile,
    chain_id
):
    """Download a PDB entry and write only `chain_id` to `outfile`.

    The unmodified download is kept under `raw/` for provenance. That
    subdirectory is not matched by run_m3's `gene_dir.glob("*.pdb")`,
    so only the filtered receptor reaches DiffDock and Uni-Dock.
    """

    url = (
        "https://files.rcsb.org/"
        f"download/{pdb_id}.pdb"
    )

    r = session.get(
        url,
        timeout=60
    )

    r.raise_for_status()

    raw_dir = (
        outfile.parent
        / "raw"
    )

    raw_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    (
        raw_dir
        / f"{pdb_id}_full.pdb"
    ).write_bytes(
        r.content
    )

    pdb_text = r.content.decode(
        "utf-8",
        errors="replace"
    )

    lines, stats = (
        filter_pdb_chain(
            pdb_text,
            chain_id
        )
    )

    if not lines:

        raise ValueError(
            f"{pdb_id}: chain '{chain_id}' has no standard-residue "
            f"ATOM records (chains in entry: "
            f"{', '.join(stats['chains_in_entry']) or 'none'})"
        )

    outfile.write_text(
        "\n".join(lines)
        + "\nTER\nEND\n"
    )

    print(
        f"Chain filter : kept chain {chain_id} "
        f"({stats['residues_kept']} residues, "
        f"{stats['atoms_kept']} atoms)"
    )

    if stats["chains_removed"]:

        print(
            f"Chains removed: "
            f"{', '.join(stats['chains_removed'])}"
        )

    if stats["hetatm_removed"]:

        print(
            f"HETATM removed: "
            + ", ".join(
                f"{k}x{v}"
                for k, v in
                stats["hetatm_removed"].items()
            )
        )

    return url, stats


# ============================================================
# AlphaFold
# ============================================================

def get_alphafold_info(
    accession
):

    api_url = (
        "https://alphafold.ebi.ac.uk/"
        f"api/prediction/{accession}"
    )

    r = session.get(
        api_url,
        timeout=30
    )

    if r.status_code == 404:
        return None

    r.raise_for_status()

    results = r.json()

    if not results:
        return None

    info = results[0]

    version = (
        info["latestVersion"]
    )

    model_id = (
        info["modelEntityId"]
    )

    af_url = (
        "https://alphafold.ebi.ac.uk/"
        "files/"
        f"{model_id}-model_v{version}.pdb"
    )

    return {
        "model": model_id,
        "version": version,
        "url": af_url,
    }


def download_alphafold(
    af_info,
    outfile
):

    r = session.get(
        af_info["url"],
        timeout=60
    )

    r.raise_for_status()

    outfile.write_bytes(
        r.content
    )


# ============================================================
# Main
# ============================================================

def main():

    args = parse_args()

    project_dir = (
        args.project_dir.resolve()
    )

    input_file = (
        project_dir
        / "protein_list.txt"
    )

    outdir = (
        project_dir
        / "protein"
    )

    # --------------------------------------------------------
    # Validation
    # --------------------------------------------------------

    if not project_dir.exists():

        raise SystemExit(
            "Project directory does not exist:\n"
            f"{project_dir}"
        )

    if not input_file.exists():

        raise SystemExit(
            "Input file not found:\n"
            f"{input_file}"
        )

    outdir.mkdir(
        exist_ok=True
    )

    genes = read_gene_list(
        input_file
    )

    print("=" * 65)
    print(
        "scDock2 Receptor Downloader v2.1"
    )
    print("=" * 65)

    print(
        f"Project : {project_dir}"
    )

    print(
        f"Input   : {input_file}"
    )

    print(
        f"Output  : {outdir}"
    )

    print(
        f"Genes   : {len(genes)}"
    )

    print(
        "Minimum single-chain coverage: "
        f"{MIN_COVERAGE:.0%}"
    )

    summary = []
    failed = []

    # ========================================================
    # Process genes
    # ========================================================

    for index, gene in enumerate(
        genes,
        start=1
    ):

        accession = ""

        print()
        print("=" * 65)

        print(
            f"[{index}/{len(genes)}] "
            f"{gene}"
        )

        print("=" * 65)

        try:

            # ------------------------------------------------
            # UniProt
            # ------------------------------------------------

            uniprot = get_uniprot(
                gene
            )

            if uniprot is None:

                print(
                    "No reviewed human UniProt."
                )

                failed.append({
                    "Gene": gene,
                    "UniProt": "",
                    "Reason":
                        "No reviewed human UniProt"
                })

                continue

            accession = (
                uniprot["accession"]
            )

            protein_length = (
                uniprot["length"]
            )

            protein_name = (
                uniprot["protein_name"]
            )

            uniprot_entry = (
                uniprot["entry"]
            )

            print(
                f"UniProt : {accession}"
            )

            print(
                f"Length  : "
                f"{protein_length} aa"
            )

            if protein_name:

                print(
                    f"Protein : "
                    f"{protein_name}"
                )

            gene_dir = (
                outdir / gene
            )

            gene_dir.mkdir(
                exist_ok=True
            )

            # ------------------------------------------------
            # Experimental PDB
            # ------------------------------------------------

            print()
            print(
                "Searching UniProt "
                "PDB cross-references..."
            )

            best_pdb = (
                select_best_pdb(
                    uniprot_entry,
                    protein_length
                )
            )

            pdb_download_success = False

            # ------------------------------------------------
            # Try experimental PDB
            # ------------------------------------------------

            if best_pdb is not None:

                pdb_id = (
                    best_pdb["pdb_id"]
                )

                chain_id = (
                    best_pdb["chain_id"]
                )

                coverage = (
                    best_pdb["coverage"]
                )

                covered_residues = (
                    best_pdb[
                        "covered_residues"
                    ]
                )

                method = (
                    best_pdb["method"]
                )

                resolution = (
                    best_pdb["resolution"]
                )

                pdb_start = (
                    best_pdb["start"]
                )

                pdb_end = (
                    best_pdb["end"]
                )

                print()
                print(
                    f"Selected PDB : "
                    f"{pdb_id}"
                )

                print(
                    f"Target chain : "
                    f"{chain_id}"
                )

                print(
                    f"UniProt range: "
                    f"{pdb_start}-{pdb_end}"
                )

                print(
                    f"Coverage     : "
                    f"{coverage:.2%} "
                    f"({covered_residues}/"
                    f"{protein_length})"
                )

                print(
                    f"Method       : "
                    f"{method}"
                )

                if resolution is not None:

                    print(
                        f"Resolution   : "
                        f"{resolution:.2f} Å"
                    )

                else:

                    print(
                        "Resolution   : N/A"
                    )

                pdb_file = (
                    gene_dir
                    / f"{pdb_id}.pdb"
                )

                # --------------------------------------------
                # PDB download + rollback protection
                # --------------------------------------------

                filter_stats = None

                already_filtered = False

                if pdb_file.exists():

                    stale_chains = (
                        protein_chains_in_pdb(
                            pdb_file.read_text(
                                errors="replace"
                            )
                        )
                        - {chain_id}
                    )

                    if stale_chains:

                        # Written before chain filtering existed:
                        # it still carries other chains, so rebuild
                        # it rather than docking against them.
                        print(
                            f"Existing PDB also contains chain(s) "
                            f"{', '.join(sorted(stale_chains))}; "
                            f"re-downloading and filtering."
                        )

                    else:

                        print(
                            "PDB already exists, "
                            "skip download."
                        )

                        pdb_url = (
                            "https://files.rcsb.org/"
                            f"download/{pdb_id}.pdb"
                        )

                        pdb_download_success = True

                        already_filtered = True

                if not already_filtered:

                    print(
                        "Downloading full "
                        "PDB entry..."
                    )

                    try:

                        pdb_url, filter_stats = (
                            download_pdb(
                                pdb_id,
                                pdb_file,
                                chain_id
                            )
                        )

                        pdb_download_success = True

                    except requests.exceptions.RequestException as e:

                        print(
                            f"PDB download failed: "
                            f"{e}"
                        )

                        print(
                            "Falling back to "
                            "AlphaFold DB..."
                        )

                        pdb_download_success = False

                    except ValueError as e:

                        print(
                            f"PDB chain filter failed: "
                            f"{e}"
                        )

                        print(
                            "Falling back to "
                            "AlphaFold DB..."
                        )

                        if pdb_file.exists():
                            pdb_file.unlink()

                        pdb_download_success = False

                # --------------------------------------------
                # PDB success
                # --------------------------------------------

                if pdb_download_success:

                    metadata = {
                        "gene":
                            gene,

                        "uniprot":
                            accession,

                        "protein_name":
                            protein_name,

                        "protein_length":
                            protein_length,

                        "source":
                            "PDB",

                        "pdb_id":
                            pdb_id,

                        "target_chain":
                            chain_id,

                        "uniprot_start":
                            pdb_start,

                        "uniprot_end":
                            pdb_end,

                        "chain_coverage":
                            coverage,

                        "covered_residues":
                            covered_residues,

                        "method":
                            method,

                        "resolution":
                            resolution,

                        "chains_raw":
                            best_pdb[
                                "chains_raw"
                            ],

                        "chain_filter":
                            filter_stats,

                        "pdb_file":
                            pdb_file.name,

                        "url":
                            pdb_url,
                    }

                    with open(
                        gene_dir
                        / "info.json",
                        "w"
                    ) as f:

                        json.dump(
                            metadata,
                            f,
                            indent=4
                        )

                    summary.append({
                        "Gene":
                            gene,

                        "UniProt":
                            accession,

                        "Protein_Name":
                            protein_name,

                        "Protein_Length":
                            protein_length,

                        "Source":
                            "PDB",

                        "PDB_ID":
                            pdb_id,

                        "Target_Chain":
                            chain_id,

                        "UniProt_Range":
                            f"{pdb_start}-{pdb_end}",

                        "Coverage":
                            round(
                                coverage * 100,
                                2
                            ),

                        "Covered_Residues":
                            covered_residues,

                        "Method":
                            method,

                        "Resolution":
                            resolution
                            if resolution is not None
                            else "",

                        "File":
                            str(
                                Path(gene)
                                / pdb_file.name
                            ),
                    })

                    print(
                        "Done (PDB)"
                    )

                    continue

            # ------------------------------------------------
            # AlphaFold fallback
            # ------------------------------------------------

            if best_pdb is None:

                print()
                print(
                    "No X-ray/NMR structure "
                    "with >=80% single-chain "
                    "coverage."
                )

            print(
                "Trying AlphaFold DB..."
            )

            af_info = (
                get_alphafold_info(
                    accession
                )
            )

            if af_info is None:

                print(
                    "No AlphaFold model."
                )

                failed.append({
                    "Gene":
                        gene,

                    "UniProt":
                        accession,

                    "Reason":
                        (
                            "No usable experimental "
                            "PDB and no AlphaFold model"
                        ),
                })

                continue

            af_file = (
                gene_dir
                / f"{accession}.pdb"
            )

            if not af_file.exists():

                print(
                    f"Downloading "
                    f"{af_info['model']} "
                    f"v{af_info['version']}..."
                )

                download_alphafold(
                    af_info,
                    af_file
                )

            else:

                print(
                    "AlphaFold file already "
                    "exists, skip download."
                )

            metadata = {
                "gene":
                    gene,

                "uniprot":
                    accession,

                "protein_name":
                    protein_name,

                "protein_length":
                    protein_length,

                "source":
                    "AlphaFold",

                "model":
                    af_info["model"],

                "version":
                    af_info["version"],

                "pdb_file":
                    af_file.name,

                "url":
                    af_info["url"],
            }

            with open(
                gene_dir
                / "info.json",
                "w"
            ) as f:

                json.dump(
                    metadata,
                    f,
                    indent=4
                )

            summary.append({
                "Gene":
                    gene,

                "UniProt":
                    accession,

                "Protein_Name":
                    protein_name,

                "Protein_Length":
                    protein_length,

                "Source":
                    "AlphaFold",

                "PDB_ID":
                    "",

                "Target_Chain":
                    "",

                "UniProt_Range":
                    "",

                "Coverage":
                    "",

                "Covered_Residues":
                    "",

                "Method":
                    "",

                "Resolution":
                    "",

                "File":
                    str(
                        Path(gene)
                        / af_file.name
                    ),
            })

            print(
                "Done (AlphaFold)"
            )

        # ====================================================
        # Errors
        # ====================================================

        except requests.exceptions.HTTPError as e:

            print(
                f"HTTP Error: {e}"
            )

            failed.append({
                "Gene":
                    gene,

                "UniProt":
                    accession,

                "Reason":
                    f"HTTP Error: {e}",
            })

        except requests.exceptions.RequestException as e:

            print(
                f"Network Error: {e}"
            )

            failed.append({
                "Gene":
                    gene,

                "UniProt":
                    accession,

                "Reason":
                    f"Network Error: {e}",
            })

        except Exception as e:

            print(
                f"Unexpected Error: {e}"
            )

            failed.append({
                "Gene":
                    gene,

                "UniProt":
                    accession,

                "Reason":
                    f"Unexpected Error: {e}",
            })

    # ========================================================
    # Save download_summary.csv
    # ========================================================

    summary_file = (
        outdir
        / "download_summary.csv"
    )

    summary_fields = [
        "Gene",
        "UniProt",
        "Protein_Name",
        "Protein_Length",
        "Source",
        "PDB_ID",
        "Target_Chain",
        "UniProt_Range",
        "Coverage",
        "Covered_Residues",
        "Method",
        "Resolution",
        "File",
    ]

    with open(
        summary_file,
        "w",
        newline="",
        encoding="utf-8"
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=summary_fields
        )

        writer.writeheader()

        writer.writerows(
            summary
        )

    # ========================================================
    # Save failed_downloads.csv
    # ========================================================

    failed_file = (
        outdir
        / "failed_downloads.csv"
    )

    if failed:

        with open(
            failed_file,
            "w",
            newline="",
            encoding="utf-8"
        ) as f:

            writer = csv.DictWriter(
                f,
                fieldnames=[
                    "Gene",
                    "UniProt",
                    "Reason",
                ]
            )

            writer.writeheader()

            writer.writerows(
                failed
            )

    else:

        if failed_file.exists():
            failed_file.unlink()

    # ========================================================
    # Final report
    # ========================================================

    pdb_count = sum(
        1
        for row in summary
        if row["Source"] == "PDB"
    )

    af_count = sum(
        1
        for row in summary
        if row["Source"] == "AlphaFold"
    )

    print()
    print("=" * 60)
    print("Download Summary")
    print("=" * 60)

    print(
        f"Total genes : {len(genes)}"
    )

    print(
        f"PDB         : {pdb_count}"
    )

    print(
        f"AlphaFold   : {af_count}"
    )

    print(
        f"Failed      : {len(failed)}"
    )

    print()
    print(
        f"Summary CSV : "
        f"{summary_file}"
    )

    if failed:

        print(
            f"Failed CSV  : "
            f"{failed_file}"
        )


if __name__ == "__main__":
    main()