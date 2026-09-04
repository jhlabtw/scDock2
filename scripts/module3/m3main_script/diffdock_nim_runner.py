#!/usr/bin/env python3
"""
Run batch molecular docking against a local NVIDIA BioNeMo DiffDock NIM.

Input:
    - One receptor PDB file
    - One dataset directory containing individual .sdf ligand files

Output:
    - One JSON response per batch:
        batch_000001.json
        batch_000002.json
        ...

The runner:
    - checks NIM readiness before starting
    - combines individual SDF files in memory
    - keeps only the first record in a .sdf that holds more than one (e.g. multiple
      conformers stacked in one PubChem 3D export), logging a warning to run.log
      when it does
    - submits batches sequentially
    - skips valid existing batch JSON files by default
    - saves each response atomically
    - writes progress and errors to run.log

Example:
    python3 diffdock_nim_runner.py \
        --protein receptor.pdb \
        --dataset FDA_SDF \
        --output results \
        --batch-size 30

Requires:
    pip install requests
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import sys
import time
from pathlib import Path
from typing import Any, Iterable

import requests


DEFAULT_BASE_URL = "http://localhost:8000"
GENERATE_ENDPOINT = "/molecular-docking/diffdock/generate"
READY_ENDPOINT = "/v1/health/ready"
MODELS_ENDPOINT = "/v1/models"


def natural_sort_key(path: Path) -> list[Any]:
    """Sort filenames naturally, so 2.sdf comes before 10.sdf."""
    return [
        int(part) if part.isdigit() else part.casefold()
        for part in re.split(r"(\d+)", path.name)
    ]


def format_duration(seconds: float) -> str:
    seconds = max(0, int(seconds))
    hours, remainder = divmod(seconds, 3600)
    minutes, secs = divmod(remainder, 60)

    if hours:
        return f"{hours}h {minutes:02d}m {secs:02d}s"
    if minutes:
        return f"{minutes}m {secs:02d}s"
    return f"{secs}s"


def chunked(items: list[Path], size: int) -> Iterable[list[Path]]:
    for start in range(0, len(items), size):
        yield items[start:start + size]


def looks_like_sdf(text: str) -> bool:
    return "M  END" in text or "$$$$" in text


def normalize_sdf_record(text: str, source: Path) -> str:
    """
    Normalize one ligand file into one SDF record.

    A single input file is expected to contain one molecule. If it already ends
    with '$$$$', the delimiter is retained. Otherwise, one is appended. A file
    holding more than one record (e.g. multiple conformers stacked in one
    PubChem 3D SDF export) is trimmed down to just the first record, rather than
    failing the whole batch -- see the warning logged when this happens.
    """
    normalized = text.replace("\r\n", "\n").replace("\r", "\n").strip()

    if not normalized:
        raise ValueError(f"Empty SDF file: {source}")

    if not looks_like_sdf(normalized):
        raise ValueError(f"File does not look like SDF: {source}")

    record_count = normalized.count("$$$$")
    if record_count > 1:
        logging.warning(
            "%s has %d SDF records (expected 1) -- using only the first, the "
            "rest are discarded.",
            source, record_count,
        )
        normalized = normalized.split("$$$$", 1)[0].rstrip()

    if normalized.endswith("$$$$"):
        return normalized + "\n"

    return normalized + "\n$$$$\n"


def build_multi_sdf(files: list[Path]) -> str:
    records: list[str] = []

    for path in files:
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            text = path.read_text(encoding="latin-1")

        records.append(normalize_sdf_record(text, path))

    return "".join(records)


def valid_json_file(path: Path) -> bool:
    if not path.exists() or path.stat().st_size == 0:
        return False

    try:
        with path.open("r", encoding="utf-8") as handle:
            json.load(handle)
        return True
    except (OSError, json.JSONDecodeError):
        return False


def atomic_write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".part")

    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
        handle.flush()

    temporary.replace(path)


class DiffDockNIMRunner:
    def __init__(
        self,
        base_url: str,
        protein: Path,
        dataset: Path,
        output: Path,
        batch_size: int = 30,
        num_poses: int = 10,
        time_divisions: int = 20,
        steps: int = 18,
        save_trajectory: bool = False,
        skip_gen_conformer: bool = False,
        is_staged: bool = False,
        timeout: float = 1800.0,
        retries: int = 2,
        retry_delay: float = 5.0,
        redock: bool = False,
    ):
        self.base_url = base_url.rstrip("/")
        self.protein = protein
        self.dataset = dataset
        self.output = output
        self.batch_size = batch_size
        self.num_poses = num_poses
        self.time_divisions = time_divisions
        self.steps = steps
        self.save_trajectory = save_trajectory
        self.skip_gen_conformer = skip_gen_conformer
        self.is_staged = is_staged
        self.timeout = timeout
        self.retries = retries
        self.retry_delay = retry_delay
        self.redock = redock

        self.session = requests.Session()
        self.session.headers.update({"Content-Type": "application/json"})

    @property
    def generate_url(self) -> str:
        return self.base_url + GENERATE_ENDPOINT

    def validate_inputs(self) -> None:
        if not self.protein.is_file():
            raise FileNotFoundError(f"Protein file not found: {self.protein}")

        if not self.dataset.is_dir():
            raise NotADirectoryError(f"Dataset directory not found: {self.dataset}")

        if self.batch_size < 1:
            raise ValueError("--batch-size must be at least 1")

        if not 1 <= self.num_poses <= 100:
            raise ValueError("--num-poses must be between 1 and 100")

        if not 3 <= self.time_divisions <= 20:
            raise ValueError("--time-divisions must be between 3 and 20")

        if not 1 <= self.steps <= 18:
            raise ValueError("--steps must be between 1 and 18")

        if self.timeout <= 0:
            raise ValueError("--timeout must be greater than 0")

        if self.retries < 1:
            raise ValueError("--retries must be at least 1")

    def check_ready(self) -> None:
        url = self.base_url + READY_ENDPOINT

        try:
            response = self.session.get(url, timeout=30)
            response.raise_for_status()
        except requests.RequestException as exc:
            raise RuntimeError(f"DiffDock NIM readiness check failed: {exc}") from exc

        try:
            ready = response.json()
        except json.JSONDecodeError:
            ready = response.text.strip().lower()

        if ready not in (True, "true"):
            raise RuntimeError(
                f"DiffDock NIM is not ready. Response: {response.text.strip()}"
            )

        logging.info("DiffDock NIM is ready: %s", self.base_url)

    def log_model_info(self) -> None:
        url = self.base_url + MODELS_ENDPOINT

        try:
            response = self.session.get(url, timeout=30)
            response.raise_for_status()
            data = response.json()
            models = [
                item.get("id", "unknown")
                for item in data.get("data", [])
                if isinstance(item, dict)
            ]
            if models:
                logging.info("Available model(s): %s", ", ".join(models))
        except (requests.RequestException, json.JSONDecodeError) as exc:
            logging.warning("Unable to read NIM model information: %s", exc)

    def collect_ligands(self) -> list[Path]:
        ligands = sorted(self.dataset.glob("*.sdf"), key=natural_sort_key)

        if not ligands:
            raise RuntimeError(f"No .sdf files found in: {self.dataset}")

        logging.info("Found %d SDF ligand files", len(ligands))
        return ligands

    def submit_batch(self, files: list[Path], protein_content: str) -> dict[str, Any]:
        ligand_content = build_multi_sdf(files)

        payload = {
            "protein": protein_content,
            "ligand": ligand_content,
            "ligand_file_type": "sdf",
            "num_poses": self.num_poses,
            "time_divisions": self.time_divisions,
            "steps": self.steps,
            "save_trajectory": self.save_trajectory,
            "skip_gen_conformer": self.skip_gen_conformer,
            "is_staged": self.is_staged,
        }

        last_error: Exception | None = None

        for attempt in range(1, self.retries + 1):
            try:
                response = self.session.post(
                    self.generate_url,
                    json=payload,
                    timeout=self.timeout,
                )

                if not response.ok:
                    body = response.text[:4000]
                    raise RuntimeError(
                        f"HTTP {response.status_code}: {body}"
                    )

                try:
                    data = response.json()
                except json.JSONDecodeError as exc:
                    raise RuntimeError(
                        f"NIM returned non-JSON content: {response.text[:1000]}"
                    ) from exc

                if not isinstance(data, dict):
                    raise RuntimeError(
                        f"Unexpected NIM response type: {type(data).__name__}"
                    )

                return data

            except (requests.RequestException, RuntimeError) as exc:
                last_error = exc

                if attempt >= self.retries:
                    break

                wait = self.retry_delay * attempt
                logging.warning(
                    "Batch request failed (%d/%d): %s; retrying in %.1f s",
                    attempt,
                    self.retries,
                    exc,
                    wait,
                )
                time.sleep(wait)

        raise RuntimeError(
            f"Batch request failed after {self.retries} attempt(s): {last_error}"
        )

    def run(self) -> int:
        self.validate_inputs()
        self.output.mkdir(parents=True, exist_ok=True)

        batch_dir = self.output / "batch"
        batch_dir.mkdir(parents=True, exist_ok=True)

        self.check_ready()
        self.log_model_info()

        ligands = self.collect_ligands()
        batches = list(chunked(ligands, self.batch_size))
        total_batches = len(batches)

        protein_content = self.protein.read_text(
            encoding="utf-8",
            errors="replace",
        )

        run_started = time.perf_counter()
        completed_this_run = 0
        skipped = 0
        failed = 0

        logging.info(
            "Starting run: ligands=%d batches=%d batch_size=%d",
            len(ligands),
            total_batches,
            self.batch_size,
        )

        for batch_index, files in enumerate(batches, start=1):
            output_file = batch_dir / f"batch_{batch_index:06d}.json"

            first_number = (batch_index - 1) * self.batch_size + 1
            last_number = first_number + len(files) - 1

            if valid_json_file(output_file) and not self.redock:
                skipped += 1
                logging.info(
                    "[%d/%d] SKIP existing batch; ligands %d-%d; output=%s",
                    batch_index,
                    total_batches,
                    first_number,
                    last_number,
                    output_file,
                )
                continue

            logging.info(
                "[%d/%d] START ligands %d-%d (%d files): %s ... %s",
                batch_index,
                total_batches,
                first_number,
                last_number,
                len(files),
                files[0].name,
                files[-1].name,
            )

            batch_started = time.perf_counter()

            try:
                result = self.submit_batch(files, protein_content)
                atomic_write_json(output_file, result)
            except Exception as exc:
                failed += 1
                logging.error(
                    "[%d/%d] FAILED ligands %d-%d: %s",
                    batch_index,
                    total_batches,
                    first_number,
                    last_number,
                    exc,
                )
                continue

            batch_elapsed = time.perf_counter() - batch_started
            completed_this_run += 1

            processed_batches = completed_this_run + skipped
            remaining_batches = total_batches - processed_batches

            average_batch_time = (
                (time.perf_counter() - run_started) / completed_this_run
                if completed_this_run
                else 0.0
            )
            eta = average_batch_time * remaining_batches

            logging.info(
                "[%d/%d] OK ligands %d-%d; time=%s; ETA=%s; output=%s",
                batch_index,
                total_batches,
                first_number,
                last_number,
                format_duration(batch_elapsed),
                format_duration(eta),
                output_file,
            )

        total_elapsed = time.perf_counter() - run_started

        logging.info(
            "Finished: completed=%d skipped=%d failed=%d total_batches=%d elapsed=%s",
            completed_this_run,
            skipped,
            failed,
            total_batches,
            format_duration(total_elapsed),
        )

        print()
        print("=" * 60)
        print("DiffDock NIM run finished")
        print(f"Ligands          : {len(ligands)}")
        print(f"Total batches    : {total_batches}")
        print(f"Completed now    : {completed_this_run}")
        print(f"Skipped existing : {skipped}")
        print(f"Failed batches   : {failed}")
        print(f"Elapsed          : {format_duration(total_elapsed)}")
        print(f"Output directory : {self.output}")
        print("=" * 60)

        return 1 if failed else 0


def configure_logging(output_dir: Path, verbose: bool = False) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / "run.log"

    handlers: list[logging.Handler] = [
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(log_file, encoding="utf-8"),
    ]

    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=handlers,
        force=True,
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run a folder of SDF ligands against a local DiffDock NIM."
    )

    parser.add_argument("--protein", type=Path, required=True)
    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("diffdock_results"))
    parser.add_argument("--base-url", default=DEFAULT_BASE_URL)

    parser.add_argument("--batch-size", type=int, default=30)
    parser.add_argument("--num-poses", type=int, default=10)
    parser.add_argument("--time-divisions", type=int, default=20)
    parser.add_argument("--steps", type=int, default=18)

    parser.add_argument("--save-trajectory", action="store_true")
    parser.add_argument("--skip-gen-conformer", action="store_true")
    parser.add_argument("--is-staged", action="store_true")

    parser.add_argument(
        "--timeout",
        type=float,
        default=1800.0,
        help="POST request timeout in seconds (default: 1800).",
    )
    parser.add_argument(
        "--retries",
        type=int,
        default=2,
        help="Total attempts per failed batch (default: 2).",
    )
    parser.add_argument(
        "--retry-delay",
        type=float,
        default=5.0,
        help="Base delay between retries in seconds (default: 5).",
    )
    parser.add_argument(
        "--redock",
        action="store_true",
        help="Re-run batches even when valid output JSON already exists.",
    )
    parser.add_argument("--verbose", action="store_true")

    return parser


def main() -> int:
    args = build_parser().parse_args()
    configure_logging(args.output, args.verbose)

    runner = DiffDockNIMRunner(
        base_url=args.base_url,
        protein=args.protein,
        dataset=args.dataset,
        output=args.output,
        batch_size=args.batch_size,
        num_poses=args.num_poses,
        time_divisions=args.time_divisions,
        steps=args.steps,
        save_trajectory=args.save_trajectory,
        skip_gen_conformer=args.skip_gen_conformer,
        is_staged=args.is_staged,
        timeout=args.timeout,
        retries=args.retries,
        retry_delay=args.retry_delay,
        redock=args.redock,
    )

    try:
        return runner.run()
    except KeyboardInterrupt:
        logging.warning("Interrupted by user.")
        return 130
    except Exception as exc:
        logging.exception("Fatal error: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
