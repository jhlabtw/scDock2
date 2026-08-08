"""Entry point: `python -m scdock2.cli --config configs/xxx.yaml`."""

from __future__ import annotations

import argparse
import logging
import sys

from scdock2.config import Config
from scdock2.pipeline import run_pipeline


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="scdock2", description="Run the scDock2 pipeline.")
    parser.add_argument(
        "--config", required=True, help="Path to a pipeline config YAML (see configs/)."
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate config and wire up the pipeline without running modules (used by CI).",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Enable debug-level logging."
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    config = Config.from_yaml(args.config)
    run_pipeline(config, dry_run=args.dry_run)
    return 0


if __name__ == "__main__":
    sys.exit(main())
