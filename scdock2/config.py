"""Load and validate the pipeline's YAML config.

Keeping this separate from cli.py/pipeline.py means both the CLI and any
notebook/test code can build a `Config` the same way, and validation lives
in exactly one place.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml


@dataclass
class Config:
    """Typed view over the config YAML.

    Extend this as module0~3 grow real parameters — prefer adding fields
    here (with defaults) over reaching into a raw dict everywhere else.
    """

    output_dir: Path

    # Optional: module0 now builds its own paths from its `reference`/
    # `kb_count` config (see module0_xxx/core.py), so there's no longer a
    # single generic "raw input file" every pipeline needs. Kept around
    # for modules/configs that do still point at one input file/dir.
    input_path: Path | None = None

    module0: dict[str, Any] = field(default_factory=dict)
    module1: dict[str, Any] = field(default_factory=dict)
    module2: dict[str, Any] = field(default_factory=dict)
    module3: dict[str, Any] = field(default_factory=dict)

    raw: dict[str, Any] = field(default_factory=dict, repr=False)

    @classmethod
    def from_yaml(cls, path: str | Path) -> "Config":
        path = Path(path)
        with path.open("r") as f:
            raw = yaml.safe_load(f) or {}
        return cls.from_dict(raw)

    @classmethod
    def from_dict(cls, raw: dict[str, Any]) -> "Config":
        try:
            return cls(
                output_dir=Path(raw["output_dir"]).expanduser(),
                input_path=Path(raw["input_path"]).expanduser() if raw.get("input_path") else None,
                module0=raw.get("module0", {}),
                module1=raw.get("module1", {}),
                module2=raw.get("module2", {}),
                module3=raw.get("module3", {}),
                raw=raw,
            )
        except KeyError as e:
            raise ValueError(f"Missing required config key: {e}") from e

    def validate(self) -> None:
        """Raise ValueError on anything the pipeline can't proceed with."""
        if self.input_path is not None and not self.input_path.exists():
            raise ValueError(f"input_path does not exist: {self.input_path}")
