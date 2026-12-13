"""Defaults of wgs-input-checker: read wic_defaults.json and apply a --config file."""

from __future__ import annotations

import json
import math
from pathlib import Path

DEFAULTS_PATH = Path(__file__).resolve().parent / "wic_defaults.json"


class ConfigError(ValueError):
    pass


def load_defaults(config: Path | None = None) -> dict:
    """Return {name: value}. A --config file holds {name: value}; an unknown name, or a value of
    another type than the default's, is refused."""
    raw = json.loads(DEFAULTS_PATH.read_text(encoding="utf-8"))
    values = {k: v["value"] for k, v in raw.items() if not k.startswith("_")}
    if config is None:
        return values
    try:
        override = json.loads(Path(config).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ConfigError(f"--config {Path(config).name}: {error}") from error
    if not isinstance(override, dict):
        raise ConfigError(f"--config {Path(config).name}: must hold one JSON object of name: value")
    unknown = sorted(set(override) - set(values))
    if unknown:
        raise ConfigError(f"--config {Path(config).name}: unknown names {unknown}")
    for name, value in override.items():
        default = values[name]
        number = (int, float)
        if isinstance(default, number) and not isinstance(default, bool):
            if isinstance(value, bool) or not isinstance(value, number) or not math.isfinite(value):
                raise ConfigError(f"--config: {name} must be a finite number")
        elif type(value) is not type(default):
            raise ConfigError(f"--config: {name} must be a {type(default).__name__}")
        values[name] = value
    return values
