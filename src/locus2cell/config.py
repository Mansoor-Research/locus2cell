"""Settings: the packaged defaults (the study's values), optionally overridden by a user YAML file."""
from __future__ import annotations

import copy
from importlib import resources
from pathlib import Path

import yaml


def _merge(base: dict, new: dict) -> dict:
    """Return `base` with the keys of `new` replacing its values; nested mappings are merged key by key."""
    out = copy.deepcopy(base)
    for k, v in (new or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def load_config(path: str | Path | None = None) -> dict:
    """Return the default settings, with the keys of `path` (a YAML file) replacing the defaults."""
    text = resources.files("locus2cell").joinpath("default_config.yaml").read_text(encoding="utf-8")
    cfg = yaml.safe_load(text)
    if path is not None:
        with open(path, encoding="utf-8") as fh:
            cfg = _merge(cfg, yaml.safe_load(fh) or {})
    if len(set(cfg["cell_types"])) != len(cfg["cell_types"]):
        raise ValueError("cell_types must be unique")
    return cfg
