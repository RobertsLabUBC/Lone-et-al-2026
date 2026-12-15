"""Read the analysis settings from config/analysis_config.yaml."""

from __future__ import annotations

import copy
from pathlib import Path

import yaml

PIPELINE_DIR = Path(__file__).resolve().parent.parent
DEFAULT_CONFIG = PIPELINE_DIR / "config" / "analysis_config.yaml"


def load_config(path: str | Path = DEFAULT_CONFIG) -> dict:
    """Load the YAML settings file and return it as a dictionary."""
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg["_config_file"] = str(Path(path).resolve())
    return cfg


def resolve(cfg: dict, relative_path: str) -> Path:
    """Turn a path written in the config (relative to the pipeline folder) into a full path."""
    p = Path(relative_path)
    return p if p.is_absolute() else (PIPELINE_DIR / p).resolve()


def results_dir(cfg: dict, segmentation: str) -> Path:
    """results/<segmentation>/, with tables, figures and intermediate sub-folders."""
    out = resolve(cfg, cfg["paths"]["results"]) / segmentation
    for sub in ("tables", "figures", "intermediate"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    return out


def with_override(cfg: dict, dotted_key: str, value) -> dict:
    """
    Return a COPY of the settings with one value changed, e.g.
    with_override(cfg, "edges.inside_band_um", 100). Used by the sensitivity analysis.
    """
    new = copy.deepcopy(cfg)
    node = new
    *parents, last = dotted_key.split(".")
    for key in parents:
        node = node[key]
    if last not in node:
        raise KeyError(f"Unknown setting: {dotted_key}")
    node[last] = value
    return new
