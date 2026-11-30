"""Load the frozen YAML config, compute its canonical hash, derive seeds."""
import hashlib
import json
import zlib
from pathlib import Path

import yaml

PKG = Path(__file__).resolve().parent
ROOT = PKG.parent
DEFAULT = PKG / "config.yaml"


def load(path=DEFAULT):
    cfg = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    cfg["_path"] = str(Path(path).resolve())
    cfg["_sha256"] = config_hash(cfg)
    return cfg


def config_hash(cfg):
    """SHA-256 of the parsed config (key-sorted JSON), so whitespace and comments don't count."""
    clean = {k: v for k, v in cfg.items() if not k.startswith("_")}
    blob = json.dumps(clean, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(blob.encode()).hexdigest()


def path(cfg, key):
    p = Path(cfg["paths"][key])
    return p if p.is_absolute() else ROOT / p


def seed(cfg, *parts):
    """crc32(stage|tier|edge|replicate) + base seed, as DAG1 run_state.py does."""
    tag = "|".join(str(p) for p in parts)
    return (int(cfg["seed"]) + zlib.crc32(tag.encode())) % (2 ** 32)
