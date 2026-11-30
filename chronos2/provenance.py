"""Metadata block for every output: git commit, config SHA-256, SHA-256 of every input file.

Person-level tables go to work/ (git-ignored). Aggregate outputs go to the results folder and
carry the same block both inside the Parquet schema and in a <name>.meta.json sidecar.
"""
import datetime as _dt
import hashlib
import json
import subprocess
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .config import ROOT

_SHA_CACHE = {}


def sha256_file(p):
    p = Path(p)
    key = (str(p), p.stat().st_mtime_ns, p.stat().st_size)
    if key not in _SHA_CACHE:
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        _SHA_CACHE[key] = h.hexdigest()
    return _SHA_CACHE[key]


def git_state():
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                                text=True, check=True).stdout.strip()
        # dirty = uncommitted changes to tracked files (untracked outputs such as sim_runs/ don't count)
        dirty = bool(subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=ROOT,
                                    capture_output=True, text=True).stdout.strip())
    except Exception:
        commit, dirty = "unknown", True
    return commit, dirty


def meta_block(cfg, inputs, **extra):
    commit, dirty = git_state()
    return {
        "git_commit": commit,
        "git_dirty": dirty,
        "config_sha256": cfg["_sha256"],
        "inputs": {str(Path(p).relative_to(ROOT) if Path(p).is_relative_to(ROOT) else p): sha256_file(p)
                   for p in sorted(set(map(str, inputs))) if Path(p).exists()},
        "created": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        **extra,
    }


def write_parquet(df, path, meta):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    t = pa.Table.from_pandas(df, preserve_index=True)
    md = dict(t.schema.metadata or {})
    md[b"chronos2"] = json.dumps(meta, default=str).encode()
    pq.write_table(t.replace_schema_metadata(md), path)
    Path(str(path) + ".meta.json").write_text(json.dumps(meta, indent=2, default=str))
    return path


def read_parquet(path):
    path = Path(path)
    t = pq.read_table(path)
    raw = (t.schema.metadata or {}).get(b"chronos2")
    return t.to_pandas(), (json.loads(raw) if raw else {})


def write_json(obj, path, meta):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"meta": meta, "data": obj}, indent=2, default=str))
    return path


def frame_from(obj):
    return obj if isinstance(obj, pd.DataFrame) else pd.DataFrame(obj)
