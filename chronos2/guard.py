"""Gate for analyses on real cohort data that must be pre-registered.

Stage 6, Stage 7 confirmatory, Stage 8 confirmatory and any lipid analysis may only run on real data when
  (a) chronos2/prereg/stage6_prereg.json is committed in git (tracked, no uncommitted changes), its
      `config_sha256` equals the current config hash, and the same hash is passed as `--prereg <hash>`;
  (b) Gautam or Wordson has given an explicit go-ahead in the session that runs it.
(b) cannot be checked by code. This module enforces (a).

`chronos2.run` only ever reads real data (work/ is built from DATA_raw, the DAG1 CSVs or aligned_XZ.csv),
so every guarded stage there goes through `require_prereg`. Simulations (`chronos2.simulate`) never call
`chronos2.run` stage code and are not gated. Any future Stage 7/8 confirmatory or lipid entry point must
call `require_prereg` before it loads data.
"""
import json
import subprocess
import sys

from . import config as C

GUARDED = {6: "Stage 6", 7: "Stage 7 confirmatory", 8: "Stage 8 confirmatory", "lipid": "lipid analysis"}
MIN_HASH_CHARS = 12


def _git(root, *args):
    return subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True)


def require_prereg(cfg, given, what):
    """Exit unless the committed pre-registration matches the config and `given` (the --prereg value).
    Returns (prereg dict, git commit of the pre-registration file)."""
    def refuse(msg):
        sys.exit(f"REFUSED: {what} on real cohort data. {msg}\n"
                 f"Needs a committed pre-registration with this config's hash, passed as --prereg <hash>, "
                 f"and an explicit go-ahead from Gautam or Wordson.")

    h = cfg["_sha256"]
    if not given:
        refuse(f"No --prereg hash given (current config hash {h[:MIN_HASH_CHARS]}).")
    given = given.strip().lower()
    if len(given) < MIN_HASH_CHARS or not h.startswith(given):
        refuse(f"--prereg {given[:16]} does not match the current config hash {h[:MIN_HASH_CHARS]}.")
    pre = C.path(cfg, "prereg")
    if not pre.exists():
        refuse(f"No pre-registration file at {pre}.")
    root = C.ROOT
    rel = pre.relative_to(root).as_posix()
    if _git(root, "rev-parse", "--is-inside-work-tree").returncode != 0:
        refuse(f"{root} is not a git work tree, so the pre-registration cannot be shown to be committed.")
    if _git(root, "ls-files", "--error-unmatch", rel).returncode != 0:
        refuse(f"{rel} is not committed (untracked).")
    if _git(root, "diff", "--quiet", "HEAD", "--", rel).returncode != 0:
        refuse(f"{rel} has uncommitted changes.")
    pr = json.loads(pre.read_text(encoding="utf-8"))
    if pr.get("config_sha256", "").lower() != h:
        refuse(f"{rel} registers config {pr.get('config_sha256', '')[:MIN_HASH_CHARS]}, "
               f"but the current config is {h[:MIN_HASH_CHARS]}.")
    commit = _git(root, "log", "-1", "--format=%H", "--", rel).stdout.strip()
    return pr, commit
