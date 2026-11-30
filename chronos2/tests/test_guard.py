"""The real-data gate: Stage 6 / 7-8 confirmatory / lipid need a committed prereg matching the config."""
import json
import subprocess

import pytest

from chronos2 import config as C, guard

H = "ab" * 32


def _git(root, *a):
    subprocess.run(["git", "-C", str(root), *a], check=True, capture_output=True)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "config", "user.email", "t@t")
    _git(tmp_path, "config", "user.name", "t")
    (tmp_path / "prereg").mkdir()
    monkeypatch.setattr(C, "ROOT", tmp_path)
    cfg = {"_sha256": H, "paths": {"prereg": "prereg/stage6_prereg.json"}}
    return tmp_path, cfg


def _write(root, h=H):
    (root / "prereg" / "stage6_prereg.json").write_text(json.dumps({"config_sha256": h}))


def _commit(root):
    _git(root, "add", "-A")
    _git(root, "commit", "-qm", "prereg")


def refused(cfg, given):
    with pytest.raises(SystemExit) as e:
        guard.require_prereg(cfg, given, "Stage 6")
    return str(e.value)


def test_refuses_without_hash(repo):
    assert "No --prereg" in refused(repo[1], None)


def test_refuses_short_or_wrong_hash(repo):
    assert "does not match" in refused(repo[1], H[:8])
    assert "does not match" in refused(repo[1], "cd" * 6)


def test_refuses_missing_file(repo):
    assert "No pre-registration file" in refused(repo[1], H[:12])


def test_refuses_untracked(repo):
    _write(repo[0])
    assert "untracked" in refused(repo[1], H[:12])


def test_refuses_uncommitted_change(repo):
    _write(repo[0]); _commit(repo[0])
    (repo[0] / "prereg" / "stage6_prereg.json").write_text(json.dumps({"config_sha256": H, "x": 1}))
    assert "uncommitted" in refused(repo[1], H[:12])


def test_refuses_registered_hash_mismatch(repo):
    _write(repo[0], "cd" * 32); _commit(repo[0])
    assert "registers config" in refused(repo[1], H[:12])


def test_passes_when_committed_and_matching(repo):
    _write(repo[0]); _commit(repo[0])
    pr, commit = guard.require_prereg(repo[1], H, "Stage 6")
    assert pr["config_sha256"] == H and len(commit) == 40


def test_guarded_stages():
    assert {6, 7, 8, "lipid"} <= set(guard.GUARDED)
