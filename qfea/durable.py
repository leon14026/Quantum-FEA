"""Durable storage of campaign results through a git remote (Decision 12).

Temporary workspace storage is never assumed to survive. sync() packs every completed result
not yet stored into a compressed archive, commits it with the campaign's manifest and job list
to a dedicated branch (default results/<campaign>) of a git remote, and pushes. restore()
rebuilds a campaign directory from that branch, verifying every result's content hash, so a
fresh environment can resume where the last one stopped.

Archives are append-only: a result is stored once (index.json maps run id -> archive). The
remote can be this repository's origin (public), a private repository, or any git remote the
environment can push to.
"""

from __future__ import annotations

import io
import json
import subprocess
import tarfile
import time
from pathlib import Path

from .runner import atomic_write_json, verify_record


class SyncTimeout(RuntimeError):
    """The sync could not finish before its deadline. Local results are intact; the next sync
    stores them (sync is idempotent)."""


_DEADLINE = {"t": None}  # set by sync(deadline=...) for the duration of one sync


def _git(cwd, *args, check=True):
    timeout = None
    if _DEADLINE["t"] is not None:
        timeout = _DEADLINE["t"] - time.time()
        if timeout <= 0:
            raise SyncTimeout(f"no time left before the window ends (git {args[0]})")
    try:
        r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired as e:
        raise SyncTimeout(f"git {args[0]} did not finish before the window ends") from e
    if check and r.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)} failed: {r.stderr.strip()}")
    return r


def _store(campaign_dir: Path, remote: str, branch: str) -> Path:
    store = campaign_dir / ".durable"
    if (store / ".git").exists():
        _git(store, "fetch", "-q", "origin", branch, check=False)
        if _git(store, "rev-parse", "--verify", "-q", f"origin/{branch}", check=False).returncode == 0:
            _git(store, "reset", "-q", "--hard", f"origin/{branch}")
        return store
    store.mkdir(parents=True, exist_ok=True)
    _git(store, "init", "-q")
    _git(store, "remote", "add", "origin", remote)
    _git(store, "config", "user.name", "qfea-runner")
    _git(store, "config", "user.email", "qfea-runner@users.noreply.github.com")
    if _git(store, "fetch", "-q", "origin", branch, check=False).returncode == 0:
        _git(store, "checkout", "-q", "-b", branch, f"origin/{branch}")
    else:
        _git(store, "checkout", "-q", "--orphan", branch)
    return store


def default_branch(campaign_dir: Path) -> str:
    return f"results/{json.loads((campaign_dir / 'manifest.json').read_text())['campaign']}"


def sync(campaign_dir, remote: str, branch: str | None = None, _retry: int = 1, deadline: float | None = None) -> dict:
    """Store every verified result not yet on the remote. If the push loses a race with another
    sync, the store is reset to the remote and the sync repeated once (archives are append-only,
    so nothing is lost). deadline (epoch seconds): every git call is bounded by it and SyncTimeout
    is raised when it passes; nothing local is changed or lost by a timed-out sync."""
    if deadline is not None and _DEADLINE["t"] is None:
        _DEADLINE["t"] = deadline
        try:
            return sync(campaign_dir, remote, branch, _retry)
        finally:
            _DEADLINE["t"] = None
    campaign_dir = Path(campaign_dir)
    branch = branch or default_branch(campaign_dir)
    store = _store(campaign_dir, remote, branch)
    name = json.loads((campaign_dir / "manifest.json").read_text())["campaign"]
    base = store / name
    (base / "archives").mkdir(parents=True, exist_ok=True)
    index_path = base / "index.json"
    index = json.loads(index_path.read_text()) if index_path.exists() else {}
    for f in ("manifest.json", "jobs.jsonl"):
        src, dst = campaign_dir / f, base / f
        if dst.exists() and dst.read_bytes() != src.read_bytes():
            raise RuntimeError(f"{f} on the remote differs from this campaign's; refusing to mix campaigns")
        dst.write_bytes(src.read_bytes())
    new = []
    for p in sorted((campaign_dir / "runs").glob("*.json")):
        if p.stem in index:
            continue
        rec = json.loads(p.read_text())
        if not verify_record(rec):
            continue  # corrupted: the runner quarantines it; never stored
        new.append(p)
    for sub in ("sessions", "failures"):
        (base / sub).mkdir(exist_ok=True)
        for p in (campaign_dir / sub).glob("*.json"):
            (base / sub / p.name).write_bytes(p.read_bytes())
    if new:
        arch = base / "archives" / f"{time.strftime('%Y%m%dT%H%M%S')}-{len(index):07d}.tar.gz"
        with tarfile.open(arch, "w:gz") as tar:
            for p in new:
                data = p.read_bytes()
                info = tarfile.TarInfo(p.name)
                info.size = len(data)
                info.mtime = 0
                tar.addfile(info, io.BytesIO(data))
        for p in new:
            index[p.stem] = arch.name
        index_path.write_text(json.dumps(index, indent=0, sort_keys=True))
    _git(store, "add", "-A")
    if _git(store, "diff", "--cached", "--quiet", check=False).returncode != 0:
        _git(store, "commit", "-q", "-m", f"{name}: {len(index)} results ({len(new)} new)")
        if _git(store, "push", "-q", "origin", f"HEAD:refs/heads/{branch}", check=False).returncode != 0:
            if _retry <= 0:
                raise RuntimeError(f"push to {remote} {branch} failed twice; local results are intact, run sync again")
            _git(store, "fetch", "-q", "origin", branch)
            _git(store, "reset", "-q", "--hard", f"origin/{branch}")
            return sync(campaign_dir, remote, branch, _retry - 1)
    state = {"remote": remote, "branch": branch, "stored_total": len(index), "new": len(new), "time": time.time()}
    atomic_write_json(campaign_dir / "durable.json", state)
    return state


def restore(campaign_dir, remote: str, branch: str, campaign: str | None = None) -> dict:
    """Rebuild (or complete) a campaign directory from the remote branch."""
    import tempfile

    campaign_dir = Path(campaign_dir)
    with tempfile.TemporaryDirectory() as tmp:
        r = subprocess.run(["git", "clone", "-q", "--branch", branch, "--single-branch", remote, tmp],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"cannot fetch {branch} from {remote}: {r.stderr.strip()}")
        dirs = [p for p in Path(tmp).iterdir() if p.is_dir() and (p / "manifest.json").exists()]
        if campaign:
            dirs = [p for p in dirs if p.name == campaign]
        if len(dirs) != 1:
            raise RuntimeError(f"expected one campaign on {branch}, found {[p.name for p in dirs]}")
        base = dirs[0]
        campaign_dir.mkdir(parents=True, exist_ok=True)
        for sub in ("runs", "claims", "failures", "quarantine", "licences", "sessions", "cache"):
            (campaign_dir / sub).mkdir(exist_ok=True)
        for f in ("manifest.json", "jobs.jsonl"):
            dst = campaign_dir / f
            if dst.exists() and dst.read_bytes() != (base / f).read_bytes():
                raise RuntimeError(f"local {f} differs from the stored campaign")
            dst.write_bytes((base / f).read_bytes())
        restored, skipped, bad = 0, 0, 0
        for arch in sorted((base / "archives").glob("*.tar.gz")):
            with tarfile.open(arch, "r:gz") as tar:
                for m in tar.getmembers():
                    fname = Path(m.name).name  # never trust member paths
                    if not m.isfile() or fname != m.name or not fname.endswith(".json"):
                        bad += 1
                        continue
                    try:
                        rec = json.loads(tar.extractfile(m).read())
                        ok = verify_record(rec) and rec["job"]["id"] == Path(fname).stem
                    except (ValueError, KeyError, TypeError):
                        ok = False
                    if not ok:
                        bad += 1
                        continue
                    dst = campaign_dir / "runs" / fname
                    if dst.exists():
                        skipped += 1
                        continue
                    atomic_write_json(dst, rec)
                    restored += 1
        for sub in ("sessions", "failures"):
            for p in (base / sub).glob("*.json") if (base / sub).exists() else []:
                (campaign_dir / sub / p.name).write_bytes(p.read_bytes())
    return {"restored": restored, "already_present": skipped, "rejected": bad}
