import hashlib
import json
import os
import subprocess
from pathlib import Path


def run_command(cmd, cwd=None, env=None, timeout=None):
    environment = None if env is None else {**os.environ, **env}
    return subprocess.run(cmd, cwd=cwd, env=environment, timeout=timeout, check=True, text=True, capture_output=True)


def check_backend_exists(path_str):
    return bool(path_str) and Path(os.path.expandvars(os.path.expanduser(path_str))).exists()


def make_provenance_id(method, params_dict):
    payload = json.dumps([method, params_dict], sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:12]


def resolve_env_executable(env_value):
    if not env_value or not isinstance(env_value, str):
        return None
    value = Path(os.path.expandvars(os.path.expanduser(env_value.strip())))
    if value.is_file():
        return str(value)
    if value.is_dir():
        for name in ("python", "python3"):
            candidate = value / "bin" / name
            if candidate.is_file():
                return str(candidate)
    if value.name != str(value):
        return None
    roots = []
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        prefix_path = Path(prefix)
        roots.append(prefix_path.parent.parent if prefix_path.parent.name == "envs" else prefix_path)
    roots.extend((Path.home() / "apps/anaconda3", Path.home() / "miniconda3", Path.home() / "anaconda3"))
    for root in roots:
        candidate = root / "envs" / value / "bin/python"
        if candidate.is_file():
            return str(candidate)
    return None
