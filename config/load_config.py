"""config/load_config.py -- read config/paths.env for Python scripts and notebooks.

    import sys; sys.path.insert(0, "<repo>/config")
    from load_config import load_config
    cfg = load_config()            # dict; also exported to os.environ
    cfg["PDM_FINAL"]
Keys already set in the environment win (same rule as bash and R).
"""
import os, re

def _expand(v):
    """Expand ${KEY} and ${KEY:-default} (defaults may nest) like bash does."""
    out, i = "", 0
    while i < len(v):
        if v.startswith("${", i):
            depth, j = 1, i + 2
            while j < len(v) and depth:
                if v[j] == "{":
                    depth += 1
                elif v[j] == "}":
                    depth -= 1
                j += 1
            body = v[i + 2:j - 1]
            key, _, default = body.partition(":-")
            out += os.environ.get(key) or _expand(default)
            i = j
        else:
            out += v[i]; i += 1
    return out
def load_config(repo=None):
    repo = repo or os.environ.get("PDM_REPO") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cfg = {}
    with open(os.path.join(repo, "config", "paths.env")) as fh:
        for ln in fh:
            ln = ln.strip()
            if not ln or ln.startswith("#") or "=" not in ln:
                continue
            k, v = ln.split("=", 1)
            v = _expand(v).strip('"')
            os.environ[k] = v
            cfg[k] = v
    cfg["PDM_REPO"] = os.environ["PDM_REPO"] = os.path.abspath(repo)
    return cfg
