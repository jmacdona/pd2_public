"""Compiler and dependency discovery for the public PD2 SCons build."""

import os
from pathlib import Path
import subprocess


def dependency_prefixes(system, explicit_prefix, environ):
    """Find explicit prefixes first and then the installed Homebrew prefixes."""
    prefixes = []
    for value in (explicit_prefix, environ.get("PD2_PREFIX", ""), environ.get("BOOST_ROOT", "")):
        prefixes.extend(Path(path).expanduser() for path in value.split(os.pathsep) if path)
    if system == "Darwin":
        homebrew = _brew_prefix()
        if homebrew:
            boost = _brew_prefix("boost")
            if boost:
                prefixes.append(Path(boost))
            prefixes.append(Path(homebrew))
        else:
            prefixes.extend((Path("/opt/homebrew"), Path("/usr/local")))
    return list(dict.fromkeys(prefixes))


def _brew_prefix(*formula):
    try:
        result = subprocess.run(
            ["brew", "--prefix", *formula],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return ""
    return result.stdout.strip() if result.returncode == 0 else ""
