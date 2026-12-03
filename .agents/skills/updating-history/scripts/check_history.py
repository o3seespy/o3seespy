"""Check HISTORY.rst against the versions published to PyPI.

Usage (from the repository root):

    python .agents/skills/updating-history/scripts/check_history.py

Reports:
* entries for versions that were never published to PyPI (must be merged
  into the next published version's entry), except the version in
  o3seespy/__about__.py, which is the release being prepared;
* published versions with no entry (informational).

Exits with 1 if HISTORY.rst has an entry for an unpublished version.
"""
import json
import re
import sys
import urllib.request

PYPI_URL = "https://pypi.org/pypi/o3seespy/json"
HEADING = re.compile(r"^(\d+(?:\.\d+)+) \((\d{4}-\d{2}-\d{2})\)\s*$")


def published_versions():
    with urllib.request.urlopen(PYPI_URL, timeout=30) as resp:
        releases = json.load(resp)["releases"]
    return {version for version, files in releases.items() if files}


def history_versions(path="HISTORY.rst"):
    with open(path, encoding="utf8") as fp:
        return [m.group(1) for m in map(HEADING.match, fp) if m]


def current_version(path="o3seespy/__about__.py"):
    about = {}
    with open(path) as fp:
        exec(fp.read(), about)
    return about["__version__"]


def main():
    published = published_versions()
    in_history = history_versions()
    preparing = current_version()
    unpublished = [v for v in in_history if v not in published and v != preparing]
    missing = sorted(published - set(in_history), key=lambda v: [int(x) for x in v.split(".")])
    for v in unpublished:
        print(f"ERROR: HISTORY.rst has {v}, which was never published to PyPI; "
              f"merge its lines into the next published version")
    if missing:
        print("Published versions with no HISTORY.rst entry: " + ", ".join(missing))
    return 1 if unpublished else 0


if __name__ == "__main__":
    sys.exit(main())
