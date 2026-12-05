"""Collect the OpenSees object names the registry covers, per category.

usage (from the repository root, needs the GitHub CLI `gh`):

    python tools/registry/names.py

Reads the name tables of official OpenSees (OpenSees/OpenSees, which
openseespy is built from) and of xara (peer-open-source/xara, the `opensees`
package), and the `op_type` of every o3seespy class, and writes
tools/registry/names.json. probe.py then asks each backend which names it
accepts.
"""
import base64
import json
import pathlib
import re
import subprocess

HERE = pathlib.Path(__file__).parent
REPO = HERE.parent.parent

OFFICIAL = 'OpenSees/OpenSees'
XARA = 'peer-open-source/xara'
SOURCES = {
    'uniaxial_material': {
        'official': ['SRC/interpreter/OpenSeesUniaxialMaterialCommands.cpp'],
        'official_map': 'uniaxialMaterialsMap',  # the file also maps backbone and degradation types
        'xara': ['SRC/runtime/commands/modeling/material/uniaxial.hpp',
                 'SRC/runtime/commands/modeling/material/uniaxial.cpp'],
        'o3_dir': 'o3seespy/command/uniaxial_material',
    },
    'nd_material': {
        'official': ['SRC/interpreter/OpenSeesNDMaterialCommands.cpp'],
        'official_map': 'nDMaterialsMap',
        'xara': ['SRC/runtime/commands/modeling/material/material.hpp',
                 'SRC/runtime/commands/modeling/material/nDMaterial.cpp'],
        'o3_dir': 'o3seespy/command/nd_material',
    },
    'element': {
        'official': ['SRC/interpreter/OpenSeesElementCommands.cpp'],
        'official_map': 'functionMap',
        'xara': ['SRC/runtime/commands/modeling/element.hpp',
                 'SRC/runtime/commands/modeling/element.cpp'],
        'o3_dir': 'o3seespy/command/element',
    },
}


def fetch(repo, path):
    out = subprocess.run(['gh', 'api', f'repos/{repo}/contents/{path}', '--jq', '.content'],
                         capture_output=True, text=True, check=True).stdout
    return base64.b64decode(out).decode('utf8', errors='replace')


def strip_disabled(text):
    """Drop `#if 0` blocks and whole-line `//` comments."""
    out, skip = [], 0
    for line in text.splitlines():
        s = line.strip()
        if s.startswith('#if 0'):
            skip += 1
            continue
        if skip and s.startswith('#if'):
            skip += 1
            continue
        if skip and s.startswith('#endif'):
            skip -= 1
            continue
        if not skip and not s.startswith('//'):
            out.append(line)
    return '\n'.join(out)


def official_names(text, map_name):
    """name -> the C++ function that parses it (names sharing a function are aliases)."""
    pattern = map_name + r'\.insert\(\s*(?:std::)?make_pair\(\s*"([^"]+)",\s*&?(\w+)'
    return dict(re.findall(pattern, text))


def xara_names(text):
    names = set(re.findall(r'^\s*\{\s*"([^"]+)"\s*,', text, re.M))  # {"Name", handler} tables
    names |= set(re.findall(r'strcmp\(argv\[1\],\s*"([^"]+)"\)', text))
    return names


def o3_names(o3_dir):
    """op_type -> [(class, file)] for the o3seespy classes in o3_dir."""
    found = {}
    for f in sorted((REPO / o3_dir).glob('*.py')):
        cls = None
        for line in f.read_text(encoding='utf8').splitlines():
            m = re.match(r'class (\w+)\(', line)
            if m:
                cls = m.group(1)
            m = re.match(r"\s+op_type = ['\"]([^'\"]+)['\"]", line)
            if m and cls:
                found.setdefault(m.group(1), []).append((cls, f.relative_to(REPO).as_posix()))
    return found


def main():
    result = {}
    for category, src in SOURCES.items():
        official = {}
        for p in src['official']:
            official.update(official_names(strip_disabled(fetch(OFFICIAL, p)), src['official_map']))
        xara = set().union(*(xara_names(strip_disabled(fetch(XARA, p))) for p in src['xara']))
        o3 = o3_names(src['o3_dir'])
        result[category] = {'official': sorted(official), 'official_parser': official, 'xara': sorted(xara), 'o3': o3}
        print(category, 'official', len(official), 'xara', len(xara), 'o3', len(o3),
              'all', len(set(official) | xara | set(o3)))
    with open(HERE / 'names.json', 'w', encoding='utf8') as fp:
        json.dump(result, fp, indent=1, sort_keys=True)


if __name__ == '__main__':
    main()
