"""Build docs/opensees_registry.csv.

usage (from the repository root):

    python tools/registry/build.py <dir>

<dir> holds the inputs, normally downloaded from the CI runs:
* probe_openseespy.json, probe_opensees.json: from probe.py (registry.yaml);
* tests_openseespy.json: parse_ci.py on the Windows test job of tests.yaml;
* tests_opensees.json: parse_ci.py on the opensees-backend job.
Names and o3seespy classes come from tools/registry/names.json (names.py).

One row per name and o3seespy class:
* in_openseespy / in_opensees: yes, no or removed, from the probes;
* o3seespy_class: the class whose op_type is the name or, for an alias (a
  name OpenSees parses with the same function as another), the class of that
  other name;
* test: the test that builds the class (the last object of the category it
  creates), and its result with each backend.
"""
import ast
import csv
import json
import pathlib
import sys

REPO = pathlib.Path(__file__).parent.parent.parent
NAMES = REPO / 'tools/registry/names.json'
OUT = REPO / 'docs/opensees_registry.csv'
TEST_DIRS = {'uniaxial_material': 'tests/commands/uniaxial_material',
             'nd_material': 'tests/commands/nd_material',
             'element': 'tests/commands/element'}
VERSIONS = {'openseespy': 'openseespy 3.8.0.0', 'opensees': 'opensees 0.1.31'}


def load(path):
    return json.load(open(path, encoding='utf8')) if path.exists() else {}


def tests_by_class(category):
    """o3seespy class name -> test node ids that build it last."""
    found = {}
    for f in sorted((REPO / TEST_DIRS[category]).glob('test_*.py')):
        rel = f.relative_to(REPO).as_posix()
        for fn in ast.parse(f.read_text(encoding='utf8')).body:
            if not (isinstance(fn, ast.FunctionDef) and fn.name.startswith('test')):
                continue
            calls = [n for n in ast.walk(fn) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                     and isinstance(n.func.value, ast.Attribute) and n.func.value.attr == category]
            if calls:
                last = max(calls, key=lambda c: (c.lineno, c.col_offset)).func.attr
                found.setdefault(last, []).append(f'{rel}::{fn.name}')
    return found


def main():
    inputs = pathlib.Path(sys.argv[1])
    names = load(NAMES)
    probe = {b: load(inputs / f'probe_{b}.json') for b in VERSIONS}
    tests = {b: load(inputs / f'tests_{b}.json') for b in VERSIONS}
    rows = []
    for category, d in names.items():
        o3 = d['o3']
        parser = d['official_parser']
        tests_for = tests_by_class(category)

        def alias_of(name):
            f = parser.get(name)
            for other, of in sorted(parser.items()):
                if f and of == f and other != name and other in o3:
                    return other

        everything = set(d['official']) | set(d['xara']) | set(o3)
        for name in sorted(everything, key=str.lower):
            status = {b: probe[b].get(category, {}).get(name, {'status': 'not probed'})['status'] for b in VERSIONS}
            alias = None if name in o3 else alias_of(name)
            classes = o3.get(name) or o3.get(alias) or [(None, None)]
            for cls, ffp in classes:
                class_tests = tests_for.get(cls, []) if cls else []
                test = class_tests[0] if class_tests else ''
                notes = [f'alias of {alias}'] if alias else []
                for b in VERSIONS:
                    if status[b] == 'removed':
                        notes.append(f'removed from the {b} build')
                result = {}
                for b in VERSIONS:
                    r = tests[b].get(test)
                    result[b] = r['result'] if r else ('none' if cls else '')
                    if r and r['note'] and not any(r['note'] in n for n in notes):
                        notes.append(f"{b}: {r['note']}")
                if len(class_tests) > 1:
                    notes.append('other tests: ' + ', '.join(t.split('::')[1] for t in class_tests[1:]))
                rows.append({
                    'category': category,
                    'opensees_name': name,
                    'in_openseespy': status['openseespy'],
                    'in_opensees': status['opensees'],
                    'o3seespy_class': f'{category}.{cls}' if cls else '',
                    'o3seespy_file': ffp or '',
                    'test': test,
                    'test_windows': result['openseespy'],
                    'test_windows_opensees': result['opensees'],
                    'notes': '; '.join(notes),
                })
    with open(OUT, 'w', newline='', encoding='utf8') as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(len(rows), 'rows written to', OUT.relative_to(REPO))


if __name__ == '__main__':
    main()
