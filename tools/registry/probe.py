"""Ask a backend which names in names.json it accepts.

usage:

    python tools/registry/probe.py <openseespy|opensees> <out.json> [--workers N]

Each name runs in its own Python process (a crash cannot stop the probe):
first `<command>(name, 1)` with no parameters, where an unknown name gets the
backend's "unknown" message; then names that were accepted are called again
with 30 numeric parameters, because openseespy reports a material "removed
from the compiled build" only after its argument count passes.

Writes {category: {name: {"status": yes|no|removed, "note": str}}}.
Run it on a CI runner: it starts one process per name.
"""
import json
import pathlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).parent
COMMANDS = {'uniaxial_material': 'uniaxialMaterial', 'nd_material': 'nDMaterial', 'element': 'element'}
IMPORT = {'openseespy': 'import openseespy.opensees as ops; ops.wipe()',
          'opensees': 'import opensees.openseespy as ops'}


def unknown(backend, category, name, lines):
    text = ' | '.join(lines)
    if backend == 'openseespy':
        kind = 'element' if category == 'element' else 'material'
        return f'{kind} type {name} is unknown' in text or f'{kind} type {name} is currently unknown' in text
    if category == 'element':
        return f'element of type {name} not known' in text
    # xara prints only "could not create <command> <name>" when no parser matched
    return bool(lines) and all(l.startswith('ERROR') and 'could not create' in l.lower() for l in lines)


def run(backend, category, name, args):
    command = COMMANDS[category]
    code = (f"{IMPORT[backend]}\nops.model('basic', '-ndm', 2, '-ndf', 3)\nprint('@@START', flush=True)\n"
            f"try:\n    ops.{command}({name!r}, 1, *{args!r})\nexcept Exception:\n    pass\n"
            f"print('@@END', flush=True)\n")
    try:
        r = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, timeout=60, errors='replace')
    except subprocess.TimeoutExpired:
        return None, 'hangs'
    out = r.stdout + r.stderr
    tail = out.split('@@START', 1)[-1]
    for esc in ('\x1b[1;31m', '\x1b[0m'):
        tail = tail.replace(esc, '')
    lines = [l.strip() for l in tail.splitlines() if l.strip() and not l.startswith('@@')]
    crashed = '@@END' not in out
    return lines, f'crashes (exit {r.returncode})' if crashed else ''


def probe(backend, category, name):
    lines, note = run(backend, category, name, [])
    if lines is None:
        return name, 'yes', 'hangs with no parameters'
    if any('temporarily removed' in l for l in lines):
        return name, 'removed', 'removed from the compiled build'
    if unknown(backend, category, name, lines):
        return name, 'no', ''
    lines, _ = run(backend, category, name, [1.0] * 30)
    if lines and any('temporarily removed' in l for l in lines):
        return name, 'removed', 'removed from the compiled build'
    return name, 'yes', (note + ' with no parameters') if note else ''


def main():
    backend, out_file = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 4
    names = json.load(open(HERE / 'names.json', encoding='utf8'))
    result = {}
    for category, d in names.items():
        todo = sorted(set(d['official']) | set(d['xara']) | set(d['o3']))
        with ThreadPoolExecutor(workers) as ex:
            found = list(ex.map(lambda n: probe(backend, category, n), todo))
        result[category] = {n: {'status': s, 'note': note} for n, s, note in found}
        counts = {}
        for _, s, _ in found:
            counts[s] = counts.get(s, 0) + 1
        print(backend, category, counts, flush=True)
    with open(out_file, 'w', encoding='utf8') as fp:
        json.dump(result, fp, indent=1, sort_keys=True)


if __name__ == '__main__':
    main()
