"""Turn the log of a CI test job (pytest -v -rfEs) into per-test results.

usage (from the repository root):

    gh run view --job <job id> --log > job.log
    python tools/registry/parse_ci.py job.log <out.json>

Writes {"<test node id>": {"result": pass|fail|skip, "note": str}} for the
tests under tests/commands/{uniaxial_material,nd_material,element}.
"""
import ast
import json
import pathlib
import re
import sys

REPO = pathlib.Path(__file__).parent.parent.parent
TEST_DIRS = ['tests/commands/uniaxial_material', 'tests/commands/nd_material', 'tests/commands/element']
NODE = r'(tests/commands/(?:uniaxial_material|nd_material|element)/\S+::\w+)'
RESULT = {'PASSED': 'pass', 'FAILED': 'fail', 'SKIPPED': 'skip', 'ERROR': 'fail'}


def main():
    log_file, out_file = sys.argv[1:3]
    # `gh run view --log` starts each line with "<job>\t<step>\t<timestamp> "
    lines = [re.sub(r'^.*?\d{4}-\d\d-\d\dT[\d:.]+Z ', '', l)
             for l in open(log_file, encoding='utf8', errors='replace')]
    res = {}
    for l in lines:
        # "node RESULT" without pytest-xdist, "[gw0] [ 1%] RESULT node" with it
        m = re.match(NODE + r' (PASSED|FAILED|SKIPPED|ERROR)', l)
        if m:
            res[m.group(1)] = {'result': RESULT[m.group(2)], 'note': ''}
        m = re.match(r'\[gw\d+\] \[\s*\d+%\] (PASSED|FAILED|SKIPPED|ERROR) ' + NODE, l)
        if m:
            res[m.group(2)] = {'result': RESULT[m.group(1)], 'note': ''}

    # skip reasons are reported by file:line (the test's def or decorator line)
    line_to_node = {}
    for d in TEST_DIRS:
        for f in (REPO / d).glob('test_*.py'):
            rel = f.relative_to(REPO).as_posix()
            for fn in ast.parse(f.read_text(encoding='utf8')).body:
                if isinstance(fn, ast.FunctionDef):
                    for ln in [fn.lineno] + [dec.lineno for dec in fn.decorator_list]:
                        line_to_node[(rel, ln)] = f'{rel}::{fn.name}'
    for l in lines:
        m = re.match(r'SKIPPED \[\d+\] (\S+?):(\d+): (.*)', l)
        if m:
            node = line_to_node.get((m.group(1).replace('\\', '/'), int(m.group(2))))
            if node in res:
                res[node]['note'] = m.group(3).strip()
        m = re.match(r'(?:FAILED|ERROR) ' + NODE + r' - (.*)', l)
        if m and m.group(1) in res:
            res[m.group(1)]['note'] = m.group(2).strip()[:200]

    with open(out_file, 'w', encoding='utf8') as fp:
        json.dump(res, fp, indent=1, sort_keys=True)
    counts = {}
    for v in res.values():
        counts[v['result']] = counts.get(v['result'], 0) + 1
    print(len(res), counts)


if __name__ == '__main__':
    main()
