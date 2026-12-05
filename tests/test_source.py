import pathlib
import warnings

import pytest

PACKAGE_DIR = pathlib.Path(__file__).resolve().parents[1] / 'o3seespy'
MODULES = sorted(PACKAGE_DIR.rglob('*.py'))


@pytest.mark.parametrize('path', MODULES, ids=lambda p: str(p.relative_to(PACKAGE_DIR)))
def test_module_compiles_without_warnings(path):
    """Invalid escape sequences (e.g. LaTeX in a non-raw docstring) warn on import and will become errors."""
    source = path.read_text(encoding='utf8')
    with warnings.catch_warnings():
        # SyntaxWarning from Python 3.12, DeprecationWarning before that
        warnings.simplefilter('error', SyntaxWarning)
        warnings.simplefilter('error', DeprecationWarning)
        compile(source, str(path), 'exec')
