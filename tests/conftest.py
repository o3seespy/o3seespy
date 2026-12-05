import faulthandler
import os
import sys

import pytest

# # PACKAGE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
#
# sys.path.append(PACKAGE_DIR)
TEST_DIR = os.path.dirname(__file__)

TEST_DATA_DIR = os.path.join(TEST_DIR, 'unit_test_data/')
EXAMPLES_DIR = TEST_DIR[:-5] + 'examples/'

# OpenSees can block inside C code, where pytest-timeout cannot interrupt the
# test. faulthandler's watchdog thread runs without the GIL: it prints the
# stack and ends the process, which pytest-xdist reports as a crashed test.
TEST_TIME_LIMIT = 120  # seconds


@pytest.fixture(autouse=True)
def _end_hanging_test():
    faulthandler.dump_traceback_later(TEST_TIME_LIMIT, exit=True)
    yield
    faulthandler.cancel_dump_traceback_later()
