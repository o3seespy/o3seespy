"""Push master and tag it with the version in o3seespy/__about__.py.

Pushing the tag starts the GitHub Actions release, which tests, builds and
publishes the package to PyPI (see Deployment in README.rst).
"""
import subprocess

about = {}
with open("o3seespy/__about__.py") as fp:
    exec(fp.read(), about)

version = about['__version__']

subprocess.check_call(["git", "push", "origin", "master"])
subprocess.check_call(["git", "tag", version, "-m", "version %s" % version])
subprocess.check_call(["git", "push", "origin", version])
