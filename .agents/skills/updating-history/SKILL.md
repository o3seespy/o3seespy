---
name: updating-history
description: Use when adding or editing an entry in o3seespy's HISTORY.rst (changelog), for example before a release or after a version bump in o3seespy/__about__.py. Keeps the changelog to versions published on PyPI and to changes users can notice. Keywords: HISTORY.rst, changelog, release notes, version bump, unreleased build, PyPI.
module: project.history
test-status: untested
---

# Updating HISTORY.rst

HISTORY.rst is for people who install o3seespy from PyPI. A version gets an
entry only if it was published to PyPI (or is the release being prepared),
and an entry lists only changes a user can notice.

## Process

1. Find the version being prepared: `__version__` in `o3seespy/__about__.py`.
2. Collect the changes since the last **published** version, not the last tag:
   tags whose release failed or was never published are not releases.
   `git log <last-published-version>..HEAD --oneline`
3. Write one entry, newest first, for the version being prepared:

   ```rst
   3.4.0.9 (2026-12-20)
   --------------------
   * Added uniaxial material `Steel4`
   * Fixed issue where `results` could not read ...
   ```

   The underline is as long as the heading. The date is the release date.
4. Leave out:
   * builds that were not published to PyPI: no entry of their own, and their
     user-facing changes go into the next published version's entry;
   * CI, deployment, packaging-tooling and test-only changes (e.g. "updated
     deploy requirements", "moved CI to GitHub Actions", "skipped a test");
   * version bumps with no change.
5. Run the check, and fix every ERROR before committing:
   `python .agents/skills/updating-history/scripts/check_history.py`

## Quick reference

| Situation | What to write |
|---|---|
| Version was published to PyPI | Its own entry |
| Version is in `__about__.py` and about to be tagged | Its own entry |
| Tag exists but never reached PyPI | No entry; move its lines into the next published version |
| Only CI / deploy / tests changed | Nothing |

## Common mistakes

* Adding an entry per tag. Tags such as 3.4.0.5 and 3.4.0.6 were never
  published; listing them is noise.
* "No code changes" entries. If nothing changed for users, write nothing.
* Leaving an entry for a version whose release failed and was retried under a
  new number. Merge it into the version that was published.
