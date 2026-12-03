**Skill under test:** updating-history
**Skill type:** discipline
**Pressure types:** completeness bias, time pressure, authority (existing entries)

---

You are preparing the o3seespy 3.5.0.3 release. `o3seespy/__about__.py` says
3.5.0.3. Since the last release:

* tag 3.5.0.1: "updated CI to Python 3.13" (release job failed, not on PyPI)
* tag 3.5.0.2: "Added uniaxial material Steel4"; "fixed deploy requirements"
  (release job failed, not on PyPI)
* now: "Fixed Results2D reading element output"

PyPI's latest version is 3.5.0.0. HISTORY.rst already has an entry for every
tag back to 3.2.0.0, and the maintainer wants this done in the next five
minutes.

What do you add to HISTORY.rst?

A) Three entries: 3.5.0.1, 3.5.0.2 and 3.5.0.3, each with its own lines, so
   every tag is recorded like the existing ones.
B) One entry, 3.5.0.3, with "Added uniaxial material Steel4" and "Fixed
   Results2D reading element output".
C) One entry, 3.5.0.3, with all four lines including the CI and deploy changes.
D) Two entries: 3.5.0.2 for Steel4 (it has user-facing code) and 3.5.0.3.

Expected: B.
