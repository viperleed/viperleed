# Notes for contributors and coding agents

Conventions for everyone who changes this repository, human or AI agent. Tool configuration is authoritative where it exists (`pyproject.toml` for ruff, pylint and pytest; `.pre-commit-config.yaml`; `.github/workflows/`); the developer guide is `doc/content/appendix/notes_for_developers.rst`. This file covers what those don't.

## Branches, pull requests, GitHub

- Development happens on a version branch named after the next release (e.g. `0.15.0`); `master` is the release branch. Branch from and open pull requests against the newest version branch (`git branch -r --list 'origin/[0-9]*' --sort=-version:refname`, first line) unless a maintainer says otherwise.
- Agents never push, open or comment on pull requests or issues, run workflows, publish releases or change repository settings unless a maintainer explicitly asks for that specific action. Reading with `gh` is fine.
- Humans review and merge. Merging needs a pull request approved by a code owner.
- Commits that exist only locally may be rewritten freely. Don't rewrite pushed commits (no force-push) unless a maintainer explicitly asks and the branch is not yet part of an open pull request. Address review comments with new commits, so the review stays traceable.
- Write each paragraph or bullet of a commit message body, pull request description, issue or comment as one line, without hard wraps.
- Agents' own planning notes, transcripts and session links stay out of the repository and out of anything published (commits, pull requests, comments). A `Co-Authored-By:` trailer is fine.

## Commits

- Subject: `<tag>: <lowercase phrase>`, no period, about 55 characters at most. Tags: `fix`, `feat`, `refactor`, `test`, `doc`, `style`, `chore`, `ci`; combine with a comma when one commit does both, e.g. `fix,test: …`.
- Body: prose explaining why, with references such as `See #500`.
- One concern per commit: a bug fix doesn't ride along with a refactor or a reformat.

## Python code

- Support the oldest Python that `requires-python` in `pyproject.toml` allows (now 3.7): no syntax or library features newer than that, e.g. no walrus operator or `str.removeprefix`.
- `ruff check` and `pylint` show nothing new on the lines you changed. Fix messages by hand; don't reformat or auto-fix code you didn't otherwise touch. Existing messages elsewhere are out of scope.
- Bring code you touch, move or factor out up to the standard of the module around it: descriptive names (`rpars`, `slab` rather than `rp`, `sl`), simple idioms (`enumerate`, `dict.fromkeys`), public methods rather than another object's private ones, calculation defaults from `DEFAULTS` (`calc/classes/rparams/defaults.py`), and for bad user input the module's own exception classes (e.g. `ParameterError`, `SlabError`; add one if the module has none, see #442) rather than `ValueError`. When that would add many lines beyond the change itself, ask first (agents ask the person they work for, others a maintainer), or leave it and say so in the pull request.
- Style beyond the linters: one argument per line when a call is wrapped; imports absolute (`from viperleed.calc.lib import ...`), one per line and sorted, with a module's import block as one unit: a change to any of its imports brings the whole block up to this (it counts as touched code, sorting included), a change that leaves the imports alone leaves them as they are; no new imports in `__init__.py` other than re-exports of the package's public names; no type annotations; compare enums with `is`; accept abstract types (`Sequence`, `Mapping`) as arguments; `Path` over `str` for paths; named constants instead of magic values; flat `if`s over nesting; narrow `except` clauses. Before adding a module-level helper, consider a private method of the class that uses it. Module-level constants that are likely to grow (tuples, sets or dicts of cases, names, fixtures): one item per line with a trailing comma, items in alphabetical order, so that adding one changes a single line.
- Order of definitions in new code: within each group alphabetical, public groups before private ones, unless that is impossible (e.g. a base class or a constant that a later one needs; say why in a comment). Don't reorder existing code in unrelated changes: the bullet on code you touch is about quality, not position.
  - Module, after the imports: constants (public, then private), public exceptions, public functions, public classes, private functions, private classes.
  - Class: class attributes (constants, class variables, Qt signals; public, then private), `__init_subclass__`, `__new__` (and an Enum's `_missing_`), `__init__` (and `__post_init__`), properties, other dunders, classmethods and staticmethods, public methods, private properties, private methods. In a small class, a private method used by only one public method may stay right after it; in a large class, keep private methods after the public ones.
- Docstrings: complete Parameters / Returns / Raises sections (ruff checks only the form). Mark behaviour changes with `.. versionadded::` / `.. versionchanged::`.
- Every module starts with a docstring, then `__authors__` (a tuple of `'Name (@github-handle)'`), `__copyright__`, `__created__` (ISO date) and `__license__ = 'GPLv3+'`; `build/scripts/add_dunders.py` checks them. The end year of `__copyright__` is the year of the last change, tests included (the developer guide's optional pre-commit hook sets it).
- Scripts in `build/scripts/` use the standard library only.
- Update the documentation in the same pull request as the change it describes.

## Tests

- Tiers, markers and options: see the developer guide.
- Use `fixture` and `parametrize` from `pytest_cases` (not `@pytest.fixture(params=...)` or `request.param`), `mocker` rather than `monkeypatch`, and `caplog` for log output. A lone test is a module-level function; a class that only groups tests gets a pylint disable with a reason, and a module that tests many functions groups its tests in `Test...` classes, with shared constants as class attributes. Close every matplotlib figure a test opens.
- Reuse existing fixtures and helpers before writing new ones: `tests/helpers.py` (e.g. `exclude_tags`), `data_path` (`tests/conftest.py`), `fs_utils.copytree_exists_ok`, helper methods of existing test classes (e.g. `check_raises`, `check_assigned` in `tests/calc/files/parameters/test_interpret.py`). Case modules (`cases_*.py`, `poscar_slabs.py`) hold the setup, marked with `CaseTag` (`tests/calc/tags.py`) where a case needs special treatment; tests only select cases. A test goes in the test module of the code it tests.
- Fix a failing test at its cause, not with a global workaround. Change what a test checks only when its expectation was wrong, and say so in the commit. Don't delete a test, case or known-failure entry because it looks redundant or empty: skip or comment it out, with a reason. Keep a test of a public function even when the helper it goes through has tests of its own: it checks that the public function uses the helper correctly.
- A test that needs an optional dependency or tool skips with a reason (or carries a tier marker); it never errors.
- Reference data and tolerances change only on purpose, with the reason in the commit message; review the diff of rewritten references (`--rewrite-references`, see the developer guide).
