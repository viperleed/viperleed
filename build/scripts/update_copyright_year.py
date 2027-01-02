"""Module update_copyright_year for viperleed files.

Sets the end year of the __copyright__ module dunder of given files to
the year in which they were changed. Meant to be used as a pre-commit
hook: prints the files it changed, and exits with a non-zero code if any
file was changed. Only files that are staged in git (except deleted
ones) are considered, and get the current year; other arguments are
skipped silently, so that `pre-commit run --all-files` leaves untouched
files alone. When run via `pre-commit run --from-ref A --to-ref B`
(which sets the PRE_COMMIT_FROM_REF and PRE_COMMIT_TO_REF environment
variables), the files changed between the two refs (except deleted ones)
are considered instead of the staged ones. Each gets the year of the
newest commit between the two refs that changed it, so that files do not
become out of date only because a pull request stays open over New Year.
git is required: if it is not found, or not run inside a repository, the
script exits with an error without touching any file. Only dunders of
the exact form

    __copyright__ = 'Copyright (c) <start>-<end> ViPErLEED developers'

(single or double quotes) are considered, and only those whose end
year is older than that of the change are rewritten. Everything else in
the files, including line endings and encoding, is left untouched.

Usage: python update_copyright_year.py FILE [FILE ...]
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2027 ViPErLEED developers'
__created__ = '2026-10-22'
__license__ = 'GPLv3+'

from datetime import date
import os
from pathlib import Path
import re
import subprocess
import sys


COPYRIGHT_RE = re.compile(
    rb'^(?P<head>__copyright__ = (?P<quote>[\'"])'
    rb'Copyright \(c\) [0-9]{4}-)'
    rb'(?P<end>[0-9]{4})'
    rb'(?P<tail> ViPErLEED developers(?P=quote))',
    re.MULTILINE,
    )


class GitError(Exception):
    """git could not be run, or a git command failed."""


def _git(*args):
    """Return the standard output of git called with `args`.

    Raises
    ------
    GitError
        If git is not found or exits with a non-zero code.
    """
    try:
        result = subprocess.run(('git', *args), stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, check=False)
    except OSError as exc:
        raise GitError(f'could not run git ({exc})') from exc
    if result.returncode:
        error = os.fsdecode(result.stderr).strip().splitlines()
        reason = error[-1] if error else f'exit code {result.returncode}'
        command = ' '.join(('git', *args))
        raise GitError(f'"{command}" failed: {reason}')
    return result.stdout


def _get_toplevel():
    """Return the root directory of the current git repository.

    Raises
    ------
    GitError
        If git is not found or fails, e.g., outside a repository.
    """
    return Path(os.fsdecode(_git('rev-parse', '--show-toplevel').strip()))


def _is_edited_in_merge(commit, name):
    """Return whether a merge has contents that are in none of its parents.

    Parameters
    ----------
    commit : str
        Hash of the merge commit.
    name : str
        The file to look at, relative to the root of the repository.

    Returns
    -------
    edited : bool
        False if each change comes from one of the parents.

    Raises
    ------
    GitError
        If git is not found or fails.
    """
    # --cc leaves out the changes that are the same as in one parent
    return bool(_git('diff-tree', '--cc', '-p', '--no-commit-id',
                     '--no-ext-diff', commit, '--', f':(top,literal){name}'))


def _iter_commit_files(*args):
    """Yield commit hash, year, and name for each file changed by commits.

    Parameters
    ----------
    *args : str
        Options and refs for git log, to select the commits.

    Yields
    ------
    commit : str
        Hash of the commit.
    year : int
        Year of the author date.
    name : str
        A file changed by the commit, relative to the root of the
        repository.

    Raises
    ------
    GitError
        If git is not found or fails, e.g., for an unknown ref.
    """
    # Each commit gives an empty item, ':<hash> <year>', and its file
    # names. The first name comes after one or more newlines.
    log = _git('log', '--no-ext-diff', '--name-only', '-z',
               '--date=format:%Y', '--format=%x00:%H %ad%x00', *args)
    for item in log.split(b'\0'):
        item = os.fsdecode(item.lstrip(b'\n'))
        header = re.fullmatch(r':([0-9a-f]{40,}) ([0-9]{4})', item)
        if header:
            commit, year = header[1], int(header[2])
        elif item:
            yield commit, year, item


def _resolve_dirs(path):
    """Return `path` as absolute, with symlinks resolved except its name.

    The file name itself is not resolved, so that a symlink and its
    target remain different paths.
    """
    path = Path(path).absolute()
    return path.parent.resolve() / path.name


def _resolve_names(names, toplevel):
    """Return absolute paths for the NUL-separated git paths `names`."""
    return {_resolve_dirs(toplevel / os.fsdecode(name))
            for name in names.split(b'\0') if name}


def get_changed_files(from_ref, to_ref, toplevel):
    """Return the resolved paths of files changed between two refs.

    The files are those pre-commit picks for `pre-commit run
    --from-ref from_ref --to-ref to_ref`, i.e., those changed on
    `to_ref` since its merge base with `from_ref`, except deleted ones.

    Parameters
    ----------
    from_ref : str
        The git ref to compare against.
    to_ref : str
        The git ref whose changes are taken.
    toplevel : Path
        The root directory of the repository.

    Returns
    -------
    changed : set of Path
        Absolute paths of the changed files.

    Raises
    ------
    GitError
        If git is not found or fails, e.g., for an unknown ref.
    """
    diff = ('diff', '--name-only', '--no-ext-diff', '--diff-filter=d', '-z')
    try:
        names = _git(*diff, f'{from_ref}...{to_ref}')
    except GitError:
        # Like pre-commit: refs without a merge base need a full diff
        names = _git(*diff, f'{from_ref}..{to_ref}')
    return _resolve_names(names, toplevel)


def get_change_years(from_ref, to_ref, toplevel):
    """Return the year of the newest change of each file between two refs.

    Parameters
    ----------
    from_ref : str
        The git ref to compare against.
    to_ref : str
        The git ref whose changes are taken.
    toplevel : Path
        The root directory of the repository.

    Returns
    -------
    years : dict
        Keys are absolute paths, values are years (int). Years are
        those of the author dates, which stay the same in a rebase.
        A merge commit counts only for the files with contents that
        come from none of its parents, e.g., to solve a conflict.
        Files that git merged by itself were not changed then.

    Raises
    ------
    GitError
        If git is not found or fails, e.g., for an unknown ref.
    """
    refs = f'{from_ref}..{to_ref}'
    years = {}
    for _, year, name in _iter_commit_files('--no-merges', refs):
        path = _resolve_dirs(toplevel / name)
        years[path] = max(year, years.get(path, year))
    # With -c, only the files that differ from all parents. This
    # includes those that git merged by itself: look at their contents
    for commit, year, name in _iter_commit_files('--merges', '-c', refs):
        path = _resolve_dirs(toplevel / name)
        if year > years.get(path, 0) and _is_edited_in_merge(commit, name):
            years[path] = year
    return years


def get_staged_files(toplevel):
    """Return the resolved paths of all staged files except deleted ones.

    Parameters
    ----------
    toplevel : Path
        The root directory of the repository.

    Returns
    -------
    staged : set of Path
        Absolute paths of the files in the git index that differ
        from HEAD (or all of them before the first commit), except
        deleted ones.

    Raises
    ------
    GitError
        If git is not found or fails.
    """
    names = _git('diff', '--cached', '--name-only', '--diff-filter=d', '-z')
    return _resolve_names(names, toplevel)


def get_files_to_update():
    """Return the files that may be updated, and the year for each.

    These are the files changed between PRE_COMMIT_FROM_REF and
    PRE_COMMIT_TO_REF if pre-commit sets both, the staged files
    otherwise. Deleted files are never included.

    Returns
    -------
    to_update : dict
        Keys are the absolute paths of the files, values the end
        years (int) that they should have at least: the current year
        for staged files, the one of the newest change otherwise.

    Raises
    ------
    GitError
        If git is not found or fails, e.g., outside a repository.
    """
    toplevel = _get_toplevel()
    from_ref = os.environ.get('PRE_COMMIT_FROM_REF')
    to_ref = os.environ.get('PRE_COMMIT_TO_REF')
    if from_ref and to_ref:
        changed = get_changed_files(from_ref, to_ref, toplevel)
        years = get_change_years(from_ref, to_ref, toplevel)
        # No year if, e.g., a merge took the version of one parent
        return {path: years[path] for path in changed if path in years}
    return dict.fromkeys(get_staged_files(toplevel), date.today().year)


def update_copyright_year(path, year):
    """Set a stale copyright end year in file `path` to `year`.

    Parameters
    ----------
    path : str or Path
        The file to update.
    year : int
        The year to use as end year in the __copyright__ dunder.

    Returns
    -------
    changed : bool
        Whether the file was modified.
    """
    path = Path(path)
    contents = path.read_bytes()
    new_year = str(year).encode('ascii')

    def _replace(match):
        if int(match['end']) >= year:
            return match[0]
        return match['head'] + new_year + match['tail']

    new_contents = COPYRIGHT_RE.sub(_replace, contents)
    if new_contents == contents:
        return False
    path.write_bytes(new_contents)
    return True


def main():
    """Update the copyright end year of changed files in sys.argv.

    Only files that are staged, or changed between the refs given
    to `pre-commit run --from-ref --to-ref`, are considered.

    Returns
    -------
    exit_code : int
        1 if any file was changed, 0 otherwise. 2 if git is
        unavailable or fails, in which case no file is touched.
    """
    try:
        to_update = get_files_to_update()
    except GitError as exc:
        print(f'update_copyright_year: error: {exc}', file=sys.stderr)
        return 2
    exit_code = 0
    for filename in sys.argv[1:]:
        year = to_update.get(_resolve_dirs(filename))
        if year and update_copyright_year(filename, year):
            print(f'Updated copyright year in {filename}')
            exit_code = 1
    return exit_code


if __name__ == '__main__':
    sys.exit(main())
