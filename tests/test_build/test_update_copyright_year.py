"""Tests for the script build/scripts/update_copyright_year.py."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2027 ViPErLEED developers'
__created__ = '2027-01-01'
__license__ = 'GPLv3+'

from datetime import date
import importlib.util
import os
import subprocess

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from ..helpers import REPO_ROOT

_SCRIPT = REPO_ROOT / 'build/scripts/update_copyright_year.py'


def _load_script():
    """Return the script, imported as a module."""
    spec = importlib.util.spec_from_file_location(_SCRIPT.stem, _SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


script = _load_script()


class _Repo:
    """A git repository with files that have a __copyright__ dunder."""

    def __init__(self, path):
        """Create a repository at path."""
        self.path = path
        self.git('init', '-q')
        self.git('checkout', '-q', '-b', 'base')
        self.git('config', 'user.name', 'Somebody')
        self.git('config', 'user.email', 'somebody@example.com')
        self.git('config', 'commit.gpgsign', 'false')
        self.git('config', 'core.autocrlf', 'false')

    def commit(self, year, *names, committed=None):
        """Change files, and commit them with an author date in year."""
        for name in names:
            self.edit(name)
        self.git('commit', '-q', '-m', 'Change files', year=year,
                 committed=committed)

    def edit(self, name):
        """Add a line to a file, creating it if needed, and stage it."""
        path = self.path / name
        if not path.exists():
            path.write_text(
                "__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED "
                "developers'\n",
                encoding='utf-8',
                )
        with path.open('a', encoding='utf-8') as file:
            file.write('# A change\n')
        self.git('add', name)

    def end_year(self, name):
        """Return the copyright end year of a file."""
        contents = (self.path / name).read_bytes()
        return int(script.COPYRIGHT_RE.search(contents)['end'])

    def git(self, *args, year=2025, committed=None):
        """Run git with the given dates of author and committer."""
        env = {
            **os.environ,
            'GIT_AUTHOR_DATE': f'{year}-06-15T12:00:00',
            'GIT_COMMITTER_DATE': f'{committed or year}-06-15T12:00:00',
            }
        subprocess.run(('git', *args), cwd=str(self.path), env=env,
                       check=True)


@fixture(name='repo')
def fixture_repo(tmp_path, monkeypatch, mocker):
    """Return a repository on branch 'work', with today in 2027."""
    # Set by git if the tests run in a hook
    for name in ('GIT_DIR', 'GIT_INDEX_FILE', 'GIT_WORK_TREE',
                 'PRE_COMMIT_FROM_REF', 'PRE_COMMIT_TO_REF'):
        monkeypatch.delenv(name, raising=False)
    mock_date = mocker.patch.object(script, 'date')
    mock_date.today.return_value = date(2027, 1, 1)
    repo = _Repo(tmp_path)
    repo.commit(2025, 'one.py', 'two.py')
    repo.git('checkout', '-q', '-b', 'work')
    monkeypatch.chdir(tmp_path)
    return repo


@fixture(name='run')
def fixture_run(mocker):
    """Return a function that runs the script on files."""
    def _run(*names):
        mocker.patch('sys.argv', [str(_SCRIPT), *names])
        return script.main()
    return _run


@fixture(name='run_on_refs')
def fixture_run_on_refs(run, monkeypatch):
    """Return a function that runs the script on base..work."""
    monkeypatch.setenv('PRE_COMMIT_FROM_REF', 'base')
    monkeypatch.setenv('PRE_COMMIT_TO_REF', 'work')
    return run


class TestChangedBetweenRefs:
    """Tests for files changed between two refs, as on a pull request."""

    @pytest.mark.slow
    def test_each_file_its_year(self, repo, run_on_refs):
        """Check that files changed in different years differ."""
        repo.commit(2026, 'one.py')
        repo.commit(2027, 'two.py')
        exit_code = run_on_refs('one.py', 'two.py')
        assert exit_code == 1
        assert repo.end_year('one.py') == 2026
        assert repo.end_year('two.py') == 2027

    @pytest.mark.slow
    def test_merge_commit_ignored(self, repo, run_on_refs):
        """Check that the date of a merge does not count."""
        repo.commit(2026, 'one.py')
        repo.git('checkout', '-q', 'base')
        repo.commit(2026, 'two.py')
        repo.git('checkout', '-q', 'work')
        repo.git('merge', '-q', '--no-ff', '-m', 'Merge', 'base', year=2027)
        run_on_refs('one.py', 'two.py')
        assert repo.end_year('one.py') == 2026
        assert repo.end_year('two.py') == 2025  # Not changed on work

    @pytest.mark.slow
    @parametrize(years=((2026, 2027), (2027, 2026)))
    def test_newest_change_counts(self, years, repo, run_on_refs):
        """Check that the newest year is used, whatever the order."""
        for year in years:
            repo.commit(year, 'one.py')
        run_on_refs('one.py')
        assert repo.end_year('one.py') == 2027

    def test_rebased(self, repo, run_on_refs):
        """Check that the author date counts, not that of a rebase."""
        repo.commit(2026, 'one.py', committed=2027)
        run_on_refs('one.py')
        assert repo.end_year('one.py') == 2026

    def test_special_names(self, repo, run_on_refs):
        """Check files with names that git would quote."""
        names = 'with space.py', 'ümlaut.py'
        repo.commit(2026, *names)
        run_on_refs(*names)
        assert [repo.end_year(name) for name in names] == [2026, 2026]

    @pytest.mark.slow
    def test_up_to_date(self, repo, run_on_refs):
        """Check that files with the year of their change are fine."""
        repo.commit(2026, 'one.py')
        run_on_refs('one.py')
        repo.git('add', 'one.py')
        repo.commit(2026)
        exit_code = run_on_refs('one.py')
        assert exit_code == 0


class TestStaged:
    """Tests for staged files, as when committing."""

    def test_current_year(self, repo, run):
        """Check that only staged files get the current year."""
        repo.edit('one.py')
        exit_code = run('one.py', 'two.py')
        assert exit_code == 1
        assert repo.end_year('one.py') == 2027
        assert repo.end_year('two.py') == 2025

    def test_nothing_staged(self, repo, run):
        """Check that nothing happens without staged files."""
        repo.commit(2026, 'one.py')
        exit_code = run('one.py', 'two.py')
        assert exit_code == 0
        assert repo.end_year('one.py') == 2025


def test_git_error(repo, run_on_refs, monkeypatch, capsys):
    """Check the exit code, and that files are left alone."""
    repo.commit(2026, 'one.py')
    monkeypatch.setenv('PRE_COMMIT_FROM_REF', 'does-not-exist')
    exit_code = run_on_refs('one.py')
    assert exit_code == 2
    assert 'error' in capsys.readouterr().err
    assert repo.end_year('one.py') == 2025
