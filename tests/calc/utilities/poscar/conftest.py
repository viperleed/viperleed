"""Test configuration for tests/calc/utilities/poscar.

Fixtures
--------
check_cli_error
    Check the message and exit code of a utility for wrong arguments.
poscar_stream
    Mimic users piping a POSCAR file to sys.stdin.
run_cli
    Run a utility and return the path to its output file.
write_poscar
    Write a POSCAR file with the given atoms and unit cell.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-03-20'
__license__ = 'GPLv3+'

import io

import pytest
from pytest_cases import fixture

from .helpers import poscar_contents


@fixture(name='check_cli_error')
def factory_check_cli_error(tmp_path, capsys):
    """Return a function that checks that a utility reports an error."""

    def _check(cli_class, message, *args):
        output_file = tmp_path / 'POSCAR_not_written'
        # The output goes first, as args may contain '--'
        with pytest.raises(SystemExit) as exc:
            cli_class()(['-o', str(output_file), *map(str, args)])
        assert exc.value.code == 2
        assert message in capsys.readouterr().err
        assert not output_file.exists()

    return _check


@fixture(name='run_cli')
def factory_run_cli(tmp_path):
    """Return a function that runs a utility, and returns its output file."""

    def _run(cli_class, *args):
        output_file = tmp_path / 'POSCAR_out'
        assert cli_class()(['-o', str(output_file), *map(str, args)]) == 0
        return output_file

    return _run


@fixture
def poscar_stream(mocker, poscars_path):
    """Replace sys.stdin with a stream read from a POSCAR file."""
    def _patch(poscar_name):
        poscar_file = poscars_path/poscar_name
        return mocker.patch('sys.stdin', io.StringIO(poscar_file.read_text()))
    return _patch


@fixture(name='write_poscar')
def factory_write_poscar(tmp_path):
    """Return a function that writes poscar_contents to a file."""

    def _write(*args, **kwargs):
        path = tmp_path / kwargs.pop('name', 'POSCAR_in')
        path.write_text(poscar_contents(*args, **kwargs), encoding='utf-8')
        return path

    return _write
