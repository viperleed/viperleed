"""Tests for module eeasisss of viperleed.calc.backends."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.backends.eeasisss import EEASiSSSPhaseshifts
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.plugins import api as plugins_api

_PSGEN = 'viperleed.calc.psgen'


@fixture(name='rpars')
def fixture_rpars(tmp_path):
    """Return an Rparams with an empty TensErLEED folder."""
    rpars = Rparams()
    rpars.paths.tensorleed = tmp_path
    return rpars


@fixture(name='executable')
@parametrize(files={'none': (),
                    'new name': ('eeasisss',),
                    'old name': ('EEASiSSS.x',),
                    'both': ('eeasisss', 'EEASiSSS.x')})
def fixture_executable(files, rpars):
    """Create executables in TensErLEED, return the expected one."""
    for file in files:
        (rpars.paths.tensorleed / file).touch()
    return 'EEASiSSS.x' if files == ('EEASiSSS.x',) else 'eeasisss'


class TestEEASiSSSPhaseshifts:
    """Tests for the EEASiSSSPhaseshifts class."""

    def test_registered(self):
        """Check the entry point of the phase-shift backend."""
        extension = plugins_api.get_extension(
            'calc.backend.phaseshifts.eeasisss'
            )
        assert extension.is_builtin
        assert extension.load() is EEASiSSSPhaseshifts
        assert EEASiSSSPhaseshifts.name == 'eeasisss'

    def test_run(self, executable, rpars, mocker):
        """Check that run calls the old phase-shift generation."""
        psgen = mocker.patch(f'{_PSGEN}.runPhaseshiftGen_old',
                             return_value=('firstline', []))
        slab = mocker.MagicMock()
        result = EEASiSSSPhaseshifts().run(slab, rpars)
        assert result == ('firstline', [])
        psgen.assert_called_once_with(slab, rpars,
                                      psgensource=executable,
                                      excosource='seSernelius',
                                      atdenssource='atom_density_files')
