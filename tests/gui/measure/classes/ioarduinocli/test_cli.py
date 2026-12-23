"""Tests for module cli of viperleed.gui.measure.classes.ioarduinocli."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

import json

from pytest_cases import parametrize

from viperleed.gui.measure.classes.ioarduinocli import ArduinoCLI


MODULE = 'viperleed.gui.measure.classes.ioarduinocli.cli'


class TestGetInstalledCores:
    """Tests for the ArduinoCLI.get_installed_cores method."""

    _cores = [{'id': 'arduino:avr'}]
    # {test id: output of the CLI}
    _outputs = {
        'before v1.0.0': _cores,
        'since v1.0.0': {'platforms': _cores},
        }

    @parametrize(output=_outputs.values(), ids=_outputs)
    def test_output_format(self, output, mocker):
        """Check that cores are found also if the version is unknown."""
        cli = mocker.MagicMock()
        cli.get_installed_cli_version.return_value = '0.0.0'
        run = mocker.patch(f'{MODULE}.subprocess.run')
        run.return_value.stdout = json.dumps(output).encode('utf-8')
        assert ArduinoCLI.get_installed_cores(cli) == self._cores
