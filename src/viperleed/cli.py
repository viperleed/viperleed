"""Module cli of viperleed.

Defines the main command-line interface for running viperleed
and its subpackages.
"""

__authors__ = (
    'Alexandra Mia Imre (@alexmiame)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-08-01'
__license__ = 'GPLv3+'

from viperleed.cli_base import ViPErLEEDCLI


class ViPErLEEDMain(ViPErLEEDCLI, cli_name='viperleed'):
    """The main CLI interface of viperleed."""

    def __init__(self, *args, **kwargs):
        """Initialize instance by registering sub-utilities."""
        super().__init__(*args, **kwargs)
        children = (
            'viperleed.gui.cli',
            'viperleed.calc.bookkeeper.cli',
            'viperleed.calc.cli',
            'viperleed.plugins.cli',
            'viperleed.utilities.cli',
            'viperleed.utilities.poscar.cli',
            )
        self.register_valid_children(children)
        self.add_child_aliases('utilities', 'utils', 'util')
