"""Module __main__ of viperleed.plugins.

Lists the extensions found in the installed distributions when
running 'python -m viperleed.plugins'. See also module cli.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from viperleed.plugins.cli import PluginsCLI

PluginsCLI.run_as_script()
