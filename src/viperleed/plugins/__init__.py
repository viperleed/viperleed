"""Package plugins of viperleed.

Discovery and loading of extensions to ViPErLEED, both built-in and
from third-party plugins. The plugin API is module api of this
package, the only one meant to be imported by plugins and other
code; modules whose name starts with an underscore are private.
See the "Plugins" page of the documentation for details.

This package imports nothing on purpose, to prevent cyclic imports:
import module api instead, outside this package with an alias:
from viperleed.plugins import api as plugins_api.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'
