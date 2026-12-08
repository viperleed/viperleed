"""Module cli of viperleed.plugins.

Defines the PluginsCLI class, the command-line interface that lists
the extensions to ViPErLEED found in the installed distributions,
both built-in and from third-party plugins.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

import argparse

from viperleed.cli_base import ViPErLEEDCLI
from viperleed.plugins import api

# Exit code when some of the extensions could not be loaded
LOAD_FAILED = 2

_INDENT = '    '


class PluginsCLI(ViPErLEEDCLI, cli_name='plugins',
                 help_='list the extensions of installed plugins'):
    """The command-line interface for listing extensions."""

    def __call__(self, args=None):
        """List the extensions found, and optionally load them.

        Parameters
        ----------
        args : Sequence or argparse.Namespace or None, optional
            Command-line arguments. If None, sys.argv is used.
            Default is None.

        Returns
        -------
        exit_code : int
            0 if successful, LOAD_FAILED if --load was given and
            some extension could not be loaded.
        """
        parsed_args = self.parse_cli_args(args)
        prefix = getattr(parsed_args, 'prefix', '')
        if not api.third_party_enabled():
            print('Third-party plugins are disabled.')
        print('Extensions:')
        any_failed = False
        found = list(api.iter_extensions(prefix))
        for extension in found:
            self._print_extension(extension)
            if parsed_args.load:
                any_failed |= not self._try_loading(extension)
        if not found:
            print(f'{_INDENT}None found.')
        skipped = list(api.iter_skipped_extensions(prefix))
        if skipped:
            print('Skipped extensions:')
        for skipped_extension in skipped:
            self._print_extension(skipped_extension.extension)
            print(f'{_INDENT*2}skipped: {skipped_extension.reason}')
        return LOAD_FAILED if any_failed else 0

    def add_parser_arguments(self, parser):
        """Add the arguments for listing extensions to `parser`."""
        super().add_parser_arguments(parser)
        parser.add_argument(
            '--prefix',
            help=('list only the extensions whose key starts with this '
                  'dotted prefix (whole parts only), e.g., calc.backend'),
            # SUPPRESS: no meaningful default to show (all extensions)
            default=argparse.SUPPRESS,
            )
        parser.add_argument(
            '--load',
            help=('also try to import each extension, and report those '
                  'that cannot be loaded'),
            action='store_true',
            )

    @staticmethod
    def _print_extension(extension):
        """Print key, target, and provider of `extension`."""
        kind = 'built-in' if extension.is_builtin else 'third-party'
        print(f'{_INDENT}{extension.key} = {extension.value}')
        print(f'{_INDENT*2}from {extension.distribution} ({kind})')

    @staticmethod
    def _try_loading(extension):
        """Load `extension`, print the outcome, return if successful."""
        try:
            extension.load()
        except api.PluginLoadError as exc:
            print(f'{_INDENT*2}load failed: {exc.reason}')
            return False
        print(f'{_INDENT*2}loaded')
        return True
