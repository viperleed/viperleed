"""Tests for module interpreter_base of viperleed.calc.files.parameters.

The helpers of InterpreterBase are tested via ParameterInterpreter
in test_interpret.py.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

import pytest

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.files.parameters.interpreter_base import InterpreterBase


class TestInterpreterBase:
    """Tests for the InterpreterBase class."""

    def test_abstract(self):
        """Check that storing values is left to subclasses."""
        with pytest.raises(TypeError, match='_set_parameter_value'):
            # pylint: disable-next=abstract-class-instantiated
            InterpreterBase(Rparams())
