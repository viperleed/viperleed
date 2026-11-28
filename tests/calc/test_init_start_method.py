"""Tests for the multiprocessing set-up of package viperleed.calc."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-28'
__license__ = 'GPLv3+'

from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

from viperleed import calc


class TestStartMethod:
    """Tests for the start method chosen when importing viperleed.calc."""

    def test_main_process(self):
        """Check that the main process is recognized and uses spawn."""
        assert calc._in_main_process()
        assert mp.get_start_method() == 'spawn'

    def test_child_process(self):
        """Check that a spawned child is not taken for the main process."""
        context = mp.get_context('spawn')
        with ProcessPoolExecutor(max_workers=1, mp_context=context) as pool:
            in_main = pool.submit(calc._in_main_process).result(timeout=60)
        assert not in_main
