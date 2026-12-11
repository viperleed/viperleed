"""Tests for the multiprocessing set-up of package viperleed.calc."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-28'
__license__ = 'GPLv3+'

import json
import multiprocessing as mp
import os
from pathlib import Path
import subprocess
import sys
import textwrap

import viperleed
from viperleed import calc

# A script that records the calls to set_start_method made while
# importing viperleed.calc. A spawned child runs it again as its
# __mp_main__ before it starts (i.e., at import time), and sends
# back its own record.
_PROBE = textwrap.dedent('''\
    import json
    import multiprocessing as mp

    CALLS = []
    mp.set_start_method = lambda *args, **kwargs: CALLS.append(args)
    import viperleed.calc

    def report(queue):
        queue.put(CALLS)

    if __name__ == '__main__':
        context = mp.get_context('spawn')
        queue = context.Queue()
        child = context.Process(target=report, args=(queue,))
        child.start()
        print(json.dumps({'main': CALLS, 'child': queue.get(timeout=60)}))
        child.join()
    ''')


class TestStartMethod:
    """Tests for the start method chosen when importing viperleed.calc."""

    def test_main_process(self):
        """Check that the main process is recognized and uses spawn."""
        assert calc._in_main_process()
        assert mp.get_start_method() == 'spawn'

    def test_child_process(self, tmp_path):
        """Check that a spawned child does not set the start method."""
        probe = tmp_path / 'probe.py'
        probe.write_text(_PROBE)
        src = str(Path(viperleed.__file__).resolve().parents[1])
        env = os.environ.copy()
        env['PYTHONPATH'] = os.pathsep.join(
            p for p in (src, env.get('PYTHONPATH')) if p
            )
        result = subprocess.run((sys.executable, str(probe)),
                                env=env, cwd=tmp_path, capture_output=True,
                                text=True, timeout=120, check=True)
        calls = json.loads(result.stdout.splitlines()[-1])
        assert calls == {'main': [['spawn']], 'child': []}
