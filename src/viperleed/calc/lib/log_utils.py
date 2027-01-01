"""Module log_utils of viperleed.calc.lib.

Collects functions and classes useful for handling logging features.
Part of the functionality in this module comes from calc.lib.base,
originally created on 2019-06-13.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2024-08-05'
__license__ = 'GPLv3+'


from contextlib import contextmanager
import logging
from logging import DEBUG


@contextmanager
def at_level(logger, level):
    """Temporarily set the level of `logger` to `level`."""
    # Fetch the current level, but don't use getEffectiveLevel
    # that walks up the parent tree to fetch up to the root
    previous_level = logger.level
    logger.setLevel(level)
    try:
        yield
    finally:
        logger.setLevel(previous_level)


def close_all_handlers(logger):
    """Close all handlers of `logger`."""
    while logger.handlers:
        _remove_and_close_handler(logger, logger.handlers[-1])


def debug_or_lower(logger, effective=True):
    """Return whether `logger` has a level less than DEBUG."""
    level = logger.getEffectiveLevel() if effective else logger.level
    return level <= DEBUG


def get_handlers(logger, handler_type, **with_attrs):
    """Yield handlers of a given type attached to `logger`.

    Parameters
    ----------
    logger : logging.Logger
        The logger whose handlers should be returned.
    handler_type : logging.Handler or type(logging.Handler)
        The type of handler to be returned.
    **with_attrs : dict, optional
        Optional attribute-value pairs to filter the handlers returned.

    Yields
    ------
    handler : logging.Handler
        All handlers of type `handler_type` attached to `logger` as
        well as to any of its parents (unless `logger` is set to not
        propagate). Only those whose attributes match `with_attrs`
        are returned.
    """
    # Ensure handler_type is a type, not an instance
    if isinstance(handler_type, logging.Handler):
        handler_type = type(handler_type)

    def matches(a_handler):
        """Return whether `a_handler` should be yielded."""
        if not isinstance(a_handler, handler_type):
            return False
        try:
            return all(getattr(a_handler, attr) == value
                       for attr, value in with_attrs.items())
        except AttributeError:
            return False

    while logger:
        handlers = (handler for handler in logger.handlers if matches(handler))
        yield from handlers
        if not logger.propagate:
            break
        logger = logger.parent


@contextmanager
def logging_silent(level=logging.CRITICAL):
    """Mute all logging messages below `level` for ALL loggers.

    Parameters
    ----------
    level : int, optional
        The maximum logging level in use. Default is
        logging.CRITICAL, which silences all logging
        messages.

    Returns
    -------
    None.
    """
    # Adapted from https://gist.github.com/simon-weber/7853144
    # Uses an undocumented, but public API: logging.Manager.disable
    previous_level = logging.root.manager.disable
    logging.disable(level)
    try:
        yield
    finally:
        logging.disable(previous_level)


def logger_silent(logger, level=logging.CRITICAL):
    """Return a context that silences `logger` messages below `level`."""
    @contextmanager
    def _context():
        with at_level(logger, level):
            yield
    return _context


def prepare_calc_logger(logger, file_name, with_console):
    """Prepare logger to be used with calc.run."""
    logger.setLevel(logging.INFO)
    formatter = CalcLogFormatter()
    file_handler = logging.FileHandler(file_name, mode='w', encoding='utf-8')
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    if not with_console:
        return
    stderr_handler = logging.StreamHandler()  # Uses sys.stderr
    stderr_handler.setFormatter(formatter)
    logger.addHandler(stderr_handler)


@contextmanager
def preserve_logger_state(logger):
    """Undo changes to the handlers and settings of `logger` on exit.

    On exit, also because of an exception, the handlers attached to
    `logger` while the context was active are removed, flushed, and
    closed. The level of `logger` and whether it propagates messages
    to its parents are restored. Handlers that were attached before
    are left untouched: they are neither removed nor closed.

    Parameters
    ----------
    logger : logging.Logger
        The logger whose handlers and settings are preserved. Its
        parents and children are not affected.

    Yields
    ------
    None.
    """
    previous_handlers = tuple(logger.handlers)
    previous_level = logger.level
    previous_propagate = logger.propagate
    try:
        yield
    finally:
        logger.setLevel(previous_level)
        logger.propagate = previous_propagate
        new_handlers = [h for h in logger.handlers
                        if h not in previous_handlers]
        for handler in reversed(new_handlers):
            _remove_and_close_handler(logger, handler)


class CalcLogFormatter(logging.Formatter):
    """Logging Formatter for level-dependent message formatting."""

    formats = {
        logging.DEBUG: 'dbg: %(message)s',
        logging.INFO: '%(message)s',
        logging.WARNING: '# WARNING: %(message)s',
        logging.ERROR: (
            '### ERROR ### in %(module)s:%(funcName)s:%(lineno)s\n'
            '# %(message)s\n#############'
            ),
        logging.CRITICAL: (
            '### CRITICAL ### in %(module)s:%(funcName)s:%(lineno)s\n'
            '# %(message)s\n################'
            ),
        'DEFAULT': '%(message)s',
        }

    def format(self, record):
        """Use the DEBUG log format for everything at DEBUG level or lower."""
        level = record.levelno
        log_fmt = (self.formats[DEBUG] if level < DEBUG
                   else self.formats.get(level, self.formats['DEFAULT']))
        formatter = logging.Formatter(log_fmt)
        return formatter.format(record)


@contextmanager
def _acquire_handler(handler):
    """Safely acquire a handler, then release it."""
    try:  # pylint: disable=too-many-try-statements
        handler.acquire()
        yield
    finally:
        handler.release()


def _flush_and_close_handler(handler):
    """Flush all the non-handled record, then close a handler."""
    with _acquire_handler(handler):
        handler.flush()
        handler.close()


def _remove_and_close_handler(logger, handler):
    """Detach `handler` from `logger`, then flush and close it."""
    logger.removeHandler(handler)
    # The next bit looks similar to logging.shutdown,
    # but only closes one handler of a specific logger
    try:
        _flush_and_close_handler(handler)
    except (OSError, ValueError):
        # Handler already closed, but still lingering around.
        pass
