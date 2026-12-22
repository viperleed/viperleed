"""Tests for module measurement_plot of viperleed.gui.measure.widgets."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-22'
__license__ = 'GPLv3+'

import numpy as np
from pytest import fixture
from pytest_cases import parametrize

from viperleed.gui.measure.classes.datapoints import QuantityInfo
from viperleed.gui.measure.widgets.measurement_plot import MIN_CANVAS_SIZE
from viperleed.gui.measure.widgets.measurement_plot import MeasurementPlot


# Tolerance (in pixels) used when comparing bounding boxes
_TOLERANCE = 0.5


class _FakeDataPoints:
    """A minimal stand-in for energy-resolved DataPoints."""

    has_data = True
    is_time_resolved = False

    def __init__(self, scale=1.0):
        """Initialize fake data points with values up to `scale`."""
        self.scale = scale

    def __bool__(self):
        """Return whether there are data points (always)."""
        return True

    def get_energy_resolved_data(self, *quantities):
        """Return data for two controllers, and nominal energies."""
        energies = np.linspace(20, 500, 30)
        values = self.scale * np.linspace(0, 1, energies.size)
        data = {ctrl: {quantity: values for quantity in quantities}
                for ctrl in ('Controller 1', 'Controller 2')}
        return data, energies


@fixture(scope='session', autouse=True)
def _ensure_qapp(qapp):
    """Ensure a QApplication exists for widget construction."""
    return qapp


@fixture(name='plot')
def fixture_plot(qtbot):
    """Return a visible MeasurementPlot."""
    plot = MeasurementPlot()
    qtbot.addWidget(plot)
    plot.show()
    _resize(qtbot, plot, 800, 600)
    return plot


def _check_decorations_fit(plot):
    """Check that labels, ticks and legend are fully visible."""
    # pylint: disable=protected-access                # OK in tests
    canvas = plot._canvas
    canvas.draw()
    renderer = canvas.get_renderer()
    figure_box = canvas.figure.bbox
    axes = canvas.ax
    legend = axes.get_legend()
    assert legend is not None

    # Axes, including tick labels, axis labels and legend
    tight_box = axes.get_tightbbox(renderer)
    assert tight_box.x0 >= figure_box.x0 - _TOLERANCE
    assert tight_box.y0 >= figure_box.y0 - _TOLERANCE
    assert tight_box.x1 <= figure_box.x1 + _TOLERANCE
    assert tight_box.y1 <= figure_box.y1 + _TOLERANCE

    # The legend sits inside the axes: it should not spill out
    axes_box = axes.get_window_extent(renderer)
    legend_box = legend.get_window_extent(renderer)
    assert legend_box.y0 >= axes_box.y0 - _TOLERANCE
    assert legend_box.x1 <= axes_box.x1 + _TOLERANCE


def _plot_data(plot, data_points, *quantities):
    """Plot `quantities` from `data_points` like a user would."""
    # pylint: disable=protected-access                # OK in tests
    plot._data_points = data_points
    for quantity in quantities:
        # Checking a quantity in the combo box plots all data
        plot._ctrls['quantities'].toggle_checked(quantity.display_name)


def _resize(qtbot, plot, width, height):
    """Resize the plot window and wait for the layout to settle."""
    plot.resize(width, height)
    qtbot.wait(10)


def test_decorations_fit_after_new_data(plot):
    """Check that labels remain visible when tick labels get wider."""
    data_points = _FakeDataPoints(scale=1)
    _plot_data(plot, data_points, QuantityInfo.ISAMPLE)
    _check_decorations_fit(plot)

    data_points.scale = 123456.789
    plot.plot_new_data()
    _check_decorations_fit(plot)


# Each size is the (width, height) of the window in pixels
@parametrize(size=((480, 320), (500, 350), (1400, 1000)))
def test_decorations_fit_after_resize(plot, qtbot, size):
    """Check that labels remain visible when resizing the window."""
    _plot_data(plot, _FakeDataPoints(scale=1000), QuantityInfo.ISAMPLE)
    _check_decorations_fit(plot)
    _resize(qtbot, plot, *size)
    _check_decorations_fit(plot)


@parametrize(
    quantities=(
        (QuantityInfo.COLD_JUNCTION,),
        (QuantityInfo.TEMPERATURE, QuantityInfo.COLD_JUNCTION),
        ),
    ids=('longest y label', 'tallest legend'),
    )
def test_decorations_fit_in_small_window(plot, qtbot, quantities):
    """Check that labels and legend fit when the window is made tiny.

    The canvas should not shrink below its minimum size, so that
    axes labels, tick labels and legend still fit in the figure.
    """
    # pylint: disable=protected-access                # OK in tests
    _plot_data(plot, _FakeDataPoints(scale=30), *quantities)
    _resize(qtbot, plot, 100, 60)

    min_width, min_height = MIN_CANVAS_SIZE
    assert plot._canvas.width() >= min_width
    assert plot._canvas.height() >= min_height
    _check_decorations_fit(plot)
