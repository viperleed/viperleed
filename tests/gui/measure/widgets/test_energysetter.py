"""Tests for module energysetter of viperleed.gui.measure.widgets."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-08-06'
__license__ = 'GPLv3+'

from pytest import fixture
from pytest_cases import parametrize

from viperleed.gui.measure.widgets.energysetter import EnergySetter

from ..mock_qt import _FakeSignal


_MODULE = 'viperleed.gui.measure.widgets.energysetter'


# pylint: disable=protected-access
class _FakeController:
    """A minimal controller-like object for testing."""

    def __init__(self, connect_result=True):
        """Initialize fake controller."""
        self.connected = True
        self._connect_result = connect_result
        self.error_occurred = _FakeSignal()
        self._settings = _FakeControllerSettings()
        self._serial = _FakeSerial()

    @property
    def settings(self):
        """Return controller settings."""
        return self._settings

    @property
    def serial(self):
        """Return serial interface."""
        return self._serial

    def connect_(self):
        """Connect the controller."""
        self.connected = self._connect_result

    def disconnect_(self):
        """Disconnect the controller."""
        self.connected = False

    def set_energy(self, energy, ramp_time, trigger_meas):
        """Set energy on the controller."""

    def deleteLater(self):  # pylint: disable=invalid-name
        """Schedule for deletion."""

    def list_devices(self):
        """Return a list of available devices."""
        return []


class _FakeControllerSettings:  # pylint: disable=too-few-public-methods
    """Fake controller settings object."""


class _FakeSerial:  # pylint: disable=too-few-public-methods
    """Fake serial interface."""

    def __init__(self):
        """Initialize fake serial."""
        self.busy_changed = _FakeSignal()
        self._busy = False

    @property
    def busy(self):
        """Return busy state."""
        return self._busy

    @busy.setter
    def busy(self, busy):
        """Set busy state and emit signal."""
        self._busy = busy
        self.busy_changed.emit(busy)


@fixture(name='setter')
def fixture_setter(tmp_path):
    """Create setter with path."""
    setter = EnergySetter()
    test_path = tmp_path / 'controller.ini'
    test_path.write_text('[controller]\n')
    setter.path = test_path
    return setter


@fixture(name='ctrl_setter')
def fixture_ctrl_setter(mocker, setter):
    """Create setter with mocked controller."""
    fake_ctrl = _FakeController()
    mocker.patch.object(setter, '_get_controller', return_value=fake_ctrl)
    return setter


@fixture(scope='session', autouse=True)
def _ensure_qapp(qapp):
    """Ensure a QApplication exists for widget construction.

    Providing this as an autouse session fixture guarantees that
    tests constructing Qt widgets work regardless of test order.
    """
    return qapp


def test_busy_independent_of_checkbox(ctrl_setter):
    """Check busy is not tied to the check state."""
    ctrl_setter.busy = True
    ctrl_setter.setChecked(False)
    assert not ctrl_setter.isChecked()
    assert ctrl_setter.busy


def test_busy_property(ctrl_setter):
    """Check busy reflects an in-flight operation."""
    assert not ctrl_setter.busy
    ctrl_setter.busy = True
    assert ctrl_setter.busy
    ctrl_setter.busy = False
    assert not ctrl_setter.busy


def test_cleanup_controller():
    """Check controller cleanup disconnects and releases the controller."""
    setter = EnergySetter()
    fake_ctrl = _FakeController()
    setter._controller = fake_ctrl
    released = []
    setter.controller_released.connect(lambda: released.append(True))

    setter.cleanup_controller()

    assert not fake_ctrl.connected
    assert not setter.has_controller
    assert setter._released_controller is fake_ctrl  # Kept alive
    assert released


def test_cleanup_controller_none():
    """Check cleanup handles None controller gracefully."""
    setter = EnergySetter()
    setter._controller = None

    # Should not raise
    setter.cleanup_controller()


def test_cleanup_controller_other_keeps_active():
    """Check cleaning up a non-active controller keeps the active one."""
    setter = EnergySetter()
    active, other = _FakeController(), _FakeController()
    setter._controller = active
    released = []
    setter.controller_released.connect(lambda: released.append(True))

    setter.cleanup_controller(ctrl=other)

    assert not other.connected
    assert setter._controller is active
    assert active.connected
    assert not released


def test_disabled_while_releasing(ctrl_setter):
    """Check the setter cannot be re-checked until the controller is free."""
    ctrl_setter.setEnabled(True)
    ctrl_setter.setChecked(True)
    ctrl = ctrl_setter._controller
    assert ctrl_setter.isEnabled()

    ctrl_setter.setChecked(False)  # Sends zero, controller still held

    assert not ctrl_setter.isEnabled()
    assert ctrl.connected

    ctrl_setter._on_ctrl_finished(busy=False)  # Zero reached

    assert not ctrl.connected
    assert ctrl_setter.isEnabled()


def test_disabled_while_releasing_keeps_requested_state(ctrl_setter):
    """Check enable requests while releasing are applied afterwards."""
    ctrl_setter.setEnabled(True)
    ctrl_setter.setChecked(True)
    ctrl_setter.setChecked(False)  # Releasing

    ctrl_setter.setEnabled(True)  # E.g., a measurement just ended
    assert not ctrl_setter.isEnabled()
    ctrl_setter.setEnabled(False)  # E.g., a measurement starts

    ctrl_setter._on_ctrl_finished(busy=False)  # Released

    assert not ctrl_setter.isEnabled()  # Last request was False


def test_disabled_while_releasing_queued_zero(ctrl_setter):
    """Check the setter stays disabled until a queued zero is done."""
    ctrl_setter.setEnabled(True)
    ctrl_setter.setChecked(True)
    ctrl_setter.busy = True
    ctrl_setter.setChecked(False)  # Queues zero

    assert not ctrl_setter.isEnabled()
    ctrl_setter._on_ctrl_finished(busy=False)  # Sends queued zero
    assert not ctrl_setter.isEnabled()
    ctrl_setter._on_ctrl_finished(busy=False)  # Zero reached
    assert ctrl_setter.isEnabled()


def test_enabled_after_error_while_releasing(ctrl_setter):
    """Check the setter is enabled again if releasing fails."""
    ctrl_setter.setEnabled(True)
    ctrl_setter.setChecked(True)
    ctrl_setter.setChecked(False)  # Releasing
    ctrl_setter.error_occurred = _FakeSignal()
    assert not ctrl_setter.isEnabled()

    ctrl_setter._on_error((2004, 'timeout'))

    assert not ctrl_setter.has_controller
    assert ctrl_setter.isEnabled()


def test_flush_checked_busy_queues_zero(mocker, ctrl_setter):
    """Check flush while busy replaces a queued energy with zero."""
    ctrl_setter.setChecked(True)
    ctrl_setter.busy = True
    ctrl_setter._pending_energy = 50.0
    mock_cleanup = mocker.patch.object(ctrl_setter, 'cleanup_controller')

    ctrl_setter._flush()

    assert not ctrl_setter.isChecked()
    assert ctrl_setter.busy
    # pylint: disable-next=use-implicit-booleaness-not-comparison-to-zero
    assert ctrl_setter._pending_energy == 0.0
    mock_cleanup.assert_not_called()


def test_flush_checked_idle_sets_zero_before_release(mocker, ctrl_setter):
    """Check flush sets zero energy and keeps the controller until done."""
    ctrl_setter.setChecked(True)
    ctrl = ctrl_setter._controller
    mock_set_energy = mocker.spy(ctrl, 'set_energy')

    ctrl_setter._flush()

    mock_set_energy.assert_called_once_with(0.0, 0, trigger_meas=False)
    assert ctrl_setter.busy
    assert ctrl_setter._controller is ctrl
    assert ctrl.connected

    # Zero energy reached: now the controller is released
    ctrl_setter._on_ctrl_finished(busy=False)
    assert not ctrl_setter.has_controller
    assert not ctrl.connected


def test_flush_idle_releases():
    """Check flush releases the controller if nothing is in flight."""
    setter = EnergySetter()
    ctrl = _FakeController()
    setter._controller = ctrl

    setter._flush()

    assert not setter.has_controller
    assert not ctrl.connected


def test_flush_unchecked_busy_keeps_queued_zero(mocker):
    """Check flush does not drop a zero queued while busy."""
    setter = EnergySetter()
    setter._controller = _FakeController()
    setter.busy = True
    setter._pending_energy = 0.0
    mock_cleanup = mocker.patch.object(setter, 'cleanup_controller')

    setter._flush()

    # pylint: disable-next=use-implicit-booleaness-not-comparison-to-zero
    assert setter._pending_energy == 0.0
    assert setter.busy
    mock_cleanup.assert_not_called()


def test_get_controller_address_from_detected(mocker, setter):
    """Check the address is taken from detected devices, not probed."""
    ctrl_cls = mocker.Mock(__name__='TestCtrl')
    info = mocker.Mock(more={'name': 'my ctrl', 'address': 'COM7'})
    other = mocker.Mock(more={'name': 'other', 'address': 'COM3'})
    setter.detected_controllers = {'other': (ctrl_cls, other),
                                   'my ctrl': (ctrl_cls, info)}
    settings = mocker.Mock()
    settings.get.return_value = 'my ctrl'

    address = setter._get_controller_address(ctrl_cls, settings)

    assert address == 'COM7'    # pylint: disable=magic-value-comparison
    ctrl_cls.assert_not_called()  # No probing instance


def test_get_controller_address_not_detected(mocker, setter):
    """Check fallback to the stored address if not detected."""
    ctrl_cls = mocker.Mock(__name__='TestCtrl')
    settings = mocker.Mock()
    settings.get.return_value = 'my ctrl'

    assert not setter._get_controller_address(ctrl_cls, settings)
    ctrl_cls.assert_not_called()


def test_get_controller_connection_failed(mocker, setter):
    """Check error emitted when controller connection fails."""
    setter.error_occurred = _FakeSignal()
    fake_ctrl = _FakeController(connect_result=False)
    mocker.patch.object(setter, '_make_controller', return_value=fake_ctrl)

    result = setter._get_controller()

    assert result is None
    assert setter.error_occurred.emitted == 1


def test_get_controller_creates_new(mocker, setter):
    """Check that new controller is created when needed."""
    mock_make = mocker.patch.object(setter, '_make_controller',
                                    return_value=_FakeController())

    result = setter._get_controller()

    mock_make.assert_called_once()
    assert result is not None


def test_get_controller_load_failed(mocker, setter):
    """Check error emitted when controller creation fails."""
    setter.error_occurred = _FakeSignal()
    mocker.patch.object(setter, '_make_controller',
                        side_effect=ValueError('test'))

    result = setter._get_controller()

    assert result is None
    assert setter.error_occurred.emitted == 1


def test_init_creates_widgets():
    """Check that initialization creates required widgets."""
    setter = EnergySetter()

    assert setter.energy_input is not None
    assert setter.isCheckable()
    assert not setter.isChecked()
    assert setter.path is None
    assert setter._controller is None
    assert setter._pending_energy is None
    assert not setter.busy


def test_make_controller(mocker, tmp_path):
    """Check controller creation from settings file."""
    setter = EnergySetter()
    test_path = tmp_path / 'controller.ini'
    test_path.write_text(
        '[controller]\ncontroller_class = TestCtrl\naddress = COM1\n'
        )
    setter.path = test_path

    fake_settings = mocker.Mock()
    fake_ctrl = _FakeController()
    fake_cls = mocker.Mock(return_value=fake_ctrl)
    mocker.patch(f'{_MODULE}.ViPErLEEDSettings', return_value=fake_settings)
    mocker.patch(f'{_MODULE}.base.class_from_name', return_value=fake_cls)

    result = setter._make_controller()

    fake_settings.read.assert_called_once_with(test_path)
    fake_cls.assert_called()
    assert result is not None


def test_on_ctrl_finished_busy(mocker):
    """Check ctrl finished ignores busy state."""
    setter = EnergySetter()
    setter.busy = True
    mock_timeout_timer = mocker.patch.object(setter, '_timeout_timer')

    setter._on_ctrl_finished(busy=True)

    assert setter.busy
    mock_timeout_timer.stop.assert_not_called()


def test_on_ctrl_finished_no_pending(mocker):
    """Check ctrl finished when no pending energy."""
    setter = EnergySetter()
    setter.busy = True
    setter._pending_energy = None
    mocker.patch.object(setter, 'isChecked', return_value=True)
    mock_timeout_timer = mocker.patch.object(setter, '_timeout_timer')
    mock_set_energy = mocker.patch.object(setter, '_set_energy')

    setter._on_ctrl_finished(busy=False)

    assert not setter.busy
    mock_timeout_timer.stop.assert_called_once()
    mock_set_energy.assert_not_called()


def test_on_ctrl_finished_not_setting_cleanup(mocker):
    """Check ctrl finished cleans up when not setting."""
    setter = EnergySetter()
    setter.busy = True
    setter._controller = _FakeController()
    mocker.patch.object(setter, 'isChecked', return_value=False)
    mock_timeout_timer = mocker.patch.object(setter, '_timeout_timer')

    setter._on_ctrl_finished(busy=False)

    assert not setter.busy
    mock_timeout_timer.stop.assert_called_once()


def test_on_ctrl_finished_pending_energy(mocker):
    """Check ctrl finished processes pending energy."""
    setter = EnergySetter()
    setter.busy = True
    setter._pending_energy = 75.0
    mocker.patch.object(setter, 'isChecked', return_value=True)
    mock_set_energy = mocker.patch.object(setter, '_set_energy')

    setter._on_ctrl_finished(busy=False)

    assert setter._pending_energy is None
    mock_set_energy.assert_called_once_with(75.0)


def test_on_ctrl_finished_queued_zero_waits_for_completion(ctrl_setter):
    """Check that a deferred zeroing is sent and kept busy afterwards."""
    ctrl_setter.busy = True
    ctrl_setter._pending_energy = 0.0
    ctrl_setter._controller = _FakeController()

    ctrl_setter._on_ctrl_finished(busy=False)

    assert ctrl_setter._pending_energy is None
    assert ctrl_setter.busy
    assert ctrl_setter._controller.connected


def test_on_ctrl_finished_zero_applied_then_disconnects(ctrl_setter):
    """Check the setter disconnects after the deferred zero was applied."""
    ctrl = _FakeController()
    ctrl_setter._controller = ctrl

    ctrl_setter._on_ctrl_finished(busy=False)

    assert not ctrl_setter.busy
    assert not ctrl.connected


def test_on_energy_changed_when_busy(mocker, ctrl_setter):
    """Check energy change queued when the setter is busy."""
    mock_set_energy = mocker.patch.object(ctrl_setter, '_set_energy')
    ctrl_setter.setChecked(True)
    ctrl_setter.busy = True
    ctrl_setter.energy_input.setValue(75.0)

    ctrl_setter._on_energy_changed()

    # pylint: disable-next=magic-value-comparison
    assert ctrl_setter._pending_energy == 75.0
    mock_set_energy.assert_not_called()


@parametrize('signal', ['editingFinished', 'stepped'])
def test_on_energy_changed_sets_energy(mocker, ctrl_setter, signal):
    """Check energy change triggers set_energy when idle."""
    mock_set_energy = mocker.patch.object(ctrl_setter, '_set_energy')
    ctrl_setter.setChecked(True)
    ctrl_setter.energy_input.setValue(50.0)
    getattr(ctrl_setter.energy_input, signal).emit()

    mock_set_energy.assert_called_once_with(50.0)


def test_on_energy_changed_when_not_setting(mocker, ctrl_setter):
    """Check energy change ignored when not setting energy."""
    ctrl_setter.setChecked(False)
    mock_set_energy = mocker.patch.object(ctrl_setter, '_set_energy')

    ctrl_setter._on_energy_changed()

    mock_set_energy.assert_not_called()


def test_on_error_checked_tries_zero(mocker, ctrl_setter):
    """Check an error while active first tries to set zero energy."""
    ctrl_setter.setChecked(True)
    ctrl_setter.busy = True
    ctrl_setter.error_occurred = _FakeSignal()
    ctrl = ctrl_setter._controller
    mock_set_energy = mocker.spy(ctrl, 'set_energy')

    ctrl_setter._on_error((2000, 'test error'))

    assert ctrl_setter.error_occurred.emitted == 1
    assert not ctrl_setter.isChecked()
    mock_set_energy.assert_called_once_with(0.0, 0, trigger_meas=False)
    assert ctrl_setter._controller is ctrl


def test_on_error_unchecked_releases(mocker):
    """Check an error while zeroing releases the controller."""
    setter = EnergySetter()
    setter.error_occurred = _FakeSignal()
    ctrl = _FakeController()
    setter._controller = ctrl
    setter.busy = True
    setter._pending_energy = 0.0
    mock_flush = mocker.patch.object(setter, '_flush')

    setter._on_error((2000, 'test error'))

    assert setter.error_occurred.emitted == 1
    mock_flush.assert_not_called()
    assert not setter.busy
    assert setter._pending_energy is None
    assert not setter.has_controller
    assert not ctrl.connected


def test_on_set_energy_toggled_missing_file(tmp_path):
    """Check error emitted when path file is missing."""
    setter = EnergySetter()
    setter.path = tmp_path / 'nonexistent.ini'
    setter.error_occurred = _FakeSignal()

    setter._on_set_energy_toggled(True)

    assert not setter.isChecked()
    assert setter.error_occurred.emitted == 1


def test_on_set_energy_toggled_no_path():
    """Check error emitted when toggling without path."""
    setter = EnergySetter()
    setter.path = None
    setter.error_occurred = _FakeSignal()

    setter._on_set_energy_toggled(True)

    assert not setter.isChecked()
    assert setter.error_occurred.emitted == 1


def test_on_set_energy_toggled_ctrl_creation_failed_unchecks(mocker, setter):
    """Check group box is reset when controller creation fails."""
    setter.error_occurred = _FakeSignal()
    mocker.patch.object(setter, '_get_controller', return_value=None)

    setter.setChecked(True)

    assert not setter.isChecked()
    assert not setter.error_occurred.emitted


def test_on_set_energy_toggled_ctrl_load_failed_unchecks(mocker, setter):
    """Check group box reset when controller loading fails."""
    setter.error_occurred = _FakeSignal()
    mocker.patch.object(setter, '_make_controller',
                        side_effect=ValueError('test'))

    setter.setChecked(True)

    assert not setter.isChecked()
    assert setter.error_occurred.emitted == 1


def test_on_set_energy_toggled_unchecked_while_busy_queues_zero(ctrl_setter):
    """Check that unchecking while busy defers the zeroing."""
    ctrl_setter.busy = True
    ctrl_setter.setChecked(True)

    ctrl_setter.setChecked(False)

    # pylint: disable-next=use-implicit-booleaness-not-comparison-to-zero
    assert ctrl_setter._pending_energy == 0.0
    # pylint: disable-next=use-implicit-booleaness-not-comparison-to-zero
    assert ctrl_setter.energy_input.value() == 0.0


def test_on_set_energy_toggled_unchecked_sets_zero(mocker, ctrl_setter):
    """Check that unchecking sets energy to zero."""
    mock_set_energy = mocker.patch.object(ctrl_setter, '_set_energy')
    ctrl_setter.setChecked(True)

    ctrl_setter.energy_input.setValue(50.0)
    ctrl_setter.energy_input.editingFinished.emit()
    mock_set_energy.assert_called_with(50.0)

    ctrl_setter.setChecked(False)
    mock_set_energy.assert_called_with(0.0)

    # pylint: disable-next=use-implicit-booleaness-not-comparison-to-zero
    assert ctrl_setter.energy_input.value() == 0.0


def test_on_timeout(mocker):
    """Check timeout handler emits timeout error."""
    setter = EnergySetter()
    setter.error_occurred = _FakeSignal()
    mock_on_error = mocker.patch.object(setter, '_on_error')

    setter._on_timeout()

    mock_on_error.assert_called_once()


def test_path_setter_cleans_up_controller(mocker, setter, tmp_path):
    """Check controller is cleaned up when path changes."""
    old_ctrl = _FakeController()
    setter._controller = old_ctrl
    mock_cleanup = mocker.patch.object(setter, 'cleanup_controller')

    setter.path = tmp_path / 'new_controller.ini'

    mock_cleanup.assert_called_once()


def test_path_setter_same_path_keeps_controller(ctrl_setter):
    """Check re-assigning the same path does not switch setting off."""
    ctrl_setter.setChecked(True)
    ctrl = ctrl_setter._controller

    ctrl_setter.path = str(ctrl_setter.path)

    assert ctrl_setter.isChecked()
    assert ctrl_setter._controller is ctrl
    assert ctrl.connected


def test_set_enabled_with_checked_checkbox(ctrl_setter):
    """Check energy input enabled when setter is checked."""
    ctrl_setter.setChecked(True)

    ctrl_setter.setEnabled(True)

    assert ctrl_setter.isEnabled()
    assert ctrl_setter.energy_input.isEnabled()


def test_set_enabled_with_path(setter):
    """Check setEnabled enables when path exists."""
    setter.setEnabled(False)

    assert not setter.isEnabled()

    setter.setEnabled(True)

    assert setter.isEnabled()
    assert not setter.energy_input.isEnabled()


def test_set_enabled_without_path():
    """Check setEnabled disables when no path."""
    setter = EnergySetter()
    setter.path = None

    setter.setEnabled(True)

    assert not setter.isEnabled()
    assert not setter.energy_input.isEnabled()


def test_set_energy_no_controller(mocker):
    """Check set_energy handles missing controller."""
    setter = EnergySetter()
    setter._controller = None
    mock_set_checked = mocker.patch.object(setter, 'setChecked')

    setter._set_energy(50.0)

    assert not setter.busy
    mock_set_checked.assert_called_once_with(False)


def test_set_energy_starts_timeout(mocker):
    """Check set_energy starts timeout timer."""
    setter = EnergySetter()
    setter._controller = _FakeController()
    mock_timeout_timer = mocker.patch.object(setter, '_timeout_timer')

    setter._set_energy(50.0)

    assert setter.busy
    mock_timeout_timer.start.assert_called_once()
