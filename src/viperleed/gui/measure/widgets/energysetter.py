"""Module energysetter of viperleed.gui.measure.widgets.

Defines the EnergySetter widget for setting LEED energy without
starting a measurement.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-07-31'
__license__ = 'GPLv3+'

import configparser
from pathlib import Path

from PyQt5 import QtCore as qtc
from PyQt5 import QtWidgets as qtw

from viperleed.gui.measure import hardwarebase as base
from viperleed.gui.measure.classes.settings import SettingsError
from viperleed.gui.measure.classes.settings import ViPErLEEDSettings
from viperleed.gui.measure.widgets.spinboxes import SteppingDoubleSpinBox
from viperleed.gui.widgets.lib import AllGUIFonts


class EnergySetterErrors(base.ViPErLEEDErrorEnum):
    """Class for errors occurring in the EnergySetter widget."""

    NO_CONTROLLER = (2000, 'No controller configured. Please select one '
                     'from the "Devices" menu using "Select default '
                     'controller...".')
    SETTINGS_FILE_MISSING = (2001, 'The controller settings file no '
                             'longer exists:\n{}\nPlease select a new'
                             ' controller from the "Devices" menu.')
    CONTROLLER_LOAD_FAILED = (2002, 'Could not load the last used '
                              'controller:\n{}')
    CONTROLLER_CONNECTION_FAILED = (2003, 'Could not connect to the '
                                    'controller. Please check that the '
                                    'device is available.')
    SET_ENERGY_TIMEOUT = (2004, 'No response from controller. Check '
                          'connection.')


class EnergySetter(qtw.QGroupBox):
    """Widget for setting LEED energies without data acquisition.

    This widget provides a checkable group box and an energy input
    field that allow users to set the beam energy. Checking the group
    box title enables energy setting.
    """

    # Emitted whenever an error has been detected. Contains
    # information about the error in the form (code, message).
    error_occurred = qtc.pyqtSignal(tuple)
    # Emitted whenever the busy state of the setter changes.
    # Contains the new busy state of the setter.
    busy_changed = qtc.pyqtSignal(bool)
    # Emitted after the controller has been disconnected.
    controller_released = qtc.pyqtSignal()

    def __init__(self, **kwargs):
        """Initialize the EnergySetter widget."""
        super().__init__(**kwargs)
        self.energy_input = SteppingDoubleSpinBox()
        # Path to the settings of the controller
        # that is supposed to set the energy.
        self._path = None
        # Controller object that sets the energy. None
        # whenever no controller holds the serial port.
        self._controller = None
        # The last controller that was released. Kept alive on
        # purpose: after a disconnect, its serial may still deliver
        # events (e.g., a second errorOccurred). Freeing the C++
        # object then would crash the GUI.
        self._released_controller = None
        # Controllers found by the device detection, in the form
        # {name: (cls, device_info)}. Used to find out the port
        # of the controller without probing all serial ports.
        self._detected_controllers = {}
        # The enabled state last requested via setEnabled. It is
        # applied only when the widget may actually be enabled.
        self._enable_requested = False
        # Tracks if the EnergySetter is busy setting an energy.
        self._busy = False
        # Stores the last requested energy if setting
        # the energy was not possible at that time.
        self._pending_energy = None

        self._timeout_timer = qtc.QTimer(self)
        self._timeout_timer.setSingleShot(True)
        self._timeout_timer.setInterval(5000)

        self._compose()
        self._connect()

    @property
    def busy(self):
        """Return whether an operation is in flight."""
        return self._busy

    @busy.setter
    def busy(self, is_busy):
        """Set the in-flight state, emitting busy_changed on change.

        Parameters
        ----------
        is_busy : bool
            True if the setter is busy setting an energy.

        Emits
        -----
        busy_changed
            If the busy state of the instance changed.
        """
        was_busy = self.busy
        is_busy = bool(is_busy)
        self._busy = is_busy
        if was_busy != is_busy:
            self.busy_changed.emit(self.busy)

    @property
    def detected_controllers(self):
        """Return the controllers found by the device detection."""
        return self._detected_controllers

    @detected_controllers.setter
    def detected_controllers(self, controllers):
        """Store the controllers found by the device detection.

        Parameters
        ----------
        controllers : dict
            Keys are device names, values are tuples (cls, info),
            as returned by the device detection.
        """
        self._detected_controllers = dict(controllers or {})

    @property
    def has_controller(self):
        """Return whether a controller currently holds the serial port."""
        return self._controller is not None

    @property
    def path(self):
        """Return the path to the controller settings."""
        return self._path

    @path.setter
    def path(self, path):
        """Set the path to the controller."""
        new_path = Path(path) if path else None
        if new_path != self._path:
            self._path = new_path
            # Stop using the current controller. Its energy is
            # brought to zero before it is released.
            self._flush()
        self.setEnabled(True)
        self._update_hint()

    def cleanup_controller(self, ctrl=None):
        """Disconnect the active controller or a given one.

        Parameters
        ----------
        ctrl : ControllerABC, optional
            The controller to disconnect. If not given or if it is
            the active controller, the active controller is released
            and controller_released is emitted. Default is None.

        Emits
        -----
        controller_released
            If the active controller was released.
        """
        releasing_active = ctrl is None or ctrl is self._controller
        if releasing_active:
            ctrl = self._controller
        if not ctrl:
            return
        base.safe_disconnect(ctrl.error_occurred, self._on_error)
        base.safe_disconnect(ctrl.serial.busy_changed,
                             self._on_ctrl_finished)
        ctrl.disconnect_()
        # Do not let the object be garbage-collected right away: after
        # a disconnect, the serial can still deliver events (e.g., a
        # second errorOccurred) to it. Freeing the C++ object then
        # would crash the GUI. Keep it alive until the next release.
        self._released_controller = ctrl
        if releasing_active:
            self._controller = None
            self._update_enabled()  # Releasing is over
            self.controller_released.emit()

    def setEnabled(self, enable):   # pylint: disable=invalid-name
        """Switch enabled status of widgets.

        The widget stays disabled if there is no controller path,
        or while the previous controller is still releasing (i.e.,
        setting the energy to zero before disconnecting). In the
        latter case, the requested state is applied once releasing
        is over.

        Parameters
        ----------
        enable : bool
            The requested enabled state.
        """
        self._enable_requested = bool(enable)
        self._update_enabled()

    @qtc.pyqtSlot(float)
    def show_energy(self, energy):
        """Display an externally-driven energy value without setting it.

        Parameters
        ----------
        energy : float
            Energy value in eV to display.

        Returns
        -------
        None.
        """
        self.energy_input.setValue(energy)

    def _compose(self):
        """Set up the user interface."""
        self.setTitle('Set energy')
        self.setCheckable(True)
        # setCheckable(True) also checks the group box. Start
        # unchecked: no controller is active yet. (Signals are
        # not connected yet, so this does not set any energy.)
        self.setChecked(False)
        self.setFont(AllGUIFonts().buttonFont)

        layout = qtw.QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.energy_input.setDecimals(1)
        self.energy_input.setRange(0.0, 1000.0)
        self.energy_input.setSingleStep(0.5)
        self.energy_input.setValue(0.0)
        self.energy_input.setSuffix(' eV')
        self.energy_input.setFont(AllGUIFonts().buttonFont)
        layout.addWidget(self.energy_input)
        self.setLayout(layout)

        # Disable the whole group box: its children (the energy input)
        # are disabled automatically. A controller object for energy
        # setting still has to be created (i.e., a path has to be set).
        self.setEnabled(False)

    def _connect(self):
        """Connect internal signals and slots."""
        self.toggled.connect(self._on_set_energy_toggled)
        self.energy_input.editingFinished.connect(self._on_energy_changed)
        self.energy_input.stepped.connect(self._on_energy_changed)
        self._timeout_timer.timeout.connect(self._on_timeout)

    def _connect_controller(self, ctrl):
        """Attempt to connect the controller.

        Returns
        -------
        connected : bool
            True if the controller is connected.

        Emits
        -----
        EnergySetterErrors.CONTROLLER_CONNECTION_FAILED
            If connecting the controller failed.
        """
        ctrl.connect_()
        if not ctrl.connected:
            base.emit_error(self,
                            EnergySetterErrors.CONTROLLER_CONNECTION_FAILED)
            return False
        return True

    def _flush(self):
        """Switch off energy setting and release the controller.

        The controller is not disconnected right away. Unchecking
        first brings the energy back to zero, and the controller
        is released only once that is done (in _on_ctrl_finished)
        or if it fails (in _on_error).
        """
        if self.isChecked():
            # Drop any queued non-zero energy. Unchecking triggers
            # _on_set_energy_toggled(False), which sets the energy
            # to zero (or queues the zero, if busy).
            self._pending_energy = None
            self.setChecked(False)
            return
        if self.busy:
            # Already unchecked: the zero is either in flight or
            # queued in _pending_energy. Let it complete.
            return
        # Nothing in flight: release right away.
        self._pending_energy = None
        self.cleanup_controller()

    def _get_controller(self):
        """Create persistent controller instance.

        Returns
        -------
        ctrl : ControllerABC or None
            The controller instance, or None if creation failed.

        Emits
        -----
        EnergySetterErrors.CONTROLLER_LOAD_FAILED
            If making the controller or loading settings failed.
        EnergySetterErrors.CONTROLLER_CONNECTION_FAILED
            If connecting the controller failed.
        """
        # Create new controller instance. Do not add an option to keep a
        # controller object alive beyond unchecking of the EnergySetter
        # as establishing the connection is the main time cost.
        try:
            ctrl = self._make_controller()
        except (SettingsError, configparser.Error, ValueError) as exc:
            base.emit_error(self, EnergySetterErrors.CONTROLLER_LOAD_FAILED,
                            exc)
            return None

        # Connect the controller.
        base.safe_connect(ctrl.error_occurred, self._on_error)
        base.safe_connect(ctrl.serial.busy_changed,
                          self._on_ctrl_finished, type=qtc.Qt.QueuedConnection)
        if not self._connect_controller(ctrl):
            self.cleanup_controller(ctrl=ctrl)
            return None

        return ctrl

    def _get_controller_address(self, ctrl_cls, ctrl_settings):
        """Return the address of the used controller.

        The address is taken from the controllers already found by
        the device detection (see detected_controllers). Probing the
        serial ports here instead would block the GUI thread and
        could clash with a running device detection.

        Parameters
        ----------
        ctrl_cls : type
            Controller class.
        ctrl_settings : ViPErLEEDSettings
            The controller settings.

        Returns
        -------
        address : str
            The address to use for the controller. An empty string
            makes ControllerABC fall back on the value stored in
            ``controller/address``.
        """
        controller_name = ctrl_settings.get('controller', 'device_name',
                                            fallback=None)
        for cls, info in self._detected_controllers.values():
            if cls.__name__ != ctrl_cls.__name__:
                continue
            detected_name = info.more.get('name', '')
            if detected_name and detected_name == controller_name:
                return info.more.get('address', '')
        return ''

    def _make_controller(self):
        """Make and return a new controller.

        Returns
        -------
        ctrl : ControllerABC
            A controller capable of setting the energy.

        Raises
        ------
        SettingsError
            If the settings file cannot be read (e.g. the file
            is missing or corrupted).
        configparser.Error
            If the settings file can be read but is malformed or
            missing required data.
        ValueError
            If ctrl_cls_name was not found.
        """
        ctrl_settings = ViPErLEEDSettings()
        ctrl_settings.read(self.path)
        ctrl_cls_name = ctrl_settings.get('controller', 'controller_class')
        ctrl_settings.prepare_aliases(ctrl_cls_name)
        ctrl_cls = base.class_from_name('controller', ctrl_cls_name)
        address = self._get_controller_address(ctrl_cls, ctrl_settings)
        ctrl = ctrl_cls(settings=ctrl_settings, address=address,
                        sets_energy=True)
        return ctrl

    @qtc.pyqtSlot(bool)
    def _on_ctrl_finished(self, busy):
        """Clean up after energy has been set."""
        if busy:
            return
        self.busy = False
        self._timeout_timer.stop()

        # If the setter was switched off, the energy must be set to zero.
        if not self.isChecked():
            if self._pending_energy == 0.0:     # pylint: disable=C1805
                # The setter was un-toggled while an energy step
                # was in flight. Now set the energy to zero.
                self._pending_energy = None
                self._set_energy(0.0)
                return
            # Energy is zero, delete the controller.
            self.cleanup_controller()
            return

        # If a new energy value was queued during the operation, process it.
        if self._pending_energy is not None:
            energy = self._pending_energy
            self._pending_energy = None
            self._set_energy(energy)

    @qtc.pyqtSlot()
    def _on_energy_changed(self):
        """Handle energy value change."""
        if not self.isChecked():
            return

        if self.busy:
            self._pending_energy = self.energy_input.value()
            return

        self._set_energy(self.energy_input.value())

    @qtc.pyqtSlot(tuple)
    def _on_error(self, error_info):
        """Handle controller errors.

        Parameters
        ----------
        error_info : tuple

        Emits
        -----
        error_occurred
            With error_info on the error that occurred.
        """
        self.error_occurred.emit(error_info)
        # The operation in flight (if any) failed.
        self._timeout_timer.stop()
        self.busy = False
        if self.isChecked():
            # Make one attempt to bring the energy back to zero
            # before releasing the controller (via _flush).
            self._flush()
            return
        # Error while bringing the energy to zero (or while idle):
        # no point in trying again. Release the controller.
        self._pending_energy = None
        self.cleanup_controller()

    @qtc.pyqtSlot(bool)
    def _on_set_energy_toggled(self, checked):
        """Handle group box check state change.

        Parameters
        ----------
        checked : bool
            The checked state of the group box title.

        Emits
        -----
        EnergySetterErrors.NO_CONTROLLER
            If no ctrl path was given.
        EnergySetterErrors.SETTINGS_FILE_MISSING
            If the ctrl path does not point to a file.
        """
        if not checked:
            # Group box unchecked. If an energy step is in flight, defer
            # setting the energy to zero until the current energy step is
            # completed. Otherwise set the energy to zero.
            if self.busy:
                self._pending_energy = 0.0
            else:
                self._set_energy(0.0)
            self.energy_input.setValue(0.0)
            # Prevent re-checking while the controller still holds
            # the serial port: a new controller could not connect.
            self._update_enabled()
            return

        if not self.path:
            base.emit_error(self, EnergySetterErrors.NO_CONTROLLER)
            self._flush()
            return

        if not self.path.is_file():
            base.emit_error(self, EnergySetterErrors.SETTINGS_FILE_MISSING,
                            self.path)
            self._flush()
            return

        self._controller = self._get_controller()
        if self._controller is None:
            self._flush()

    @qtc.pyqtSlot()
    def _on_timeout(self):
        """Handle timeout.

        Emits
        -----
        EnergySetterErrors.SET_ENERGY_TIMEOUT
            When a timeout happened.
        """
        self._on_error(EnergySetterErrors.SET_ENERGY_TIMEOUT)

    def _set_energy(self, energy):
        """Set energy on the controller.

        Parameters
        ----------
        energy : float
            Energy value in eV.

        Returns
        -------
        None.
        """
        if self._controller is None:
            self.busy = False
            self.setChecked(False)
            return
        self.busy = True
        self._timeout_timer.start()
        self._controller.set_energy(energy, 0, trigger_meas=False)

    def _update_enabled(self):
        """Apply the requested enabled state, if currently allowed."""
        releasing = self.has_controller and not self.isChecked()
        super().setEnabled(self._enable_requested
                           and bool(self.path)
                           and not releasing)

    def _update_hint(self):
        """Update the tooltip of the EnergySetter widget."""
        if not self.path:
            self.setToolTip('Please select a controller in the '
                            '"Devices" menu to set an energy.')
        else:
            self.setToolTip('')
