"""Tests for module hardwarebase of viperleed.gui.measure."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2025-10-13'
__license__ = 'GPLv3+'

import abc
import types

import pytest

from viperleed.gui.measure.hardwarebase import Version
from viperleed.gui.measure.hardwarebase import class_from_name
from viperleed.gui.measure.hardwarebase import get_devices
from viperleed.gui.measure.hardwarebase import import_with_sub_modules


_DUMMY_NAME = 'DummyA'
_DUMMY_INFO = 'device_a'

with_fake_pkg = pytest.mark.usefixtures('fake_pkg')


def in_module(module):
    """Register a class to belong to a module."""
    def _register_cls(cls):
        cls.__module__ = module.__name__
        setattr(module, cls.__name__, cls)
        return cls
    return _register_cls


@pytest.fixture(name='fake_pkg')
def fixture_fake_pkg(mocker):
    """Create a fake package structure like:
    fakepkg/
        sub_a.py
    and mock sys.modules and pkgutil.iter_modules so that
    import_with_sub_modules and related functions can discover them.
    """
    base = 'fakepkg'
    full_base = f'viperleed.gui.measure.{base}'

    pkg = types.ModuleType(base)
    pkg.__path__ = ['dummy_path']
    pkg.__package__ = full_base

    mocker.patch.dict('sys.modules', {base: pkg, full_base: pkg})
    submodules = {}

    def add_submodule(name, module):
        """Add submodule to fake package."""
        mocker.patch.dict('sys.modules', {f'{base}.{name}': module,
                                          f'{full_base}.{name}': module})
        submodules[name] = module

    # Mock pkgutil.iter_modules to reflect whatever submodules exist.
    def fake_iter_modules(_):
        """Iterate through fake modules."""
        return [types.SimpleNamespace(name=n) for n in submodules]

    mocker.patch('pkgutil.iter_modules', side_effect=fake_iter_modules)

    pkg.add_submodule = add_submodule
    pkg.submodules = submodules

    # Define submodule containing a class DummyA.
    sub_a = types.ModuleType('fakepkg.sub_a')
    in_module(sub_a)(type(_DUMMY_NAME, (), {}))
    pkg.add_submodule('sub_a', sub_a)
    return pkg


class TestImportWithSubModules:
    """Tests for the import_with_submodules iterator."""

    def test_invalid_import(self, mocker):
        """Test import error."""
        mocker.patch('importlib.import_module', side_effect=ImportError)
        with pytest.raises(AttributeError):
            _ = list(import_with_sub_modules('nonexistent'))

    @with_fake_pkg
    def test_yield_main_and_submodule(self):
        """Test import of package and submodule."""
        names = [m.__name__ for m in import_with_sub_modules('fakepkg')]
        expect_names = [
            'fakepkg',        # First the top-level module
            'fakepkg.sub_a',  # Then all its submodules
            ]
        assert names == expect_names

    def test_yield_module_only(self, fake_pkg):
        """Test import of single module."""
        delattr(fake_pkg, '__path__')
        names = [m.__name__ for m in import_with_sub_modules('fakepkg')]
        expect_names = ['fakepkg',]
        assert names == expect_names

    def test_yield_recursive(self, fake_pkg, mocker):
        """Test recursive import of modules."""
        sub_a = fake_pkg.submodules['sub_a']
        sub_a.__path__ = ['dummy_sub_path']
        sub_a.__package__ = 'fakepkg.sub_a'
        nested = types.ModuleType('fakepkg.sub_a.nested_sub')
        fake_pkg.add_submodule('sub_a.nested_sub', nested)

        mocker.patch(
            'pkgutil.iter_modules',
            side_effect=[
                [types.SimpleNamespace(name='sub_a')],
                [types.SimpleNamespace(name='nested_sub')]
                ],
            )

        names = [m.__name__ for m in import_with_sub_modules('fakepkg',
                                                             recursive=True)]
        expect_names = [
            'fakepkg',
            'fakepkg.sub_a',
            'fakepkg.sub_a.nested_sub',   # Recursively imported module
            ]
        assert names == expect_names


class TestClassFromName:
    """Tests for the class_from_name function."""

    @with_fake_pkg
    def test_find_class(self):
        """Test finding class."""
        cls = class_from_name('fakepkg', _DUMMY_NAME)
        assert cls.__name__ == _DUMMY_NAME

    @with_fake_pkg
    def test_no_class_found(self):
        """Test finding class failure."""
        with pytest.raises(ValueError):
            class_from_name('fakepkg', 'NotExist')

    def test_duplicate_classes(self, fake_pkg):
        """Test duplicate class declaration."""
        # Add submodule that defines another DummyA
        sub_b = types.ModuleType('fakepkg.sub_b')
        in_module(sub_b)(type(_DUMMY_NAME, (), {}))
        fake_pkg.add_submodule('sub_b', sub_b)

        with pytest.raises(RuntimeError):
            class_from_name('fakepkg', _DUMMY_NAME)

    def test_imported_class_does_not_count_as_duplicate(self, fake_pkg):
        """Test reimport of class."""
        # Import DummyA from sub_a into sub_b
        sub_a = fake_pkg.submodules['sub_a']
        sub_b = types.ModuleType('fakepkg.sub_b')

        # Re-export DummyA (imported reference)
        imported_cls = getattr(sub_a, _DUMMY_NAME)
        setattr(sub_b, _DUMMY_NAME, imported_cls)
        fake_pkg.add_submodule('sub_b', sub_b)

        cls = class_from_name('fakepkg', _DUMMY_NAME)
        assert cls is imported_cls
        assert cls.__module__ == sub_a.__name__


class TestGetDevices:
    """Tests for the get_devices function."""

    def test_get_device(self, fake_pkg):
        """Test getting devices."""
        driver_a = types.ModuleType('fakepkg.driver_a')

        class DummyDeviceInfo:  # pylint: disable=too-few-public-methods
            """Dummy device info."""
            def __init__(self, name):
                """Init dummy device info."""
                self.unique_name = name

        @in_module(driver_a)
        class DummyDevice:      # pylint: disable=too-few-public-methods
            """Dummy dwevice."""
            def list_devices(self):
                """Dummy list devices."""
                return [DummyDeviceInfo(_DUMMY_INFO)]
        fake_pkg.add_submodule('driver_a', driver_a)

        devices = get_devices('fakepkg')
        assert len(devices) == 1
        assert _DUMMY_INFO in devices
        cls, dev = devices[_DUMMY_INFO]
        assert cls is DummyDevice
        assert dev.unique_name == _DUMMY_INFO

    def test_ignore_non_device_classes(self, fake_pkg):
        """Test ignoring non-devices and abstract classes."""
        sub = types.ModuleType('fakepkg.drivers')

        # Add abstract class with list_devices. 'DummyA' already is
        # a non-abstract class without 'list_devices', so we do not
        # need to add a non-device class.
        @in_module(sub)
        # pylint: disable-next=too-few-public-methods, unused-variable
        class AbstractDevice(metaclass=abc.ABCMeta):
            """Dummy device ABC."""
            @abc.abstractmethod
            def list_devices(self):
                """Dummy list devices."""
        fake_pkg.add_submodule('drivers', sub)

        devices = get_devices('fakepkg')
        assert not devices


class TestVersion:
    """Tests for the Version class."""

    _given_parts = {  # version: str(Version(version))
        '2': '2',
        '0.0': '0.0',
        '1.0': '1.0',
        '0.10': '0.10',
        '0.10.0': '0.10.0',
        '1.2.3': '1.2.3',
        'v0.11': '0.11',
        }

    @pytest.mark.parametrize('version', ('2', '1.0', '0.10', '1.2.0'))
    def test_copy_keeps_given_parts(self, version):
        """Check that a Version made from a Version has the same parts."""
        original = Version(version)
        copied = Version(original)
        assert copied == original
        assert str(copied) == str(original)

    @pytest.mark.parametrize('version,part', (('1', 'minor'),
                                              ('1.2', 'patch')))
    def test_missing_part_raises(self, version, part):
        """Check that accessing a part that was not given fails."""
        with pytest.raises(RuntimeError):
            getattr(Version(version), part)

    @pytest.mark.parametrize('patch', (0, 3))
    def test_patch_without_minor_raises(self, patch):
        """Check that a patch cannot be given without a minor."""
        with pytest.raises(ValueError):
            Version(1, patch=patch)

    @pytest.mark.parametrize('version,expect', _given_parts.items(),
                             ids=_given_parts)
    def test_str_keeps_given_parts(self, version, expect):
        """Check that zero parts are kept, and missing ones are not added."""
        assert str(Version(version)) == expect

    @pytest.mark.parametrize('version', ('0.0', '1.0', '0.11'))
    def test_str_round_trip(self, version):
        """Check that a Version made from its str has the same minor."""
        original = Version(version)
        restored = Version(str(original))
        assert restored == original
        assert restored.minor == original.minor

    @pytest.mark.parametrize('version', ('0.0', '1.0', '0.0.0'))
    def test_zero_minor(self, version):
        """Check that a zero minor is a minor."""
        # pylint: disable-next=use-implicit-booleaness-not-comparison-to-zero
        assert Version(version).minor == 0

    def test_zero_minor_from_int(self):
        """Check that a zero minor given as an int is a minor."""
        version = Version(1, 0)
        # pylint: disable-next=use-implicit-booleaness-not-comparison-to-zero
        assert version.minor == 0
        assert str(version) == str(Version('1.0'))

    def test_zero_patch(self):
        """Check that a zero patch is a patch."""
        # pylint: disable-next=use-implicit-booleaness-not-comparison-to-zero
        assert Version('1.2.0').patch == 0
