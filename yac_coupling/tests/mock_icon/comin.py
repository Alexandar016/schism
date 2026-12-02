"""A minimal stand-in for ComIn's Python module ``comin``, enough to run
schism_comin_plugin.py without ICON. It offers the calls the plugin uses,
implemented on plain numpy arrays that mock_icon.py fills.

The names and shapes follow ComIn's python_adapter (comin.py): entry points
are objects that register a callback when used as a decorator, variables
have ``to_3d``, ``dim_semantics`` and ``descriptor``.
"""
import types

import numpy as np

COMIN_FLAG_READ = 1
COMIN_FLAG_WRITE = 2
COMIN_DIM_SEMANTICS_NPROMA = 1
COMIN_DIM_SEMANTICS_BLOCK = 2
COMIN_DIM_SEMANTICS_LEVEL = 3

_options = ""
_rank = 0
_callbacks = {}      # entry point name -> [functions]
_variables = {}      # name -> numpy array (nproma, [1,] nblks)
_global = types.SimpleNamespace(yac_instance_id=-1)
_domain = types.SimpleNamespace(cells=types.SimpleNamespace(ncells=0))
_timestep = 400.0
_datetime = "mock"


class entry_point:
    def __init__(self, name):
        self.name = name

    def __call__(self, function):
        _callbacks.setdefault(self.name, []).append(function)
        return function

    def __index__(self):
        return hash(self.name) % 1000


_EP_NAMES = ["EP_SECONDARY_CONSTRUCTOR", "EP_ATM_CPL_DEFCOMP_BEFORE",
             "EP_ATM_CPL_DEFCOMP_AFTER", "EP_ATM_CPL_SYNCDEF_BEFORE",
             "EP_ATM_TIMELOOP_START", "EP_ATM_PHYSICS_BEFORE",
             "EP_ATM_OCEAN_BEFORE", "EP_ATM_TIMELOOP_END",
             "EP_ATM_MICROPHYSICS_AFTER", "EP_ATM_PHYSICS_AFTER"]
for _name in _EP_NAMES:
    globals()[_name] = entry_point(_name)


class plugin_info:
    @property
    def args(self):
        import shlex
        return shlex.split(_options)[1:]


class variable:
    def __init__(self, name, array, levels):
        self._name, self._array, self._levels = name, array, levels

    @property
    def to_3d(self):
        return self._array

    @property
    def dim_semantics(self):
        if self._levels:
            return [COMIN_DIM_SEMANTICS_NPROMA, COMIN_DIM_SEMANTICS_LEVEL,
                    COMIN_DIM_SEMANTICS_BLOCK]
        return [COMIN_DIM_SEMANTICS_NPROMA, COMIN_DIM_SEMANTICS_BLOCK]

    @property
    def descriptor(self):
        return (self._name, 1)


def current_get_plugin_info():
    return plugin_info()


def parallel_get_host_mpi_rank():
    return _rank


def descrdata_get_global():
    return _global


def descrdata_get_domain(jg):
    return _domain


def descrdata_get_timesteplength(jg):
    return _timestep


def current_get_datetime():
    return _datetime


def var_list():
    return [(name, 1) for name in _variables]


def var_get(entry_points, descriptor, flag):
    name, _ = descriptor
    array = _variables[name]
    return variable(name, array, array.ndim == 3)


# --- used by mock_icon.py only -------------------------------------------

def _run(entry_point_name):
    for function in _callbacks.get(entry_point_name, []):
        function()
