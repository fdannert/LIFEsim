import sys
import types

# `planets` (used only by SourceConfig.planet_solar_system) downloads JPL kernels when it is
# imported. Where that is not possible (offline, restricted network), put in a stub so that
# `lifesim.analysis.etc` can still be imported by the tests.
try:
    import planets  # noqa: F401
except Exception:
    sys.modules['planets'] = types.ModuleType('planets')
