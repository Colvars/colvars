import os
import sys
from pathlib import Path

import pytest

JAX_DIR = Path(__file__).resolve().parents[1]

# Without an installed package, test the source tree and the library in build/
if "COLVARS_JAX_INSTALLED" not in os.environ:
    sys.path.insert(0, str(JAX_DIR / "python"))
    os.environ.setdefault("COLVARS_JAX_LIBRARY", str(JAX_DIR / "build" / "libcolvars_jax.so"))
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import jax  # noqa: E402

jax.config.update("jax_enable_x64", True)


def _devices():
    devices = [jax.devices("cpu")[0]]
    try:
        devices.append(jax.devices("cuda")[0])
    except RuntimeError:
        pass
    return devices


@pytest.fixture(params=_devices(), ids=lambda d: d.platform)
def device(request):
    with jax.default_device(request.param):
        yield request.param
