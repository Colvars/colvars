"""Time per step of 2D ABF on two dihedrals, in a loop that does little else."""

import sys
import time
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from colvars_jax import Colvars  # noqa: E402

CONFIG = "colvarsTrajFrequency 0\n" + "".join(f"""
colvar {{
  name {name}
  width 5.0
  lowerBoundary -180
  upperBoundary 180
  dihedral {{
    group1 {{ atomNumbers {a} }}
    group2 {{ atomNumbers {b} }}
    group3 {{ atomNumbers {c} }}
    group4 {{ atomNumbers {d} }}
  }}
}}
""" for name, (a, b, c, d) in {"phi": (5, 7, 9, 15), "psi": (7, 9, 15, 17)}.items()) + """
abf {
  colvars phi psi
  fullSamples 200
}
"""

for n in (22, 20000):
    x0 = jnp.asarray(np.random.default_rng(0).normal(size=(n, 3)) * 3.0, jnp.float32)
    cv = Colvars(CONFIG, masses=np.full(n, 12.0), temperature=300.0, log_file="/dev/null")

    def plain(i, x):
        return x + 1e-5 * jnp.sin(x)

    def biased(i, x):
        return x + 1e-5 * (jnp.sin(x) + cv.forces(x, jnp.sin(x), step=i)[0])

    for name, body in (("plain", plain), ("colvars", biased)):
        loop = jax.jit(lambda x, i0: jax.lax.fori_loop(i0, i0 + 5000, body, x))
        jax.block_until_ready(loop(x0, 0))
        t = time.perf_counter()
        for k in range(1, 4):
            jax.block_until_ready(loop(x0, 5000 * k))
        print(f"{jax.devices()[0].platform} {n:6d} atoms {name:8s}"
              f"{(time.perf_counter() - t) / 15000 * 1e6:8.1f} us/step")
    cv.check()
