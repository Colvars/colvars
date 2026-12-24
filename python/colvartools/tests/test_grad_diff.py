import unittest
import numpy as np
from colvartools.colvars_grid import colvars_grid

class TestNumericalGradient(unittest.TestCase):

    def make_grid(self, dim, nx, dx, pbc):
        grid = colvars_grid()
        grid.dim = dim
        grid.nx = nx
        grid.dx = dx
        grid.xmin = [0.0] * dim
        grid.pbc = pbc
        grid.nsets = 1
        grid.nframes = 1
        grid.filenames = "test_run"
        grid.histdata = [[]]
        return grid

    def test_1d_quadratic_exact(self):
        """ 1D TEST: y = x^2 (Exact for midpoint finite diff) """
        nx, dx = [20], [0.5]
        grid = self.make_grid(dim=1, nx=nx, dx=dx, pbc=[False])

        x_coords = np.linspace(0, nx[0]*dx[0], nx[0], endpoint=False)
        grid.histdata[0].append(x_coords**2)

        grad = grid.numerical_gradient()

        self.assertEqual(grad.nx[0], nx[0] - 1)

        # Verify Math (derivative at midpoints)
        x_mids = x_coords[:-1] + 0.5 * dx[0]
        expected = 2 * x_mids

        np.testing.assert_allclose(grad.histdata[0][0], expected, err_msg="1D Quadratic failed")

    def test_2d_pbc_trigonometric(self):
        """ 2D TEST: f(x,y) = sin(x) + cos(y) on a 2*pi box """
        nx = [50, 50]
        # Set box size to exactly 2*pi so the function wraps perfectly
        L = 2 * np.pi
        dx = [L / n for n in nx]

        grid = self.make_grid(dim=2, nx=nx, dx=dx, pbc=[True, True])

        x = np.linspace(0, L, nx[0], endpoint=False)
        y = np.linspace(0, L, nx[1], endpoint=False)
        X, Y = np.meshgrid(x, y, indexing='ij')

        data = np.sin(X) + np.cos(Y)
        grid.histdata[0].append(data.flatten())

        grad = grid.numerical_gradient()

        self.assertEqual(grad.nx, nx)

        # Analytical deriv must be checked at the staggered grid points (x + dx/2)
        X_shifted = X + 0.5*dx[0]
        Y_shifted = Y + 0.5*dx[1]

        expected_gx = np.cos(X_shifted).flatten()
        expected_gy = -np.sin(Y_shifted).flatten()

        # Finite difference of Trig functions is approximate, use loose tolerance
        np.testing.assert_allclose(grad.histdata[0][0], expected_gx, rtol=0.01, atol=0.01)
        np.testing.assert_allclose(grad.histdata[1][0], expected_gy, rtol=0.01, atol=0.01)

    def test_3d_mixed_physics(self):
        """
        3D TEST: Mixed Boundaries.
        f(x,y,z) = cos(x) + sin(y) + z^2

        X: Periodic (Cos)
        Y: Periodic (Sin)
        Z: Open (Quadratic)
        """
        nx = [40, 40, 20]

        # Setup dimensions: X,Y are 2pi. Z is arbitrary (0 to 10).
        Lx, Ly = 2 * np.pi, 2 * np.pi
        dx_val, dy_val, dz_val = Lx / nx[0], Ly / nx[1], 0.5
        dx = [dx_val, dy_val, dz_val]

        # X/Y are Periodic, Z is Open
        grid = self.make_grid(dim=3, nx=nx, dx=dx, pbc=[True, True, False])

        x = np.linspace(0, Lx, nx[0], endpoint=False)
        y = np.linspace(0, Ly, nx[1], endpoint=False)
        z = np.linspace(0, nx[2]*dz_val, nx[2], endpoint=False)
        X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

        # Create mixed data: Trig on X/Y, Quad on Z
        data = np.cos(X) + np.sin(Y) + Z**2
        grid.histdata[0].append(data.flatten())

        grad = grid.numerical_gradient()

        # Check Topology (Z shrinks by 1)
        self.assertEqual(grad.nx, [40, 40, 19])

        # Prepare Shifted Coordinates for analytical check
        # Note: Z shrinks, so we take the first N-1 points of Z coords + half bin
        X_s = X[:, :, :-1] + 0.5*dx[0]
        Y_s = Y[:, :, :-1] + 0.5*dx[1]
        Z_s = Z[:, :, :-1] + 0.5*dx[2]

        # Analytical Gradients
        # d/dx(cos x) = -sin x
        # d/dy(sin y) = cos y
        # d/dz(z^2)   = 2z
        exp_gx = -np.sin(X_s)
        exp_gy = np.cos(Y_s)
        exp_gz = 2 * Z_s

        # 1. Verify Periodic Dimensions (Approximate)
        # We verify the FULL array, including the boundaries.
        flat_gx = grad.histdata[0][0]
        flat_gy = grad.histdata[1][0]

        np.testing.assert_allclose(flat_gx, exp_gx.flatten(), rtol=0.01, atol=0.01, err_msg="3D Periodic X failed")
        np.testing.assert_allclose(flat_gy, exp_gy.flatten(), rtol=0.01, atol=0.01, err_msg="3D Periodic Y failed")

        # 2. Verify Open Dimension (Exact)
        # Finite difference of z^2 is exactly 2z at midpoint
        flat_gz = grad.histdata[2][0]

        np.testing.assert_allclose(flat_gz, exp_gz.flatten(), err_msg="3D Open Z failed (Should be exact)")

if __name__ == '__main__':
    unittest.main()