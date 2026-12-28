import unittest
import numpy as np
from rdmodel import Oregonator, Turing, Grid, laplacian, solve
from rdmodel.solver import initial_fields, diffusion_dt_limit
from rdmodel.stability import turing_conditions, dispersion, discrete_modes


class NumericalTests(unittest.TestCase):
    def test_diffusion_constant_and_conservation(self):
        g = Grid(17, 11, 1., 2.)
        self.assertTrue(np.allclose(laplacian(np.ones(g.shape), g), 0))
        z = np.random.default_rng(1).normal(size=g.shape)
        self.assertAlmostEqual(laplacian(z, g).sum(), 0, places=9)

    def test_cosine_mode_spatial_convergence(self):
        errors = []
        for n in (16, 32, 64):
            g = Grid(n, n)
            x = (np.arange(n)+.5)*g.dx
            z = np.broadcast_to(np.cos(np.pi*x), g.shape)
            errors.append(np.max(abs(laplacian(z, g)+np.pi**2*z)))
        self.assertTrue(all(a/b > 3.8 for a, b in zip(errors, errors[1:])))

    def test_equilibria_and_jacobians(self):
        for m in (Oregonator(), Turing()):
            eq = m.equilibrium()
            np.testing.assert_allclose(m.reaction(*eq), 0, atol=1e-12)
            eps = 1e-6
            numeric = np.column_stack([(np.array(m.reaction(*(eq+eps*d)))-
                                        np.array(m.reaction(*(eq-eps*d))))/(2*eps)
                                       for d in np.eye(2)])
            np.testing.assert_allclose(m.jacobian(), numeric, rtol=1e-6, atol=1e-7)

    def test_fixed_point_and_seed(self):
        g = Grid(12, 12)
        for m in (Oregonator(), Turing()):
            z = np.broadcast_to(m.equilibrium()[:,None,None], (2,*g.shape))
            t, result = list(solve(m,g,z,.001,.0105,20))[-1]
            self.assertAlmostEqual(t,.0105)
            np.testing.assert_allclose(result,z,atol=1e-12)
            np.testing.assert_array_equal(initial_fields(m,g), initial_fields(m,g))

    def test_exact_final_time(self):
        g = Grid(4, 4)
        m = Turing()
        z = initial_fields(m, g)
        for duration in (0., 1e-16, .0100000000000001, .0105):
            frames = list(solve(m, g, z, .001, duration, 100))
            self.assertEqual(frames[-1][0], duration)
            self.assertEqual(len(frames), 1 if duration == 0 else 2)

    def test_diffusion_limit(self):
        g = Grid(50, 50)
        m = Turing()
        with self.assertRaises(ValueError):
            list(solve(m,g,initial_fields(m,g),2*diffusion_dt_limit(g,m),.2))

    def test_stability(self):
        self.assertTrue(turing_conditions(Turing())["turing_unstable"])
        self.assertFalse(turing_conditions(Oregonator())["turing_unstable"])
        k2, growth = discrete_modes(Turing(), Grid(50,50))
        self.assertEqual(k2[0,0],0)
        self.assertGreater(growth.max(),0)
        self.assertLess(dispersion(Turing(),0).real.max(),0)

    def test_euler_temporal_convergence(self):
        m, g = Turing(), Grid(12,12)
        z = initial_fields(m,g)
        def final(dt):
            return list(solve(m,g,z,dt,.1,100000))[-1][1]
        ref = final(.000125)
        errors = [np.linalg.norm(final(dt)-ref) for dt in (.004,.002,.001)]
        self.assertTrue(all(a/b > 1.8 for a,b in zip(errors, errors[1:])))


if __name__ == "__main__":
    unittest.main()
