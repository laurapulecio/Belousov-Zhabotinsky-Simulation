import unittest
import numpy as np
from rdmodel import Oregonator,Turing,Grid,solve
from rdmodel.kinetics import KineticConstants,slow_manifold,full_rhs,integrate
from rdmodel.stability import discrete_modes


class KineticTests(unittest.TestCase):
    def test_historical_constants(self):
        m,e2=KineticConstants().dimensionless()
        self.assertAlmostEqual(m.epsilon,.05)
        self.assertAlmostEqual(e2,.1)
        self.assertAlmostEqual(m.q,.1)

    def test_reduction_identity(self):
        m=Oregonator()
        u,v=.3,.2
        rhs=full_rhs(m,.01,[u,v,slow_manifold(m,u,v)])
        np.testing.assert_allclose(rhs[:2],m.reaction(u,v),atol=1e-13)
        self.assertAlmostEqual(rhs[2],0)

    def test_reduction_converges(self):
        m=Oregonator();times=np.linspace(0,2,101);z=[.3,.2]
        reduced=integrate(m,times,z)
        errors=[]
        for e2 in (.01,.001,.0001):
            full=integrate(m,times,[*z,slow_manifold(m,*z)],e2)
            errors.append(np.linalg.norm(full[:2]-reduced))
        self.assertTrue(all(a>b*5 for a,b in zip(errors,errors[1:])))

    def test_linear_growth(self):
        m=Turing();g=Grid(20,20)
        k2,growth=discrete_modes(m,g);iy,ix=np.unravel_index(growth.argmax(),growth.shape)
        val,vec=np.linalg.eig(m.jacobian()-np.diag(m.diffusion)*k2[iy,ix])
        i=np.argmax(val.real)
        phi=np.cos(np.pi*ix*(np.arange(g.nx)+.5)/g.nx)[None,:]*np.cos(np.pi*iy*(np.arange(g.ny)+.5)/g.ny)[:,None]
        eq=m.equilibrium()[:,None,None];z=eq+1e-7*vec[:,i].real[:,None,None]*phi
        dt=.001;duration=.2
        y=list(solve(m,g,z,dt,duration,1000))[-1][1]
        measured=np.log(np.linalg.norm(y-eq)/np.linalg.norm(z-eq))/duration
        self.assertAlmostEqual(measured,np.log1p(dt*val[i].real)/dt,places=5)


if __name__=="__main__":
    unittest.main()
