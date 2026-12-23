#!/usr/bin/env python3
import contextlib,io,tempfile,unittest
from decimal import Decimal,localcontext
from pathlib import Path
import numpy as np
import pyvista as pv
import ringleb_test as ringleb


def decimal_state(x,y):
    with localcontext() as context:
        context.prec=65;x=Decimal(str(x));y=Decimal(str(y))
        def values(q):
            c=(1-q*q/5).sqrt();rho=c**5;J=1/c+1/(3*c**3)+1/(5*c**5)-((1+c)/(1-c)).ln()/2
            return c,rho,J,(x-J/2)**2+y*y-1/(4*rho*rho*q**4)
        lo=Decimal('.05');hi=Decimal('.9')
        for _ in range(210):
            q=(lo+hi)/2
            if values(q)[3]>0:hi=q
            else:lo=q
        q=(lo+hi)/2;c,rho,J,_=values(q);dx=x-J/2;distance=(dx*dx+y*y).sqrt()
        u=q*((1+dx/distance)/2).sqrt();v=q*((1-dx/distance)/2).sqrt();p=c**7/Decimal('1.4')
        return np.array([float(value) for value in [rho,rho*u,rho*v,p/Decimal('.4')+rho*q*q/2]])


class RinglebCheckerTests(unittest.TestCase):
    def test_inverse_matches_independent_high_precision(self):
        for x in [.5,.75,1.]:
            for y in [1.,1.25,1.5]:
                np.testing.assert_allclose(ringleb.exact(x,y)[0],decimal_state(x,y),rtol=0,atol=3e-15)

    def test_continuous_euler_residual_in_hodograph_coordinates(self):
        def data(q,theta):
            c=np.sqrt(1-q*q/5);rho=c**5;p=c**7/1.4
            J=1/c+1/(3*c**3)+1/(5*c**5)-np.arctanh(c)
            xy=np.array([np.cos(2*theta)/(2*rho*q*q)+J/2,np.sin(2*theta)/(2*rho*q*q)])
            u=q*np.cos(theta);v=q*np.sin(theta);E=p/.4+.5*rho*q*q
            flux=np.array([[rho*u,rho*u*u+p,rho*u*v,u*(E+p)],[rho*v,rho*u*v,rho*v*v+p,v*(E+p)]])
            return xy,flux
        for q,theta in [(.6,.5),(.7,.4),(.8,.6)]:
            h=1e-30;first=data(q+1j*h,theta);second=data(q,theta+1j*h)
            J=np.column_stack((first[0].imag/h,second[0].imag/h))
            derivatives=np.stack((first[1].imag/h,second[1].imag/h),axis=-1)
            physical=np.einsum('dep,px->dex',derivatives,np.linalg.inv(J))
            np.testing.assert_allclose(physical[0,:,0]+physical[1,:,1],0,atol=6e-15)

    def test_exact_boundary_tables_have_unique_real_coordinates_and_positive_states(self):
        with tempfile.TemporaryDirectory() as directory:
            with contextlib.redirect_stdout(io.StringIO()):ringleb.prepare(Path(__file__).resolve().parents[1],Path(directory))
            for path in Path(directory).glob('*/boundary.dat'):
                data=np.loadtxt(path,skiprows=1)
                self.assertEqual(len(np.unique(data[:,:2],axis=0)),len(data))
                self.assertTrue(np.all((data[:,0]==.5)|(data[:,0]==1.)|(data[:,1]==1.)|(data[:,1]==1.5)))
                self.assertTrue(np.all(data[:,2:4]>0))
                _,p,T,u,v,_=ringleb.exact(data[:,0],data[:,1])
                np.testing.assert_allclose(data[:,2:],np.column_stack((p,T,u,v)),rtol=0,atol=2e-15)

    def test_p3_norm_resolves_between_node_interpolation(self):
        with tempfile.TemporaryDirectory() as directory:
            values=[];degree=3;d=4;grid=ringleb.nodes(degree)
            for n in [4,8]:
                points=[];cells=[]
                for j in range(n):
                    for i in range(n):
                        offset=len(points)
                        points.extend([[.5+(i+(x+1)/2)*.5/n,1+(j+(y+1)/2)*.5/n,0] for y in grid for x in grid])
                        for b in range(degree):
                            for a in range(degree):cells.extend([4,offset+a+d*b,offset+a+1+d*b,offset+a+1+d*(b+1),offset+a+d*(b+1)])
                points=np.array(points);mesh=pv.UnstructuredGrid(np.array(cells),np.full(n*n*degree*degree,9),points)
                state,p,T,u,v,_=ringleb.exact(points[:,0],points[:,1])
                mesh['Density']=state[:,0];mesh['Velocity']=np.column_stack((u,v,np.zeros_like(u)));mesh['Pressure']=p;mesh['Temperature']=T;mesh['Specific Total Energy']=state[:,3]/state[:,0]
                file=Path(directory)/f'{n}.vtu';mesh.save(file)
                errors=ringleb.errors(file,degree);self.assertAlmostEqual(errors['area'],.25,places=14)
                values.append(errors['conservative_l2_rms'])
            self.assertTrue(np.all(np.array(values[0])/np.array(values[1])>10))
            self.assertTrue(np.all(np.array(values[1])>0))

if __name__=='__main__':unittest.main()
