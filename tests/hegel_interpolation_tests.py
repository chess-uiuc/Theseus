"""Independent known-field checks of CGNS interpolation and explicit adaptation."""
from pathlib import Path
import sys
import unittest
import numpy as np
import pyvista as pv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from prepare_hegel_initial_state import Zone, prepare


def grid(centered=True, speed=2., curved=False):
    a,b=np.meshgrid(np.linspace(0,1,5),np.linspace(0,1,5),indexing='ij')
    x=a+.1*a*b if curved else a
    result=pv.StructuredGrid(x,b,np.zeros_like(x))
    if centered:
        a,b=np.meshgrid(np.linspace(.125,.875,4),np.linspace(.125,.875,4),indexing='ij')
    fields=result.cell_data if centered else result.point_data
    for key,values in {'rho':1.+a,'p':10000.+2*a+3*b,'T':300.+10*a+20*b,
                       'u':speed+0*a,'v':0*a,'w':7.+0*a}.items():
        fields[key]=values.ravel(order='F')
    return result


def settings():
    return dict(axial_shift_m=0.,coordinate_tolerance_m=1e-10,thermodynamics='pressure_temperature',
                background=dict(pressure=10000.,temperature=300.,density=1.),
                chamber_start_m=0.,chamber_transition_m=.01,downstream_transition_m=.2,
                adapt_velocity=False,weak_speed_m_s=[.25,1.],wall_names=[],
                chamber_wall_width_m=.1,torch_wall_width_m=.1)


def target(points):
    return dict(points=points,weights_m3=[1.]*len(points),boundaries=[],boundary_names={})


class InterpolationTests(unittest.TestCase):
    def test_cell_center_affine_interior_and_boundary_trace(self):
        zone=Zone('known',grid())
        value,_=zone.sample([.4,.6],1e-10)
        np.testing.assert_allclose(value[:3],[1.4,10002.6,316.],rtol=1e-13)
        edge,_=zone.sample([0.,.6],1e-10)
        self.assertAlmostEqual(edge[0],1.125)
        self.assertIsNone(zone.sample([-.01,.6],1e-10))

    def test_cell_center_affine_on_nonuniform_mesh(self):
        x,y=np.meshgrid([0.,.1,.4,1.,2.],[0.,.02,.15,.4,1.],indexing='ij')
        source=pv.StructuredGrid(x,y,np.zeros_like(x));centers=source.cell_centers().points
        for key,values in {'rho':1+centers[:,0], 'p':10000+2*centers[:,0]+3*centers[:,1],
                           'T':300+10*centers[:,0]+20*centers[:,1],
                           'u':2+0*centers[:,0],'v':0*centers[:,0],'w':0*centers[:,0]}.items():
            source.cell_data[key]=values
        value,_=Zone('nonuniform',source).sample([.7,.3],1e-10)
        np.testing.assert_allclose(value[:3],[1.7,10002.3,313.],rtol=1e-13)

    def test_cell_center_radial_velocity_has_axis_parity(self):
        source=grid();source.cell_data['v'][:]=4.
        zone=Zone('axis',source)
        at_axis,_=zone.sample([.5,0.],1e-10)
        at_center,_=zone.sample([.5,.125],1e-10)
        self.assertEqual(at_axis[4],0.)
        self.assertAlmostEqual(at_center[4],4.)

    def test_vertex_and_curved_native_coordinates(self):
        zone=Zone('curved',grid(centered=False,curved=True))
        a,b=.4,.6
        value,_=zone.sample([a+.1*a*b,b],1e-10)
        np.testing.assert_allclose(value[:3],[1.4,10002.6,316.],rtol=1e-13)

    def test_torch_holes_rejected_and_chamber_background_explicit(self):
        zone=Zone('known',grid())
        with self.assertRaises(ValueError):prepare([zone],target([[-.1,.5]]),settings())
        data,report,_=prepare([zone],target([[1.2,.5]]),settings())
        np.testing.assert_array_equal(data['samples'][0][2:],[10000.,300.,0.,0.])
        self.assertEqual(report['background_volume_m3'],1.)

    def test_downstream_blend_endpoints_and_halfway(self):
        data,_,audit=prepare([Zone('known',grid())],target([[.8,.5],[.9,.5],[1.,.5]]),settings())
        np.testing.assert_allclose(audit['source_blend'],[1.,.5,0.],atol=1e-14)
        np.testing.assert_allclose(np.asarray(data['samples'])[:,4],[2.,1.,0.],atol=1e-14)

    def test_weak_chamber_flow_and_wall_velocity(self):
        config=settings();config['adapt_velocity']=True
        data,_,_=prepare([Zone('weak',grid(speed=.1))],target([[.5,.5]]),config)
        self.assertEqual(data['samples'][0][4],0.)
        mesh=target([[.5,1.],[.5,.95],[.5,.5]])
        mesh.update(boundary_names={'wall':[3]},boundaries=[dict(attribute=3,points=[[0.,1.],[1.,1.]])])
        config['wall_names']=['wall']
        data,report,_=prepare([Zone('moving',grid())],mesh,config)
        velocity={round(row[1],8):row[4] for row in data['samples']}
        np.testing.assert_allclose([velocity[1.],velocity[.95],velocity[.5]],[0.,1.,2.],atol=1e-12)
        self.assertEqual(report['omitted_swirl_max_m_s'],7.)

    def test_nonphysical_source_rejected(self):
        source=grid();source.cell_data['T'][0]=-1.
        with self.assertRaises(ValueError):Zone('bad',source)


if __name__=='__main__':unittest.main()
