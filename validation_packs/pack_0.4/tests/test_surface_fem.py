import numpy as np
from srvt_v3.surface_mesh import make_spherical_cap
from srvt_v3.fem_surface import assemble_p1, solve_phi_surface, solve_w_surface


def test_surface_phi_w_identity():
    mesh=make_spherical_cap(radius=8,cap_radius=3,edge=.25)
    c=np.exp(-(mesh.uv[:,1]/.12)**2)*(mesh.uv[:,0]<0.5)
    c=np.clip(c,0,1)
    mats=assemble_p1(mesh)
    phi=solve_phi_surface(mesh,c,.5,30,mats=mats)
    w=solve_w_surface(mesh,c,.5,30,mats=mats)
    assert np.max(np.abs(phi-(1-w))) < 1e-10


def test_stiffness_constant_null():
    mesh=make_spherical_cap(radius=8,cap_radius=3,edge=.3)
    K=assemble_p1(mesh).stiffness
    assert np.max(np.abs(K@np.ones(K.shape[0]))) < 1e-10
