from srvt_v3.my_fixed import rescaled_my_fixed_config

def test_resolution_scaling_preserves_physical_distances():
    a=rescaled_my_fixed_config(1024); b=rescaled_my_fixed_config(512)
    assert abs(a.od_fovea_cells*a.dx-b.od_fovea_cells*b.dx)<1e-12
    assert abs(a.branch_moveaway_cells*a.dx-b.branch_moveaway_cells*b.dx)<1e-12
    assert a.source_radius==b.source_radius==0.1
    # Coarse source amplitude compensates pixel area.
    assert abs(b.u0/a.u0-4.0)<1e-12
