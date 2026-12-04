# Planar 2-D channel (100 x 10 mm, 400 x 40 cells): stoichiometric H2-air ignited by a hot,
# high-pressure driver on the left.  A demonstration of the 2-D workflow; the resolution is far
# too coarse for a converged cellular-detonation study (refine the mesh for that).
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.004, 1, 1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="symmetry")
# 2-D mesh: nativeFoam extrudes it to one cell thick with an 'empty' frontAndBack patch

shock_stop_x = 0.095                       # stop when the leading shock reaches x = 95 mm
end_time = 4e-5
write_every = 2e-6
n_procs = 4
