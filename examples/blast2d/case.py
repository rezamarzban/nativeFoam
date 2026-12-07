# Circular blast in stoichiometric H2-air: one quadrant of a 100 x 100 mm square, 50 x 50 quad cells.
# The two lines through the origin are symmetry planes; the 2-D mesh is extruded to one cell with an
# 'empty' front/back patch.  A disc in 2-D is a `cylinder` region whose axis points along z.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "Euler"
flux_scheme = "HLLC"

# disc of radius 8 mm around the origin; the axis is long enough to cover the extrusion thickness
regions = [dict(shape="cylinder", p1=(0, 0, -1), p2=(0, 0, 1), radius=0.008, p=5e6, T=2500)]
boundaries = dict(xmin="symmetry", ymin="symmetry", outlet="outlet")

end_time = 2.5e-5
write_every = 1e-6
n_procs = 4
