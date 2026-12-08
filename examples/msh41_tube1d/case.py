# The mesh of this example is a Gmsh file in format MSH 4.1 ASCII (mesh.msh starts with "4.1 0 8"); nativeFoam reads
# 2.2 and 4.1 alike. Physics: stoichiometric H2-air in a 50 mm tube (200 cells), hot driver in the first 5 mm.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "Euler"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 1.5e-5
write_every = 5e-7
