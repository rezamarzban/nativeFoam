# Argon-diluted acetylene-oxygen: C2H2 + 2.5 O2 + 8.17 Ar (70 % Ar) at 20 kPa / 300 K, the classical 'stable' detonation mixture.
# 24 mm tube, 800 cells of 30 um.  Hot driver in the first 0.6 mm.  Inert species: AR (chosen automatically).
mesh = "mesh.msh"
scale = 1
mechanism = "GRI30"                       # GRI-Mech 3.0 (53 species, 325 reactions), built in; a sub-mechanism is used

pressure = 20000
temperature = 300
composition = dict(C2H2=1, O2=2.5, AR=8.17)
species = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "C", "CH", "CH2", "CH2S", "CH3", "CH4", "CO", "CO2",
           "HCO", "CH2O", "CH2OH", "CH3O", "CH3OH", "C2H", "C2H2", "C2H3", "C2H4", "C2H5", "C2H6", "HCCO", "CH2CO",
           "HCCOH", "N2", "AR"]

solver_type = "Euler"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.0006, 1, 1), p=9119250, T=2000)]      # hot driver: the first 20 cells
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 1.1e-5
write_every = 5e-7
