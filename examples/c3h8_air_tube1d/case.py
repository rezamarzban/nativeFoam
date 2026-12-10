# Propane-air detonation tube: stoichiometric C3H8 + 5 (O2 + 3.76 N2) at 1 atm / 300 K, 0.15 m long, 600 cells of 0.25 mm.
# 34-species sub-mechanism of GRI-Mech 3.0: the C/H/O set plus C3H7 and C3H8 (200 reactions).
mesh = "mesh.msh"
scale = 1
mechanism = "GRI30"                       # GRI-Mech 3.0 (53 species, 325 reactions), built in; a sub-mechanism is used

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(C3H8=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "C", "CH", "CH2", "CH2S", "CH3", "CH4", "CO", "CO2",
           "HCO", "CH2O", "CH2OH", "CH3O", "CH3OH", "C2H", "C2H2", "C2H3", "C2H4", "C2H5", "C2H6", "HCCO", "CH2CO",
           "HCCOH", "N2", "AR", "C3H7", "C3H8"]

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000)]      # hot driver: the first 20 cells
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 6.6e-5
write_every = 2.2e-6
