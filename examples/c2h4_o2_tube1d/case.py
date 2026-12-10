# Ethylene-oxygen, no diluent: C2H4 + 3 O2 at 10 kPa / 300 K (a low pressure keeps the reaction zone long enough to resolve).
# 0.1 m tube, 500 cells of 0.2 mm.  Hot driver in the first 4 mm.  The CJ temperature is about 3480 K: the GRI thermo is used up to 6000 K.
mesh = "mesh.msh"
scale = 1
mechanism = "GRI30"                       # GRI-Mech 3.0 (53 species, 325 reactions), built in; a sub-mechanism is used

pressure = 10000
temperature = 300
composition = dict(C2H4=1, O2=3)
inert = "N2"                              # the mixture holds no N2/AR/HE, so the inert species is named (its mass fraction stays 0)
species = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "C", "CH", "CH2", "CH2S", "CH3", "CH4", "CO", "CO2",
           "HCO", "CH2O", "CH2OH", "CH3O", "CH3OH", "C2H", "C2H2", "C2H3", "C2H4", "C2H5", "C2H6", "HCCO", "CH2CO",
           "HCCOH", "N2", "AR"]

solver_type = "Euler"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.004, 1, 1), p=9119250, T=2000)]      # hot driver: the first 20 cells
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 3.5e-5
write_every = 1e-6
