# Autoignition of methane-air in a closed box (cf. examples/ignition_tube1d for H2): uniform stoichiometric CH4-air at 1500 K, 1 atm.
# All walls closed, all cells identical: a constant-volume reactor.  Compare the ignition time with `nativefoam calc ignition`.
mesh = "mesh.msh"
scale = 1
mechanism = "GRI30"                       # GRI-Mech 3.0 (53 species, 325 reactions), built in; a sub-mechanism is used

pressure = 101325
temperature = 1500
phi = 1.0
fuel = dict(CH4=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "C", "CH", "CH2", "CH2S", "CH3", "CH4", "CO", "CO2",
           "HCO", "CH2O", "CH2OH", "CH3O", "CH3OH", "C2H", "C2H2", "C2H3", "C2H4", "C2H5", "C2H6", "HCCO", "CH2CO",
           "HCCOH", "N2", "AR"]

solver_type = "Euler"
flux_scheme = "Kurganov"

boundaries = dict(inlet="slip", outlet="slip", walls="slip")      # closed on all sides

end_time = 2.5e-3
write_every = 1e-4
