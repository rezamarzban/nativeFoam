# Hydrogen-methane blend in air: fuel = 50 % H2 + 50 % CH4 (mole fractions), phi = 1, 1 atm / 300 K.  0.1 m tube, 400 cells.
# nativeFoam balances the oxygen of the whole fuel mixture (0.5 x 0.5 + 0.5 x 2 = 1.25 O2 per mole of fuel).
mesh = "mesh.msh"
scale = 1
mechanism = "GRI30"                       # GRI-Mech 3.0 (53 species, 325 reactions), built in; a sub-mechanism is used

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=0.5, CH4=0.5)
oxidizer = dict(O2=1, N2=3.76)
species = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "C", "CH", "CH2", "CH2S", "CH3", "CH4", "CO", "CO2",
           "HCO", "CH2O", "CH2OH", "CH3O", "CH3OH", "C2H", "C2H2", "C2H3", "C2H4", "C2H5", "C2H6", "HCCO", "CH2CO",
           "HCCOH", "N2", "AR"]

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000)]      # hot driver: the first 20 cells
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 4.3e-5
write_every = 1.5e-6
