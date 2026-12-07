# 1-D tube (0.1 m) with a layered H2-air mixture: stoichiometric | lean | rich, ignited by a hot driver.
# Regions are applied in order and may change the composition as well as p, T, U.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0                                  # background: stoichiometric H2-air
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

# H2-air mole ratios for other equivalence ratios: H2 : O2 : N2 = 2*phi : 1 : 3.76
_lean = dict(H2=2 * 0.5, O2=1, N2=3.76)    # phi = 0.5
_rich = dict(H2=2 * 1.5, O2=1, N2=3.76)    # phi = 1.5

regions = [
    dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000),   # hot driver, 0 - 5 mm
    dict(shape="box", min=(0.040, -1, -1), max=(0.070, 1, 1), composition=_lean),  # lean layer, 40 - 70 mm
    dict(shape="box", min=(0.070, -1, -1), max=(1.000, 1, 1), composition=_rich),  # rich layer, 70 mm - end
]

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 4e-5
write_every = 1e-6
