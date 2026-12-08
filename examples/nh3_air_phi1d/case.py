# Ammonia/hydrogen blend burning in AIR, given by the equivalence ratio: phi = 1 with a fuel of 70 % NH3 + 30 % H2
# (mole fractions) and the oxidizer O2 + 3.76 N2.  nativeFoam balances the oxygen of the whole fuel mixture.
# 17-species ammonia sub-mechanism (95 reactions) of the built-in NH3-33 mechanism; 1-D tube, hot driver.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(NH3=0.7, H2=0.3)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2",
           "N", "NH", "NH2", "NH3", "NNH", "NO", "N2O", "HNO"]

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 3e-5
write_every = 1e-6
