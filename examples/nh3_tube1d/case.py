# 1-D tube (0.1 m), partially cracked ammonia + oxygen, FULL 33-species / 251-reaction mechanism.
# Mixture: NH3 cracked to 30 % (NH3 -> 1/2 N2 + 3/2 H2) mixed with the stoichiometric amount of O2,
#   per mole of NH3 fed: 0.70 NH3 + 0.45 H2 + 0.15 N2 + 0.75 O2.
# Driver: hot, high-pressure gas in the first 5 mm (as in examples/tube1d).
# This mixture is built for the example; it is not copied from a detonationFoam tutorial.
mesh = "mesh.msh"
scale = 1

pressure = 101325                          # Pa
temperature = 300                          # K
composition = dict(NH3=0.70, H2=0.45, N2=0.15, O2=0.75)

# no 'species' line: all 33 species and 251 reactions of the built-in mechanism are used
mechanism = "NH3-33"

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 3e-5
write_every = 1e-6
