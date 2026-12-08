# tube1d with ONE change: chemistry = "standard" (OpenFOAM's plain chemistry model, no dynamic load balancing).
# 1-D tube (0.1 m), stoichiometric H2-air, hot high-pressure driver
# (mirrors the detonationFoam tutorial: 90 atm / 2000 K on the left 5 mm, 1 atm / 300 K elsewhere)
mesh = "mesh.msh"
scale = 1                                  # mesh is in metres

pressure = 101325                          # Pa   (state outside the regions)
temperature = 300                          # K
phi = 1.0                                  # equivalence ratio ...
fuel = dict(H2=1)                          # ... of this fuel
oxidizer = dict(O2=1, N2=3.76)             # ... in this oxidizer (mole ratios)

# sub-mechanism of the built-in NH3-33 mechanism: H2/O2/N2 only
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "NS_Sutherland"              # or "Euler"
flux_scheme = "Kurganov"
chemistry = "standard"                     # the default is "DLB" (load-balanced); the only change with respect to tube1d

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")   # frontAndBack -> empty automatically

end_time = 3e-5
write_every = 1e-6
