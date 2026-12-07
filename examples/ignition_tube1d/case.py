# Autoignition in a closed box: stoichiometric H2-air, uniform 1200 K, no driver region.
# All cells are identical, nothing moves, so the tube behaves like a constant-volume reactor.
# Compare the ignition time with `nativefoam calc ignition` (constant pressure: slightly different).
mesh = "mesh.msh"
scale = 1                                  # 10 mm long, 20 cells

pressure = 101325                          # Pa
temperature = 1200                         # K
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "Euler"
flux_scheme = "Kurganov"
chemistry = "DLB"

boundaries = dict(inlet="slip", outlet="slip", walls="slip")      # closed on all sides

end_time = 2e-4
write_every = 1e-5
