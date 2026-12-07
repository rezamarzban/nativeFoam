# Argon-diluted hydrogen-oxygen, 2 H2 + O2 + 7 Ar, in a 1-D tube (0.1 m, 1000 cells) at 20 kPa / 300 K,
# started by a hot driver.  Strongly argon-diluted mixtures give the regular, stable detonations used in
# laboratory work; here the only difference to `tube1d` is the gas, plus HLL fluxes with van Leer limiting.
mesh = "mesh.msh"
scale = 1

pressure = 20000                           # Pa
temperature = 300
composition = dict(H2=2, O2=1, AR=7)       # mole fractions (normalised); no phi/fuel/oxidizer needed

# 9-species H2/O2 subset with argon in place of nitrogen (AR is a third body with its own efficiency)
species = ["AR", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]
inert = "AR"                               # the default would also be AR (most abundant of AR, HE, N2); explicit here

solver_type = "Euler"
flux_scheme = "HLL"
reconstruction = "vanLeer"

# driver: 5 mm at 20x the initial pressure and 1500 K
regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=4e5, T=1500)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

shock_stop_x = 0.09                        # stop when the leading shock reaches x = 90 mm (end_time is the back-stop)
end_time = 6e-5
write_every = 2e-6
