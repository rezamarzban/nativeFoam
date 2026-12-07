# Your own mechanism: a ONE-STEP global reaction for H2-air, read from three OpenFOAM-format files in mech/.
# Same tube and driver as `tube1d` (stoichiometric H2-air, 90 atm / 2000 K on the left 5 mm).
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
composition = dict(H2=2, O2=1, N2=3.76)

# paths relative to this folder: species list, reactions and NASA-7 thermo of the species (the same files that
# OpenFOAM reads from constant/foam/); nativeFoam copies them into the case
mechanism = dict(species="mech/species.foam", reactions="mech/reactions.foam", thermo="mech/thermo.foam")

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 3e-5
write_every = 1e-6
