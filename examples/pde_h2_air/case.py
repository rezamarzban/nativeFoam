# Pulsed detonation engine (PDE), planar half-section of the sketch: detonation chamber -> converging nozzle -> exhaust duct -> flared bell.
# Geometry (tools/make_example_mesh.py, function pde2d), mm: chamber 75 long x 50 high (half-height 25), converging section 43 long to a 22 mm
# high duct, duct 90 long, bell 19 long flaring to 43 mm: 227 mm in all, 227 x 25 = 5675 quads of 1 mm (0.44 mm high in the duct) for the
# half above the symmetry line.  The chamber and the nozzle are filled with the stoichiometric mixture at 1 atm / 300 K; a hot, high-pressure
# slab at the closed head end (the "ignition") starts the combustion wave; the wave runs down the engine and the burnt gas is expelled.
# Fuel: hydrogen (the most sensitive: induction length 0.2 mm, D_CJ 1978 m/s); 9-species sub-mechanism of the default NH3-33.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "Euler"
flux_scheme = "HLLC"

regions = [
    dict(shape="box", min=(-1, -1, -1), max=(0.006, 1, 1), p=3e6, T=2500),                           # ignition slab at the head end (30 bar, 2500 K)
]
boundaries = dict(
    head="wall",                                                                    # closed thrust wall
    chamberWall="slip", convWall="slip", ductWall="slip", bellWall="slip",          # one patch per wall segment, for per-segment pressure forces later
    outlet="outlet",                                                                # exit plane to the ambient air (zeroGradient); try type="pressureOutlet", p=101325
)                                                                                   # symAxis -> symmetry by its name

end_time = 4e-4
write_every = 2e-5
n_procs = 4
