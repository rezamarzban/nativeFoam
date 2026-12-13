# Pulsed detonation engine (PDE), planar half-section of the sketch: detonation chamber -> converging nozzle -> exhaust duct -> flared bell.
# Geometry (tools/make_example_mesh.py, function pde2d), mm: chamber 75 long x 50 high (half-height 25), converging section 43 long to a 22 mm
# high duct, duct 90 long, bell 19 long flaring to 43 mm: 227 mm in all, 227 x 25 = 5675 quads of 1 mm (0.44 mm high in the duct) for the
# half above the symmetry line.  The chamber and the nozzle are filled with the stoichiometric mixture at 1 atm / 300 K; a hot, high-pressure
# slab at the closed head end (the "ignition") starts the combustion wave; the wave runs down the engine and the burnt gas is expelled.
# Fuel: ethylene, PARTIAL FILL: only the first 70 % of the engine (x < 159 mm) holds the mixture, the rest is air, as in a PDE that
# fills the chamber with fuel-air and leaves an air buffer at the exit.  The fill fraction is the x of the second region.
mesh = "mesh.msh"
scale = 1
mechanism = "GRI30"                       # GRI-Mech 3.0, built in; a sub-mechanism is used

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(C2H4=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "C", "CH", "CH2", "CH2S", "CH3", "CH4", "CO", "CO2",
           "HCO", "CH2O", "CH2OH", "CH3O", "CH3OH", "C2H", "C2H2", "C2H3", "C2H4", "C2H5", "C2H6", "HCCO", "CH2CO",
           "HCCOH", "N2", "AR"]

solver_type = "Euler"
flux_scheme = "HLLC"

regions = [
    dict(shape="box", min=(0.1589, -1, -1), max=(1, 1, 1), composition=dict(O2=1, N2=3.76)),      # pure air for x > 0.7 x 227 mm = 159 mm (partial fill 0.7)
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
