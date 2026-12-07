# Four-quadrant 2-D Riemann problem on the unit square (80 x 80 cells of 12.5 mm), non-reacting air.
# The four states are configuration 3 of Lax & Liu (1998) rescaled to SI units:
#   p_ref = 1e5 Pa, T_ref = 1200 K, u_ref = sqrt(R T_ref) = 588.1 m/s  (R = 288.19 J/(kg K) for air)
# T = T_ref * p* / rho*, U = u_ref * (u*, v*).  Real air at these temperatures has gamma ~ 1.32, not the 1.4 of
# the published problem, so compare the pattern, not the numbers.
#
#      NW (Q2)  |  NE (Q1)        Q1 = background (pressure, temperature below)
#      ---------+---------        Q2, Q3, Q4 = the three boxes in `regions`
#      SW (Q3)  |  SE (Q4)
mesh = "mesh.msh"
scale = 1

pressure = 1.5e5                           # Q1 (x > 0.5, y > 0.5): p* = 1.5, rho* = 1.5, at rest
temperature = 1200
composition = dict(O2=0.21, N2=0.79)
species = ["N2", "O2", "O", "N", "NO"]     # 5-species air subset (no reactions are active: chemistry is off)

solver_type = "Euler"
flux_scheme = "AUSMPlusUp"
reconstruction = "vanAlbada"
chemistry = "off"

regions = [
    dict(shape="box", min=(-1, 0.5, -1), max=(0.5, 2, 1), p=3.0e4, T=676.3, U=(709.3, 0, 0)),        # Q2: p* 0.3,   rho* 0.5323, u* 1.206
    dict(shape="box", min=(-1, -1, -1), max=(0.5, 0.5, 1), p=2.9e3, T=252.2, U=(709.3, 709.3, 0)),   # Q3: p* 0.029, rho* 0.138,  u* = v* = 1.206
    dict(shape="box", min=(0.5, -1, -1), max=(2, 0.5, 1), p=3.0e4, T=676.3, U=(0, 709.3, 0)),        # Q4: p* 0.3,   rho* 0.5323, v* 1.206
]
# four separate patches, all open (zeroGradient); frontAndBack -> empty automatically
boundaries = dict(west="outlet", east="outlet", south="outlet", north="outlet")

n_procs = 4
end_time = 5e-4                            # t* = 0.3 of the published problem (0.3 L / u_ref = 5.1e-4 s)
write_every = 2.5e-5
