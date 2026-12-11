# Hydrogen released at the closed bottom of a 0.5 m vertical column and mixed with air, then ignited at the bottom.
# The layered mixture is the exact diffusion profile after 600 s from
#   nativefoam calc mixing --length 0.5 --diffusivity 6.1e-5 --d-rho 1.1 --x0 0.30 --lel 4 --uel 75 --emit-regions 600
# (initially 30 vol% H2, bottom closed, top open): 27.1 vol% at the bottom falling to 3.1 vol% in the top layer.
# Tube axis x = height z.  400 cells of 1.25 mm, 10 layers of 50 mm.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
composition = dict(O2=0.21, N2=0.79)                   # background: air (the topmost layer is almost air)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "Euler"
flux_scheme = "Kurganov"

regions = [
    dict(shape="box", min=(0, -1, -1), max=(0.05, 1, 1), composition=dict(H2=0.27126, O2=0.15304, N2=0.57571)),
    dict(shape="box", min=(0.05, -1, -1), max=(0.1, 1, 1), composition=dict(H2=0.26707, O2=0.15392, N2=0.57902)),
    dict(shape="box", min=(0.1, -1, -1), max=(0.15, 1, 1), composition=dict(H2=0.25849, O2=0.15572, N2=0.5858)),
    dict(shape="box", min=(0.15, -1, -1), max=(0.2, 1, 1), composition=dict(H2=0.24514, O2=0.15852, N2=0.59634)),
    dict(shape="box", min=(0.2, -1, -1), max=(0.25, 1, 1), composition=dict(H2=0.22649, O2=0.16244, N2=0.61108)),
    dict(shape="box", min=(0.25, -1, -1), max=(0.3, 1, 1), composition=dict(H2=0.20188, O2=0.1676, N2=0.63051)),
    dict(shape="box", min=(0.3, -1, -1), max=(0.35, 1, 1), composition=dict(H2=0.17061, O2=0.17417, N2=0.65522)),
    dict(shape="box", min=(0.35, -1, -1), max=(0.4, 1, 1), composition=dict(H2=0.13197, O2=0.18229, N2=0.68575)),
    dict(shape="box", min=(0.4, -1, -1), max=(0.45, 1, 1), composition=dict(H2=0.085382, O2=0.19207, N2=0.72255)),
    dict(shape="box", min=(0.45, -1, -1), max=(0.505, 1, 1), composition=dict(H2=0.030522, O2=0.20359, N2=0.76589)),
    dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000),       # hot driver at the closed bottom: 4 cells
]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

shock_stop_x = 0.47
end_time = 3e-4
write_every = 1.5e-5
