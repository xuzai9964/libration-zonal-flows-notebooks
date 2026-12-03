import numpy as np

# global parameters
omega = np.sqrt(2)  # frequency
eta = 0.35  # spherical shell ratio (inner radius / outer radius)
theta = np.pi / 4  # angle of the beam propagation
m = 5 / 4  # parameter for the Gm function
K = np.sqrt(1 - eta**2) / eta  # ratio from the relfection on the boundary

# total critical line length
# show in the appendix table in the paper
d1 = np.sqrt(2)
d2 = np.sqrt(2) * (-1 + np.sqrt(1 - eta**2) / eta)
d3 = 2 * np.sqrt(2)
d4 = d2
d5 = d1

L = d1 + d2 + d3 * K**3 + d4 + d5
L3 = (d1 + d2 + d4 + d5) * K ** (-3) + d3

# Ekman number
E = 1
E0 = 1e-10
E1 = 1e-9
E2 = 1e-8
E3 = 1e-7

# interaction regions

P1 = [0, np.sqrt(2) * eta]
P2 = [eta / np.sqrt(2), eta / np.sqrt(2)]
S0 = [eta, 0]
P3 = [
    (-eta + np.sqrt(1 - eta**2)) / np.sqrt(2),
    (eta + np.sqrt(1 - eta**2)) / np.sqrt(2),
]
P4 = [np.sqrt(2) * eta, 0]
P5 = [np.sqrt(1 - eta**2) / np.sqrt(2), np.sqrt(1 - eta**2) / np.sqrt(2)]
P6 = [1 / np.sqrt(2), 1 / np.sqrt(2)]
P7 = [
    (eta + np.sqrt(1 - eta**2)) / np.sqrt(2),
    (-eta + np.sqrt(1 - eta**2)) / np.sqrt(2),
]

# scale for different non-dimensional ways
scale_l = eta / np.sqrt(2)
