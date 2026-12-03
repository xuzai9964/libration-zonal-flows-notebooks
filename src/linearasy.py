import warnings

import numpy as np
from scipy import integrate
from scipy.integrate import IntegrationWarning
from scipy.special import gamma
from scipy.special import jv as besselj
from src.config import L, m, scale_l, theta

# Suppress integration warnings
warnings.filterwarnings("ignore", category=IntegrationWarning)
warnings.filterwarnings(
    "ignore", message="The integral is probably divergent, or slowly convergent."
)


def Gm(m, x_para, L, zeta0):
    """
    Gm = ∫[0,∞] exp(-iπm/2)/Γ(m) * exp(ipζ - p³) * p^(m-1)/(1 - i*exp(-p³L/x)) dp

    """

    m_const = np.exp(-1j * m * np.pi / 2) / gamma(m)

    def integrand(p):
        numerator = np.exp(1j * p * zeta0 - p**3) * p ** (m - 1)
        denominator = 1 - 1j * np.exp(-(p**3) * L / x_para)
        return m_const * numerator / denominator

    real_part, _ = integrate.quad(
        lambda p: np.real(integrand(p)), 0, 20, epsabs=1e-8, epsrel=1e-8
    )

    imag_part, _ = integrate.quad(
        lambda p: np.imag(integrand(p)), 0, 20, epsabs=1e-8, epsrel=1e-8
    )

    return real_part + 1j * imag_part


def Amplitude(x_para_n, x_para_s):
    """
    Amplitude(x_para_n, x_para_s) Calculates the amplitude for northward and southward beams
    Parameters:
    - x_para_n: distance along critical line from source point to northward
    - x_para_s: distance along critical line from source point to southward

    Returns:
    - Complex values, amplitudes for beam of northward and southward
    """
    C0_n = (
        1
        / (8 * (2 * np.sin(theta)) ** (3 / 4))
        * np.exp(1j * np.pi / 2)
        * (x_para_n / (2 * np.sin(theta))) ** (-m / 3)
    )
    C0_s = (
        1
        / (8 * (2 * np.sin(theta)) ** (3 / 4))
        * np.exp(1j * 3 * np.pi / 4)
        * (x_para_s / (2 * np.sin(theta))) ** (-m / 3)
    )
    return C0_n, C0_s


def Fm(m, L, sign, zeta0):
    """
    Fm(m, L, sign, zeta0) Calculates the Fm function for secondary weak beam
    Parameters:
    - m: beam parameter
    - L: total critical line length
    - sign: sign, northward is -, southward is +
    - zeta0: local coordinate perpendicular to critical line

    Returns:
    - Complex value, the value of Fm function at given parameters
    """

    def integrand(p):
        return (
            (zeta0 / np.sqrt(2))
            * np.exp(-1j * m * np.pi / 2)
            / gamma(m)
            * np.exp(1j * p * sign * np.sqrt(2) / 4 * zeta0**2)
            * (
                1j
                * np.exp(-(p**3) * L / np.sqrt(2))
                / (1 - 1j * np.exp(-(p**3) * L / np.sqrt(2)))
                * p ** (m - 1)
            )
        )

    result, _ = integrate.quad(
        lambda p: np.real(integrand(p)), 0, np.inf, epsabs=1e-8, epsrel=1e-8
    )
    result_imag, _ = integrate.quad(
        lambda p: np.imag(integrand(p)), 0, np.inf, epsabs=1e-8, epsrel=1e-8
    )

    return result + 1j * result_imag


def Q(eps, mi, ni, r, z, x_para0_nw, x_para0_sw):
    """
    Q(eps, mi, ni, r, z, x_para0_nw, x_para0_sw) Calculates the Q function at P1 point on rotation axis
    Parameters:
    - eps: sign, northward or southward
    - mi: V1 or V2 coefficient
    - ni: J0 or J1 Bessel function
    - r: r direction
    - z: z direction
    - x_para0_nw: distance along critical line from source point to northward
    - x_para0_sw: distance along critical line from source point to southward

    Returns:
    - Complex value, the value of Q function at given parameters
    """
    C_nw = 1 / (8 * (2 * np.sin(theta)) ** (3 / 4)) * np.exp(1j * np.pi / 2)
    C_sw = 1 / (8 * (2 * np.sin(theta)) ** (3 / 4)) * np.exp(1j * 3 * np.pi / 4)

    def V1(k, m, theta, x_parallel_c_NW, L):
        prefactor = (
            C_nw
            * np.sqrt(2 * np.pi)
            * k ** (m - 1 / 2)
            / np.sin(theta) ** (m)
            * np.exp(1j * 5 * np.pi / 4)
            * np.exp(-1j * m * np.pi / 2)
            / gamma(m)
        )
        exponent_term = np.exp(-x_parallel_c_NW * k**3 / (2 * np.sin(theta) ** 4)) / (
            1 - 1j * np.exp(-L * k**3 / (2 * np.sin(theta) ** 4))
        )
        return prefactor * exponent_term

    def V2(k, m, theta, x_parallel_c_SW, L):
        prefactor = (
            C_sw
            * np.sqrt(2 * np.pi)
            * k ** (m - 1 / 2)
            / np.sin(theta) ** (m)
            * np.exp(1j * 5 * np.pi / 4)
            * np.exp(-1j * m * np.pi / 2)
            / gamma(m)
        )
        exponent_term = np.exp(-x_parallel_c_SW * k**3 / (2 * np.sin(theta) ** 4)) / (
            1 - 1j * np.exp(-L * k**3 / (2 * np.sin(theta) ** 4))
        )
        return prefactor * exponent_term

    def integrand(k):
        if mi == 1:
            Vm = V1(k, m, theta, x_para0_nw, L)
        elif mi == 2:
            Vm = V2(k, m, theta, x_para0_sw, L)
        return Vm * besselj(ni, k * r) * np.exp(1j * eps * k * z / np.tan(theta))

    result, _ = integrate.quad(
        lambda k: np.real(integrand(k)), 0, np.inf, epsabs=1e-8, epsrel=1e-8
    )
    result_imag, _ = integrate.quad(
        lambda k: np.imag(integrand(k)), 0, np.inf, epsabs=1e-8, epsrel=1e-8
    )

    return result + 1j * result_imag


def W(eps, mi, ni, r, z, x_para0_nw, x_para0_sw):
    """
    W(eps, mi, ni, r, z, x_para0_nw, x_para0_sw) Calculates the W function
    Parameters same as Q function
    """

    def V1(k, m, theta, x_parallel_c_NW, L):
        prefactor = (
            np.sqrt(np.pi)
            / (8 * 2 ** (1 / 4))
            * k ** (m - 1 / 2)
            / (np.sin(theta) ** (m + 3 / 4))
            * np.exp(1j * 7 * np.pi / 4)
            * np.exp(-1j * m * np.pi / 2)
            / gamma(m)
        )
        exponent_term = np.exp(-x_parallel_c_NW * k**3 / (2 * np.sin(theta) ** 4)) / (
            1 - 1j * np.exp(-L * k**3 / (2 * np.sin(theta) ** 4))
        )
        return prefactor * exponent_term

    def V2(k, m, theta, x_parallel_c_SW, L):
        prefactor = (
            np.sqrt(np.pi)
            / (8 * 2 ** (1 / 4))
            * k ** (m - 1 / 2)
            / (np.sin(theta) ** (m + 3 / 4))
            * np.exp(1j * 2 * np.pi)
            * np.exp(-1j * m * np.pi / 2)
            / gamma(m)
        )
        exponent_term = np.exp(-x_parallel_c_SW * k**3 / (2 * np.sin(theta) ** 4)) / (
            1 - 1j * np.exp(-L * k**3 / (2 * np.sin(theta) ** 4))
        )
        return prefactor * exponent_term

    def integrand(k):
        if mi == 1:
            Vm = V1(k, m, theta, x_para0_nw, L)
        elif mi == 2:
            Vm = V2(k, m, theta, x_para0_sw, L)
        return k * Vm * besselj(ni, k * r) * np.exp(1j * eps * k * z / np.tan(theta))

    result, _ = integrate.quad(
        lambda k: np.real(integrand(k)), 0, np.inf, epsabs=1e-8, epsrel=1e-8
    )
    result_imag, _ = integrate.quad(
        lambda k: np.imag(integrand(k)), 0, np.inf, epsabs=1e-8, epsrel=1e-8
    )

    return result + 1j * result_imag


def scale_r(E, s):
    """
    scale_r(E, s) Calculate dimensionless scaled length
    Parameters:
    - E: Ekman number
    - s: length scaling

    Returns:
    - Real value, dimensionless scaled length
    """
    return (E / scale_l**2) ** (s) * scale_l


def scale_f(E, s):
    """
    scale_f(E, s) Calculate dimensionless scaled velocity
    Parameters:
    - E: Ekman number
    - s: velocity scaling

    Returns:
    - Real value, dimensionless scaled velocity
    """
    return (E / scale_l**2) ** (s) * scale_l


def scale_rc(rc):
    """
    scale_rc(rc) aixsymmetry factor
    Parameters:
    - rc: critical radius

    Returns:
    - Real value, dimensionless critical radius
    """
    return rc / scale_l
