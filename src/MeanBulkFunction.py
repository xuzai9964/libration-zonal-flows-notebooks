import numpy as np

####################################################
# Mean Bulk Function
# These functions are from the paper Libration-Induced Mean Flow in a Spherical Shell, see the reference below:
# @article{sauret2013,
#   title = {Libration-Induced Mean Flow in a Spherical Shell},
#   author = {Sauret, Alban and Le Diz{\`e}s, St{\'e}phane},
#   year = {2013},
#   journal = {Journal of Fluid Mechanics},
#   volume = {718},
#   pages = {181--209},
#   issn = {0022-1120, 1469-7645},
#   doi = {10.1017/jfm.2012.604}
# }

####################################################
"""
Function Fw for omega>2
"""


def Fw(r, w):
    theta = np.arcsin(r)
    sp = np.sqrt(w / 2 + np.cos(theta))

    inner_value = w / 2 - np.cos(theta)
    sm = np.sqrt(np.maximum(inner_value, 0))

    eps = 1e-15
    sp = np.maximum(sp, eps)
    sm = np.maximum(sm, eps)

    FCor = -(
        (sp**3 + sm**3) * np.sin(theta) ** 4 / (32 * sp**3 * sm**3)
        + (sm - sp) * np.cos(theta) * np.sin(theta) ** 2 / (8 * sp * sm)
    ) * (
        (sp - np.sqrt(np.cos(theta))) / (sp**2 - np.cos(theta))
        - (sm - np.sqrt(np.cos(theta))) / (sm**2 + np.cos(theta))
    )

    F1c = (
        np.sin(theta) ** 2
        * (sp + np.sqrt(np.cos(theta)))
        * (2 * sp**2 - 2 * sp * np.sqrt(np.cos(theta)) + np.cos(theta))
        * (1 + 4 * sp**2 * np.cos(theta) - np.cos(theta) ** 2)
        / (32 * sp**3 * (np.cos(theta) ** 2 + 4 * sp**4))
    )

    F1d = (
        np.sin(theta) ** 2
        * (sm + np.sqrt(np.cos(theta)))
        * (2 * sm**2 - 2 * sm * np.sqrt(np.cos(theta)) + np.cos(theta))
        * (1 - 4 * sm**2 * np.cos(theta) - np.cos(theta) ** 2)
        / (32 * sm**3 * (np.cos(theta) ** 2 + 4 * sm**4))
    )

    F1e = (
        -(
            (sm**2 + sp**2)
            * (
                sm**6
                + 7 * sp**2 * sm**4
                + 8 * sm**7 * sp**3
                - 7 * sm**2 * sp**4
                + 16 * sm**5 * sp**5
                - sp**6
                + 4 * sp**3 * sm**3 * (-3 + 2 * sp**4)
            )
            + (
                4 * sm**6 * sp
                - sm**4 * sp**3
                - 16 * sm**2 * sp**5
                - 3 * sp**7
                + 4 * sm**5 * sp**2 * (-3 + 16 * sp**4)
                + sp**4 * sm**3 * (-19 + 32 * sp**4)
                + sm**7 * (-1 + 32 * sp**4)
            )
            * np.sqrt(np.cos(theta))
            + (
                4 * sm**8 * sp**2
                - 3 * sp**6
                + sm**6 * (1 - 20 * sp**4)
                + sm**2 * sp**4 * (-11 + 4 * sp**4)
                + 4 * sp**3 * sm**3 * (-3 + 16 * sp**4)
                + sm**5 * (-4 * sp + 64 * sp**5)
                + sm**4 * (sp**2 - 20 * sp**6)
            )
            * np.cos(theta)
            - (
                4 * sm**7 * sp**2
                + 4 * sm**6 * sp**3
                + sp**5
                + 56 * sm**4 * sp**5
                + sm**3 * sp**2 * (3 - 76 * sp**4)
                + sm**5 * (1 - 8 * sp**4)
                + 3 * sp**3 * sm**2 * (1 - 4 * sp**4)
            )
            * np.cos(theta) ** (3 / 2)
            + (
                -(sm**8)
                - 4 * sm**6 * sp**2
                - 4 * sp**3 * sm**5
                - 48 * sm**4 * sp**4
                + 60 * sp**5 * sm**3
                + 20 * sm**2 * sp**6
                + sp**8
            )
            * np.cos(theta) ** 2
            + (
                sm**7
                - 4 * sm**6 * sp
                + 8 * sm**5 * sp**2
                - 11 * sm**4 * sp**3
                + 31 * sp**4 * sm**3
                + 20 * sm**2 * sp**5
                + 3 * sp**7
            )
            * np.cos(theta) ** (5 / 2)
            + (
                -(sm**6)
                + 4 * sm**5 * sp
                - sp**2 * sm**4
                + 12 * sp**3 * sm**3
                + 11 * sm**2 * sp**4
                + 3 * sp**6
            )
            * np.cos(theta) ** 3
            + (sm**5 + 3 * sm**3 * sp**2 + 3 * sp**3 * sm**2 + sp**5)
            * np.cos(theta) ** (7 / 2)
        )
        * np.sin(theta) ** 2
        / (
            32
            * sm**3
            * sp**3
            * (sm**2 + sp**2)
            * (sm**2 + sp**2 + 2 * sp * np.sqrt(np.cos(theta)) + np.cos(theta)) ** 2
        )
    )

    F1f = (1 / 4) * np.sin(theta) ** 2

    F = FCor + F1c + F1d + F1e + F1f
    return F / r**2


"""
Function Fwsmall for omega<2
"""


def Fwsmall(r, w):
    theta = np.arcsin(r)
    sp = np.sqrt(w / 2 + np.cos(theta))

    inner_value = -w / 2 + np.cos(theta)
    sm = np.sqrt(np.maximum(inner_value, 0))

    eps = 1e-15
    sp = np.maximum(sp, eps)
    sm = np.maximum(sm, eps)

    F1 = np.sin(theta) ** 2 / 32 * 8
    F2 = (
        np.sin(theta) ** 2
        / 32
        * (
            (sp + np.sqrt(np.cos(theta)))
            * (4 * sp**2 * np.cos(theta) + np.sin(theta) ** 2)
            / (sp**3 * (2 * sp**2 + 2 * sp * np.sqrt(np.cos(theta)) + np.cos(theta)))
        )
    )
    F3 = (
        np.sin(theta) ** 2
        / 32
        * (
            (sm + np.sqrt(np.cos(theta)))
            * (4 * sm**2 * np.cos(theta) + np.sin(theta) ** 2)
            / (sm**3 * (2 * sm**2 + 2 * sm * np.sqrt(np.cos(theta)) + np.cos(theta)))
        )
    )
    F4 = (
        np.sin(theta) ** 2
        / 32
        * (
            -4
            * (sm**3 + sm**2 * np.sqrt(np.cos(theta)) + (sm + sp) * np.cos(theta))
            / (sp * sm * (sm + np.sqrt(np.cos(theta))))
        )
    )
    F5 = (
        np.sin(theta) ** 2
        / 32
        * (
            -(sm**4)
            * np.sin(theta) ** 2
            * (sm + np.sqrt(np.cos(theta)) + np.cos(theta) * (sp**3 + sm**3) / sm**4)
            / (np.cos(theta) * sm**3 * sp**3 * (sm + np.sqrt(np.cos(theta))))
        )
    )
    F6 = (
        np.sin(theta) ** 2
        / 32
        * (
            -4
            * (sp**3 + sp**2 * np.sqrt(np.cos(theta)) + (sm + sp) * np.cos(theta))
            / (sp * sm * (sp + np.sqrt(np.cos(theta))))
        )
    )
    F7 = (
        np.sin(theta) ** 2
        / 32
        * (
            -(sp**4)
            * np.sin(theta) ** 2
            * (sp + np.sqrt(np.cos(theta)) + np.cos(theta) * (sp**3 + sm**3) / sp**4)
            / (np.cos(theta) * sm**3 * sp**3 * (sp + np.sqrt(np.cos(theta))))
        )
    )
    F8 = (
        np.sin(theta) ** 2
        / 32
        * (
            1
            / (
                np.cos(theta)
                * sm**3
                * sp**3
                * (sm + sp)
                * (sm + sp + np.sqrt(np.cos(theta))) ** 2
            )
            * (
                -8
                * sm**2
                * sp**2
                * (sm + sp)
                * np.cos(theta) ** 2
                * (sp - sm) ** 2
                * (np.cos(theta) - 1)
                + 4
                * sm**2
                * sp**2
                * (sm - sp) ** 2
                * np.cos(theta) ** (5 / 2)
                * (1 + 2 * (sm + sp) * np.sqrt(np.cos(theta)))
                + np.cos(theta)
                * (
                    sm
                    * sp
                    * (sm + sp)
                    * (
                        2 * (2 * sm**2 - 3 * sm * sp + 2 * sp**2) * np.sin(theta) ** 2
                        + 4 * sm**5 * sp
                        - 8 * sm**3 * sp**3
                        + 4 * sm * sp**5
                    )
                    + 2 * (sm**5 + sp**5) * np.sin(theta) ** 2
                )
                + (sm + sp) ** 2
                * (sm**4 + sp**4)
                * np.sin(theta) ** 2
                * ((sm + sp) + 2 * np.sqrt(np.cos(theta)))
                + np.cos(theta) ** (3 / 2)
                * (
                    8 * sp**2 * sm**2 * (sm**2 - sp**2) ** 2
                    + (sm**4 + sp**4 + sm * sp * (sm - sp) ** 2) * np.sin(theta) ** 2
                )
            )
        )
    )
    F = F1 + F2 + F3 + F4 + F5 + F6 + F7 + F8
    return F / r**2
