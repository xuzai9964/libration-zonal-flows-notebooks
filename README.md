# Zonal flows driven by libration: JFM Notebooks

Jupyter notebooks that reproduce the figures of

> X. Chang, J. He, B. Favier & S. Le Dizès (2026).
> Zonal flows driven by libration in rotating spherical shells: the case of periodic characteristic paths.
> *Journal of Fluid Mechanics* **1026**, A15. [doi:10.1017/jfm.2025.10984](https://doi.org/10.1017/jfm.2025.10984)

These are the paper's **JFM Notebooks**, published by Cambridge University Press as the article's supplementary material
(see the *Supplementary materials* tab of the
[article page](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/zonal-flows-driven-by-libration-in-rotating-spherical-shells-the-case-of-periodic-characteristic-paths/84A46AE5A26E38879FC3FD4B382B6F48#supplementary-materials-tab)).
They are reorganised here so that they can be browsed and run from one place:
the seven notebooks sit in `notebooks/` and share a single `src/` and `data/` folder
(the published bundle has a separate copy of `src/` and `data/` next to each notebook).
The computations and the saved outputs are those of the published notebooks. The changes are: the data loaders in `src/` find `data/` from their own location, each notebook gained a first code cell that sets it up on Google Colab, and the notebook metadata of the original platform (CoCalc) was removed.

## What is in here

This is the **asymptotic code** of the paper, together with the numerical data it is compared against.

| Path | Content |
| --- | --- |
| `src/config.py` | Global parameters: libration frequency ω = √2, shell aspect ratio η = 0.35, beam angle θ = π/4, the lengths of the periodic characteristic path, the interaction points P1–P7 and the Ekman numbers. |
| `src/linearasy.py` | Linear asymptotic theory of the inertial-wave beams that follow the periodic characteristic path: the similarity function *G<sub>m</sub>* summed over the path, the beam amplitudes, the secondary weak-beam function *F<sub>m</sub>*, the axisymmetric solution near the rotation axis (*Q*, *W*), and the Ekman-number scalings of length and velocity. |
| `src/MeanBulkFunction.py` | Mean-flow bulk function *F*(*r*, ω) for ω > 2 and ω < 2, from Sauret & Le Dizès (2013, *J. Fluid Mech.* 718, 181–209). |
| `src/LoadData.py`, `data/nonlinearcuts.h5` | Cuts of the mean flow from the numerical simulations, for E = 10⁻¹⁰, 10⁻⁹, 3×10⁻⁹, 10⁻⁸ and 10⁻⁷ (5.6 MB). |
| `src/LoadScaling.py`, `data/cutscaling.yaml` | Ekman-number scaling exponents of each numerical cut, as plain YAML that can be edited to try other scalings. |
| `src/PlotTheme.py` | Matplotlib style of the figures (uses LaTeX for the labels). |

## Notebooks and figures

| Notebook | Figure(s) | What it shows | Run / view |
| --- | --- | --- | --- |
| `notebooks/figure05.ipynb` | 5 | Mean bulk flow: asymptotic bulk function vs numerical simulations | [Binder](https://mybinder.org/v2/gh/xuzai9964/libration-zonal-flows-notebooks/main?labpath=notebooks%2Ffigure05.ipynb) · [Colab](https://colab.research.google.com/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure05.ipynb) · [nbviewer](https://nbviewer.org/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure05.ipynb) |
| `notebooks/figure07.ipynb` | 7 | Mean flow at the interaction point P7: asymptotics vs simulations | [Binder](https://mybinder.org/v2/gh/xuzai9964/libration-zonal-flows-notebooks/main?labpath=notebooks%2Ffigure07.ipynb) · [Colab](https://colab.research.google.com/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure07.ipynb) · [nbviewer](https://nbviewer.org/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure07.ipynb) |
| `notebooks/figure08.ipynb` | 8 | Mean flow at the interaction point P3 | [Binder](https://mybinder.org/v2/gh/xuzai9964/libration-zonal-flows-notebooks/main?labpath=notebooks%2Ffigure08.ipynb) · [Colab](https://colab.research.google.com/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure08.ipynb) · [nbviewer](https://nbviewer.org/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure08.ipynb) |
| `notebooks/figure09.ipynb` | 9 | Mean flow at the interaction point P4 | [Binder](https://mybinder.org/v2/gh/xuzai9964/libration-zonal-flows-notebooks/main?labpath=notebooks%2Ffigure09.ipynb) · [Colab](https://colab.research.google.com/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure09.ipynb) · [nbviewer](https://nbviewer.org/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure09.ipynb) |
| `notebooks/figure10.ipynb` | 10 | Mean flow at the interaction point P5 (one strong and one weak beam) | [Binder](https://mybinder.org/v2/gh/xuzai9964/libration-zonal-flows-notebooks/main?labpath=notebooks%2Ffigure10.ipynb) · [Colab](https://colab.research.google.com/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure10.ipynb) · [nbviewer](https://nbviewer.org/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure10.ipynb) |
| `notebooks/figure11.ipynb` | 11 | Mean flow at the interaction point P1, near the rotation axis | [Binder](https://mybinder.org/v2/gh/xuzai9964/libration-zonal-flows-notebooks/main?labpath=notebooks%2Ffigure11.ipynb) · [Colab](https://colab.research.google.com/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure11.ipynb) · [nbviewer](https://nbviewer.org/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/figure11.ipynb) |
| `notebooks/mean-num-scaling.ipynb` | 6, 12–19 | Ekman-number scaling of the numerical mean-flow cuts (cut positions as in figure 4) | [Binder](https://mybinder.org/v2/gh/xuzai9964/libration-zonal-flows-notebooks/main?labpath=notebooks%2Fmean-num-scaling.ipynb) · [Colab](https://colab.research.google.com/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/mean-num-scaling.ipynb) · [nbviewer](https://nbviewer.org/github/xuzai9964/libration-zonal-flows-notebooks/blob/main/notebooks/mean-num-scaling.ipynb) |

The notebooks keep their saved outputs, so the figures can be seen on GitHub or nbviewer without running anything.

## Running the notebooks

The figures use LaTeX for their labels (`text.usetex` in `src/PlotTheme.py`), so a TeX installation with
`latex`, `dvipng` and the `cm-super` fonts is needed to run them.

- **Locally**, with conda:

  ```sh
  conda env create -f environment.yml
  conda activate libration-zonal-flows
  pip install jupyterlab
  jupyter lab notebooks/
  ```

  or with pip (Python 3.10): `pip install -r requirements.txt jupyterlab`.
- **Binder** builds the environment from `environment.yml` and installs LaTeX from `apt.txt`.
- **Colab**: the first code cell of each notebook runs only on Colab. It clones this repository, installs LaTeX
  (and any missing Python package) and moves into `notebooks/`; the first run takes a few minutes.

Each notebook runs in under a minute on a laptop.

## How to cite

If you use these notebooks, please cite the paper:

```bibtex
@article{chang2026libration,
  title   = {Zonal flows driven by libration in rotating spherical shells: the case of periodic characteristic paths},
  author  = {Chang, Xu and He, Jiyang and Favier, Benjamin and Le Diz{\`e}s, St{\'e}phane},
  journal = {Journal of Fluid Mechanics},
  volume  = {1026},
  pages   = {A15},
  year    = {2026},
  doi     = {10.1017/jfm.2025.10984}
}
```


## Licence

Licence: to be added.
