import matplotlib as mpl
from cycler import cycler

def set_params(
        fontsize = 12,
        legendfontsize = 11
        ):
    mpl.rcParams["axes.prop_cycle"] = (
        cycler(color=[
        "#0072B2",
        "#D55E00",
        "#009E73",
        "#CC79A7",
        "#E69F00",
        "#56B4E9",
        "#000000",
        ]) +  cycler(linestyle=["-", "--", "-.", ":","--","-","-."])
    ) 
    mpl.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "figure.constrained_layout.use": True,
        "text.latex.preamble": r"""
            \usepackage[T1]{fontenc}
            \usepackage{amsmath,amssymb}
        """,

        "font.size": fontsize,
        "axes.labelsize": fontsize,
        "axes.titlesize": 12,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "legend.fontsize": legendfontsize,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "lines.dash_capstyle": "round",
        "lines.solid_capstyle": "round",
    })


def set_size(
        width_pt=483.69684, 
        fraction=0.8, 
        ratio=None
        ):
    if ratio is None:
        ratio = (5**0.5 - 1) / 2  # Golden ratio

    inches_per_pt = 1 / 72.27

    width = width_pt * fraction * inches_per_pt
    height = width * ratio

    return width, height