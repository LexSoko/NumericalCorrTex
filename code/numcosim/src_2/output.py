"""Small shared helpers for reproducible figures and CSV output."""
from pathlib import Path
import csv
import matplotlib.pyplot as plt
from plot_setup import set_params, set_size

OUT = Path(__file__).resolve().parent / "plots"


def axes(ratio=None):
    set_params()
    return plt.subplots(figsize=set_size(ratio=ratio))


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / (name + ".pdf"))
    fig.savefig(OUT / (name + ".png"), dpi=300)
    plt.close(fig)


def write_csv(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT / (name + ".csv")).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
