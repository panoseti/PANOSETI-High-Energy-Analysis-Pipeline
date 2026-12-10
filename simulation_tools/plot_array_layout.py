"""
Draws simulation_tools/array_layout.png from a CORSIKA card's TELESCOPE, CSCAT and ARRANG lines: the
telescopes on the ground (east right, north up), labelled with their CORSIKA (x, y) in m, and the
circle CSCAT throws shower cores in.

Usage: python simulation_tools/plot_array_layout.py [card] [output]
(defaults: configs/corsika.example.inp, simulation_tools/array_layout.png)
"""
import sys
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Circle

ROOT = Path(__file__).resolve().parent.parent


def read_card(path):
    """{"telescopes": [(name, x, y) in m], "cscat": the CSCAT values, "arrang": deg} from a CORSIKA card"""
    telescopes, card = [], {}
    for line in Path(path).read_text().splitlines():
        line, _, comment = line.partition("#")
        words = line.split()
        if not words:
            continue
        if words[0] == "TELESCOPE":
            x, y = float(words[1]) / 100, float(words[2]) / 100
            telescopes.append((comment.split()[0] if comment.strip() else f"T{len(telescopes) + 1}", x, y))
        else:
            card[words[0]] = words[1:]
    return {"telescopes": telescopes, "cscat": card["CSCAT"], "arrang": float(card["ARRANG"][0])}


def plot_layout(card):
    """the layout figure of read_card()'s card"""
    radius = float(card["cscat"][1]) / 100 # m; a 0 second value makes the area a circle
    fig, ax = plt.subplots(figsize=(7.5, 7.5), layout="constrained")
    ax.add_patch(Circle((0, 0), radius, facecolor="#2a6fdb", alpha=0.08, edgecolor="none"))
    circle = np.linspace(0, 2 * np.pi, 361)
    ax.plot(radius * np.cos(circle), radius * np.sin(circle), color="#2a6fdb", lw=1.5,
            label=f"CSCAT {' '.join(card['cscat'])}  (circle, r = {radius:g} m)")
    ax.plot(0, 0, "+", color="0.25", ms=14, mew=1)
    for name, x, y in card["telescopes"]:
        east, north = -y, x # CORSIKA's x is north, y west
        ax.plot(east, north, "o", color="#2a6fdb", ms=9, mec="white", mew=1.5)
        ax.annotate(f"{name}\n({x:.0f}, {y:.0f})", (east, north), xytext=(0, 10), textcoords="offset points",
                    ha="center", va="bottom", fontsize=9)
    # north arrow, and magnetic north ARRANG from it
    limit = radius + 100
    base, length = np.array([-0.92 * limit, -0.92 * limit]), 0.1 * limit
    ax.annotate("", base + [0, length], base, arrowprops={"arrowstyle": "->", "color": "0.3"})
    angle = np.radians(card["arrang"])
    ax.annotate("", base + length * np.array([np.sin(angle), np.cos(angle)]), base,
                arrowprops={"arrowstyle": "->", "color": "0.5", "ls": "--"})
    ax.text(*(base + [0, 1.15 * length]), "N = array x", fontsize=8, color="0.3", ha="center")
    ax.text(*(base + [0.4 * length, 0.6 * length]), "mag. N", fontsize=8, color="0.5")
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit), aspect="equal", xlabel="East (m)  = −array y",
           ylabel="North (m)  = array x", title=f"Array layout (ARRANG {card['arrang']:g}°), labels = CORSIKA (x, y) in m")
    ax.grid(color="0.92")
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    return fig


if __name__ == "__main__":
    card_path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "configs" / "corsika.example.inp"
    output = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "simulation_tools" / "array_layout.png"
    plot_layout(read_card(card_path)).savefig(output, dpi=150)
    print(f"wrote {output}")
