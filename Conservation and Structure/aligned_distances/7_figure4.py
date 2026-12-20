"""Step 7, figure 4: what each method aligned on the real structures, for three HOMSTRAD sequence pairs.

    python 7_figure4.py

The two structures are superimposed with TM-align. Each residue pair a method aligned is joined by a
line: blue if the CA atoms are within 5 A, red if not. FoldMason is the run on experimental structures.

The cases were chosen by step 6. From families below 20% identity, take pairs with the same fold (TM-score at
least 0.65), 80-250 residues, and at least 80% of the reference's pairs within 5 A. Of those 197 pairs:
  A has the ARIES gain over MAFFT closest to the median of the families below 20% identity
  B has the largest ARIES gain over MAFFT
  C has the largest ARIES loss to MAFFT
Writes figure4.png. Needs PyMOL.
"""
import tempfile

import matplotlib.pyplot as plt
import numpy as np
from pymol import cmd

from helpers import CLOSE, column_positions, read_alignment, read_structure, structure_path, superimpose

CASES = [("A  Typical gain: laminin G-like domains of laminin \u03b12 and neurexin-1\u03b2  (1dyk light, 1c4r dark)",
          "laminin_G", "1dyka2", "1c4ra"),
         ("B  Largest gain: domains 2 and 3 of the E. coli DNA sliding clamp  (2pol; domain 2 light, domain 3 dark)",
          "DNA_pol3_beta", "2pola2", "2pola3"),
         ("C  Largest loss: laminin G-like domains 4 and 5 of laminin \u03b12  (1dyk; domain 4 light, domain 5 dark)",
          "laminin_G", "1dyka1", "1dyka2")]
METHODS = {"mafft": "MAFFT", "aries": "ARIES", "foldmason": "FoldMason*"}
BLUE, RED = (0.15, 0.49, 0.88), (0.93, 0.27, 0.28)


def draw_backbones(paths, coordinates):
    """Show the two superimposed chains as thin tubes, the first light grey and the second dark grey."""
    cmd.delete("all")
    for name, grey in (("one", "grey80"), ("two", "grey25")):
        cmd.load(str(paths[name]), name)
        cmd.remove(f"{name} and not name CA")
        cmd.load_coords(list(coordinates[name].values()), name)
        cmd.color(grey, name)
    cmd.hide("everything")
    cmd.set("cartoon_trace_atoms", 1)
    cmd.cartoon("tube")
    cmd.set("cartoon_tube_radius", 0.28)
    cmd.show("cartoon")
    cmd.bg_color("white")
    cmd.set("ray_shadows", 0)
    cmd.set("orthoscopic", 1)
    cmd.orient()
    cmd.zoom("all", 2)


def draw_lines(pairs, coordinates):
    """Join the aligned residues. Returns how many are close."""
    shape, close = [], 0
    for i, j in pairs:
        start, end = np.array(coordinates["one"][i]), np.array(coordinates["two"][j])
        is_close = np.linalg.norm(start - end) <= CLOSE
        colour = BLUE if is_close else RED
        shape += [9.0, *start, *end, 0.18, *colour, *colour]        # 9.0 is PyMOL's code for a cylinder
        close += is_close
    cmd.delete("lines")
    cmd.load_cgo(shape, "lines", zoom=0)
    return close


def crop(pictures):
    """Trim the white border by the same amount from every picture of a case."""
    drawn = np.any([picture.min(axis=2) < 0.98 for picture in pictures], axis=0)
    rows, columns = np.where(drawn.any(axis=1))[0], np.where(drawn.any(axis=0))[0]
    return [picture[rows[0]:rows[-1] + 1, columns[0]:columns[-1] + 1] for picture in pictures]


if __name__ == "__main__":
    figure = plt.figure(figsize=(10, 9.9), layout="constrained")
    for part, (title, family, one, two) in zip(figure.subfigures(len(CASES), 1, hspace=0.06), CASES):
        reference = read_alignment("reference", family)
        sequences = {"one": reference[one].replace("-", ""), "two": reference[two].replace("-", "")}
        paths = {n: structure_path(family, s) for n, s in (("one", one), ("two", two))}
        original = {n: read_structure(path) for n, path in paths.items()}
        coordinates = {"one": superimpose(original["one"], original["two"], sequences["one"], sequences["two"])[0],
                       "two": original["two"]}
        draw_backbones(paths, coordinates)

        pictures, labels = [], []
        for method, name in METHODS.items():
            rows = read_alignment(method, family)
            columns = zip(column_positions(rows[one], sequences["one"], original["one"]),
                          column_positions(rows[two], sequences["two"], original["two"]))
            pairs = [(i, j) for i, j in columns if i in coordinates["one"] and j in coordinates["two"]]
            close = draw_lines(pairs, coordinates)
            labels.append(f"{name}: {close} of {len(pairs)} within 5 \u00c5 ({close / len(pairs):.0%})")
            with tempfile.TemporaryDirectory() as folder:
                cmd.png(f"{folder}/picture.png", width=1300, height=1000, ray=1)
                pictures.append(plt.imread(f"{folder}/picture.png")[:, :, :3])
        part.suptitle(title, x=0.01, ha="left", fontweight="bold", fontsize=11)
        for panel, picture, label in zip(part.subplots(1, len(METHODS)), crop(pictures), labels):
            panel.imshow(picture)
            panel.set_title(label, fontsize=10)
            panel.axis("off")
        print(family, one, two, *labels, sep="\n  ")
    keys = [plt.Line2D([], [], color=BLUE, linewidth=3, label="Aligned residues within 5 \u00c5"),
            plt.Line2D([], [], color=RED, linewidth=3, label="Aligned residues further apart")]
    figure.legend(handles=keys, loc="outside lower center", ncol=2, frameon=False,
                  title="* FoldMason aligned the experimental structures", title_fontsize=9)
    figure.savefig("figure4.png", dpi=300, bbox_inches="tight", facecolor="white")
