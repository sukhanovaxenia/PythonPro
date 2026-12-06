"""Build the TMAP layout and render it with Faerun."""

import numpy as np
from faerun import Faerun
from tmap import TMAP

from pipeline.molecules import Molecule


def plot_graph(
    molecules: list[Molecule], cluster_labels: list[int], output_folder: str
) -> None:
    fingerprints = np.array(
        [list(molecule.fingerprint) for molecule in molecules],
        dtype=np.uint8,
    )
    n_neighbors = min(
        10, len(fingerprints) - 1
    )  # limit neighbors to avoid errors with small datasets
    x, y, s, t = TMAP(metric="jaccard", n_neighbors=n_neighbors).fit_transform(
        fingerprints
    )

    f = Faerun(view="front", coords=False, clear_color="#FFFFFF")
    f.add_scatter(
        name="molecules",
        data={
            "x": x,
            "y": y,
            "c": [
                cluster_labels,
                [molecule.LogP for molecule in molecules],
                [molecule.MW for molecule in molecules],
            ],
            "labels": [
                f"{molecule.smiles}__{molecule.mol_id}" for molecule in molecules
            ],
        },
        shader="smoothCircle",
        point_scale=10,
        colormap=["tab20", "viridis", "plasma"],
        categorical=[True, False, False],
        series_title=["Cluster", "LogP", "MolWt"],
        has_legend=True,
        legend_title=["Cluster", "LogP", "MolWt"],
    )
    f.add_tree(
        name="molecules_tree",
        data={"from": s, "to": t},
        point_helper="molecules",
        color="#222222",
    )
    f.plot("molecules", path=output_folder, template="smiles")
