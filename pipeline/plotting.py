"""Build the TMAP layout and render it with Faerun."""

import logging
from dataclasses import dataclass

import numpy as np
from faerun import Faerun
from rdkit.DataStructs import ConvertToNumpyArray
from tmap import TMAP

from pipeline.molecules import Molecule

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class PlotSeries:
    field: str
    title: str
    colormap: str
    categorical: bool = False


DEFAULT_SERIES = (
    PlotSeries("cluster", "Cluster", "tab20", categorical=True),
    PlotSeries("LogP", "LogP", "viridis"),
    PlotSeries("MW", "MolWt", "plasma"),
)


def plot_graph(
    molecules: list[Molecule],
    cluster_labels: list[int],
    output_folder: str,
    *,
    series: tuple[PlotSeries, ...] = DEFAULT_SERIES,
) -> None:
    """Render one color series per configured molecule field or cluster assignment."""
    if len(molecules) < 2 or len(cluster_labels) != len(molecules):
        raise ValueError(
            "Plot requires at least two molecules and one cluster label per molecule"
        )
    fingerprints = np.empty(
        (len(molecules), molecules[0].fingerprint.GetNumBits()), dtype=np.uint8
    )
    for i, molecule in enumerate(molecules):
        ConvertToNumpyArray(molecule.fingerprint, fingerprints[i])
    n_neighbors = min(10, len(fingerprints) - 1)
    logger.info(
        "Building TMAP layout for %d molecules (%d neighbors)",
        len(molecules),
        n_neighbors,
    )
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
                cluster_labels
                if item.field == "cluster"
                else [getattr(m, item.field) for m in molecules]
                for item in series
            ],
            "labels": [
                f"{molecule.smiles}__{molecule.mol_id}" for molecule in molecules
            ],
        },
        shader="smoothCircle",
        point_scale=10,
        colormap=[item.colormap for item in series],
        categorical=[item.categorical for item in series],
        series_title=[item.title for item in series],
        has_legend=True,
        legend_title=[item.title for item in series],
    )
    f.add_tree(
        name="molecules_tree",
        data={"from": s, "to": t},
        point_helper="molecules",
        color="#222222",
    )
    f.plot("molecules", path=output_folder, template="smiles")
