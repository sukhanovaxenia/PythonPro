"""Butina clustering on Tanimoto distances."""

import logging

import numpy as np
from rdkit.DataStructs.cDataStructs import BulkTanimotoSimilarity
from rdkit.ML.Cluster import Butina

from pipeline.molecules import Molecule

logger = logging.getLogger(__name__)


def clusterise(molecules: list[Molecule]) -> list[int]:
    """Perform Butina clustering algorithm on molecules."""
    fingerprints = [molecule.fingerprint for molecule in molecules]
    n = len(fingerprints)
    if n < 2:
        return [0] * n

    logger.info(
        "Clustering %d molecules (%d pairs, Butina threshold 0.7)", n, n * (n - 1) // 2
    )
    distances = np.zeros((n, n), dtype=np.float64)
    for i in range(1, n):
        row = BulkTanimotoSimilarity(
            fingerprints[i], fingerprints[:i], returnDistance=True
        )
        distances[i, :i] = row
        distances[:i, i] = distances[i, :i]

    clusters = Butina.ClusterData(distances, n, 0.7, isDistData=True)
    cluster_labels = [-1] * len(molecules)
    for cluster_id, members in enumerate(clusters):
        for idx in members:
            cluster_labels[idx] = cluster_id

    return cluster_labels
