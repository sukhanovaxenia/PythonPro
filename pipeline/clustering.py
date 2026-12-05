"""Butina clustering on Tanimoto distances."""

from rdkit.DataStructs.cDataStructs import BulkTanimotoSimilarity
from rdkit.ML.Cluster import Butina

from pipeline.molecules import Molecule


def clusterise(molecules: list[Molecule]) -> list[int]:
    """Perform Butina clustering algorithm on molecules."""
    fingerprints = [molecule.fingerprint for molecule in molecules]
    distances = []
    for i in range(1, len(fingerprints)):
        similarity_scores = BulkTanimotoSimilarity(fingerprints[i], fingerprints[:i])
        distances.extend([1 - score for score in similarity_scores])

    clusters = Butina.ClusterData(distances, len(fingerprints), 0.7, isDistData=True)
    cluster_labels = [-1] * len(molecules)
    for cluster_id, members in enumerate(clusters):
        for idx in members:
            cluster_labels[idx] = cluster_id
    return cluster_labels
