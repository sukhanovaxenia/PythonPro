"""Properties of one validated molecule."""

import logging
from typing import Self

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdFingerprintGenerator, rdMolDescriptors

logger = logging.getLogger(__name__)


class Molecule:
    MAX_MOLECULAR_WEIGHT = 500
    MAX_LOG_P = 5
    MAX_HBD = 5
    MAX_HBA = 10

    FINGERPRINT_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=4096
    )

    def __init__(self, mol_id: str, smiles: str, molecule: Chem.Mol) -> None:
        self.mol_id = mol_id
        self.smiles = smiles

        self.fingerprint = self.FINGERPRINT_GENERATOR.GetFingerprint(molecule)
        self.MW = Descriptors.MolWt(molecule)
        self.LogP = Crippen.MolLogP(molecule)
        self.TPSA = rdMolDescriptors.CalcTPSA(molecule)
        self.HBD = rdMolDescriptors.CalcNumHBD(molecule)
        self.HBA = rdMolDescriptors.CalcNumHBA(molecule)
        self.RotBonds = rdMolDescriptors.CalcNumRotatableBonds(molecule)
        self.Rings = rdMolDescriptors.CalcNumRings(molecule)
        self.QED = Descriptors.qed(molecule)

    @classmethod
    def from_row(cls, row: dict) -> Self | None:
        mol_id = row.get("mol_id")
        smiles = row.get("smiles")
        if (
            not isinstance(mol_id, str)
            or not mol_id.strip()
            or not isinstance(smiles, str)
            or not smiles.strip()
        ):
            logger.debug(
                "Expected non-empty strings for mol_id and smiles, got %r and %r",
                mol_id,
                smiles,
            )
            return None
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            return None
        return cls(mol_id, smiles, molecule)

    @property
    def ro5_pass(self) -> bool:
        return (
            self.MW <= self.MAX_MOLECULAR_WEIGHT
            and self.LogP <= self.MAX_LOG_P
            and self.HBD <= self.MAX_HBD
            and self.HBA <= self.MAX_HBA
        )

    def to_report(self) -> dict:
        """Build one row of the processed CSV."""
        return {
            "mol_id": self.mol_id,
            "smiles": self.smiles,
            "MW": self.MW,
            "LogP": self.LogP,
            "TPSA": self.TPSA,
            "HBD": self.HBD,
            "HBA": self.HBA,
            "RotBonds": self.RotBonds,
            "Rings": self.Rings,
            "QED": self.QED,
            "Ro5_pass": self.ro5_pass,
        }
