"""Published amino-acid property scales used by the aggregation module.

Both tables below are standard numeric property scales reproduced from the
primary literature:

* ``KYTE_DOOLITTLE`` -- hydropathy index, Kyte J. & Doolittle R.F. (1982),
  *Journal of Molecular Biology* 157(1):105-132.
* ``CHOU_FASMAN_BETA`` -- conformational parameter for the beta-sheet state
  (P-beta), Chou P.Y. & Fasman G.D. (1978), *Advances in Enzymology* 47:45-148.
* ``SIDE_CHAIN_PKA`` -- consensus ionisable side-chain pKa values and terminal
  pKa values, as commonly tabulated in biochemistry references and used here
  for Henderson-Hasselbalch net-charge calculation.

No prose from any source is reproduced; only the numeric constants are used.
"""

from __future__ import annotations

from typing import Final

#: One-letter codes of the 20 proteinogenic amino acids.
AMINO_ACIDS: Final[str] = "ACDEFGHIKLMNPQRSTVWY"

#: Kyte-Doolittle hydropathy index (higher = more hydrophobic).
KYTE_DOOLITTLE: Final[dict[str, float]] = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}

#: Chou-Fasman beta-sheet conformational parameter (P-beta); >1 favours sheet.
CHOU_FASMAN_BETA: Final[dict[str, float]] = {
    "A": 0.83,
    "R": 0.93,
    "N": 0.89,
    "D": 0.54,
    "C": 1.19,
    "Q": 1.10,
    "E": 0.37,
    "G": 0.75,
    "H": 0.87,
    "I": 1.60,
    "L": 1.30,
    "K": 0.74,
    "M": 1.05,
    "F": 1.38,
    "P": 0.55,
    "S": 0.75,
    "T": 1.19,
    "W": 1.37,
    "Y": 1.47,
    "V": 1.70,
}

#: Ionisable side-chain pKa values used for net-charge estimation.
SIDE_CHAIN_PKA: Final[dict[str, float]] = {
    "D": 3.9,
    "E": 4.3,
    "C": 8.3,
    "Y": 10.1,
    "H": 6.0,
    "K": 10.5,
    "R": 12.5,
}

#: Residues whose side chain carries a positive charge when protonated.
CATIONIC_RESIDUES: Final[frozenset[str]] = frozenset({"H", "K", "R"})

#: Residues whose side chain carries a negative charge when deprotonated.
ANIONIC_RESIDUES: Final[frozenset[str]] = frozenset({"D", "E", "C", "Y"})

#: Alpha-amino and alpha-carboxyl terminal pKa values.
N_TERMINUS_PKA: Final[float] = 9.6
C_TERMINUS_PKA: Final[float] = 2.3

#: Minimum and maximum of the Kyte-Doolittle scale, used for normalisation.
KD_MIN: Final[float] = min(KYTE_DOOLITTLE.values())
KD_MAX: Final[float] = max(KYTE_DOOLITTLE.values())

#: Minimum and maximum of the Chou-Fasman beta scale, used for normalisation.
BETA_MIN: Final[float] = min(CHOU_FASMAN_BETA.values())
BETA_MAX: Final[float] = max(CHOU_FASMAN_BETA.values())


def validate_sequence(sequence: str) -> str:
    """Return an upper-cased sequence after checking it is a valid peptide.

    Parameters
    ----------
    sequence:
        A one-letter amino-acid sequence. Whitespace is ignored.

    Raises
    ------
    ValueError
        If the sequence is empty or contains non-standard residue codes.
    """
    cleaned = "".join(sequence.split()).upper()
    if not cleaned:
        raise ValueError("sequence must contain at least one residue")
    unknown = sorted(set(cleaned) - set(AMINO_ACIDS))
    if unknown:
        raise ValueError(f"unsupported residue code(s): {', '.join(unknown)}")
    return cleaned
