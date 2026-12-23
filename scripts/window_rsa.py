"""Area-weighted window RSA."""

TIEN = {
    "A": 129,
    "R": 274,
    "N": 195,
    "D": 193,
    "C": 167,
    "Q": 225,
    "E": 223,
    "G": 104,
    "H": 224,
    "I": 197,
    "L": 201,
    "K": 236,
    "M": 224,
    "F": 240,
    "P": 159,
    "S": 155,
    "T": 172,
    "W": 285,
    "Y": 263,
    "V": 174,
}


def window_rsa(residues, positions):
    """Divide total SASA by the sum of residue-specific maxima."""
    positions = tuple(positions)
    if not positions:
        raise ValueError("Empty RSA window")
    area = sum(residues[p][0] for p in positions)
    maximum = sum(TIEN[residues[p][1]] for p in positions)
    return area / maximum
