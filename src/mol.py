"""
Modul: Kalkulasi Mol dan Massa Molar
IF3211 Domain-Specific Computation
Topik: Mol, Molaritas, dan Larutan Biologis
"""

import re
from typing import Optional

# ─── Konstanta ───────────────────────────────────────────────────────────────
AVOGADRO      = 6.02214076e23   # partikel/mol
VOLUME_STP    = 22.414          # L/mol pada STP (0°C, 1 atm)
VOLUME_RTP    = 24.465          # L/mol pada RTP (25°C, 1 atm)
R_GAS         = 0.08206         # L·atm/mol·K

# Massa atom relatif (g/mol) — elemen umum dalam biologi
MASSA_ATOM: dict[str, float] = {
    "H":  1.008,  "C":  12.011, "N":  14.007, "O":  15.999,
    "Na": 22.990, "Mg": 24.305, "P":  30.974, "S":  32.06,
    "Cl": 35.45,  "K":  39.098, "Ca": 40.078, "Fe": 55.845,
    "Cu": 63.546, "Zn": 65.38,  "I":  126.90, "Br": 79.904,
    "F":  18.998, "Mn": 54.938, "Co": 58.933, "Ni": 58.693,
    "Se": 78.971, "Mo": 95.96,
}


# ─── Parsing Rumus Kimia ──────────────────────────────────────────────────────
def parse_formula(formula: str) -> dict[str, int]:
    """
    Parse rumus kimia menjadi dict {elemen: jumlah}.
    Mendukung: H2O, NaCl, C6H12O6, Ca(OH)2, Mg(HCO3)2, dst.
    """
    def parse_segment(s: str) -> dict[str, int]:
        counts: dict[str, int] = {}
        i = 0
        while i < len(s):
            if s[i] == '(':
                # Cari penutup kurung
                depth, j = 1, i + 1
                while j < len(s) and depth:
                    depth += (s[j] == '(') - (s[j] == ')')
                    j += 1
                inner = parse_segment(s[i+1:j-1])
                # Ambil multiplier setelah kurung tutup
                k = j
                while k < len(s) and s[k].isdigit():
                    k += 1
                mult = int(s[j:k]) if k > j else 1
                for el, cnt in inner.items():
                    counts[el] = counts.get(el, 0) + cnt * mult
                i = k
            elif s[i].isupper():
                # Elemen kimia
                j = i + 1
                while j < len(s) and s[j].islower():
                    j += 1
                el = s[i:j]
                k = j
                while k < len(s) and s[k].isdigit():
                    k += 1
                cnt = int(s[j:k]) if k > j else 1
                counts[el] = counts.get(el, 0) + cnt
                i = k
            else:
                i += 1
        return counts

    return parse_segment(formula)


def hitung_massa_molar(formula: str) -> tuple[float, dict[str, int]]:
    """
    Menghitung massa molar senyawa dari rumus kimianya.

    Returns:
        (massa_molar_g_per_mol, dict_komposisi_elemen)
    Raises:
        ValueError jika elemen tidak dikenali.
    """
    komposisi = parse_formula(formula)
    massa = 0.0
    for el, cnt in komposisi.items():
        if el not in MASSA_ATOM:
            raise ValueError(f"Elemen '{el}' tidak dikenali. Periksa rumus kimia.")
        massa += MASSA_ATOM[el] * cnt
    return round(massa, 4), komposisi


# ─── Kalkulasi Mol ────────────────────────────────────────────────────────────
def mol_dari_massa(massa_g: float, massa_molar: float) -> float:
    """n = m / Mr  →  mol"""
    if massa_molar <= 0:
        raise ValueError("Massa molar harus > 0.")
    return round(massa_g / massa_molar, 6)


def massa_dari_mol(n_mol: float, massa_molar: float) -> float:
    """m = n × Mr  →  gram"""
    return round(n_mol * massa_molar, 4)


def jumlah_partikel(n_mol: float) -> float:
    """N = n × NA  →  jumlah partikel (atom/molekul/ion)"""
    return n_mol * AVOGADRO


def mol_dari_partikel(n_partikel: float) -> float:
    """n = N / NA"""
    return round(n_partikel / AVOGADRO, 6)


def volume_gas_stp(n_mol: float) -> float:
    """V = n × 22.414 L  (pada STP: 0°C, 1 atm)"""
    return round(n_mol * VOLUME_STP, 4)


def volume_gas_rtp(n_mol: float) -> float:
    """V = n × 24.465 L  (pada RTP: 25°C, 1 atm)"""
    return round(n_mol * VOLUME_RTP, 4)


def mol_dari_volume_gas(volume_L: float, kondisi: str = "STP") -> float:
    """n = V / Vm  (pada STP atau RTP)"""
    Vm = VOLUME_STP if kondisi.upper() == "STP" else VOLUME_RTP
    return round(volume_L / Vm, 6)


# ─── Stoikiometri Dasar ───────────────────────────────────────────────────────
def stoikiometri(n_diketahui: float, koef_diketahui: int, koef_dicari: int) -> float:
    """
    Menghitung mol zat yang dicari berdasarkan rasio stoikiometri.
    n_dicari = n_diketahui × (koef_dicari / koef_diketahui)
    """
    if koef_diketahui <= 0:
        raise ValueError("Koefisien harus > 0.")
    return round(n_diketahui * koef_dicari / koef_diketahui, 6)


# ─── Ringkasan Lengkap ────────────────────────────────────────────────────────
def ringkasan_senyawa(formula: str, massa_g: Optional[float] = None,
                      n_mol: Optional[float] = None) -> dict:
    """
    Memberikan ringkasan lengkap kalkulasi mol untuk suatu senyawa.
    Harus memasukkan salah satu: massa_g atau n_mol.
    """
    Mr, komposisi = hitung_massa_molar(formula)

    if massa_g is not None:
        n = mol_dari_massa(massa_g, Mr)
    elif n_mol is not None:
        n = n_mol
        massa_g = massa_dari_mol(n, Mr)
    else:
        raise ValueError("Masukkan massa_g atau n_mol.")

    return {
        "formula":          formula,
        "komposisi":        komposisi,
        "massa_molar":      Mr,
        "massa_g":          round(massa_g, 4),
        "n_mol":            n,
        "jumlah_partikel":  jumlah_partikel(n),
        "volume_stp_L":     volume_gas_stp(n),
        "volume_rtp_L":     volume_gas_rtp(n),
    }
