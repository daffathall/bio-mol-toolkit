"""
Modul: Molaritas, Pengenceran, dan Konsentrasi Larutan
IF3211 Domain-Specific Computation
Topik: Mol, Molaritas, dan Larutan Biologis
"""

import math
from typing import Optional
from src.mol import hitung_massa_molar, mol_dari_massa

# ─── Konstanta Biologis ───────────────────────────────────────────────────────
# Konsentrasi fisiologis normal (mM) dalam plasma darah manusia
KONSENTRASI_FISIOLOGIS = {
    "Glukosa (C6H12O6)":    5.0,     # 5 mM → 90 mg/dL (normal puasa)
    "NaCl":                 154.0,   # ~154 mM (larutan isotonic)
    "NaHCO3":               24.0,    # 24 mM (bikarbonat plasma)
    "KCl":                  4.5,     # 4.5 mM
    "CaCl2":                2.5,     # 2.5 mM
    "MgCl2":                0.8,     # 0.8 mM
    "Na2HPO4":              1.0,     # 1 mM (fosfat inorganik)
}


# ─── Molaritas ────────────────────────────────────────────────────────────────
def hitung_molaritas(n_mol: float, volume_L: float) -> float:
    """
    M = n / V   [mol/L = M]
    """
    if volume_L <= 0:
        raise ValueError("Volume harus > 0 L.")
    return round(n_mol / volume_L, 6)


def hitung_molaritas_dari_massa(massa_g: float, formula: str, volume_L: float) -> float:
    """
    Menghitung molaritas langsung dari massa zat terlarut.
    M = (massa_g / Mr) / V_L
    """
    Mr, _ = hitung_massa_molar(formula)
    n = mol_dari_massa(massa_g, Mr)
    return hitung_molaritas(n, volume_L)


def massa_untuk_molaritas(molaritas_M: float, formula: str, volume_L: float) -> float:
    """
    Berapa gram zat yang diperlukan untuk membuat larutan dengan molaritas target?
    m = M × V × Mr
    """
    Mr, _ = hitung_massa_molar(formula)
    n = molaritas_M * volume_L
    return round(n * Mr, 4)


def mol_dalam_larutan(molaritas_M: float, volume_L: float) -> float:
    """n = M × V"""
    return round(molaritas_M * volume_L, 6)


# ─── Pengenceran ──────────────────────────────────────────────────────────────
def pengenceran_c1v1_c2v2(C1: Optional[float] = None, V1: Optional[float] = None,
                           C2: Optional[float] = None, V2: Optional[float] = None) -> float:
    """
    Hukum Pengenceran: C1·V1 = C2·V2
    Masukkan 3 nilai, hitung yang ke-4 (beri nilai None pada yang ingin dihitung).
    """
    nilai = [C1, V1, C2, V2]
    none_count = nilai.count(None)
    if none_count != 1:
        raise ValueError("Tepat satu parameter harus bernilai None (yang ingin dihitung).")

    if C1 is None:
        return round((C2 * V2) / V1, 6)
    elif V1 is None:
        return round((C2 * V2) / C1, 6)
    elif C2 is None:
        return round((C1 * V1) / V2, 6)
    else:  # V2 is None
        return round((C1 * V1) / C2, 6)


def pengenceran_serial(C_awal: float, faktor_pengenceran: float,
                        n_langkah: int) -> list[dict]:
    """
    Simulasi pengenceran serial (serial dilution).
    Setiap langkah: C_baru = C_lama / faktor_pengenceran.

    Returns:
        List dict berisi setiap langkah pengenceran.
    """
    if faktor_pengenceran <= 1:
        raise ValueError("Faktor pengenceran harus > 1.")
    hasil = []
    C = C_awal
    for i in range(n_langkah + 1):
        hasil.append({
            "langkah":     i,
            "konsentrasi": round(C, 8),
            "log10_C":     round(math.log10(C), 4) if C > 0 else float('-inf'),
            "label":       f"10^{-i}" if i > 0 else "Stok",
        })
        C /= faktor_pengenceran
    return hasil


def pencampuran_larutan(C1: float, V1: float, C2: float, V2: float) -> dict:
    """
    Mencampur dua larutan (zat terlarut sama).
    C_campuran = (C1·V1 + C2·V2) / (V1 + V2)
    """
    V_total = V1 + V2
    C_campuran = (C1 * V1 + C2 * V2) / V_total
    return {
        "C1_M": C1, "V1_L": V1, "n1_mol": round(C1*V1, 6),
        "C2_M": C2, "V2_L": V2, "n2_mol": round(C2*V2, 6),
        "V_total_L":    round(V_total, 4),
        "C_campuran_M": round(C_campuran, 6),
    }


# ─── Konsentrasi Lain ─────────────────────────────────────────────────────────
def persen_massa(massa_terlarut_g: float, massa_larutan_g: float) -> float:
    """%(m/m) = (massa terlarut / massa larutan) × 100"""
    return round((massa_terlarut_g / massa_larutan_g) * 100, 4)


def persen_volume(volume_terlarut_mL: float, volume_larutan_mL: float) -> float:
    """%(v/v) = (volume terlarut / volume larutan) × 100"""
    return round((volume_terlarut_mL / volume_larutan_mL) * 100, 4)


def molaritas_dari_persen_massa(persen_m: float, densitas_g_mL: float,
                                 formula: str) -> float:
    """
    Konversi %m/m → Molaritas.
    M = (persen_m/100 × densitas × 1000) / Mr
    """
    Mr, _ = hitung_massa_molar(formula)
    M = (persen_m / 100.0 * densitas_g_mL * 1000.0) / Mr
    return round(M, 4)


def normalitas(molaritas: float, ekuivalen: int) -> float:
    """N = M × n_ekuivalen"""
    return round(molaritas * ekuivalen, 6)


def molalitas(n_mol_terlarut: float, massa_pelarut_kg: float) -> float:
    """m = n / kg_pelarut  [mol/kg]"""
    return round(n_mol_terlarut / massa_pelarut_kg, 6)


def fraksi_mol(n_terlarut: float, n_pelarut: float) -> dict:
    """X_terlarut = n_terlarut / (n_terlarut + n_pelarut)"""
    n_total = n_terlarut + n_pelarut
    return {
        "X_terlarut": round(n_terlarut / n_total, 6),
        "X_pelarut":  round(n_pelarut / n_total, 6),
    }


# ─── Konversi Satuan Konsentrasi ──────────────────────────────────────────────
def mmol_per_L_ke_mg_per_dL(mM: float, Mr: float) -> float:
    """Konversi mM → mg/dL (umum dalam klinik)"""
    return round(mM * Mr * 0.1, 4)


def mg_per_dL_ke_mmol_per_L(mg_dL: float, Mr: float) -> float:
    """Konversi mg/dL → mM"""
    return round(mg_dL / (Mr * 0.1), 4)
