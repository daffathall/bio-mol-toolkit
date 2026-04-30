"""
Modul: Larutan Buffer dan Keseimbangan Asam-Basa Biologis
IF3211 Domain-Specific Computation
Topik: Mol, Molaritas, dan Larutan Biologis

Referensi:
- Henderson-Hasselbalch: pH = pKa + log([A-]/[HA])
- Buffer capacity: β = dn / dpH  (van Slyke equation)
"""

import math
import numpy as np
from typing import Optional

# ─── Konstanta pKa Buffer Biologis ───────────────────────────────────────────
BUFFER_BIOLOGIS = {
    "Asam Karbonat / Bikarbonat (CO2/HCO3-)": {
        "pKa": 6.1,
        "deskripsi": "Buffer utama darah (pH 7.35-7.45), pKa efektif CO2 terlarut",
        "rentang_efektif": (5.1, 7.1),
        "fisiologis": True,
    },
    "Fosfat (H2PO4-/HPO42-)": {
        "pKa": 7.2,
        "deskripsi": "Buffer intrasel dan urin, dominan di dalam sel",
        "rentang_efektif": (6.2, 8.2),
        "fisiologis": True,
    },
    "Protein / Histidin": {
        "pKa": 6.0,
        "deskripsi": "Buffer hemoglobin dan protein plasma (gugus imidazol)",
        "rentang_efektif": (5.0, 7.0),
        "fisiologis": True,
    },
    "Amonia / Ammonium (NH3/NH4+)": {
        "pKa": 9.25,
        "deskripsi": "Buffer urin, ekskresi asam ginjal",
        "rentang_efektif": (8.25, 10.25),
        "fisiologis": False,
    },
    "Asam Asetat / Asetat (CH3COOH/CH3COO-)": {
        "pKa": 4.76,
        "deskripsi": "Buffer laboratorium, tidak relevan secara fisiologis",
        "rentang_efektif": (3.76, 5.76),
        "fisiologis": False,
    },
    "HEPES": {
        "pKa": 7.55,
        "deskripsi": "Buffer biologis sintetik, umum digunakan kultur sel",
        "rentang_efektif": (6.55, 8.55),
        "fisiologis": False,
    },
    "Tris (Tris-HCl)": {
        "pKa": 8.06,
        "deskripsi": "Buffer laboratorium biologi molekuler",
        "rentang_efektif": (7.06, 9.06),
        "fisiologis": False,
    },
}


# ─── Henderson-Hasselbalch ────────────────────────────────────────────────────
def henderson_hasselbalch(pKa: float, C_asam: float, C_basa: float) -> float:
    """
    pH = pKa + log([A-] / [HA])
    
    Args:
        pKa:    konstanta disosiasi asam (-log Ka)
        C_asam: konsentrasi asam lemah [HA] dalam mol/L
        C_basa: konsentrasi basa konjugasi [A-] dalam mol/L
    
    Returns:
        pH larutan buffer
    """
    if C_asam <= 0 or C_basa <= 0:
        raise ValueError("Konsentrasi asam dan basa harus > 0.")
    return round(pKa + math.log10(C_basa / C_asam), 4)


def cari_rasio_untuk_ph(pH_target: float, pKa: float) -> float:
    """
    [A-]/[HA] = 10^(pH - pKa)
    Mengembalikan rasio basa/asam yang dibutuhkan untuk pH target.
    """
    return round(10 ** (pH_target - pKa), 4)


def cari_konsentrasi_buffer(pH_target: float, pKa: float,
                             C_total: float) -> dict:
    """
    Menghitung konsentrasi asam dan basa konjugasi
    untuk buffer dengan pH target dan konsentrasi total C_total.
    
    C_asam + C_basa = C_total
    C_basa / C_asam = 10^(pH - pKa)
    """
    rasio = 10 ** (pH_target - pKa)
    C_asam = C_total / (1 + rasio)
    C_basa = C_total - C_asam
    return {
        "pH":       pH_target,
        "pKa":      pKa,
        "C_total":  C_total,
        "C_asam_M": round(C_asam, 6),
        "C_basa_M": round(C_basa, 6),
        "rasio":    round(rasio, 4),
    }


# ─── Kapasitas Buffer (Van Slyke) ─────────────────────────────────────────────
def kapasitas_buffer(C_total: float, pKa: float, pH: float) -> float:
    """
    Kapasitas buffer β (Van Slyke Equation):
    β = 2.303 × C_total × Ka × [H+] / (Ka + [H+])²

    Menunjukkan kemampuan larutan menyerap asam/basa (mol/L/pH unit).
    """
    Ka = 10 ** (-pKa)
    H  = 10 ** (-pH)
    beta = 2.303 * C_total * (Ka * H) / ((Ka + H) ** 2)
    return round(beta, 6)


def kurva_kapasitas_buffer(C_total: float, pKa: float,
                            pH_range: tuple = (3.0, 11.0),
                            n_titik: int = 200) -> tuple:
    """
    Menghitung kurva β vs pH untuk visualisasi.
    Returns: (array_pH, array_beta)
    """
    pH_arr  = np.linspace(pH_range[0], pH_range[1], n_titik)
    Ka      = 10 ** (-pKa)
    H_arr   = 10 ** (-pH_arr)
    beta_arr = 2.303 * C_total * (Ka * H_arr) / ((Ka + H_arr) ** 2)
    return pH_arr, beta_arr


# ─── Titrasi Buffer ───────────────────────────────────────────────────────────
def simulasi_titrasi(C_asam_0: float, C_basa_0: float, pKa: float,
                     volume_total_L: float, C_titran: float,
                     n_titik: int = 100, titran: str = "basa") -> list[dict]:
    """
    Simulasi titrasi buffer (penambahan asam kuat atau basa kuat).
    
    Args:
        C_asam_0:     konsentrasi awal [HA] (M)
        C_basa_0:     konsentrasi awal [A-] (M)
        pKa:          nilai pKa pasangan buffer
        volume_total_L: volume larutan buffer (L)
        C_titran:     konsentrasi titran (M)
        n_titik:      jumlah titik simulasi
        titran:       "basa" atau "asam"
    
    Returns:
        List dict setiap titik titrasi: {V_titran, mol_HA, mol_A-, pH}
    """
    mol_HA = C_asam_0 * volume_total_L
    mol_A  = C_basa_0 * volume_total_L
    # Volume maksimum titran (sedikit lebih dari ekuivalen)
    V_max = (mol_HA if titran == "basa" else mol_A) / C_titran * 1.2

    hasil = []
    for i in range(n_titik + 1):
        V_titran = V_max * i / n_titik
        mol_titran = C_titran * V_titran
        V_total = volume_total_L + V_titran

        if titran == "basa":
            # Basa kuat mengubah HA → A-
            mol_HA_sisa = max(mol_HA - mol_titran, 0)
            mol_A_sisa  = mol_A + min(mol_titran, mol_HA)
        else:
            # Asam kuat mengubah A- → HA
            mol_A_sisa  = max(mol_A - mol_titran, 0)
            mol_HA_sisa = mol_HA + min(mol_titran, mol_A)

        if mol_HA_sisa <= 0:
            # Zona after equivalence (larutan basa)
            mol_OH_sisa = mol_titran - mol_HA if titran == "basa" else 0
            C_OH = mol_OH_sisa / V_total if mol_OH_sisa > 0 else 1e-14
            pH = 14 + math.log10(C_OH) if C_OH > 0 else 14.0
        elif mol_A_sisa <= 0:
            # Zona before equivalence (larutan asam kuat)
            mol_H_sisa = mol_titran - mol_A if titran == "asam" else 0
            C_H = mol_H_sisa / V_total if mol_H_sisa > 0 else 1e-14
            pH = -math.log10(C_H) if C_H > 0 else 0.0
        else:
            pH = henderson_hasselbalch(pKa, mol_HA_sisa / V_total, mol_A_sisa / V_total)

        pH = min(max(pH, 0.0), 14.0)
        hasil.append({
            "V_titran_mL": round(V_titran * 1000, 3),
            "mol_HA":      round(mol_HA_sisa, 6),
            "mol_A":       round(mol_A_sisa, 6),
            "pH":          round(pH, 4),
        })
    return hasil


# ─── Darah: Sistem Buffer CO2/HCO3- ──────────────────────────────────────────
def ph_darah_henderson(pCO2_mmHg: float, HCO3_mM: float) -> dict:
    """
    Persamaan Henderson-Hasselbalch untuk darah:
    pH = 6.1 + log([HCO3-] / (0.0307 × pCO2))
    
    Koefisien kelarutan CO2 = 0.0307 mmol/L/mmHg (Henry's law)
    pKa efektif sistem CO2/HCO3- = 6.1
    
    Nilai normal: pCO2 = 40 mmHg, HCO3- = 24 mM → pH ≈ 7.4
    """
    KOEF_HENRY = 0.0307      # mmol/L/mmHg
    CO2_terlarut = KOEF_HENRY * pCO2_mmHg
    pH = 6.1 + math.log10(HCO3_mM / CO2_terlarut)

    if pH < 7.35:
        status = "ASIDOSIS"
    elif pH > 7.45:
        status = "ALKALOSIS"
    else:
        status = "NORMAL"

    # Gangguan respiratorik vs metabolik
    if status != "NORMAL":
        if pCO2_mmHg < 35:
            gangguan = "Alkalosis Respiratorik"
        elif pCO2_mmHg > 45:
            gangguan = "Asidosis Respiratorik"
        elif HCO3_mM < 22:
            gangguan = "Asidosis Metabolik"
        else:
            gangguan = "Alkalosis Metabolik"
    else:
        gangguan = "Keseimbangan Asam-Basa Normal"

    return {
        "pH":             round(pH, 4),
        "pCO2_mmHg":      pCO2_mmHg,
        "HCO3_mM":        HCO3_mM,
        "CO2_terlarut_mM": round(CO2_terlarut, 4),
        "status":         status,
        "gangguan":       gangguan,
        "rasio":          round(HCO3_mM / CO2_terlarut, 2),
    }
