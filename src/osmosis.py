"""
Modul: Tekanan Osmotik dan Toniksitas Larutan Biologis
IF3211 Domain-Specific Computation
Topik: Mol, Molaritas, dan Larutan Biologis

Referensi:
- Van't Hoff: π = i·M·R·T
- Osmolalitas: Σ(i × Ci) [mOsm/kg]
"""

import math
import numpy as np

# ─── Konstanta ────────────────────────────────────────────────────────────────
R_GAS     = 0.08206          # L·atm/mol·K
R_PASCAL  = 8.314            # J/mol·K = Pa·m³/mol·K
ATM_TO_MMHG = 760.0

# Osmolalitas plasma darah manusia normal (mOsm/kg H₂O)
OSMOLALITAS_PLASMA = 290.0   # rentang: 275 – 295 mOsm/kg

# Faktor Van't Hoff (i) untuk elektrolit umum
# i = jumlah ion yang dihasilkan per satuan formula
FAKTOR_VANTT_HOFF = {
    "Glukosa (C6H12O6)":     1,    # non-elektrolit
    "Urea":                  1,    # non-elektrolit
    "Fruktosa":              1,
    "Sukrosa":               1,
    "NaCl":                  2,    # Na+ + Cl-
    "KCl":                   2,    # K+ + Cl-
    "MgCl2":                 3,    # Mg2+ + 2Cl-
    "CaCl2":                 3,    # Ca2+ + 2Cl-
    "Na2SO4":                3,    # 2Na+ + SO4²-
    "AlCl3":                 4,    # Al3+ + 3Cl-
    "MgSO4":                 2,
    "NaHCO3":                2,
    "K2SO4":                 3,
    "Na3PO4":                4,
}

# Komposisi larutan fisiologis standar
LARUTAN_FISIOLOGIS = {
    "Normal Saline (NS 0.9%)": {
        "komponen": {"NaCl": 154.0},           # mM
        "osmolalitas": 308.0,
        "ph": 5.5,
        "keterangan": "Isotonic, pengganti cairan tubuh dasar",
    },
    "Ringer Laktat (RL)": {
        "komponen": {
            "NaCl": 130.0, "KCl": 4.0, "CaCl2": 2.7, "Laktat Na": 28.0
        },
        "osmolalitas": 273.0,
        "ph": 6.5,
        "keterangan": "Hipotonik ringan, mendekati komposisi plasma",
    },
    "D5W (Dextrose 5%)": {
        "komponen": {"Glukosa": 278.0},
        "osmolalitas": 278.0,
        "ph": 4.0,
        "keterangan": "Isotonic → hipotonik setelah glukosa dimetabolisme",
    },
    "PBS (Phosphate Buffered Saline)": {
        "komponen": {
            "NaCl": 137.0, "KCl": 2.7, "Na2HPO4": 8.1, "KH2PO4": 1.5
        },
        "osmolalitas": 290.0,
        "ph": 7.4,
        "keterangan": "Buffer biologis standar laboratorium (pH 7.4)",
    },
    "Saline Hipotonik (0.45%)": {
        "komponen": {"NaCl": 77.0},
        "osmolalitas": 154.0,
        "ph": 5.5,
        "keterangan": "Hipotonik, menyebabkan air masuk ke sel",
    },
    "Saline Hipertonik (3%)": {
        "komponen": {"NaCl": 513.0},
        "osmolalitas": 1026.0,
        "ph": 5.5,
        "keterangan": "Hipertonik, menarik air keluar dari sel (edema otak)",
    },
}


# ─── Tekanan Osmotik (Van't Hoff) ────────────────────────────────────────────
def tekanan_osmotik(M: float, T_K: float, i: int = 1) -> dict:
    """
    Persamaan Van't Hoff:  π = i × M × R × T

    Args:
        M:   molaritas [mol/L]
        T_K: temperatur [Kelvin]
        i:   faktor Van't Hoff (jumlah partikel per formula unit)

    Returns:
        dict dengan π dalam atm, mmHg, dan kPa
    """
    pi_atm  = i * M * R_GAS * T_K
    pi_mmHg = pi_atm * ATM_TO_MMHG
    pi_kPa  = pi_atm * 101.325
    pi_bar  = pi_atm * 1.01325
    return {
        "M_mol_L":  M,
        "T_K":      T_K,
        "T_C":      round(T_K - 273.15, 2),
        "i":        i,
        "pi_atm":   round(pi_atm, 4),
        "pi_mmHg":  round(pi_mmHg, 2),
        "pi_kPa":   round(pi_kPa, 3),
        "pi_bar":   round(pi_bar, 4),
    }


def molaritas_dari_tekanan_osmotik(pi_atm: float, T_K: float, i: int = 1) -> float:
    """M = π / (i × R × T)"""
    return round(pi_atm / (i * R_GAS * T_K), 6)


# ─── Osmolalitas ─────────────────────────────────────────────────────────────
def osmolalitas_larutan(komponen: dict[str, float]) -> float:
    """
    Menghitung osmolalitas total larutan [mOsm/kg H₂O].
    
    Args:
        komponen: dict {nama_zat: konsentrasi_mM}
                  Nama zat harus ada di FAKTOR_VANTT_HOFF.
    
    Returns:
        Osmolalitas total (mOsm/kg)
    """
    total = 0.0
    for nama, C_mM in komponen.items():
        i = FAKTOR_VANTT_HOFF.get(nama, 1)
        total += i * C_mM
    return round(total, 2)


def osmolalitas_plasma_estimasi(Na_mM: float, glukosa_mM: float,
                                 BUN_mg_dL: float) -> dict:
    """
    Estimasi osmolalitas plasma secara klinis (Rumus Worthley):
    Posm = 2×[Na+] + [Glukosa]/18 + [BUN]/2.8

    Args:
        Na_mM:       konsentrasi Natrium plasma [mM]
        glukosa_mM:  konsentrasi glukosa [mM] (normal: 5 mM)
        BUN_mg_dL:   Blood Urea Nitrogen [mg/dL] (normal: 10-20)
    
    Catatan: faktor 18 dan 2.8 adalah konversi mg/dL → mOsm/L untuk
    glukosa (Mr=180) dan urea (Mr=28) secara berturut-turut.
    """
    glukosa_mg_dL = glukosa_mM * 18.0   # konversi mM → mg/dL (Mr glukosa=180)
    posm = 2 * Na_mM + (glukosa_mg_dL / 18.0) + (BUN_mg_dL / 2.8)

    if posm < 275:
        status = "HIPOOSMOLAR"
    elif posm > 295:
        status = "HIPEROSMOLAR"
    else:
        status = "NORMAL"

    return {
        "Na_mM":         Na_mM,
        "glukosa_mM":    glukosa_mM,
        "BUN_mg_dL":     BUN_mg_dL,
        "osmolalitas":   round(posm, 1),
        "status":        status,
    }


# ─── Toniksitas ───────────────────────────────────────────────────────────────
def klasifikasi_toniksitas(osmolalitas_larutan_mOsm: float,
                            osmolalitas_ref: float = OSMOLALITAS_PLASMA) -> dict:
    """
    Mengklasifikasikan toniksitas larutan relatif terhadap referensi (default: plasma).
    
    Kriteria (± 10 mOsm/kg toleransi):
    - Isotonic:  280 – 300 mOsm/kg (tidak ada perpindahan air neto)
    - Hipotonik: < 280 mOsm/kg     (air masuk ke dalam sel → sel membengkak)
    - Hipertonik: > 300 mOsm/kg    (air keluar dari sel → sel menyusut / krenasi)
    """
    TOLERANSI = 10.0
    selisih = osmolalitas_larutan_mOsm - osmolalitas_ref

    if abs(selisih) <= TOLERANSI:
        toniksitas = "ISOTONIC"
        efek_sel   = "Tidak ada perpindahan air neto; sel darah merah mempertahankan bentuk normal"
        efek_klinis = "Aman untuk infus IV; mempertahankan volume sel"
    elif osmolalitas_larutan_mOsm < (osmolalitas_ref - TOLERANSI):
        toniksitas = "HIPOTONIK"
        efek_sel   = "Air berpindah ke DALAM sel (osmosis); sel membengkak → lisis (hemolisis)"
        efek_klinis = "Berbahaya jika IV; menyebabkan edema sel dan hemolisis"
    else:
        toniksitas = "HIPERTONIK"
        efek_sel   = "Air berpindah ke LUAR sel (osmosis); sel menyusut → krenasi"
        efek_klinis = "Menarik air dari sel; digunakan untuk edema serebral"

    return {
        "osmolalitas_larutan":  osmolalitas_larutan_mOsm,
        "osmolalitas_referensi": osmolalitas_ref,
        "selisih_mOsm":         round(selisih, 2),
        "toniksitas":           toniksitas,
        "efek_sel":             efek_sel,
        "efek_klinis":          efek_klinis,
    }


def simulasi_perpindahan_air(C_dalam: float, C_luar: float, volume_sel_L: float,
                              koef_Lp: float = 0.01, dt: float = 0.1,
                              t_max: float = 60.0) -> list[dict]:
    """
    Simulasi dinamika perpindahan air antar kompartemen sel menggunakan
    model Starling sederhana berdasarkan perbedaan tekanan osmotik:
    
    dV/dt = Lp × A × (π_luar - π_dalam)
    
    Diasumsikan:
    - Area membran proporsional dengan V^(2/3) (sel sferis)
    - π = RT × C (R=T=1, disederhanakan menjadi π ∝ C)
    - Jumlah zat terlarut di dalam sel konstan (n = C × V)
    
    Args:
        C_dalam: konsentrasi osmotik di dalam sel [mOsm/L]
        C_luar:  konsentrasi osmotik di luar sel [mOsm/L]
        volume_sel_L: volume awal sel [L] (eritrosit ≈ 90 fL = 9e-14 L)
        koef_Lp: konduktansi hidrolik membran [L/mOsm/dt_unit]
        dt:      langkah waktu simulasi [detik]
        t_max:   durasi simulasi [detik]

    Returns:
        List dict: {t, V, C_dalam, delta_pi}
    """
    n_dalam = C_dalam * volume_sel_L   # mol terlarut (konstan)
    V = volume_sel_L
    hasil = []

    for step in range(int(t_max / dt) + 1):
        t = step * dt
        C_dalam_saat_ini = n_dalam / V
        delta_pi = C_luar - C_dalam_saat_ini
        # Area membran ~ V^(2/3) (sel sferis)
        area_rel = (V / volume_sel_L) ** (2/3)
        dV = koef_Lp * area_rel * delta_pi * dt
        V = max(V + dV, 1e-20)   # cegah volume negatif

        if step % max(1, int(n_titik := 200) // (int(t_max/dt)+1) or 1) == 0 or step % 5 == 0:
            hasil.append({
                "t_detik":     round(t, 2),
                "volume_rel":  round(V / volume_sel_L, 4),   # relatif terhadap V0
                "C_dalam":     round(C_dalam_saat_ini, 3),
                "delta_pi":    round(delta_pi, 3),
            })

    return hasil


# ─── Properti Koligatif Lain ──────────────────────────────────────────────────
Kf_air = 1.86   # °C·kg/mol — konstanta penurunan titik beku air
Kb_air = 0.512  # °C·kg/mol — konstanta kenaikan titik didih air

def penurunan_titik_beku(m_molal: float, i: int = 1) -> float:
    """ΔTf = i × Kf × m   [°C]  — titik beku turun"""
    return round(i * Kf_air * m_molal, 4)


def kenaikan_titik_didih(m_molal: float, i: int = 1) -> float:
    """ΔTb = i × Kb × m   [°C]  — titik didih naik"""
    return round(i * Kb_air * m_molal, 4)


def penurunan_tekanan_uap(X_terlarut: float, P_pelarut_murni: float) -> float:
    """ΔP = X_terlarut × P°  (Hukum Raoult)"""
    return round(X_terlarut * P_pelarut_murni, 4)
