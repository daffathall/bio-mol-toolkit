"""
Modul: Visualisasi Data Larutan Biologis
IF3211 Domain-Specific Computation
Topik: Mol, Molaritas, dan Larutan Biologis
"""

import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch, Circle
import matplotlib.patheffects as pe
from typing import Optional

# ─── Tema Warna Biologis ──────────────────────────────────────────────────────
PALET = {
    "biru_tua":   "#1B4F72",
    "biru_muda":  "#2E86C1",
    "hijau":      "#1E8449",
    "hijau_muda": "#82E0AA",
    "merah":      "#922B21",
    "merah_muda": "#F1948A",
    "kuning":     "#D4AC0D",
    "abu":        "#626567",
    "putih":      "#FDFEFE",
    "latar":      "#F8F9FA",
    "teks":       "#212121",
}

plt.rcParams.update({
    "font.family":       "DejaVu Sans",
    "axes.spines.top":   False,
    "axes.spines.right": False,
    "axes.facecolor":    PALET["latar"],
    "figure.facecolor":  "white",
    "axes.grid":         True,
    "grid.alpha":        0.4,
    "grid.linestyle":    "--",
})


# ─── 1. Kurva pH Buffer Henderson-Hasselbalch ─────────────────────────────────
def plot_kurva_buffer(pKa: float, C_total: float, nama_buffer: str,
                      simpan: str = "output/1_kurva_buffer.png"):
    """Kurva pH buffer vs rasio [A-]/[HA] dan kapasitas buffer."""
    from src.buffer import kurva_kapasitas_buffer

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    fig.suptitle(f"Analisis Buffer: {nama_buffer}\n(pKa = {pKa}, C_total = {C_total} M)",
                 fontsize=13, fontweight="bold", color=PALET["biru_tua"])

    # Panel kiri: pH vs rasio [A-]/[HA]
    rasio = np.logspace(-2, 2, 300)
    pH    = pKa + np.log10(rasio)
    pH    = np.clip(pH, 0, 14)

    ax1.semilogx(rasio, pH, color=PALET["biru_muda"], lw=2.5, label="pH larutan buffer")
    ax1.axhline(pKa, color=PALET["merah"], lw=1.5, ls="--", alpha=0.8, label=f"pH = pKa = {pKa}")
    ax1.axvline(1.0, color=PALET["abu"],  lw=1.2, ls=":",  alpha=0.7)
    # Zona efektif (pH = pKa ± 1)
    ax1.axhspan(pKa - 1, pKa + 1, alpha=0.12, color=PALET["hijau"],
                label=f"Zona efektif (pKa ± 1)")
    ax1.set_xlabel("[A⁻] / [HA]  (skala log)", fontsize=11)
    ax1.set_ylabel("pH", fontsize=11)
    ax1.set_title("Henderson-Hasselbalch", fontsize=11, fontweight="bold")
    ax1.legend(fontsize=9)
    ax1.set_ylim(0, 14)
    ax1.annotate(f"[A⁻]=[HA]\npH = pKa = {pKa}", xy=(1.0, pKa),
                 xytext=(0.1, pKa + 1.5), fontsize=8.5,
                 arrowprops=dict(arrowstyle="->", color=PALET["merah"]),
                 color=PALET["merah"])

    # Panel kanan: kurva kapasitas buffer
    pH_arr, beta_arr = kurva_kapasitas_buffer(C_total, pKa)
    ax2.plot(pH_arr, beta_arr * 1000, color=PALET["hijau"], lw=2.5,
             label="Kapasitas Buffer β")
    idx_max = np.argmax(beta_arr)
    ax2.axvline(pH_arr[idx_max], color=PALET["kuning"], lw=1.5, ls="--", alpha=0.9,
                label=f"β_max @ pH = {pH_arr[idx_max]:.2f}")
    ax2.fill_between(pH_arr, beta_arr * 1000, alpha=0.15, color=PALET["hijau"])
    ax2.set_xlabel("pH", fontsize=11)
    ax2.set_ylabel("Kapasitas Buffer β (mmol/L/pH)", fontsize=11)
    ax2.set_title("Kapasitas Buffer (Van Slyke)", fontsize=11, fontweight="bold")
    ax2.legend(fontsize=9)
    ax2.annotate(f"β_max = {beta_arr[idx_max]*1000:.2f} mmol/L/pH",
                 xy=(pH_arr[idx_max], beta_arr[idx_max]*1000),
                 xytext=(pH_arr[idx_max]+0.8, beta_arr[idx_max]*1000 * 0.85),
                 fontsize=8.5, arrowprops=dict(arrowstyle="->", color=PALET["kuning"]),
                 color=PALET["kuning"])

    plt.tight_layout()
    plt.savefig(simpan, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [✓] Disimpan: {simpan}")


# ─── 2. Kurva Titrasi Buffer ──────────────────────────────────────────────────
def plot_titrasi(data_titrasi: list[dict], pKa: float, nama_buffer: str,
                 simpan: str = "output/2_titrasi.png"):
    """Plot kurva titrasi pH vs volume titran."""
    V   = [d["V_titran_mL"] for d in data_titrasi]
    pH  = [d["pH"]          for d in data_titrasi]

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(V, pH, color=PALET["biru_muda"], lw=2.5, zorder=5)
    ax.axhline(pKa, color=PALET["merah"], lw=1.5, ls="--", alpha=0.8,
               label=f"Titik Ekuivalen Setengah (pH = pKa = {pKa})")
    ax.axhline(7.4, color=PALET["hijau"], lw=1.2, ls=":", alpha=0.7, label="pH Darah Normal (7.4)")
    # Zona buffer (pKa ± 1)
    ax.axhspan(pKa - 1, pKa + 1, alpha=0.1, color=PALET["hijau_muda"], label="Zona Buffer Efektif")
    ax.fill_between(V, pH, where=[p >= (pKa-1) and p <= (pKa+1) for p in pH],
                    alpha=0.08, color=PALET["biru_muda"])

    ax.set_xlabel("Volume Titran (mL)", fontsize=12)
    ax.set_ylabel("pH", fontsize=12)
    ax.set_title(f"Kurva Titrasi Buffer: {nama_buffer}", fontsize=13, fontweight="bold",
                 color=PALET["biru_tua"])
    ax.set_ylim(0, 14)
    ax.legend(fontsize=9)

    plt.tight_layout()
    plt.savefig(simpan, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [✓] Disimpan: {simpan}")


# ─── 3. Tekanan Osmotik vs Konsentrasi ────────────────────────────────────────
def plot_tekanan_osmotik(simpan: str = "output/3_osmotik.png"):
    """Plot π vs M untuk beberapa zat biologis pada suhu tubuh (37°C = 310 K)."""
    from src.osmosis import FAKTOR_VANTT_HOFF

    T  = 310.0   # K (37°C, suhu tubuh)
    R  = 0.08206
    M  = np.linspace(0, 0.5, 200)

    zat_plot = [
        ("Glukosa (i=1)", 1, PALET["biru_muda"]),
        ("NaCl (i=2)",    2, PALET["merah"]),
        ("CaCl₂ (i=3)",   3, PALET["hijau"]),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    fig.suptitle("Tekanan Osmotik Larutan Biologis (T = 37°C)",
                 fontsize=13, fontweight="bold", color=PALET["biru_tua"])

    for nama, i, warna in zat_plot:
        pi = i * M * R * T * 760   # → mmHg
        ax1.plot(M * 1000, pi, color=warna, lw=2.2, label=nama)

    # Tekanan osmotik plasma (~7 atm = 5320 mmHg)
    ax1.axhline(5320, color=PALET["kuning"], lw=1.5, ls="--", alpha=0.9,
                label="π Plasma (~5320 mmHg)")
    ax1.set_xlabel("Konsentrasi (mM)", fontsize=11)
    ax1.set_ylabel("Tekanan Osmotik (mmHg)", fontsize=11)
    ax1.set_title("π = iMRT  (Van't Hoff)", fontsize=11, fontweight="bold")
    ax1.legend(fontsize=9)

    # Panel kanan: Diagram Toniksitas
    osmolalitas = np.linspace(0, 500, 300)
    ax2.axvspan(0,   280, alpha=0.15, color=PALET["biru_muda"],  label="Hipotonik (<280)")
    ax2.axvspan(280, 300, alpha=0.20, color=PALET["hijau"],      label="Isotonic (280-300)")
    ax2.axvspan(300, 500, alpha=0.15, color=PALET["merah_muda"], label="Hipertonik (>300)")

    larutan_contoh = [
        ("Air murni",      0,    PALET["biru_tua"]),
        ("D5W",            278,  PALET["biru_muda"]),
        ("PBS / Plasma",   290,  PALET["hijau"]),
        ("NS 0.9%",        308,  PALET["kuning"]),
        ("NaCl 3%",        1026, PALET["merah"]),
    ]
    y_pos = 1
    for nama, osm, warna in larutan_contoh:
        x = min(osm, 490)
        ax2.barh(y_pos, x, color=warna, alpha=0.75, height=0.6, edgecolor="white")
        ax2.text(x + 5, y_pos, f"{osm} mOsm", va="center", fontsize=8.5,
                 color=PALET["teks"])
        ax2.text(2, y_pos, nama, va="center", fontsize=9, fontweight="bold",
                 color="white")
        y_pos += 1

    ax2.set_xlabel("Osmolalitas (mOsm/kg)", fontsize=11)
    ax2.set_title("Klasifikasi Toniksitas Larutan Biologis", fontsize=11, fontweight="bold")
    ax2.set_yticks([])
    ax2.set_xlim(0, 500)
    ax2.legend(fontsize=8.5, loc="lower right")

    plt.tight_layout()
    plt.savefig(simpan, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [✓] Disimpan: {simpan}")


# ─── 4. Simulasi Pengenceran Serial ───────────────────────────────────────────
def plot_pengenceran_serial(data: list[dict], C_awal: float, faktor: int,
                             simpan: str = "output/4_pengenceran.png"):
    """Visualisasi pengenceran serial log-linier."""
    langkah = [d["langkah"] for d in data]
    konsen  = [d["konsentrasi"] for d in data]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    fig.suptitle(f"Pengenceran Serial  (C₀ = {C_awal} M, Faktor = 1:{faktor})",
                 fontsize=13, fontweight="bold", color=PALET["biru_tua"])

    # Skala linear
    ax1.plot(langkah, konsen, "o-", color=PALET["biru_muda"],
             ms=7, lw=2.0, mfc="white", mew=2)
    ax1.fill_between(langkah, konsen, alpha=0.12, color=PALET["biru_muda"])
    ax1.set_xlabel("Langkah Pengenceran", fontsize=11)
    ax1.set_ylabel("Konsentrasi (M)", fontsize=11)
    ax1.set_title("Skala Linear", fontsize=11, fontweight="bold")
    for x, y in zip(langkah, konsen):
        ax1.annotate(f"{y:.2e}", xy=(x, y), xytext=(0, 8), textcoords="offset points",
                     ha="center", fontsize=7.5, color=PALET["biru_tua"])

    # Skala log
    konsen_safe = [c if c > 0 else 1e-30 for c in konsen]
    ax2.semilogy(langkah, konsen_safe, "s-", color=PALET["hijau"],
                 ms=7, lw=2.0, mfc="white", mew=2)
    ax2.set_xlabel("Langkah Pengenceran", fontsize=11)
    ax2.set_ylabel("Konsentrasi (M)  [log]", fontsize=11)
    ax2.set_title("Skala Logaritmik", fontsize=11, fontweight="bold")
    for x, y in zip(langkah, konsen):
        ax2.annotate(f"10^{-x}" if x > 0 else "Stok",
                     xy=(x, y), xytext=(0, 8), textcoords="offset points",
                     ha="center", fontsize=8, color=PALET["hijau"])

    plt.tight_layout()
    plt.savefig(simpan, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [✓] Disimpan: {simpan}")


# ─── 5. Simulasi Osmosis Sel ──────────────────────────────────────────────────
def plot_simulasi_osmosis(data: list[dict], C_dalam: float, C_luar: float,
                           simpan: str = "output/5_osmosis.png"):
    """Plot dinamika volume sel selama osmosis."""
    t  = [d["t_detik"]    for d in data]
    Vr = [d["volume_rel"] for d in data]
    Cd = [d["C_dalam"]    for d in data]

    if C_luar < C_dalam:
        toniksitas, warna_kurva = "HIPOTONIK", PALET["biru_muda"]
        judul_efek = "Sel Membengkak (Hipotonik) → Risiko Lisis"
    elif C_luar > C_dalam:
        toniksitas, warna_kurva = "HIPERTONIK", PALET["merah"]
        judul_efek = "Sel Menyusut / Krenasi (Hipertonik)"
    else:
        toniksitas, warna_kurva = "ISOTONIC", PALET["hijau"]
        judul_efek = "Sel Stabil (Isotonic) — Volume Konstan"

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    fig.suptitle(f"Simulasi Perpindahan Air Osmosis  [{toniksitas}]\n"
                 f"C_dalam = {C_dalam} mOsm/L,  C_luar = {C_luar} mOsm/L",
                 fontsize=12, fontweight="bold", color=PALET["biru_tua"])

    # Panel 1: Volume relatif sel vs waktu
    axes[0].plot(t, Vr, color=warna_kurva, lw=2.5)
    axes[0].axhline(1.0, color=PALET["abu"], lw=1.2, ls="--", alpha=0.6,
                    label="Volume Awal (V₀)")
    axes[0].fill_between(t, 1.0, Vr, alpha=0.15, color=warna_kurva)
    axes[0].set_xlabel("Waktu (detik)", fontsize=11)
    axes[0].set_ylabel("Volume Relatif (V / V₀)", fontsize=11)
    axes[0].set_title("Dinamika Volume Sel", fontsize=11, fontweight="bold")
    axes[0].legend(fontsize=9)

    # Panel 2: Konsentrasi dalam sel vs waktu
    axes[1].plot(t, Cd, color=PALET["kuning"], lw=2.5)
    axes[1].axhline(C_luar, color=PALET["abu"], lw=1.5, ls="--", alpha=0.7,
                    label=f"C_luar = {C_luar} mOsm/L")
    axes[1].set_xlabel("Waktu (detik)", fontsize=11)
    axes[1].set_ylabel("C_dalam (mOsm/L)", fontsize=11)
    axes[1].set_title("Konsentrasi Intrasel", fontsize=11, fontweight="bold")
    axes[1].legend(fontsize=9)

    # Panel 3: Ilustrasi sel sebelum & sesudah
    ax3 = axes[2]
    ax3.set_aspect("equal")
    ax3.set_xlim(0, 10)
    ax3.set_ylim(0, 10)
    ax3.axis("off")
    ax3.set_title(judul_efek, fontsize=10.5, fontweight="bold", color=warna_kurva)

    V_akhir = Vr[-1]
    r_awal  = 1.5
    r_akhir = r_awal * (V_akhir ** (1/3))

    # Sel sebelum
    lingkaran_awal = Circle((2.5, 5), r_awal, facecolor=PALET["biru_muda"],
                             alpha=0.4, edgecolor=PALET["biru_tua"], lw=2)
    ax3.add_patch(lingkaran_awal)
    ax3.text(2.5, 5, "Awal", ha="center", va="center", fontsize=9, fontweight="bold")
    ax3.text(2.5, 2.5, f"V₀\n{C_dalam} mOsm", ha="center", fontsize=8, color=PALET["biru_tua"])

    # Panah
    ax3.annotate("", xy=(6.5, 5), xytext=(4.5, 5),
                 arrowprops=dict(arrowstyle="->", lw=2, color=PALET["abu"]))
    ax3.text(5.5, 5.3, "Osmosis", ha="center", fontsize=8.5, color=PALET["abu"])

    # Sel sesudah
    lingkaran_akhir = Circle((8.0, 5), min(r_akhir, 1.9), facecolor=warna_kurva,
                              alpha=0.4, edgecolor=warna_kurva, lw=2)
    ax3.add_patch(lingkaran_akhir)
    ax3.text(8.0, 5, "Akhir", ha="center", va="center", fontsize=9, fontweight="bold")
    ax3.text(8.0, 2.5, f"V={V_akhir:.2f}×V₀\n{Cd[-1]:.1f} mOsm",
             ha="center", fontsize=8, color=warna_kurva)

    plt.tight_layout()
    plt.savefig(simpan, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [✓] Disimpan: {simpan}")


# ─── 6. Dasbor Ringkasan ─────────────────────────────────────────────────────
def plot_ringkasan_larutan_fisiologis(simpan: str = "output/6_ringkasan_fisiologis.png"):
    """Visualisasi komposisi dan osmolalitas larutan fisiologis standar."""
    from src.osmosis import LARUTAN_FISIOLOGIS

    larutan = list(LARUTAN_FISIOLOGIS.keys())
    osm     = [LARUTAN_FISIOLOGIS[l]["osmolalitas"] for l in larutan]
    warna   = []
    for o in osm:
        if o < 280:     warna.append(PALET["biru_muda"])
        elif o <= 300:  warna.append(PALET["hijau"])
        else:           warna.append(PALET["merah"])

    label_pendek = [
        "Normal Saline\n(NS 0.9%)", "Ringer\nLaktat (RL)",
        "D5W", "PBS", "Saline\n0.45%", "Saline\n3%"
    ]

    fig, ax = plt.subplots(figsize=(12, 6))
    bars = ax.bar(label_pendek, osm, color=warna, edgecolor="white",
                  linewidth=1.5, alpha=0.85, width=0.6)

    ax.axhline(280, color=PALET["biru_muda"], lw=1.5, ls="--", alpha=0.7,
               label="Batas Hipotonik (280 mOsm)")
    ax.axhline(300, color=PALET["merah"], lw=1.5, ls="--", alpha=0.7,
               label="Batas Hipertonik (300 mOsm)")
    ax.axhspan(280, 300, alpha=0.08, color=PALET["hijau"], label="Zona Isotonic")

    for bar, val in zip(bars, osm):
        ax.text(bar.get_x() + bar.get_width()/2, min(val + 15, 1100),
                f"{val}\nmOsm", ha="center", fontsize=9, fontweight="bold",
                color=PALET["teks"])

    ax.set_ylabel("Osmolalitas (mOsm/kg H₂O)", fontsize=12)
    ax.set_title("Osmolalitas Larutan Fisiologis Standar\n"
                 "Hijau = Isotonic | Biru = Hipotonik | Merah = Hipertonik",
                 fontsize=13, fontweight="bold", color=PALET["biru_tua"])
    ax.legend(fontsize=9)
    ax.set_ylim(0, 1200)

    plt.tight_layout()
    plt.savefig(simpan, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  [✓] Disimpan: {simpan}")
