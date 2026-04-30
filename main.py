#!/usr/bin/env python3
"""
╔══════════════════════════════════════════════════════════════════════════════╗
║          IF3211 Domain-Specific Computation — Tugas Proyek                 ║
║          Topik: Mol, Molaritas, dan Larutan Biologis                       ║
╚══════════════════════════════════════════════════════════════════════════════╝

Deskripsi:
    Program ini mengimplementasikan model komputasi untuk menganalisis konsep
    mol, molaritas, dan larutan biologis, meliputi:
      1. Kalkulasi mol dan massa molar dari rumus kimia
      2. Molaritas, pengenceran, dan konversi konsentrasi
      3. Larutan buffer (Henderson-Hasselbalch) dan kapasitas buffer
      4. Tekanan osmotik (Van't Hoff) dan toniksitas larutan biologis
      5. Simulasi dinamika osmosis transmembran
      6. Visualisasi interaktif semua topik di atas

Pertanyaan Penelitian:
    Bagaimana model komputasi dapat mensimulasikan dan memprediksi
    perilaku larutan biologis — termasuk keseimbangan buffer asam-basa
    dan perpindahan air osmotik — untuk mendukung analisis fisiologis?

Penggunaan:
    python main.py           → Mode interaktif (menu CLI)
    python main.py --demo    → Jalankan semua demo + hasilkan semua grafik
    python main.py --plot    → Hasilkan semua grafik saja
"""

import sys
import os
import math

# Pastikan output direktori ada
os.makedirs("output", exist_ok=True)

# ─── Import Modul Proyek ──────────────────────────────────────────────────────
from src.mol      import (hitung_massa_molar, mol_dari_massa, massa_dari_mol,
                           jumlah_partikel, volume_gas_stp, ringkasan_senyawa,
                           AVOGADRO)
from src.molarity import (hitung_molaritas, hitung_molaritas_dari_massa,
                           massa_untuk_molaritas, pengenceran_c1v1_c2v2,
                           pengenceran_serial, pencampuran_larutan,
                           molaritas_dari_persen_massa, mmol_per_L_ke_mg_per_dL,
                           KONSENTRASI_FISIOLOGIS)
from src.buffer   import (henderson_hasselbalch, cari_rasio_untuk_ph,
                           cari_konsentrasi_buffer, kapasitas_buffer,
                           simulasi_titrasi, ph_darah_henderson,
                           BUFFER_BIOLOGIS)
from src.osmosis  import (tekanan_osmotik, klasifikasi_toniksitas,
                           osmolalitas_larutan, osmolalitas_plasma_estimasi,
                           simulasi_perpindahan_air, penurunan_titik_beku,
                           LARUTAN_FISIOLOGIS, FAKTOR_VANTT_HOFF,
                           OSMOLALITAS_PLASMA)


# ══════════════════════════════════════════════════════════════════════════════
#   BAGIAN 1 — DEMO: MOL DAN MASSA MOLAR
# ══════════════════════════════════════════════════════════════════════════════
def demo_mol():
    print("\n" + "═"*65)
    print("  MODUL 1: MOL DAN MASSA MOLAR")
    print("═"*65)

    # Senyawa biologis penting
    senyawa = [
        ("C6H12O6",   "Glukosa",         180.0,   None),   # 1 mol
        ("C12H22O11", "Sukrosa",         None,    0.5),
        ("NaCl",      "Natrium Klorida", 5.845,   None),   # 0.1 mol
        ("NaHCO3",    "Natrium Bikarbonat", None, 0.02),
        ("Ca3(PO4)2", "Kalsium Fosfat",  31.02,   None),
        ("C27H46O",   "Kolesterol",      None,    1.0),
    ]

    print(f"\n{'Senyawa':<22} {'Rumus':<14} {'Mr (g/mol)':<12} "
          f"{'Massa (g)':<12} {'n (mol)':<12} {'Partikel':<14}")
    print("-"*90)

    for rumus, nama, massa_g, n_mol in senyawa:
        try:
            data = ringkasan_senyawa(rumus, massa_g=massa_g, n_mol=n_mol)
            print(f"{nama:<22} {rumus:<14} {data['massa_molar']:<12.3f} "
                  f"{data['massa_g']:<12.4f} {data['n_mol']:<12.6f} "
                  f"{data['jumlah_partikel']:.4e}")
        except ValueError as e:
            print(f"  [!] {nama}: {e}")

    # Detail glukosa
    print("\n── Detail: Glukosa (C6H12O6) ──")
    data_glu = ringkasan_senyawa("C6H12O6", massa_g=180.0)
    print(f"  Komposisi atom : {data_glu['komposisi']}")
    print(f"  Massa molar    : {data_glu['massa_molar']} g/mol")
    print(f"  Jumlah mol     : {data_glu['n_mol']} mol")
    print(f"  Jumlah partikel: {data_glu['jumlah_partikel']:.4e} molekul")
    print(f"  Volume di STP  : {data_glu['volume_stp_L']} L  (gas ideal)")


# ══════════════════════════════════════════════════════════════════════════════
#   BAGIAN 2 — DEMO: MOLARITAS DAN PENGENCERAN
# ══════════════════════════════════════════════════════════════════════════════
def demo_molaritas():
    print("\n" + "═"*65)
    print("  MODUL 2: MOLARITAS DAN PENGENCERAN")
    print("═"*65)

    # 2a. Hitung molaritas dari massa
    print("\n[2a] Molaritas larutan NaCl fisiologis (9 g/L):")
    M_NaCl = hitung_molaritas_dari_massa(9.0, "NaCl", 1.0)
    print(f"     M = {M_NaCl} mol/L  ≈ {M_NaCl*1000:.1f} mM")
    print(f"     ✓ Normal Saline 0.9% = 154 mM NaCl (referensi: 154 mM)")

    # 2b. Massa untuk membuat larutan
    print("\n[2b] Berapa gram NaHCO3 untuk 500 mL larutan 0.1 M?")
    m = massa_untuk_molaritas(0.1, "NaHCO3", 0.5)
    print(f"     Massa = {m} g  NaHCO3")

    # 2c. Pengenceran C1V1 = C2V2
    print("\n[2c] Pengenceran: HCl 12 M → HCl 1 M, volume akhir 100 mL")
    V1 = pengenceran_c1v1_c2v2(C1=12.0, C2=1.0, V2=0.1)
    print(f"     V1 = {V1*1000:.2f} mL  larutan stok yang diambil")
    print(f"     Ditambahkan pelarut: {(0.1-V1)*1000:.2f} mL aquades")

    # 2d. Pengenceran serial
    print("\n[2d] Pengenceran serial 10× dari larutan glukosa 1 M (5 langkah):")
    data_serial = pengenceran_serial(1.0, 10, 5)
    for d in data_serial:
        print(f"     Langkah {d['langkah']:>2} ({d['label']:<6}): "
              f"{d['konsentrasi']:.2e} M")

    # 2e. Konsentrasi fisiologis
    print("\n[2e] Konsentrasi fisiologis zat utama dalam plasma darah:")
    Mr_tabel = {
        "Glukosa (C6H12O6)":    180.156,
        "NaCl":                 58.44,
    }
    for zat, C_mM in list(KONSENTRASI_FISIOLOGIS.items())[:4]:
        mg_dL = C_mM * Mr_tabel.get(zat, 58.44) * 0.1
        print(f"     {zat:<35} {C_mM:>6.1f} mM  | ~{mg_dL:>6.1f} mg/dL")

    # 2f. Pencampuran larutan
    print("\n[2f] Mencampur 200 mL NaCl 0.5 M dengan 300 mL NaCl 0.2 M:")
    camp = pencampuran_larutan(0.5, 0.2, 0.2, 0.3)
    print(f"     Volume total    = {camp['V_total_L']*1000} mL")
    print(f"     Konsentrasi akhir = {camp['C_campuran_M']} M")


# ══════════════════════════════════════════════════════════════════════════════
#   BAGIAN 3 — DEMO: LARUTAN BUFFER
# ══════════════════════════════════════════════════════════════════════════════
def demo_buffer():
    print("\n" + "═"*65)
    print("  MODUL 3: LARUTAN BUFFER BIOLOGIS")
    print("═"*65)

    # 3a. Henderson-Hasselbalch untuk buffer biologis
    print("\n[3a] pH Buffer utama darah (CO2/HCO3-)")
    print(f"     pKa efektif = 6.1")
    for C_asam, C_basa, konteks in [
        (1.2,  24.0, "Normal (pCO2=40, HCO3=24)"),
        (1.6,  24.0, "Asidosis Respiratorik (pCO2 naik)"),
        (0.9,  24.0, "Alkalosis Respiratorik (pCO2 turun)"),
        (1.2,  18.0, "Asidosis Metabolik (HCO3 turun)"),
        (1.2,  30.0, "Alkalosis Metabolik (HCO3 naik)"),
    ]:
        pH = henderson_hasselbalch(6.1, C_asam, C_basa)
        status = "NORMAL" if 7.35 <= pH <= 7.45 else ("ASIDOSIS" if pH < 7.35 else "ALKALOSIS")
        print(f"     CO2={C_asam} mM, HCO3={C_basa} mM → pH={pH:.3f}  [{konteks}] → {status}")

    # 3b. Sistem buffer fosfat intrasel
    print("\n[3b] Buffer Fosfat (H2PO4-/HPO42-, pKa=7.2) — intrasel")
    hasil = cari_konsentrasi_buffer(7.4, 7.2, C_total=0.1)
    print(f"     Untuk pH = 7.4 (target), C_total = 0.1 M:")
    print(f"     [H2PO4-] = {hasil['C_asam_M']*1000:.2f} mM")
    print(f"     [HPO42-] = {hasil['C_basa_M']*1000:.2f} mM")
    print(f"     Rasio = {hasil['rasio']}")

    # 3c. Kapasitas buffer
    print("\n[3c] Kapasitas buffer beberapa sistem (C = 0.1 M, pH = pKa):")
    for nama, info in list(BUFFER_BIOLOGIS.items())[:4]:
        pKa_buf = info["pKa"]
        beta = kapasitas_buffer(0.1, pKa_buf, pKa_buf)
        print(f"     {nama:<45} pKa={pKa_buf}  β={beta*1000:.3f} mmol/L/pH")

    # 3d. Analisis gas darah (ABG)
    print("\n[3d] Analisis Gas Darah (ABG) — Sistem CO2/HCO3-")
    kasus = [
        (40, 24, "Normal"),
        (60, 28, "Asidosis Resp. Kronik + Kompensasi Metabolik"),
        (25, 18, "Alkalosis Resp. + Asidosis Metabolik"),
        (40, 15, "Asidosis Metabolik Murni"),
    ]
    print(f"     {'pCO2':>6} {'HCO3':>6} {'pH':>6} {'Status':<20} {'Gangguan'}")
    print("     " + "-"*75)
    for pCO2, HCO3, konteks in kasus:
        hasil = ph_darah_henderson(pCO2, HCO3)
        print(f"     {pCO2:>5}  {HCO3:>5}  {hasil['pH']:>6.3f}  "
              f"{hasil['status']:<20} {hasil['gangguan']}")


# ══════════════════════════════════════════════════════════════════════════════
#   BAGIAN 4 — DEMO: OSMOSIS DAN TONIKSITAS
# ══════════════════════════════════════════════════════════════════════════════
def demo_osmosis():
    print("\n" + "═"*65)
    print("  MODUL 4: TEKANAN OSMOTIK DAN TONIKSITAS")
    print("═"*65)

    T_tubuh = 310.15   # K = 37°C

    # 4a. Tekanan osmotik
    print("\n[4a] Tekanan osmotik larutan biologis pada suhu 37°C:")
    contoh = [
        ("Glukosa 5 mM (C6H12O6)", 0.005, 1),
        ("NaCl 154 mM",            0.154, 2),
        ("Glukosa 278 mM (D5W)",   0.278, 1),
        ("NaCl 308 mM (plasma eq)",0.308, 2),
        ("Albumin plasma ~0.6 mM", 0.0006, 1),
    ]
    print(f"     {'Larutan':<35} {'π (mmHg)':>10} {'π (atm)':>8} {'π (kPa)':>8}")
    print("     " + "-"*65)
    for nama, M, i in contoh:
        pi = tekanan_osmotik(M, T_tubuh, i)
        print(f"     {nama:<35} {pi['pi_mmHg']:>10.1f} {pi['pi_atm']:>8.4f} {pi['pi_kPa']:>8.2f}")

    # 4b. Osmolalitas dan toniksitas larutan fisiologis
    print("\n[4b] Toniksitas larutan fisiologis terhadap plasma:")
    print(f"     (Referensi plasma: {OSMOLALITAS_PLASMA} mOsm/kg)")
    print(f"     {'Larutan':<30} {'Osm':>6} {'Toniksitas':<14} Efek pada Sel")
    print("     " + "-"*80)
    for nama, info in LARUTAN_FISIOLOGIS.items():
        hasil = klasifikasi_toniksitas(info["osmolalitas"])
        nama_pendek = nama[:29]
        print(f"     {nama_pendek:<30} {info['osmolalitas']:>5.0f}  "
              f"{hasil['toniksitas']:<14} {hasil['efek_sel'][:40]}...")

    # 4c. Estimasi osmolalitas plasma
    print("\n[4c] Estimasi osmolalitas plasma (Rumus Worthley):")
    pasien = [
        (140, 5.0,  15, "Normal"),
        (145, 22.2, 25, "Hiperglikemia (diabetes)"),
        (150, 5.0,  50, "Azotemia + Hipernatremia"),
        (130, 5.0,  10, "Hiponatremia"),
    ]
    for Na, glu, BUN, konteks in pasien:
        hasil = osmolalitas_plasma_estimasi(Na, glu, BUN)
        print(f"     Na={Na}, Glu={glu} mM, BUN={BUN}: "
              f"Posm = {hasil['osmolalitas']:.1f} mOsm → {hasil['status']}  [{konteks}]")

    # 4d. Properti koligatif
    print("\n[4d] Properti koligatif NaCl 0.154 M (isotonic saline):")
    from src.osmosis import penurunan_titik_beku, kenaikan_titik_didih
    dTf = penurunan_titik_beku(0.154, i=2)
    dTb = kenaikan_titik_didih(0.154, i=2)
    print(f"     Penurunan titik beku : ΔTf = {dTf} °C  (titik beku = {-dTf:.4f} °C)")
    print(f"     Kenaikan titik didih : ΔTb = {dTb} °C  (titik didih = {100+dTb:.4f} °C)")


# ══════════════════════════════════════════════════════════════════════════════
#   BAGIAN 5 — HASILKAN SEMUA GRAFIK
# ══════════════════════════════════════════════════════════════════════════════
def hasilkan_grafik():
    print("\n" + "═"*65)
    print("  MODUL 5: MENGHASILKAN GRAFIK VISUALISASI")
    print("═"*65)
    from src.visualisasi import (plot_kurva_buffer, plot_titrasi,
                                   plot_tekanan_osmotik, plot_pengenceran_serial,
                                   plot_simulasi_osmosis,
                                   plot_ringkasan_larutan_fisiologis)

    print("\n  Menghasilkan grafik...")

    # Grafik 1: Kurva Buffer Fosfat (pKa 7.2)
    print("\n  [1/6] Kurva Buffer Fosfat")
    plot_kurva_buffer(7.2, 0.1, "Fosfat (H₂PO₄⁻/HPO₄²⁻)",
                      "output/1_kurva_buffer_fosfat.png")

    # Grafik 1b: Kurva Buffer Bikarbonat (pKa 6.1)
    plot_kurva_buffer(6.1, 0.025, "Bikarbonat (CO₂/HCO₃⁻) — Sistem Buffer Darah",
                      "output/1b_kurva_buffer_bikarbonat.png")

    # Grafik 2: Kurva Titrasi Buffer Fosfat
    print("  [2/6] Kurva Titrasi Buffer Fosfat")
    data_titrasi = simulasi_titrasi(
        C_asam_0=0.05, C_basa_0=0.05, pKa=7.2,
        volume_total_L=0.1, C_titran=0.1, titran="basa"
    )
    plot_titrasi(data_titrasi, 7.2, "H₂PO₄⁻ / HPO₄²⁻  (pKa = 7.2)",
                 "output/2_titrasi_fosfat.png")

    # Grafik 3: Tekanan Osmotik
    print("  [3/6] Tekanan Osmotik & Toniksitas")
    plot_tekanan_osmotik("output/3_tekanan_osmotik.png")

    # Grafik 4: Pengenceran Serial Glukosa
    print("  [4/6] Pengenceran Serial")
    data_serial = pengenceran_serial(1.0, 10, 6)
    plot_pengenceran_serial(data_serial, 1.0, 10, "output/4_pengenceran_serial.png")

    # Grafik 5a: Simulasi osmosis — sel hipotonik
    print("  [5/6] Simulasi Osmosis Sel")
    data_hipo = simulasi_perpindahan_air(
        C_dalam=290, C_luar=150, volume_sel_L=1e-12, koef_Lp=0.003, t_max=120
    )
    plot_simulasi_osmosis(data_hipo, 290, 150, "output/5a_osmosis_hipotonik.png")

    data_hiper = simulasi_perpindahan_air(
        C_dalam=290, C_luar=500, volume_sel_L=1e-12, koef_Lp=0.003, t_max=120
    )
    plot_simulasi_osmosis(data_hiper, 290, 500, "output/5b_osmosis_hipertonik.png")

    # Grafik 6: Ringkasan Larutan Fisiologis
    print("  [6/6] Ringkasan Larutan Fisiologis")
    plot_ringkasan_larutan_fisiologis("output/6_larutan_fisiologis.png")

    print("\n  ✅ Semua grafik tersimpan di folder 'output/'")


# ══════════════════════════════════════════════════════════════════════════════
#   MENU INTERAKTIF
# ══════════════════════════════════════════════════════════════════════════════
def tampilkan_menu():
    print("\n" + "┌" + "─"*63 + "┐")
    print("│{:^63}│".format("IF3211 — Mol, Molaritas, dan Larutan Biologis"))
    print("├" + "─"*63 + "┤")
    print("│  1. Demo Mol & Massa Molar                                    │")
    print("│  2. Demo Molaritas & Pengenceran                              │")
    print("│  3. Demo Larutan Buffer (Henderson-Hasselbalch)               │")
    print("│  4. Demo Osmosis & Toniksitas                                 │")
    print("│  5. Hasilkan Semua Grafik Visualisasi                         │")
    print("│  6. Kalkulator Interaktif (Mol / Molaritas / Buffer)          │")
    print("│  0. Keluar                                                    │")
    print("└" + "─"*63 + "┘")


def kalkulator_interaktif():
    print("\n── Kalkulator Interaktif ──")
    print("  a. Hitung mol dari massa")
    print("  b. Hitung molaritas")
    print("  c. Hitung pH buffer (Henderson-Hasselbalch)")
    print("  d. Hitung tekanan osmotik")
    print("  e. Analisis gas darah (ABG)")
    pilih = input("  Pilih (a/b/c/d/e): ").strip().lower()

    try:
        if pilih == "a":
            formula = input("  Rumus kimia (misal: C6H12O6): ").strip()
            massa   = float(input("  Massa (gram): "))
            data = ringkasan_senyawa(formula, massa_g=massa)
            print(f"\n  Massa molar : {data['massa_molar']} g/mol")
            print(f"  Jumlah mol  : {data['n_mol']} mol")
            print(f"  Partikel    : {data['jumlah_partikel']:.4e}")

        elif pilih == "b":
            formula = input("  Rumus kimia: ").strip()
            massa   = float(input("  Massa zat terlarut (gram): "))
            vol     = float(input("  Volume larutan (mL): ")) / 1000
            M = hitung_molaritas_dari_massa(massa, formula, vol)
            print(f"\n  Molaritas : {M} M = {M*1000:.2f} mM")

        elif pilih == "c":
            pKa   = float(input("  pKa asam lemah: "))
            C_asam = float(input("  [HA] konsentrasi asam (M): "))
            C_basa = float(input("  [A-] konsentrasi basa konjugasi (M): "))
            pH = henderson_hasselbalch(pKa, C_asam, C_basa)
            beta = kapasitas_buffer(C_asam + C_basa, pKa, pH)
            print(f"\n  pH larutan buffer   : {pH}")
            print(f"  Kapasitas buffer β : {beta*1000:.4f} mmol/L/pH")

        elif pilih == "d":
            M   = float(input("  Molaritas (M): "))
            T_C = float(input("  Suhu (°C): "))
            i   = int(input("  Faktor Van't Hoff (i): "))
            pi  = tekanan_osmotik(M, T_C + 273.15, i)
            print(f"\n  π = {pi['pi_atm']} atm = {pi['pi_mmHg']:.2f} mmHg = {pi['pi_kPa']:.3f} kPa")

        elif pilih == "e":
            pCO2 = float(input("  pCO2 (mmHg, normal 40): "))
            HCO3 = float(input("  HCO3- (mM, normal 24): "))
            hasil = ph_darah_henderson(pCO2, HCO3)
            print(f"\n  pH darah  : {hasil['pH']}")
            print(f"  Status    : {hasil['status']}")
            print(f"  Gangguan  : {hasil['gangguan']}")

    except Exception as e:
        print(f"\n  [!] Error: {e}")


# ══════════════════════════════════════════════════════════════════════════════
#   ENTRY POINT
# ══════════════════════════════════════════════════════════════════════════════
def main():
    print("\n" + "╔" + "═"*63 + "╗")
    print("║{:^63}║".format("IF3211 Domain-Specific Computation"))
    print("║{:^63}║".format("Mol, Molaritas, dan Larutan Biologis"))
    print("╚" + "═"*63 + "╝")

    # Mode CLI
    if "--demo" in sys.argv:
        demo_mol()
        demo_molaritas()
        demo_buffer()
        demo_osmosis()
        hasilkan_grafik()
        return

    if "--plot" in sys.argv:
        hasilkan_grafik()
        return

    # Mode interaktif
    while True:
        tampilkan_menu()
        pilihan = input("  Pilih menu (0–6): ").strip()

        if   pilihan == "1": demo_mol()
        elif pilihan == "2": demo_molaritas()
        elif pilihan == "3": demo_buffer()
        elif pilihan == "4": demo_osmosis()
        elif pilihan == "5": hasilkan_grafik()
        elif pilihan == "6": kalkulator_interaktif()
        elif pilihan == "0":
            print("\n  Terima kasih! Semoga sukses projeknya 🧪\n")
            break
        else:
            print("  [!] Pilihan tidak valid.")


if __name__ == "__main__":
    main()
