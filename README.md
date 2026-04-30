# BioMol Toolkit – Mol & Larutan Biologis

Project ini merupakan bagian dari tugas mata kuliah Domain-Specific Computation (IF3211) yang berfokus pada penerapan konsep biologi ke dalam solusi berbasis komputasi.

Topik yang diambil dalam proyek ini adalah Mol, Molaritas, dan Larutan Biologis, dengan tujuan membangun tools sederhana berbasis Python untuk membantu memahami dan menghitung berbagai konsep dasar dalam kimia/biologi secara interaktif.

## Latar Belakang

Perhitungan seperti mol, molaritas, pengenceran, hingga sistem buffer sering muncul dalam studi biologi dan kimia, tapi seringkali cukup abstrak kalau hanya dipelajari secara teori.

Melalui project ini, konsep-konsep tersebut diimplementasikan ke dalam program Python berbasis CLI (Command Line Interface), sehingga pengguna bisa langsung mencoba dan melihat hasil perhitungan secara praktis.

## Tujuan
- Mengimplementasikan konsep biologi (mol dan larutan) ke dalam program komputasi
- Membantu visualisasi dan pemahaman konsep melalui simulasi sederhana
- Melatih kemampuan problem solving dalam konteks domain biologi

# Fitur Utama

Program terdiri dari beberapa modul utama:

- Mol & Massa Molar: Perhitungan jumlah mol berdasarkan massa dan massa molar
- Molaritas & Pengenceran: Menghitung konsentrasi larutan dan simulasi pengenceran
- Larutan Buffer: Perhitungan pH buffer menggunakan pendekatan dasar
- Osmosis & Tonisitas: Analisis kondisi larutan (hipotonik, hipertonik, isotonik)
- Visualisasi: Grafik sederhana untuk membantu interpretasi hasil

## Struktur Project

```
bio_mol_toolkit/
├── main.py
├── requirements.txt
└── src/
    ├── mol.py
    ├── molarity.py
    ├── buffer.py
    ├── osmosis.py
    └── visualisasi.py
```

## Cara Menjalankan
1. Clone repository ini
2. Install dependency: ```pip install -r requirements.txt```
4. Jalankan program: ```python main.py```

## Output Program

Program berjalan dalam bentuk CLI dan akan menampilkan:

- hasil perhitungan numerik
- interpretasi sederhana
- serta grafik (untuk beberapa modul)

## Metode yang Digunakan

Pendekatan yang digunakan dalam project ini bersifat deterministik, dengan mengimplementasikan langsung rumus-rumus dasar seperti:

- hubungan mol dan massa
- rumus molaritas
- persamaan Henderson-Hasselbalch (buffer)
- konsep gradien konsentrasi pada osmosis

## Tim

Project ini dikerjakan secara berkelompok sebagai bagian dari tugas akhir mata kuliah.

## Catatan

Project ini dibuat untuk keperluan pembelajaran, sehingga masih banyak ruang untuk pengembangan lebih lanjut, baik dari sisi akurasi model maupun fitur visualisasi.
