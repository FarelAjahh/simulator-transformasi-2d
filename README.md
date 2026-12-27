# Simulator Transformasi Geometri 2D (Bangun Datar)

Aplikasi web interaktif untuk memvisualisasikan efek transformasi matriks 2×2 terhadap bangun datar asimetris dalam bidang Kartesius 2D. Proyek ini dibuat untuk memenuhi Tugas Akhir Mata Kuliah Aljabar Matriks, Program Studi Teknologi Informasi, Politeknik Caltex Riau.

## Fitur Utama (Core Engine)

- **Transformasi Linier:** Preset transformasi (Identitas, Rotasi θ, Refleksi, Scaling, Shear) dan input matriks A (2×2) kustom dengan tombol Reset.
- **Perkalian Matriks Manual:** Implementasi fungsi perkalian `P' = A × P` (2×2 dengan 2×n) dari nol tanpa _built-in solver_.
- **Determinan & Orientasi:** Perhitungan manual `det(A) = ad - bc` untuk faktor skala luas `|det(A)|`, deteksi orientasi terbalik (`det < 0`), dan deteksi kasus singular (`det = 0`).
- **Nilai & Vektor Eigen:** Perhitungan persamaan karakteristik `det(A - λI) = 0`, plot garis invarian real, verifikasi numerik `A·v ≈ λ·v`, serta penanganan nilai eigen kompleks.

## Modul Eksplorasi & Validasi Matematis

- **OBE & Rank Matriks:** Eliminasi Gauss manual hingga bentuk eselon baris (REF) untuk menentukan _rank_ matriks.
- **SPL Inverse Mapping (`Ax = b`):** Mencari titik asal `x` dari titik tujuan `b` menggunakan matriks augmented `[A | b]` (solusi tunggal, tak hingga banyak, atau tidak ada solusi).
- **Ruang Vektor & Basis Standar:** Visualisasi vektor basis `e1`, `e2` serta hasil transformasinya `A·e1`, `A·e2` dan uji kebebasan linier.

## Cara Menjalankan Aplikasi

1. Pastikan file `index.html`, `script.js`, `style.css` dan `README.md` berada dalam satu folder.
2. Klik ganda file **`index.html`** untuk membukanya langsung di web browser (Chrome, Edge, atau Firefox).
   - _Tidak memerlukan instalasi server lokal, Python, atau library eksternal._
3. Pilih bangun datar pada panel kiri, lalu ubah preset atau nilai matriks `a, b, c, d` untuk mengamati hasil transformasi secara _real-time_.

## Pengembang

- Farel Yuliansa (NIM. 2555301064)
