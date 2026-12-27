# Simulator Transformasi Geometri 2D

Aplikasi web interaktif untuk memvisualisasikan transformasi matriks 2×2 terhadap bangun datar pada bidang Kartesius 2D. Proyek ini dibuat untuk memenuhi Proyek Akhir mata kuliah Aljabar Matriks.

## Isi Folder

Pastikan ketiga file berikut berada dalam folder yang sama:

```text
simulator-transformasi-2d/
├── index.html
├── style.css
├── script.js
└── README.md
```

## Cara Menjalankan

1. Unduh dan ekstrak folder proyek.
2. Buka folder proyek.
3. Klik dua kali `index.html` atau klik kanan lalu pilih browser (Chrome, Firefox, atau Edge).
4. Aplikasi akan terbuka langsung di browser.

**Tidak diperlukan instalasi, server lokal, atau library tambahan.** Jangan memisahkan atau mengganti nama `style.css` dan `script.js`, karena keduanya dipanggil oleh `index.html`.

## Cara Menggunakan

1. Pilih bangun datar pada panel input.
2. Pilih preset transformasi, seperti identitas, rotasi, refleksi, scaling, shear, atau kasus singular.
3. Untuk pengujian khusus, pilih transformasi kustom dan masukkan elemen matriks A (a, b, c, d).
4. Amati bangun awal dan hasil transformasi pada bidang Kartesius.
5. Gunakan tab **Koordinat**, **Eigen**, **OBE & Rank**, **SPL Ax = b**, dan **Ruang Vektor** untuk melihat hasil perhitungan dan analisis matematis.
6. Tekan **Reset** untuk mengembalikan pengaturan awal.

## Fitur Utama

- Perkalian matriks transformasi 2×2 dengan matriks koordinat 2×n.
- Perhitungan determinan, faktor perubahan luas, dan orientasi.
- Perhitungan nilai serta vektor eigen.
- Eliminasi Gauss/OBE dan perhitungan rank.
- Analisis SPL `Ax = b` untuk solusi tunggal, tak hingga banyak solusi, atau tidak ada solusi.
- Visualisasi basis standar dan hasil transformasinya.

## Teknologi

HTML5, CSS3, JavaScript murni (Vanilla JS), dan HTML Canvas. Perhitungan matriks diimplementasikan secara manual tanpa library aljabar eksternal.

## Pengembang

Farel Yuliansa — NIM 2555301064  
Program Studi Teknologi Informasi, Politeknik Caltex Riau — 2026
