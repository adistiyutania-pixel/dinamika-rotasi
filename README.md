# dinamika-rotasi
EAS Fisika Terapan Kelas 1C dengan anggota kelompok: Adisti Yutania Putri (2042261077) dan Balinda Nona Dinar Nareswari (2042261106) dengan Dosen Mata Kuliah Fisika Terapan: Pak Ahmad Radhy, S.Si., M.Si.

# Simulasi Dinamika Rotasi Mesin Cuci Bukaan Depan (Front-Loading)

## 1. Gambaran Proyek
Repositori ini berisi simulasi numerik yang dapat direproduksi untuk siklus pengeringan putar (*spin*) drum mesin cuci bukaan depan. Drum dimodelkan sebagai benda tegar dengan satu gumpalan cucian tak seimbang eksentrik ($m_u$).

Alur kerja terdiri atas tiga tahap berurutan:

| Tahap | Alat | Berkas | Keluaran |
|---|---|---|---|
| 1. Simulasi | Python (RK4) | `washing_machine_sim.py` | `*.dat` |
| 2. Validasi | MATLAB / GNU Octave (`ode45`) | `validasi_matlab.m` | `validasi_matlab.dat`, `validasi_matlab_residu.dat` |
| 3. Grafik | Gnuplot | `plot_figures.gp` | `fig1`–`fig4` (`.png`) |

## 2. Kebutuhan
- Python 3.10+ dengan `numpy` (`pip install numpy`)
- MATLAB (R2014b ke atas) **atau** GNU Octave 6+ (gratis, sintaks sama)
- Gnuplot 5.4+
- Kompiler LaTeX (`pdflatex` + `bibtex`, atau Overleaf). Layout memakai kelas standar `article` satu kolom, tanpa templat tambahan.

## 3. Langkah Menjalankan
1. **Simulasi** (Python RK4):
   ```bash
   python washing_machine_sim.py
   ```
   Mencetak galat analitik, orde konvergensi RK4 ($p \approx 4$), konsistensi usaha-energi, dan ringkasan variasi parameter, lalu mengekspor `convergence_rk4.dat`, `baseline_dynamics.dat`, `sweep_unbalance_mass.dat`, dan `sweep_motor_torque.dat`.

2. **Validasi** (MATLAB, sebelum data digambar). Buka MATLAB di folder ini lalu ketik:
   ```matlab
   validasi_matlab
   ```
   atau lewat Octave dari terminal:
   ```bash
   octave --eval validasi_matlab
   ```
   Skrip menyelesaikan ulang persamaan gerak secara independen dengan `ode45` (toleransi 1e-11) dan membandingkannya dengan data Python. Setiap kasus diberi status **LULUS** jika selisih relatif maksimum kecepatan sudut < 1e-6. Lanjutkan ke tahap 3 hanya jika semua kasus LULUS.

3. **Grafik** (Gnuplot):
   ```bash
   gnuplot plot_figures.gp
   ```
   Menghasilkan `fig1_baseline_dynamics.png`, `fig2_unbalance_mass.png`, `fig3_target_rpm.png`, dan `fig4_validasi_matlab.png` (residu validasi; butuh keluaran tahap 2).

4. **Laporan** (LaTeX):
   ```bash
   pdflatex main && bibtex main && pdflatex main && pdflatex main
   ```

## 4. Sumber Parameter
Semua parameter di `CONFIG` (Python) dan `validasi_matlab.m` diambil dari sumber, bukan asumsi:
- Nygards & Berbyuk (2012), Multibody Syst. Dyn. 27(2):197-238: massa drum 6,68 kg, inersia drum 0,19 kg.m^2, massa tak seimbang 0,1/0,3/0,5 kg, jari-jari 0,252 m, target 1000 rpm dalam 20 s, massa sistem tabung 35,6 kg.
- Spesifikasi LG F12B8QDA: kapasitas 7 kg, RMC 53 %, kecepatan putar 800/1200 rpm.
- Redaman `b_ef` dan torsi `tau_0` dihitung (kalibrasi) dari dua data sumber di atas.

## 5. Hasil Validasi (ringkas)
Seluruh 7 kasus LULUS. Selisih relatif maksimum: ~4,8e-9 (variasi massa) dan 4,2e-8 sampai 6,3e-8 (variasi kecepatan). Nilai sebesar ini setara dengan pembulatan desimal saat data disimpan ke `.dat`. Nilai $F_u(40\,s)$, $t_{krit}$, dan $t_{95}$ dari MATLAB identik dengan Python. Kecepatan kritis penempelan model (59,6 rpm) sesuai rentang 60-80 rpm pada literatur.

