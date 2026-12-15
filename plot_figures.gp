# ==============================================================================
# Skrip Gnuplot untuk Dinamika Rotasi Mesin Cuci Bukaan Depan (Front-Loading)
# Menghasilkan 4 gambar PNG berkualitas publikasi untuk LaTeX:
#   1. fig1_baseline_dynamics.png
#   2. fig2_unbalance_mass.png
#   3. fig3_target_rpm.png
#   4. fig4_validasi_matlab.png  (butuh validasi_matlab_residu.dat dari MATLAB)
#
# Urutan kerja: python washing_machine_sim.py -> validasi_matlab (MATLAB/Octave)
#               -> gnuplot plot_figures.gp
# ==============================================================================

set terminal pngcairo size 1200,800 enhanced font "Arial,13" linewidth 2
set grid lc rgb "#dddddd" lt 1
set border linewidth 1.5
set decimalsign ','    # koma sebagai pemisah desimal pada label sumbu

# ------------------------------------------------------------------------------
# GAMBAR 1: Kecepatan Sudut & Gaya Sentrifugal Tak Seimbang (Kondisi Acuan)
# ------------------------------------------------------------------------------
set output "fig1_baseline_dynamics.png"
set title "Transien Percepatan Putar Acuan (m_u = 0,30 kg, {/Symbol t}_0 = 13,95 N{/Symbol \267}m)" font "Arial Bold,15"
set xlabel "Waktu, t [s]"
set ylabel "Kecepatan Sudut, {/Symbol w} [rad/s]" tc rgb "#0055aa"
set y2label "Gaya Sentrifugal Tak Seimbang, F_u [N]" tc rgb "#cc2200"
set ytics nomirror tc rgb "#0055aa"
set y2tics tc rgb "#cc2200"
set xrange [0:40]
set yrange [0:115]
set y2range [0:900]
set key bottom right box opaque

plot "baseline_dynamics.dat" using 1:2 axes x1y1 with lines lw 2.5 lc rgb "#0055aa" title "Kecepatan Sudut {/Symbol w}(t) [rad/s]", \
     "baseline_dynamics.dat" using 1:4 axes x1y2 with lines lw 2.5 dt 2 lc rgb "#cc2200" title "Gaya Sentrifugal F_u(t) [N]"

unset y2label
unset y2tics
set ytics mirror tc rgb "#000000"
set ylabel textcolor rgb "#000000"

# ------------------------------------------------------------------------------
# GAMBAR 2: Variasi Terkendali 1 - Pengaruh Massa Tak Seimbang m_u
# ------------------------------------------------------------------------------
set output "fig2_unbalance_mass.png"
set title "Pengaruh Massa Tak Seimbang m_u terhadap Gaya Sentrifugal Radial ({/Symbol t}_0 = 13,95 N{/Symbol \267}m)" font "Arial Bold,15"
set xlabel "Waktu, t [s]"
set ylabel "Gaya Sentrifugal Tak Seimbang, F_u [N]"
set xrange [0:40]
set yrange [0:1500]
set key bottom right box opaque

plot "sweep_unbalance_mass.dat" using 1:2 with lines lw 2.5 lc rgb "#1b9e77" title "m_u = 0,10 kg (Maks: 275,1 N)", \
     "sweep_unbalance_mass.dat" using 1:3 with lines lw 2.5 lc rgb "#0055aa" title "m_u = 0,30 kg (Maks: 824,9 N)", \
     "sweep_unbalance_mass.dat" using 1:4 with lines lw 2.5 lc rgb "#d95f02" title "m_u = 0,50 kg (Maks: 1374,6 N)"

# ------------------------------------------------------------------------------
# GAMBAR 3: Variasi Terkendali 2 - Pengaruh Torsi Awal Motor tau_0
# ------------------------------------------------------------------------------
set output "fig3_target_rpm.png"
set title "Pengaruh Torsi Motor {/Symbol t}_0 terhadap Kecepatan Putar Drum (m_u = 0,30 kg)" font "Arial Bold,15"
set xlabel "Waktu, t [s]"
set ylabel "Kecepatan Putar Drum, n [rpm]"
set xrange [0:40]
set yrange [0:1400]
set key bottom right box opaque

plot "sweep_motor_torque.dat" using 1:2 with lines lw 2.5 lc rgb "#7570b3" title "{/Symbol t}_0 = 11,16 N{/Symbol \267}m (target 800 rpm)", \
     "sweep_motor_torque.dat" using 1:3 with lines lw 2.5 lc rgb "#0055aa" title "{/Symbol t}_0 = 13,95 N{/Symbol \267}m (target 1000 rpm)", \
     "sweep_motor_torque.dat" using 1:4 with lines lw 2.5 lc rgb "#e7298a" title "{/Symbol t}_0 = 16,74 N{/Symbol \267}m (target 1200 rpm)"

# ------------------------------------------------------------------------------
# GAMBAR 4: Validasi MATLAB (ode45) terhadap Python (RK4) - kondisi acuan
# ------------------------------------------------------------------------------
set output "fig4_validasi_matlab.png"
set title "Validasi: Selisih {/Symbol w}_{Python} - {/Symbol w}_{MATLAB} (Kondisi Acuan)" font "Arial Bold,15"
set xlabel "Waktu, t [s]"
set ylabel "Selisih Kecepatan Sudut [10^{-7} rad/s]"
set xrange [0:40]
set yrange [-8:8]
set key top right box opaque

plot "validasi_matlab_residu.dat" using 1:($4*1e7) with lines lw 1.5 lc rgb "#0055aa" title "{/Symbol w}_{RK4, Python} - {/Symbol w}_{ode45, MATLAB}", \
     5 with lines dt 2 lw 1.5 lc rgb "#cc2200" title "{/Symbol \261} batas pembulatan data .dat (5{/Symbol \264}10^{-7} rad/s)", \
     -5 with lines dt 2 lw 1.5 lc rgb "#cc2200" notitle

unset output
print "[OK] Gambar dibuat: fig1_baseline_dynamics.png, fig2_unbalance_mass.png, fig3_target_rpm.png, fig4_validasi_matlab.png"
