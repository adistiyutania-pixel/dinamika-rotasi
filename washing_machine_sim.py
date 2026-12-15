#!/usr/bin/env python3
"""
Simulasi Dinamika Rotasi Drum Mesin Cuci Bukaan Depan (Front-Loading)
======================================================================
Mata Kuliah : Fisika Terapan I - Dinamika Rotasi (Teknik Instrumentasi)
Metode      : Integrasi Numerik Runge-Kutta Orde Keempat (RK4) Klasik
Reprodusibel: Seluruh parameter fisis dipusatkan dalam kamus CONFIG.
              Menjalankan skrip ini akan mencetak metrik verifikasi
              analitik/energi dan mengekspor berkas .dat untuk Gnuplot.
"""

import numpy as np

# ==============================================================================
# 1. PARAMETER KONFIGURASI TERPUSAT (SATUAN SI)
# ==============================================================================
# Setiap nilai diberi sumbernya. [N] = Nygards & Berbyuk (2012), Multibody Syst.
# Dyn. 27(2):197-238; [LG] = spesifikasi LG F12B8QDA (lg.com/uk); [H] = Halliday
# dkk. (2018). Nilai turunan dihitung di bawah CONFIG, bukan diasumsikan.
CONFIG = {
    "g": 9.81,              # Percepatan gravitasi [m/s^2]                         [H]
    "m_d": 6.68,            # Massa drum [kg] (Tabel 4)                            [N]
    "I_d": 0.19,            # Momen inersia drum thd sumbu putar [kg.m^2]
                            #   = 1,9e5 kg.mm^2 (Tabel 4, sumbu y)                 [N]
    "r_u": 0.252,           # Jari-jari posisi massa tak seimbang [m] (R_u, Bag. 5.2) [N]
    "r_c": 0.252,           # Jari-jari lapisan cucian [m]: dianggap menempel di
                            #   dinding drum, sama dengan r_u                      [N]
    "m_dry": 7.0,           # Kapasitas cucian kering terukur [kg]                 [LG]
    "RMC": 0.53,            # Kadar air sisa setelah pemerasan (53 %)              [LG]
    "m_u_base": 0.30,       # Massa tak seimbang acuan [kg] (validasi model)       [N]
    "rpm_target": 1000.0,   # Kecepatan putar target acuan [rpm] (Bag. 5.1)        [N]
    "t_spinup": 20.0,       # Durasi naik 0 -> 1000 rpm [s] (Bag. 5.1)             [N]
    "t_max": 40.0,          # Durasi total simulasi [s]
    "dt": 0.002,            # Langkah waktu integrasi RK4 [s]
    "sweep_m_u": [0.10, 0.30, 0.50],          # [kg]: 0,1 = satu kain uji 100 g; 0,3 dan 0,5 [N]
    "sweep_rpm": [800.0, 1000.0, 1200.0],     # [rpm]: pilihan kecepatan putar [LG], [N]
}

# ---- Besaran turunan (dihitung dari CONFIG) ----
M_C = CONFIG["m_dry"] * (1.0 + CONFIG["RMC"])          # massa cucian basah = 10,71 kg
OMEGA_TARGET = CONFIG["rpm_target"] * 2.0 * np.pi / 60.0


def _I_tot(m_u):
    return CONFIG["I_d"] + M_C * CONFIG["r_c"] ** 2 + m_u * CONFIG["r_u"] ** 2


# Kalibrasi redaman & torsi dari dua data sumber [N]: kecepatan target 1000 rpm
# dicapai (95 %) dalam t_spinup = 20 s  ->  t95 = (I/b) ln(20)
B_EFF_BASE = _I_tot(CONFIG["m_u_base"]) * np.log(20.0) / CONFIG["t_spinup"]
TAU0_BASE = B_EFF_BASE * OMEGA_TARGET
CONFIG["tau_0_base"] = TAU0_BASE
CONFIG["sweep_tau_0"] = [B_EFF_BASE * n * 2.0 * np.pi / 60.0 for n in CONFIG["sweep_rpm"]]


# ==============================================================================
# 2. MODEL FISIS & PERSAMAAN GERAK
# ==============================================================================
def compute_total_inertia(m_u: float) -> float:
    """Menghitung momen inersia total I_tot = I_drum + I_cucian + I_tak_seimbang."""
    return _I_tot(m_u)


def equations_of_motion(theta: float, omega: float, tau_0: float,
                        b_eff: float, m_u: float, I_tot: float):
    """
    Sistem PDB orde satu untuk dinamika rotasi drum eksentrik:
        d(theta)/dt = omega
        d(omega)/dt = (tau_0 - b_eff * omega - m_u * g * r_u * cos(theta)) / I_tot
    """
    dtheta_dt = omega
    tau_grav = m_u * CONFIG["g"] * CONFIG["r_u"] * np.cos(theta)
    domega_dt = (tau_0 - b_eff * omega - tau_grav) / I_tot
    return dtheta_dt, domega_dt


# ==============================================================================
# 3. PEMECAH NUMERIK RUNGE-KUTTA ORDE KEEMPAT (RK4)
# ==============================================================================
def simulate_rk4(t_max: float, dt: float, tau_0: float,
                 b_eff: float, m_u: float) -> dict:
    """Mengintegrasikan persamaan gerak rotasi pada selang [0, t_max] dengan RK4."""
    I_tot = compute_total_inertia(m_u)
    n_steps = int(round(t_max / dt))
    t = np.linspace(0.0, t_max, n_steps + 1)
    theta = np.zeros(n_steps + 1)
    omega = np.zeros(n_steps + 1)

    for i in range(n_steps):
        th, om = theta[i], omega[i]
        k1_th, k1_om = equations_of_motion(th, om, tau_0, b_eff, m_u, I_tot)
        k2_th, k2_om = equations_of_motion(
            th + 0.5 * dt * k1_th, om + 0.5 * dt * k1_om, tau_0, b_eff, m_u, I_tot
        )
        k3_th, k3_om = equations_of_motion(
            th + 0.5 * dt * k2_th, om + 0.5 * dt * k2_om, tau_0, b_eff, m_u, I_tot
        )
        k4_th, k4_om = equations_of_motion(
            th + dt * k3_th, om + dt * k3_om, tau_0, b_eff, m_u, I_tot
        )

        theta[i + 1] = th + (dt / 6.0) * (k1_th + 2.0 * k2_th + 2.0 * k3_th + k4_th)
        omega[i + 1] = om + (dt / 6.0) * (k1_om + 2.0 * k2_om + 2.0 * k3_om + k4_om)

    rpm = omega * 60.0 / (2.0 * np.pi)
    F_u = m_u * CONFIG["r_u"] * omega ** 2
    tau_net = tau_0 - b_eff * omega - m_u * CONFIG["g"] * CONFIG["r_u"] * np.cos(theta)
    P_mech = (tau_0 - b_eff * omega) * omega
    K_rot = 0.5 * I_tot * omega ** 2

    return {
        "t": t,
        "theta": theta,
        "omega": omega,
        "rpm": rpm,
        "F_u": F_u,
        "tau_net": tau_net,
        "P_mech": P_mech,
        "K_rot": K_rot,
        "I_tot": I_tot,
    }


# ==============================================================================
# 4. VERIFIKASI: PEMBANDING ANALITIK, KONVERGENSI & KESETIMBANGAN USAHA-ENERGI
# ==============================================================================
def run_verification(baseline: dict):
    """Melakukan uji verifikasi kuantitatif sesuai Kriteria Rubrik D."""
    print("=" * 72)
    print("1. PEMBANDING ANALITIK & KONVERGENSI LANGKAH WAKTU RK4 (SIMETRIS m_u = 0)")
    print("=" * 72)
    I_sym = compute_total_inertia(0.0)
    dts = [0.20, 0.10, 0.05, 0.025]
    errors = []

    with open("convergence_rk4.dat", "w", encoding="utf-8") as f:
        f.write("# dt[s] max_error[rad/s] l2_error[rad/s] observed_order\n")
        for idx, dt_test in enumerate(dts):
            res = simulate_rk4(CONFIG["t_max"], dt_test, CONFIG["tau_0_base"], B_EFF_BASE, 0.0)
            omega_exact = (CONFIG["tau_0_base"] / B_EFF_BASE) * (
                1.0 - np.exp(-(B_EFF_BASE / I_sym) * res["t"])
            )
            err_max = float(np.max(np.abs(res["omega"] - omega_exact)))
            err_l2 = float(np.sqrt(np.mean((res["omega"] - omega_exact) ** 2)))
            errors.append(err_max)

            if idx == 0:
                order_val = 0.0
                order_str = "N/A"
            else:
                order_val = float(np.log2(errors[idx - 1] / err_max))
                order_str = f"{order_val:.3f}"

            print(
                f"dt = {dt_test:7.5f} s | Galat Maks = {err_max:.4e} rad/s | "
                f"Galat L2 = {err_l2:.4e} rad/s | Orde p = {order_str}"
            )
            f.write(f"{dt_test:.6f} {err_max:.8e} {err_l2:.8e} {order_val:.4f}\n")

    print("\n" + "=" * 72)
    print(f"2. UJI KONSISTENSI USAHA-ENERGI (ACUAN m_u = 0.30 kg, tau_0 = {TAU0_BASE:.3f} N.m)")
    print("=" * 72)
    if hasattr(np, "trapezoid"):
        W_ext = float(np.trapezoid(baseline["tau_net"] * baseline["omega"], baseline["t"]))
    else:
        W_ext = float(np.trapz(baseline["tau_net"] * baseline["omega"], baseline["t"]))

    Delta_K = float(baseline["K_rot"][-1] - baseline["K_rot"][0])
    rel_err_pct = abs(W_ext - Delta_K) / Delta_K * 100.0
    print(f"Usaha luar total W_ext          : {W_ext:.4f} J")
    print(f"Perubahan EK rotasi Delta_K     : {Delta_K:.4f} J")
    print(f"Selisih energi relatif          : {rel_err_pct:.6f} %")


# ==============================================================================
# 5. EKSPOR DATA UNTUK VISUALISASI GNUPLOT
# ==============================================================================
def export_data():
    """Menjalankan simulasi acuan dan variasi parameter terkendali, lalu mengekspor berkas .dat."""
    omega_crit = np.sqrt(CONFIG["g"] / CONFIG["r_c"])
    rpm_crit = omega_crit * 60.0 / (2.0 * np.pi)

    print("=" * 72)
    print("0. PARAMETER TURUNAN DARI SUMBER")
    print("=" * 72)
    print(f"m_c (cucian basah) = {M_C:.3f} kg | I_tot(acuan) = {_I_tot(CONFIG['m_u_base']):.5f} kg.m^2")
    print(f"b_eff = {B_EFF_BASE:.6f} N.m.s/rad | tau_0 acuan = {TAU0_BASE:.4f} N.m")
    print(f"omega_krit = {omega_crit:.4f} rad/s ({rpm_crit:.2f} rpm) | tau0 variasi = "
          + ", ".join(f"{v:.3f}" for v in CONFIG['sweep_tau_0']) + " N.m\n")

    base = simulate_rk4(
        CONFIG["t_max"], CONFIG["dt"], CONFIG["tau_0_base"], B_EFF_BASE, CONFIG["m_u_base"]
    )
    run_verification(base)

    stride = max(1, int(round(0.02 / CONFIG["dt"])))

    with open("baseline_dynamics.dat", "w", encoding="utf-8") as f:
        f.write("# t[s] omega[rad/s] rpm F_u[N] K_rot[J] P_mech[W]\n")
        for i in range(0, len(base["t"]), stride):
            f.write(
                f"{base['t'][i]:.4f} {base['omega'][i]:.6f} {base['rpm'][i]:.4f} "
                f"{base['F_u'][i]:.4f} {base['K_rot'][i]:.4f} {base['P_mech'][i]:.4f}\n"
            )

    print("\n" + "=" * 72)
    print(f"3. EKSPERIMEN TERKENDALI 1: VARIASI MASSA TAK SEIMBANG (tau_0 = {TAU0_BASE:.3f} N.m)")
    print("=" * 72)
    sweep_mu_runs = []
    for mu in CONFIG["sweep_m_u"]:
        r = simulate_rk4(CONFIG["t_max"], CONFIG["dt"], CONFIG["tau_0_base"], B_EFF_BASE, mu)
        sweep_mu_runs.append(r)
        t_crit = r["t"][np.argmax(r["omega"] >= omega_crit)]
        t_95 = r["t"][np.argmax(r["omega"] >= 0.95 * OMEGA_TARGET)]
        print(
            f"m_u = {mu:.2f} kg | I_tot = {r['I_tot']:.5f} kg.m^2 | "
            f"t_crit ({rpm_crit:.2f} rpm) = {t_crit:.3f} s | t_95 = {t_95:.3f} s | "
            f"F_u(akhir) = {r['F_u'][-1]:.2f} N | rpm(akhir) = {r['rpm'][-1]:.1f}"
        )

    with open("sweep_unbalance_mass.dat", "w", encoding="utf-8") as f:
        f.write("# t[s] F_u_010[N] F_u_030[N] F_u_050[N] omega_010[rad/s] omega_030[rad/s] omega_050[rad/s]\n")
        for i in range(0, len(base["t"]), stride):
            f.write(
                f"{base['t'][i]:.4f} "
                f"{sweep_mu_runs[0]['F_u'][i]:.4f} {sweep_mu_runs[1]['F_u'][i]:.4f} {sweep_mu_runs[2]['F_u'][i]:.4f} "
                f"{sweep_mu_runs[0]['omega'][i]:.6f} {sweep_mu_runs[1]['omega'][i]:.6f} {sweep_mu_runs[2]['omega'][i]:.6f}\n"
            )

    print("\n" + "=" * 72)
    print("4. EKSPERIMEN TERKENDALI 2: VARIASI TORSI MOTOR UTK 800/1000/1200 rpm (m_u = 0.30 kg)")
    print("=" * 72)
    sweep_tau_runs = []
    for tau_val in CONFIG["sweep_tau_0"]:
        r = simulate_rk4(CONFIG["t_max"], CONFIG["dt"], tau_val, B_EFF_BASE, CONFIG["m_u_base"])
        sweep_tau_runs.append(r)
        t_crit = r["t"][np.argmax(r["omega"] >= omega_crit)]
        om_ss = tau_val / B_EFF_BASE
        t_95 = r["t"][np.argmax(r["omega"] >= 0.95 * om_ss)]
        print(
            f"tau_0 = {tau_val:6.3f} N.m | t_crit = {t_crit:.3f} s | t_95 = {t_95:.3f} s | "
            f"rpm(akhir) = {r['rpm'][-1]:6.1f} rpm | F_u(akhir) = {r['F_u'][-1]:7.2f} N | "
            f"P_max = {np.max(r['P_mech']):5.1f} W"
        )

    with open("sweep_motor_torque.dat", "w", encoding="utf-8") as f:
        f.write("# t[s] rpm_800 rpm_1000 rpm_1200 F_u_800[N] F_u_1000[N] F_u_1200[N]  (indeks = kecepatan target)\n")
        for i in range(0, len(base["t"]), stride):
            f.write(
                f"{base['t'][i]:.4f} "
                f"{sweep_tau_runs[0]['rpm'][i]:.4f} {sweep_tau_runs[1]['rpm'][i]:.4f} {sweep_tau_runs[2]['rpm'][i]:.4f} "
                f"{sweep_tau_runs[0]['F_u'][i]:.4f} {sweep_tau_runs[1]['F_u'][i]:.4f} {sweep_tau_runs[2]['F_u'][i]:.4f}\n"
            )

    print("\n[OK] Berkas diekspor: convergence_rk4.dat, baseline_dynamics.dat, sweep_unbalance_mass.dat, sweep_motor_torque.dat")


if __name__ == "__main__":
    export_data()
