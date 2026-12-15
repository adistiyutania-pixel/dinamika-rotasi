% =========================================================================
% VALIDASI INDEPENDEN HASIL SIMULASI PYTHON (RK4) MENGGUNAKAN MATLAB (ode45)
% -------------------------------------------------------------------------
% Urutan kerja proyek:
%   1) python washing_machine_sim.py   -> menghasilkan berkas .dat (RK4)
%   2) validasi_matlab                 -> skrip ini (cek data sebelum digambar)
%   3) gnuplot plot_figures.gp         -> membuat grafik dari data tervalidasi
%
% Skrip ini TIDAK memakai kode Python. Persamaan gerak diselesaikan ulang
% secara independen dengan ode45 (Runge-Kutta Dormand-Prince adaptif,
% toleransi sangat ketat), lalu dibandingkan dengan data .dat dari Python.
% Kompatibel dengan MATLAB (R2014b ke atas) dan GNU Octave 6+.
% =========================================================================
clear; clc;

% ---------------- Parameter (identik dengan CONFIG di Python) ------------
g      = 9.81;     % percepatan gravitasi [m/s^2]                  (Halliday dkk.)
I_d    = 0.19;     % inersia drum thd sumbu putar [kg.m^2]          (Nygards, Tabel 4)
r_u    = 0.252;    % jari-jari massa tak seimbang [m]               (Nygards, Bag. 5.2)
r_c    = 0.252;    % jari-jari lapisan cucian = dinding drum [m]
m_c    = 7.0*(1+0.53);  % cucian basah = kapasitas 7 kg x (1 + RMC 53%)  (LG F12B8QDA)
mu0    = 0.30;     % massa tak seimbang acuan [kg]                  (Nygards)
w_tgt  = 1000*2*pi/60;          % kecepatan target 1000 rpm [rad/s] (Nygards)
t_up   = 20;                    % 95% kecepatan target dicapai dalam 20 s (Nygards)
Itot   = @(mu) I_d + m_c*r_c^2 + mu*r_u^2;
b      = Itot(mu0) * log(20) / t_up;   % redaman efektif terkalibrasi [N.m.s/rad]
tau0   = b * w_tgt;                    % torsi motor acuan [N.m]
w_krit = sqrt(g / r_c);                % kecepatan kritis penempelan [rad/s]

% Persamaan gerak: y = [theta; omega]
rhs  = @(t, y, tau, mu) [y(2); (tau - b*y(2) - mu*g*r_u*cos(y(1))) / Itot(mu)];
opts = odeset('RelTol', 1e-11, 'AbsTol', 1e-11);
tol_lulus = 1e-6;               % batas selisih relatif agar dinyatakan LULUS

% ---------------- Fungsi bantu (anonim, agar jalan di MATLAB & Octave) ---
% Pembaca .dat: baris berawalan '#' diabaikan (fid dibuka-tutup per berkas)
bacafid = @(fid, ncol) cell2mat(textscan(fid, repmat('%f', 1, ncol), 'CommentStyle', '#'));
% Grid rapat dt = 0,002 s (sama dengan Python) untuk menghitung t_krit dan t95
tg = (0:0.002:40)';
label = {'GAGAL', 'LULUS'};

fprintf('=====================================================================\n');
fprintf(' VALIDASI MATLAB (ode45) TERHADAP DATA PYTHON (RK4, dt = 0,002 s)\n');
fprintf('=====================================================================\n');

semua_lulus = true;
fid_out = fopen('validasi_matlab.dat', 'w');
fprintf(fid_out, '# kasus  maks_selisih_relatif_omega  F_u_40s_python[N]  F_u_40s_matlab[N]  t_krit_matlab[s]  t95_matlab[s]  status\n');

% ---------------- 1) Kondisi acuan ---------------------------------------
fid = fopen('baseline_dynamics.dat', 'r');
if fid < 0, error('Berkas baseline_dynamics.dat tidak ada. Jalankan dulu: python washing_machine_sim.py'); end
D = bacafid(fid, 6); fclose(fid);   % t omega rpm F_u K_rot P_mech
t = D(:,1);
[~, Y] = ode45(@(tt,yy) rhs(tt, yy, tau0, mu0), t, [0; 0], opts);
w_ml = Y(:,2);
Fu_ml = mu0 * r_u * w_ml.^2;
rel = max(abs(D(:,2) - w_ml)) / max(abs(w_ml));
[~, Yg] = ode45(@(tt,yy) rhs(tt, yy, tau0, mu0), tg, [0; 0], opts);
tk  = tg(find(Yg(:,2) >= w_krit, 1, 'first'));
t95 = tg(find(Yg(:,2) >= 0.95*tau0/b, 1, 'first'));
status = rel < tol_lulus;  semua_lulus = semua_lulus && status;
fprintf('Acuan (m_u=0,30 kg; n=1000 rpm): selisih relatif maks omega = %.3e  -> %s\n', rel, label{status+1});
fprintf('   F_u(40 s): Python = %.2f N | MATLAB = %.2f N | t_krit = %.3f s | t95 = %.3f s\n', D(end,4), Fu_ml(end), tk, t95);
fprintf(fid_out, 'acuan       %.4e  %.4f  %.4f  %.4f  %.4f  %s\n', rel, D(end,4), Fu_ml(end), tk, t95, label{status+1});

% Simpan residu kondisi acuan untuk dokumentasi (bisa digambar Gnuplot)
fid_r = fopen('validasi_matlab_residu.dat', 'w');
fprintf(fid_r, '# t[s] omega_python[rad/s] omega_matlab[rad/s] selisih[rad/s]\n');
fprintf(fid_r, '%.4f %.8f %.8f %.4e\n', [t, D(:,2), w_ml, D(:,2) - w_ml]');
fclose(fid_r);

% ---------------- 2) Variasi massa tak seimbang m_u -----------------------
fid = fopen('sweep_unbalance_mass.dat', 'r');
if fid < 0, error('Berkas sweep_unbalance_mass.dat tidak ada. Jalankan dulu: python washing_machine_sim.py'); end
S1 = bacafid(fid, 7); fclose(fid); % t Fu010 Fu030 Fu050 w010 w030 w050
mus = [0.10 0.30 0.50];
fprintf('\nVariasi 1: massa tak seimbang m_u (tau0 = %.3f N.m)\n', tau0);
for k = 1:3
    [~, Y] = ode45(@(tt,yy) rhs(tt, yy, tau0, mus(k)), S1(:,1), [0; 0], opts);
    w_ml = Y(:,2);  Fu_ml = mus(k) * r_u * w_ml.^2;
    rel = max(abs(S1(:,4+k) - w_ml)) / max(abs(w_ml));
    [~, Yg] = ode45(@(tt,yy) rhs(tt, yy, tau0, mus(k)), tg, [0; 0], opts);
    tk  = tg(find(Yg(:,2) >= w_krit, 1, 'first'));
    t95 = tg(find(Yg(:,2) >= 0.95*tau0/b, 1, 'first'));
    status = rel < tol_lulus;  semua_lulus = semua_lulus && status;
    fprintf('   m_u = %.2f kg: selisih relatif = %.3e | F_u(40s) Py = %8.2f N, ML = %8.2f N | t_krit = %.3f s | t95 = %.3f s -> %s\n', ...
            mus(k), rel, S1(end,1+k), Fu_ml(end), tk, t95, label{status+1});
    fprintf(fid_out, 'mu_%.2f     %.4e  %.4f  %.4f  %.4f  %.4f  %s\n', mus(k), rel, S1(end,1+k), Fu_ml(end), tk, t95, label{status+1});
end

% ---------------- 3) Variasi torsi motor tau0 -----------------------------
fid = fopen('sweep_motor_torque.dat', 'r');
if fid < 0, error('Berkas sweep_motor_torque.dat tidak ada. Jalankan dulu: python washing_machine_sim.py'); end
S2 = bacafid(fid, 7); fclose(fid);   % t rpm800 rpm1000 rpm1200 Fu800 Fu1000 Fu1200
taus = b * [800 1000 1200] * 2*pi/60;   % torsi untuk target 800/1000/1200 rpm
fprintf('\nVariasi 2: torsi motor untuk 800/1000/1200 rpm (m_u = 0,30 kg)\n');
for k = 1:3
    [~, Y] = ode45(@(tt,yy) rhs(tt, yy, taus(k), mu0), S2(:,1), [0; 0], opts);
    rpm_ml = Y(:,2) * 60 / (2*pi);  Fu_ml = mu0 * r_u * Y(:,2).^2;
    rel = max(abs(S2(:,1+k) - rpm_ml)) / max(abs(rpm_ml));
    [~, Yg] = ode45(@(tt,yy) rhs(tt, yy, taus(k), mu0), tg, [0; 0], opts);
    tk  = tg(find(Yg(:,2) >= w_krit, 1, 'first'));
    t95 = tg(find(Yg(:,2) >= 0.95*taus(k)/b, 1, 'first'));
    status = rel < tol_lulus;  semua_lulus = semua_lulus && status;
    fprintf('   tau0 = %6.3f N.m: selisih relatif = %.3e | n(40s) Py = %7.1f, ML = %7.1f rpm | F_u(40s) ML = %8.2f N | t_krit = %.3f s | t95 = %.3f s -> %s\n', ...
            taus(k), rel, S2(end,1+k), rpm_ml(end), Fu_ml(end), tk, t95, label{status+1});
    fprintf(fid_out, 'tau_%6.3f  %.4e  %.4f  %.4f  %.4f  %.4f  %s\n', taus(k), rel, S2(end,4+k), Fu_ml(end), tk, t95, label{status+1});
end

% ---------------- 4) Cek analitik m_u = 0 ---------------------------------
tt = (0:0.02:40)';
[~, Y] = ode45(@(t_,y_) rhs(t_, y_, tau0, 0), tt, [0; 0], opts);
w_eksak = (tau0/b) * (1 - exp(-(b/Itot(0))*tt));
err_an = max(abs(Y(:,2) - w_eksak));
fprintf('\nCek analitik (m_u = 0): galat maks ode45 vs solusi eksak = %.3e rad/s\n', err_an);

fclose(fid_out);
fprintf('\n=====================================================================\n');
if semua_lulus
    fprintf(' HASIL: SEMUA DATA PYTHON LULUS VALIDASI (selisih relatif < %.0e)\n', tol_lulus);
    fprintf(' Data aman untuk digambar: jalankan  gnuplot plot_figures.gp\n');
else
    fprintf(' HASIL: ADA DATA YANG TIDAK LULUS VALIDASI - periksa ulang simulasi Python\n');
end
fprintf('=====================================================================\n');
fprintf('[OK] Berkas diekspor: validasi_matlab.dat, validasi_matlab_residu.dat\n');

