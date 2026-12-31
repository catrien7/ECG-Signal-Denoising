% Part I: ECG Signal Denoising - FIR Filter Design (Hamming Window)

function [h_hp,h_notch,h_lp]=FIR_hamming()
% clear; clc; close all;

Fs = 360; % Sampling frequency (Hz)

% Filter specifications (even order, Type I linear-phase FIR)

N_hp = 600;
fc_hp = 0.5;
N_notch = 300;
fc1_notch = 48.0;
fc2_notch = 52.0;

N_lp = 120;
fc_lp = 100.0;

% Compute FIR coefficients
h_hp    = design_fir_hpf(N_hp, fc_hp, Fs);
h_notch = design_fir_bsf(N_notch, fc1_notch, fc2_notch, Fs);
h_lp    = design_fir_lpf(N_lp, fc_lp, Fs);

save('fir_filter_coefficients.mat', 'Fs', 'h_hp', 'h_notch', 'h_lp', ...
     'N_hp', 'N_notch', 'N_lp');

disp('=== FIR Filter Coefficients (Center Taps) ===');
print_center_taps('High-Pass FIR (N=600, fc=0.5 Hz)', h_hp);
print_center_taps('Notch FIR (N=300, 48-52 Hz)', h_notch);
print_center_taps('Low-Pass FIR (N=120, fc=100 Hz)', h_lp);

% Plot filter responses
analyze_and_plot(h_hp, Fs, 'FIR High-Pass Filter (fc = 0.5 Hz, N = 600)', [0 10]);
analyze_and_plot(h_notch, Fs, 'FIR 50 Hz Notch Filter (48-52 Hz, N = 300)', [0 Fs/2]);
analyze_and_plot(h_lp, Fs, 'FIR Low-Pass Filter (fc = 100 Hz, N = 120)', [0 Fs/2]);

% Specification verification
[f_hp, H_hp]       = compute_freq_response(h_hp, Fs, 4096);
[f_notch, H_notch] = compute_freq_response(h_notch, Fs, 4096);
[f_lp, H_lp]       = compute_freq_response(h_lp, Fs, 4096);

mag_hp    = 20 * log10(max(abs(H_hp), 1e-12));
mag_notch = 20 * log10(max(abs(H_notch), 1e-12));
mag_lp    = 20 * log10(max(abs(H_lp), 1e-12));

fprintf('\n=== Specification Compliance Summary ===\n');
fprintf('HPF (N=%d):   DC Atten = %.2f dB | PB Ripple (>=2 Hz) = %.4f dB | Latency = %.3f s\n', ...
    N_hp, -mag_hp(1), max(abs(mag_hp(f_hp >= 2))), N_hp / (2 * Fs));

[~, idx50] = min(abs(f_notch - 50));
pb_notch = (f_notch <= 45) | (f_notch >= 55);
fprintf('Notch (N=%d): 50 Hz Atten = %.2f dB | PB Ripple = %.4f dB | Latency = %.3f s\n', ...
    N_notch, -mag_notch(idx50), max(abs(mag_notch(pb_notch))), N_notch / (2 * Fs));

fprintf('LPF (N=%d):   SB Atten (>=106 Hz) = %.2f dB | PB Ripple (<=94 Hz) = %.4f dB | Latency = %.3f s\n', ...
    N_lp, -max(mag_lp(f_lp >= 106)), max(abs(mag_lp(f_lp <= 94))), N_lp / (2 * Fs));

function w = hamming_win(N)
    n = 0:N;
    w = 0.54 - 0.46 * cos(2 * pi * n / N);
end

function hd = ideal_lpf(N, fc, Fs)
    M = N / 2;
    n = 0:N;
    wc = 2 * pi * fc / Fs;
    hd = zeros(1, N + 1);
    for i = 1:(N + 1)
        k = n(i) - M;
        if k == 0
            hd(i) = wc / pi;
        else
            hd(i) = sin(wc * k) / (pi * k);
        end
    end
end

function h = design_fir_lpf(N, fc, Fs)
    hd = ideal_lpf(N, fc, Fs);
    h = hd .* hamming_win(N);
end

function h = design_fir_hpf(N, fc, Fs)
    M = N / 2;
    hd = -ideal_lpf(N, fc, Fs);
    hd(M + 1) = hd(M + 1) + 1;
    h = hd .* hamming_win(N);
end

function h = design_fir_bsf(N, fc1, fc2, Fs)
    M = N / 2;
    hd = -(ideal_lpf(N, fc2, Fs) - ideal_lpf(N, fc1, Fs));
    hd(M + 1) = hd(M + 1) + 1;
    h = hd .* hamming_win(N);
end

function [f, H] = compute_freq_response(h, Fs, n_pts)
    f = linspace(0, Fs / 2, n_pts);
    omega = 2 * pi * f / Fs;
    n = 0:(length(h) - 1);
    H = zeros(1, n_pts);
    for i = 1:n_pts
        H(i) = sum(h .* exp(-1j * omega(i) * n));
    end
end

function s = compute_step_response(h)
    s = zeros(size(h));
    s(1) = h(1);
    for i = 2:length(h)
        s(i) = s(i - 1) + h(i);
    end
end

function print_center_taps(name, h)
    M = (length(h) - 1) / 2;
    fprintf('%s: length = %d\n', name, length(h));
    fprintf('  h[M-2..M+2] = [%.6f, %.6f, %.6f, %.6f, %.6f]\n', ...
        h(M-1), h(M), h(M+1), h(M+2), h(M+3));
end

function analyze_and_plot(h, Fs, title_str, f_xlim)
    N = length(h) - 1;
    n = 0:N;
    [f, H] = compute_freq_response(h, Fs, 2048);
    mag_db = 20 * log10(max(abs(H), 1e-12));
    phase_rad = unwrap(angle(H));
    s = compute_step_response(h);
    z = roots(h);

    figure('Name', title_str, 'Color', 'w', 'Position', [100 100 1050 680]);
    sgtitle(title_str, 'FontWeight', 'bold');

    subplot(2, 3, 1);
    plot(f, mag_db, 'LineWidth', 1.2);
    grid on; xlim(f_xlim); ylim([-90 5]);
    xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    title('Magnitude Response');

    subplot(2, 3, 2);
    plot(f, phase_rad, 'LineWidth', 1.2);
    grid on; xlim(f_xlim);
    xlabel('Frequency (Hz)'); ylabel('Phase (rad)');
    title('Phase Response');

    subplot(2, 3, 3);
    theta = linspace(0, 2 * pi, 300);
    plot(cos(theta), sin(theta), '--k', 'LineWidth', 0.8); hold on;
    plot(real(z), imag(z), 'o', 'MarkerSize', 4);
    plot(0, 0, 'x', 'MarkerSize', 9, 'LineWidth', 1.5);
    axis equal; grid on; xlim([-1.5 1.5]); ylim([-1.5 1.5]);
    xlabel('Real Part'); ylabel('Imaginary Part');
    title(sprintf('Pole-Zero (%d poles at z=0)', N));

    subplot(2, 3, 4);
    stem(n, h, 'Marker', 'none', 'LineWidth', 1.0);
    grid on; xlim([0 N]);
    xlabel('Sample index n'); ylabel('h[n]');
    title('Impulse Response');

    subplot(2, 3, 5);
    plot(n, s, 'LineWidth', 1.2);
    grid on; xlim([0 N]);
    xlabel('Sample index n'); ylabel('s[n]');
    title('Step Response');
end
end