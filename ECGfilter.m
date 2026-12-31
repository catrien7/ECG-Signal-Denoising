% Part I: ECG Signal Denoising - Main Script (MIT-BIH Arrhythmia Database)

clear; clc; close all;

Fs = 360;                 % MIT-BIH sampling frequency (Hz)
duration_sec = 15;        % Segment length to process (seconds)
num_samples = Fs * duration_sec;
add_test_noise = true;    % Set false to filter the raw MIT-BIH signal directly

%Load ECG Data (MIT-BIH Record 100)
% Place 100.dat (or 100m.mat / 100.csv) from PhysioNet in the same folder.
ecg_raw = load_mitbih_ecg('100', num_samples);
t = (0:(length(ecg_raw) - 1)) / Fs;

if add_test_noise
    rng(42);
    baseline_wander = 0.35 * sin(2 * pi * 0.25 * t);
    powerline_50hz  = 0.20 * sin(2 * pi * 50 * t);
    emg_noise       = 0.08 * randn(size(t)) .* (0.5 + 0.5 * sin(2 * pi * 0.6 * t));
    ecg_noisy = ecg_raw + baseline_wander + powerline_50hz + emg_noise;
else
    ecg_noisy = ecg_raw;
end

% Filter Design Specifications 
fc_hp     = 0.5;          % High-pass cutoff (Baseline wander removal)
fc1_notch = 48.0;         % Notch lower cutoff (50 Hz power-line removal)
fc2_notch = 52.0;         % Notch upper cutoff
fc_lp     = 100.0;        % Low-pass cutoff (EMG muscle noise reduction)

%Method 1: FIR Filter Bank (Hamming Window)
N_hp = 600;
N_notch = 300;
N_lp = 120;
a_fir = 1;
[b_hp_fir,b_notch_fir,b_lp_fir]=FIR_hamming();

% Apply FIR filters in cascade: HPF -> Notch -> LPF
y_fir = apply_filter(b_hp_fir, a_fir, ecg_noisy);
y_fir = apply_filter(b_notch_fir, a_fir, y_fir);
y_fir = apply_filter(b_lp_fir, a_fir, y_fir);

% Group delay compensation for linear-phase FIR cascade
fir_delay = (N_hp + N_notch + N_lp) / 2;
evaluate_ecg_output(ecg_raw, ecg_noisy, y_fir, Fs, fir_delay, 'FIR (Hamming Window)');

%  Method 2: IIR Butterworth (Plug-in Slot)
 [b_hp_bw,a_hp_bw,n_hp]=Butterworth_highpass();
 [b_notch_bw, a_notch_bw,n_bp]=Butterworth_Notch();
 [b_lp_bw, a_lp_bw,n_lp]=Butterworth_Lowpass();
 
y_bw = filtfilt(b_hp_bw, a_hp_bw, ecg_noisy);
y_bw = filtfilt(b_notch_bw, a_notch_bw, y_bw);
y_bw = filtfilt(b_lp_bw, a_lp_bw, y_bw);

 butter_delay=0;
 
 evaluate_ecg_output(ecg_raw, ecg_noisy, y_bw, Fs,butter_delay, 'IIR Butterworth');

% Method 3: IIR Chebyshev (Plug-in Slot)
% To integrate Chebyshev filters, compute [b_hp_ch, a_hp_ch], [b_notch_ch, a_notch_ch],
% [b_lp_ch, a_lp_ch], then filter and evaluate using the same shared functions:
%
 y_ch = chebyshevNotchFilter(ecg_noisy);
 y_ch = chebyshevHighPassFilter(y_ch);
 y_ch = chebyshevLowPassFilter(y_ch);
 
 evaluate_ecg_output(ecg_raw, ecg_noisy, y_ch, Fs, 0, 'IIR Chebyshev');


function ecg = load_mitbih_ecg(record_name, num_samples)
    dat_file = [record_name '.dat'];
    mat_file = [record_name 'm.mat'];
    csv_file = [record_name '.csv'];

    if exist(dat_file, 'file')
        % Decode PhysioNet MIT-BIH Format 212 (12-bit packed, 2 channels in 3 bytes)
        fid = fopen(dat_file, 'rb');
        raw = fread(fid, [3, num_samples], 'uint8');
        fclose(fid);
        b0 = double(raw(1, :));
        b1 = double(raw(2, :));
        s1 = b0 + mod(b1, 16) * 256;
        s1(s1 >= 2048) = s1(s1 >= 2048) - 4096;
        ecg = (s1 - 1024) / 200; % Lead MLII in mV (baseline=1024, gain=200 ADU/mV)
    elseif exist(mat_file, 'file')
        data = load(mat_file);
        ecg = (double(data.val(1, 1:min(num_samples, size(data.val, 2)))) - 1024) / 200;
    elseif exist(csv_file, 'file')
        tbl = readmatrix(csv_file);
        ecg = double(tbl(1:min(num_samples, size(tbl, 1)), 2))';
        if max(abs(ecg)) > 50
            ecg = (ecg - 1024) / 200;
        end
    else
        error('ECG file not found. Download %s from PhysioNet MIT-BIH and place it in this folder.', dat_file);
    end
end


function y = apply_filter(b, a, x)
    b = b(:)' / a(1);
    a = a(:)' / a(1);
    x = x(:)';
    N = length(x);
    Nb = length(b);
    Na = length(a);
    y = zeros(1, N);
    for n = 1:N
        k_max = min(n, Nb);
        acc = sum(b(1:k_max) .* x(n:-1:(n - k_max + 1)));
        if Na > 1
            m_max = min(n - 1, Na - 1);
            if m_max >= 1
                acc = acc - sum(a(2:(m_max + 1)) .* y((n - 1):-1:(n - m_max)));
            end
        end
        y(n) = acc;
    end
end




function evaluate_ecg_output(ecg_ref, ecg_noisy, ecg_filt, Fs, delay_samples, label_str)
    % Align signals after filter delay and trim startup transient
    d = round(delay_samples);
    if d > 0 && d < length(ecg_filt)
        y_aligned = ecg_filt((d + 1):end);
        x_aligned = ecg_noisy(1:length(y_aligned));
        r_aligned = ecg_ref(1:length(y_aligned));
    else
        y_aligned = ecg_filt;
        x_aligned = ecg_noisy;
        r_aligned = ecg_ref;
    end

    skip = min(Fs, floor(length(y_aligned) / 5));
    idx = (skip + 1):length(y_aligned);
    t = (0:(length(idx) - 1)) / Fs;

    r_eval = r_aligned(idx);
    x_eval = x_aligned(idx);
    y_eval = y_aligned(idx);

    % Remove DC offset from reference for fair SNR comparison
    r_zero = r_eval - mean(r_eval);
    x_zero = x_eval - mean(x_eval);
    y_zero = y_eval - mean(y_eval);

    snr_in  = 10 * log10(sum(r_zero.^2) / max(sum((x_zero - r_zero).^2), 1e-12));
    snr_out = 10 * log10(sum(r_zero.^2) / max(sum((y_zero - r_zero).^2), 1e-12));
    fprintf('\n=== %s Evaluation ===\n', label_str);
    fprintf('Input SNR:       %.2f dB\n', snr_in);
    fprintf('Output SNR:      %.2f dB\n', snr_out);
    fprintf('SNR Improvement: %+.2f dB\n', snr_out - snr_in);

    % 1. Time-Domain Comparison (first 5 seconds after transient)
     n_show = min(5 * Fs, length(t));

     figure('Name', [label_str ' - ECG Validation'], ...
     'Color', 'w', 'Position', [120 80 1100 720]);

     sgtitle(['ECG Denoising Validation - ' label_str], ...
      'FontWeight', 'bold');

       subplot(3, 2, [1 2]);

    plot(t(1:n_show), x_eval(1:n_show), ...
    'Color', [0.75 0.75 0.75], 'LineWidth', 0.9);
   hold on;

    plot(t(1:n_show), r_eval(1:n_show), ...
    'k', 'LineWidth', 1.2);

    plot(t(1:n_show), y_eval(1:n_show), ...
    'b', 'LineWidth', 1.2);

   grid on;
   xlabel('Time (s)');
   ylabel('Amplitude (mV)');

   title(sprintf('Time-Domain Comparison (SNR Improvement: %+.2f dB)', ...
    snr_out - snr_in));

    legend('Noisy ECG', 'Reference ECG', 'Filtered ECG', ...
    'Location', 'northeast');
    
    % 2. Power Spectral Density (Welch Method)

    [f_psd, psd_in] = compute_welch_psd(x_eval, Fs, 512, 256, 1024);

    [~, psd_ref] = compute_welch_psd(r_eval, Fs, 512, 256, 1024);

    [~, psd_out] = compute_welch_psd(y_eval, Fs, 512, 256, 1024);

    subplot(3, 2, [3 4]);

    plot(f_psd, psd_in, ...
    'Color', [0.7 0.2 0.2], 'LineWidth', 1.0);
   hold on;

   plot(f_psd, psd_ref, 'k', 'LineWidth', 1.2);

   plot(f_psd, psd_out, 'b', 'LineWidth', 1.2);

  grid on;
  xlim([0 Fs/2]);
  xlabel('Frequency (Hz)');
  ylabel('PSD (dB/Hz)');
  title('Power Spectral Density (Welch Method)');

  legend('Before Filtering', 'Reference ECG', 'After Filtering', ...
    'Location', 'northeast');

    % 3. Spectrogram (STFT) Before & After
    [t_s1, f_s1, S_in]  = compute_stft(x_eval, Fs, 128, 96, 256);
    [t_s2, f_s2, S_out] = compute_stft(y_eval, Fs, 128, 96, 256);

    subplot(3, 2, 5);
    imagesc(t_s1, f_s1, S_in); axis xy; colorbar;
    xlabel('Time (s)'); ylabel('Frequency (Hz)');
    title('Spectrogram (Before Filtering)');

    subplot(3, 2, 6);
    imagesc(t_s2, f_s2, S_out); axis xy; colorbar;
    xlabel('Time (s)'); ylabel('Frequency (Hz)');
    title('Spectrogram (After Filtering)');
end

function w = hamming_win(N)
    n = 0:N;
    w = 0.54 - 0.46 * cos(2 * pi * n / N);
end

function [f, Pxx_db] = compute_welch_psd(x, Fs, win_len, overlap, nfft)
    w = hamming_win(win_len - 1);
    step = win_len - overlap;
    num_seg = floor((length(x) - overlap) / step);
    U = sum(w.^2);
    n_half = nfft / 2 + 1;
    P_acc = zeros(1, n_half);
    for s = 0:(num_seg - 1)
        seg = x((s * step + 1):(s * step + win_len));
        X = fft(seg .* w, nfft);
        P_seg = (abs(X(1:n_half)).^2) / (Fs * U);
        P_seg(2:(end - 1)) = 2 * P_seg(2:(end - 1));
        P_acc = P_acc + P_seg;
    end
    Pxx = P_acc / max(num_seg, 1);
    Pxx_db = 10 * log10(max(Pxx, 1e-12));
    f = linspace(0, Fs / 2, n_half);
end

function [t_stft, f_stft, S_db] = compute_stft(x, Fs, win_len, overlap, nfft)
    w = hamming_win(win_len - 1);
    step = win_len - overlap;
    num_seg = floor((length(x) - overlap) / step);
    n_half = nfft / 2 + 1;
    S_db = zeros(n_half, num_seg);
    t_stft = zeros(1, num_seg);
    for s = 0:(num_seg - 1)
        idx_start = s * step + 1;
        seg = x(idx_start:(idx_start + win_len - 1));
        X = fft(seg .* w, nfft);
        S_db(:, s + 1) = 20 * log10(max(abs(X(1:n_half)), 1e-12));
        t_stft(s + 1) = (idx_start - 1 + win_len / 2) / Fs;
    end
    f_stft = linspace(0, Fs / 2, n_half);
end











