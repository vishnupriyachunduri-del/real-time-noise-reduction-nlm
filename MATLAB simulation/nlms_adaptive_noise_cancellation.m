% ==========================================================================
%  Real-Time Adaptive Noise Reduction Using NLMS Algorithm
%  Version 2.0 — Enhanced & Benchmarked
%
%  Author   : Vishnupriya
%  Institute: Mahatma Gandhi Institute of Technology (MGIT), Hyderabad
%  Branch   : Electronics & Communication Engineering, 3rd Year
%
%  Description:
%    Implements a Normalized Least Mean Squares (NLMS) adaptive filter for
%    real-time noise cancellation. Compares NLMS against standard LMS and
%    RLS. Generates diagnostic plots, SNR curves, convergence analysis,
%    and exports a clean CSV report of performance metrics.
%
%  Usage:
%    Run in MATLAB R2020a+ or GNU Octave 6+.
%    Set mode = 'simulated' (default) or mode = 'files' with your WAVs.
% ==========================================================================

clear; close all; clc;

fprintf('==========================================================\n');
fprintf(' Real-Time Adaptive Noise Reduction — NLMS v2.0\n');
fprintf('==========================================================\n\n');

% -------------------------------------------------------------------------
% USER SETTINGS
% -------------------------------------------------------------------------
mode          = 'simulated';      % 'simulated' | 'files'
fs            = 16000;            % Sampling rate (Hz)
duration_sec  = 5;                % Duration (seconds)
L             = 64;               % Filter length (taps)
mu_nlms       = 0.5;              % NLMS step-size  (0 < mu < 2)
mu_lms        = 0.01;             % LMS step-size   (must be small)
lambda_rls    = 0.99;             % RLS forgetting factor
delta_rls     = 0.1;              % RLS initialisation constant
eps           = 1e-8;             % Regularization (NLMS)
block_size    = 256;              % Block size for near-real-time sim
save_output   = true;             % Save cleaned WAV
save_metrics  = true;             % Save metrics to CSV
primary_wav   = 'primary.wav';
reference_wav = 'reference.wav';

% -------------------------------------------------------------------------
% SIGNAL GENERATION / LOADING
% -------------------------------------------------------------------------
if strcmp(mode, 'simulated')
    t = (0 : 1/fs : duration_sec - 1/fs)';
    N = length(t);

    % Desired speech-like signal (AM-modulated sinusoids)
    s = 0.6*sin(2*pi*220*t) .* (0.5 + 0.5*sin(2*pi*1.2*t)) ...
      + 0.3*sin(2*pi*440*t) .* (0.5 + 0.5*sin(2*pi*0.8*t));
    s = s + 0.03*randn(N,1);

    % Correlated noise (AR coloured — simulates machine hum)
    wn  = randn(N,1);
    a   = [1, -0.95];
    v   = filter(1, a, wn);
    v   = v / (std(v) + eps) * 0.8;   % normalise noise power

    % Reference mic: filtered + delayed version of noise
    ref = filter([0.8, -0.3, 0.1], 1, v);

    d   = s + v;    % primary mic = speech + noise
    x   = ref;      % reference mic ≈ correlated noise
    has_clean = true;

    fprintf('[INFO] Mode        : Simulated\n');
    fprintf('[INFO] Duration    : %.1f s  |  Samples: %d\n', duration_sec, N);

else
    % File mode
    if ~exist(primary_wav,'file') || ~exist(reference_wav,'file')
        error('WAV files not found. Check filenames or switch to simulated mode.');
    end
    [d, fs1] = audioread(primary_wav);
    [x, fs2] = audioread(reference_wav);
    if size(d,2)>1, d = mean(d,2); end
    if size(x,2)>1, x = mean(x,2); end
    if fs1 ~= fs2,  error('Sampling rates must match.'); end
    fs = fs1;
    N  = min(length(d), length(x));
    d  = d(1:N);  x = x(1:N);
    has_clean = false;
    fprintf('[INFO] Mode        : File-based  |  Samples: %d\n', N);
end

% -------------------------------------------------------------------------
% HELPER — Build tap-delay vector
% -------------------------------------------------------------------------
make_xn = @(sig, n, Ltaps) arrayfun(@(k) ...
    (k>=1 && k<=length(sig)) * sig(k), n:-1:(n-Ltaps+1))';

% -------------------------------------------------------------------------
% ALGORITHM 1 — NLMS
% -------------------------------------------------------------------------
fprintf('\n[RUNNING] NLMS filter...\n');
w_nlms     = zeros(L,1);
clean_nlms = zeros(N,1);
y_nlms     = zeros(N,1);
num_blocks = ceil(N/block_size);
coeff_hist = zeros(L, num_blocks);
blk        = 0;

for b = 1:num_blocks
    s_idx = (b-1)*block_size + 1;
    e_idx = min(b*block_size, N);
    blk   = blk + 1;
    for n = s_idx:e_idx
        xn         = make_xn(x, n, L);
        y_nlms(n)  = w_nlms' * xn;
        e          = d(n) - y_nlms(n);
        clean_nlms(n) = e;
        denom      = (xn'*xn) + eps;
        w_nlms     = w_nlms + (mu_nlms/denom) * xn * e;
    end
    coeff_hist(:,blk) = w_nlms;
end

% -------------------------------------------------------------------------
% ALGORITHM 2 — Standard LMS (for comparison)
% -------------------------------------------------------------------------
fprintf('[RUNNING] Standard LMS filter...\n');
w_lms     = zeros(L,1);
clean_lms = zeros(N,1);

for n = 1:N
    xn          = make_xn(x, n, L);
    y_lms       = w_lms' * xn;
    e           = d(n) - y_lms;
    clean_lms(n)= e;
    w_lms       = w_lms + mu_lms * xn * e;
end

% -------------------------------------------------------------------------
% ALGORITHM 3 — RLS (for comparison)
% -------------------------------------------------------------------------
fprintf('[RUNNING] RLS filter...\n');
w_rls     = zeros(L,1);
P_rls     = (1/delta_rls) * eye(L);
clean_rls = zeros(N,1);

for n = 1:N
    xn          = make_xn(x, n, L);
    pi_vec      = P_rls * xn;
    kappa       = pi_vec / (lambda_rls + xn'*pi_vec);
    y_hat       = w_rls' * xn;
    e           = d(n) - y_hat;
    clean_rls(n)= e;
    w_rls       = w_rls + kappa * e;
    P_rls       = (P_rls - kappa*pi_vec') / lambda_rls;
end

% -------------------------------------------------------------------------
% SNR METRICS
% -------------------------------------------------------------------------
window_ms = 20;   % ms window for short-time SNR
win_samp  = round(window_ms*1e-3*fs);

if has_clean
    sig_pow = sum(s.^2);

    snr_before   = 10*log10(sig_pow / (sum((d-s).^2) + eps));
    snr_nlms     = 10*log10(sig_pow / (sum((clean_nlms-s).^2) + eps));
    snr_lms      = 10*log10(sig_pow / (sum((clean_lms -s).^2) + eps));
    snr_rls      = 10*log10(sig_pow / (sum((clean_rls -s).^2) + eps));

    snr_improve_nlms = snr_nlms - snr_before;
    snr_improve_lms  = snr_lms  - snr_before;
    snr_improve_rls  = snr_rls  - snr_before;

    fprintf('\n----------------------------------------------------------\n');
    fprintf(' PERFORMANCE SUMMARY\n');
    fprintf('----------------------------------------------------------\n');
    fprintf(' Metric                NLMS       LMS        RLS\n');
    fprintf('----------------------------------------------------------\n');
    fprintf(' SNR Before (dB)     %7.2f    %7.2f    %7.2f\n', snr_before, snr_before, snr_before);
    fprintf(' SNR After  (dB)     %7.2f    %7.2f    %7.2f\n', snr_nlms, snr_lms, snr_rls);
    fprintf(' SNR Improvement     %7.2f    %7.2f    %7.2f\n', snr_improve_nlms, snr_improve_lms, snr_improve_rls);
    fprintf('----------------------------------------------------------\n\n');
end

% MSE per sample
mse_nlms = movmean((clean_nlms - has_clean*s).^2, win_samp);
mse_lms  = movmean((clean_lms  - has_clean*s).^2, win_samp);
mse_rls  = movmean((clean_rls  - has_clean*s).^2, win_samp);

% -------------------------------------------------------------------------
% SAVE OUTPUTS
% -------------------------------------------------------------------------
if save_output
    nlms_out = clean_nlms / (max(abs(clean_nlms)) + eps);
    audiowrite('cleaned_nlms.wav', nlms_out, fs);
    audiowrite('cleaned_lms.wav',  clean_lms / (max(abs(clean_lms))+eps), fs);
    audiowrite('cleaned_rls.wav',  clean_rls / (max(abs(clean_rls))+eps), fs);
    fprintf('[SAVED] cleaned_nlms.wav, cleaned_lms.wav, cleaned_rls.wav\n');
end

if save_metrics && has_clean
    fid = fopen('nlms_metrics_report.csv','w');
    fprintf(fid,'Metric,NLMS,LMS,RLS\n');
    fprintf(fid,'SNR Before (dB),%.4f,%.4f,%.4f\n', snr_before, snr_before, snr_before);
    fprintf(fid,'SNR After (dB),%.4f,%.4f,%.4f\n',  snr_nlms, snr_lms, snr_rls);
    fprintf(fid,'SNR Improvement (dB),%.4f,%.4f,%.4f\n', snr_improve_nlms, snr_improve_lms, snr_improve_rls);
    fprintf(fid,'Filter Length (taps),%d,%d,%d\n', L, L, L);
    fprintf(fid,'Step Size / Lambda,%.4f,%.6f,%.4f\n', mu_nlms, mu_lms, lambda_rls);
    fclose(fid);
    fprintf('[SAVED] nlms_metrics_report.csv\n');
end

% -------------------------------------------------------------------------
% FIGURE 1 — Signal Overview
% -------------------------------------------------------------------------
time = (0:N-1)/fs;

fig1 = figure('Name','Figure 1 — Signal Overview','NumberTitle','off', ...
    'Position',[50 50 1100 700]);

subplot(4,1,1);
plot(time, d, 'b', 'LineWidth', 0.6);
title('Primary Microphone Signal (Speech + Noise)', 'FontWeight','bold');
ylabel('Amplitude'); grid on; xlim([0 duration_sec]);

subplot(4,1,2);
plot(time, x, 'r', 'LineWidth', 0.6);
title('Reference Microphone Signal (Correlated Noise)', 'FontWeight','bold');
ylabel('Amplitude'); grid on; xlim([0 duration_sec]);

subplot(4,1,3);
plot(time, clean_nlms, 'k', 'LineWidth', 0.6);
title('NLMS Cleaned Output', 'FontWeight','bold');
ylabel('Amplitude'); grid on; xlim([0 duration_sec]);

if has_clean
    subplot(4,1,4);
    plot(time, s, 'g', 'LineWidth', 0.6);
    title('True Clean Speech (Reference — Simulated Only)', 'FontWeight','bold');
    ylabel('Amplitude'); xlabel('Time (s)'); grid on; xlim([0 duration_sec]);
end

saveas(fig1, 'plot1_signal_overview.png');
fprintf('[SAVED] plot1_signal_overview.png\n');

% -------------------------------------------------------------------------
% FIGURE 2 — Algorithm Comparison
% -------------------------------------------------------------------------
fig2 = figure('Name','Figure 2 — Algorithm Comparison','NumberTitle','off', ...
    'Position',[50 50 1100 700]);

subplot(3,1,1);
plot(time, clean_nlms, 'b', 'LineWidth', 0.6);
title('NLMS Output', 'FontWeight','bold');
ylabel('Amplitude'); grid on; xlim([0 duration_sec]);

subplot(3,1,2);
plot(time, clean_lms, 'r', 'LineWidth', 0.6);
title('Standard LMS Output', 'FontWeight','bold');
ylabel('Amplitude'); grid on; xlim([0 duration_sec]);

subplot(3,1,3);
plot(time, clean_rls, [0.2 0.6 0.2], 'LineWidth', 0.6);
title('RLS Output', 'FontWeight','bold');
ylabel('Amplitude'); xlabel('Time (s)'); grid on; xlim([0 duration_sec]);

saveas(fig2, 'plot2_algorithm_comparison.png');
fprintf('[SAVED] plot2_algorithm_comparison.png\n');

% -------------------------------------------------------------------------
% FIGURE 3 — MSE Learning Curves
% -------------------------------------------------------------------------
fig3 = figure('Name','Figure 3 — MSE Learning Curves','NumberTitle','off', ...
    'Position',[50 50 1000 450]);

plot(time, 10*log10(mse_nlms+eps), 'b', 'LineWidth', 1.2); hold on;
plot(time, 10*log10(mse_lms +eps), 'r--', 'LineWidth', 1.2);
plot(time, 10*log10(mse_rls +eps), 'g-.', 'LineWidth', 1.2);
hold off;
xlabel('Time (s)'); ylabel('MSE (dB)');
title('Mean Square Error — Algorithm Comparison', 'FontWeight','bold');
legend('NLMS','LMS','RLS','Location','northeast');
grid on; xlim([0 duration_sec]);

saveas(fig3, 'plot3_mse_learning_curves.png');
fprintf('[SAVED] plot3_mse_learning_curves.png\n');

% -------------------------------------------------------------------------
% FIGURE 4 — Adaptive Coefficient Evolution (NLMS)
% -------------------------------------------------------------------------
fig4 = figure('Name','Figure 4 — Coefficient Evolution','NumberTitle','off', ...
    'Position',[50 50 1000 450]);

num_to_plot = min(8, L);
block_times = ((0:blk-1)*block_size + 1) / fs;
colors = lines(num_to_plot);
hold on;
for k = 1:num_to_plot
    plot(block_times, coeff_hist(k, 1:blk), 'Color', colors(k,:), 'LineWidth', 1.2);
end
hold off;
xlabel('Time (s)'); ylabel('Coefficient Value');
title('NLMS Adaptive Filter Coefficients — First 8 Taps', 'FontWeight','bold');
legend(arrayfun(@(i) sprintf('w[%d]',i-1), 1:num_to_plot, 'UniformOutput',false), ...
    'Location','northeast');
grid on; xlim([0 duration_sec]);

saveas(fig4, 'plot4_coefficient_evolution.png');
fprintf('[SAVED] plot4_coefficient_evolution.png\n');

% -------------------------------------------------------------------------
% FIGURE 5 — SNR Bar Chart
% -------------------------------------------------------------------------
if has_clean
    fig5 = figure('Name','Figure 5 — SNR Comparison','NumberTitle','off', ...
        'Position',[50 50 700 450]);

    snr_vals  = [snr_before, snr_nlms, snr_lms, snr_rls];
    algo_names = {'Input', 'NLMS', 'LMS', 'RLS'};
    bar_colors = [0.7 0.2 0.2; 0.2 0.4 0.8; 0.8 0.5 0.2; 0.2 0.7 0.4];
    b_h = bar(snr_vals, 'FaceColor','flat');
    b_h.CData = bar_colors;
    set(gca,'XTickLabel', algo_names);
    ylabel('SNR (dB)'); title('Signal-to-Noise Ratio Comparison', 'FontWeight','bold');
    grid on; yline(0,'--k');

    for i = 1:length(snr_vals)
        text(i, snr_vals(i)+0.5, sprintf('%.2f', snr_vals(i)), ...
            'HorizontalAlignment','center','FontSize',10,'FontWeight','bold');
    end

    saveas(fig5, 'plot5_snr_comparison.png');
    fprintf('[SAVED] plot5_snr_comparison.png\n');
end

% -------------------------------------------------------------------------
% FIGURE 6 — Frequency Domain Analysis
% -------------------------------------------------------------------------
fig6 = figure('Name','Figure 6 — Power Spectral Density','NumberTitle','off', ...
    'Position',[50 50 1000 500]);

nfft = 1024;
[Pd, fd] = pwelch(d,         hanning(nfft), nfft/2, nfft, fs);
[Pc, fc] = pwelch(clean_nlms,hanning(nfft), nfft/2, nfft, fs);

if has_clean
    [Ps, fs_] = pwelch(s,    hanning(nfft), nfft/2, nfft, fs);
    plot(fd, 10*log10(Pd+eps),'r', fc, 10*log10(Pc+eps),'b', ...
         fs_, 10*log10(Ps+eps),'g--', 'LineWidth', 1.2);
    legend('Primary (noisy)','NLMS output','True speech','Location','southwest');
else
    plot(fd, 10*log10(Pd+eps),'r', fc, 10*log10(Pc+eps),'b','LineWidth',1.2);
    legend('Primary (noisy)','NLMS output','Location','southwest');
end
xlabel('Frequency (Hz)'); ylabel('Power/Frequency (dB/Hz)');
title('Power Spectral Density — Noise Reduction Effect', 'FontWeight','bold');
grid on; xlim([0 fs/2]);

saveas(fig6, 'plot6_psd_analysis.png');
fprintf('[SAVED] plot6_psd_analysis.png\n');

fprintf('\n[DONE] All outputs saved. Processing complete.\n');
fprintf('==========================================================\n');
