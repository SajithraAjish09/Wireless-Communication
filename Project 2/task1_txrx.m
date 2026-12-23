%% OFDM Acoustic Transmission (Task 1: One-Shot Dual Mode)
clear; clc; close all;

fprintf('  OFDM Task 1: single transmission\n');
fprintf('1. Mode TX - Send \n');
fprintf('2. Mode RX - Receive\n');
mode_choice = input('Please select mode (1 or 2): ');

fileName = 'img2.jpg';
try
    img_raw = imread(fileName); 
catch
    error('Cannot find img2.jpg! Please check your folder.');
end
img_size = [30, 30, 3];
img_small = imresize(img_raw, [img_size(1), img_size(2)]);
img_bits_matrix = de2bi(img_small(:), 8, 'left-msb'); 
tx_bits = reshape(img_bits_matrix.', [], 1); 
total_bits = length(tx_bits);
% fs=44100;
fs = 48000; fc = 12000; ds_factor = 20; fs_base = fs / ds_factor;   
Nsc = 64; Ncp = 32; N_sym = Nsc + Ncp;          
active_bins = [3:26, 40:63]; pilot_bins = [7, 20, 44, 57]; 
data_bins = setdiff(active_bins, pilot_bins); num_data_bins = length(data_bins);

num_data_syms = ceil(total_bits / (num_data_bins * 2)); 
padding_len = (num_data_syms * num_data_bins * 2) - total_bits;

tx_duration_estimate = (num_data_syms + 1) * N_sym / fs_base; 
record_time = ceil(tx_duration_estimate) + 4; % rx

if mode_choice == 1
    disp('--- [TX] Transmitter Processing ---');
    tx_bits_padded = double([tx_bits; zeros(padding_len, 1)]); 
    
    % --- Scrambler ---
    rng(42, 'twister');
    scramble_seq = randi([0 1], length(tx_bits_padded), 1);
    tx_bits_scrambled = xor(tx_bits_padded, scramble_seq);
    
    % --- 4QAM ---
    tx_qam = (1 - 2*tx_bits_scrambled(1:2:end)) + 1j*(1 - 2*tx_bits_scrambled(2:2:end));
    tx_qam = tx_qam / sqrt(2);
    tx_qam_matrix = reshape(tx_qam, num_data_bins, num_data_syms);
    
    [preamble_sym, cont_pilots,~] = get_sync_signals(Nsc,Ncp,active_bins);

    % --- Build Frame ---
    tx_frame_time_base = preamble_sym;
    for s = 1:num_data_syms
        sym_freq = zeros(Nsc, 1);
        sym_freq(data_bins) = tx_qam_matrix(:, s);
        sym_freq(pilot_bins) = cont_pilots;
        sym_time = ifft(sym_freq) * sqrt(Nsc);
        tx_frame_time_base = [tx_frame_time_base; sym_time(end-Ncp+1:end); sym_time];
    end
    
    tx_frame_time_up = resample(tx_frame_time_base, ds_factor, 1);
    t_tx = (0:length(tx_frame_time_up)-1)' / fs;
    tx_passband = real(tx_frame_time_up .* exp(1j * 2 * pi * fc * t_tx));
    tx_signal = tx_passband / max(abs(tx_passband)) * 0.9; 
    tx_signal_final = [zeros(fs*0.5, 1); tx_signal; zeros(fs*0.5, 1)]; 

    % --- PHY Performance ---
    frame_duration = length(tx_signal) / fs;       
    total_duration = length(tx_signal_final) / fs; 
    phy_bitrate_bps = total_bits / frame_duration; % phy valid bit rate

    fprintf('\n====================================\n');
    fprintf('  TX Transmission Stats\n');
    fprintf('Total Info Bits:     %d bits\n', total_bits);
    fprintf('Pure Air Time:       %.3f sec\n', frame_duration);
    fprintf('Total Audio Time:    %.3f sec (with silence)\n', total_duration);
    fprintf('PHY Effective Rate:  %.2f bps (%.2f kb/s)\n', phy_bitrate_bps, phy_bitrate_bps/1000);

    if phy_bitrate_bps >= 500
        fprintf('Requirement Check:   PASS ( > 0.5 kb/s )\n');
    else
        fprintf('Requirement Check:   FAIL ( < 0.5 kb/s )\n');
    end
    %---- tx signal plot --
    figure('Name', 'Task 1: Transmitted Audio Waveform', 'Position', [150, 500, 800, 300]);
    t_tx_final = (0:length(tx_signal_final)-1)' / fs;
    plot(t_tx_final, tx_signal_final, 'r'); 
    title('Transmitted Acoustic Signal in Time Domain', 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Time (Seconds)'); ylabel('Amplitude');
    ylim([-1.2 1.2]); 
    grid on;
    exportgraphics(gcf, 'task1_tx_waveform.pdf', 'ContentType', 'image', 'Resolution', 300);

    % --- Play Sound ---
    fprintf('\nReady to transmit! Expected duration: %.1f seconds.\n', length(tx_signal_final)/fs);
    input('>>> Press Enter to START TRANSMITTING audio... ');
    disp('>>> Speaker playing OFDM signal...');
    tx_player = audioplayer(tx_signal_final, fs);
    playblocking(tx_player);
    disp('TX Finished!');
    
elseif mode_choice == 2
    disp('--- [RX] Air Channel Recording ---');
    
    % --- Record Sound ---
    recObj = audiorecorder(fs, 16, 1); 
    fprintf('\nReady to receive! Will record for %d seconds.\n', record_time);
    input('>>> Press Enter to START RECORDING... (Tell TX to play now!) ');
    disp('>>> Microphone started. Recording...');
    recordblocking(recObj, record_time); 
    disp('>>> Recording finished. Processing data...');
    
    rx_audio_raw = getaudiodata(recObj);
    rx_passband = rx_audio_raw - mean(rx_audio_raw);
    rx_passband = rx_passband / max(abs(rx_passband));
    
    disp('--- [RX] Receiver Processing ---');
    t_rx = (0:length(rx_passband)-1)' / fs;
    rx_baseband_raw = rx_passband .* exp(-1j * 2 * pi * fc * t_rx) * 2;
    [B, A] = butter(6, 0.05); 
    rx_baseband_filtered = filter(B, A, rx_baseband_raw);
    rx_baseband = rx_baseband_filtered(1:ds_factor:end); 

    [preamble_sym, cont_pilots,preamble_freq] = get_sync_signals(Nsc,Ncp,active_bins);    
    [corr_val, lags] = xcorr(rx_baseband, preamble_sym);
    [max_val, max_idx] = max(abs(corr_val));
    
    if max_val < 0.2
        error('Cannot find preamble! Maybe volume is too low or room is too noisy.');
    end
    start_idx = max(1, lags(max_idx) + 1);
    fprintf('=> Sync found precisely at index: %d\n', start_idx);
    
    if start_idx + N_sym - 1 > length(rx_baseband)
        error('Received signal is cut off!');
    end
    
    cp_part = rx_baseband(start_idx : start_idx + Ncp - 1);
    data_part = rx_baseband(start_idx + Nsc : start_idx + N_sym - 1);
    coarse_cfo = angle(sum(conj(cp_part) .* data_part)) / (2 * pi * Nsc / fs_base); 
    fprintf('=> Estimated Coarse CFO: %.2f Hz\n', coarse_cfo);
    
    t_sync = (0:length(rx_baseband)-start_idx)' / fs_base;
    rx_sync = rx_baseband(start_idx:end) .* exp(-1j * 2 * pi * coarse_cfo * t_sync);
    required_length = (num_data_syms + 1) * N_sym; 
    
    if length(rx_sync) < required_length
        rx_sync = [rx_sync; zeros(required_length - length(rx_sync), 1)];
    end
    
    rx_preamble_time = rx_sync(1 : N_sym);
    rx_preamble_freq = fft(rx_preamble_time(Ncp+1:end)) / sqrt(Nsc);
    H_est = rx_preamble_freq(active_bins) ./ preamble_freq(active_bins); 
    
    rx_qam_matrix = zeros(num_data_bins, num_data_syms);
    [~, pilot_idx_in_active] = ismember(pilot_bins, active_bins);
    [~, data_idx_in_active] = ismember(data_bins, active_bins);
    
    for s = 1:num_data_syms
        idx = s * N_sym; 
        sym_time = rx_sync(idx + 1 : idx + N_sym);
        sym_freq = fft(sym_time(Ncp+1:end)) / sqrt(Nsc);
        sym_eq = sym_freq(active_bins) ./ H_est;
        rx_pilots = sym_eq(pilot_idx_in_active);
        cpe = mean(angle(rx_pilots .* conj(cont_pilots)));
        sym_eq = sym_eq .* exp(-1j * cpe);
        rx_qam_matrix(:, s) = sym_eq(data_idx_in_active);
    end
    
    rx_qam_flat = rx_qam_matrix(:);
    rx_bits_padded_scrambled = zeros(length(rx_qam_flat)*2, 1);
    rx_bits_padded_scrambled(1:2:end) = real(rx_qam_flat) < 0;
    rx_bits_padded_scrambled(2:2:end) = imag(rx_qam_flat) < 0;

    % --- Descrambler ---
    rng(42, 'twister');
    scramble_seq_rx = randi([0 1], length(rx_bits_padded_scrambled), 1);
    rx_bits_padded = xor(rx_bits_padded_scrambled, scramble_seq_rx); 
    rx_bits = rx_bits_padded(1:total_bits);
    
    %% ==== Waveform BER & Plotting ====
    disp('--- [4] Analysis & Plotting ---');
    num_errors = sum(tx_bits ~= rx_bits);
    ber_raw = num_errors / total_bits;
    fprintf('====================================\n');
    fprintf('Total Bits: %d\n', total_bits);
    fprintf('Error Bits: %d\n', num_errors);
    fprintf('Raw BER:    %.4f (%.2f%%)\n', ber_raw, ber_raw*100);
    fprintf('====================================\n');

    pixel_bytes_bin = reshape(rx_bits, 8, []).';
    pixel_bytes_dec = bi2de(pixel_bytes_bin, 'left-msb');
    rx_img = reshape(uint8(pixel_bytes_dec), img_size);
    %waveform    
    figure('Name', 'Task 1: Received Audio Waveform', 'Position', [150, 500, 800, 300]);
    t_raw = (0:length(rx_passband)-1)' / fs;
    plot(t_raw, rx_passband, 'b');

    title('Received Acoustic Signal in Time Domain');
    xlabel('Time (Seconds)'); ylabel('Amplitude');
    
    y_max = max(abs(rx_passband));
    if y_max > 0
        axis([0, max(t_raw), -1.1*y_max, 1.1*y_max]); 
    else
        axis tight;
    end
    grid on; 
    exportgraphics(gcf, 'task1_txrx_waveform.pdf', 'ContentType', 'image', 'Resolution', 300);
    % ber
    figure('Name', 'Inter-Device Transmission Performance Analyse', 'Position', [100, 100, 1200, 350]); 
    t = tiledlayout(1, 4, 'TileSpacing', 'compact', 'Padding', 'tight');    
    
    nexttile; % subplot(1,4,1)
    imshow(img_small); 
    title('A. Original Picture');
    xlabel(sprintf('size: %dx%d', img_size(1), img_size(2)));
    
    nexttile; %subplot(1,4,2)
    imshow(rx_img); 
    title(sprintf('B. Received \n Raw BER = %.4f', ber_raw));
    
    nexttile; %subplot(1,4,3)
    plot(real(rx_qam_flat), imag(rx_qam_flat), 'b.', 'MarkerSize', 2);
    hold on;
    plot([-1 1 -1 1]/sqrt(2), [-1 -1 1 1]/sqrt(2), 'r+', 'MarkerSize', 12, 'LineWidth', 2);
    title('C. Constellation');
    xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');
    axis([-1.5 1.5 -1.5 1.5]); grid on; axis square;
    
    nexttile; % subplot(1,4,4)
    error_map_bits = reshape(tx_bits ~= rx_bits, 8, []).';
    error_pixel_map = any(error_map_bits, 2); 
    error_img_3d = reshape(error_pixel_map, img_size(1), img_size(2), 3);
    error_img_2d = any(error_img_3d, 3); 
    imshow(error_img_2d); 
    title('D. Error Map');
    
    exportgraphics(gcf, 'task1_txrx_analysis.pdf', 'ContentType', 'vector');

else
    disp('Invalid mode selected.');
end


% function setting

function [preamble_sym, cont_pilots,preamble_freq] = get_sync_signals(Nsc,Ncp,active_bins)
    rng('default'); rng(1, 'twister');
    preamble_freq = zeros(Nsc, 1);
    preamble_freq(active_bins) = (sign(randn(length(active_bins),1)) + 1j*sign(randn(length(active_bins),1))) / sqrt(2);
    preamble_time = ifft(preamble_freq) * sqrt(Nsc); 
    preamble_sym = [preamble_time(end-Ncp+1:end); preamble_time];
    cont_pilots = (sign(randn(4,1)) + 1j*sign(randn(4,1))) / sqrt(2);
end
