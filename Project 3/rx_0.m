clear; close all; clc;
%% 1. Image Reading & Bitstream Generation
fileName = 'img2.jpg'; 
try
    img_raw = imread(fileName); 
catch
    error('Cannot find image:(');
end

img_small = imresize(img_raw, [30, 30]);
img_color = img_small; % colourful

img_bits_matrix = de2bi(img_color(:), 8, 'left-msb'); 
tx_bits = reshape(img_bits_matrix.', [], 1); 
total_bits = length(tx_bits);

fprintf('Image Loaded Successfully!\n');
fprintf('Length: %d bits\n', total_bits);
if total_bits < 20000
    fprintf('Less than 20,000 bits (%d), larger pic plz\n', total_bits);
else
    fprintf('Bit count check: OK!\n');
end
fs = 44100;                 % Audio sampling rate
fc = 10000;                 % Carrier frequency
ds_factor = 20;             % Up/Down-sampling factor
fs_base = fs / ds_factor;   % Baseband sampling rate: 2205 Hz
Nsc = 64;                   % Subcarriers
Ncp = 16;                   % Cyclic prefix
N_sym = Nsc + Ncp;          
% Subcarrier Allocation
active_bins = [3:26, 40:63]; 
pilot_bins = [7, 20, 44, 57]; % 4 Continuous Pilots
data_bins = setdiff(active_bins, pilot_bins); 
num_data_bins = length(data_bins);
total_bits=21600;
img_size=[30,30,3];

%% 3. Transmitter (TX)
disp('--- Transmitter Processing ---');
num_data_syms = ceil(total_bits / (num_data_bins * 2));

% %% read the audio file
% disp('--- Loading Recorded Audio ---');
% rx_file = 'tx_ofdm_signal.wav'; 
% 
% try
%     [rx_audio_raw, fs_rx] = audioread(rx_file);
% catch
%     error('cannot find file!');
% end
% 
% % sample rate match?
% if fs_rx ~= fs
%     warning('fs_rx (%d) not same as fs(%d)...', fs_rx, fs);
%     rx_audio_raw = resample(rx_audio_raw, fs, fs_rx);
% end
% 
% %  mono channel
% if size(rx_audio_raw, 2) > 1
%     rx_audio = mean(rx_audio_raw, 2); % aver
% else
%     rx_audio = rx_audio_raw;
% end
% 
% % eliminate DC offset and normalize 
% rx_audio = rx_audio - mean(rx_audio);
% rx_passband = rx_audio / max(abs(rx_audio));
% 
% % reconstruct t_rx based on rx signal
% t_rx = (0:length(rx_passband)-1)' / fs;
% 
% fprintf('Audio loaded. Duration: %.2f seconds\n', length(rx_passband)/fs);

%% --- RX gen param  ---
Nsc = 64;                   
Ncp = 16;                   
active_bins = [3:26, 40:63]; 
pilot_bins = [7, 20, 44, 57]; 

rng('default');
rng(1); 
preamble_freq = zeros(Nsc, 1);
preamble_freq(active_bins) = (sign(randn(length(active_bins),1)) + 1j*sign(randn(length(active_bins),1))) / sqrt(2);
preamble_time = ifft(preamble_freq) * sqrt(Nsc); 
preamble_sym = [preamble_time(end-Ncp+1:end); preamble_time];
%
cont_pilots = (sign(randn(4,1)) + 1j*sign(randn(4,1))) / sqrt(2);

disp('RX: local Preamble and Pilots generated');

%% 4.5 Air Channel Interface real time playing / draft
disp('--- prepare to record ---');
fs_rx = 44100;
record_time = 15;    
% record object, 16-bit mono ,15 sec
recObj = audiorecorder(fs_rx, 16, 1); 

disp('record begins');
recordblocking(recObj, record_time); 
disp('---');

rx_audio_raw = getaudiodata(recObj);

% eliminate DC offset)
rx_audio = rx_audio_raw - mean(rx_audio_raw);

% norm
rx_passband = rx_audio / max(abs(rx_audio));

t_rx = (0:length(rx_passband)-1)' / fs_rx;

figure('Name', 'Recorded Signal');
plot(t_rx, rx_passband);
title('audio wave in time domin');
xlabel('Time (s)'); ylabel('Amplitude');
%% 5. Receiver (RX)
disp('--- Receiver Processing ---');

% Down-conversion
rx_baseband_raw = rx_passband .* exp(-1j * 2 * pi * fc * t_rx) * 2;
[B, A] = butter(6, 0.05); 
rx_baseband_filtered = filter(B, A, rx_baseband_raw);

rx_baseband = rx_baseband_filtered(1:ds_factor:end); 

% Frame Sync
[corr_val, lags] = xcorr(rx_baseband, preamble_sym);
[~, max_idx] = max(abs(corr_val));
start_idx = lags(max_idx) + 1;
fprintf('Sync found precisely at index: %d\n', start_idx);

% Coarse CFO
cp_part = rx_baseband(start_idx : start_idx + Ncp - 1);
data_part = rx_baseband(start_idx + Nsc : start_idx + N_sym - 1);
phase_diff = angle(sum(conj(cp_part) .* data_part));
coarse_cfo = phase_diff / (2 * pi * Nsc / fs_base); 
fprintf('Estimated Coarse CFO: %.2f Hz\n', coarse_cfo);

% CFO Compensation
t_sync = (0:length(rx_baseband)-start_idx)' / fs_base;
rx_sync = rx_baseband(start_idx:end) .* exp(-1j * 2 * pi * coarse_cfo * t_sync);

% Demodulation & Tracking
required_length = (num_data_syms + 1) * N_sym; 
if length(rx_sync) < required_length
    fprintf('Padding %d zeros to round off the end.\n', required_length - length(rx_sync));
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

% Extract Bits
rx_qam_flat = rx_qam_matrix(:);
rx_bits_padded_scrambled = zeros(length(rx_qam_flat)*2, 1);
rx_bits_padded_scrambled(1:2:end) = real(rx_qam_flat) < 0;
rx_bits_padded_scrambled(2:2:end) = imag(rx_qam_flat) < 0;

% descrambler
rng(42);
scramble_seq_rx = randi([0 1], length(rx_bits_padded_scrambled), 1);
rx_bits_padded = xor(rx_bits_padded_scrambled, scramble_seq_rx); % xor
rx_bits = rx_bits_padded(1:total_bits);

%% 6. Image Reconstruction

pixel_bytes_bin = reshape(rx_bits, 8, []).';
pixel_bytes_dec = bi2de(pixel_bytes_bin, 'left-msb');
rx_img = reshape(uint8(pixel_bytes_dec), img_size);

% Plot Result
figure('Name', 'Task 1 Result', 'Position', [200, 200, 800, 400]);
subplot(1,2,1); imshow(img_color); title('Original Image');
subplot(1,2,2); imshow(rx_img); title('Decoded Image');
