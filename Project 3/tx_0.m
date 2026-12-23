%% --- OFDM System: Image Transmission (Task 1 Complete) ---
clear; clc; close all;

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

%% 2. System Parameters (Baseband & Passband)
fs = 44100;                 % Audio sampling rate
fc = 10000;                 % Carrier frequency
ds_factor = 20;             % Up/Down-sampling factor
fs_base = fs / ds_factor;   % Baseband sampling rate: 2205 Hz
Nsc = 64;                   % Subcarriers
Ncp = 16;                   % Cyclic prefix
N_sym = Nsc + Ncp;          
M=4;  % qpsk maybe M=16 LATER?
% Subcarrier Allocation
active_bins = [3:26, 40:63]; 
pilot_bins = [7, 20, 44, 57]; % 4 Continuous Pilots
data_bins = setdiff(active_bins, pilot_bins); 
num_data_bins = length(data_bins);

%% 3. Transmitter (TX)
disp('--- Transmitter Processing ---');
num_data_syms = ceil(total_bits / (num_data_bins * 2)); 
padding_len = (num_data_syms * num_data_bins * 2) - total_bits;
tx_bits_padded = [tx_bits; zeros(padding_len, 1)];
tx_bits_padded = double(tx_bits_padded); 

%scrambler
rng(42);
scramble_seq = randi([0 1], length(tx_bits_padded), 1);
tx_bits_scrambled = xor(tx_bits_padded, scramble_seq);
% 4QAM
tx_qam = (1 - 2*tx_bits_scrambled(1:2:end)) + 1j*(1 - 2*tx_bits_scrambled(2:2:end));
tx_qam = tx_qam / sqrt(2);
tx_qam_matrix = reshape(tx_qam, num_data_bins, num_data_syms);

% Preamble
rng('default')   
rng(1)           %  rng(1,'twister') 
preamble_freq = zeros(Nsc, 1);
preamble_freq(active_bins) = (sign(randn(length(active_bins),1)) + 1j*sign(randn(length(active_bins),1))) / sqrt(2);
preamble_time = ifft(preamble_freq) * sqrt(Nsc); 
preamble_sym = [preamble_time(end-Ncp+1:end); preamble_time];

% Continuous Pilots
cont_pilots = (sign(randn(4,1)) + 1j*sign(randn(4,1))) / sqrt(2);

% Build Baseband Frame
tx_frame_time_base = preamble_sym;
for s = 1:num_data_syms
    sym_freq = zeros(Nsc, 1);
    sym_freq(data_bins) = tx_qam_matrix(:, s);
    sym_freq(pilot_bins) = cont_pilots;
    sym_time = ifft(sym_freq) * sqrt(Nsc);
    tx_frame_time_base = [tx_frame_time_base; sym_time(end-Ncp+1:end); sym_time];
end

% upsampling
tx_frame_time_up = resample(tx_frame_time_base, ds_factor, 1);
t_tx = (0:length(tx_frame_time_up)-1)' / fs;
tx_passband = real(tx_frame_time_up .* exp(1j * 2 * pi * fc * t_tx));
tx_passband = tx_passband / max(abs(tx_passband)) * 0.9; 

%% 4. Audio Output & Saving
disp('--- Audio Output Processing ---');
% 
tx_passband_norm = tx_passband / max(abs(tx_passband)) * 0.95;

% silent add 2 avoid chipping
silence_len = round(1.5 * fs); 
tx_signal_final = [zeros(silence_len, 1); tx_passband_norm; zeros(silence_len, 1)];

% save .wav
output_filename = 'tx_ofdm_signal.wav';
audiowrite(output_filename, tx_signal_final, fs);
fprintf('Audio successfully saved to: %s\n', output_filename);
disp('Playing audio now... (Turn on your speakers!)');
% play samp freq
sound(tx_signal_final, fs);

%% calc and plot PAPR

tx_power = abs(tx_passband).^2;
peak_power = max(tx_power);
avg_power = mean(tx_power);
papr_linear = peak_power / avg_power;
papr_db = 10 * log10(papr_linear);

fprintf('--> Transmitted Signal PAPR: %.2f dB\n', papr_db);

figure('Name', 'OFDM Transmitted Signal Analysis', 'Position', [100, 500, 800, 400]);

% time
subplot(1, 2, 1);
plot(t_tx, tx_passband, 'b');
title(sprintf('TX Time Domain Signal\nPAPR = %.2f dB', papr_db));
xlabel('Time (s)');
ylabel('Amplitude');
ylim([-1 1]);
grid on;

% freq peak
subplot(1, 2, 2);
histogram(abs(tx_passband), 50, 'Normalization', 'probability', 'FaceColor', 'r');
title('Amplitude Distribution');
xlabel('Absolute Amplitude');
ylabel('Probability');
grid on;
