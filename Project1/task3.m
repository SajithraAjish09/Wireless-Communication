clc; clear; close all;

%% ================= PARAMETERS =================
Fsamp = 44100;              % Sampling frequency
Ncarr = 128;               % Number of subcarriers
Ncp_len = 20;              % Cyclic prefix length
T_ofdm = 58e-3;            % OFDM symbol duration
fc_rx = 10000;             % Carrier frequency
load Signal16.mat;

%% ================= STEP 1: DOWNCONVERSION =================
t = (0:length(R)-1) / Fsamp;
carrier_rx = exp(-1j*2*pi*fc_rx*t);

r_bb = R .* carrier_rx;

[b_lp, a_lp] = butter(8, 0.05);
r_filtered = filter(b_lp, a_lp, r_bb);

%% ================= STEP 2: DOWNSAMPLING =================
ds = round(Fsamp * T_ofdm / Ncarr);
r_ds = r_filtered(1:ds:end);

%% ================= STEP 3: SYNCHRONIZATION =================
L = length(r_ds);
half = Ncarr / 2;
sync_metric = zeros(1, L - 2*half);

for n = 1:length(sync_metric)
    part1 = r_ds(n:n+half-1);
    part2 = r_ds(n+half:n+2*half-1);
    
    power_val = sum(abs(part1).^2) * sum(abs(part2).^2);
    sync_metric(n) = abs(part1 * part2') / sqrt(power_val + 1e-12);
end

[~, start_idx] = max(sync_metric);

%% ================= STEP 4: REMOVE CP =================
ptr = start_idx;
rx_no_cp = [];

while (ptr + Ncarr - 1) <= length(r_ds)
    rx_no_cp = [rx_no_cp, r_ds(ptr:ptr+Ncarr-1)];
    ptr = ptr + Ncarr + Ncp_len;
end

%% ================= STEP 5: FFT =================
num_blocks = floor(length(rx_no_cp) / Ncarr);
rx_blocks = reshape(rx_no_cp(1:num_blocks*Ncarr), Ncarr, []).';

freq_symbols = fft(rx_blocks, Ncarr, 2);

%% ================= STEP 6: CHANNEL ESTIMATION =================
% Use legacy generator safely (no rng)
randn('state',100);
pilot_seq = sign(randn(1, Ncarr/2));
pilot_vals = 2 * pilot_seq;

pilot_positions = 1:2:Ncarr;

first_ofdm = freq_symbols(1, :);

H_est_pilots = first_ofdm(pilot_positions) ./ pilot_vals;

H_interp = interp1(pilot_positions, H_est_pilots, 1:Ncarr, 'linear', 'extrap');

%% ================= STEP 7: EQUALIZATION =================
equalized_data = zeros(num_blocks-1, Ncarr);

for k = 2:num_blocks
    equalized_data(k-1, :) = freq_symbols(k, :) ./ (H_interp );
end

serial_stream = reshape(equalized_data.', 1, []);

%% ================= STEP 8: QPSK DEMOD =================
bits_I = real(serial_stream) < 0;
bits_Q = imag(serial_stream) < 0;

bitstream = zeros(1, 2*length(serial_stream));
bitstream(1:2:end) = bits_I;
bitstream(2:2:end) = bits_Q;

len_bits_enc = bitstream(1:2*Ncarr);
data_bits_enc = bitstream(2*Ncarr+1:end);

%% ================= STEP 9: VITERBI (LENGTH) =================
trellis = poly2trellis(6, [77 45]);

len_bits_dec = vitdec(len_bits_enc, trellis, 30, 'term', 'hard');

msg_len = bi2de(len_bits_dec(1:10));

%% ================= STEP 10: VITERBI (DATA) =================
decoded_bits = vitdec(data_bits_enc, trellis, 30, 'term', 'hard');

if mod(length(decoded_bits),7) ~= 0
    decoded_bits = [decoded_bits zeros(1, 7 - mod(length(decoded_bits),7))];
end

%% ================= STEP 11: ASCII =================
weights = 2.^(6:-1:0);

num_chars = floor(length(decoded_bits)/7);
msg = '';

for i = 1:num_chars
    char_bits = decoded_bits(7*(i-1)+1 : 7*i);
    msg = [msg char(char_bits * weights')];
end

final_msg = msg(1:msg_len);

disp('Decoded message:');
disp(final_msg);