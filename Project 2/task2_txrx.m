%% EITN21 Part 2 - Task 2: Transceiver (Acoustic ARQ System)
clear; clc; close all;
%mode and param
fprintf('====================================\n');
fprintf('       OFDM Acoustic ARQ System     \n');
fprintf('====================================\n');
fprintf('1. Mode TX (Node A) - Send Picture\n');
fprintf('2. Mode RX (Node B) - Receive & ACK\n');
%fprintf('3. Mode LOOPBACK - Single Computer Full ARQ Test\n'); % loopback
mode_choice = input('Please select mode (1, 2): ');

payload_len = 400; % 800->400   
header_len = 16;     
crc_len = 16;        
fs = 48000;

crcGen = comm.CRCGenerator('Polynomial', 'z^16 + z^12 + z^5 + 1');
crcDet = comm.CRCDetector('Polynomial', 'z^16 + z^12 + z^5 + 1');

if mode_choice == 1
    fprintf('\n[ NODE A - transmitter]\n');
    fileName = 'img2.jpg'; 
    [tx_bits, total_bits, img_size] = get_bitstream(fileName);

    num_packets = ceil(total_bits / payload_len);
    pad_len = (num_packets * payload_len) - total_bits;
    tx_bits_padded = [tx_bits; zeros(pad_len, 1)];

    payload_matrix = reshape(tx_bits_padded, payload_len, num_packets); 
  
    unacked_packets = 1:num_packets; 
    max_retries = 15;
    max_strikes = 5;   
    round_count = 1;  
    strike_count = 0;
    arq_start_time=tic;

    while ~isempty(unacked_packets) && round_count <= max_retries
        old_unacked_count = length(unacked_packets); 
        fprintf('\n--- Round %d: ready to send %d data packets ---\n', round_count, length(unacked_packets));
        full_tx_bits = []; 

        for i = 1:length(unacked_packets)   % packet gen
            pkt_id = unacked_packets(i);
            header_bits = de2bi(pkt_id, header_len, 'left-msb')'; 
            current_payload = payload_matrix(:, pkt_id);
            data_to_crc = [header_bits; current_payload];
            data_to_crc = double(data_to_crc);
            packet_with_crc = crcGen(data_to_crc);
            full_tx_bits = [full_tx_bits; packet_with_crc];
        end
        
        fprintf('OFDM audio signal generating...\n');
        tx_audio = build_ofdm_audio(full_tx_bits); 
        % %test output wav
        % output_filename = 'task2_tx_full.wav';
        % audiowrite(output_filename, tx_audio, fs);

        duration = length(tx_audio) / fs;
        fprintf('start playing, estime: %.1f s\n', duration);

        player=audioplayer(tx_audio, fs);
        playblocking(player);

        pause(1); 
        fprintf('end playing\n');
        fprintf('> switch to receiving mode, now auditting NACK from node B ...\n');
        
        % wait for node b ack/nack
        
        expected_air_time = calculate_audio_duration(length(unacked_packets));
        wait_window=8;
        %wait_window = expected_air_time + 8.0; 
        rec_ack=audiorecorder(fs,16,1);

        fprintf('Listening for NACK... Window: %.1f sec\n', wait_window);
        recordblocking(rec_ack, wait_window);
        ack_audio_raw = getaudiodata(rec_ack);

        try
            rx_ack_bits = decode_ofdm_audio(ack_audio_raw);
            if ~isempty(rx_ack_bits)
                packet_len_total = header_len + payload_len + crc_len;
                if length(rx_ack_bits) >= packet_len_total
                    chunk = double(rx_ack_bits(1 : packet_len_total));
                    [data_no_crc, err] = crcDet(chunk);
                    % must check normal feedback header 999
                    header_id = bi2de(data_no_crc(1:header_len)', 'left-msb');
                    rx_header_bits = data_no_crc(1:header_len);
                    target_888 = de2bi(888, header_len, 'left-msb')'; % goodbye header
                    target_999 = de2bi(999, header_len, 'left-msb')';
                    
                    err_888 = sum(rx_header_bits ~= target_888); 
                    err_999 = sum(rx_header_bits ~= target_999);  % hamming distance 

                    if err_999<=2 % hamm d <3
                        fprintf('=> NACK Header (999) Matched! (CRC Error: %d). Passing to Voter...\n', err);
                        payload_bits = data_no_crc(header_len+1 : end);
                        requested_packets = decode_nack_payload(payload_bits, num_packets);
                        
                        if isempty(requested_packets)
                            fprintf('=> [Warning] Voter failed to decode payload! Retransmitting previous unacked packets.\n');
                        else
                            unacked_packets = intersect(unacked_packets, requested_packets); % only valid solution -> 
                            fprintf('=> Node B requested %d packets. Validated remaining: %d\n', length(requested_packets), length(unacked_packets));
                        end

                    elseif err_888<=2 
                        fprintf('Received FINAL ACK (888) from Node B!\n');
                        fprintf('>>> Broadcasting FIN-ACK (777) to gracefully close Node B...\n');%fin ack
                        target_777 = de2bi(777, header_len, 'left-msb')';
                        finack_payload = zeros(payload_len, 1); 
                        fin_packet = crcGen(double([target_777; finack_payload]));
                        fin_audio = build_ofdm_audio(fin_packet);
                        
                        silence_gap = zeros(fs*0.5, 1);
                        audio_3x = [fin_audio; silence_gap; fin_audio; silence_gap; fin_audio];
   
                        player = audioplayer(audio_3x, fs);
                        playblocking(player); 
                        pause(0.5);

                        total_time_sec = toc(arq_start_time);
                        goodput_bps=total_bits/total_time_sec;
                        fprintf('Total ARQ Time: %.2f seconds, Goodput: %.2f bps\n', total_time_sec, goodput_bps);
                        unacked_packets = []; % clean
                        break;
                    else
                        fprintf('=> [Noise Ignored] Header mismatch (ID=%d). Not a valid NACK.\n', header_id);
                    end
                end
            end
        catch ME
            warning(ME.identifier,'Decoding exception: %s', ME.message);
        end
        
        if length(unacked_packets) == old_unacked_count
            strike_count = strike_count + 1;
            fprintf('\n[!] Node A made NO PROGRESS. Strike %d / %d.\n', strike_count, max_strikes);
            
            if strike_count >= max_strikes
                fprintf('[!] FATAL: Maximum consecutive failures reached. Aborting!\n');
                break; 
            else
                fprintf('[!] Backing off for 0.5 seconds before auto-retransmission...\n');
                pause(0.5); 
            end
        else
            strike_count = 0; 
            fprintf('=> Progress made! Remaining packets: %d\n', length(unacked_packets));
            pause(1.0); 
        end

        fprintf('end of round %d \n',round_count);
        round_count = round_count + 1;
    end
    
    if isempty(unacked_packets)
        fprintf('transmit succeed\n');
    else
        fprintf('error. exceed maximum resend time\n');
    end

elseif mode_choice == 2
    fprintf('[ NODE B - RECEIVER MODE ]\n');

    img_size = [30, 30, 3]; 
    total_bits = prod(img_size) * 8;
    total_packets = ceil(total_bits / payload_len);
    packet_len = header_len + payload_len + crc_len;
    
    global_rx_bits = randi([0 1], total_bits, 1); % noise simulating

    pixel_bytes_bin = reshape(global_rx_bits, 8, []).';
    pixel_bytes_dec = bi2de(pixel_bytes_bin, 'left-msb');
    rx_img = reshape(uint8(pixel_bytes_dec), img_size);
    % DRAW ELEGANTLY ..
    fig_main = figure('Name', 'Task 2: Progressive ARQ Reception', 'Position', [100, 100, 500, 550]);
    t_layout = tiledlayout(fig_main, 1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(t_layout, 'Waiting for packets... (Noise)', 'FontSize', 14, 'FontWeight', 'bold');
    nexttile(t_layout);
    h_img = imshow(rx_img);
    drawnow;

    fig_wave = figure('Name', 'Node B: Live Audio Scope', 'Position', [100, 100, 450, 300]);
    
    ack_process_70=false;
    ack_process_20=false;

    acked_packets = []; 
    round_count_B=1;
    expected_packets_next_round=total_packets;
    progress_history=[];
    fprintf('Node B ready. Please enter to receive!.\n');
    input('');
    fprintf('Node B auditting...\n');
    fin_ack_received=false;
    in_fin_wait = false; % ensure only when in -fin wait state it listens 777
    while ~fin_ack_received
        
        record_time = calculate_audio_duration(expected_packets_next_round) + 3;
        recObj = audiorecorder(fs, 16, 1);
        
        fprintf('[Round %d]: begin to record for %.1f seconds\n',round_count_B,record_time);
       
        recordblocking(recObj, record_time);
        rx_audio_raw = getaudiodata(recObj);

        if isgraphics(fig_wave)
            set(0, 'CurrentFigure', fig_wave);
            t_raw = (0:length(rx_audio_raw)-1)' / fs;
            
            % plot(t_raw(1:10:end), rx_audio_raw(1:10:end), 'b'); 
            plot(t_raw, rx_audio_raw, 'b'); 
            
            title(sprintf('Round %d: Current Audio Input (Lightweight)', round_count_B));
            xlabel('Time (s)'); ylabel('Amplitude');
            axis([0 max(t_raw) -1.1 1.1]); 
            grid on; drawnow;
        end
        
        fprintf('> Microphone OFF. Decoding...\n');
    
        % demod
        try
            rx_bits_all = decode_ofdm_audio(rx_audio_raw); 
        catch ME
            warning(ME.identifier, 'decode error: %s', ME.message);
            rx_bits_all = [];
        end
        
        if isempty(rx_bits_all)
            fprintf('=> [Silence/Noise] No valid preamble detected. Air was empty or signal distorted.\n');
            % continue
            % bcs acked_packets doesnt change, wil l send back NACK to urge Node A
            % to resend
        else

            num_rx_packets = floor(length(rx_bits_all) / packet_len);
            fprintf('unpacked %d complete data packet\n', num_rx_packets);
            packets_recovered_this_round = 0;


            for i = 1:num_rx_packets

                chunk = double(rx_bits_all((i-1)*packet_len + 1 : i*packet_len));
                [data_no_crc, err] = crcDet(chunk); 
                if in_fin_wait
                    header_bits = data_no_crc(1:header_len);
                    target_777 = de2bi(777, header_len, 'left-msb')';
                    if sum(header_bits ~= target_777) <= 2 
                        fprintf('>>> Received FIN-ACK (777) from Node A!\n');
                        fprintf('>>> Four-way handshake complete. Node B shutting down safely.\n');
                        fin_ack_received = true;
                        break;
                    end
                end

                if err == 0

                    header_bits = data_no_crc(1:header_len);
                    payload_bits = data_no_crc(header_len+1 : end);
                    pkt_id = bi2de(header_bits', 'left-msb');
                    
                    % id valid?
                    if pkt_id >= 1 && pkt_id <= total_packets && ~ismember(pkt_id, acked_packets)
                        acked_packets = [acked_packets, pkt_id];
                        packets_recovered_this_round=packets_recovered_this_round +1;
                        fprintf('ack packet ID: %d\n', pkt_id);
                        start_bit_idx = (pkt_id - 1) * payload_len + 1;
                        end_bit_idx = min(pkt_id * payload_len, total_bits);
                        valid_payload_len = end_bit_idx - start_bit_idx + 1;
                        
                        global_rx_bits(start_bit_idx:end_bit_idx) = payload_bits(1:valid_payload_len);
                        
      
                    end
                end
            end
            
            % if we already have 777 break
            if fin_ack_received
                break;
            end

            fprintf('=> Recovered %d NEW valid packets this round.\n', packets_recovered_this_round);

            curr_bytes_bin = reshape(global_rx_bits, 8, []).';
            curr_bytes_dec = bi2de(curr_bytes_bin, 'left-msb');
            if isgraphics(h_img)
                h_img.CData = reshape(uint8(curr_bytes_dec), img_size);
                ack_ratio=length(acked_packets) / total_packets;

                title_str = sprintf('Received: %d / %d Packets (%.1f%%)', length(acked_packets), total_packets, ack_ratio*100);
                title(t_layout, title_str, 'FontSize', 14, 'FontWeight', 'bold');
                drawnow;
                if ack_ratio>=0.2 && ~ack_process_20
                    exportgraphics(fig_main, 'arq_progress_20pct.pdf', 'ContentType', 'image','Resolution', 300,'Padding', 'figure');
                    ack_process_20 = true;
                end    
                if ack_ratio>=0.7 && ack_ratio < 1.0 && ~ack_process_70
                    exportgraphics(fig_main, 'arq_progress_70pct.pdf', 'ContentType', 'image','Resolution', 300,'Padding', 'figure');
                    ack_process_70 = true;
                end    

            end
        end

        nack_list = setdiff(1:total_packets, acked_packets);
        fprintf('successfully received packets: %d / %d\n', length(acked_packets),total_packets);
        progress_history = [progress_history, length(acked_packets)];
        

        if isempty(nack_list)
            fprintf('successfully reconstruct, end!\n');
            ack_header = de2bi(888, header_len, 'left-msb')'; % GOODBYE MESSAGE
            ack_payload = zeros(payload_len, 1); 
            final_ack_packet = crcGen(double([ack_header; ack_payload]));
            
            final_audio = build_ofdm_audio(final_ack_packet);
      
            fprintf('Broadcasting FINAL ACK (888)...\n');
            if isgraphics(h_img)
                exportgraphics(fig_main, 'arq_final_100pct.pdf', 'ContentType', 'image','Resolution',300,'Padding', 'figure');
            end
            silence_gap=zeros(fs*0.5,1);
            audio_3x=[final_audio;silence_gap;final_audio;silence_gap;final_audio];
            player = audioplayer(audio_3x, fs);
            playblocking(player); 
            pause(1.0);
            in_fin_wait = true; %unlock it 
            disp('>>> Node B enters FIN-WAIT state...');
            expected_packets_next_round = 2; % 777 is short
            round_count_B = round_count_B + 1; % back to the start point
            continue;
        end

        fprintf('Need to request %d missing packets.\n', length(nack_list));
        nack_payload = build_nack_payload(nack_list, total_packets, payload_len);
        feedback_header = de2bi(999, header_len, 'left-msb')';
        feedback_packet_with_crc = crcGen(double([feedback_header; nack_payload]));
        
        fprintf('Generating NACK audio...\n');
        feedback_audio = build_ofdm_audio(feedback_packet_with_crc);
        
        fprintf('Broadcasting NACK feedback to Node A... (%.1f s)\n', length(feedback_audio)/fs);
        player = audioplayer(feedback_audio, fs);
        playblocking(player); %lock
        
        pause(1);
        expected_packets_next_round = length(nack_list); 
           
        round_count_B = round_count_B + 1;
    end
    figure('Name', 'ARQ Convergence Staircase', 'Position', [200, 200, 600, 400]);
    plot_rounds = 0:length(progress_history);
    plot_progress = [0, progress_history];
    stairs(plot_rounds, plot_progress, 'LineWidth', 2.5, 'Color', [0 0.4470 0.7410]);
    hold on;
    plot(plot_rounds, plot_progress, 'o', 'MarkerSize', 7, 'MarkerFaceColor', [0.8500 0.3250 0.0980], 'MarkerEdgeColor', 'w');
    yline(total_packets, '--r', 'Total Packets (100%)', 'LineWidth', 1.5, 'LabelHorizontalAlignment', 'left', 'FontSize', 11);

    title('ARQ Progress: Convergence Staircase', 'FontSize', 15, 'FontWeight', 'bold');
    xlabel('Transmission Round', 'FontSize', 13);
    ylabel('Successfully Received Packets', 'FontSize', 13);
    axis([0 length(progress_history)+0.5 0 total_packets+2]);
    grid on;
   
    exportgraphics(gcf, 'ARQ_Convergence_Staircase.pdf', 'ContentType', 'vector');

end
%% phy function

function [tx_bits, info_len, img_size] = get_bitstream(file_name)
    try
        img_raw = imread(file_name); 
    catch
        error('Cannot find image: %s', file_name);
    end
    
    img_small = imresize(img_raw, [30, 30]);
    img_size = size(img_small); % [30, 30, 3]
    
    img_bits_matrix = de2bi(img_small(:), 8, 'left-msb'); 
    tx_bits = reshape(img_bits_matrix.', [], 1); 
    info_len = length(tx_bits); 
    
    fprintf('Image Loaded! Total bits: %d\n', info_len);
end

function tx_signal_final = build_ofdm_audio(input_bits)
    %param init
    fs = 48000;                 
    fc = 12000;        %10000->12000         
    ds_factor = 20;             
    Nsc = 64;                   
    Ncp = 32; % 16-> 32                   
    active_bins = [3:26, 40:63]; 
    pilot_bins = [7, 20, 44, 57]; 
    data_bins = setdiff(active_bins, pilot_bins); 
    num_data_bins = length(data_bins);
    
    %Scrambler & qam mapping
    if mod(length(input_bits), 2) ~= 0
        input_bits = [input_bits; 0]; % make sure num is even
    end
    num_data_syms = ceil(length(input_bits) / (num_data_bins * 2));
    padding_len = (num_data_syms * num_data_bins * 2) - length(input_bits);
    tx_bits_padded = [input_bits; zeros(padding_len, 1)];
    
    rng(1); 
    scramble_seq = randi([0 1], length(tx_bits_padded), 1);
    tx_bits_scrambled = xor(tx_bits_padded, scramble_seq);

    tx_qam = (1 - 2*tx_bits_scrambled(1:2:end)) + 1j*(1 - 2*tx_bits_scrambled(2:2:end));
    tx_qam = tx_qam / sqrt(2);
    tx_qam_matrix = reshape(tx_qam, num_data_bins, num_data_syms);
    
    %preamble & pilot
    [preamble_sym, cont_pilots,~] = get_sync_signals(Nsc,Ncp,active_bins);
    
    %ofdm frame build
    tx_frame_time_base = [preamble_sym; preamble_sym]; % add more preamble
    
    for s = 1:num_data_syms
        sym_freq = zeros(Nsc, 1);
        sym_freq(data_bins) = tx_qam_matrix(:, s);
        sym_freq(pilot_bins) = cont_pilots;
        sym_time = ifft(sym_freq) * sqrt(Nsc);
        tx_frame_time_base = [tx_frame_time_base; sym_time(end-Ncp+1:end); sym_time];
    end
    
    %upconversion
    tx_frame_time_up = resample(tx_frame_time_base, ds_factor, 1);
    t_tx = (0:length(tx_frame_time_up)-1)' / fs;
    tx_passband = real(tx_frame_time_up .* exp(1j * 2 * pi * fc * t_tx));
    
    tx_passband = tx_passband / max(abs(tx_passband)) * 0.9; 
    
    silence_len = round(0.5 * fs); 
    tx_signal_final = [zeros(silence_len, 1); tx_passband; zeros(silence_len, 1)];
end

function rx_bits_all = decode_ofdm_audio(rx_audio_raw)
    % param
    fs = 48000;                 
    fc = 12000;                 
    ds_factor = 20;             
    fs_base = fs / ds_factor;   
    Nsc = 64;                   
    Ncp = 32;                   
    N_sym = Nsc + Ncp;          
    
    active_bins = [3:26, 40:63]; 
    pilot_bins = [7, 20, 44, 57]; 
    data_bins = setdiff(active_bins, pilot_bins); 
    num_data_bins = length(data_bins);
    
    % --- Preamble & Pilots ---
    [preamble_sym, cont_pilots, preamble_freq] = get_sync_signals(Nsc, Ncp, active_bins);
    
    rx_audio = rx_audio_raw - mean(rx_audio_raw); % eliminate DC
    if max(abs(rx_audio)) == 0
        rx_bits_all = []; return;
    end
    rx_passband = rx_audio / max(abs(rx_audio));  % norm
    
    % Down-conversion
    t_rx = (0:length(rx_passband)-1)' / fs;
    rx_baseband_raw = rx_passband .* exp(-1j * 2 * pi * fc * t_rx) * 2;
    [B, A] = butter(6, 0.05); 
    rx_baseband_filtered = filter(B, A, rx_baseband_raw);
    rx_baseband = rx_baseband_filtered(1:ds_factor:end); 
    
    % Frame Sync 
    preamble_2 = [preamble_sym; preamble_sym]; 
    [corr_val, lags] = xcorr(rx_baseband, preamble_2);
    [max_val, max_idx] = max(abs(corr_val));
    
    if max_val < 0.10 % bg noise 
        fprintf('=> [Radar Silence] Preamble peak too weak (%.3f). Ignored as noise.\n', max_val);
        rx_bits_all = []; 
        return;
    end
    
    start_idx = lags(max_idx) + 1;
    if start_idx < 1 % negative idx 
        start_idx = 1;
    end
    
    fprintf('Sync found precisely at index: %d\n', start_idx);
    fprintf('Sync found precisely at index: %d\n', start_idx);
    
    p2_start = start_idx + N_sym;
    if p2_start + N_sym - 1 > length(rx_baseband)
        rx_bits_all = []; return; 
    end
    
    % Coarse CFO
    cp_part = rx_baseband(p2_start : p2_start + Ncp - 1);
    data_part = rx_baseband(p2_start + Nsc : p2_start + N_sym - 1);
    phase_diff = angle(sum(conj(cp_part) .* data_part));
    coarse_cfo = phase_diff / (2 * pi * Nsc / fs_base); 
    fprintf('Estimated Coarse CFO: %.2f Hz\n', coarse_cfo);
    
    % CFO Compensation
    t_sync = (0:length(rx_baseband)-start_idx)' / fs_base;
    rx_sync = rx_baseband(start_idx:end) .* exp(-1j * 2 * pi * coarse_cfo * t_sync);
    
    available_data_samples = length(rx_sync) - 2 * N_sym;% no padding
    num_data_syms = floor(available_data_samples / N_sym);
    
    if num_data_syms <= 0
        rx_bits_all = []; return; 
    end
    
    % Demodulation & Channel Estimation
    rx_preamble_time = rx_sync(N_sym+1 : 2*N_sym);
    rx_preamble_freq = fft(rx_preamble_time(Ncp+1:end)) / sqrt(Nsc);
    H_est = rx_preamble_freq(active_bins) ./ preamble_freq(active_bins); 
    
    rx_qam_matrix = zeros(num_data_bins, num_data_syms);
    [~, pilot_idx_in_active] = ismember(pilot_bins, active_bins);
    [~, data_idx_in_active] = ismember(data_bins, active_bins);
    
    for s = 1:num_data_syms
        idx = (s+1) * N_sym; 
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
    
    rng('default'); rng(1, 'twister');
    scramble_seq_rx = randi([0 1], length(rx_bits_padded_scrambled), 1);
    rx_bits_all = xor(rx_bits_padded_scrambled, scramble_seq_rx);
end

function expected_time = calculate_audio_duration(num_packets)
    %param
    fs = 48000;                 
    ds_factor = 20;             
    fs_base = fs / ds_factor;   
    Nsc = 64;                   
    Ncp = 32;                   
    N_sym = Nsc + Ncp;   
    payload_len = 400; header_len = 16; crc_len = 16;
    active_bins = [3:26, 40:63]; 
    pilot_bins = [7, 20, 44, 57]; 
    data_bins = setdiff(active_bins, pilot_bins); 
    num_data_bins = length(data_bins);

    total_bits = num_packets * (header_len + payload_len + crc_len);
    num_data_syms = ceil(total_bits / (num_data_bins * 2));
    total_samples_baseband = (2 + num_data_syms) * N_sym; %2 preamble

    expected_time = (total_samples_baseband / fs_base) + 1.0; 
end

function robust_payload = build_nack_payload(nack_list, total_packets, payload_len)
    nack_bitmap = zeros(total_packets, 1);
    nack_bitmap(nack_list) = 1; 

    repeat_times = floor(payload_len / total_packets); 
    robust_payload = repmat(nack_bitmap, repeat_times, 1);

    pad_len = payload_len - length(robust_payload);
    robust_payload = [robust_payload; zeros(pad_len, 1)];
end

function unacked_packets = decode_nack_payload(payload_bits, total_packets)
    repeat_times = floor(length(payload_bits) / total_packets);

    extracted_bits = payload_bits(1 : total_packets * repeat_times);
    %[total_packets x repeat_times] matrix
    vote_matrix = reshape(extracted_bits, total_packets, repeat_times);

    final_bitmap = sum(vote_matrix, 2) > (repeat_times / 2); %more than half
    unacked_packets = find(final_bitmap == 1)';
end

function [preamble_sym, cont_pilots,preamble_freq] = get_sync_signals(Nsc,Ncp,active_bins)
    rng('default'); rng(42, 'twister');
    preamble_freq = zeros(Nsc, 1);
    preamble_freq(active_bins) = (sign(randn(length(active_bins),1)) + 1j*sign(randn(length(active_bins),1))) / sqrt(2);
    preamble_time = ifft(preamble_freq) * sqrt(Nsc); 
    preamble_sym = [preamble_time(end-Ncp+1:end); preamble_time];
    cont_pilots = (sign(randn(4,1)) + 1j*sign(randn(4,1))) / sqrt(2);
end
