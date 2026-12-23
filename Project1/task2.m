
clear; close all; clc;

load Signal4.mat;
whos('-file','Signal1.mat')
r = R(:);


% Parameters
fs = 44100;
fc = 4000;
Ts = 2.2676e-3;
N  = round(fs*Ts);

% Half-sine pulse
t_p = (0:N-1)/fs;
p = sin(pi*t_p/Ts);
p = p / norm(p);

% Downconversion
t = (0:length(r)-1).'/fs;
r_bb = r .* exp(-1j*2*pi*fc*t);

% Matched filter
mf = flipud(p(:));
z = conv(r_bb, mf, 'same');


figure;
plot(abs(z));
title('|z[n]| = matched filter output');
xlabel('Sample index');
ylabel('Magnitude');
grid on;

[pks, locs] = findpeaks(abs(z), 'SortStr', 'descend', 'NPeaks', 4);
threshold=4300;
first_x=min(locs);
last_x=max(locs);


% Sampling
pilot = 2 + 2i;
sym_idx = first_x : N : last_x;
z_samp = z(sym_idx);

h_est = z_samp(1) / pilot; % Channel estimation 

z_data = z_samp(2:end-1); % Remove pilot symbols

z_eq = z_data / h_est; % Equalization 


%QPSK Detection 
rx_bits = zeros(2*length(z_eq),1);

for k = 1:length(z_eq)
    re = real(z_eq(k));
    im = imag(z_eq(k));
    

    if     re > 0 && im > 0, rx_bits(2*k-1:2*k) = [0 0];
    elseif re < 0 && im > 0, rx_bits(2*k-1:2*k) = [1 0];
    elseif re < 0 && im < 0, rx_bits(2*k-1:2*k) = [1 1];
    else                     rx_bits(2*k-1:2*k) = [0 1];
    end
end



%ASCII Decoding 
wh = 2.^(6:-1:0);
msg = '';

for k = 1:floor(length(rx_bits)/7)
    msg = [msg char(rx_bits(7*(k-1)+1:7*k)'*wh')];
end

disp('Decoded message:')
disp(msg)