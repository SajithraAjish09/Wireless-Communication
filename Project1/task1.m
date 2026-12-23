
clear; clc; close all;

% System parameters
Fs      = 44100;            % Sampling frequency (Hz)
Ts      = 1/Fs;
fc      = 4000;             % Carrier frequency (Hz)
Tp      = 0.0022676;        % Symbol time (s)
Ns      = round(Tp*Fs);     % Samples per symbol
delay   = 0.00022676;       % Channel delay (s)
Nd      = round(delay*Fs);  % Delay in samples
group   = 19;
alpha   = group/18;            % Attenuation factor

EbN0_dB = 0:1:9;           % Eb/N0 range
Nb      = 1e6;              % Number of bits


bits = randi([0 1], Nb, 1); % Generate random bits

if mod(length(bits),2) ~= 0 % Ensure even number of bits
    bits(end+1) = 0;
end


% QPSK mapping (Gray)
bI = bits(1:2:end);
bQ = bits(2:2:end);

aI = 2*bI - 1;             
aQ = 2*bQ - 1;

symbols = (aI + 1j*aQ)/sqrt(2);   % Unit energy symbols

Ns_sym = length(symbols);


% Half-sine pulse
n = 0:Ns-1;
pulse = sin(pi*n/Ns);       % half-cycle sine
pulse = pulse / sqrt(sum(pulse.^2)); % normalize energy


% Baseband signal
upsampled = zeros(Ns*Ns_sym,1);
upsampled(1:Ns:end) = symbols;

s_bb = conv(upsampled, pulse);
t = (0:length(s_bb)-1).' * Ts;


% Passband modulation
carrier = exp(1j*2*pi*fc*t);
s_tx = real(s_bb .* carrier);


% Channel
h = zeros(Nd+1,1);
%h(1)     = 1;
h(1) = sqrt(1 - alpha^2);
h(end)   = alpha;

s_chan = conv(s_tx, h);

Eb = sum(s_tx.^2) * Ts / Nb;% Energy per bit


% BER simulation
BER = zeros(size(EbN0_dB));

for k = 1:length(EbN0_dB)

    EbN0 = 10^(EbN0_dB(k)/10);
    N0   = Eb/EbN0;
    sigma = sqrt(N0*Fs/2);

    noise = sigma * randn(size(s_chan));
    r = s_chan + noise;

    % Receiver 
    
    r_cplx = r .* exp(-1j*2*pi*fc*(0:length(r)-1).' * Ts);% Downconversion
    
    mf = conv(r_cplx, flipud(pulse));% Matched filtering

    % Sampling (main path)
    start = Ns + 1;
    r_samp = mf(start:Ns:start + Ns*(Ns_sym-1));
    %x_line=real(r_samp);
    %y_line=imag(r_samp);

    % Symbol decisions
    bits_hat = zeros(2*length(r_samp),1);
    bits_hat(1:2:end) = real(r_samp) > 0;
    bits_hat(2:2:end) = imag(r_samp) > 0;

    BER(k) = mean(bits_hat ~= bits(1:length(bits_hat)));
end

figure;
plot(real(r_samp), imag(r_samp), 'o');
grid on;
xlabel('In-Phase (I)');
ylabel('Quadrature (Q)');
title('IQ Constellation Diagram');
axis equal;


% Theoretical QPSK BER
EbN0_lin = 10.^(EbN0_dB/10);
BER_th = 0.5 * erfc(sqrt(EbN0_lin));


% Plot
figure;
semilogy(EbN0_dB, BER,'o-','LineWidth',2); hold on;
semilogy(EbN0_dB, BER_th,'--','LineWidth',2);
grid on;
xlabel('E_b / N_0 (dB)','FontSize',16);
ylabel('Bit Error Probability','FontSize',16);
legend('Simulation','Theory','FontSize',14);
title('Task 1: QPSK BER Performance','FontSize',16);
