% close all; 
clear; clc; format default;

white_noise = 0; spurious_content = 1;

p = radarParams();
X = echoMatrix(p); % NxM samples
if spurious_content
    X = echoADC(X,p);
end
if white_noise
    % rng(1);
    SNRdB = 0; 
    alpha = p.A*10^(-SNRdB/20);
    X = X + alpha*(randn(size(X))+1j*randn(size(X)))/sqrt(2); % noise induced into system
end
% rawMatrix(X, p);

p.Href = matchedfilterRef(p);
Z = matchedFilter(X, p);
% rawMatrix(Z,p);

D = doppler(Z, p);

[P, r, vel] = rdm(D,p);
[~, i] = maxk(max(P, [], 1), 5);
fprintf('%.1f m/s  %.1f dB\n', [vel(i); max(P(:, i), [], 1)]);
rdmPlot(P,r,vel)


fprintf('dR = %.2f m | dv = %.2f m/s | Rmax = %.0f m | vmax = %.0f m/s | fD = %.0f Hz\n', ...
        p.dR, p.dv, p.Rmax, p.vmax, p.fD);

%% Parameters
% Initialize all parameters for simulation that we will need
function p = radarParams()
    p.c = 3*10^8; p.fc = 10e9;
    p.lambda = p.c/p.fc;
    p.B = 30e6;
    p.fs = 60e6;
    if p.B >= p.fs
        warning('B (%.0f MHz) > fs (%.0f MHz): chirp will alias', p.B/1e6, p.fs/1e6);
    end
    
    % Target
    p.R0 = 2e3; % range of target at t = 0 (m)
    p.v = 30; % velocity of target (radial, constant positive means approaching) (m/s)
    p.A = 1; % echo amplitude at baseband, for noise measurements SNR
    p.M = 128; % number of pulses we process togetherr for velocity
    p.wD = 0.5 - 0.5*cos(2*pi*(0:p.M-1)/p.M); % (Hann)
    % p.wD = ones(1,p.M); % rectangular

    p.Tp = 10e-6; % Pulse width  (s), howlong transmitter on for each pulse
    p.PRF = 20e3; % pulses per second (1/PRI)
    p.PRI = 1/p.PRF; % pulse period (s)
    p.vmax = p.lambda*p.PRF/4; % max veel based on PRF and wavelength
    p.Rmax = p.c*p.PRI/2; % max range comes from PRI, past this range we get folding onto next Pulse(m)
    PRFmin = 4*abs(p.v)/(p.lambda*(1 - 4/p.M));
    PRFmax = 1/(2*p.R0/p.c + p.Tp);
    if p.PRF <= PRFmin
        warning('PRF (%.1f kHz) too low for %.0f m/s, need PRF > %.1f kHz', ...
                p.PRF/1e3, p.v, PRFmin/1e3);
    end
    if p.PRF >= PRFmax
        warning('PRF (%.1f kHz) too high for %.0f m, need PRF < %.1f kHz', ...
                p.PRF/1e3, p.R0, PRFmax/1e3);
    end
    % PRF Checker Range for our radar
    
    if PRFmin < PRFmax
        fprintf('Valid PRF for %.0f m at %.0f m/s: %.1f - %.1f kHz (current: %.1f kHz)\n', ...
                p.R0, p.v, PRFmin/1e3, PRFmax/1e3, p.PRF/1e3);
    else
        fprintf('No valid PRF for %.0f m at %.0f m/s: need > %.1f kHz for velocity but < %.1f kHz for range\n', ...
                p.R0, p.v, PRFmin/1e3, PRFmax/1e3);
    end 
    
    p.N = round(p.PRI*p.fs); % number of samples per pulse interval (listening window: 3000)
    p.k = p.B/p.Tp; % chirp rate for LFM (1/s^2)
    p.fD = 2*p.v/p.lambda; % expected doppler shift from moving target (Hz), used to check results (using emag eqns)
    p.dR = p.c/(2*p.B); % range resolution of our radar set from bandwidth (m)
    p.dv = p.lambda/(2*p.M*p.PRI); % vel res (same as fro range res) (m/s)

    % SPurious content 
    p.FS       = 2*p.A;
    p.spurF    = p.fs*[0, 1/7, -1/11];
    p.spurdBFS = [-55, -78, -82];
    p.spurPh   = [0.3, 1.9, 4.2];
end

%% ADC Sampling
% Add artifacts (harmonic distortion, clock/LO feed-through, and DC offset)
% Y[n,m] = X[n,m] + Σₖ aₖ · exp(j(2π fₖ t + φₖ)), aₖ = A · 10^(dBcₖ/20)
% 
function Y = echoADC(X, p)
    t = (0:numel(X)-1).'/p.fs;
    a = p.FS*10.^(p.spurdBFS(:)/20);
    spur = exp(1j*(2*pi*t*p.spurF + p.spurPh)) * a;
    Y = X + reshape(sum(spur, 2), size(X));
end

%% RX Simulated Samples
% build our pulse and map for pulses in slow time (N) and fast time (M) dimensions
function X = echoMatrix(p)
    t = (0:p.N-1).'/p.fs;
    tm = (0:p.M-1)*p.PRI;
    tau = 2*(p.R0 - p.v*tm)/p.c;
    X = p.A * lfm(t - tau, p) .* exp(-1j*2*pi*p.fc*tau); % received signal idealized with propagation roundtrip
end

%% TX LFM Build
% creates lfm pulse complex valued signal with phase shift
function s = lfm(t, p)
    s = exp(1j*pi*p.k*(t - p.Tp/2).^2) .* (t >= 0 & t < p.Tp);
    % (t - p.Tp/2).^2 centers the chirp, so it sweeps from −B/2 to +B/2
    % (t >= 0 & t < p.Tp) is the rect window: a logical mask that zeroes everything outside the pulse.

end

%% RawMatrix
% show measrued matrix with phase change and fast time axis
function rawMatrix(A, p)
    t = (0:p.N-1)/p.fs*1e6;
    m = 0:p.M-1;
    n0 = round((2*p.R0/p.c + p.Tp/2)*p.fs) + 1;
    
    figure
    subplot(2,1,1)
    imagesc(m, t, abs(A)); axis xy
    xlabel('Pulse m'); ylabel('Fast time (\mus)'); title('|A[n,m]|')
    subplot(2,1,2)
    plot(m, unwrap(angle(A(n0,:))), 'o', m, angle(A(n0,1)) + 2*pi*p.fD*p.PRI*m, '-')
    xlabel('Pulse m'); ylabel('Phase (rad)'); legend('measured', '\phi_0 + 2\pi f_D m T', 'Location', 'northwest')
end

%% Href
% precomputed freq response for our matched filter
function Href = matchedfilterRef(p)
    L = round(p.Tp*p.fs); k = (0:L-1).';
    t_k = k./p.fs;
    s = lfm(t_k, p);
    Es = sum(abs(s).^2); Nfft = 2^nextpow2(p.N+L-1);
    Href = conj(fft(s, Nfft))/Es;
    cond_Href = all(abs(abs(s) - 1) < 1e-12) && (abs(sum(Href.*fft(s,Nfft))/Nfft -1) < 1e-12);
    assert(cond_Href, 'Href Bad')
end

%% Matched Filter
% Matched filter block for radar detections
function z = matchedFilter(A, p)
    Nfft = size(p.Href,1);
    Y = fft(A, Nfft, 1); % DFT input
    Z = Y .* p.Href; % DFT output of matched filter
    z = ifft(Z, Nfft, 1);
    z = z(1:size(A,1), :); % truncated output for zero-pad
end

%% Doppler FFT
%fft doppler along M pulse windows
function D = doppler(Z, p)
    D = fftshift(fft(Z .* p.wD, [], 2), 2);
end

%% RDM build block
% P is our magnitude of Doppler fft dividided by pulse window peak
function [P,r,vel] = rdm(D, p)
    P = 20*log10(abs(D)/(p.A*sum(p.wD)));
    r = (0:p.N-1)/p.fs*p.c/2; %axis range
    vel = (-p.M/2:p.M/2-1)*p.dv; % axis velocity
end

function rdmPlot(P, r, vel)
    figure
    imagesc(vel, r, P, [-80 0]); axis xy
    xlabel('Velocity (m/s)'); ylabel('Range (m)'); title('RDM (dB)')
    colorbar
end