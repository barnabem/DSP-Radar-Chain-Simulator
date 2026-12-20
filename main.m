% close all; 
clear; clc; format default;

white_noise = 1; spurious_content = 1;

p = radarParams();
X = echoMatrix(p); % NxM samples
if spurious_content
    X = echoADC(X,p);
    X = X + txSpur(p);
end
if white_noise
    SNRdB = 45; 
    alpha = p.A*10^(-SNRdB/20);
    X = X + alpha*(randn(size(X))+1j*randn(size(X)))/sqrt(2); % noise induced into system
end
[p.spurF, c] = spurTable(p); p.spurdBFS = 20*log10(abs(c)/p.FS);
spectrumADC(X, p);
% spurZoom(X, p, p.txSpurF, 200e3);
% spurZoom(X, p, -10e6, 100e3);
% rawMatrix(X, p);

p.Href = matchedfilterRef(p);
z = matchedFilter(X, p);

D = doppler(z, p);

[P, r, vel] = rdm(D,p);
[~, i] = maxk(max(P, [], 1), 5);
fprintf('First 5 Peaks in RDM\n')
fprintf('%.1f m/s  %.1f dB\n', [vel(i); max(P(:, i), [], 1)]);
rdmPlot(P,r,vel)


fprintf('\ndR = %.2f m | dv = %.2f m/s | Rmax = %.0f m | vmax = %.0f m/s | fD = %.0f Hz\n', ...
        p.dR, p.dv, p.Rmax, p.vmax, p.fD);

%% Parameters
% Initialize all parameters for simulation that we will need
function p = radarParams()
    p.c = 3*10^8; 
    p.fc = 10e9;
    p.lambda = p.c/p.fc;
    p.B = 30e6;
    p.fs = 60e6;
    if p.B >= p.fs
        warning('B (%.0f MHz) > fs (%.0f MHz): chirp will alias', p.B/1e6, p.fs/1e6);
    end
    
    % Target
    p.R0 = 3e3; % range of target at t = 0 (m)
    p.v = 30; % velocity of target (radial, constant positive means approaching) (m/s)
    p.A = 1; % echo amplitude at baseband, for noise measurements SNR
    p.M = 64; % number of pulses we process togetherr for velocity
    p.wD = 0.5 - 0.5*cos(2*pi*(0:p.M-1)/p.M); % (Hann)
    % p.wD = ones(1,p.M); % rectangular

    p.Tp = 5e-6; % Pulse width  (s), howlong transmitter on for each pulse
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
        fprintf('Valid PRF for %.0f m at %.0f m/s: %.1f - %.1f kHz (current: %.1f kHz)\n\n', ...
                p.R0, p.v, PRFmin/1e3, PRFmax/1e3, p.PRF/1e3);
    else
        fprintf('No valid PRF for %.0f m at %.0f m/s: need > %.1f kHz for velocity but < %.1f kHz for range\n\n', ...
                p.R0, p.v, PRFmin/1e3, PRFmax/1e3);
    end 
    
    p.N = round(p.PRI*p.fs); % number of samples per pulse interval (listening window: 3000)
    p.k = p.B/p.Tp; % chirp rate for LFM (1/s^2)
    p.fD = 2*p.v/p.lambda; % expected doppler shift from moving target (Hz), used to check results (using emag eqns)
    p.dR = p.c/(2*p.B); % range resolution of our radar set from bandwidth (m)
    p.dv = p.lambda/(2*p.M*p.PRI); % vel res (same as fro range res) (m/s)

    % SPurious content 
    p.FS = 2*p.A; p.T = 80; 
    p.fSp = 200e6; p.nSp = 21;
    p.spurdB0 = -65; 
    p.spurdBmax = 10; % 0dB no temp dependence, 4-8dB rreliastic, 10dB or more bad operation
    p.spurTc = 30; % 0-10 caps quickly, 20-50 moderate, 100 or more cap is irrelevant
    rs = RandStream('mt19937ar', 'Seed', 7);
    p.ph = 2*pi*rand(rs, 1, p.nSp);
    p.txSpurF = -10.0075e6; p.txSpurdBc = -65; p.txSpurPh = 0.7;
    p.txPN = 0.1;

end

%% ADC Sampling
% Add artifacts (harmonic distortion, clock/LO feed-through, and DC offset)
% Y[n,m] = X[n,m] + Σₖ aₖ · exp(j(2π fₖ t + φₖ)), aₖ = A · 10^(dBcₖ/20)
% 
function Y = echoADC(X, p)
    [f, c] = spurTable(p);
    t = (0:numel(X)-1).'/p.fs;
    Y = X + reshape(exp(2j*pi*t*f)*c.', size(X));
end

function [d, c] = spurComb(p)
    m = round(p.fc/p.fSp) + (-(p.nSp-1)/2:(p.nSp-1)/2);
    d = m*p.fSp - p.fc;
    dB = p.spurdB0 + p.spurdBmax*(1 - exp(-max(p.T-25, 0)/p.spurTc));
    c = p.FS*10^(dB/20)*exp(1j*p.ph);
end

function [f, c] = spurTable(p)
    [d, c] = spurComb(p);
    keep = abs(d) < 0.4*p.fs;
    f = d(keep); c = c(keep);
end

function S = txSpur(p)
    t = (0:p.N-1).'/p.fs; tm = (0:p.M-1)*p.PRI;
    tau = 2*(p.R0 - p.v*tm)/p.c; u = t - tau;
    S = p.A*10^(p.txSpurdBc/20)*exp(1j*(2*pi*p.txSpurF*u + p.txSpurPh)) ...
        .*(u >= 0 & u < p.Tp).*exp(-1j*2*pi*p.fc*tau);
    S = S .* exp(1j*2*pi*p.txSpurF*tm);
    S = S .* exp(1j*cumsum(p.txPN*randn(1,p.M)));
end

function spectrumADC(Y, p)
    K = numel(Y); w = hann(K);
    S = fftshift(fft(Y(:).*w));
    f = (-K/2:K/2-1)*p.fs/K/1e6;
    figure; plot(f, 20*log10(abs(S)/(sum(w)*p.FS))); ylim([-140 0]); grid on
    if ~isempty(p.spurF)
        xline(p.spurF/1e6, 'r:');
        xlabel('Frequency (MHz)'); ylabel('dBFS'); title('ADC output spectrum')
    end
    
end

function spurRaw(p)
    [d, c] = spurComb(p);
    figure; stem((d + p.fc)/1e9, 20*log10(abs(c)/p.FS), 'filled'); grid on; hold on
    xregion((p.fc + [-1 1]*0.4*p.fs)/1e9, 'FaceColor', 'r', 'FaceAlpha', 0.3)
    xline(p.fc/1e9, 'r--'); ylim([-120 -20])
    xlabel('Frequency (GHz)'); ylabel('dBFS'); title('Spurs at ADC output, before decimation')
end

function spurZoom(Y, p, f0, span)
    K = numel(Y); w = hann(K);
    f = (-K/2:K/2-1)*p.fs/K;
    S = fftshift(fft(Y(:).*w));
    i = abs(f - f0) <= span/2;
    figure; plot(f(i)/1e3, 20*log10(abs(S(i))/(sum(w)*p.FS))); ylim([-140 -20]); grid on
    xline((round(f0/p.PRF) + (-2:2))*p.PRF/1e3, 'k--');
    xlabel('Frequency (kHz)'); ylabel('dBFS')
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
    imagesc(vel, r, P, [-100 0]); axis xy
    xlabel('Velocity (m/s)'); ylabel('Range (m)'); title('RDM (dB)')
    colorbar
end
