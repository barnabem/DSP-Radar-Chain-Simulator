close all; 
clear; clc; format default;
outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir)
    mkdir(outDir);
end

white_noise = 1; spurious_content = 1;

p = radarParams();
fc_sweep = 8e9:1.5e9:17e9;

for Fc = fc_sweep
    p.fc = Fc;
    p.lambda = p.c/p.fc;
    p.vmax = p.lambda*p.PRF/4;
    p.fD = 2*p.v/p.lambda;
    p.dv = p.lambda / (2 * p.M * p.PRI);
    X = radar.echoMatrix(p); % NxM samples
    
    if spurious_content
        X = spurs.applyINL(X, p, spurs.tx.inl, p.A);   % TX DAC nonlinearity
        X = X + spurs.txSpur(p);                       % TX DAC interleaving spurs
        X = spurs.echoADC(X, p);                       % RX ADC interleaving spurs
        X = spurs.applyINL(X, p, spurs.rx.inl, p.FS);  % RX ADC nonlinearity
    end
    
    if white_noise
        SNRdB = 45; 
        alpha = p.A*10^(-SNRdB/20);
        X = X + alpha*(randn(size(X))+1j*randn(size(X)))/sqrt(2); % noise induced into system
    end
    
    p.Href = radar.matchedfilterRef(p);
    z = radar.matchedFilter(X, p);
    
    D = radar.doppler(z, p);
    
    [P, r, vel] = radar.rdm(D,p);
    radar.rdmPlot(P,r,vel,p)
    fname = fullfile(outDir, sprintf('RDM_%.1fGHz.jpg', p.fc/1e9));
    exportgraphics(gcf, fname, 'Resolution', 300);


    % [~, i] = maxk(max(P, [], 1), 3);
    % fprintf('First 3 Peaks in RDM\n')
    % fprintf('%.1f m/s  %.1f dB\n', [vel(i); max(P(:, i), [], 1)]);
    
    fprintf(['\nFc = %.2f GHz\n' ...
            'dR = %.2f m | dv = %.2f m/s | Rmax = %.0f m | vmax = %.0f m/s | fD = %.0f Hz\n'], ...
            p.fc/1e9, p.dR, p.dv, p.Rmax, p.vmax, p.fD);
end

%% Parameters
% Initialize all parameters for simulation that we will need
function p = radarParams()
    p.c = 3*10^8; 
    p.fc = 10e9;
    p.lambda = p.c/p.fc;
    p.B = 40e6;
    p.fs = 200e6; p.baseband = 0.5;
    if p.B >= p.fs
        warning('B (%.0f MHz) > fs (%.0f MHz): chirp will alias', p.B/1e6, p.fs/1e6);
    end
    
    % Target
    p.R0 = 3e3; % range of target at t = 0 (m)
    p.v = 30; % velocity of target (radial, constant positive means approaching) (m/s)
    p.A = 1; % echo amplitude at baseband, for noise measurements SNR
    p.M = 128; % number of pulses we process togetherr for velocity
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
    p.FS = 2*p.A; 
    p.nSp = 21;

end

