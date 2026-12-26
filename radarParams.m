%% Parameters
% Initialize all parameters for simulation that we will need
function p = radarParams()
    % Waveform & sampling
    p.c = 3e8; 
    p.fc = 10e9;
    p.lambda = p.c/p.fc;
    p.B = 40e6;
    p.Tp = 10e-6;  % Pulse width  (s), howlong transmitter on for each pulse
    p.PRF = 20e3; % pulses per second (1/PRI)
    p.PRI = 1/p.PRF; % pulse period (s)
    p.M = 128; % number of pulses we process togetherr for velocity
    p.fs = 200e6;
    p.fs = 200e6; 
    p.baseband = 0.5;
    if p.B >= p.fs
        warning('B (%.0f MHz) > fs (%.0f MHz): chirp will alias', p.B/1e6, p.fs/1e6);
    end

    % Front end
    p.Pt = 2*640; % Watts for transmit power
    p.Nel = [16 16]; % [az el] number of elements
    p.d = p.lambda/2; % spacing
    p.NFdB = 2; % nosie figure
    p.GrxdB = 64;
    p.Grx = 10^(p.GrxdB/20); % voltage gain
    p.G = pi*prod(p.Nel); % boresight array gain
    p.kT = 1.38e-23*290; % boltzman with system temp
    
    % Converters
    p.Atx = 1;
    p.FS = 2*p.Atx;
    p.nSp = 21;
    
    % Derived
    p.N = round(p.PRI*p.fs); % number of samples per pulse interval (listening window: 3000)
    p.k = p.B/p.Tp; % chirp rate for LFM (1/s^2)
    p.sigN = p.Grx*sqrt(p.kT*p.fs*10^(p.NFdB/10));  % noise rms at ADC
    p.wD = 0.5 - 0.5*cos(2*pi*(0:p.M-1)/p.M); % (Hann)
    % p.wD = ones(1,p.M); % rectangular

    p.dR = p.c/(2*p.B); % range resolution of our radar set from bandwidth (m)
    p.dv = p.lambda/(2*p.M*p.PRI); % vel res (same as fro range res) (m/s)
    p.vmax = p.lambda*p.PRF/4; % max veel based on PRF and wavelength
    p.Rmax = p.c*p.PRI/2; % max range comes from PRI, past this range we get folding onto next Pulse(m)
    
end