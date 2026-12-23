close all; 
clear; clc; format default;
outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir)
    mkdir(outDir);
end

white_noise = 1; spurious_content = 1;
p = radarParams();

% Spurs with fc math
fc_sweep = (8:1/100000:18)*1e9;
step = spurs.fm / 2;
dist = abs(fc_sweep - step * round(fc_sweep / step));
bad  = dist < p.B / 2;
worst = dist == 0;
fc_sweep = fc_sweep(worst);

X = radar.echoMatrix(p); % NxM samples
X0 = X;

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

spurs.spectrumADC(X, X - X0, p)

p.Href = radar.matchedfilterRef(p);
z = radar.matchedFilter(X, p);

D = radar.doppler(z, p);

[P, r, vel] = radar.rdm(D,p);
radar.rdmPlot(P,r,vel,p)
% fname = fullfile(outDir, sprintf('RDM_%.1fGHz.jpg', p.fc/1e9));
% fname = fullfile(outDir, sprintf('Spectrum_%.1fGHz.jpg', p.fc/1e9));
% exportgraphics(gcf, fname, 'Resolution', 300);


% [~, i] = maxk(max(P, [], 1), 3);
% fprintf('First 3 Peaks in RDM\n')
% fprintf('%.1f m/s  %.1f dB\n', [vel(i); max(P(:, i), [], 1)]);

fprintf(['\nFc = %f GHz\n' ...
        'dR = %.2f m | dv = %.2f m/s | Rmax = %.0f m | vmax = %.0f m/s | fD = %.0f Hz\n'], ...
        p.fc/1e9, p.dR, p.dv, p.Rmax, p.vmax, p.fD);

