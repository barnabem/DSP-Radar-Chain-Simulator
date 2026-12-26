close all; clear; clc; format default;
white_noise = 1; spurious_content = 1;

outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir)
    mkdir(outDir);
end

p = radarParams();
p.A = p.FS;                  % RDM in dBFS
p.Href = radar.matchedfilterRef(p);

% Spurs with fc math
fc_sweep = (8:1/100000:18)*1e9; step = spurs.fm / 2;
dist = abs(fc_sweep - step * round(fc_sweep / step));
bad  = dist < p.B / 2; worst = dist == 0;
fc_sweep = fc_sweep(worst);

% one column per target: [x; y; z]
R_targets = [3000 2000 300]; 
v_targets = [-100 -60 0]; 
rcs_targs = [0.16 6 100];
tgt = targets.point([R_targets; zeros([2 length(R_targets)])], [v_targets; zeros([2 length(v_targets)])], rcs_targs);
targets.check(tgt, p)

X  = channel.echo(tgt, p, spurious_content);
X0 = channel.echo(tgt, p, false);

if white_noise
    X = channel.noise(X, p);
end
if spurious_content
    X = spurs.echoADC(X, p);
    X = spurs.applyINL(X, p, spurs.rx.inl, p.FS);
end

% spurs.spectrumADC(X, X - X0, p)
z = radar.matchedFilter(X, p);
D = radar.doppler(z, p);
[P, r, vel] = radar.rdm(D,p);
radar.rdmPlot(P,r,vel,p)

fprintf('\nfc = %.2f GHz | dR = %.2f m | dv = %.2f m/s | Rmax = %.0f m | vmax = %.0f m/s\n', ...
    p.fc/1e9, p.dR, p.dv, p.Rmax, p.vmax)
