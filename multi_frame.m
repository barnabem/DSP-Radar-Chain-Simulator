close all; clear; clc; format default;
white_noise = 1; spurious_content = 1;
SNRdB = 45;

outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir)
    mkdir(outDir);
end

p = radarParams();
p.A = p.FS;
p.Href = radar.matchedfilterRef(p);

% Spurs with fc math
fc_sweep = (8:1/100000:18)*1e9; step = spurs.fm / 2;
dist = abs(fc_sweep - step * round(fc_sweep / step));
bad  = dist < p.B / 2; worst = dist == 0;
fc_sweep = fc_sweep(worst);

R_targets = [3000 2000 300]; 
v_targets = [-100 -60 0]; 
rcs_targs = [0.16 6 100];
tgt = targets.point([R_targets; zeros([2 length(R_targets)])], [v_targets; zeros([2 length(v_targets)])], rcs_targs);
targets.check(tgt, p)

T = 0.1; K = 100;
acc = [10 2 0; 0 0 0; 0 0 0];     % m/s^2, one column per target

for k = 1:K
    [R, vr] = targets.radial(tgt);
    X = channel.echo(tgt, p, spurious_content);
    if white_noise
        X = channel.noise(X, p);
    end
    if spurious_content
        X = spurs.echoADC(X, p);
        X = spurs.applyINL(X, p, spurs.rx.inl, p.FS);
    end
    [P, r, vel] = radar.rdm(radar.doppler(radar.matchedFilter(X, p), p), p);
 
    if k == 1
        figure; h = imagesc(vel, r, P, [-130 -50]); axis xy; colorbar
        xlabel('Velocity (m/s)'); ylabel('Range (m)');
    else
        h.CData = P;
    end
    title(sprintf('t = %.1f s | R = %s m | v = %s m/s', (k-1)*T, mat2str(round(R)), mat2str(round(vr, 1))))
    drawnow
 
    tgt = targets.move(tgt, T, acc.*(vr < 140));
end