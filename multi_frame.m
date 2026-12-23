close all; clear; clc; format default;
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

p.Href = radar.matchedfilterRef(p);
R0 = p.R0; T = 0.1; K = 100; a = 5;

for k = 1:K
    if p.v < 140
        p.v = p.v + a*T;
    end
    p.R0 = R0 - p.v*(k-1)*T;
    X = radar.echoMatrix(p);
    if spurious_content
        X = spurs.applyINL(X, p, spurs.tx.inl, p.A);
        X = X + spurs.txSpur(p);
        X = spurs.echoADC(X, p);
        X = spurs.applyINL(X, p, spurs.rx.inl, p.FS);
    end
    if white_noise
        X = X + p.A*10^(-45/20)*(randn(size(X)) + 1j*randn(size(X)))/sqrt(2);
    end
    [P, r, vel] = radar.rdm(radar.doppler(radar.matchedFilter(X, p), p), p);

    if k == 1
        figure; h = imagesc(vel, r, P, [-100 0]); axis xy; colorbar
        xlabel('Velocity (m/s)'); ylabel('Range (m)'); % ylim([2500 3200])
    else
        h.CData = P;
    end
    title(sprintf('t = %.1f s, R = %.0f m, v = %f m/s', (k-1)*T, p.R0, p.v)); drawnow
end