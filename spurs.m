classdef spurs

    properties (Constant)
        Fs = 52.4e9;
        Mi = 128;
        fm = spurs.Fs / spurs.Mi;
        rx = spurs.makeMismatch(spurs.Mi, 0.1, 10, 1e-2, [1e-2, 5e-3], 1); % 10% gain, 10 deg phi, 1e-2 off
        tx = spurs.makeMismatch(spurs.Mi, 0.1, 10, 1e-2, [2e-2, 8e-3], 2);
        %-40 dBc: 1e-2 (heavy distortion, easy to see in the RDM)
        %-60 dBc: 1e-3 (moderate, typical for high-speed RF converters)
        %-80 dBc: 1e-4 (very clean)
        % 0: disables that harmonic order (e.g., [0, 5e-3] turns on only HD3)
        
    end

    methods (Static)
        % ADC Sampling
        % Add artifacts (harmonic distortion, clock/LO feed-through, and DC offset)
        % Y[n,m] = X[n,m] + Σₖ aₖ · exp(j(2π fₖ t + φₖ)), aₖ = A · 10^(dBcₖ/20)
        % 

        function s = makeMismatch(M, gStd, phiStd, offStd, inl, seed)
            rng(seed);
            s = struct('gain', gStd*randn(1, M), ...
                       'phi',  phiStd*randn(1, M), ...
                       'off',  offStd*randn(1, M), ...
                       'inl',  inl);
        end

        function [d, c, img] = lines(p, m, FS)
            M = spurs.Mi; n = -(p.nSp-1)/2:(p.nSp-1)/2;
            A = fft((1 + m.gain).*exp(1j*m.phi*pi/180))/M;
            O = fft(m.off)/M;
            k = round(p.fc/spurs.fm) + n; q = round(2*p.fc/spurs.fm) + n;
            ci = conj(A(mod(-q,M)+1)); ci(mod(q,M) == 0) = 0;
            d = [k*spurs.fm - p.fc, q*spurs.fm - 2*p.fc];
            c = FS*[2*O(mod(k,M)+1), ci];
            img = [false(size(k)), true(size(q))];
            keep = abs(d) < p.baseband*p.fs;  d = d(keep); c = c(keep); img = img(keep);
        end

        function Y = applyINL(X, p, inl, FS)
            Y = X;
            t = (0:numel(X)-1).'/p.fs;
            Xn = X(:) / FS; % normalized to that converter's full scale
            for h = 2:(numel(inl) + 1)
                ah = inl(h - 1);
                if ah == 0
                    continue; 
                end

                d_pos = round(-(h - 1)*p.fc / spurs.Fs)*spurs.Fs + (h - 1)*p.fc;
                d_neg = round( (h + 1)*p.fc / spurs.Fs)*spurs.Fs - (h + 1)*p.fc;

                if abs(d_pos) < p.baseband*p.fs
                    Y = Y + reshape(FS * ah * (Xn.^h) .* exp(2j*pi*d_pos*t), size(X));
                end

                if abs(d_neg) < p.baseband*p.fs
                    Y = Y + reshape(FS * ah * (conj(Xn).^h) .* exp(2j*pi*d_neg*t), size(X));
                end
            end
        end
        
        function Y = echoADC(X, p)
            [d, c, img] = spurs.lines(p, spurs.rx, p.FS);
            T = exp(2j*pi*(0:numel(X)-1).'/p.fs*d).*c;
            Y = X + reshape(sum(T(:,~img),2) + conj(X(:)).*sum(T(:,img),2), size(X));
        end
        
        function S = txSpur(p)
            [d, c, img] = spurs.lines(p, spurs.tx, p.A);
            t = (0:p.N-1).'/p.fs; tm = (0:p.M-1)*p.PRI;
            tau = 2*(p.R0 - p.v*tm)/p.c; u = t - tau;
            g = (u >= 0 & u < p.Tp).*exp(-1j*2*pi*p.fc*tau);
            S = 0;
            for i = 1:numel(d)
                b = 1; 
                if img(i)
                    b = conj(radar.lfm(u, p)); 
                end
                S = S + c(i)*b.*g.*exp(1j*2*pi*d(i)*(u + tm));
            end
            % S = S.*exp(1j*cumsum(p.txPN*randn(1,p.M)));
        end



        % Plotting %
        function spectrumADC(Y, E, p)
            K = numel(Y); w = hann(K);
            f = (-K/2:K/2-1)*p.fs/K/1e6;
            dB = @(x) 20*log10(abs(fftshift(fft(x(:).*w)))/(sum(w)*p.FS));
            figure
            plot(f, dB(Y), f, dB(E))
            ylim([-140 0]); grid on
            d = spurs.lines(p, spurs.rx, p.FS);
            if ~isempty(d)
                xline(d/1e6, 'k:');
            end
            xlabel('Frequency (MHz)'); 
            ylabel('dBFS'); 
            legend('ADC output', 'spurs only')
            title(sprintf('f_c = %.1f GHz', p.fc/1e9))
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
    end
end