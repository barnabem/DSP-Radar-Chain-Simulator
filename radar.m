classdef radar
    methods (Static)
        % RawMatrix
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

        % Href
        % precomputed freq response for our matched filter
        function Href = matchedfilterRef(p)
            L = round(p.Tp*p.fs); k = (0:L-1).';
            t_k = k./p.fs;
            s = radar.lfm(t_k, p);
            Es = sum(abs(s).^2); Nfft = 2^nextpow2(p.N+L-1);
            Href = conj(fft(s, Nfft))/Es;
            cond_Href = all(abs(abs(s) - 1) < 1e-12) && (abs(sum(Href.*fft(s,Nfft))/Nfft -1) < 1e-12);
            assert(cond_Href, 'Href Bad')
        end
        
        % Matched Filter
        % Matched filter block for radar detections
        function z = matchedFilter(A, p)
            Nfft = size(p.Href,1);
            Y = fft(A, Nfft, 1); % DFT input
            Z = Y .* p.Href; % DFT output of matched filter
            z = ifft(Z, Nfft, 1);
            z = z(1:size(A,1), :); % truncated output for zero-pad
        end
        
        % Doppler FFT
        %fft doppler along M pulse windows
        function D = doppler(Z, p)
            D = fftshift(fft(Z .* p.wD, [], 2), 2);
        end
        
        % RDM build block
        % P is our magnitude of Doppler fft dividided by pulse window peak
        function [P,r,vel] = rdm(D, p)
            P = 20*log10(abs(D)/(p.A*sum(p.wD)));
            r = (0:p.N-1)/p.fs*p.c/2; %axis range
            vel = (-p.M/2:p.M/2-1)*p.dv; % axis velocity
        end
        
        function rdmPlot(P, r, vel, p)
            figure
            imagesc(vel, r, P, [-130 -50]); axis xy
            xlabel('Velocity (m/s)'); ylabel('Range (m)');
            title(sprintf('RDM (dB) — f_c = %.1f GHz', p.fc/1e9));
            colorbar
        end

        % RX Simulated Samples
        % build our pulse and map for pulses in slow time (N) and fast time (M) dimensions
        function X = echoMatrix(p)
            t = (0:p.N-1).'/p.fs;
            tm = (0:p.M-1)*p.PRI;
            tau = 2*(p.R0 - p.v*tm)/p.c;
            X = p.A * radar.lfm(t - tau, p) .* exp(-1j*2*pi*p.fc*tau); % received signal idealized with propagation roundtrip
        end
        
        % TX LFM Build
        % creates lfm pulse complex valued signal with phase shift
        function s = lfm(t, p)
            s = exp(1j*pi*p.k*(t - p.Tp/2).^2) .* (t >= 0 & t < p.Tp);
            % (t - p.Tp/2).^2 centers the chirp, so it sweeps from −B/2 to +B/2
            % (t >= 0 & t < p.Tp) is the rect window: a logical mask that zeroes everything outside the pulse.
        
        end
    end
end