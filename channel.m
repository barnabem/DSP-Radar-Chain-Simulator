classdef channel
    methods (Static)
        function X = echo(tgt, p, spurious)
            [R, vr] = targets.radial(tgt);
            Pr = p.Pt*p.G^2*p.lambda^2*tgt.rcs ./ ((4*pi)^3*R.^4);
            a = p.Grx*sqrt(Pr);
            X = 0;
            for i = 1:numel(R)
                p.R0 = R(i); p.v = vr(i); p.A = a(i);
                Xi = radar.echoMatrix(p);
                if spurious
                    ph = exp(-2j*pi*p.fc*2*(p.R0 - p.v*(0:p.M-1)*p.PRI)/p.c);
                    Xi = spurs.applyINL(Xi.*conj(ph), p, spurs.tx.inl, p.A).*ph;
                    Xi = Xi + spurs.txSpur(p);
                end
                X = X + Xi;
            end
        end

        function X = noise(X, p)
            X = X + p.sigN*(randn(size(X)) + 1j*randn(size(X)))/sqrt(2);
        end
    end
end