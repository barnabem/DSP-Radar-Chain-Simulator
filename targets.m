classdef targets
    methods (Static)
        function tgt = point(pos, vel, rcs)
            tgt = struct('pos', pos, 'vel', vel, 'rcs', rcs);
        end

        function tgt = move(tgt, dt, acc) % simple kinematics
            tgt.pos = tgt.pos + tgt.vel*dt + 0.5*acc*dt^2;
            tgt.vel = tgt.vel + acc*dt;
        end

        function [R, vr, az, el] = radial(tgt)
            R = vecnorm(tgt.pos, 2, 1);
            vr = -sum(tgt.pos.*tgt.vel, 1)./R;
            az = atan2d(tgt.pos(2,:), tgt.pos(1,:));
            el = asind(tgt.pos(3,:)./R);
        end

        function check(tgt, p)
            [R, vr] = targets.radial(tgt);
            PRFmin = 4*max(abs(vr))/(p.lambda*(1 - 4/p.M));
            PRFmax = 1/(2*max(R)/p.c + p.Tp);
            if p.PRF <= PRFmin || p.PRF >= PRFmax
                warning('PRF %.1f kHz outside %.1f - %.1f kHz', p.PRF/1e3, PRFmin/1e3, PRFmax/1e3)
            end
        end
    end
end