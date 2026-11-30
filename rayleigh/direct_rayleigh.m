function out = direct_rayleigh(mts, Dt_RK)
%DIRECT_RAYLEIGH  Direct RK4 integration of the Rayleigh oscillator
%   u'' + om^2 u = eps (u' - u'^3/3)  and comparison with the MTS result.
%   mts = run_rayleigh(IC_no);
%   out = direct_rayleigh(mts, Dt_RK)   (default Dt_RK = 1e-5)
%
%   The parameters and the initial condition are taken from mts.par, so
%   both solutions start from the same data. The RK4 solution is stored
%   on the MTS time grid.
%
%   Produces two figures:
%     1. solution: direct and MTS, and their difference
%     2. amplitude: direct and MTS, and their difference

if nargin < 2, Dt_RK = 1e-5; end
par = mts.par;
eps = par.eps;
om  = par.om;

stride = round(par.Dt/Dt_RK);
assert(abs(stride*Dt_RK-par.Dt) < 1e-12, 'Dt_RK must divide the MTS step.');
nOut = numel(mts.t);

%% Initial condition, as in the MTS code
u = par.initial_amp*cos(par.initial_phase);
v = -om*par.initial_amp*sin(par.initial_phase);

uRK = zeros(nOut,1);
vRK = zeros(nOut,1);
uRK(1) = u;
vRK(1) = v;

%% Classical RK4
% Right-hand side:  u' = v,  v' = -om^2 u + eps (v - v^3/3)
% (written out in the loop for speed)
h = Dt_RK;
om2 = om^2;
for n = 2:nOut
    for s = 1:stride
        k1u = v;
        k1v = -om2*u + eps*(v - v^3/3);
        u2 = u+0.5*h*k1u;  v2 = v+0.5*h*k1v;
        k2u = v2;
        k2v = -om2*u2 + eps*(v2 - v2^3/3);
        u3 = u+0.5*h*k2u;  v3 = v+0.5*h*k2v;
        k3u = v3;
        k3v = -om2*u3 + eps*(v3 - v3^3/3);
        u4 = u+h*k3u;      v4 = v+h*k3v;
        k4u = v4;
        k4v = -om2*u4 + eps*(v4 - v4^3/3);
        u = u + h/6*(k1u+2*k2u+2*k3u+k4u);
        v = v + h/6*(k1v+2*k2v+2*k3v+k4v);
    end
    uRK(n) = u;
    vRK(n) = v;
end
ampRK = sqrt(uRK.^2 + (vRK/om).^2);
t = mts.t;

%% Figure 1: solution
figure('Name','Rayleigh: direct vs MTS solution');
subplot(2,1,1);
plot(t, uRK, t, mts.u, '--', 'LineWidth', 0.5);
xlabel('t'); ylabel('u(t)'); legend('direct (RK4)','MTS','Location','best');
title('Solution'); grid on;
subplot(2,1,2);
plot(t, uRK-mts.u, 'LineWidth', 0.5);
xlabel('t'); ylabel('difference'); title('Direct - MTS'); grid on;

%% Figure 2: amplitude
figure('Name','Rayleigh: direct vs MTS amplitude');
subplot(2,1,1);
plot(t, ampRK, t, mts.amp, '--', 'LineWidth', 1.5);
xlabel('t'); ylabel('amplitude'); legend('direct (RK4)','MTS','Location','best');
title('Amplitude'); grid on;
subplot(2,1,2);
plot(t, ampRK-mts.amp, 'LineWidth', 1.2);
xlabel('t'); ylabel('difference'); title('Direct - MTS'); grid on;

out = struct('t',t,'u',uRK,'udot',vRK,'amp',ampRK,'Dt_RK',Dt_RK);
end
