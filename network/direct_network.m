function out = direct_network(mts)
%DIRECT_NETWORK  Direct integration of the centred-difference recurrence
%   for the oscillator network on the L-shaped lattice (all 27 nodes), and
%   comparison with the MTS result.
%   mts = run_network();
%   out = direct_network(mts)
%
%   The parameters, the initial condition and the backbone settings are
%   taken from mts, so both computations start from the same data.
%
%   Produces three figures:
%     1. modal coordinates: direct and MTS, and their difference
%     2. backbone curves of modes 1-3: direct (dashed), MTS (markers)
%     3. absolute frequency error |omega_MTS - omega_direct|

par = mts.par;
h = par.Dt;
k = par.coupling;
C = par.C;
K = k*(C.'*C);
assert(h^2*max(eig(K)) < 4, 'The linear stencil is unstable.');
P = mts.PhiNodes;                       % nodal shapes of the modal coordinates
cosTheta = real(mts.muAll(2:2:end));    % cos(theta_m) for the linear map

%% Direct integration from the initial condition of run_network
uPrev = P*mts.q0;
uCurr = P*(cosTheta.*mts.q0);
q = zeros(par.N, par.T+1);
q(:,1) = P.'*uPrev;
q(:,2) = P.'*uCurr;
for n = 2:par.T
    uNext = step(uPrev, uCurr, C, K, k, par.eps, h);
    q(:,n+1) = P.'*uNext;
    uPrev = uCurr;
    uCurr = uNext;
end
t = mts.t;
shown = mts.spatialModes(max(abs(mts.q(mts.spatialModes,:)),[],2) > ...
    1e-6*max(abs(mts.q(:))));

%% Figure 1: modal coordinates, direct vs MTS
figure('Name','Network: direct vs MTS solution');
subplot(2,1,1);
plot(t, q(shown,:), 'LineWidth', 0.5); hold on;
set(gca,'ColorOrderIndex',1);
plot(t, mts.q(shown,:), '--', 'LineWidth', 0.5);
xlabel('t'); ylabel('q_j(t)'); grid on;
title('Modal coordinates: direct (solid), MTS (dashed)');
legend(arrayfun(@(j) sprintf('q_{%d}',j), shown, 'UniformOutput', false), ...
    'Location', 'best');
subplot(2,1,2);
plot(t, q(shown,:)-mts.q(shown,:), 'LineWidth', 0.5);
xlabel('t'); ylabel('difference'); title('Direct - MTS'); grid on;

%% Direct backbone curves
% Only mode m is excited; each column is one run at amplitude A(j).
% The frequency is taken from consecutive positive-going zero crossings
% of q_m over 0 <= t <= T*Dt.
bb = mts.backbone;
nA = numel(bb.A);
omegaDirect = zeros(numel(bb.modes), numel(bb.eps), nA);
for im = 1:numel(bb.modes)
    m = bb.modes(im);
    phi = P(:,m);
    for ie = 1:numel(bb.eps)
        uPrev = phi*bb.A;
        uCurr = cosTheta(m)*uPrev;
        qm = zeros(par.T+1, nA);
        qm(1,:) = phi.'*uPrev;
        qm(2,:) = phi.'*uCurr;
        for n = 2:par.T
            uNext = step(uPrev, uCurr, C, K, k, bb.eps(ie), h);
            qm(n+1,:) = phi.'*uNext;
            uPrev = uCurr;
            uCurr = uNext;
        end
        assert(all(isfinite(qm(:))), 'Nonfinite direct solution.');
        for j = 1:nA
            x = qm(:,j);
            idx = find(x(1:end-1) <= 0 & x(2:end) > 0);
            tCross = h*(idx-1 - x(idx)./(x(idx+1)-x(idx)));
            omegaDirect(im,ie,j) = 2*pi/mean(diff(tCross));
        end
    end
end
omegaError = abs(bb.omega-omegaDirect);

%% Figure 2: backbone curves, direct vs MTS
figure('Name','Network: backbone curves, direct vs MTS');
for im = 1:numel(bb.modes)
    subplot(1,numel(bb.modes),im);
    plot(squeeze(bb.omega(im,:,:)).', bb.A, '*', 'LineWidth', 1.2); hold on;
    set(gca,'ColorOrderIndex',1);
    plot(squeeze(omegaDirect(im,:,:)).', bb.A, '--', 'LineWidth', 1.2);
    xlabel(sprintf('\\omega_{%d}^{NL}', bb.modes(im)));
    ylabel('initial modal amplitude');
    title(sprintf('Network, mode %d: MTS (*), direct (--)', bb.modes(im))); grid on;
end
legend(arrayfun(@(e) sprintf('\\epsilon = %g',e), bb.eps, ...
    'UniformOutput', false), 'Location', 'best');

%% Figure 3: frequency error
figure('Name','Network: backbone frequency error');
for im = 1:numel(bb.modes)
    subplot(1,numel(bb.modes),im);
    semilogx(squeeze(omegaError(im,:,:)).', bb.A, '*-', 'LineWidth', 1.2);
    xlabel('|\omega_{MTS} - \omega_{direct}|'); ylabel('initial modal amplitude');
    title(sprintf('Network, mode %d: |\\omega_{MTS} - \\omega_{direct}|', bb.modes(im))); grid on;
end
legend(arrayfun(@(e) sprintf('\\epsilon = %g',e), bb.eps, ...
    'UniformOutput', false), 'Location', 'best');

out = struct('t',t,'q',q,'omegaDirect',omegaDirect,'omegaError',omegaError);
end

%% ------------------------------------------------------------------------
function uNext = step(uPrev, uCurr, C, K, k, ep, h)
% One step of the centred-difference recurrence (columns: independent runs)
force = -K*uCurr + (ep*k/6)*C.'*((C*uCurr).^3);
uNext = 2*uCurr - uPrev + h^2*force;
end
