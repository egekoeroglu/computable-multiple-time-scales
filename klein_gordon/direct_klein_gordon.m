function out = direct_klein_gordon(mts, makePlots)
%DIRECT_KLEIN_GORDON  Direct integration of the centred-difference
%   Klein-Gordon equation with weak Rayleigh nonlinearity, using all N
%   spatial modes, and comparison with the MTS result.
%   mts = run_klein_gordon(IC_id);
%   out = direct_klein_gordon(mts)
%   out = direct_klein_gordon(mts, false)   computes without plotting.
%
%   The parameters and the initial condition are taken from mts.par, so
%   both solutions start from the same data.
%
%   Produces two figures:
%     1. modal amplitudes sigma_j, j = 1..9: direct (solid), MTS (dashed)
%     2. solution at one node: direct, MTS and their difference

if nargin < 2, makePlots = true; end
par = mts.par;
N  = par.N;
h  = par.Dt;
dx = par.Dx;
ep = par.eps;
nt = par.T;
t  = (0:nt)*h;

%% Full spatial system
modes  = (1:N).';
lambda = 1 + 4/dx^2*sin(modes*pi/(2*(N+1))).^2;
assert(max(h^2*lambda) < 4, 'Linear stability requires Dt^2*lambda_max < 4.');
theta  = acos(1-h^2*lambda/2);
Phi    = sqrt(2/(N+1))*sin((1:N).'*modes.'*pi/(N+1));
weight = max(Phi,[],1).';
e = ones(N,1);
K = spdiags([-e,2*e,-e],-1:1,N,N)/dx^2 + speye(N);

%% Initial condition, as in the MTS code:  u(1) = u(0)
q0 = zeros(N,1);
for k = 1:size(par.IC,1)
    m = par.IC(k,1);
    q0(m) = q0(m) + par.IC(k,2)/(par.om(m)*weight(m));
end
uPrevious = Phi*q0;
uCurrent  = uPrevious;

%% Modal amplitudes of modes 1..9 from each state pair (u^n, u^{n+1})
exportModes  = (1:9).';
PhiExport    = Phi(:,exportModes);
weightExport = weight(exportModes);
muMinus      = exp(-1i*theta(exportModes));
denominator  = 2i*sin(theta(exportModes));
sigma = zeros(9,nt);
uNode = zeros(1,nt+1);
uNode(1:2) = [uPrevious(mts.xNode), uCurrent(mts.xNode)];

%% Scalar cubic  a*v + b*v^3 = rhs  at every grid point
a = 1-ep*h/2;
b = ep*h/6;
assert(a > 0, 'The unique-root formula requires eps*Dt < 2.');
rootScale = 2*sqrt(a/(3*b));
rhsScale  = (3/(2*a))*sqrt(3*b/a);

%% Integrate the centred-difference equation
for p = 1:nt
    qPrevious = PhiExport.'*uPrevious;
    qCurrent  = PhiExport.'*uCurrent;
    cPlus = (qCurrent-muMinus.*qPrevious)./denominator;
    sigma(:,p) = 2*weightExport.*abs(cPlus);
    if p == nt, break; end

    rhs = (uCurrent-uPrevious)/h - (h/2)*(K*uCurrent);
    v = rootScale*sinh(asinh(rhsScale*rhs)/3);     % unique real root
    uNext = uPrevious+2*h*v;
    assert(all(isfinite(uNext)), 'Nonfinite solution at step %d.', p+1);
    uPrevious = uCurrent;
    uCurrent  = uNext;
    uNode(p+2) = uCurrent(mts.xNode);
end
tSigma = t(1:nt);

if makePlots
%% Figure 1: modal amplitudes, direct vs MTS
figure('Name','Klein-Gordon: direct vs MTS amplitudes');
plot(tSigma, sigma, 'LineWidth', 1.2); hold on;
set(gca,'ColorOrderIndex',1);
plot(mts.t, mts.sigma, '--', 'LineWidth', 1.2);
xlabel('t'); ylabel('\sigma_j');
title('Modal amplitudes: direct (solid), MTS (dashed)'); grid on;
legend(arrayfun(@(k) sprintf('\\sigma_{%d}',k), exportModes, ...
    'UniformOutput', false), 'Location', 'eastoutside');

%% Figure 2: solution at one node, direct vs MTS
x = (1:N)*dx;
figure('Name','Klein-Gordon: direct vs MTS solution');
subplot(2,1,1);
plot(t, uNode, t, mts.uNode, '--', 'LineWidth', 0.3);
xlabel('t'); ylabel(sprintf('u(x=%.2f,t)', x(mts.xNode)));
legend('direct','MTS','Location','best');
title('Solution at one node'); grid on;
subplot(2,1,2);
plot(t, uNode-mts.uNode, 'LineWidth', 0.3);
xlabel('t'); ylabel('difference'); title('Direct - MTS'); grid on;
end

out = struct('t',t,'tSigma',tSigma,'sigma',sigma,'uNode',uNode);
end
