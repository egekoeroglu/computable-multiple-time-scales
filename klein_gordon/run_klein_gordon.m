function out = run_klein_gordon(IC_id, makePlots)
%RUN_KLEIN_GORDON  Discrete MTS on the master set for the Klein-Gordon
%   equation with weak Rayleigh nonlinearity (central differences in
%   space and time).
%   out = run_klein_gordon(IC_id)   with IC_id one of the initial
%   conditions in make_parameters below (default 8). The numbering is that
%   of the paper; numbers not shown in the paper are left empty.
%   out = run_klein_gordon(IC_id, false)   computes without plotting.
%
%   Produces four figures:
%     1. eigenvalues and eigenvectors (spatial and first-order level)
%     2. modal content of the initial condition
%     3. integration of the slow modal amplitudes on the master set
%     4. reconstruction of the solution over the full time interval

if nargin < 1, IC_id = 8; end
if nargin < 2, makePlots = true; end
par = make_parameters(IC_id);

% Resonance thresholds
tolP  = par.eps^4;      % pure resonance
tolD  = par.eps^2;      % detuned resonance
gamma = tolD;           % master-set closure

%% Spatial problem: eigenvalues lambda_j and eigenvectors phi_j
N = par.N;
x = (1:N).'*par.Dx;
j = (1:N).';
lambda = 1 + 4/par.Dx^2*sin(j*pi/(2*(N+1))).^2;
PhiAll = sqrt(2/(N+1))*sin((1:N).'*(1:N)*pi/(N+1));

%% First-order level: eigenvalues mu of the linear map
z = par.Dt^2*lambda;
assert(all(z > 0 & z < 4), 'Require 0 < Dt^2*lambda_j < 4.');
theta = acos(1-z/2);
muAll = zeros(2*N,1);
muAll(1:2:end) = exp(-1i*theta);
muAll(2:2:end) = exp( 1i*theta);

%% Master set
excited = unique(par.IC(par.IC(:,2) ~= 0,1));
M0 = sort([2*excited-1; 2*excited]);
M  = closure(muAll, M0, gamma);
spatialModes = unique(ceil(M/2));
fprintf('Master set: %d/%d components, spatial modes: %s\n', ...
    numel(M), 2*N, mat2str(spatialModes.'));

Phi    = PhiAll(:,spatialModes);
weight = max(Phi,[],1).';
mu     = muAll(M);
ns = numel(M);
nm = numel(spatialModes);
omega = par.om(spatialModes);

[~,localSpatial] = ismember(ceil(M/2), spatialModes);
phiColumns = Phi(:,localSpatial);
Hbottom  = phiColumns .* (mu.'.^2-1);
LTbottom = zeros(ns,N);
for a = 1:ns
    gi = M(a);
    partner = gi + 2*mod(gi,2)-1;
    LTbottom(a,:) = phiColumns(:,a).'/(muAll(gi)-muAll(partner));
end

%% Initial condition:  u(0) = sum amp*phi/(om*weight),  u(1) = u(0)
q0 = zeros(nm,1);
for k = 1:size(par.IC,1)
    if par.IC(k,2) == 0, continue; end
    m = find(spatialModes == par.IC(k,1),1);
    q0(m) = q0(m) + par.IC(k,2)/(omega(m)*weight(m));
end
c0 = zeros(ns,1);
for a = 1:ns
    gi = M(a);
    partner = gi + 2*mod(gi,2)-1;
    c0(a) = (1-muAll(partner))*q0(localSpatial(a))/(muAll(gi)-muAll(partner));
end

%% Retained cubic interactions
triples = symmetric_triples(ns);
rhoProducts = mu(triples(:,1)).*mu(triples(:,2)).*mu(triples(:,3));
interactions = cell(ns,1);
for a = 1:ns
    rho = rhoProducts/mu(a);
    mismatch = abs(rho-1);
    keep = mismatch < tolD;
    tri = triples(keep,:);
    coeff = zeros(size(tri,1),1);
    for k = 1:size(tri,1)
        sp = Hbottom(:,tri(k,1)).*Hbottom(:,tri(k,2)).*Hbottom(:,tri(k,3));
        coeff(k) = tri(k,4)*(LTbottom(a,:)*sp);
    end
    exponent = zeros(size(tri,1),1);
    detuned  = mismatch(keep) >= tolP;
    rhoKept  = rho(keep);
    exponent(detuned) = (rhoKept(detuned)-1)/par.eps;
    interactions{a} = struct('indices',tri(:,1:3),'coeff',coeff, ...
        'exponent',exponent);
end

%% Slow integration on the master set
c = zeros(ns,par.T+1);
c(:,1) = c0;
for n = 1:par.T
    cn = c(:,n);
    slowTime = par.eps*(n-1);
    nonlinear = zeros(ns,1);
    for a = 1:ns
        d  = interactions{a};
        ix = d.indices;
        nonlinear(a) = sum(d.coeff.*exp(d.exponent*slowTime) .* ...
            cn(ix(:,1)).*cn(ix(:,2)).*cn(ix(:,3)));
    end
    c(:,n+1) = (1+par.C1)*cn + par.C2*(nonlinear./mu);
end
t = (0:par.T)*par.Dt;

[~,plusRows] = ismember(2*spatialModes, M);
sigma = 2*abs(c(plusRows,:)).*weight;

%% Leading-order reconstruction
% u_n = sum_a phi_a mu_a^n c_a(n)
xNode = round(0.25*(N+1));                       % node used for the time trace
uNode = zeros(1,par.T+1);
for a = 1:ns
    uNode = uNode + Phi(xNode,localSpatial(a))*(mu(a).^(0:par.T)).*c(a,:);
end
uNode = real(uNode);

nWin = min(par.T+1, round(10/par.Dt)+1);         % window [0,10] for u(x,t)
fastModal = zeros(nm,nWin);
for a = 1:ns
    fastModal(localSpatial(a),:) = fastModal(localSpatial(a),:) + ...
        (mu(a).^(0:nWin-1)).*c(a,1:nWin);
end
uWin = real(Phi*fastModal);

if makePlots
%% Figure 1: eigenvalues and eigenvectors
figure('Name','Klein-Gordon: spectrum');
subplot(2,2,1);
plot(j, lambda, 'k.', spatialModes, lambda(spatialModes), 'ro', 'LineWidth', 1.2);
xlabel('j'); ylabel('\lambda_j'); title('Spatial eigenvalues'); grid on;
legend('all','master set','Location','northwest');
subplot(2,2,2);
plot(real(muAll), imag(muAll), 'k.', real(mu), imag(mu), 'ro', 'LineWidth', 1.2);
hold on; tc = linspace(0,2*pi,400); plot(cos(tc), sin(tc), ':');
axis equal; xlabel('Re \mu'); ylabel('Im \mu');
title('Eigenvalues \mu of the linear map'); grid on;
subplot(2,2,[3 4]);
plot([0; x; 1], [zeros(1,nm); Phi; zeros(1,nm)], 'LineWidth', 1.2);
xlabel('x'); ylabel('\phi_j'); title('Eigenvectors of the master set'); grid on;
legend(arrayfun(@(k) sprintf('\\phi_{%d}',k), spatialModes, ...
    'UniformOutput', false), 'Location', 'eastoutside');

%% Figure 2: initial condition in modal form
figure('Name','Klein-Gordon: initial condition');
subplot(1,2,1);
qAll = zeros(N,1); qAll(spatialModes) = q0;
plot(j, qAll, '*', 'MarkerFaceColor', 'auto', 'LineWidth', 1.2); xlim([0 max(spatialModes)+3]);
xlabel('j'); ylabel('q_j(0)'); title('Initial modal amplitudes'); grid on;
subplot(1,2,2);
plot([0; x; 1], [0; Phi*q0; 0], 'k', 'LineWidth', 2); hold on;
active = find(q0 ~= 0);
plot([0; x; 1], [zeros(1,numel(active)); Phi(:,active).*q0(active).'; ...
    zeros(1,numel(active))], '--');
xlabel('x'); ylabel('u(x,0)'); title('Initial displacement and modal parts');
legend([{'u(x,0)'}, arrayfun(@(k) sprintf('q_{%d}\\phi_{%d}',k,k), ...
    spatialModes(active).', 'UniformOutput', false)], 'Location', 'best');
grid on;

%% Figure 3: slow modal integration
figure('Name','Klein-Gordon: slow modal integration');
plot(t, sigma, 'LineWidth', 1.5);
xlabel('t'); ylabel('\sigma_j'); title('Slow modal amplitudes on the master set');
legend(arrayfun(@(k) sprintf('\\sigma_{%d}',k), spatialModes, ...
    'UniformOutput', false), 'Location', 'eastoutside'); grid on;

%% Figure 4: reconstruction over the full time interval
figure('Name','Klein-Gordon: reconstruction');
subplot(2,1,1);
plot(t, uNode, 'LineWidth', 0.3);
xlabel('t'); ylabel(sprintf('u(x=%.2f,t)', x(xNode)));
title('Leading-order MTS solution'); grid on;
subplot(2,1,2);
step = max(1, round(nWin/200));
surf(t(1:step:nWin), [0; x; 1], [zeros(1,numel(1:step:nWin)); ...
    uWin(:,1:step:nWin); zeros(1,numel(1:step:nWin))], 'EdgeColor', 'none');
xlabel('t'); ylabel('x'); zlabel('u'); title('u(x,t) on t \in [0,10]'); view(30,40);
end

out = struct('par',par,'t',t,'lambda',lambda,'muAll',muAll,'M',M, ...
    'spatialModes',spatialModes,'Phi',Phi,'mu',mu,'q0',q0,'c0',c0, ...
    'c',c,'sigma',sigma,'xNode',xNode,'uNode',uNode,'uWin',uWin);
end

%% ------------------------------------------------------------------------
function par = make_parameters(IC_id)
eps = 0.01;
c = 0.1;
% Initial conditions: [spatial mode number, initial amplitude]
% Numbered as in the paper; the numbers in between are not used.
ICs = cell(30,1);
ICs{1}  = [1, 2.5+3*c   ; 2, 2.5+eps   ; 3, 2.5+2*eps];
ICs{2}  = [1, 2.5+2*eps ; 2, 2.5+3*c   ; 3, 2.5+eps];
ICs{3}  = [1, 2.5+eps   ; 2, 2.5+2*eps ; 3, 2.5+3*c];

ICs{7}  = [1, c         ; 2, c+eps     ; 3, eps*2];
ICs{8}  = [1, 2*eps     ; 2, c         ; 3, c+eps];
ICs{9}  = [1, c+eps     ; 2, 2*eps     ; 3, c];

ICs{16} = [1, c+eps     ; 2, c         ; 3, eps*2];
ICs{17} = [1, 2*eps     ; 2, c+eps     ; 3, c];
ICs{18} = [1, c         ; 2, 2*eps     ; 3, c+eps];
ICs{19} = [1, 5.0+c     ; 2, 5.0       ; 3, eps];
ICs{20} = [1, 5.0       ; 2, 5.0+c     ; 3, eps];
ICs{21} = [1, 5.0+c     ; 2, eps       ; 3, 5.0];
ICs{22} = [1, 5.0       ; 2, eps       ; 3, 5.0+c+2*eps];
ICs{23} = [1, eps       ; 2, 5.0+3*c   ; 3, 5.0];
ICs{24} = [1, eps       ; 2, 5.0       ; 3, 5.0+c];
ICs{25} = [1, 5.0       ; 2, 2.5       ; 3, eps];
ICs{26} = [1, 2.5       ; 2, 5.0       ; 3, eps];
ICs{27} = [1, 5.0       ; 2, eps       ; 3, 2.5];
ICs{28} = [1, 2.5       ; 2, eps       ; 3, 5.0];
ICs{29} = [1, eps       ; 2, 2.5       ; 3, 5.0];
ICs{30} = [1, eps       ; 2, 5.0       ; 3, 2.5];
usedICs = find(~cellfun(@isempty, ICs)).';
assert(IC_id >= 1 && IC_id <= numel(ICs) && ~isempty(ICs{IC_id}), ...
    'IC %d is not used. Choose one of: %s', IC_id, mat2str(usedICs));
par.IC  = ICs{IC_id};
par.IC_id = IC_id;
par.usedICs = usedICs;
par.eps = eps;
par.Dt  = 0.01;
par.T   = round(5000/par.Dt);
par.Nx  = 50;
par.Dx  = 1/par.Nx;
par.N   = par.Nx-1;
lm      = @(k) 1+4/par.Dx^2*sin(k*pi*par.Dx/2).^2;
par.om  = @(k) acos(1-0.5*par.Dt^2*lm(k))/par.Dt;
par.C1  = par.eps*par.Dt/2;
par.C2  = -par.eps/(24*par.Dt);
end

function M = closure(mu, M0, gamma)
M = unique(M0(:));
while true
    outside = setdiff((1:numel(mu)).', M);
    if isempty(outside), return; end
    tri = symmetric_triples(numel(M));
    act = mu(M);
    products = [act; act(tri(:,1)).*act(tri(:,2)).*act(tri(:,3))];
    add = false(size(outside));
    for k = 1:numel(outside)
        add(k) = any(abs(products-mu(outside(k))) < gamma);
    end
    newIx = outside(add);
    if isempty(newIx), return; end
    partners = newIx + 2*mod(newIx,2)-1;
    M = unique([M; newIx; partners]);
end
end

function triples = symmetric_triples(n)
% Rows [j k l multiplicity]
triples = zeros(n*(n+1)*(n+2)/6,4);
row = 0;
for j = 1:n
    for k = j:n
        for l = k:n
            row = row+1;
            if j == l,               mult = 1;
            elseif j == k || k == l, mult = 3;
            else,                    mult = 6;
            end
            triples(row,:) = [j k l mult];
        end
    end
end
end
