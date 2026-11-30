function out = run_network()
%RUN_NETWORK  Discrete MTS on the master set for the weakly nonlinear
%   oscillator network on an L-shaped lattice (central differences in time).
%   out = run_network()
%   The initial condition is set in par.IC below.
%
%   Produces five figures:
%     1. eigenvalues and eigenvectors (spatial and first-order level)
%     2. modal content of the initial condition
%     3. integration of the slow modal amplitudes on the master set
%     4. reconstruction of the solution over the full time interval
%     5. backbone curves of modes 1-3 for several values of eps

%% Parameters
% Initial condition, rows: [spatial mode number, initial modal amplitude]
par.IC = [1, 1.0 ; 2, 0.8 ; 3, 0.6];
par.coupling = 10;
par.d   = 0;
par.eps = 0.01;
par.Dt  = 0.01;
par.T   = round(100/par.Dt);
par.kappa      = 0.01;                   % detuned-resonance parameter
par.tolPure    = 1e-8;
par.tolDetuned = max(par.tolPure, par.kappa*par.eps);
par.gamma      = par.tolDetuned;         % master-set closure
par.C1 = -(par.eps*par.d*par.Dt/2);
par.C3 = par.eps*par.coupling*par.Dt^2/6;

% Backbone curves: single-mode excitation of each mode in bb.modes
bb.modes = 1:3;
bb.eps   = [0.005 0.01 0.02 0.05 0.1 0.2];
bb.A     = [0.1 0.25 0.5 0.75 1 1.5 2 2.5 3 3.5 4 4.5 5];

%% L-shaped lattice and incidence matrix
id = zeros(6,6); Nn = 0; xy = zeros(0,2);
for jj = 1:6
    for ii = 1:6
        if ~(ii >= 4 && jj >= 4), Nn = Nn+1; id(jj,ii) = Nn; xy(Nn,:) = [ii jj]; end
    end
end
edges = [];
for jj = 1:6
    for ii = 1:6
        node = id(jj,ii); if node == 0, continue; end
        if ii < 6 && id(jj,ii+1) ~= 0, edges(end+1,:) = [node, id(jj,ii+1)]; end %#ok<AGROW>
        if jj < 6 && id(jj+1,ii) ~= 0, edges(end+1,:) = [node, id(jj+1,ii)]; end %#ok<AGROW>
    end
end
C = zeros(size(edges,1),Nn);
for e = 1:size(edges,1), C(e,edges(e,1)) = 1; C(e,edges(e,2)) = -1; end
par.C = C; par.N = Nn-1; par.E = size(C,1);

%% Spatial problem and first-order level
mat  = make_K(par);
mat2 = make_A2(mat, par);
muAll = diag(mat2.M);
lambda = diag(mat.Lm);

%% Master set
excited = unique(par.IC(par.IC(:,2) ~= 0,1));
M0 = sort([2*excited-1; 2*excited]).';
[M, ~] = closure(muAll, M0, par.gamma);
spatialModes = unique(ceil(M/2));
fprintf('Master set: %d/%d components, spatial modes: %s\n', ...
    numel(M), numel(muAll), mat2str(spatialModes));
terms = make_terms(M, muAll, mat2, par);

%% Initial condition: q_m(0) = A_m, q_m(1) = A_m cos(arg mu_m^+)
q0 = zeros(par.N,1); q1 = q0;
for k = 1:size(par.IC,1)
    m = par.IC(k,1);
    q0(m) = par.IC(k,2);
    q1(m) = par.IC(k,2)*cos(angle(muAll(2*m)));
end
c0 = mat2.LT(M,:)*[q0; q1];

%% Slow integration on the master set
ns = numel(M);
c = zeros(ns, par.T+1);
c(:,1) = c0;
for n = 0:par.T-1
    cn  = c(:,n+1);
    mon = cn(terms.inputs(:,1)).*cn(terms.inputs(:,2)).*cn(terms.inputs(:,3));
    H   = terms.sum*(exp(terms.exponent*par.eps*n).*mon);
    c(:,n+2) = (1+par.C1)*cn + par.C3*(H./mat2.D(M));
end
t = (0:par.T)*par.Dt;

[~, minusRows] = ismember(2*spatialModes-1, M);
amp = 2*mat.weight(spatialModes).*abs(c(minusRows,:));
[~, plusRows] = ismember(2*spatialModes, M);
beta = unwrap(angle(c(plusRows,:)), [], 2);         % slow phase arg(c_m^+)

%% Leading-order reconstruction
% [q_n; q_{n+1}] = sum_a r_a mu_a^n c_a(n),  nodal displacement = Phi_r q_n
mu = muAll(M);
fast = c .* (mu.^(0:par.T));
y = real(mat2.R(:,M)*fast);
q = y(1:par.N,:);
uNodes = mat.Phi_r*mat.Phi*q;

%% Figure 1: eigenvalues and eigenvectors
figure('Name','Network: spectrum');
subplot(2,4,1:2);
plot(1:par.N, lambda, 'k.', spatialModes, lambda(spatialModes), 'ro', 'LineWidth', 1.2);
xlabel('j'); ylabel('\lambda_j'); title('Spatial eigenvalues'); grid on;
legend('all','master set','Location','northwest');
subplot(2,4,3:4);
plot(real(muAll), imag(muAll), 'k.', real(mu), imag(mu), 'ro', 'LineWidth', 1.2);
hold on; tc = linspace(0,2*pi,400); plot(cos(tc), sin(tc), ':');
axis equal; xlabel('Re \mu'); ylabel('Im \mu');
title('Eigenvalues \mu of the linear map'); grid on;
nShow = min(4, numel(spatialModes));
for k = 1:nShow
    subplot(2,4,4+k);
    lattice_plot(xy, edges, mat.Phi_r*mat.Phi(:,spatialModes(k)));
    title(sprintf('\\phi_{%d}, \\lambda = %.2f', spatialModes(k), lambda(spatialModes(k))));
end

%% Figure 2: initial condition in modal form
figure('Name','Network: initial condition');
subplot(1,2,1);
plot(1:par.N, q0, '*', 'LineWidth', 1.2); xlabel('j'); ylabel('q_j(0)');
title('Initial modal amplitudes'); grid on;
subplot(1,2,2);
lattice_plot(xy, edges, mat.Phi_r*mat.Phi*q0);
title('Initial nodal displacement');

%% Figure 3: slow modal integration (log scale, all retained modes)
figure('Name','Network: slow modal integration');
subplot(2,1,1);
semilogy(t, amp, 'LineWidth', 1.2);
ylim([1e-12 2]*max(amp(:)));
xlabel('t'); ylabel('modal amplitude');
title('Slow modal amplitudes on the master set'); grid on;
shown = find(max(amp,[],2) > 1e-6*max(amp(:)));   % legend: visible modes only
h = get(gca,'Children'); h = flipud(h(:));
legend(h(shown), arrayfun(@(k) sprintf('mode %d',k), spatialModes(shown), ...
    'UniformOutput', false), 'Location', 'best');
subplot(2,1,2);
plot(t, beta(shown,:), 'LineWidth', 1.2);
xlabel('t'); ylabel('\beta_m'); title('Slow modal phases on the master set'); grid on;
legend(arrayfun(@(k) sprintf('\\beta_{%d}',k), spatialModes(shown), ...
    'UniformOutput', false), 'Location', 'best');

%% Figure 4: reconstruction over the full time interval
figure('Name','Network: reconstruction');
subplot(2,1,1);
plot(t, q(spatialModes(shown),:), 'LineWidth', 0.5);
xlabel('t'); ylabel('q_j(t)'); title('Leading-order modal coordinates'); grid on;
legend(arrayfun(@(k) sprintf('q_{%d}',k), spatialModes(shown), ...
    'UniformOutput', false), 'Location', 'best');
subplot(2,1,2);
[~, nodeIx] = max(abs(mat.Phi_r*mat.Phi*q0));
plot(t, uNodes(nodeIx,:), 'LineWidth', 0.5);
xlabel('t'); ylabel(sprintf('u_{%d}(t)', nodeIx));
title('Leading-order MTS solution at one node'); grid on;

%% Backbone curves
% For each eps and mode m, start from q_m(0) = A only, integrate the slow
% system on the master set of m, and take the nonlinear frequency from the
% mean drift of arg c_m^+ over 0 <= t <= T*Dt.
bb.omega = zeros(numel(bb.modes), numel(bb.eps), numel(bb.A));
bb.omegaLinear = angle(muAll(2*bb.modes))/par.Dt;
for ie = 1:numel(bb.eps)
    p = par;
    p.eps = bb.eps(ie);
    p.tolDetuned = max(p.tolPure, p.kappa*p.eps);
    p.gamma = p.tolDetuned;
    p.C1 = -(p.eps*p.d*p.Dt/2);
    p.C3 = p.eps*p.coupling*p.Dt^2/6;
    for im = 1:numel(bb.modes)
        bb.omega(im,ie,:) = backbone(bb.modes(im), bb.A, muAll, mat2, p);
    end
end

%% Figure 5: backbone curves
figure('Name','Network: backbone curves');
for im = 1:numel(bb.modes)
    subplot(1,numel(bb.modes),im);
    plot(squeeze(bb.omega(im,:,:)).', bb.A, '*-', 'LineWidth', 1.2);
    hold on;
    plot(bb.omegaLinear(im)*[1 1], [0 max(bb.A)], 'k:');
    xlabel(sprintf('\\omega_{%d}^{NL}', bb.modes(im))); ylabel('initial modal amplitude');
    title(sprintf('Network, mode %d: backbone, MTS only', bb.modes(im))); grid on;
end
legend([arrayfun(@(e) sprintf('\\epsilon = %g',e), bb.eps, ...
    'UniformOutput', false), {'linear'}], 'Location', 'best');

out = struct('par',par,'t',t,'lambda',lambda,'muAll',muAll,'M',M, ...
    'spatialModes',spatialModes,'q0',q0,'c0',c0,'c',c,'amp',amp,'beta',beta, ...
    'q',q,'uNodes',uNodes,'xy',xy,'edges',edges, ...
    'PhiNodes',mat.Phi_r*mat.Phi,'backbone',bb);
end

%% ------------------------------------------------------------------------
function omega = backbone(mode, A, muAll, mat2, par)
% Nonlinear frequency of mode `mode` for each initial amplitude in A.
% All amplitudes are integrated at once (one column per amplitude).
[M, ~] = closure(muAll, [2*mode-1, 2*mode], par.gamma);
terms = make_terms(M, muAll, mat2, par);
theta = angle(muAll(2*mode));
nA = numel(A);
q0 = zeros(par.N, nA); q1 = q0;
q0(mode,:) = A; q1(mode,:) = A*cos(theta);
c = mat2.LT(M,:)*[q0; q1];
pos = find(M == 2*mode);
phaseSum = zeros(1, nA);
D = mat2.D(M);
for n = 0:par.T-1
    mon  = c(terms.inputs(:,1),:).*c(terms.inputs(:,2),:).*c(terms.inputs(:,3),:);
    H    = terms.sum*(exp(terms.exponent*par.eps*n).*mon);
    next = (1+par.C1)*c + par.C3*(H./D);
    phaseSum = phaseSum + angle(next(pos,:).*conj(c(pos,:)));
    c = next;
end
omega = theta/par.Dt + phaseSum/(par.T*par.Dt);
end

%% ------------------------------------------------------------------------
function lattice_plot(xy, edges, values)
hold on;
for e = 1:size(edges,1)
    plot3(xy(edges(e,:),1), xy(edges(e,:),2), values(edges(e,:)), ...
        'Color', [0.6 0.6 0.6]);
end
scatter3(xy(:,1), xy(:,2), values, 25, values, 'filled');
view(-35, 30); grid on; axis tight;
xlabel('x'); ylabel('y'); zlabel('u');
end

function [M, minOmitted] = closure(mu, initial, cutoff)
M = sort(initial(:).'); d = numel(mu);
while true
    [j,k,l] = ndgrid(M,M,M);
    products = mu(j(:)).*mu(k(:)).*mu(l(:));
    additions = []; minOmitted = Inf;
    for target = setdiff(1:d, M)
        res = min(abs(products/mu(target)-1));
        minOmitted = min(minOmitted, res);
        if res <= cutoff, additions(end+1) = target; end %#ok<AGROW>
    end
    if isempty(additions), break; end
    partners = additions + 2*mod(additions,2)-1;
    M = sort(unique([M, additions, partners]));
end
end

function terms = make_terms(M, mu, mat2, par)
% Symmetric triples; multiplicities preserve all ordered cubic products.
ns = numel(M); tri = zeros(ns*(ns+1)*(ns+2)/6,4); row = 0;
for j = 1:ns
    for k = j:ns
        for l = k:ns
            row = row+1;
            if j == l, mult = 1; elseif j == k || k == l, mult = 3; else, mult = 6; end
            tri(row,:) = [j k l mult];
        end
    end
end
products = mu(M(tri(:,1))).*mu(M(tri(:,2))).*mu(M(tri(:,3)));
terms.inputs = zeros(0,3); outputs = []; terms.coeff = []; terms.exponent = [];
for it = 1:ns
    rho = products/mu(M(it)); mismatch = abs(rho-1);
    keep = mismatch <= par.tolDetuned;
    ix = tri(keep,:); rh = rho(keep); det = mismatch(keep) > par.tolPure;
    if isempty(ix), continue; end
    g = M(ix(:,1:3));
    if size(g,2) ~= 3, g = reshape(g, [], 3); end
    pr = mat2.H_3(:,g(:,1)).*mat2.H_3(:,g(:,2)).*mat2.H_3(:,g(:,3));
    coeff = ix(:,4).*(mat2.Q_3(M(it),:)*pr).';
    exponent = zeros(size(rh));
    exponent(det) = 1i*angle(rh(det))/par.eps;
    terms.inputs   = [terms.inputs; ix(:,1:3)];
    outputs        = [outputs; repmat(it,size(ix,1),1)]; %#ok<AGROW>
    terms.coeff    = [terms.coeff; coeff];
    terms.exponent = [terms.exponent; exponent];
end
terms.sum = sparse(outputs, (1:numel(terms.coeff)).', terms.coeff, ns, numel(terms.coeff));
end

function mat = make_K(par)
[Phi, lambda] = eig(par.coupling*(par.C'*par.C), 'vector');
[lambda, ind] = sort(real(lambda));
Phi = Phi(:,ind);
mat.Phi_r    = Phi(:,2:end);              % remove the zero (gauge) mode
mat.Lambda_r = diag(lambda(2:end));
mat.O = zeros(par.N); mat.I = eye(par.N);
mat.C_r = par.C*mat.Phi_r;
mat.K = mat.Lambda_r;
[mat.Phi, mat.Lm] = eig(mat.K);
for k = 1:size(mat.Phi,2)
    if mat.Phi(1,k) < 0, mat.Phi(:,k) = -mat.Phi(:,k); end
end
mat.weight = max(mat.Phi,[],1)';
end

function mat2 = make_A2(mat, par)
mat2.A = [mat.O, mat.I; -mat.I, 2*mat.I-par.Dt^2*mat.K];
E21 = [mat.O, mat.O; mat.I, mat.O];
mat2.I = eye(2*par.N);
mat2.B = E21*(mat2.A^2-mat2.I);
b = par.Dt^2*diag(mat.Lm)-2;
tmp = sqrt(complex(b.^2-4));
mu1 = -b/2-tmp/2;
mu2 = -b/2+tmp/2;
mu = zeros(2*par.N,1);
mu(1:2:end) = mu1; mu(2:2:end) = mu2;
mat2.M = diag(mu);
mat2.R = zeros(2*par.N);
mat2.R(:,1:2:end) = [mat.Phi; mat.Phi*diag(mu1)];
mat2.R(:,2:2:end) = [mat.Phi; mat.Phi*diag(mu2)];
mat2.LT = mat2.R\eye(2*par.N);
C_0_3 = [zeros(par.N,par.E); mat.C_r'];
C_3   = [mat.C_r, zeros(par.E,par.N)]*mat2.A;
mat2.H_3 = C_3*mat2.R;
mat2.Q_3 = mat2.LT*C_0_3;
H_1 = mat2.B*mat2.R;
Q_1 = mat2.LT*H_1;
mat2.D = diag(Q_1);
end
