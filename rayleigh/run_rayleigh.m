function out = run_rayleigh(IC_no)
%RUN_RAYLEIGH  Continuous MTS for the Rayleigh oscillator.
%   out = run_rayleigh(IC_no)   with IC_no = 1..4 (default 4).
%
%   Produces four figures:
%     1. eigenvalues and eigenvectors of the first-order linear operator
%     2. modal decomposition of the initial condition
%     3. integration of the slow modal amplitudes
%     4. reconstruction of the solution over the full time interval

if nargin < 1, IC_no = 4; end

%% Parameters
eps = 0.01;
om  = pi;
Dt  = 0.01;
tspan = [0, 800];
t = (tspan(1):Dt:tspan(end)).';

IC = [0.1 0.5 1 1.5];
initial_amp   = IC(IC_no);
initial_phase = pi/4;

%% Linear first-order operator A for w = [u; du/dt]
A = [0 1; -om^2 0];
[R, Mu] = eig(A);
mu = diag(Mu);
[~, ix] = sort(imag(mu), 'descend');     % mu_1 = +i om, mu_2 = -i om
mu = mu(ix);
R  = R(:, ix);
R  = R ./ R(1,:);                        % r_k = [1; mu_k]
L  = inv(R);                             % rows are left eigenvectors l_k

%% Initial modal amplitudes:  u_0 = c1 + c2
c0 = [initial_amp/2 * exp( 1i*initial_phase);
      initial_amp/2 * exp(-1i*initial_phase)];
w0 = real(R*c0);                         % initial state [u_0; du/dt(0)]

%% Slow system (slow time t1 = eps t)
t1  = eps*t;
rhs = @(t1,c) [ ...
    0.5*c(1)*(1 - om^2*c(1)*c(2));
    0.5*c(2)*(1 - om^2*c(1)*c(2)) ];
[~, c] = ode45(rhs, t1, c0);
c1 = c(:,1);
c2 = c(:,2);

amp   = 2*abs(c1);
alpha = unwrap(angle(c1));

%% Leading-order reconstruction
u    = real(c1.*exp(1i*om*t) + c2.*exp(-1i*om*t));
udot = real(1i*om*c1.*exp(1i*om*t) - 1i*om*c2.*exp(-1i*om*t));

%% Figure 1: eigenvalues and eigenvectors
figure('Name','Rayleigh: spectrum');
subplot(1,2,1);
plot(real(mu), imag(mu), 'o', 'MarkerSize', 8, 'LineWidth', 1.5);
text(real(mu)+0.2, imag(mu), {'\mu_1','\mu_2'});
xlabel('Re \mu'); ylabel('Im \mu'); title('Eigenvalues of A');
axis([-2 2 -1.5*om 1.5*om]); grid on;
subplot(1,2,2);
plot(1:4, real(R(:)), '*', 1:4, imag(R(:)), '*', 'LineWidth', 1.2);
xlim([0.5 4.5]); set(gca, 'XTick', 1:4, 'XTickLabel', {'r_1(1)','r_1(2)','r_2(1)','r_2(2)'});
legend('Re','Im','Location','best'); title('Eigenvectors r_k'); grid on;

%% Figure 2: initial condition in modal form
figure('Name','Rayleigh: initial condition');
subplot(1,2,1);
plot(1:2, abs(c0), '*', 1:2, angle(c0), '*', 'LineWidth', 1.2);
xlim([0.5 2.5]); set(gca, 'XTick', 1:2, 'XTickLabel', {'c_1(0)','c_2(0)'});
legend('|c_k(0)|','arg c_k(0)','Location','best');
title('Initial modal amplitudes'); grid on;
subplot(1,2,2);
tl = linspace(0, 2*pi/om, 200);
wl = real(R*(c0.*exp(mu*tl)));           % linear modal orbit through w_0
plot(wl(1,:), wl(2,:), 'LineWidth', 1.2); hold on;
plot(w0(1), w0(2), 'ro', 'MarkerFaceColor', 'r');
xlabel('u'); ylabel('du/dt'); title('Initial state w_0 = R c(0)');
legend('linear modal orbit','w_0','Location','best'); grid on; axis equal;

%% Figure 3: slow modal integration
figure('Name','Rayleigh: slow modal integration');
subplot(2,1,1);
plot(t, amp, 'LineWidth', 2); grid on;
xlabel('t'); ylabel('2|c_1|'); title('Slow amplitude');
subplot(2,1,2);
plot(t, alpha, 'LineWidth', 2); grid on;
xlabel('t'); ylabel('arg c_1'); title('Slow phase');

%% Figure 4: reconstruction over the full time interval
figure('Name','Rayleigh: reconstruction');
subplot(2,1,1);
plot(t, u, 'LineWidth', 0.5); hold on;
plot(t, amp, 'r', t, -amp, 'r', 'LineWidth', 1.5); grid on;
xlabel('t'); ylabel('u(t)'); title('Leading-order MTS solution');
subplot(2,1,2);
plot(u, udot, 'LineWidth', 0.5); grid on;
xlabel('u'); ylabel('du/dt'); title('Phase portrait');

par = struct('eps',eps,'om',om,'Dt',Dt,'tspan',tspan, ...
    'initial_amp',initial_amp,'initial_phase',initial_phase);
out = struct('par',par,'t',t,'mu',mu,'R',R,'L',L,'c0',c0,'c',c, ...
    'amp',amp,'alpha',alpha,'u',u,'udot',udot);
end
