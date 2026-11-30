function res = phase_portrait_klein_gordon(ICs)
%PHASE_PORTRAIT_KLEIN_GORDON  Phase portrait of the Klein-Gordon example:
%   trajectories projected onto the first three modal amplitudes
%   (sigma_1, sigma_2, sigma_3), MTS (orange) and direct integration (blue),
%   with the equilibria marked (green: stable, red: unstable).
%   res = phase_portrait_klein_gordon()      all initial conditions
%   res = phase_portrait_klein_gordon(ICs)   only the IC numbers in ICs
%
%   Each initial condition is integrated up to t = 5000 with both the MTS
%   and the direct solver, so running all of them takes a while.

if nargin < 1
    ICs = [1 2 3 7 8 9 16:30];    % all initial conditions in run_klein_gordon
end

orange = [1 0.5 0];
blue   = [0 0 1];

res = struct('IC_id',{},'mts',{},'direct',{});
for k = 1:numel(ICs)
    fprintf('IC %d (%d of %d)\n', ICs(k), k, numel(ICs));
    mts = run_klein_gordon(ICs(k), false);
    dir = direct_klein_gordon(mts, false);
    [~,rows] = ismember(1:3, mts.spatialModes);
    res(k).IC_id  = ICs(k);
    res(k).mts    = mts.sigma(rows,:);
    res(k).direct = dir.sigma(1:3,:);
end

%% Figure
figure('Name','Klein-Gordon: phase portrait');
hold on;
for k = 1:numel(res)
    hm = plot3(res(k).mts(1,:), res(k).mts(2,:), res(k).mts(3,:), ...
        'Color', orange, 'LineWidth', 1.2);
    hd = plot3(res(k).direct(1,:), res(k).direct(2,:), res(k).direct(3,:), ...
        'Color', blue, 'LineWidth', 1.2);
end

% Equilibria, as in the paper
s = @(n,k) 4./(sqrt(k)*sqrt(1+pi^2*n.^2));
stable   = [s(1,3) 0 0; 0 s(2,3) 0; 0 0 s(3,3)];
unstable = [0 0 0;
            s(1,7) s(2,7) 0;
            s(1,7) 0 s(3,7);
            0 s(2,7) s(3,7);
            s(1,11) s(2,11) s(3,11)];
hs = plot3(stable(:,1), stable(:,2), stable(:,3), 'o', ...
    'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
hu = plot3(unstable(:,1), unstable(:,2), unstable(:,3), 'o', ...
    'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'MarkerSize', 6);

xlabel('\sigma_1'); ylabel('\sigma_2'); zlabel('\sigma_3');
title('Klein-Gordon: phase portrait, MTS and direct');
legend([hm hd hs hu], {'MTS','direct','stable equilibria','unstable equilibria'}, ...
    'Location', 'northeast');
grid on; view(135, 25);
xlim([0 inf]); ylim([0 inf]); zlim([0 inf]);
end
