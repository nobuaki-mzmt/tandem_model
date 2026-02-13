clc; clear; close all;

%% Parameters (edit as needed)
% alpha  = 0.1 ;
% delta  = 0.3;
% lambda = 0.02;

alpha  = 0.03;  % coupling strength f-p
delta  = 0.2;   % scaling of its own dynamics (selfishness of follower)
lambda = 0.050; % memory retention

% alpha = 0.03;
% delta = 0.01;
% lambda = 0.030;

mu =0.4;        % internal processing rate (0<mu<=1) of the follower
gamma = 0.26;

vL     = 1;     % leader speed
T      = 5000;    % steps


%% Initial conditions
xL = rand(2,1);
xF = rand(2,1);
xP = xL;
vF = rand(2,1);
y = zeros(2,1);     % internal response state


% Chaos parameters / state
omegaMax = 0.35;                 % rad/step
s = 0.1 + 0.8*rand();            % NEW: random s0 each run, avoids endpoints
theta = 2*pi*rand();             % NEW (optional): random initial heading

% (1) chaotic generator
s = 4*s*(1 - s);
s = min(1-1e-12, max(1e-12, s));
omega_t = omegaMax*(2*s - 1);
theta = mod(theta + omega_t, 2*pi);


%% Storage
xL_hist = zeros(2,T);
xP_hist = zeros(2,T);
xF_hist = zeros(2,T);
y_hist = zeros(2,T);
y_par = zeros(1,T);
y_perp_norm = zeros(1,T);
vF_perp_norm = zeros(1,T);



d_LF = zeros(1,T);
d_LP = zeros(1,T);
d_PF = zeros(1,T);

rho_LF   = zeros(1,T);  % (L-F)·n_theta  >0 means follower behind leader
proj_PF  = zeros(1,T);  % (P-F)·n_theta  >0 proxy ahead of follower
angle_PF = zeros(1,T);  % angle between (P-F) and n_theta in degrees

% Rates (computed after loop)
role_violation = false(1,T);   % rho_LF <= 0
proxy_behind   = false(1,T);   % proj_PF < 0

%% Simulation loop
for t = 1:T


    % (1) chaotic generator
s = 4*s*(1 - s);
s = min(1-1e-12, max(1e-12, s));
omega_t = omegaMax*(2*s - 1);
theta = mod(theta + omega_t, 2*pi);

% (1) generator -> theta, n_theta

n_theta = [cos(theta); sin(theta)];

% (2) leader motion
xL = xL + vL * n_theta;

% (3) proxy
xP = (1 - lambda) * xP + lambda * xL;

% % (4) internal response
% %y = (1 - mu)*y + mu*(xP - xF);
% 
% % longitudinal error %%%% internal correction only on longitudal 
% rho_PF = dot(xP - xF, n_theta);
% 
% % project y-update itself
% y = (1 - mu)*y + mu * rho_PF * n_theta;
% 
% % longitudinal actuation
% %vF = dot(vF, n_theta) * n_theta;
% vF = delta*vF + alpha * rho_PF * n_theta;
% xF = xF + vF;


% (4) internal response: process full displacement (not just longitudinal)
e = xP - xF;
y = (1 - mu)*y + gamma*e;          % y is the processed "desired displacement" vector

% actuation: move toward proxy using processed displacement
vF = delta*vF + alpha*y;        % vF is a velocity vector
xF = xF + vF;                   % update position once



% ---- diagnostics for y (place here) ----
% y_par(t) = dot(y, n_theta);                 % used scalar
% y_perp = y - y_par(t)*n_theta;              % unused vector
% y_perp_norm(t) = norm(y_perp);
% % ----------------------------------------
% %Diagnostic 
% vF_perp_before(t) = norm(vF - dot(vF,n_theta)*n_theta);
% 
% % (5) follower momentum (dot-product actuation)
% vF = dot(vF, n_theta)*n_theta;              % remove lateral momentum
% vF = delta*vF + alpha*y_par(t)*n_theta;     % use the stored y_par(t)
% 
% % ---- optional diagnostic for vF (place here) ----
% vF_perp_norm(t) = norm(vF - dot(vF,n_theta)*n_theta);  % should be ~0
% % -----------------------------------------------

% (6) follower motion (only once)
%xF = xF + vF;

    % States at time t+1
xL_hist(:,t) = xL;
xP_hist(:,t) = xP;
y_hist(:,t)  = y;
xF_hist(:,t) = xF;
omega_hist(t) = omega_t;
vF_norm(t)    = norm(vF);


    

    % Distances
    d_LF(t) = norm(xL - xF);
    d_LP(t) = norm(xL - xP);
    d_PF(t) = norm(xP - xF);

    % Projections (key diagnostics)
    rho_LF(t)  = dot(xL - xF, n_theta);  % leader–follower ordering
    proj_PF(t) = dot(xP - xF, n_theta);  % proxy ahead/behind follower

    role_violation(t) = (rho_LF(t) <= 0);
    proxy_behind(t)   = (proj_PF(t) < 0);

    % Angle between (P-F) and n_theta (optional)
    c = dot(xP - xF, n_theta) / (norm(xP - xF) + 1e-12);
    angle_PF(t) = acosd(min(1, max(-1, c)));
end
% Movie / animation
figure;
axis equal; grid on; hold on;
xlabel('x'); ylabel('y');
%title('Leader–Proxy–Follower (Chaotic Leader)');
title('Locomotion (Chaotic Trajectries)');
% Plot handles
hL = plot(xL_hist(1,1), xL_hist(2,1), 'ro', ...
         'MarkerFaceColor','r', 'MarkerSize',8);
hP = plot(xP_hist(1,1), xP_hist(2,1), 'ko', ...
          'MarkerFaceColor','k', 'MarkerSize',6);
hF = plot(xF_hist(1,1), xF_hist(2,1), 'bo', ...
          'MarkerFaceColor','b', 'MarkerSize',8);

trailL = plot(NaN,NaN,'r-');
trailF = plot(NaN,NaN,'b-');

% Axis limits (auto from data)
xmin = min([xL_hist(1,:), xF_hist(1,:)]);
xmax = max([xL_hist(1,:), xF_hist(1,:)]);
ymin = min([xL_hist(2,:), xF_hist(2,:)]);
ymax = max([xL_hist(2,:), xF_hist(2,:)]);
pad = 0.1*max(xmax-xmin, ymax-ymin);
xlim([xmin-pad, xmax+pad]);
ylim([ymin-pad, ymax+pad]);

v = VideoWriter('Locomotion.mp4','MPEG-4');
v.FrameRate = 50;   % adjust as needed
open(v);


for t = 1:T


    % Update positions
    set(hL,'XData',xL_hist(1,t),'YData',xL_hist(2,t));
    set(hP,'XData',xP_hist(1,t),'YData',xP_hist(2,t));
    set(hF,'XData',xF_hist(1,t),'YData',xF_hist(2,t));

    % Update trails
    set(trailL,'XData',xL_hist(1,1:t),'YData',xL_hist(2,1:t));
    set(trailF,'XData',xF_hist(1,1:t),'YData',xF_hist(2,1:t));

    drawnow;

    writeVideo(v, getframe(gcf));
    %pause(0.01);   % control playback speed
end
close(v);



% ---------- burn-in removal ----------
burnFrac = 0.40;
burn = floor(burnFrac*T);
idx = (burn+1):T;
% ------------------------------------

%% Summary statistics
fprintf('\nParameters: alpha=%.3f, delta=%.3f, lambda=%.3f, mu=%.3f, omegaMax=%.3f\n', ...
    alpha, delta, lambda, mu, omegaMax);
fprintf('Post-burn frac = %.2f (kept %d of %d steps)\n', ...
    1-burnFrac, numel(idx), T);



% fprintf('\nParameters: alpha=%.3f, delta=%.3f, lambda=%.3f, mu=%.3f, omegaMax=%.3f\n', ...
%     alpha, delta, lambda, mu, omegaMax);
% fprintf('Post-burn frac = %.2f (kept %d of %d steps)\n', 1-burnFrac, numel(idx), T);

% fprintf('Mean rho_LF: %.4f\n', mean(rho_LF(idx)));
% fprintf('Role violation rate (rho_LF<=0): %.4f\n', mean(rho_LF(idx) <= 0));
% 
% fprintf('Mean proj_PF: %.4f\n', mean(proj_PF(idx)));
% fprintf('Proxy-behind rate (proj_PF<0): %.4f\n', mean(proj_PF(idx) < 0));
% 
% fprintf('Mean distances: ||L-P||=%.4f, ||P-F||=%.4f, ||L-F||=%.4f\n', ...
%     mean(d_LP(idx)), mean(d_PF(idx)), mean(d_LF(idx)));

% % Used part (longitudinal)
% yl = y_par(idx);
% fprintf('Mean y_par = %.6f\n', mean(yl));
% fprintf('Var  y_par = %.6f\n', var(yl,1));
% 
% % Unused part (lateral magnitude)
% yp = y_perp_norm(idx);
% fprintf('Mean ||y_perp|| = %.6f\n', mean(yp));
% fprintf('Var  ||y_perp|| = %.6f\n', var(yp,1));
% 
% % Sanity check for lateral momentum
% fprintf('Mean ||vF_perp_before|| = %.6e\n', mean(vF_perp_before(idx)));
% fprintf('Mean ||vF_perp_after||  = %.6e\n', mean(vF_perp_norm(idx)));
% 
% Y = y_hist(:,idx);
% y_mean = mean(Y,2);
% y_var = mean(vecnorm(Y - y_mean,2,1).^2);
% fprintf('Post-burn Mean y = [%.4f, %.4f]\n', y_mean(1), y_mean(2));
% fprintf('Post-burn Var(y) = %.6f\n', y_var);



% %% Summary statistics
% fprintf('\nParameters: alpha=%.3f, delta=%.3f, lambda=%.3f\n, mu=%.3f\n, omegaMax=%.3f\n', alpha, delta, lambda, mu, omegaMax);
% fprintf('Mean rho_LF ( (L-F)·n ): %.4f\n', mean(rho_LF));
% fprintf('Role violation rate (rho_LF<=0): %.4f\n', mean(role_violation));
% 
% fprintf('Mean proj_PF ( (P-F)·n ): %.4f\n', mean(proj_PF));
% fprintf('Proxy-behind rate (proj_PF<0): %.4f\n', mean(proxy_behind));
% 
% fprintf('Mean distances: ||L-P||=%.4f, ||P-F||=%.4f, ||L-F||=%.4f\n', ...
%     mean(d_LP), mean(d_PF), mean(d_LF));
% 
% % Mean of y (vector)
% y_mean = mean(y_hist,2);
% 
% % Variance of y (scalar, squared norm variance)
% y_var = mean(vecnorm(y_hist - y_mean,2,1).^2);
% 
% fprintf('Mean y = [%.4f, %.4f]\n', y_mean(1), y_mean(2));
% fprintf('Var(y) = %.6f\n', y_var);
% 
% figure;
% subplot(2,1,1);
% plot(idx, rho_LF(idx), 'LineWidth', 1.1); grid on;
% ylabel('\rho_{LF}'); title('Post-burn \rho_{LF}');
% 
% subplot(2,1,2);
% plot(idx, proj_PF(idx), 'LineWidth', 1.1); grid on;
% ylabel('proj_{PF}'); xlabel('t'); title('Post-burn proj_{PF}');
% 

% figure;
% plot(idx, d_LF(idx), 'LineWidth', 1.1); hold on;
% plot(idx, d_PF(idx), 'LineWidth', 1.1);
% plot(idx, d_LP(idx), 'LineWidth', 1.1);
% grid on; xlabel('t');
% legend('||L-F||','||P-F||','||L-P||');
% title('Distances');

% figure;
% plot(idx, vF_perp_before(idx), 'LineWidth', 1.1); hold on;
% plot(idx, vF_perp_norm(idx), 'LineWidth', 1.1);
% grid on; xlabel('t');
% legend('before projection','after projection');
% title('Post-burn lateral velocity magnitude');


% figure;
% yyaxis left
% plot(idx, w, 'LineWidth', 1.1); grid on
% ylabel('| \omega(t) |')
% 
% yyaxis right
% plot(idx, u, 'LineWidth', 1.1);
% ylabel('||v_F(t)||')
% 
% xlabel('t')
% title('Response slowdown during rapid generator reorientation')
% 
% 


% %% Plots (no movie)
% figure;
% subplot(3,1,1);
% plot(rho_LF, 'LineWidth', 1.1); grid on;
% ylabel('\rho_{LF}=(L-F)\cdot n');
% title('Leader–Follower Ordering (positive = follower behind leader)');
% 
% subplot(3,1,2);
% plot(proj_PF, 'LineWidth', 1.1); grid on;
% ylabel('proj_{PF}=(P-F)\cdot n');
% title('Proxy vs Follower Along Heading (positive = proxy ahead)');
% 
% subplot(3,1,3);
% plot(d_LF, 'LineWidth', 1.1); grid on;
% ylabel('||L-F||'); xlabel('t');
% title('Leader–Follower Distance');
% 
% figure;
% subplot(2,1,1);
% plot(d_LP, 'LineWidth', 1.1); grid on;
% ylabel('||L-P||'); title('Leader–Proxy Distance');
% 
% subplot(2,1,2);
% plot(d_PF, 'LineWidth', 1.1); grid on;
% ylabel('||P-F||'); xlabel('t'); title('Proxy–Follower Distance');
% 
% figure;
% plot(angle_PF, 'LineWidth', 1.1); grid on;
% ylabel('Angle((P-F), n_\theta) [deg]'); xlabel('t');
% title('Deviation Angle of Proxy–Follower Vector from Heading');
% 
% 
% y_norm = vecnorm(y_hist,2,1);
% 
% 
% 
% figure;
% plot(y_norm, 'LineWidth', 1.2); grid on;
% xlabel('t'); ylabel('||y(t)||');
% title('Magnitude of internal response');
% --- metrics from trajectories (T×2) ---
xL_traj = xL_hist.';   % T×2
xF_traj = xF_hist.';   % T×2

m = nh_metrics_matlab(xL_traj, xF_traj, 0.95, 1.0);
dperp = m.d_perp(:);                 % force column
t = (1:numel(dperp)).';              % match length

% quick plot of tube distance
figure; plot(t, dperp); hold on
yline(m.Rq, '--'); yline(m.Rmax, ':');
xlabel('t'); ylabel('dist(x_F(t), \Gamma_L)');
title('Tube Distances');

% cumulative path lengths (use trajectories, not final xL/xF)
SLt = [0; cumsum(vecnorm(diff(xL_traj,1,1),2,2))];
SFt = [0; cumsum(vecnorm(diff(xF_traj,1,1),2,2))];
rho = SFt ./ max(SLt, eps);

figure; plot(t, SLt, t, SFt);
xlabel('t'); ylabel('cumulative path length'); legend('S_L','S_F');

figure; plot(t, rho);
xlabel('t'); ylabel('S_F(t)/S_L(t)'); ylim([0 1.2]);

xL_traj = xL_hist.';  % T×2
xF_traj = xF_hist.';  % T×2

[dperp, sF] = point_to_polyline_distance_and_s(xF_traj, xL_traj);

SF = path_length(xF_traj);
ds = diff(sF);
ds = max(ds,0);                 % prevent negative from projection jitter
leader_progress = sum(ds);

SR = SF / max(leader_progress, eps);
fprintf('Shortcut ratio SR = %.4f (SR<1 indicates shortcut)\n', SR);


figure('Color','w','Position',[100 100 700 350]); hold on
R95 = quantile(dperp, 0.95);

% Left axis: tube distance
yyaxis left
plot(t, dperp, 'LineWidth', 2.2)
yline(R95, '--', 'LineWidth', 1.6)
ylabel('dist(x_F(t), \Gamma_L)')
set(gca,'LineWidth',1.2,'FontSize',12)

% Right axis: arc length ratio
yyaxis right
plot(t, rho, 'LineWidth', 2.2)
yline(mean(rho), ':', 'LineWidth', 1.6)
% or
% yline(1, ':', 'LineWidth', 1.6)

%yline(rho, ':', 'LineWidth', 1.6)
ylabel('S_F(t)/S_L(t)')

xlabel('t')
title('Nonstatic homeostasis: bounded relation with nonconvergent response')


set(gcf,'Renderer','opengl')
drawnow limitrate
exportgraphics(gcf,'NH_single_panel.png','Resolution',300)

figure; hold on
plot(t, SFt ./ SLt, 'LineWidth', 2)
xlabel('t'); ylabel('S_F(t)/S_L(t)')
ylim([0 1])

% --- prepare data ---
xL = xL_hist.';     % T×2
xF = xF_hist.';     % T×2
xP = xP_hist.';     % T×2

burnFrac = 0.40;
burn = floor(burnFrac*size(xL,1));
idx = (burn+1):size(xL,1);

stride = 10;                    % decimation for readability
idxd = idx(1:stride:end);

% --- figure ---
figure('Color','w'); hold on; axis equal
xlabel('x'); ylabel('y');

% trajectories
plot(xL(idxd,1), xL(idxd,2), 'r-', 'LineWidth', 1.2)            % generator
plot(xF(idxd,1), xF(idxd,2), 'b-', 'LineWidth', 1.2)            % response
plot(xP(idxd,1), xP(idxd,2), '-', ...
     'Color',[0.3 0.3 0.3], 'LineWidth', 0.9)                   % proxy (faint)

% --- proxy–response connectors (sparse) ---
K = 80;                                % spacing between connectors
idc = idxd(1:K:end);

for j = 1:numel(idc)
    i = idc(j);
    plot([xF(i,1) xP(i,1)], ...
         [xF(i,2) xP(i,2)], ...
         '-', 'Color',[0.5 0.5 0.5], 'LineWidth', 0.6)
end

% --- start / end markers (minimal) ---
plot(xL(idx(1),1),   xL(idx(1),2),   'ro', 'MarkerFaceColor','r', 'MarkerSize',6)
plot(xF(idx(1),1),   xF(idx(1),2),   'bo', 'MarkerFaceColor','b', 'MarkerSize',6)
plot(xL(idx(end),1), xL(idx(end),2), 'r^', 'MarkerFaceColor','r', 'MarkerSize',6)
plot(xF(idx(end),1), xF(idx(end),2), 'b^', 'MarkerFaceColor','b', 'MarkerSize',6)

% --- legend (keep minimal) ---
lgd = legend({'generator','response','proxy'}, ...
             'Location','eastoutside','FontSize',9);
lgd.Box = 'off';

% --- light grid for print ---
grid on
ax = gca;
ax.GridAlpha = 0.12;
ax.FontSize = 11;

% --- export ---
set(gcf,'Renderer','opengl')
drawnow limitrate
exportgraphics(gcf,'Trajectories_with_proxy.png','Resolution',300)


function metrics = nh_metrics_matlab(xL, xF, q, beta)
%NH_METRICS_MATLAB  Tube + shortcut metrics for a leader/follower plot.
%
% Inputs
%   xL   leader positions, size T×2 or 2×T
%   xF   follower positions, size T×2 or 2×T
%   q    quantile for tube radius (default 0.95)
%   beta weight for shortcut term (default 1.0)
%
% Outputs (struct)
%   metrics.d_perp      : T×1 point-to-trajectory distances (follower to leader polyline)
%   metrics.Rq          : q-quantile of d_perp
%   metrics.Rmax        : max of d_perp
%   metrics.SL, metrics.SF : path lengths
%   metrics.SF_over_SL  : path length ratio
%   metrics.shortcut_index : 1 - SF/SL
%   metrics.ell         : leader trajectory diameter length scale
%   metrics.Nscore      : combined score = Rq/ell + beta*abs(1 - SF/SL)

    if nargin < 3 || isempty(q), q = 0.95; end
    if nargin < 4 || isempty(beta), beta = 1.0; end

    xL = asTx2(xL);
    xF = asTx2(xF);

    d_perp = point_to_polyline_distance(xF, xL);
    metrics.d_perp = d_perp;

    metrics.Rq = quantile(d_perp, q);
    metrics.Rmax = max(d_perp);

    metrics.SL = path_length(xL);
    metrics.SF = path_length(xF);

    if metrics.SL > 0
        metrics.SF_over_SL = metrics.SF / metrics.SL;
        metrics.shortcut_index = 1 - metrics.SF_over_SL;
    else
        metrics.SF_over_SL = NaN;
        metrics.shortcut_index = NaN;
    end

    % Nondimensionalization length scale: diameter of leader trajectory
    span = max(xL, [], 1) - min(xL, [], 1);
    ell = norm(span);
    if ell == 0
        dL = diff(xL, 1, 1);
        step = sqrt(sum(dL.^2, 2));
        ell = mean(step);
        if ell == 0 || isnan(ell), ell = 1; end
    end
    metrics.ell = ell;

    if isfinite(metrics.SF_over_SL)
        metrics.Nscore = (metrics.Rq / ell) + beta * abs(1 - metrics.SF_over_SL);
    else
        metrics.Nscore = metrics.Rq / ell;
    end
end

function x = asTx2(x)
% Ensure T×2
    if size(x,2) == 2
        return
    elseif size(x,1) == 2
        x = x.';
    else
        error('Input must be T×2 or 2×T.');
    end
end

function S = path_length(x)
% Cumulative path length
    dx = diff(x, 1, 1);
    S = sum(sqrt(sum(dx.^2, 2)));
end

function dmin = point_to_polyline_distance(P, L)
% For each point in P (T×2), compute min distance to polyline through L (N×2)

    N = size(L,1);
    if N < 2
        error('Leader polyline needs at least 2 points.');
    end

    A = L(1:end-1,:);         % (N-1)×2
    B = L(2:end,:);           % (N-1)×2
    AB = B - A;               % (N-1)×2
    AB2 = sum(AB.^2, 2);      % (N-1)×1

    T = size(P,1);
    dmin = inf(T,1);

    for i = 1:T
        Pi = P(i,:);

        AP = Pi - A;                          % (N-1)×2
        t = sum(AP .* AB, 2) ./ AB2;          % (N-1)×1
        t = max(0, min(1, t));                % clamp to segment

        proj = A + t .* AB;                   % (N-1)×2
        diffv = proj - Pi;                    % (N-1)×2
        d2 = sum(diffv.^2, 2);                % (N-1)×1

        dmin(i) = sqrt(min(d2));
    end
end

function [dmin, s_closest] = point_to_polyline_distance_and_s(P, L)
    % P: T×2 points, L: N×2 polyline
    N = size(L,1);
    if N < 2, error('Leader polyline needs at least 2 points.'); end

    A = L(1:end-1,:); B = L(2:end,:);
    AB = B - A; AB2 = sum(AB.^2,2);

    % arc-length parameterization of polyline vertices
    seglen = sqrt(sum(AB.^2,2));
    Svert = [0; cumsum(seglen)];   % length N×1

    T = size(P,1);
    dmin = inf(T,1);
    s_closest = zeros(T,1);

    for i = 1:T
        Pi = P(i,:);
        AP = Pi - A;
        tt = sum(AP .* AB,2) ./ AB2;
        tt = max(0, min(1, tt));
        proj = A + tt .* AB;

        diffv = proj - Pi;
        d2 = sum(diffv.^2,2);
        [best, k] = min(d2);

        dmin(i) = sqrt(best);
        s_closest(i) = Svert(k) + tt(k)*seglen(k);
    end
end
% -------- helper --------
