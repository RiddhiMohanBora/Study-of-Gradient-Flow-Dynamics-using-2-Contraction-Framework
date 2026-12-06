%% ST_Certified_Optimization_All_Figures.m
% ========================================================================
% REPRODUCIBLE NUMERICAL STUDY: 3D STYBLINSKI-TANG FUNCTION
% Geometry-driven Omega_PD initialization certificates
%
% MATLAB R2022b or newer; NO additional toolboxes required.
%
% This single script produces:
%   FIGURE 1: Eight clipped Omega_PD components, seeds, and certified balls.
%   FIGURE 2: Objective error and objective value vs GD iterations.
%   FIGURE 3: Gradient norm vs GD iterations (logarithmic vertical axis).
%   FIGURE 4: Actual vs theoretical continuous/discrete convergence bounds.
%   FIGURE 5: Many certified initializations converging to the same minimum;
%             both 3D trajectories and their 2D x1-x2 projections.
%   TABLE 1 : All eight seed certificates and optimization outcomes.
%   TABLE 2 : Geometry-guided GD vs random-start GD and random-start Armijo GD.
%
% Every figure is saved in PNG (300 dpi) and editable MATLAB FIG format.
% Both tables and all individual comparison runs are saved as CSV files.
%
% IMPORTANT INTERPRETATION:
% * The certificate proves convergence for initialization inside Omega_R,z.
% * It does NOT assert that other initializations fail.
% * The curvature certificate is built BEFORE computing reference minima.
% * Reference minima are calculated later ONLY to evaluate/plot errors.
% * The comparison includes certificate-verification time, but NOT a full
%   automated search for all eight seeds; the seeds are supplied explicitly.
% * The theoretical statements concern exact arithmetic. Numerical plots
%   cannot replace independently verified interval/analytic bounds.
% ========================================================================

clear; clc; close all;
rng(20261111,'twister');                    % Reproducible random samples

%% PART 0. USER SETTINGS AND PRESENTATION STYLE
% ------------------------------------------------------------------------
% The font is a normal text font (Arial); NO LaTeX interpreters are used.
% Titles, axes, legends, trajectories, and figure borders are deliberately
% thick and large for a journal manuscript.
% ------------------------------------------------------------------------
cfg.outDir          = fullfile(pwd,'ST_Certified_Optimization_Results');
cfg.radius          = 0.25;
cfg.theta           = 0.50;
cfg.tol             = 1e-8;
cfg.maxIter         = 6000;
cfg.nCertifiedIC    = 20;                  % Figure 5
cfg.nRandomBatches  = 25;                  % Table 2: 25 batches x 8 starts
cfg.randomBoxHalf   = 3.50;                % Random starts in [-3.5,3.5]^3
cfg.lineWidth       = 2.8;
cfg.axisFont        = 15;
cfg.titleFont       = 18;
cfg.legendFont      = 13;
cfg.safetyFactor    = 0.95;                % Small margin below safe step
cfg.regionClip      = 3.50;                % Omega_PD is actually unbounded

if ~exist(cfg.outDir,'dir')
    mkdir(cfg.outDir);
end

set(groot, 'defaultAxesFontName','Arial', ...
           'defaultAxesFontSize',cfg.axisFont, ...
           'defaultAxesFontWeight','bold', ...
           'defaultAxesLineWidth',1.8, ...
           'defaultAxesTickLabelInterpreter','none', ...
           'defaultTextFontName','Arial', ...
           'defaultTextInterpreter','none', ...
           'defaultLegendInterpreter','none');

% Explicit enumeration from the manuscript, with each seed as one row.
Z = [ -2.90,  2.75, -2.90; ...             % z1: - + -
       2.75,  2.75,  2.75; ...             % z2: + + +
      -2.90, -2.90, -2.90; ...             % z3: - - -
      -2.90, -2.90,  2.75; ...             % z4: - - +
       2.75, -2.90, -2.90; ...             % z5: + - -
       2.75, -2.90,  2.75; ...             % z6: + - +
       2.75,  2.75, -2.90; ...             % z7: + + -
      -2.90,  2.75,  2.75];                % z8: - + +
nSeeds = size(Z,1);

seedColors = [0.09 0.42 0.82; ...          % Blue
              0.90 0.34 0.18; ...          % Orange-red
              0.13 0.60 0.31; ...          % Green
              0.62 0.30 0.73; ...          % Purple
              0.93 0.63 0.12; ...          % Gold
              0.02 0.65 0.70; ...          % Teal
              0.85 0.20 0.49; ...          % Magenta
              0.35 0.36 0.38];            % Dark gray

fprintf('\n===========================================================\n');
fprintf('STYBLINSKI-TANG: OMEGA_PD CERTIFIED OPTIMIZATION STUDY\n');
fprintf('===========================================================\n');

%% PART 1. BUILD AND VERIFY THE EIGHT CERTIFICATES
% ------------------------------------------------------------------------
% Objective: f(x) = 1/2 * sum_i (x_i^4 - 16*x_i^2 + 5*x_i).
% Hessian:   H = diag(6*x_i^2 - 16).
%
% Previously verified COMMON bounds over every seed ball:
%   det(H(x)) >= d = 21.5^3
%   norm(H(x),inf) <= L = 43.535
%   delta = d/L^(n-1) = d/L^2 (n=3)
%
% The gap Delta and threshold c0 are computed INDIVIDUALLY for each seed:
%   Delta_i = delta*r^2/2 - r*norm(grad f(z_i))
%   c0_i    = f(z_i) + theta*Delta_i.
%
% The discrete step-size certification additionally uses:
%   R_i = (g_i + sqrt(g_i^2+2*delta*theta*Delta_i))/delta
%   eta_safe_i = min(1/L, (r-R_i)/(g_i+L*R_i)).
% ------------------------------------------------------------------------
certTic = tic;

d = 21.5^3;
L = 43.535;
delta = d/L^2;
cert = repmat(struct('z',[],'signText','','fSeed',[], ...
    'gSeed',[],'r',[],'d',[],'L',[],'delta',[], ...
    'Delta',[],'c0',[],'R',[],'G',[],'etaSafe',[]),nSeeds,1);

for i = 1:nSeeds
    z = Z(i,:).';
    r = cfg.radius;

    % Check that the complete Euclidean ball belongs to Omega_PD.
    % A coordinate x_j can deviate from z_j by at most r.
    smallestAbs = abs(z)-r;
    largestAbs  = abs(z)+r;
    assert(all(smallestAbs>sqrt(8/3)), ...
           'Ball %d fails the coordinate Omega_PD condition.',i);
    assert(smallestAbs(1)^2+smallestAbs(2)^2>=5.5 && ...
           smallestAbs(1)^2+smallestAbs(3)^2>=5.5 && ...
           smallestAbs(2)^2+smallestAbs(3)^2>=5.5, ...
           'Ball %d fails the pairwise Omega_2 condition.',i);

    % Independently check that the common analytic d,L really are valid.
    hMin = 6*smallestAbs.^2-16;
    hMax = 6*largestAbs.^2-16;
    assert(all(hMin>0) && prod(hMin)>=d-1e-10, ...
           'Invalid common determinant lower bound at seed %d.',i);
    assert(max(hMax)<=L+1e-10, ...
           'Invalid common Hessian norm bound at seed %d.',i);

    g = norm(stGrad(z),2);
    Delta = delta*r^2/2-r*g;
    assert(Delta>0,'Seed %d fails the strict positive-gap condition.',i);

    c0 = stFun(z)+cfg.theta*Delta;
    R  = (g+sqrt(g^2+2*delta*cfg.theta*Delta))/delta;
    assert(R<r,'The certified radial bound must satisfy R < r.');
    G  = g+L*R;
    etaSafe = min(1/L,(r-R)/G);

    cert(i).z        = z;
    cert(i).signText = signString(z);
    cert(i).fSeed    = stFun(z);
    cert(i).gSeed    = g;
    cert(i).r        = r;
    cert(i).d        = d;
    cert(i).L        = L;
    cert(i).delta    = delta;
    cert(i).Delta    = Delta;
    cert(i).c0       = c0;
    cert(i).R        = R;
    cert(i).G        = G;
    cert(i).etaSafe  = etaSafe;

    fprintf('Seed %d %-5s: f(z)=%11.6f, Delta=%9.6f, ', ...
            i,cert(i).signText,cert(i).fSeed,Delta);
    fprintf('c0=%11.6f, eta_safe=%9.6f\n',c0,etaSafe);
end
certificateVerificationTime = toc(certTic);

% Use ONE common certified step size in all Figure 2--5 GD runs.
eta = cfg.safetyFactor*min([cert.etaSafe]);
fprintf('\nCommon certified GD step size eta = %.9f\n',eta);
fprintf('Preselected-seed certificate verification: %.6f s\n', ...
        certificateVerificationTime);

%% PART 2. REFERENCE MINIMA: CALCULATED AFTER CERTIFICATION
% ------------------------------------------------------------------------
% The minimum locations are NOT input to the certificate. They are computed
% here only to report objective error, distance error, and basin destination.
% The quartic is separable. Each scalar minimum is the appropriate root of
%     2*u^3 - 16*u + 2.5 = 0.
% fzero is part of base MATLAB; no Optimization Toolbox is needed.
% ------------------------------------------------------------------------
scalarDerivative = @(u) 2*u.^3-16*u+2.5;
xNeg = fzero(scalarDerivative,[-3.15,-2.65]);
xPos = fzero(scalarDerivative,[2.50,3.00]);

Xstar = zeros(nSeeds,3);
Fstar = zeros(nSeeds,1);
for i=1:nSeeds
    Xstar(i,:) = xNeg;
    Xstar(i,Z(i,:)>0) = xPos;
    Fstar(i) = stFun(Xstar(i,:).');
end
[globalBestValue,globalBestSeed] = min(Fstar);
fprintf('Best of the 8 stationary minima: %.10f (seed %d)\n', ...
        globalBestValue,globalBestSeed);

%% PART 3. RUN CERTIFIED GD FROM EACH OF THE EIGHT SEEDS
% ------------------------------------------------------------------------
% Identical gradient-descent algorithm and identical step size for all runs.
% Histories are retained for standard optimization plots (Figures 2 and 3).
% ------------------------------------------------------------------------
seedRuns = cell(nSeeds,1);
for i=1:nSeeds
    seedRuns{i} = fixedGD(Z(i,:).',eta,cfg.tol,cfg.maxIter,true);

    % Verify the two defining inequalities of Omega_R,z at EVERY saved
    % iterate. This checks discrete invariance numerically (the proof is
    % analytical, so passing these tests is supporting evidence only).
    P = seedRuns{i}.xHistory;
    radial = sqrt(sum(bsxfun(@minus,P,Z(i,:).').^2,1));
    assert(all(radial<=cfg.radius+1e-10), ...
        'Discrete trajectory left the verification ball at seed %d.',i);
    assert(all(seedRuns{i}.fHistory<=cert(i).c0+1e-10), ...
        'Discrete trajectory left the certified sublevel at seed %d.',i);
end

%% FIGURE 1. GEOMETRIC REGIONS, EIGHT SEEDS, AND CERTIFIED BALLS
% ------------------------------------------------------------------------
% Omega_PD is unbounded. To show its eight disconnected components cleanly,
% plot Omega_PD intersected with the display box |x_j| <= 3.5.
% A closed isosurface is built in the positive octant and then reflected to
% produce the other seven sign combinations. The transparent outer faces are
% visualization limits; they are NOT boundaries of Omega_PD itself.
% ------------------------------------------------------------------------
fig1 = figure('Color','w','Position',[80 70 1650 900]);
ax1  = axes(fig1); hold(ax1,'on');

uv = linspace(0,cfg.regionClip+0.18,66);
[U,V,W] = meshgrid(uv,uv,uv);
S = min(U.^2-8/3,V.^2-8/3);
S = min(S,W.^2-8/3);
S = min(S,U.^2+V.^2-5.5);
S = min(S,U.^2+W.^2-5.5);
S = min(S,V.^2+W.^2-5.5);
S = min(S,cfg.regionClip-U);
S = min(S,cfg.regionClip-V);
S = min(S,cfg.regionClip-W);
surfaceGeometry = isosurface(U,V,W,S,0);

for i=1:nSeeds
    sgn = sign(Z(i,:));
    vert = bsxfun(@times,surfaceGeometry.vertices,sgn);
    patch(ax1,'Faces',surfaceGeometry.faces,'Vertices',vert, ...
          'FaceColor',seedColors(i,:),'FaceAlpha',0.17, ...
          'EdgeColor','none','HandleVisibility','off');
end

[sx,sy,sz] = sphere(20);
for i=1:nSeeds
    z = Z(i,:);
    surf(ax1,z(1)+cfg.radius*sx,z(2)+cfg.radius*sy, ...
         z(3)+cfg.radius*sz, ...
         'FaceColor',seedColors(i,:),'FaceAlpha',0.42, ...
         'EdgeColor',seedColors(i,:),'EdgeAlpha',0.12, ...
         'LineWidth',0.4,'HandleVisibility','off');

    plot3(ax1,z(1),z(2),z(3),'ko','MarkerFaceColor','k', ...
          'MarkerSize',9,'LineWidth',1.4,'HandleVisibility','off');
    text(ax1,z(1)+0.15,z(2)+0.15,z(3)+0.15, ...
         sprintf('z%d',i),'FontName','Arial','FontWeight','bold', ...
         'FontSize',13,'Color','k');
end

% Three simple legend proxies prevent the 3D legend from containing 8 balls
% and thousands of isosurface triangles.
hRegion = patch(ax1,'XData',nan(1,3),'YData',nan(1,3), ...
    'ZData',nan(1,3), ...
    'FaceColor',[0.34 0.57 0.86],'FaceAlpha',0.25, ...
    'EdgeColor','none');
hBall = plot3(ax1,nan,nan,nan,'o','Color',[0.10 0.48 0.88], ...
    'MarkerFaceColor',[0.10 0.48 0.88],'MarkerSize',13,'LineWidth',2);
hSeed = plot3(ax1,nan,nan,nan,'ko','MarkerFaceColor','k', ...
    'MarkerSize',9,'LineWidth',1.5);
legend(ax1,[hRegion hBall hSeed], ...
       {'Omega_PD components (clipped)','Certified balls B_r(z)','Seeds z1 to z8'}, ...
       'Location','southoutside','Orientation','horizontal', ...
       'FontSize',cfg.legendFont,'Interpreter','none','Box','off');

axis(ax1,'equal');
xlim(ax1,[-3.65 3.65]); ylim(ax1,[-3.65 3.65]);
zlim(ax1,[-3.65 3.65]);
view(ax1,35,22); grid(ax1,'on'); box(ax1,'on');
xlabel(ax1,'x1','FontSize',17,'FontWeight','bold');
ylabel(ax1,'x2','FontSize',17,'FontWeight','bold');
zlabel(ax1,'x3','FontSize',17,'FontWeight','bold');
title(ax1,'Figure 1. Omega_PD, eight seeds and certified balls', ...
    'FontSize',cfg.titleFont,'FontWeight','bold');
finishAxes(ax1,cfg);
exportFigure(fig1,cfg.outDir,'Figure1_OmegaPD_Seeds_Balls');

%% FIGURE 2. OBJECTIVE ERROR AND OBJECTIVE VALUE VS GD ITERATION
% ------------------------------------------------------------------------
% The eight runs have only FOUR distinct numerical traces because permuting
% the coordinates of this separable function does not change the result.
% All eight runs are STILL performed and included in Table 1.
% To avoid hiding identical lines, figures display one trace per symmetry
% class, labeled by the number of positive seed coordinates and multiplicity.
% ------------------------------------------------------------------------
fig2 = figure('Color','w','Position',[100 100 1690 740]);
layout2 = tiledlayout(fig2,1,2,'TileSpacing','compact','Padding','compact');
ax2a = nexttile(layout2,1); hold(ax2a,'on');
ax2b = nexttile(layout2,2); hold(ax2b,'on');

groupColors = [0.05 0.44 0.83; 0.91 0.36 0.13; ...
               0.15 0.62 0.36; 0.55 0.30 0.77];
for nPos=0:3
    members = find(sum(Z>0,2)==nPos);
    i = members(1);
    run = seedRuns{i};
    k = 0:(numel(run.fHistory)-1);
    objectiveError = max(run.fHistory-Fstar(i),1e-16);
    labelText = sprintf('%d positive coordinate(s), %d seed(s)', ...
                        nPos,numel(members));

    semilogy(ax2a,k,objectiveError,'-','Color',groupColors(nPos+1,:), ...
             'LineWidth',cfg.lineWidth,'DisplayName',labelText);
    plot(ax2b,k,run.fHistory,'-','Color',groupColors(nPos+1,:), ...
         'LineWidth',cfg.lineWidth,'DisplayName',labelText);
end

xlabel(ax2a,'GD iteration k','FontSize',17,'FontWeight','bold');
ylabel(ax2a,'f(x_k) - f(x_star)','FontSize',17,'FontWeight','bold');
title(ax2a,'Objective error (logarithmic scale)', ...
    'FontSize',cfg.titleFont);
legend(ax2a,'Location','northeast','Interpreter','none', ...
    'FontSize',cfg.legendFont,'Box','off');
finishAxes(ax2a,cfg);

xlabel(ax2b,'GD iteration k','FontSize',17,'FontWeight','bold');
ylabel(ax2b,'Objective value f(x_k)','FontSize',17,'FontWeight','bold');
title(ax2b,'Objective value','FontSize',cfg.titleFont);
legend(ax2b,'Location','eastoutside','Interpreter','none', ...
    'FontSize',cfg.legendFont,'Box','off');
finishAxes(ax2b,cfg);
sgtitle(layout2,'Figure 2. Certified-seed gradient descent', ...
        'FontSize',20,'FontWeight','bold','FontName','Arial');
exportFigure(fig2,cfg.outDir,'Figure2_Objective_Error_and_Value');

%% FIGURE 3. GRADIENT NORM VS GD ITERATION
% ------------------------------------------------------------------------
% The gradient norm ||grad f(x_k)|| is the standard stationarity measure.
% A horizontal dashed line shows the common stopping tolerance.
% ------------------------------------------------------------------------
fig3 = figure('Color','w','Position',[110 110 1320 760]);
ax3 = axes(fig3); hold(ax3,'on');

for nPos=0:3
    members = find(sum(Z>0,2)==nPos);
    i = members(1);
    run = seedRuns{i};
    k = 0:(numel(run.gradHistory)-1);
    semilogy(ax3,k,max(run.gradHistory,1e-16),'-', ...
        'Color',groupColors(nPos+1,:), ...
        'LineWidth',cfg.lineWidth, ...
        'DisplayName',sprintf('%d positive coordinate(s)',nPos));
end
maxK = max(cellfun(@(q) q.iterations,seedRuns));
semilogy(ax3,[0 maxK],[cfg.tol cfg.tol],'k--','LineWidth',2.2, ...
    'DisplayName',sprintf('Stopping tolerance = %.0e',cfg.tol));
xlim(ax3,[0 max(10,maxK)]);
xlabel(ax3,'GD iteration k','FontSize',17,'FontWeight','bold');
ylabel(ax3,'Norm of gradient','FontSize',17,'FontWeight','bold');
title(ax3,'Figure 3. First-order stationarity convergence', ...
    'FontSize',cfg.titleFont);
legend(ax3,'Location','northeast','Interpreter','none', ...
    'FontSize',cfg.legendFont,'Box','off');
finishAxes(ax3,cfg);
exportFigure(fig3,cfg.outDir,'Figure3_Gradient_Norm');

%% FIGURE 4. ACTUAL ERROR VS THEORETICAL CONTINUOUS/DISCRETE BOUNDS
% ------------------------------------------------------------------------
% Use seed z3=(-2.9,-2.9,-2.9) to compare:
%   Continuous error: ||x(t)-x_star|| <= exp(-delta*t)*||x0-x_star||
%   Discrete error:   ||x_k-x_star|| <= (1-eta*delta)^k*||x0-x_star||.
% To overlay both implementations fairly, the GD horizontal coordinate is
% physical Euler time t_k = k*eta, NOT simply the iteration number k.
% ------------------------------------------------------------------------
iRepresentative = 3;
zRep = Z(iRepresentative,:).';
xStarRep = Xstar(iRepresentative,:).';
e0 = norm(zRep-xStarRep,2);
tEnd = 2.50;
tGrid = linspace(0,tEnd,450).';
odeOpts = odeset('RelTol',1e-11,'AbsTol',1e-12);
[tCT,xCT] = ode45(@(~,x)-stGrad(x),tGrid,zRep,odeOpts);
errCT = sqrt(sum(bsxfun(@minus,xCT,xStarRep.').^2,2));
boundCT = e0*exp(-delta*tCT);

kEnd = ceil(tEnd/eta);
x = zRep;
errGD = zeros(kEnd+1,1);
errGD(1) = e0;
for k=1:kEnd
    x = x-eta*stGrad(x);
    errGD(k+1) = norm(x-xStarRep,2);
end
tGD = (0:kEnd).'*eta;
boundGD = e0*(1-eta*delta).^(0:kEnd).';

fig4 = figure('Color','w','Position',[120 120 1350 770]);
ax4 = axes(fig4); hold(ax4,'on');
semilogy(ax4,tCT,max(errCT,1e-15),'-','Color',[0.04 0.42 0.85], ...
    'LineWidth',3.1,'DisplayName','GFD: observed error');
semilogy(ax4,tCT,max(boundCT,1e-15),'--','Color',[0.04 0.42 0.85], ...
    'LineWidth',2.5,'DisplayName','GFD: certified upper bound');
semilogy(ax4,tGD,max(errGD,1e-15),'-','Color',[0.88 0.23 0.16], ...
    'LineWidth',3.1,'DisplayName','GD: observed error');
semilogy(ax4,tGD,max(boundGD,1e-15),'--','Color',[0.88 0.23 0.16], ...
    'LineWidth',2.5,'DisplayName','GD: certified upper bound');

xlabel(ax4,'Time t  (for GD: t = k times eta)', ...
    'FontSize',17,'FontWeight','bold');
ylabel(ax4,'Distance to certified local minimum', ...
    'FontSize',17,'FontWeight','bold');
title(ax4,'Figure 4. Observed convergence vs certificate bounds', ...
      'FontSize',cfg.titleFont);
legend(ax4,'Location','southwest','Interpreter','none', ...
    'FontSize',cfg.legendFont,'Box','off');
finishAxes(ax4,cfg);
exportFigure(fig4,cfg.outDir,'Figure4_Actual_vs_Theoretical_Bounds');

%% FIGURE 5. MULTIPLE STARTS WITHIN ONE CERTIFIED REGION
% ------------------------------------------------------------------------
% Draw 20 reproducible points in Omega_R,z3 by rejection sampling:
%   (a) choose a random point within the VERIFICATION BALL;
%   (b) retain it only when f(x) <= c0;
%   (c) run the SAME certified GD step from every accepted initial point.
% All 20 starts are covered by the theorem and must converge to x_star,z3.
% Left panel: genuine 3D trajectories and an isosurface of Omega_R,z3.
% Right panel: 2D PROJECTION of those 3D trajectories (not a 2D subsystem).
% ------------------------------------------------------------------------
nIC = cfg.nCertifiedIC;
IC = zeros(3,nIC);
IC(:,1) = zRep;                         % Include the actual certified seed
accepted = 1;
attempts = 0;
while accepted<nIC
    attempts = attempts+1;
    if attempts>200000
        error('Rejection sampling failed: check the certified sublevel.');
    end
    dir = randn(3,1);
    dir = dir/norm(dir);
    radiusSample = cfg.radius*rand()^(1/3);
    candidate = zRep+radiusSample*dir;
    if stFun(candidate)<=cert(iRepresentative).c0-1e-12
        accepted=accepted+1;
        IC(:,accepted)=candidate;
    end
end

fig5 = figure('Color','w','Position',[130 90 1760 800]);
layout5 = tiledlayout(fig5,1,2,'TileSpacing','compact','Padding','compact');
ax5a = nexttile(layout5,1); hold(ax5a,'on');
ax5b = nexttile(layout5,2); hold(ax5b,'on');

% Visualize EXACT certified-set definition:
% Omega_R,z3 = closed ball intersected with {f(x) <= c0}.
% Positive values of regionFunction mean that BOTH inequalities hold.
loc = linspace(-cfg.radius-0.02,cfg.radius+0.02,57);
[A,B,C] = meshgrid(loc,loc,loc);
XX = zRep(1)+A; YY = zRep(2)+B; ZZ = zRep(3)+C;
regionFunction = min(cert(iRepresentative).c0-stFunGrid(XX,YY,ZZ), ...
                     cfg.radius^2-(A.^2+B.^2+C.^2));
fvR = isosurface(XX,YY,ZZ,regionFunction,0);
if ~isempty(fvR.vertices)
    hOmegaR = patch(ax5a,'Faces',fvR.faces,'Vertices',fvR.vertices, ...
        'FaceColor',[0.48 0.74 0.95],'FaceAlpha',0.17, ...
        'EdgeColor','none','DisplayName','Certified Omega_R,z3');
else
    hOmegaR = plot3(ax5a,nan,nan,nan,'Color',[0.48 0.74 0.95], ...
        'LineWidth',3,'DisplayName','Certified Omega_R,z3');
end

trajectoryColors = turbo(nIC);
for j=1:nIC
    q = fixedGD(IC(:,j),eta,cfg.tol,cfg.maxIter,true);
    P = q.xHistory;

    radiusHistory = sqrt(sum(bsxfun(@minus,P,zRep).^2,1));
    assert(all(radiusHistory<=cfg.radius+1e-10), ...
        'One of the 20 sample paths left its verification ball.');
    assert(all(q.fHistory<=cert(iRepresentative).c0+1e-10), ...
        'One of the 20 sample paths violated its sublevel threshold.');
    plot3(ax5a,P(1,:),P(2,:),P(3,:),'-', ...
        'Color',trajectoryColors(j,:),'LineWidth',2.1, ...
        'HandleVisibility','off');
    plot(ax5b,P(1,:),P(2,:),'-', ...
        'Color',trajectoryColors(j,:),'LineWidth',2.1, ...
        'HandleVisibility','off');
end

% Starting points, reference minimum, and seed are shown with large markers.
hStart3 = scatter3(ax5a,IC(1,:),IC(2,:),IC(3,:),75, ...
    trajectoryColors,'filled','MarkerEdgeColor','k', ...
    'DisplayName','Initial conditions');
hSeed3 = plot3(ax5a,zRep(1),zRep(2),zRep(3),'ks', ...
    'MarkerFaceColor','k','MarkerSize',11,'LineWidth',1.7, ...
    'DisplayName','Seed z3');
hMin3 = plot3(ax5a,xStarRep(1),xStarRep(2),xStarRep(3), ...
    'p','Color',[0.78 0.12 0.06],'MarkerFaceColor',[0.99 0.83 0.19], ...
    'MarkerSize',19,'LineWidth',2.3,'DisplayName','Unique local minimum');

scatter(ax5b,IC(1,:),IC(2,:),75,trajectoryColors,'filled', ...
    'MarkerEdgeColor','k','HandleVisibility','off');
plot(ax5b,zRep(1),zRep(2),'ks','MarkerFaceColor','k', ...
    'MarkerSize',11,'LineWidth',1.7,'HandleVisibility','off');
plot(ax5b,xStarRep(1),xStarRep(2),'p', ...
    'Color',[0.78 0.12 0.06], ...
    'MarkerFaceColor',[0.99 0.83 0.19], ...
    'MarkerSize',19,'LineWidth',2.3,'HandleVisibility','off');

% Dashed circle in the right panel: projection of the verification ball.
ang = linspace(0,2*pi,400);
plot(ax5b,zRep(1)+cfg.radius*cos(ang), ...
    zRep(2)+cfg.radius*sin(ang),'k--', ...
    'LineWidth',1.4,'HandleVisibility','off');

axis(ax5a,'equal'); grid(ax5a,'on'); box(ax5a,'on');
xlim(ax5a,zRep(1)+[-0.27 0.27]);
ylim(ax5a,zRep(2)+[-0.27 0.27]);
zlim(ax5a,zRep(3)+[-0.27 0.27]);
view(ax5a,34,25);
xlabel(ax5a,'x1','FontSize',17); ylabel(ax5a,'x2','FontSize',17);
zlabel(ax5a,'x3','FontSize',17);
title(ax5a,'3D trajectories inside Omega_R,z3', ...
      'FontSize',cfg.titleFont);
legend(ax5a,[hOmegaR hStart3 hSeed3 hMin3], ...
    'Location','southoutside','NumColumns',2, ...
    'Interpreter','none','FontSize',cfg.legendFont,'Box','off');
finishAxes(ax5a,cfg);

axis(ax5b,'equal'); grid(ax5b,'on'); box(ax5b,'on');
xlim(ax5b,zRep(1)+[-0.27 0.27]);
ylim(ax5b,zRep(2)+[-0.27 0.27]);
xlabel(ax5b,'x1','FontSize',17); ylabel(ax5b,'x2','FontSize',17);
title(ax5b,'Projection onto the x1-x2 plane', ...
      'FontSize',cfg.titleFont);
finishAxes(ax5b,cfg);
sgtitle(layout5, ...
    'Figure 5. Twenty initial conditions share one certified destination', ...
    'FontSize',20,'FontWeight','bold','FontName','Arial');
exportFigure(fig5,cfg.outDir,'Figure5_Multiple_Certified_Trajectories');

%% TABLE 1. ALL EIGHT CERTIFICATES AND RESULTING LOCAL MINIMA
% ------------------------------------------------------------------------
% This table contains each original seed, the threshold and curvature
% constants, the provably safe step, the final numerical minimum, its
% objective value, and standard optimization stopping statistics.
% ------------------------------------------------------------------------
Seed = (1:nSeeds).';
SignPattern = strings(nSeeds,1);
Seed_x1 = Z(:,1); Seed_x2 = Z(:,2); Seed_x3 = Z(:,3);
Delta = zeros(nSeeds,1); c0 = zeros(nSeeds,1);
deltaCol = delta*ones(nSeeds,1);
etaSafe = zeros(nSeeds,1); etaUsed = eta*ones(nSeeds,1);
Min_x1 = Xstar(:,1); Min_x2 = Xstar(:,2); Min_x3 = Xstar(:,3);
FinalObjective = zeros(nSeeds,1);
FinalObjectiveGap = zeros(nSeeds,1);
Iterations = zeros(nSeeds,1);
FinalGradNorm = zeros(nSeeds,1);
CPU_s = zeros(nSeeds,1);
Certified = false(nSeeds,1);

for i=1:nSeeds
    SignPattern(i) = string(cert(i).signText);
    Delta(i) = cert(i).Delta;
    c0(i) = cert(i).c0;
    etaSafe(i) = cert(i).etaSafe;
    FinalObjective(i) = stFun(seedRuns{i}.x);
    FinalObjectiveGap(i) = max(FinalObjective(i)-Fstar(i),0);
    Iterations(i) = seedRuns{i}.iterations;
    FinalGradNorm(i) = seedRuns{i}.finalGradNorm;
    CPU_s(i) = seedRuns{i}.cpu;
    Certified(i) = seedRuns{i}.converged;
end

Table1 = table(Seed,SignPattern,Seed_x1,Seed_x2,Seed_x3, ...
    Delta,c0,deltaCol,etaSafe,etaUsed, ...
    Min_x1,Min_x2,Min_x3,FinalObjective,FinalObjectiveGap,Iterations, ...
    FinalGradNorm,CPU_s,Certified, ...
    'VariableNames',{'Seed','SignPattern','Seed_x1','Seed_x2','Seed_x3', ...
    'Delta','c0','delta','etaSafe','etaUsed', ...
    'Min_x1','Min_x2','Min_x3','FinalObjective','FinalObjectiveGap', ...
    'Iterations', ...
    'FinalGradNorm','CPU_s','Converged'});

disp(' '); disp('TABLE 1: ALL EIGHT CERTIFIED INITIALIZATIONS');
disp(Table1);
writetable(Table1,fullfile(cfg.outDir,'Table1_All_Eight_Seeds.csv'));

%% TABLE 2. FAIR INITIALIZATION AND COMPUTATIONAL COMPARISON
% ------------------------------------------------------------------------
% Methods compared:
%   A. Geometry-seeded GD, 8 certified seeds, same safe fixed step.
%   B. Random-start GD, 8 random starts per batch, SAME fixed step.
%   C. Random-start GD with Armijo backtracking, SAME random starts as B.
%
% WHY BATCHES? The geometry-guided method uses 8 starts to cover 8 sign
% components. Each random batch also has exactly 8 starts. Repeating the
% random batches estimates their ability to find the best and distinct
% minima without favoring a single convenient random draw.
%
% IMPORTANT: The geometry-guided row includes preselected seed verification
% time but does not include automatic global search for those seeds. Hence
% Table 2 must NOT be described as proof of overall speed superiority.
% ------------------------------------------------------------------------
runRecords = struct('Method',{},'Batch',{},'Trial',{}, ...
    'Success',{},'MinID',{},'Iterations',{},'GradEvals',{}, ...
    'FuncEvals',{},'FinalF',{},'FinalGrad',{},'CPU_s',{});

for i=1:nSeeds
    q = seedRuns{i};
    [minID,minDistance] = identifyMinimum(q.x,Xstar);
    success = q.converged && minDistance<=1e-3;
    runRecords(end+1) = recordRun('Geometry-seeded GD',1,i, ...
        q,success,minID); %#ok<SAGROW>
end

for b=1:cfg.nRandomBatches
    % Exact same eight random starts are used for the two random baselines.
    starts = -cfg.randomBoxHalf + 2*cfg.randomBoxHalf*rand(3,nSeeds);
    for j=1:nSeeds
        x0 = starts(:,j);
        qFixed = fixedGD(x0,eta,cfg.tol,cfg.maxIter,false);
        [minID,distToMin] = identifyMinimum(qFixed.x,Xstar);
        success = qFixed.converged && distToMin<=1e-3;
        runRecords(end+1) = recordRun('Random-start GD',b,j, ...
            qFixed,success,minID); %#ok<SAGROW>

        qArmijo = armijoGD(x0,cfg.tol,cfg.maxIter);
        [minID,distToMin] = identifyMinimum(qArmijo.x,Xstar);
        success = qArmijo.converged && distToMin<=1e-3;
        runRecords(end+1) = recordRun('Random-start Armijo GD',b,j, ...
            qArmijo,success,minID); %#ok<SAGROW>
    end
end

AllRuns = struct2table(runRecords);
writetable(AllRuns,fullfile(cfg.outDir,'Table2_Individual_Runs.csv'));

methodNames = {'Geometry-seeded GD';'Random-start GD'; ...
               'Random-start Armijo GD'};
nMethods = numel(methodNames);
Method = strings(nMethods,1);
Batches = zeros(nMethods,1);
StartsPerBatch = nSeeds*ones(nMethods,1);
ConvergedToMinimumPct = zeros(nMethods,1);
AvgDistinctMinima = zeros(nMethods,1);
BestMinFoundPct = zeros(nMethods,1);
MedianIterations = zeros(nMethods,1);
MedianGradEvals = zeros(nMethods,1);
MedianFuncEvals = zeros(nMethods,1);
MeanBatchCPU_s = zeros(nMethods,1);
CertificateCheckCPU_s = zeros(nMethods,1);

for m=1:nMethods
    Method(m) = string(methodNames{m});
    mask = strcmp({runRecords.Method},methodNames{m});
    recs = runRecords(mask);
    ids = unique([recs.Batch]);
    Batches(m) = numel(ids);

    ConvergedToMinimumPct(m) = 100*mean([recs.Success]);
    MedianIterations(m) = median([recs.Iterations]);
    MedianGradEvals(m) = median([recs.GradEvals]);
    MedianFuncEvals(m) = median([recs.FuncEvals]);

    distinct = zeros(numel(ids),1);
    bestHit = zeros(numel(ids),1);
    batchCPU = zeros(numel(ids),1);
    for b=1:numel(ids)
        rb = recs([recs.Batch]==ids(b));
        successfulIDs = [rb([rb.Success]).MinID];
        distinct(b) = numel(unique(successfulIDs));
        bestHit(b) = any(successfulIDs==globalBestSeed);
        batchCPU(b) = sum([rb.CPU_s]);
    end

    AvgDistinctMinima(m) = mean(distinct);
    BestMinFoundPct(m) = 100*mean(bestHit);
    MeanBatchCPU_s(m) = mean(batchCPU);
end
CertificateCheckCPU_s(1) = certificateVerificationTime;

Table2 = table(Method,Batches,StartsPerBatch,ConvergedToMinimumPct, ...
    AvgDistinctMinima,BestMinFoundPct,MedianIterations, ...
    MedianGradEvals,MedianFuncEvals,MeanBatchCPU_s, ...
    CertificateCheckCPU_s);

disp(' '); disp('TABLE 2: INITIALIZATION AND COMPUTATIONAL COMPARISON');
disp(Table2);
writetable(Table2,fullfile(cfg.outDir,'Table2_Method_Comparison.csv'));

%% PART 8. FINAL VERIFICATION MESSAGE
% ------------------------------------------------------------------------
% Save critical reproducibility parameters separately from the tables.
% Users can regenerate all figures and tables simply by running this script.
% ------------------------------------------------------------------------
fprintf('\n===========================================================\n');
fprintf('COMPLETED. FILES SAVED TO:\n%s\n',cfg.outDir);
fprintf('Five figures: PNG + editable FIG\n');
fprintf('Two summary tables: CSV\n');
fprintf('One detailed comparison-run log: CSV\n');
fprintf('Common eta=%.9f, tol=%.1e, theta=%.2f\n', ...
        eta,cfg.tol,cfg.theta);
fprintf('Eight-seed convergence count: %d of %d\n', ...
        sum(cellfun(@(q) q.converged,seedRuns)),nSeeds);
fprintf('NOTE: Omega_PD display is clipped; Omega_PD itself is unbounded.\n');
fprintf('NOTE: Random starts outside Omega_R are not theoretically excluded.\n');
fprintf('===========================================================\n');

%% PART 9 / FIGURE 6. RANDOM STARTS: OBJECTIVE VALUE VS GD ITERATION
% ------------------------------------------------------------------------
% THIS IS THE ONLY NEW SIMULATION ADDED TO THE ORIGINAL SCRIPT.
%
% LEFT PANEL -- Ordinary fixed-step GD from RANDOM initial conditions:
%   * Four colors distinguish the four objective-value classes associated
%     with the eight different minima of the 3D Styblinski-Tang function.
%   * The different initializations may approach different local minima.
%   * Three additional RANDOMLY PERTURBED starts near a saddle illustrate
%     that some trajectories may take significantly more iterations.
%   * Because the chosen fixed step is conservative, the objective values
%     should decrease monotonically along the displayed trajectories.
%
% RIGHT PANEL -- NON-MONOTONE OBJECTIVE VALUES (SEPARATE STRESS TEST):
%   * Randomly perturb four points near the negative local minimum.
%   * Use one fixed step size, eta6b, throughout all four runs.
%   * This step exceeds the certified bound. Red triangles mark objective
%     increases greater than 1e-10.
%
% The two panels illustrate different facts, so their step-size rules are
% explicitly separated in both the code and the plot titles.
% ------------------------------------------------------------------------
oldRandomState = rng;
rng(97531,'twister');

% Generate broad random starting points spanning multiple attraction basins.
nBroad = 14;
nNearSaddle = 3;
randomStarts = -cfg.randomBoxHalf + ...
    2*cfg.randomBoxHalf*rand(3,nBroad+nNearSaddle);

% A saddle coordinate is a stationary point of the scalar quartic near zero.
% Random perturbations near it cause a long initial transient before the
% coordinate moves decisively toward one of its two stable scalar minima.
saddleCoordinate = fzero(scalarDerivative,[0,0.5]);
for j=1:nNearSaddle
    column = nBroad+j;
    randomStarts(j,column) = saddleCoordinate + ...
        (2*rand()-1)*1e-9;
end

randomRuns = cell(nBroad+nNearSaddle,1);
for j=1:numel(randomRuns)
    randomRuns{j} = fixedGD(randomStarts(:,j),eta, ...
        cfg.tol,cfg.maxIter,true);
end

fig6 = figure('Color','w','Position',[110 90 1760 790]);
layout6 = tiledlayout(fig6,1,2, ...
    'TileSpacing','compact','Padding','compact');
ax6a = nexttile(layout6,1); hold(ax6a,'on');
ax6b = nexttile(layout6,2); hold(ax6b,'on');

% LEFT: Random initial conditions under the SAME certified small step size.
% Use one legend entry per final-value class, plus one near-saddle entry.
classShown = false(1,4);
saddleShown = false;
iterationTotals = zeros(numel(randomRuns),1);
randomType = strings(numel(randomRuns),1);
randomTarget = strings(numel(randomRuns),1);
randomInitialF = zeros(numel(randomRuns),1);
randomFinalF = zeros(numel(randomRuns),1);

for j=1:numel(randomRuns)
    q = randomRuns{j};
    iterationTotals(j) = q.iterations;
    randomInitialF(j) = q.fHistory(1);
    randomFinalF(j) = q.fHistory(end);
    [nearestID,nearestDistance] = identifyMinimum(q.x,Xstar);
    nPositive = sum(Xstar(nearestID,:)>0);
    randomTarget(j) = string(sprintf('%d positive',nPositive));

    kk = 0:q.iterations;
    if j<=nBroad
        randomType(j) = "Uniform random";
        color = groupColors(nPositive+1,:);
        if ~classShown(nPositive+1)
            plot(ax6a,kk,q.fHistory,'-','Color',color, ...
                'LineWidth',2.4,'DisplayName', ...
                sprintf('Final minimum: %d positive coordinate(s)', ...
                nPositive));
            classShown(nPositive+1) = true;
        else
            plot(ax6a,kk,q.fHistory,'-','Color',color, ...
                'LineWidth',2.4,'HandleVisibility','off');
        end
    else
        randomType(j) = "Random near saddle";
        if ~saddleShown
            plot(ax6a,kk,q.fHistory,'k--','LineWidth',2.7, ...
                'DisplayName','Random perturbation near a saddle');
            saddleShown = true;
        else
            plot(ax6a,kk,q.fHistory,'k--','LineWidth',2.7, ...
                'HandleVisibility','off');
        end
    end

    % Colored final markers make the different final objective levels clear.
    plot(ax6a,kk(end),q.fHistory(end),'o', ...
        'Color',groupColors(nPositive+1,:), ...
        'MarkerFaceColor',groupColors(nPositive+1,:), ...
        'MarkerSize',7,'HandleVisibility','off');

    if q.converged && nearestDistance>1e-3
        warning('A random GD endpoint is stationary but not near a known minimum.');
    end
end

xlabel(ax6a,'GD iteration k','FontSize',17,'FontWeight','bold');
ylabel(ax6a,'Objective value f(x_k)','FontSize',17,'FontWeight','bold');
title(ax6a,'Random starts: different minima and iteration counts', ...
    'FontSize',cfg.titleFont,'FontWeight','bold');
legend(ax6a,'Location','northeast','FontSize',cfg.legendFont, ...
    'Interpreter','none','Box','off');
finishAxes(ax6a,cfg);

% Explain the experimentally observed range of iterations on the plot.
text(ax6a,0.03,0.04, ...
    sprintf('Random runs: %d to %d iterations; seeded median: %.0f', ...
    min(iterationTotals),max(iterationTotals), ...
    median(cellfun(@(q) q.iterations,seedRuns))), ...
    'Units','normalized','FontName','Arial','FontSize',12, ...
    'FontWeight','bold','BackgroundColor','w', ...
    'EdgeColor',[0.65 0.65 0.65],'Margin',6, ...
    'Interpreter','none');

% Figure 6(b) uses the same fixed step throughout all four runs.
nAggressive = 4;
eta6b = 0.06;
aggressiveMaxIter = 120;
aggressiveColors = [0.12 0.44 0.83; 0.91 0.38 0.15; ...
                    0.13 0.65 0.36; 0.64 0.31 0.77];
aggressiveIncreaseCounts = zeros(nAggressive,1);
aggressiveFinalGrad = zeros(nAggressive,1);
aggressiveIterationCounts = zeros(nAggressive,1);

for j=1:nAggressive
    % These are RANDOM perturbations of the all-negative minimum.
    % The reference minimum was computed only for numerical illustration.
    x = [xNeg;xNeg;xNeg] + 0.08*(2*rand(3,1)-1);
    fSeries = zeros(aggressiveMaxIter+1,1);
    fSeries(1) = stFun(x);
    nDone = 0;

    for k=1:aggressiveMaxIter
        if norm(stGrad(x),2)<=cfg.tol
            break;
        end
        x = x - eta6b*stGrad(x);
        nDone = nDone+1;
        fSeries(nDone+1) = stFun(x);
    end
    fSeries = fSeries(1:nDone+1);
    aggressiveIncreaseCounts(j) = sum(diff(fSeries)>1e-10);
    aggressiveFinalGrad(j) = norm(stGrad(x),2);
    aggressiveIterationCounts(j) = nDone;

    plot(ax6b,0:nDone,fSeries,'-', ...
        'Color',aggressiveColors(j,:),'LineWidth',2.7, ...
        'DisplayName',sprintf('Random perturbation %d',j));

    % Red upward triangles mark steps where f(x_{k+1}) > f(x_k).
    increasingIndices = find(diff(fSeries)>1e-10)+1;
    plot(ax6b,increasingIndices-1,fSeries(increasingIndices),'^', ...
        'MarkerSize',7,'MarkerFaceColor',[0.87 0.08 0.08], ...
        'MarkerEdgeColor','k','LineStyle','none', ...
        'HandleVisibility','off');
end

% Add one clean legend proxy for the upward objective changes.
plot(ax6b,nan,nan,'^','MarkerSize',8, ...
    'MarkerFaceColor',[0.87 0.08 0.08], ...
    'MarkerEdgeColor','k','LineStyle','none', ...
    'DisplayName','Objective increases');

xlabel(ax6b,'GD iteration k','FontSize',17,'FontWeight','bold');
ylabel(ax6b,'Objective value f(x_k)','FontSize',17,'FontWeight','bold');
title(ax6b,sprintf('Objective values with a fixed step of %.3f',eta6b), ...
    'FontSize',cfg.titleFont,'FontWeight','bold');
legend(ax6b,'Location','northeast','FontSize',cfg.legendFont, ...
    'Interpreter','none','Box','off');
finishAxes(ax6b,cfg);

sgtitle(layout6, ...
    'Figure 6. Random initializations and an uncertified step-size stress test', ...
    'FontSize',20,'FontWeight','bold','FontName','Arial');
exportFigure(fig6,cfg.outDir, ...
    'Figure6_Random_Initializations_Objective_vs_Iterations');

% Export the individual random-start results for exact reproducibility.
RandomStartsTable = table((1:numel(randomRuns)).',randomType, ...
    randomStarts(1,:).',randomStarts(2,:).',randomStarts(3,:).', ...
    randomTarget,randomInitialF,randomFinalF,iterationTotals, ...
    'VariableNames',{'Run','StartType','Start_x1','Start_x2', ...
    'Start_x3','DestinationClass','InitialObjective', ...
    'FinalObjective','Iterations'});
writetable(RandomStartsTable, ...
    fullfile(cfg.outDir,'Figure6_Random_Start_Summary.csv'));

fprintf('\nADDITIONAL FIGURE 6 SAVED: objective value vs GD iterations.\n');
fprintf('Random-start iteration range: %d to %d; median: %.1f\n', ...
    min(iterationTotals),max(iterationTotals),median(iterationTotals));
fprintf('Fixed step size in Figure 6(b) = %.3f (above the certified bound).\n',eta6b);
fprintf('Aggressive objective increase counts: %s\n', ...
    mat2str(aggressiveIncreaseCounts.'));
fprintf('Aggressive final gradient norms: %s\n', ...
    mat2str(aggressiveFinalGrad.',4));
if ~any(aggressiveIncreaseCounts>0)
    warning(['No objective increases were observed in Figure 6(b). ', ...
             'Recheck the deliberate step-size stress-test parameters.']);
end
rng(oldRandomState);                         % Preserve prior RNG state

%% ======================== LOCAL FUNCTIONS ============================== 
% All helpers are at the end of the script (supported by MATLAB R2022b).

function f = stFun(x)
% Objective function of the 3D Styblinski-Tang problem.
    x = x(:);
    f = 0.5*sum(x.^4-16*x.^2+5*x);
end

function grad = stGrad(x)
% Exact gradient used by both GFD and GD.
    x = x(:);
    grad = 2*x.^3-16*x+2.5;
end

function f = stFunGrid(x1,x2,x3)
% Vectorized objective for evaluating a 3D plotting grid.
    f = 0.5*(x1.^4-16*x1.^2+5*x1 ...
           +x2.^4-16*x2.^2+5*x2 ...
           +x3.^4-16*x3.^2+5*x3);
end

function s = signString(x)
% Text-only sign pattern, such as "-+-". No LaTeX formatting.
    c = repmat('-',1,3);
    c(x(:).'>0) = '+';
    s = c;
end

function run = fixedGD(x0,eta,tol,maxIter,saveHistory)
% Plain fixed-step gradient descent, with accurate evaluation counts.
% saveHistory=true preserves x/f/grad histories for plotting.
    ticLocal = tic;
    x = x0(:);
    fx = stFun(x);
    grad = stGrad(x);
    gf = norm(grad,2);
    nFun = 1; nGrad = 1;
    k = 0;

    if saveHistory
        xHistory = zeros(3,maxIter+1);
        fHistory = zeros(maxIter+1,1);
        gHistory = zeros(maxIter+1,1);
        xHistory(:,1)=x; fHistory(1)=fx; gHistory(1)=gf;
    else
        xHistory = []; fHistory = []; gHistory = [];
    end

    while gf>tol && k<maxIter
        x = x-eta*grad;
        if any(~isfinite(x))
            break;
        end
        fx = stFun(x);
        grad = stGrad(x);
        gf = norm(grad,2);
        nFun = nFun+1; nGrad = nGrad+1;
        k = k+1;
        if saveHistory
            xHistory(:,k+1)=x;
            fHistory(k+1)=fx;
            gHistory(k+1)=gf;
        end
        if ~isfinite(fx) || ~isfinite(gf)
            break;
        end
    end

    run.x = x;
    run.f = fx;
    run.finalGradNorm = gf;
    run.iterations = k;
    run.gradEvals = nGrad;
    run.funcEvals = nFun;
    run.converged = isfinite(gf) && gf<=tol;
    run.cpu = toc(ticLocal);
    if saveHistory
        run.xHistory = xHistory(:,1:k+1);
        run.fHistory = fHistory(1:k+1);
        run.gradHistory = gHistory(1:k+1);
    else
        run.xHistory=[]; run.fHistory=[]; run.gradHistory=[];
    end
end

function run = armijoGD(x0,tol,maxIter)
% Baseline gradient descent with Armijo backtracking line search.
% This is NOT part of the certificate: it is a standard comparison solver.
% Armijo condition: f(x-a*g) <= f(x)-c*a*||g||^2.
    c = 1e-4;
    beta = 0.5;
    maxBacktracks = 50;
    timer = tic;
    x = x0(:);
    fx = stFun(x);
    grad = stGrad(x);
    gf = norm(grad,2);
    nFun = 1; nGrad = 1;
    k = 0;

    while gf>tol && k<maxIter
        step = 1.0;
        succeeded = false;
        for j=1:maxBacktracks
            proposed = x-step*grad;
            fp = stFun(proposed);
            nFun = nFun+1;
            if isfinite(fp) && fp<=fx-c*step*(gf^2)
                succeeded = true;
                break;
            end
            step = beta*step;
        end
        if ~succeeded
            break;
        end
        x = proposed;
        fx = fp;
        grad = stGrad(x);
        gf = norm(grad,2);
        nGrad = nGrad+1;
        k = k+1;
    end

    run.x = x;
    run.f = fx;
    run.finalGradNorm = gf;
    run.iterations = k;
    run.gradEvals = nGrad;
    run.funcEvals = nFun;
    run.converged = isfinite(gf) && gf<=tol;
    run.cpu = toc(timer);
end

function [id,distance] = identifyMinimum(x,Xstar)
% Classify a numerical endpoint by its nearest independently computed
% reference minimum. The caller must separately check stationarity and
% require distance <= 1e-3 to call that classification successful.
    D = bsxfun(@minus,Xstar,x(:).');
    [distance,id] = min(sqrt(sum(D.^2,2)));
end

function rec = recordRun(method,batch,trial,run,success,minID)
% Keep identical comparison fields across all methods for clean CSV output.
    rec.Method = method;
    rec.Batch = batch;
    rec.Trial = trial;
    rec.Success = logical(success);
    rec.MinID = minID;
    rec.Iterations = run.iterations;
    rec.GradEvals = run.gradEvals;
    rec.FuncEvals = run.funcEvals;
    rec.FinalF = run.f;
    rec.FinalGrad = run.finalGradNorm;
    rec.CPU_s = run.cpu;
end

function finishAxes(ax,cfg)
% Uniform thick, large, non-LaTeX graphics formatting.
    set(ax,'FontName','Arial','FontSize',cfg.axisFont, ...
        'FontWeight','bold','LineWidth',1.8, ...
        'TickLabelInterpreter','none','Box','on', ...
        'GridAlpha',0.20,'MinorGridAlpha',0.10);
    grid(ax,'on');
end

function exportFigure(fig,outDir,baseName)
% PNG for manuscript use, MATLAB FIG for later graphical editing.
    exportgraphics(fig,fullfile(outDir,[baseName '.png']), ...
                   'Resolution',300,'BackgroundColor','white');
    savefig(fig,fullfile(outDir,[baseName '.fig']));
end
