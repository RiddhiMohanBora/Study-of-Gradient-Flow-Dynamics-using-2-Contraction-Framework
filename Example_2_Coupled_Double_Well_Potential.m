


%% COUPLED DOUBLE-WELL: CERTIFIED AND RANDOM-START GRADIENT DESCENT
% ========================================================================
% MATLAB R2022b | No additional toolboxes required
%
% Objective (the three-variable coupled double-well potential):
%
%   f(x) = (1/4)*(x1^2-1)^2 + (x2-x1/4)^2 + (x3-x1/4)^2.
%
% The EXACT gradient, Hessian and their formulas appear in the local
% functions at the end of this file.
%
% WHAT THIS SCRIPT PRODUCES
%   Figure 1: 3D certified initialization regions Omega_R,z+ and Omega_R,z-
%             with verification balls, seed points, minima and saddle.
%   Figure 2: f(x_k) versus GD iteration k, for many CERTIFIED starts.
%   Figure 3: f(x_k) versus GD iteration k, for RANDOM starts.
%   Figure 4: f(x_k) versus GD iteration k, with randomly changing step
%             sizes: (a) certified-safe, (b) deliberately aggressive.
%
% Four figure windows are produced because the requested 3D visualization
% is in addition to the three requested objective-convergence experiments.
%
% Outputs: editable .fig figures, 300-dpi .png figures, and CSV tables.
%
% IMPORTANT DISTINCTIONS
%   * Certified starts satisfy BOTH ||x0-z|| <= r and f(x0) <= c0.
%   * Fixed 0 < eta <= 1/L is used for certified gradient descent.
%   * Random starts outside Omega_R do NOT have a regional guarantee.
%   * The aggressive random-step experiment is UNcertified; increases in
%     f(x_k) are possible, but are NOT a property of the certified method.
%   * Since f(x) >= 0 is scalar, ||f(x_k)||_2 = |f(x_k)| = f(x_k).
%     We plot the true f(x_k); a floor is applied only for log display.
% ========================================================================

clear; clc; close all;
rng(20261116, 'twister');  % Reproducible random initializations/steps

%% PART 0. OUTPUT FOLDER AND FIGURE APPEARANCE
% Large Arial fonts, white backgrounds and thick visible curves.

outDir = fullfile(pwd, 'DW_Certified_GD_Results');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

set(groot, 'defaultFigureColor', 'w');
set(groot, 'defaultAxesFontName', 'Arial');
set(groot, 'defaultAxesFontSize', 15);
set(groot, 'defaultAxesFontWeight', 'bold');
set(groot, 'defaultAxesLineWidth', 1.3);
set(groot, 'defaultTextFontName', 'Arial');
set(groot, 'defaultTextInterpreter', 'none');
set(groot, 'defaultLegendInterpreter', 'none');
set(groot, 'defaultAxesTickLabelInterpreter', 'none');

blue     = [0.09 0.40 0.78];
red      = [0.85 0.27 0.20];
purple   = [0.50 0.25 0.67];
darkGray = [0.24 0.25 0.28];
plotFloor = 1e-22;  % For semilogy ONLY (never changes the objective)

%% PART 1. EXACT ANALYTICAL CERTIFICATES
% These quantities follow the determinant/norm certificate in the paper.
% No minimum location is used for the certificate calculations.
%
%   z+ = (1, 1/4, 51/200), z- = -z+
%   r = 1/4, theta = 1/2
%   d = 11/4 <= det(H(x)) throughout each verification ball
%   ||H(x)||_inf <= 79/16 < L = 5
%   delta = d/L^2 = 11/100
%   Delta = delta*r^2/2 - r*||grad f(z)|| > 0
%   c0 = f(z) + theta*Delta
%
% The exact equilibrium positions are only used LATER to check simulation
% accuracy and to mark the minima in the 3D figure.

Z = [ 1,  1/4,  51/200;
     -1, -1/4, -51/200];     % One seed per row

r = 1/4;
theta = 1/2;
d = 11/4;
L = 5;
delta = d / L^2;
etaCertified = 1/L;            % The algorithm's eta = 0.2
gradTol = 1e-10;
maxIter = 3000;

nRegions = size(Z,1);
cert = repmat(struct('z',zeros(3,1), 'fz',0,'gradz',0, ...
                     'Delta',0,'c0',0,'delta',0,'eta',0),nRegions,1);

fprintf('\n=========================================================\n');
fprintf(' PART 1: CERTIFICATE CONSTANTS AND VERIFIED SEEDS\n');
fprintf('=========================================================\n');

for i = 1:nRegions
    z = Z(i,:).';
    fz = dwObjective(z);
    gradz = norm(dwGradient(z),2);
    Delta = 0.5*delta*r^2 - r*gradz;
    c0 = fz + theta*Delta;

    if Delta <= 0
        error('Seed %d fails the positive boundary-energy gap.',i);
    end

    % Each verification ball satisfies |x1| >= 3/4.
    % Therefore det(H(x)) >= 11/4 and ||H(x)||_inf <= 79/16 < 5.
    if abs(z(1))-r < 3/4-1e-13
        error('Seed %d fails the required ball inclusion.',i);
    end

    cert(i).z = z;
    cert(i).fz = fz;
    cert(i).gradz = gradz;
    cert(i).Delta = Delta;
    cert(i).c0 = c0;
    cert(i).delta = delta;
    cert(i).eta = etaCertified;

    fprintf('Region %d: z = [%+.5f, %+.5f, %+.5f]\n',i,z);
    fprintf('    f(z) = %.12g; ||grad f(z)|| = %.12g\n',fz,gradz);
    fprintf('    Delta = %.12g > 0; c0 = %.12g\n',Delta,c0);
    fprintf('    d = %.6f, L = %.6f, delta = %.6f, eta = %.6f\n', ...
        d,L,delta,etaCertified);
end

% The exact stationary points are known analytically for THIS example.
% They are NOT passed to any certification or gradient-descent routine.
xExact = [ 1,  1/4,  1/4;
          -1, -1/4, -1/4];
xSaddle = [0;0;0];

CertificateTable = table((1:2).',Z(:,1),Z(:,2),Z(:,3), ...
    repmat(r,2,1),repmat(d,2,1),repmat(L,2,1), ...
    repmat(delta,2,1),[cert.fz].',[cert.gradz].', ...
    [cert.Delta].',[cert.c0].',repmat(etaCertified,2,1), ...
    'VariableNames',{'Region','Seed_x1','Seed_x2','Seed_x3', ...
    'Radius','DeterminantLowerBound','HessianNormUpperBound', ...
    'DeltaCurvature','SeedObjective','SeedGradientNorm', ...
    'BoundaryGap','Threshold_c0','EtaUsed'});
writetable(CertificateTable,fullfile(outDir,'DW_Certificate_Parameters.csv'));

%% PART 2. BUILD MANY INITIAL CONDITIONS INSIDE THE TRUE CERTIFIED SET
% An initial point is certified only when
%       norm(x0-z) <= r   AND   f(x0) <= c0.
% We sample in a small neighborhood of each seed, then CHECK both tests.
% This is rejection sampling; no exact equilibrium is used in sampling.
%
% The first start is always the nonstationary seed itself.

nStartsPerRegion = 12;   % Seed + 11 additional certified starts
localSampleRadius = 0.060;
startSets = cell(nRegions,1);

for i = 1:nRegions
    z = cert(i).z;
    starts = zeros(3,nStartsPerRegion);
    starts(:,1) = z;

    for j = 2:nStartsPerRegion
        accepted = false;
        for attempt = 1:20000
            u = randn(3,1);
            u = u/norm(u,2);
            candidate = z + localSampleRadius*rand()^(1/3)*u;

            if norm(candidate-z,2) <= r + 1e-14 && ...
               dwObjective(candidate) <= cert(i).c0 + 1e-14
                starts(:,j) = candidate;
                accepted = true;
                break;
            end
        end
        if ~accepted
            error('Could not sample a certified point in region %d.',i);
        end
    end

    startSets{i} = starts;
    fprintf('\nRegion %d: %d starts satisfy ball and sublevel tests.\n', ...
        i,nStartsPerRegion);
end

%% PART 3. RUN FIXED-STEP CERTIFIED GRADIENT DESCENT
% Implements the algorithm supplied in the manuscript:
%
%   eta = 1/L,
%   x_{k+1} = x_k - eta*grad f(x_k),
%   stop when norm(grad f(x_k)) <= gradTol.
%
% At each iterate we also verify numerically:
%   (i)  ||x_k-z|| <= r;
%   (ii) f(x_k) <= c0.

certRuns = cell(nRegions,nStartsPerRegion);
numCertRows = nRegions*nStartsPerRegion;
CR_Region = zeros(numCertRows,1);
CR_Start = zeros(numCertRows,1);
CR_x0 = zeros(numCertRows,3);
CR_Final = zeros(numCertRows,3);
CR_FinalObjective = zeros(numCertRows,1);
CR_GradNorm = zeros(numCertRows,1);
CR_Iterations = zeros(numCertRows,1);
CR_MaxDistance = zeros(numCertRows,1);
CR_MaxObjective = zeros(numCertRows,1);
CR_Invariant = false(numCertRows,1);
CR_Converged = false(numCertRows,1);

row = 0;
fprintf('\n=========================================================\n');
fprintf(' PART 3: CERTIFIED GRADIENT DESCENT (eta = 1/L)\n');
fprintf('=========================================================\n');

for i = 1:nRegions
    z = cert(i).z;
    for j = 1:nStartsPerRegion
        x0 = startSets{i}(:,j);
        R = runDoubleWellGD(x0,@(k) etaCertified,maxIter,gradTol);
        certRuns{i,j} = R;

        maxDistance = max(sqrt(sum((R.X-z).^2,1)));
        maxObjective = max(R.F);
        stayedInside = maxDistance <= r+1e-10 && ...
                       maxObjective <= cert(i).c0+1e-10;

        if ~stayedInside
            error('Certified run (%d,%d) left the certified region!',i,j);
        end
        if ~R.converged
            warning('Certified run (%d,%d) did not reach the tolerance.',i,j);
        end

        row = row+1;
        CR_Region(row) = i;
        CR_Start(row) = j;
        CR_x0(row,:) = x0.';
        CR_Final(row,:) = R.X(:,end).';
        CR_FinalObjective(row) = R.F(end);
        CR_GradNorm(row) = R.G(end);
        CR_Iterations(row) = R.iterations;
        CR_MaxDistance(row) = maxDistance;
        CR_MaxObjective(row) = maxObjective;
        CR_Invariant(row) = stayedInside;
        CR_Converged(row) = R.converged;
    end

    ii = CR_Region == i;
    target = xExact(i,:).';
    errToMinimum = max(vecnorm(CR_Final(ii,:).'-target,2,1));
    fprintf('Region %d: %d/%d converged; iterations %d to %d.\n', ...
        i,sum(CR_Converged(ii)),sum(ii),min(CR_Iterations(ii)),max(CR_Iterations(ii)));
    fprintf('           Max final error from known minimum = %.4e\n',errToMinimum);
end

CertifiedTable = table(CR_Region,CR_Start,CR_x0(:,1),CR_x0(:,2), ...
    CR_x0(:,3),CR_Final(:,1),CR_Final(:,2),CR_Final(:,3), ...
    CR_FinalObjective,CR_GradNorm,CR_Iterations,CR_MaxDistance, ...
    CR_MaxObjective,CR_Invariant,CR_Converged, ...
    'VariableNames',{'Region','StartNumber','Start_x1','Start_x2', ...
    'Start_x3','Final_x1','Final_x2','Final_x3','FinalObjective', ...
    'FinalGradientNorm','Iterations','MaxDistanceFromSeed', ...
    'MaxObjectiveAlongRun','StayedInsideCertificate','Converged'});
writetable(CertifiedTable,fullfile(outDir,'DW_Certified_GD_Runs.csv'));

%% PART 4. FIGURE 1: 3D CERTIFIED INITIALIZATION REGIONS
% Omega_R,z = {x: norm(x-z) <= r and f(x) <= c0}.
% The STRICT boundary gap ensures that f(x)=c0 is entirely INSIDE
% B_r(z). Consequently the isosurface f(x)=c0 is the actual boundary of
% Omega_R,z (no separate ball-boundary clipping is required).
%
% Left: global view of both regions, larger verification balls, minima,
%       saddle and positive-curvature half-space boundaries.
% Right: zoom near z+; the initializations and certified sublevel region
%        are visible in more detail.

fig1 = figure('Name','Figure 1 - 3D Certified Initialization Regions', ...
    'Color','w','Position',[45 60 1620 690]);
tl = tiledlayout(fig1,1,2,'TileSpacing','compact','Padding','compact');

ax1 = nexttile(tl,1); hold(ax1,'on');
[PP,QQ] = meshgrid(linspace(-0.68,0.68,2),linspace(-0.68,0.68,2));
for sgn = [-1,1]
    % Boundary plane x1 = +/- 1/sqrt(3) of Omega_PD.
    surf(ax1,sgn/sqrt(3)*ones(size(PP)),PP,QQ, ...
        'FaceColor',[0.48 0.47 0.50], 'FaceAlpha',0.10, ...
        'EdgeColor','none','HandleVisibility','off');
end

[ux,uy,uz] = sphere(48);
for i = 1:nRegions
    zi = cert(i).z;
    clr = blue;
    if i == 2, clr = red; end

    % Large, lightly shaded closed verification ball of radius r.
    surf(ax1,zi(1)+r*ux,zi(2)+r*uy,zi(3)+r*uz, ...
        'FaceColor',clr,'FaceAlpha',0.055,'EdgeColor','none', ...
        'HandleVisibility','off');
end

hP = plotCertificateIsosurface(ax1,cert(1).z,cert(1).c0,blue,0.82);
hM = plotCertificateIsosurface(ax1,cert(2).z,cert(2).c0,red,0.82);
hStart = scatter3(ax1,Z(:,1),Z(:,2),Z(:,3),105, ...
    [0.95 0.62 0.08],'o','filled','MarkerEdgeColor','k','LineWidth',1.5);
hMin = scatter3(ax1,xExact(:,1),xExact(:,2),xExact(:,3), ...
    180,'k','p','filled','MarkerEdgeColor','w','LineWidth',1.2);
hSaddle = scatter3(ax1,xSaddle(1),xSaddle(2),xSaddle(3), ...
    125,purple,'x','LineWidth',3.3);

for i = 1:nRegions
    scatter3(ax1,startSets{i}(1,:),startSets{i}(2,:), ...
        startSets{i}(3,:),20,darkGray,'filled', ...
        'MarkerFaceAlpha',0.70,'HandleVisibility','off');
end

xlabel(ax1,'x_1'); ylabel(ax1,'x_2'); zlabel(ax1,'x_3');
title(ax1,'Both certified regions and verification balls');
axis(ax1,'equal');
xlim(ax1,[-1.40 1.40]); ylim(ax1,[-0.73 0.73]); zlim(ax1,[-0.73 0.73]);
view(ax1,[-34 23]); grid(ax1,'on'); box(ax1,'on');
legend(ax1,[hP hM hStart hMin hSaddle], ...
    {'Certified region (+)','Certified region (-)', ...
     'Nonstationary seeds','Two minima','Index-1 saddle'}, ...
    'Location','northeast','FontSize',11);

ax2 = nexttile(tl,2); hold(ax2,'on');
plotCertificateIsosurface(ax2,cert(1).z,cert(1).c0,blue,0.50);
scatter3(ax2,startSets{1}(1,:),startSets{1}(2,:), ...
    startSets{1}(3,:),55,blue,'o','filled', ...
    'MarkerEdgeColor','k','LineWidth',0.8);
scatter3(ax2,cert(1).z(1),cert(1).z(2),cert(1).z(3), ...
    125,[0.95 0.62 0.08],'o','filled','MarkerEdgeColor','k','LineWidth',1.5);
scatter3(ax2,xExact(1,1),xExact(1,2),xExact(1,3), ...
    200,'k','p','filled','MarkerEdgeColor','w','LineWidth',1.0);
xlabel(ax2,'x_1'); ylabel(ax2,'x_2'); zlabel(ax2,'x_3');
title(ax2,'Zoom: certified region near the positive minimum');
axis(ax2,'equal');
xlim(ax2,[0.944 1.056]); ylim(ax2,[0.195 0.310]); zlim(ax2,[0.195 0.310]);
view(ax2,[37 23]); grid(ax2,'on'); box(ax2,'on');

styleAxes(ax1); styleAxes(ax2);
saveFigure(fig1,outDir,'Figure1_3D_Certified_Regions');

%% PART 5. FIGURE 2: CERTIFIED INITIALIZATIONS, f(x_k) VS ITERATION
% Two panels, one per certified region. Thick convergence curves show all
% twelve starts in each region. All trajectories satisfy the certificate.
% The horizontal dashed line is the computed threshold c0.

fig2 = figure('Name','Figure 2 - Certified GD Objective Convergence', ...
    'Color','w','Position',[55 75 1580 660]);
tl = tiledlayout(fig2,1,2,'TileSpacing','compact','Padding','compact');

for i = 1:nRegions
    ax = nexttile(tl,i); hold(ax,'on');
    baseColor = blue;
    if i == 2, baseColor = red; end

    for j = 1:nStartsPerRegion
        R = certRuns{i,j};
        mix = (j-1)/max(1,nStartsPerRegion-1);
        clr = (0.74-0.48*mix)*baseColor + (0.26+0.48*mix)*[1 1 1];
        if j == 1, clr = baseColor; end
        lw = 2.2;
        if j == 1, lw = 3.5; end
        semilogy(ax,0:R.iterations,max(R.F,plotFloor), ...
            'Color',clr,'LineWidth',lw,'HandleVisibility','off');
        semilogy(ax,0,max(R.F(1),plotFloor),'o', ...
            'Color',clr,'MarkerFaceColor',clr,'MarkerSize',6, ...
            'HandleVisibility','off');
    end

    yline(ax,cert(i).c0,'k--','LineWidth',2.1, ...
        'HandleVisibility','off');
    if i == 1
        title(ax,'Certified starts: positive region');
    else
        title(ax,'Certified starts: negative region');
    end
    xlabel(ax,'GD iteration k');
    ylabel(ax,'Objective value f(x_k)');
    grid(ax,'on'); box(ax,'on');
    styleAxes(ax);
end
saveFigure(fig2,outDir,'Figure2_Certified_Starts_f_vs_Iterations');

%% PART 6. FIGURE 3: RANDOM STARTS, FIXED STEP, f(x_k) VS ITERATION
% This experiment illustrates what happens if initializations are NOT
% restricted to Omega_R. The SAME fixed eta=1/L is applied to all runs,
% but the regional certificate does not cover these random starts.
%
% Some random starts reach the positive minimum and some reach the
% negative minimum. Several additional starts are placed at decreasing
% distances from the saddle on both sides of x1=0. Starts closer to the
% saddle spend more iterations near it before moving to a minimum.
%
% IMPORTANT: The two minima both have objective value 0, so f(x_k) alone
% cannot identify which one was reached. We use blue/red curves according
% to the sign of the computed final x1 coordinate.

nUniform = 26;
randomStarts = [ -1.50+3.00*rand(nUniform,1), ...
                 -0.70+1.40*rand(nUniform,1), ...
                 -0.70+1.40*rand(nUniform,1) ];
% Additional near-saddle starts (28 in total, 14 on either side).
% x0 = (+/- epsilon,0,0) approaches the index-1 saddle at the origin.
% Smaller epsilon produces a longer, almost-flat part of the f(x_k) curve.
% Do not use perturbations so tiny that ||grad f(x0)|| <= 1e-9, as the
% algorithm would otherwise stop immediately at an approximate saddle.
nearSaddleMagnitudes = [1e-2; 3e-3; 1e-3; 3e-4; 1e-4; 3e-5; 1e-5; ...
                        3e-6; 1e-6; 3e-7; 1e-7; 3e-8; 1e-8; 3e-9];
nearSaddleStarts = [ nearSaddleMagnitudes, ...
                     zeros(numel(nearSaddleMagnitudes),2); ...
                    -nearSaddleMagnitudes, ...
                     zeros(numel(nearSaddleMagnitudes),2) ];
randomStarts = [randomStarts; nearSaddleStarts];
nRandom = size(randomStarts,1);
randomRuns = cell(nRandom,1);
RS_Minimum = zeros(nRandom,1);
RS_Iterations = zeros(nRandom,1);
RS_FinalF = zeros(nRandom,1);
RS_FinalG = zeros(nRandom,1);
RS_Converged = false(nRandom,1);

fig3 = figure('Name','Figure 3 - Random-Start GD Objective Convergence', ...
    'Color','w','Position',[80 80 1350 680]);
ax3 = axes(fig3); hold(ax3,'on');

for j = 1:nRandom
    R = runDoubleWellGD(randomStarts(j,:).', ...
        @(k) etaCertified,maxIter,1e-9);
    randomRuns{j} = R;

    if R.X(1,end)>=0
        clr = blue;
        RS_Minimum(j) = +1;
    else
        clr = red;
        RS_Minimum(j) = -1;
    end
    if j > nUniform
        clr = purple;  % Emphasize every near-saddle start
        lw = 3.4;
    else
        lw = 1.95;
    end

    semilogy(ax3,0:R.iterations,max(R.F,plotFloor), ...
        'Color',clr,'LineWidth',lw,'HandleVisibility','off');
    semilogy(ax3,0,max(R.F(1),plotFloor),'o', ...
        'Color',clr,'MarkerFaceColor',clr,'MarkerSize',5.5, ...
        'HandleVisibility','off');

    RS_Iterations(j) = R.iterations;
    RS_FinalF(j) = R.F(end);
    RS_FinalG(j) = R.G(end);
    RS_Converged(j) = R.converged;
end

% Legend traces use empty data so every random trajectory need not be
% separately listed. Color indicates the FINAL destination, not the sign
% of the initial x1 coordinate.
semilogy(ax3,nan,nan,'-','Color',blue,'LineWidth',3, ...
    'DisplayName','Converged toward positive minimum');
semilogy(ax3,nan,nan,'-','Color',red,'LineWidth',3, ...
    'DisplayName','Converged toward negative minimum');
semilogy(ax3,nan,nan,'-','Color',purple,'LineWidth',3, ...
    'DisplayName','Starts very close to the saddle');

xlabel(ax3,'GD iteration k');
ylabel(ax3,'Objective value f(x_k)');
title(ax3,'Random initial conditions: same fixed GD step');
legend(ax3,'Location','northeast','FontSize',12);
styleAxes(ax3); grid(ax3,'on'); box(ax3,'on');
saveFigure(fig3,outDir,'Figure3_Random_Starts_f_vs_Iterations');

RandomStartTable = table((1:nRandom).',randomStarts(:,1), ...
    randomStarts(:,2),randomStarts(:,3),RS_Minimum, ...
    RS_Iterations,RS_FinalF,RS_FinalG,RS_Converged, ...
    'VariableNames',{'Run','Start_x1','Start_x2','Start_x3', ...
    'FinalMinimumSign','Iterations','FinalObjective', ...
    'FinalGradientNorm','Converged'});
writetable(RandomStartTable,fullfile(outDir,'DW_Random_Starts.csv'));

fprintf('\n=========================================================\n');
fprintf(' PART 6: RANDOM STARTS WITH FIXED STEP\n');
fprintf('=========================================================\n');
fprintf('%d/%d runs converged; %d to positive minimum; %d to negative.\n', ...
    sum(RS_Converged),nRandom,sum(RS_Minimum==1),sum(RS_Minimum==-1));
fprintf('Iterations range: %d to %d.\n', ...
    min(RS_Iterations),max(RS_Iterations));

%% PART 7. FIGURE 4: RANDOM STEP SIZES, f(x_k) VS ITERATION
% All starts here are selected from the CERTIFIED initialization regions.
% The difference between the two panels is the step-size rule:
%
% (a) SAFE RANDOM STEPS: independent eta_k in [0.03, 1/L].
%     Each step satisfies 0 < eta_k <= 1/L. Objective is monotone and the
%     certified region remains invariant (the theorem also permits varying
%     safe eta_k using the same one-step argument).
%
% (b) AGGRESSIVE RANDOM STEPS: most steps are in [0.07, 0.13], but with
%     probability 15%% a step in [0.98, 1.06] is taken.
%     Such steps can exceed 1/L and are deliberately UNcertified.
%     They can produce increases f(x_{k+1}) > f(x_k). Convergence is NOT
%     guaranteed, although it may occur in the displayed finite runs.
%
% In both cases, the eta values are chosen anew at EVERY iteration.
% The two panels use identical initial points to isolate the effect of eta.

nStepExamplesPerRegion = 5;
nStepRuns = nStepExamplesPerRegion*nRegions;
SW_Type = strings(2*nStepRuns,1);
SW_Region = zeros(2*nStepRuns,1);
SW_Trial = zeros(2*nStepRuns,1);
SW_MinEta = zeros(2*nStepRuns,1);
SW_MaxEta = zeros(2*nStepRuns,1);
SW_Ups = zeros(2*nStepRuns,1);
SW_Iterations = zeros(2*nStepRuns,1);
SW_Converged = false(2*nStepRuns,1);
SW_FinalF = zeros(2*nStepRuns,1);
SW_Invariant = false(2*nStepRuns,1);

fig4 = figure('Name','Figure 4 - Random Step Size Experiments', ...
    'Color','w','Position',[55 75 1610 670]);
tl = tiledlayout(fig4,1,2,'TileSpacing','compact','Padding','compact');
ax4a = nexttile(tl,1); hold(ax4a,'on');
ax4b = nexttile(tl,2); hold(ax4b,'on');

row = 0;
markedIncrease = false;
for i = 1:nRegions
    clr = blue;
    if i == 2, clr = red; end

    for j = 1:nStepExamplesPerRegion
        % Use the SAME certified start for the safe and aggressive trials.
        x0 = startSets{i}(:,j+1);

        safeEtaRule = @(k) 0.03+(etaCertified-0.03)*rand();
        R_safe = runDoubleWellGD(x0,safeEtaRule,maxIter,gradTol);
        safeInvariant = all(vecnorm(R_safe.X-cert(i).z,2,1) <= r+1e-10) ...
                 && all(R_safe.F <= cert(i).c0+1e-10);
        if ~safeInvariant
            error('A safely randomized GD run left Omega_R (region %d).',i);
        end
        if any(diff(R_safe.F)>1e-12)
            error('The safe random-step experiment violated monotone descent.');
        end
        semilogy(ax4a,0:R_safe.iterations,max(R_safe.F,plotFloor), ...
            'Color',clr,'LineWidth',2.2,'HandleVisibility','off');

        row = row+1;
        SW_Type(row) = "Random safe";
        SW_Region(row) = i;
        SW_Trial(row) = j;
        SW_MinEta(row) = min(R_safe.eta);
        SW_MaxEta(row) = max(R_safe.eta);
        SW_Ups(row) = sum(diff(R_safe.F)>1e-14);
        SW_Iterations(row) = R_safe.iterations;
        SW_Converged(row) = R_safe.converged;
        SW_FinalF(row) = R_safe.F(end);
        SW_Invariant(row) = safeInvariant;

        % Deliberately large steps are outside the certified theorem.
        aggressiveEtaRule = @(k) randomAggressiveStep();
        R_big = runDoubleWellGD(x0,aggressiveEtaRule,maxIter,gradTol);
        semilogy(ax4b,0:R_big.iterations,max(R_big.F,plotFloor), ...
            'Color',clr,'LineWidth',2.2,'HandleVisibility','off');

        increases = find(diff(R_big.F)>1e-14)+1; % MATLAB index of NEW f
        if ~markedIncrease && ~isempty(increases)
            % Red triangles mark a subset of actual objective INCREASES.
            take = increases(1:min(14,numel(increases)));
            semilogy(ax4b,take-1,max(R_big.F(take),plotFloor), ...
                '^','Color',[0.12 0.12 0.12], ...
                'MarkerFaceColor',[0.99 0.80 0.10], ...
                'MarkerSize',7.5,'LineWidth',1.3, ...
                'HandleVisibility','off');
            markedIncrease = true;
        end

        bigInvariant = all(vecnorm(R_big.X-cert(i).z,2,1) <= r+1e-10) ...
                 && all(R_big.F <= cert(i).c0+1e-10);
        row = row+1;
        SW_Type(row) = "Aggressive uncertified";
        SW_Region(row) = i;
        SW_Trial(row) = j;
        SW_MinEta(row) = min(R_big.eta);
        SW_MaxEta(row) = max(R_big.eta);
        SW_Ups(row) = sum(diff(R_big.F)>1e-14);
        SW_Iterations(row) = R_big.iterations;
        SW_Converged(row) = R_big.converged;
        SW_FinalF(row) = R_big.F(end);
        SW_Invariant(row) = bigInvariant;
    end
end

xlabel(ax4a,'GD iteration k');
ylabel(ax4a,'Objective value f(x_k)');
title(ax4a,'Safe random steps: 0.03 <= eta_k <= 1/L');
styleAxes(ax4a); grid(ax4a,'on'); box(ax4a,'on');

xlabel(ax4b,'GD iteration k');
ylabel(ax4b,'Objective value f(x_k)');
title(ax4b,'Aggressive random steps (uncertified)');
styleAxes(ax4b); grid(ax4b,'on'); box(ax4b,'on');

saveFigure(fig4,outDir,'Figure4_Random_Step_Sizes_f_vs_Iterations');

RandomStepsTable = table(SW_Type,SW_Region,SW_Trial,SW_MinEta, ...
    SW_MaxEta,SW_Ups,SW_Iterations,SW_FinalF,SW_Converged,SW_Invariant, ...
    'VariableNames',{'StepScheme','Region','Trial','MinStep', ...
    'MaxStep','ObjectiveIncreases','Iterations','FinalObjective', ...
    'Converged','StayedInCertifiedRegion'});
writetable(RandomStepsTable,fullfile(outDir,'DW_Random_Step_Sizes.csv'));

fprintf('\n=========================================================\n');
fprintf(' PART 7: RANDOM STEP-SIZE STUDY\n');
fprintf('=========================================================\n');
fprintf('Safe randomized runs: %d/%d converged; total objective increases: %d\n', ...
    sum(SW_Converged(SW_Type=="Random safe")),nStepRuns, ...
    sum(SW_Ups(SW_Type=="Random safe")));
fprintf('Aggressive runs: %d/%d converged; total objective increases: %d\n', ...
    sum(SW_Converged(SW_Type=="Aggressive uncertified")),nStepRuns, ...
    sum(SW_Ups(SW_Type=="Aggressive uncertified")));

fprintf('\n=========================================================\n');
fprintf(' COMPLETE: Figures and CSVs saved to:\n %s\n',outDir);
fprintf('=========================================================\n');

%% =======================================================================
% LOCAL FUNCTIONS -- All helper routines appear after the main script.
% ========================================================================

function val = dwObjective(x)
% The exact coupled double-well objective. Input x is a 3x1 vector.
    a = x(1); b = x(2); c = x(3);
    val = 0.25*(a^2-1)^2 + (b-a/4)^2 + (c-a/4)^2;
end

function grad = dwGradient(x)
% Analytic gradient, used in every GD update and stopping test.
    a = x(1); b = x(2); c = x(3);
    grad = [a^3-0.75*a-0.5*b-0.5*c;
            2*b-0.5*a;
            2*c-0.5*a];
end

function H = dwHessian(x)
% Analytic Hessian, included for independent numerical verification.
% It is not needed to run the gradient descent iterations themselves.
    a = x(1);
    H = [3*a^2-0.75, -0.5, -0.5;
         -0.5,          2,    0;
         -0.5,          0,    2];
end

function R = runDoubleWellGD(x0,etaRule,maxIter,tol)
% Generic gradient descent with either a fixed or time-varying step size.
%
% etaRule is a function handle taking the iteration index k=0,1,2,...
% and returning the NEXT step size. This function stores the complete
% objective history so we can graph f(x_k) versus k faithfully.
%
% The solver uses a stopping test based on ||grad f||_2, NOT f(x).
    X = zeros(3,maxIter+1);
    F = nan(1,maxIter+1);
    G = nan(1,maxIter+1);
    usedEta = zeros(1,maxIter);

    X(:,1) = x0(:);
    F(1) = dwObjective(X(:,1));
    G(1) = norm(dwGradient(X(:,1)),2);

    steps = 0;
    status = 'Maximum iterations reached';
    for k = 0:maxIter-1
        if G(k+1) <= tol
            status = 'Converged';
            break;
        end
        eta = etaRule(k);
        if ~isscalar(eta) || ~isfinite(eta) || eta<=0
            error('Gradient descent received an invalid step size.');
        end

        xNext = X(:,k+1)-eta*dwGradient(X(:,k+1));
        if any(~isfinite(xNext)) || norm(xNext,2)>1e6
            status = 'Diverged';
            break;
        end

        fNext = dwObjective(xNext);
        if ~isfinite(fNext) || fNext>1e15
            status = 'Diverged';
            break;
        end

        X(:,k+2) = xNext;
        F(k+2) = fNext;
        G(k+2) = norm(dwGradient(xNext),2);
        usedEta(k+1) = eta;
        steps = k+1;
    end

    if G(steps+1) <= tol
        status = 'Converged';
    end

    R.X = X(:,1:steps+1);
    R.F = F(1:steps+1);
    R.G = G(1:steps+1);
    R.eta = usedEta(1:steps);
    R.iterations = steps;
    R.converged = strcmp(status,'Converged');
    R.status = status;
end

function h = plotCertificateIsosurface(ax,z,c0,clr,opacity)
% Draws the true 3D sublevel-set boundary f(x)=c0 near seed z.
% Because the certificate proves the sublevel set does not touch the
% verification ball boundary, this is the boundary of Omega_R,z itself.
    v1 = linspace(z(1)-0.065,z(1)+0.065,85);
    v2 = linspace(z(2)-0.065,z(2)+0.065,85);
    v3 = linspace(z(3)-0.065,z(3)+0.065,85);
    [X,Y,Z] = meshgrid(v1,v2,v3);
    F = 0.25*(X.^2-1).^2 + (Y-X/4).^2 + (Z-X/4).^2;
    fv = isosurface(X,Y,Z,F,c0);
    if isempty(fv.vertices)
        error('Isosurface returned no vertices; enlarge its plotting grid.');
    end
    h = patch(ax,'Faces',fv.faces,'Vertices',fv.vertices, ...
        'FaceColor',clr,'FaceAlpha',opacity, ...
        'EdgeColor','none','FaceLighting','gouraud');
    isonormals(X,Y,Z,F,h);
end

function eta = randomAggressiveStep()
% Random step size at EACH iteration.
% 85%%: modest step; 15%%: deliberately aggressive, unverified step.
    if rand() < 0.15
        eta = 0.98 + 0.08*rand();
    else
        eta = 0.07 + 0.06*rand();
    end
end

function styleAxes(ax)
% Consistent visible typography and axis formatting for publication.
    set(ax,'FontName','Arial','FontWeight','bold','FontSize',15, ...
        'LineWidth',1.3,'TickDir','out');
    ax.XLabel.FontSize = 18;
    ax.XLabel.FontWeight = 'bold';
    ax.YLabel.FontSize = 18;
    ax.YLabel.FontWeight = 'bold';
    if ~isempty(ax.ZLabel.String)
        ax.ZLabel.FontSize = 18;
        ax.ZLabel.FontWeight = 'bold';
    end
    ax.Title.FontSize = 18;
    ax.Title.FontWeight = 'bold';
end

function saveFigure(fig,folder,baseName)
% High-resolution publication image plus an editable MATLAB figure.
    exportgraphics(fig,fullfile(folder,[baseName,'.png']), ...
        'Resolution',300,'BackgroundColor','white');
    savefig(fig,fullfile(folder,[baseName,'.fig']));
end
