function results = run_example1(cfg)
%RUN_EXAMPLE1 Reproduce the three-variable Styblinski-Tang study in Section 5.1.
%   run_example1                         Figures 2-5 and Tables 1-4
%   R = run_example1('MakeFigures',false) Numerical results and raw trajectories
%   run_example1('Radius',1/8,'OutputDir','results_r0125')
%   Base MATLAB R2022b or later. Each row of a user-supplied list is one point.

arguments
    % Seed indices follow Eq. (42). Keep one seed in each sign component.
    cfg.Seeds (8,3) double {mustBeReal,mustBeFinite} = ...
        [-2.90,  2.75, -2.90;  2.75,  2.75,  2.75; ...
         -2.90, -2.90, -2.90; -2.90, -2.90,  2.75; ...
          2.75, -2.90, -2.90;  2.75, -2.90,  2.75; ...
          2.75,  2.75, -2.90; -2.90,  2.75,  2.75]
    cfg.Radius double {mustBeReal,mustBeFinite,mustBePositive} = 1/4
    cfg.Theta (1,1) double {mustBeGreaterThan(cfg.Theta,0),mustBeLessThan(cfg.Theta,1)} = 1/2
    % Empty selects the original common step, printed as 0.0065312 in the paper.
    cfg.StepSize double {mustBeReal,mustBeFinite} = []
    cfg.Tolerance (1,1) double {mustBeFinite,mustBePositive} = 1e-8
    cfg.MaxIterations (1,1) double {mustBeInteger,mustBePositive} = 6000
    cfg.RandomSeed (1,1) double {mustBeInteger,mustBeNonnegative} = 20261111
    cfg.Figure3Count (1,1) double {mustBeInteger,mustBePositive} = 20
    cfg.Figure3Starts (:,3) double {mustBeReal,mustBeFinite} = zeros(0,3)
    cfg.RandomTrials (1,1) double {mustBeInteger,mustBePositive} = 25
    cfg.BoxHalfWidth (1,1) double {mustBeFinite,mustBePositive} = 3.5
    cfg.Table4Starts (:,3) double {mustBeReal,mustBeFinite} = zeros(0,3)
    cfg.Figure5Seed (1,1) double {mustBeInteger,mustBeNonnegative} = 97531
    cfg.Figure5Sampling (1,1) string {mustBeMember(cfg.Figure5Sampling, ...
        ["archived","certified-and-screened"])} = "archived"
    cfg.Figure5Starts (:,3) double {mustBeReal,mustBeFinite} = zeros(0,3)
    cfg.StressStep (1,1) double {mustBeFinite,mustBePositive} = 0.060
    cfg.StressIterations (1,1) double {mustBeInteger,mustBePositive} = 120
    cfg.MakeFigures (1,1) logical = true
    cfg.IncludeSupplement (1,1) logical = false
    cfg.OutputDir (1,1) string = fullfile(fileparts(mfilename('fullpath')),'results')
end

% Certify first. Scalar stationary points are only needed later for scoring
% endpoints, measuring distance errors and constructing the illustrative plots.
timer = tic;
[cert,eta] = certifySeeds(cfg);
verificationSeconds = toc(timer);
Z = cfg.Seeds;
nSeeds = size(Z,1);
reference = Z;
reference(Z < 0) = fzero(@stGrad,[-4,-2]);
reference(Z > 0) = fzero(@stGrad,[2,3.5]);
rep = 3;                                  % z3 in Figures 2(b), 3, 4 and 5(b)
z = Z(rep,:).';
xStar = reference(rep,:).';

seedRuns = cell(nSeeds,1);
for j = 1:nSeeds
    seedRuns{j} = solveGD(Z(j,:).',eta,cfg,true);
    checkRegion(seedRuns{j},Z(j,:).',cert(j,:),j);
end

% Retain the draw order of the supplied study. The plotting functions do
% not draw random numbers. Private streams leave the caller's RNG untouched.
stream = RandStream('mt19937ar','Seed',cfg.RandomSeed,'NormalTransform','Ziggurat');
starts3 = cfg.Figure3Starts;
if isempty(starts3)
    starts3 = sampleCertified(stream,z,cert(rep,:),cfg.Figure3Count);
end
paths3 = cell(size(starts3,1),1);
for j = 1:size(starts3,1)
    point = starts3(j,:).';
    if norm(point-z) > cert.Radius(rep) || stValue(point) > cert.c0(rep)
        error('Example1:InitialPoint','Figure3Starts row %d is outside Omega_R,z3.',j);
    end
    paths3{j} = solveGD(point,eta,cfg,true);
    checkRegion(paths3{j},z,cert(rep,:),rep);
end

starts4 = cfg.Table4Starts;
if isempty(starts4)
    starts4 = (-cfg.BoxHalfWidth + ...
        2*cfg.BoxHalfWidth*rand(stream,3,nSeeds*cfg.RandomTrials)).';
elseif mod(size(starts4,1),nSeeds) ~= 0
    error('Example1:BatchSize','Table4Starts must contain complete batches of eight rows.');
end
randomRuns = cell(size(starts4,1),1);
for j = 1:size(starts4,1)
    randomRuns{j} = solveGD(starts4(j,:).',eta,cfg,false);
end

% Tables 2 and 3 use the actual GD endpoints and stopping statistics.
seedLog = runLog("Certified",Z,seedRuns,reference);
randomLog = runLog("Random",starts4,randomRuns,reference);
runTable = [seedLog; randomLog];
table2 = [cert(:,{'Seed'}),seedLog(:,{'EndX1','EndX2','EndX3','FinalObjective','MetTolerance'})];
table3 = [cert(:,{'Seed'}),seedLog(:,{'Iterations','FinalGradNorm','Elapsed_us','MetTolerance'})];
[~,bestID] = min(stValue(reference.'));
table4 = [summarizeRuns(seedLog,bestID); summarizeRuns(randomLog,bestID)];

% Figure 4 displays linear distance errors on the common axis t = k*eta.
flow = convergenceData(z,xStar,eta,cert.delta(rep),cfg.MaxIterations);
[starts5,kind5] = illustrationStarts(cfg,cert,reference);
paths5 = cell(size(starts5,1),1);
for j = 1:numel(paths5)
    paths5{j} = solveGD(starts5(j,:).',eta,cfg,true);
end
startInfo5 = classifyStarts(starts5,kind5,cert);
if any(startInfo5.Sampling == "Certified region" & startInfo5.CertifiedSeed == 0) || ...
        any(startInfo5.Sampling == "Rayleigh screen" & ~startInfo5.InRayleighScreen)
    error('Example1:Figure5Starts','A Figure 5(a) draw failed its stated membership test.');
end
stress = fixedPath(z,cfg.StressStep,cfg.StressIterations);
stressF = stValue(stress).';

results.settings = cfg;
results.matlabVersion = version;
results.eta = eta;
results.certificateSeconds = verificationSeconds;
results.referenceMinima = reference;
results.table1 = cert;
results.table2 = table2;
results.table3 = table3;
results.table4 = table4;
results.runLog = runTable;
results.seedRuns = seedRuns;
results.figure3Starts = starts3;
results.figure3Runs = paths3;
results.figure4 = flow;
results.table4Starts = starts4;
results.figure5Starts = startInfo5;
results.figure5Runs = paths5;
results.stressPath = stress;
results.stressObjective = stressF;

if ~isfolder(cfg.OutputDir)
    [ok,msg] = mkdir(cfg.OutputDir);
    if ~ok, error('Example1:Output','%s',msg); end
end
writetable(cert,fullfile(cfg.OutputDir,'table1_certificates.csv'));
writetable(table2,fullfile(cfg.OutputDir,'table2_minimizers.csv'));
writetable(table3,fullfile(cfg.OutputDir,'table3_stopping.csv'));
writetable(table4,fullfile(cfg.OutputDir,'table4_comparison.csv'));
writetable(runTable,fullfile(cfg.OutputDir,'table4_runs.csv'));
writetable(startInfo5,fullfile(cfg.OutputDir,'figure5a_starts.csv'));
stressTable = table((0:numel(stressF)-1).',stressF,'VariableNames',{'Iteration','Objective'});
writetable(stressTable,fullfile(cfg.OutputDir,'figure5b_objective.csv'));

if cfg.MakeFigures
    plotGeometry(cert,cfg.OutputDir);
    plotCertifiedPaths(cert(rep,:),xStar,starts3,paths3,cfg.OutputDir);
    plotConvergence(flow,cfg.OutputDir);
    plotRandomAndStress(paths5,startInfo5,stressF,cfg,cfg.OutputDir);
end

if cfg.IncludeSupplement
    armijoRuns = cell(size(randomRuns));
    for j = 1:numel(armijoRuns)
        armijoRuns{j} = solveGD(starts4(j,:).',[],cfg,false);
    end
    armijoLog = runLog("Random Armijo",starts4,armijoRuns,reference);
    results.supplementRuns = [runTable; armijoLog];
    results.supplementSummary = [table4; summarizeRuns(armijoLog,bestID)];
    writetable(results.supplementRuns,fullfile(cfg.OutputDir,'supplement_runs.csv'));
    writetable(results.supplementSummary,fullfile(cfg.OutputDir,'supplement_comparison.csv'));
    if cfg.MakeFigures
        plotSupplement(seedRuns,reference,cfg);
    end
end
save(fullfile(cfg.OutputDir,'example1_data.mat'),'results');
fprintf('Common GD step %.12g (1/L = %.12g). Outputs in %s\n',eta,1/cert.L(1),cfg.OutputDir);
disp(table4(:,{'Method','Trials','MetTolerance','Starts','MeanDistinctMinima','MedianIterations'}));
end

function [cert,eta] = certifySeeds(cfg)
Z = cfg.Seeds;
n = size(Z,1);
r = cfg.Radius(:);
if isscalar(r), r = repmat(r,n,1); end
if numel(r) ~= n || size(unique(sign(Z),'rows'),1) ~= n
    error('Example1:Seeds','Use a common radius or eight radii, and one seed in each sign component.');
end
% Coordinate envelopes on each closed ball imply the inequalities in (41).
lo = abs(Z)-r;
hi = abs(Z)+r;
pairLower = sort(lo.^2,2);
bad = find(any(lo <= sqrt(8/3),2) | sum(pairLower(:,1:2),2) < 11/2,1);
if ~isempty(bad)
    error('Example1:Geometry','The ball around seed %d fails the Omega_PD check (41).',bad);
end
hLo = 6*lo.^2-16;
hHi = 6*hi.^2-16;
d = min(hLo,[],'all')^3;
L = max(hHi,[],'all');
delta = d/L^2;                              % (28), n = 3
fz = stValue(Z.').';
g = vecnorm(stGrad(Z.'),2,1).';
gap = delta*r.^2/2-r.*g;                   % (29), or (45) at r = 1/4
c0 = fz + cfg.Theta*gap;
bad = find(~isfinite(c0) | gap <= 0 | c0 <= fz | c0 >= fz+gap,1);
if ~isempty(bad)
    error('Example1:Gap',['Seed %d has gap %.6g. Choose a seed or radius ' ...
        'with a strictly positive, numerically resolved sublevel gap.'],bad,gap(bad));
end
% The original experiment picked a conservative step using an inner radius.
% Theorem 2 allows any user-selected common step up to 1/L.
innerR = (g+sqrt(g.^2+2*delta*cfg.Theta*gap))/delta;
stepLimit = min(1/L,(r-innerR)./(g+L*innerR));
eta = cfg.StepSize;
if isempty(eta), eta = 0.95*min(stepLimit); end
if ~isscalar(eta) || ~isfinite(eta) || eta <= 0 || eta > 1/L
    error('Example1:Step','The common fixed step must satisfy 0 < StepSize <= %.12g.',1/L);
end
cert = table((1:n).',Z(:,1),Z(:,2),Z(:,3),r,fz,g,gap,c0, ...
    repmat(d,n,1),repmat(L,n,1),repmat(delta,n,1),innerR,stepLimit,repmat(eta,n,1), ...
    'VariableNames',{'Seed','SeedX1','SeedX2','SeedX3','Radius','SeedObjective', ...
    'SeedGradNorm','Delta','c0','d','L','delta','InnerRadius','OriginalStepLimit','StepUsed'});
end

function y = stTerm(u)
y = 0.5*(u.^4-16*u.^2+5*u);
end

function f = stValue(X)
% Each column is a 3D point. This convention is also used for trajectories.
f = sum(stTerm(X),1);
end

function g = stGrad(x)
g = 2*x.^3-16*x+2.5;
end

function starts = sampleCertified(stream,z,c,count)
% The original sample contains z followed by count-1 random accepted points.
starts = zeros(count,3);
starts(1,:) = z.';
accepted = 1;
attempts = 0;
while accepted < count
    attempts = attempts+1;
    if attempts > max(200000,10000*count)
        error('Example1:Sampling','Sampling is inefficient here. Supply Figure3Starts inside Omega_R,z3.');
    end
    direction = randn(stream,3,1);
    direction = direction/norm(direction);
    point = z+c.Radius*rand(stream)^(1/3)*direction;
    margin = min(1e-12,(c.c0-c.SeedObjective)/2);
    if stValue(point) <= c.c0-margin
        accepted = accepted+1;
        starts(accepted,:) = point.';
    end
end
end

function run = solveGD(x,eta,cfg,keepHistory)
% Empty eta selects Armijo backtracking on the same steepest-descent direction.
timer = tic;
f = stValue(x);
g = stGrad(x);
gn = norm(g);
nfe = 1;
k = 0;
X = []; F = []; G = [];
if keepHistory
    X = zeros(3,cfg.MaxIterations+1);
    F = zeros(1,cfg.MaxIterations+1);
    G = zeros(1,cfg.MaxIterations+1);
    X(:,1) = x; F(1) = f; G(1) = gn;
end
while isfinite(gn) && isfinite(f) && gn > cfg.Tolerance && k < cfg.MaxIterations
    if isempty(eta)
        a = 1;
        accepted = false;
        for trial = 1:50
            next = x-a*g;
            fn = stValue(next);
            nfe = nfe+1;
            if isfinite(fn) && fn <= f-1e-4*a*gn^2
                accepted = true;
                break
            end
            a = 0.5*a;
        end
        if ~accepted, break; end
    else
        next = x-eta*g;
        fn = stValue(next);
        nfe = nfe+1;
    end
    x = next; f = fn;
    g = stGrad(x);
    gn = norm(g);
    k = k+1;
    if keepHistory
        X(:,k+1) = x; F(k+1) = f; G(k+1) = gn;
    end
end
elapsed = toc(timer);
if keepHistory
    X = X(:,1:k+1); F = F(1:k+1); G = G(1:k+1);
end
run = struct('x',x,'f',f,'gradNorm',gn,'iterations',k,'funcEvals',nfe, ...
    'gradEvals',k+1,'elapsed',elapsed,'metTolerance',isfinite(f) && gn <= cfg.Tolerance, ...
    'X',X,'F',F,'G',G);
end

function checkRegion(run,z,c,j)
% Check every saved iterate. Allow a few ulps in membership comparisons.
distance = vecnorm(run.X-z,2,1);
radTol = 64*eps(max([1;abs(z);c.Radius]));
fTol = 64*eps(max(1,abs(c.c0)));
if any(~isfinite(distance) | distance > c.Radius+radTol) || ...
        any(~isfinite(run.F) | run.F > c.c0+fTol)
    error('Example1:Invariance','A saved iterate failed a membership check for seed %d.',j);
end
end

function logTable = runLog(method,starts,runs,reference)
% A stationary endpoint is counted as a minimum when its distance from an
% independently computed minimum is <= 1e-3. IDs refer to rows of Eq. (42).
n = size(starts,1);
nSeeds = size(reference,1);
q = vertcat(runs{:});
last = [q.x].';
minID = zeros(n,1); nearest = inf(n,1);
for j = 1:n
    if all(isfinite(last(j,:)))
        [nearest(j),id] = min(vecnorm(reference-last(j,:),2,2));
        if q(j).metTolerance && nearest(j) <= 1e-3, minID(j) = id; end
    end
end
index = (0:n-1).';
logTable = table(repmat(method,n,1),floor(index/nSeeds)+1,mod(index,nSeeds)+1, ...
    starts(:,1),starts(:,2),starts(:,3),last(:,1),last(:,2),last(:,3), ...
    [q.f].',[q.iterations].',[q.gradNorm].',[q.metTolerance].',minID,nearest, ...
    [q.gradEvals].',[q.funcEvals].',1e6*[q.elapsed].', ...
    'VariableNames',{'Method','Trial','Start','StartX1','StartX2','StartX3', ...
    'EndX1','EndX2','EndX3','FinalObjective','Iterations','FinalGradNorm', ...
    'MetTolerance','MinID','DistanceToNearestMinimum','GradEvals','FuncEvals','Elapsed_us'});
end

function summary = summarizeRuns(t,bestID)
nTrials = max(t.Trial);
distinct = zeros(nTrials,1); bestHit = false(nTrials,1);
for b = 1:nTrials
    ids = t.MinID(t.Trial == b & t.MinID > 0);
    distinct(b) = numel(unique(ids));
    bestHit(b) = any(ids == bestID);
end
summary = table(t.Method(1),nTrials,height(t)/nTrials,height(t),sum(t.MetTolerance), ...
    nnz(t.MinID),mean(distinct),median(t.Iterations),median(t.GradEvals), ...
    median(t.FuncEvals),100*mean(bestHit),sum(t.Elapsed_us)/(1e6*nTrials), ...
    'VariableNames',{'Method','Trials','StartsPerTrial','Starts','MetTolerance', ...
    'ReachedMinimum','MeanDistinctMinima','MedianIterations','MedianGradEvals', ...
    'MedianFuncEvals','BestFoundPercent','MeanSolverSecondsPerTrial'});
end

function X = fixedPath(x,step,nSteps)
% Full fixed-horizon trajectory, including k=0, for Figures 4 and 5(b).
X = zeros(3,nSteps+1);
X(:,1) = x;
for k = 1:nSteps
    x = x-step*stGrad(x);
    if any(~isfinite(x)) || ~isfinite(stValue(x))
        warning('Example1:Overflow','Fixed-step trajectory overflowed at k=%d; keeping finite iterates.',k);
        X = X(:,1:k);
        return
    end
    X(:,k+1) = x;
end
end

function data = convergenceData(z,xStar,eta,delta,maxIterations)
tEnd = 1.5;
odeOptions = odeset('RelTol',1e-11,'AbsTol',1e-12);
[t,path] = ode45(@(~,x) -stGrad(x),linspace(0,tEnd,450),z,odeOptions);
X = fixedPath(z,eta,min(ceil(tEnd/eta),maxIterations));
k = (0:size(X,2)-1).';
initialError = norm(z-xStar);
data = struct('t',t,'flowError',vecnorm(path-xStar.',2,2), ...
    'flowBound',initialError*exp(-delta*t),'k',k,'tGD',eta*k, ...
    'gdError',vecnorm(X-xStar,2,1).','gdBound',initialError*(1-eta*delta).^k);
end

function [starts,kind] = illustrationStarts(cfg,cert,reference)
% The archived draws reproduce the original curves. The alternative samples
% the two sets described in the revised caption and verifies membership.
if ~isempty(cfg.Figure5Starts)
    starts = cfg.Figure5Starts;
    kind = repmat("User supplied",size(starts,1),1);
    return
end
s = RandStream('mt19937ar','Seed',cfg.Figure5Seed);
middle = fzero(@stGrad,[0,0.5]);
if cfg.Figure5Sampling == "certified-and-screened"
    n = height(cert);
    starts = zeros(n+3,3);
    for j = 1:n
        pair = sampleCertified(s,cfg.Seeds(j,:).',cert(j,:),2);
        starts(j,:) = pair(2,:);
    end
    for j = 1:3
        % The other coordinates are local minima of the scalar quartic.
        point = reference(j,:);
        point(j) = middle+(-1)^j*(0.5+rand(s))*1e-6;
        starts(n+j,:) = point;
    end
    kind = [repmat("Certified region",n,1); repmat("Rayleigh screen",3,1)];
    return
end
nBox = 14;
X = -cfg.BoxHalfWidth+2*cfg.BoxHalfWidth*rand(s,3,nBox+3);
for j = 1:3
    X(j,nBox+j) = middle+(2*rand(s)-1)*1e-9;
end
starts = X.';
kind = [repmat("Box uniform",nBox,1); repmat("Near middle root",3,1)];
end

function info = classifyStarts(starts,kind,cert)
% Test (41), the Rayleigh screen and both defining inequalities of Omega_R.
Z = cert{:,{'SeedX1','SeedX2','SeedX3'}};
square = sort(starts.^2,2);
inOmega2 = sum(square(:,1:2),2) >= 11/2;
inScreen = inOmega2 & square(:,1) <= 53/20;
inPD = inOmega2 & square(:,1) > 8/3;
seedID = zeros(size(starts,1),1);
f = stValue(starts.').';
for j = 1:height(cert)
    inside = vecnorm(starts-Z(j,:),2,2) <= cert.Radius(j) & f <= cert.c0(j);
    seedID(inside) = j;
end
supplied = kind == "User supplied";
kind(supplied & inScreen) = "Rayleigh screen";
kind(supplied & seedID > 0) = "Certified region";
info = table(kind,starts(:,1),starts(:,2),starts(:,3),f,inOmega2,inScreen,inPD,seedID, ...
    'VariableNames',{'Sampling','StartX1','StartX2','StartX3','InitialObjective', ...
    'InOmega2','InRayleighScreen','InOmegaPD','CertifiedSeed'});
end

function plotGeometry(cert,outDir)
Z = cert{:,{'SeedX1','SeedX2','SeedX3'}};
clip = max(3.5,max(abs(Z)+cert.Radius,[],'all')+0.05);
v = linspace(0,clip+0.2,75);
[U,V,W] = meshgrid(v,v,v);
% Level zero is the boundary of the closure of the positive component,
% clipped to the display box. Reflect it to obtain each sign component.
score = min(min(U.^2,V.^2),W.^2)-8/3;
score = min(score,min(min(U.^2+V.^2,U.^2+W.^2),V.^2+W.^2)-11/2);
score = min(score,clip-max(max(U,V),W));
fv = isosurface(U,V,W,score,0);
colors = [0.09 0.42 0.82; 0.90 0.34 0.18; 0.13 0.60 0.31; 0.62 0.30 0.73; ...
          0.93 0.63 0.12; 0.02 0.65 0.70; 0.85 0.20 0.49; 0.35 0.36 0.38];
[sx,sy,sz] = sphere(28);
fig = studyFigure('Figure 2 - Positive-definite regions',1120,510);
t = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for panel = 1:2
    ax = plotAxes(t);
    if panel == 1, selected = 1:height(cert); else, selected = 3; end
    for j = selected
        z = Z(j,:); r = cert.Radius(j);
        region = patch(ax,'Faces',fv.faces,'Vertices',fv.vertices.*sign(z), ...
            'FaceColor',colors(j,:),'FaceAlpha',0.16,'EdgeColor','none');
        ball = surf(ax,z(1)+r*sx,z(2)+r*sy,z(3)+r*sz,'FaceColor',colors(j,:), ...
            'FaceAlpha',0.52,'EdgeAlpha',0.12,'EdgeColor',colors(j,:));
        seed = plot3(ax,z(1),z(2),z(3),'ko','MarkerFaceColor','k','MarkerSize',5);
        text(ax,z(1)+0.25*r,z(2)+0.25*r,z(3)+0.6*r,sprintf('z%d',j),'FontWeight','bold');
    end
    xlabel(ax,'x1'); ylabel(ax,'x2'); zlabel(ax,'x3');
    axis(ax,'equal'); view(ax,35,22);
    if panel == 1
        xlim(ax,[-clip clip]*1.05); ylim(ax,[-clip clip]*1.05); zlim(ax,[-clip clip]*1.05);
        title(ax,'(a) Eight sign components');
    else
        half = 3.5*cert.Radius(3);
        xlim(ax,Z(3,1)+[-half half]); ylim(ax,Z(3,2)+[-half half]); zlim(ax,Z(3,3)+[-half half]);
        title(ax,'(b) Verification ball at z3');
        legend(ax,[region ball seed],{'Clipped positive-definite region','Verification ball','Seed'}, ...
            'Location','southoutside','FontSize',10,'Box','off');
    end
end
saveFigure(fig,outDir,'figure2_regions_and_balls');
end

function plotCertifiedPaths(c,xStar,starts,runs,outDir)
z = [c.SeedX1;c.SeedX2;c.SeedX3];
r = c.Radius;
% Strong convexity about xStar bounds the spatial extent of the sublevel.
% Refine the plotting grid around that sublevel before extracting its surface.
span = min(r,norm(z-xStar)+sqrt(2*max(0,c.c0-stValue(xStar))/c.delta));
u = linspace(-1.05*span,1.05*span,73);
[a,b,d] = meshgrid(u,u,u);
X = z(1)+a; Y = z(2)+b; Z = z(3)+d;
field = min(r^2-(a.^2+b.^2+d.^2),c.c0-stTerm(X)-stTerm(Y)-stTerm(Z));
surface = isosurface(X,Y,Z,field,0);
fig = studyFigure('Figure 3 - Certified initial conditions',1120,510);
t = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
left = plotAxes(t); right = plotAxes(t);
blue = [0.12 0.44 0.70];
hRegion = patch(left,'Faces',surface.faces,'Vertices',surface.vertices, ...
    'FaceColor',[0.45 0.74 0.93],'FaceAlpha',0.22,'EdgeColor','none');
colors = turbo(numel(runs));
for j = 1:numel(runs)
    P = runs{j}.X;
    plot3(left,P(1,:),P(2,:),P(3,:),'-','Color',colors(j,:),'LineWidth',1.6);
    plot(right,P(1,:),P(2,:),'-','Color',colors(j,:),'LineWidth',1.6);
end
hStarts = scatter3(left,starts(:,1),starts(:,2),starts(:,3),34,colors,'filled','MarkerEdgeColor','k');
scatter(right,starts(:,1),starts(:,2),34,colors,'filled','MarkerEdgeColor','k');
hSeed = plot3(left,z(1),z(2),z(3),'ks','MarkerSize',7);
plot(right,z(1),z(2),'ks','MarkerSize',7);
hMin = plot3(left,xStar(1),xStar(2),xStar(3),'kp','MarkerFaceColor',[1 0.82 0.18],'MarkerSize',12);
plot(right,xStar(1),xStar(2),'kp','MarkerFaceColor',[1 0.82 0.18],'MarkerSize',12);
view(left,34,24); axis(left,'equal');
xlabel(left,'x1'); ylabel(left,'x2'); zlabel(left,'x3');
title(left,sprintf('(a) %d starts in the certified region at z3',size(starts,1)));
legend(left,[hRegion hStarts hSeed hMin],{'Certified region','Initial points','Seed','Local minimum'}, ...
    'Location','southoutside','NumColumns',2,'FontSize',10,'Box','off');

% At each (x1,x2), the ball permits an interval in x3. On this interval
% the scalar term is strictly convex. Its minimum is attained at the scalar
% minimum clamped to the interval. This gives the actual projection test.
v = linspace(-1.04*r,1.04*r,251);
[dx,dy] = meshgrid(v,v);
remaining = r^2-dx.^2-dy.^2;
dz = sqrt(max(0,remaining));
zOpt = min(max(xStar(3),z(3)-dz),z(3)+dz);
px = z(1)+dx; py = z(2)+dy;
projection = min(remaining,c.c0-stTerm(px)-stTerm(py)-stTerm(zOpt));
[~,hProj] = contour(right,px,py,projection,[0 0],'LineColor',blue,'LineWidth',1.7);
angle = linspace(0,2*pi,361);
hBall = plot(right,z(1)+r*cos(angle),z(2)+r*sin(angle),'k--','LineWidth',1.3);
axis(right,'equal'); xlim(right,z(1)+[-1 1]*r*1.07); ylim(right,z(2)+[-1 1]*r*1.07);
xlabel(right,'x1'); ylabel(right,'x2'); title(right,'(b) Projection onto the x1-x2 plane');
legend(right,[hProj hBall],{'Certified-region boundary','Verification-ball boundary'}, ...
    'Location','southoutside','FontSize',10,'Box','off');
saveFigure(fig,outDir,'figure3_certified_trajectories');
end

function plotConvergence(data,outDir)
fig = studyFigure('Figure 4 - Observed and certified rates',790,510);
t = tiledlayout(fig,1,1,'Padding','compact');
ax = plotAxes(t);
blue = [0.05 0.40 0.75]; red = [0.79 0.25 0.12];
plot(ax,data.t,data.flowError,'-','Color',blue);
plot(ax,data.t,data.flowBound,'--','Color',blue);
plot(ax,data.tGD,data.gdError,'-','Color',red);
plot(ax,data.tGD,data.gdBound,'--','Color',red);
xlim(ax,[0 data.t(end)]); xlabel(ax,'Time t (GD at t = k eta)');
ylabel(ax,'Distance to local minimum'); title(ax,'Convergence from seed z3');
legend(ax,{'Gradient flow, observed','Gradient flow, bound','GD, observed','GD, bound'}, ...
    'Location','northeast','FontSize',10,'Box','off');
saveFigure(fig,outDir,'figure4_convergence_bounds');
end

function plotRandomAndStress(runs,info,stressF,cfg,outDir)
fig = studyFigure('Figure 5 - Initial conditions and step size',1140,500);
t = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
ax = plotAxes(t);
palette = [0.05 0.44 0.83; 0.91 0.36 0.13; 0.15 0.62 0.36; 0.55 0.30 0.77];
groups = unique(info.Sampling,'stable');
handles = gobjects(numel(groups),1);
for j = 1:numel(runs)
    q = runs{j};
    group = find(groups == info.Sampling(j),1);
    if any(info.Sampling(j) == ["Near middle root","Rayleigh screen"])
        style = '--'; color = [0.15 0.15 0.15];
    else
        style = '-'; color = palette(1+nnz(q.x>0),:);
    end
    handles(group) = plot(ax,0:q.iterations,q.F,style,'Color',color,'LineWidth',1.5);
    plot(ax,0,q.F(1),'o','MarkerSize',4,'MarkerEdgeColor',color,'MarkerFaceColor',color);
end
xlabel(ax,'GD iteration k'); ylabel(ax,'Objective value f(xk)'); title(ax,'(a) Random initial conditions');
labels = groups;
labels(groups == "Near middle root") = "One coordinate near the scalar maximum";
legend(ax,handles,cellstr(labels),'Location','best','FontSize',10,'Box','off');
ax = plotAxes(t);
k = (0:numel(stressF)-1).';
plot(ax,k,stressF,'-','Color',palette(2,:),'DisplayName','GD trajectory');
increased = [false; diff(stressF)>0];
plot(ax,k(increased),stressF(increased),'^','MarkerSize',4, ...
    'Color',[0.55 0.15 0.12],'MarkerFaceColor',[0.90 0.38 0.22],'DisplayName','Objective increase');
xlabel(ax,'GD iteration k'); ylabel(ax,'Objective value f(xk)');
title(ax,sprintf('(b) Seed z3, fixed step %.5g',cfg.StressStep));
legend(ax,'Location','best','FontSize',10,'Box','off');
saveFigure(fig,outDir,'figure5_initialization_and_step');
end

function plotSupplement(runs,reference,cfg)
% Coordinate permutations give identical traces for the manuscript seeds.
[~,~,classes] = unique(sort(cfg.Seeds,2),'rows');
palette = lines(max(classes));
fig1 = studyFigure('Supplement - Objective histories',1120,485);
t = tiledlayout(fig1,1,2,'TileSpacing','compact','Padding','compact');
errAx = plotAxes(t); objAx = plotAxes(t);
fig2 = studyFigure('Supplement - Gradient norm',780,485);
t = tiledlayout(fig2,1,1,'Padding','compact'); gAx = plotAxes(t);
set(errAx,'YScale','log'); set(gAx,'YScale','log');
for group = 1:max(classes)
    ids = find(classes == group);
    j = ids(1); q = runs{j}; k = 0:q.iterations;
    name = char("Seeds " + strjoin(string(ids.'),", "));
    plot(errAx,k,max(q.F-stValue(reference(j,:).'),1e-16), ...
        'Color',palette(group,:),'DisplayName',name);
    plot(objAx,k,q.F,'Color',palette(group,:),'DisplayName',name);
    plot(gAx,k,max(q.G,1e-16),'Color',palette(group,:),'DisplayName',name);
end
yline(gAx,cfg.Tolerance,'k--','DisplayName','Stopping tolerance');
for ax = [errAx objAx gAx]
    xlabel(ax,'GD iteration k');
    legend(ax,'Location','best','FontSize',10,'Box','off');
end
ylabel(errAx,'Objective gap'); ylabel(objAx,'Objective value'); ylabel(gAx,'Gradient norm');
saveFigure(fig1,cfg.OutputDir,'supplement_objective_histories');
saveFigure(fig2,cfg.OutputDir,'supplement_gradient_norm');
end

function fig = studyFigure(name,width,height)
fig = figure('Name',name,'NumberTitle','off','Color','white','Position',[80 80 width height], ...
    'DefaultAxesFontName','Arial','DefaultAxesFontSize',13,'DefaultTextFontName','Arial', ...
    'DefaultAxesTickLabelInterpreter','none','DefaultTextInterpreter','none', ...
    'DefaultLegendInterpreter','none','DefaultLineLineWidth',2);
end

function ax = plotAxes(layout)
ax = nexttile(layout);
hold(ax,'on'); grid(ax,'on'); box(ax,'on');
ax.GridAlpha = 0.16;
ax.LineWidth = 1;
end

function saveFigure(fig,outDir,name)
exportgraphics(fig,fullfile(outDir,[name '.png']),'Resolution',300,'BackgroundColor','white');
savefig(fig,fullfile(outDir,[name '.fig']));
end
