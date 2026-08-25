%% Orakellauf der GPL-Referenzimplementierung.
%%
%% Zweck: Zahlen erzeugen, gegen die unsere Clean-Room-Fassung geprueft wird.
%% Der Referenzcode wird ausschliesslich **ausgefuehrt**, nicht als Vorlage
%% gelesen -- das ist nach Entscheidung D4 ausdruecklich zulaessig und loest
%% keine Verteilungspflicht aus (siehe Referenz/PHASE0_Referenzimplementierung.md,
%% Abschnitt 1).
%%
%% Der Ausgabeteil (outputResults) wird uebersprungen: er wird fuer den
%% Zahlenvergleich nicht gebraucht und verlangt interp1 mit 'makima', das
%% Octave nicht kennt.

more off;
hier   = fileparts(mfilename('fullpath'));
quelle = fullfile(hier, '..', 'Leguizamon2020_MATLAB');
addpath(quelle);
addpath(hier);          % nanmean-Ersatz

%% ---- Eingaben, woertlich aus Design_Turbine_Francis.m --------------------
Qinst  = 40.0;   H = 380.0;  gridF = 60;  dens = 998.0;  g = 9.806;
pl     = 0;      % keine Grafik
reso   = 5;      xiReso = 1.0;   maxIt = 40;   convCr = 0.1;
meanIt = 3;      maxPer = 1.0;
Z = 1;   zp = 14;   nBlades = 13;   LEslant = 16;

merHubdrCu = [0.0 0.02 0.50 0.98 1.0];   drCuHubVal = [0.0 0.75 0.70 0.55 0.0];
merShrdrCu = [0.0 0.10 0.55 0.90 1.0];   drCuShrVal = [0.0 1.30 1.50 0.40 0.0];
merHubEps  = [0.0 0.015 0.180 0.700 1.000];
epsHubVal  = [0.0 0.046 0.104 0.064 0.010];
merShrEps  = [0.0 0.015 0.220 0.660 1.000];
epsShrVal  = [0.0 0.040 0.096 0.060 0.008];
bladeLoad  = [merHubdrCu; drCuHubVal; merShrdrCu; drCuShrVal];
bladeThNrm = [merHubEps;  epsHubVal;  merShrEps;  epsShrVal ];

Q     = Qinst/Z;
n     = 120*gridF/zp;
omega = 2*pi*n/60;
nq    = omega*sqrt(Q/pi)/(2*g*H)^0.75;
nEt   = 2^reso + 1;
printf('nq = %.4f   omega = %.4f rad/s   Q = %.1f m3/s   B = %d\n', nq, omega, Q, nBlades);

%% ---- Kern der Referenz, ohne Ausgabeteil ---------------------------------
[innr,outr,bladeLims,bLE,bTE] = francisMeridionalChannel(nq,nEt,Q,omega,reso,xiReso,pl);
[nodes]  = buildMesh(innr,outr,bladeLims,nEt,nq,pl);
nHarms   = max(1,round(1.2*(bladeLims(3)-bladeLims(2))/nBlades));
[vars]   = initFields(nodes,bladeLims,bladeLoad,bladeThNrm,Q,g*H,omega,LEslant,nHarms,pl);
printf('Gitter %d x %d, Schaufel %d..%d, Harmonische %d\n', ...
       size(nodes,1), size(nodes,2), bladeLims(2), bladeLims(3), nHarms);

metaVars = zeros(meanIt,size(vars,1),size(vars,2),size(vars,3));
varsOld  = vars;
global meanFlRelax periodFlRelax periodFlRelaxOld maxPerFlRelax;
meanFlRelax = 1; periodFlRelax = 0.5; periodFlRelaxOld = 0.5; maxPerFlRelax = maxPer;

% Felder direkt nach der Initialisierung sichern: das ist der Zustand, den
% unsere Fassung als Eingang bekommt (Drall, Dicke, Start-f).
vars_init = vars;

converged = 0; t = 1; nC = 0;
tic;
while ~converged
    vars = initIntegParams(nodes,vars,nBlades,bladeLims);
    vars = computeMeanFlowSol(nodes,vars,bladeLims,Q,t);
    vars = computePeriodicFlowSol(nodes,vars,nBlades,bladeLims,nHarms);
    vars = computeCamberSurf(nodes,vars,bladeLims,omega,pl);
    [vars,metaVars,df,nC] = checkConv(nodes,vars,varsOld,metaVars,bladeLims,convCr,pl,nC,maxIt,t);
    if (t==maxIt) || (nC>=meanIt), converged = 1; end
    t = t+1; varsOld = vars;
end
laufzeit = toc;
printf('\nfertig nach %d Iterationen, %.1f s\n', t-1, laufzeit);

%% ---- Sichern -------------------------------------------------------------
ziel = fullfile(hier, 'orakel_francis.mat');
save('-v7', ziel, 'nodes', 'vars', 'vars_init', 'bladeLims', 'nHarms', ...
     'nBlades', 'omega', 'Q', 'g', 'H', 'dens', 'nq', 'nEt', 'laufzeit', ...
     'innr', 'outr');
printf('geschrieben: %s\n', ziel);
