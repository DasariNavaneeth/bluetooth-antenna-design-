

%% COMPACT Meandered PCB Inverted-F Antenna (MIFA) on FR4 for Bluetooth (2.4 - 2.4835 GHz)
% Requires: Antenna Toolbox (pcbStack) and RF Toolbox (smithplot).
% Optional : RF PCB Toolbox (set usePCBComponent = true below).
% Layout: top layer = MIFA trace, bottom layer = ground plane, FR4 in between.
%
% COMPACT TARGET: antenna area = same length as the ground plane (12 mm) x 7 mm wide
%                 (the strip was 5 mm before; it is now extended by 2 mm).
%
% GEOMETRY (top view, x to the right, y upward, origin = ground bottom-left corner):
%   - 12 x 12 mm ground plane (lower block)
%   - the antenna sits DIRECTLY ABOVE the ground in a 12 x 7 mm strip (full ground width)
%   - the board is therefore (almost) a plain rectangle: 12.6 mm x ~19.3 mm
%   - shorting leg (right) and feed leg go up from the ground to a baseline;
%     the baseline runs LEFT and then folds back and forth (narrow meander fingers)
%   - finger lengths / last finger set the resonance frequency
%   - the feed-to-short distance (P.fo) sets the input resistance = depth of the S11 dip
%
% The strip must fit the fingers in 12 mm, so the trace and the gaps are 0.5 mm
% (20 mil), which any PCB manufacturer can make.
%
% FIGURES (10): mesh, geometry, layers, S11, impedance, VSWR, Smith chart,
%               3D pattern, elevation pattern, azimuth pattern
clc; clear; close all;

%% 1. Specifications
f0     = 2.45e9;
fStart = 2.400e9;
fStop  = 2.4835e9;
Z0     = 50;

% ---- Frequency sweep: 45 points in total, 2.0 - 3.5 GHz, solved ONCE ----
fSweep = unique([linspace(2.00e9, 2.30e9, 6), ...
                 linspace(2.35e9, 2.55e9, 24), fStart, f0, fStop, ...
                 linspace(2.60e9, 3.50e9, 12)]);
fprintf('Sweep: %d points, %.2f - %.2f GHz\n', numel(fSweep), fSweep(1)/1e9, fSweep(end)/1e9);

% ---- Run mode (affects mesh only) ----
fastMode = true;
if fastMode
    maxEdge = 5e-3;   minEdge = 0.8e-3;
else
    maxEdge = 3e-3;   minEdge = 0.5e-3;
end

% ---- RF PCB Toolbox option ----
usePCBComponent = false;

c      = physconst('LightSpeed');

%% 2. ROGERS substrate
epsR   = 3.66;      % typical ROGERS at 2.4 GHz
tanD   = 0.0031;
h      = 1.6e-3;   % board thickness
fr4 = dielectric('Name','ROGERS','EpsilonR',epsR,'LossTangent',tanD,'Thickness',h);

%% 3. Geometry parameters (all in metres)
mm = 1e-3;
P.Wg    = 12*mm;    % ground plane width  (x)
P.Lg    = 12*mm;    % ground plane height (y)
P.mG    = 0.3*mm;   % board margin around the ground block (MUST be > 0)
P.Wt    = 0.5*mm;   % trace width    (0.5 mm so the fingers fit in 12 mm)
P.Gp    = 0.5*mm;   % gap between neighbouring meander fingers
P.Hs    = 6.5*mm;  % baseline height above ground  -> strip width = Hs + Wt/2 + mT = 7.0 mm   (was 4.25 mm -> 5.0 mm)
P.xsR   = 1.0*mm;   % shorting leg centre, from the ground's RIGHT edge
P.fo    = 1.5*mm;   % feed leg sits this far LEFT of the shorting leg  (dip depth)
P.Nf    = 9;        % number of meander fingers
P.Lf    = 4.0*mm;   % length of the full-length fingers   (max = Hs - Wt/2 - 0.5 mm = 5.5 mm now)
P.Llast = 2.0*mm;   % length of the LAST finger (range Wt - Lf), fine frequency tuning.
                    % Shortened by 2 mm to compensate the 2 mm longer legs (same current path as
                    % before). Put 3.4*mm back if you want the old finger length, then retune.
P.mT    = 0.5*mm;   % strip margin above the baseline
P.h     = h;
P.fr4   = fr4;
P.maxEdge = maxEdge;
P.minEdge = minEdge;

% Strip margin to the left of the last finger: chosen automatically so the strip is
% exactly as long as the ground block (12 + 2*mG mm) and the board stays rectangular.
pitch0 = P.Wt + P.Gp;
xN0    = (P.Wg - P.xsR) - P.fo - P.Nf*pitch0;          % last finger centre (x)
P.mL   = xN0 - P.Wt/2 + P.mG;                          % margin so strip starts at x = -mG

% ---- Parameter checks ----
assert(P.mL >= 0.2*mm, ...
    'Fingers do not fit in the ground width: reduce P.Nf, P.fo, P.Gp or P.Wt (P.mL = %.2f mm).', P.mL/mm);
assert(P.Llast >= P.Wt && P.Llast <= P.Lf, ...
    'P.Llast must be between the trace width P.Wt and the finger length P.Lf.');
assert(P.Hs - P.Lf - P.Wt/2 >= 0.45*mm, ...
    'Fingers too long: need P.Hs - P.Lf - P.Wt/2 >= 0.5 mm so they stay inside the strip.');
assert(P.xsR >= P.Wt/2 + 0.5*mm, ...
    'P.xsR too small: the shorting leg must stay at least 0.5 mm inside the ground.');
assert(P.fo >= 2*P.Wt, ...
    'P.fo too small: the feed and shorting legs would touch (need P.fo >= 2*P.Wt).');
assert(P.xsR + P.fo <= P.Wg - P.Wt/2 - 0.5*mm, ...
    'P.xsR + P.fo too large: the feed leg must stay at least 0.5 mm inside the ground.');
assert(P.Nf >= 2 && P.Nf == round(P.Nf), 'P.Nf must be an integer >= 2.');
assert(P.Gp >= 0.5*mm, 'P.Gp too small for the mesh (use at least 0.5 mm).');
assert(P.Wt > 0.3*mm, 'P.Wt must be wider than the 0.3 mm feed/via model.');
assert(P.mG >= 0.1*mm, 'P.mG must be at least 0.1 mm.');
assert(P.mT >= 0.2*mm, 'P.mT must be at least 0.2 mm.');

% Rough current-path length (via to open end) and strip size, for reference only
pitch = P.Wt + P.Gp;
Lpath = (P.Hs + 2e-3) + (P.fo + pitch) ...
      + (P.Nf-1)*P.Lf + (P.Nf-1)*pitch + P.Llast;
stripW = P.Hs + P.Wt/2 + P.mT;
fprintf('Free-space lambda/4           : %.1f mm\n', c/f0/4*1e3);
fprintf('Meander current path (approx) : %.1f mm\n', Lpath*1e3);
fprintf('Antenna strip                 : %.1f mm long x %.1f mm wide\n', (P.Wg+2*P.mG)*1e3, stripW*1e3);

%% 4. Build and view
ant = buildMIFA(P);                         % figure 1: mesh (shown by mesh())
if usePCBComponent
    ant = pcbComponent(ant);               % RF PCB Toolbox object
    mesh(ant, 'MaxEdgeLength', maxEdge, 'MinEdgeLength', minEdge);
end
figure; show(ant); title('Compact Meandered PCB Inverted-F Antenna (FR4)');   % figure 2
figure; layout(ant); title('PCB layers');                                      % figure 3
drawnow;

%% 5. Frequency sweep (single run, all points at once)
s     = sparameters(ant, fSweep, Z0);
S11   = squeeze(s.Parameters(1,1,:));
S11dB = 20*log10(abs(S11));
Zin   = Z0*(1 + S11)./(1 - S11);
VSWR  = (1 + abs(S11))./(1 - abs(S11));

% S11                                                                  % figure 4
figure; plot(fSweep/1e9, S11dB, 'b-o','LineWidth',1.4,'MarkerSize',3); grid on; hold on;
yline(-10,'--k'); xline(fStart/1e9,'--r'); xline(fStop/1e9,'--r');
xlabel('Frequency (GHz)'); ylabel('S_{11} (dB)'); title('Return Loss');
drawnow;

% Impedance                                                            % figure 5
figure; plot(fSweep/1e9, real(Zin), 'b', fSweep/1e9, imag(Zin), 'r', 'LineWidth',1.5);
grid on; xlabel('Frequency (GHz)'); ylabel('Impedance (\Omega)');
legend('Resistance','Reactance'); title('Input Impedance');
drawnow;

% VSWR                                                                 % figure 6
figure; plot(fSweep/1e9, VSWR, 'b','LineWidth',1.5); grid on; hold on;
yline(2,'--k','VSWR = 2'); ylim([1 Inf]);
xlabel('Frequency (GHz)'); ylabel('VSWR'); title('VSWR');
drawnow;

%% 6. Smith chart (RF Toolbox)                                         % figure 7
if license('test','RF_Toolbox')
    figure;
    smithplot(s, 1, 1);
    title(sprintf('Smith Chart of S_{11}, %.1f - %.1f GHz', fSweep(1)/1e9, fSweep(end)/1e9));
    drawnow;
else
    warning('RF Toolbox license not found: Smith chart skipped.');
end

%% 7. Bandwidth and match
[minS11, iMin] = min(S11dB);
fprintf('\nLowest S11     : %.1f dB at %.3f GHz\n', minS11, fSweep(iMin)/1e9);
fprintf('Zin at the dip : %.1f %+.1fj ohm   (R sets the dip depth: fo_new = fo*sqrt(50/R))\n', ...
        real(Zin(iMin)), imag(Zin(iMin)));
[~, iC] = min(abs(fSweep - f0));
fprintf('Zin @ %.3f GHz : %.1f %+.1fj ohm\n', fSweep(iC)/1e9, real(Zin(iC)), imag(Zin(iC)));
fprintf('S11 @ %.3f GHz : %.1f dB\n', fSweep(iC)/1e9, S11dB(iC));
idx = find(S11dB <= -10);
if ~isempty(idx)
    fL = fSweep(idx(1)); fH = fSweep(idx(end));
    fprintf('-10 dB BW      : %.0f MHz (%.3f - %.3f GHz)\n', (fH-fL)/1e6, fL/1e9, fH/1e9);
    inBand = (fSweep >= fStart) & (fSweep <= fStop);
    fprintf('Worst S11 inside 2.400 - 2.4835 GHz : %.1f dB\n', max(S11dB(inBand)));
    if fL <= fStart && fH >= fStop
        disp('Covers the full Bluetooth band.');
    else
        disp('Band not fully covered: adjust P.fo (dip depth) and the finger lengths (frequency).');
    end
else
    disp('No S11 < -10 dB: tune the finger lengths (frequency), P.fo (feed offset) or P.Nf.');
end

%% 8. Gain, efficiency and radiation pattern (figures 8-10)
D = pattern(ant, f0, 'Type', 'directivity');
G = pattern(ant, f0, 'Type', 'gain');
Dmax = max(D(:));  Gmax = max(G(:));
effRad = 10^((Gmax - Dmax)/10);
fprintf('Peak directivity %.2f dBi, peak gain %.2f dBi, efficiency %.0f %%\n', ...
        Dmax, Gmax, effRad*100);
figure; pattern(ant, f0); title('3D Pattern @ 2.45 GHz');
figure; patternElevation(ant, f0); title('Elevation');
figure; patternAzimuth(ant, f0);   title('Azimuth');

%% ---------- Local functions ----------
function ant = buildGeometry(P, legExt, depth)
    % legExt = how far the legs extend below the feed/via point
    % depth  = how far the feed/via point sits inside the ground edge
    % All positions are relative to the ground bottom-left corner (0,0).
    hw    = P.Wt/2;
    pitch = P.Wt + P.Gp;
    yGt   = P.Lg;
    xs    = P.Wg - P.xsR;
    xf    = xs - P.fo;
    yb    = yGt + P.Hs;
    yBot  = yb - P.Lf;
    x1    = xf - pitch;
    xN    = x1 - (P.Nf - 1)*pitch;
    yS    = yGt - depth;

    % ---- Board outline: ground block + antenna strip ----
    xBar0 = xN - hw - P.mL;   xBar1 = P.Wg + P.mG;
    yBar0 = yGt;              yBar1 = yb + hw + P.mT;
    xBlk0 = -P.mG;            xBlk1 = P.Wg + P.mG;
    yBlk0 = -P.mG;            yBlk1 = yGt + 1e-3;      % block overlaps the strip by 1 mm
    % snap nearly coincident edges so the outline is a clean rectangle (no sliver notch)
    if abs(xBar0 - xBlk0) < 0.3e-3, xBar0 = xBlk0; end
    if abs(xBar1 - xBlk1) < 0.3e-3, xBar1 = xBlk1; end
    cx = (xBar0 + xBar1)/2;   cy = (yBlk0 + yBar1)/2;

    R = @(xc,yc,L,W) antenna.Rectangle('Length',L,'Width',W,'Center',[xc - cx, yc - cy]);

    block = R((xBlk0+xBlk1)/2, (yBlk0+yBlk1)/2, xBlk1-xBlk0, yBlk1-yBlk0);
    bar   = R((xBar0+xBar1)/2, (yBar0+yBar1)/2, xBar1-xBar0, yBar1-yBar0);
    boardShape = block + bar;

    % ---- Top layer ----
    xL = x1 - hw;   xR = xs + hw;
    trace = R((xL+xR)/2, yb, xR-xL, P.Wt);

    yLegB = yS - legExt;   yLegT = yb + hw;   hL = yLegT - yLegB;
    trace = trace + R(xs, (yLegB+yLegT)/2, P.Wt, hL) ...
                  + R(xf, (yLegB+yLegT)/2, P.Wt, hL);

    for k = 1:P.Nf
        xk = x1 - (k-1)*pitch;
        if k < P.Nf
            yA = yBot - hw;   yB = yb + hw;
        elseif mod(P.Nf,2) == 1
            yA = yb - P.Llast;   yB = yb + hw;
        else
            yA = yBot - hw;      yB = yBot + P.Llast;
        end
        trace = trace + R(xk, (yA+yB)/2, P.Wt, yB-yA);
        if k < P.Nf
            if mod(k,2) == 1, yc = yBot; else, yc = yb; end
            trace = trace + R(xk - pitch/2, yc, pitch + P.Wt, P.Wt);
        end
    end

    % ---- Bottom layer: 12 x 12 mm ground plane ----
    ground = R(P.Wg/2, P.Lg/2, P.Wg, P.Lg);

    ant = pcbStack;
    ant.BoardShape     = boardShape;
    ant.BoardThickness = P.h;
    ant.Layers         = {trace, P.fr4, ground};
    ant.FeedLocations  = [xf - cx, yS - cy, 3, 1];
    ant.ViaLocations   = [xs - cx, yS - cy, 1, 3];
end

function ant = buildMIFA(P)
    variants = [1.0 2.0; 1.5 2.0; 2.0 2.0; 1.0 1.5; 1.0 2.5]*1e-3;   % [legExt, depth]
    for v = 1:size(variants,1)
        ant = buildGeometry(P, variants(v,1), variants(v,2));
        [ok, ant, msg] = tryMesh(ant, P, v == 1);
        if ok, return, end
        if v == 1, fprintf('MATLAB reported: %s\n', msg); end
        fprintf('Meshing failed (leg extension %.1f mm, feed depth %.1f mm); trying the next variant...\n', ...
                variants(v,1)*1e3, variants(v,2)*1e3);
    end
    ant = buildGeometry(P, 1e-3, 2e-3);
    ant.FeedDiameter = 0.2e-3;  ant.ViaDiameter = 0.2e-3;
    try
        mesh(ant);
        fprintf('Meshed with MATLAB automatic settings.\n');
        return
    catch
    end
    figure; show(ant); title('Geometry (meshing failed)');
    error('Meshing failed for every setting. Check the geometry in the figure.');
end

function [ok, ant, msg] = tryMesh(ant, P, fullMatrix)
    ok = false;  msg = '';
    if fullMatrix
        maxList = unique([P.maxEdge, 4e-3], 'stable');
        minList = unique([P.minEdge, 0.6e-3, 0.5e-3, 0.4e-3, 0.3e-3], 'stable');
        dList   = [0.3 0.2 0.15]*1e-3;
    else
        maxList = P.maxEdge;
        minList = unique([P.minEdge, 0.5e-3, 0.3e-3], 'stable');
        dList   = [0.3 0.15]*1e-3;
    end
    for maxE = maxList
        for minE = minList
            if minE >= maxE, continue, end
            for d = dList
                ant.FeedDiameter = d;
                ant.ViaDiameter  = d;
                try
                    mesh(ant, 'MaxEdgeLength', maxE, 'MinEdgeLength', minE);
                    ok = true;
                    fprintf('Meshed OK: max edge %.1f mm, min edge %.2f mm, feed/via diameter %.2f mm\n', ...
                            maxE*1e3, minE*1e3, d*1e3);
                    return
                catch ME
                    msg = ME.message;
                end
            end
        end
    end
end