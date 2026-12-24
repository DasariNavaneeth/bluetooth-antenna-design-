%% Impedance matching for the meandered inverted-F antenna (MIFA)
% Add-on: run AFTER the antenna script (antenna_with_proper_dimentions.m).
% Uses from the workspace: fSweep, Zin, f0, fStart, fStop, Z0
%
% Network (antenna -> source), each C goes to ground, repeated for 1 to 3 sections:
%   topo 1  (antenna R < Z0):   antenna --series L--+--  source     (shunt C at the source side)
%   topo 2  (antenna R > Z0):   antenna --+--series L--  source     (shunt C at the antenna side)
%                                         |
%                                         C
% What the script does:
%   1. computes the narrow-band L-match start values from Zin at f0
%   2. optimises L and C so that S11 meets the mask over 2.400 - 2.4835 GHz
%      (with realistic component Q)
%   3. snaps the values to standard E24 values and re-checks
%   4. reports the loss in the network and a tolerance (Monte Carlo) study
%   5. plots S11, impedance, VSWR and the Smith chart
% Requires RF Toolbox only for the Smith chart.

%% 1. Settings
targetBand_dB   = -10;   % S11 required over the whole band
targetCenter_dB = -12;   % S11 required within +/- centerHalfWidth of f0 (relaxed: antenna R is only ~10 ohm)
centerHalfWidth = 10e6;
nSections   = 0;         % 0 = smallest network that meets the mask (1 .. maxSections), or force 1, 2, 3
maxSections = 3;         % 10 ohm -> 50 ohm over 83.5 MHz may need more than 2 sections
topo        = 0;         % 0 = automatic, 1 = series L then shunt C, 2 = shunt C then series L
Qind = 30;  Qcap = 100;  % component Q at 2.4 GHz (0402 parts, conservative inductor Q)
vmin = 0.2; vmax = 15;   % allowed values (nH / pF)
nRestarts = 40;
tolRel = 0.05;  tolAbs = 0.1;  nMC = 300;   % tolerance study: +/-5 % or +/-0.1 nH / pF, whichever is larger

%% 2. Antenna data
f = fSweep(:);   Za = Zin(:);
[~, i0] = min(abs(f - f0));
R = real(Za(i0));  X = imag(Za(i0));  w0 = 2*pi*f0;
fprintf('Antenna at %.3f GHz: Zin = %.1f %+.1fj ohm\n', f0/1e9, R, X);
if topo == 0
    if R < Z0, topo = 1; else, topo = 2; end
end

% Narrow-band L-match start values (nH, pF); fallback if the textbook solution does not exist
L1 = 2;  C1 = 1;
if topo == 1 && R < Z0
    Xp = sqrt(R*(Z0 - R));  Xs = Xp - X;  Bp = Xp/(R^2 + Xp^2);
    if Xs > 0, L1 = Xs/w0*1e9;  C1 = Bp/w0*1e12; end
elseif topo == 2
    Y = 1/(R + 1j*X);  Gp = real(Y);  Bp = imag(Y);
    if Gp <= 1/Z0
        Bt = sqrt(Gp/Z0 - Gp^2);  Bc = Bt - Bp;  Xn = Bt*Z0/Gp;
        if Bc > 0 && Xn > 0, L1 = Xn/w0*1e9;  C1 = Bc/w0*1e12; end
    end
end
fprintf('Narrow-band start values: L = %.2f nH, C = %.2f pF\n', L1, C1);

% Band samples and the S11 mask
fd = linspace(fStart - 10e6, fStop + 10e6, 106).';
Zd = interp1(f, real(Za), fd, 'pchip') + 1j*interp1(f, imag(Za), fd, 'pchip');
inB = fd >= fStart & fd <= fStop;
lim = 10^(targetBand_dB/20)*ones(size(fd));
lim(abs(fd - f0) <= centerHalfWidth) = 10^(targetCenter_dB/20);
lim = lim(inB);  fdB = fd(inB);  ZdB = Zd(inB);

G0d = (ZdB - Z0)./(ZdB + Z0);
if all(abs(G0d)./lim <= 1)
    disp('The antenna alone already meets the S11 mask: no matching network is needed.');
    disp('Fit the pi-network pads with 0 ohm in series and leave the shunt pads empty (DNP).');
    return
end

%% 3. Optimise the L and C values
opts = optimset('Display','off','MaxFunEvals',8000,'MaxIter',8000,'TolX',1e-7,'TolFun',1e-10);
if nSections == 0, nList = 1:maxSections; else, nList = nSections; end
V = cell(1, max(nList));  Cst = inf(1, max(nList));
rng(1);
for n = nList
    for k = 1:nRestarts
        p0 = log([L1 C1]) + 0.25*randn(1,2);
        if n > 1, p0 = [p0, log(0.3 + 3*rand(1, 2*(n-1)))]; end
        [p, cc] = fminsearch(@(p) worstRatio(exp(p), fdB, ZdB, Z0, n, Qind, Qcap, topo, vmin, vmax, lim), p0, opts);
        if cc < Cst(n), Cst(n) = cc; V{n} = exp(p); end
    end
    if nSections == 0 && Cst(n) <= 1, break, end
end
if nSections == 0
    nUse = find(Cst <= 1, 1, 'first');
    if isempty(nUse), [~, nUse] = min(Cst); end
else
    nUse = nSections;
end
v  = V{nUse};
vs = snapE24(v);                                   % standard E24 values
if Cst(nUse) <= 1, fprintf('\n%d-section network meets the mask.\n', nUse);
else, fprintf('\n%d-section network: mask NOT met (%.1f dB short).\n', nUse, 20*log10(Cst(nUse))); end
if topo == 1, disp('Order (antenna -> source): series L, then shunt C to ground');
else,         disp('Order (antenna -> source): shunt C to ground, then series L'); end
for k = 1:nUse
    fprintf('Section %d: L%d = %.2f nH (E24: %.2f nH),  C%d = %.2f pF (E24: %.2f pF)\n', ...
            k, k, v(2*k-1), vs(2*k-1), k, v(2*k), vs(2*k));
end

%% 4. Results with the matching network
fe = linspace(f(1), f(end), 701).';
Ze = interp1(f, real(Za), fe, 'pchip') + 1j*interp1(f, imag(Za), fe, 'pchip');
[Gm, Zm, etaM] = netResponse(vs, fe, Ze, Z0, nUse, Qind, Qcap, topo);   % E24 values
Go = netResponse(v, fe, Ze, Z0, nUse, Qind, Qcap, topo);                 % optimised values
G0 = (Ze - Z0)./(Ze + Z0);
S11m = 20*log10(abs(Gm));  S11o = 20*log10(abs(Go));  S11a = 20*log10(abs(G0));
VSWRm = (1 + abs(Gm))./(1 - abs(Gm));   VSWRa = (1 + abs(G0))./(1 - abs(G0));
xl = [2.2 2.7];

figure; plot(fe/1e9, S11a, 'r--', fe/1e9, S11o, 'g', fe/1e9, S11m, 'b', 'LineWidth', 1.6); grid on; hold on;
yline(-10,'--k'); yline(-15,':k'); xline(fStart/1e9,'--k'); xline(fStop/1e9,'--k');
xlabel('Frequency (GHz)'); ylabel('S_{11} (dB)'); xlim(xl);
legend('Antenna only','Matching (optimised values)','Matching (E24 values)','Location','southeast');
title('Return Loss');

figure; plot(fe/1e9, real(Ze), 'b--', fe/1e9, imag(Ze), 'r--', ...
             fe/1e9, real(Zm), 'b', fe/1e9, imag(Zm), 'r', 'LineWidth', 1.5);
grid on; xlabel('Frequency (GHz)'); ylabel('Impedance (\Omega)'); xlim(xl);
legend('R antenna only','X antenna only','R with matching','X with matching'); title('Input Impedance');

figure; plot(fe/1e9, VSWRa, 'r--', fe/1e9, VSWRm, 'b', 'LineWidth', 1.5); grid on; hold on;
yline(2,'--k','VSWR = 2'); ylim([1 10]); xlim(xl);
xlabel('Frequency (GHz)'); ylabel('VSWR'); legend('Antenna only','With matching'); title('VSWR');

if license('test','RF_Toolbox')
    figure; smithplot(sparameters(reshape(Gm,1,1,[]), fe, Z0), 1, 1);
    title('Smith Chart: antenna + matching network (E24 values)');
end

inE = fe >= fStart & fe <= fStop;  idxE = find(inE);
[~, im] = min(S11m(inE));  im = idxE(im);
[bw, fl, fh] = runBW(fe, S11m, im);
[~, ic0] = min(abs(fe - f0));
fprintf('\n--- With the E24 values ---\n');
fprintf('S11 @ %.3f GHz : %.1f dB,  Zin = %.1f %+.1fj ohm\n', f0/1e9, S11m(ic0), real(Zm(ic0)), imag(Zm(ic0)));
fprintf('Worst S11 in the band : %.1f dB   (antenna alone: %.1f dB)\n', max(S11m(inE)), max(S11a(inE)));
if bw > 0, fprintf('-10 dB BW : %.0f MHz (%.3f - %.3f GHz)\n', bw/1e6, fl/1e9, fh/1e9); end
if bw > 0 && fl <= fStart && fh >= fStop, disp('Covers the full Bluetooth band.');
else, disp('Band not fully covered.'); end

% Loss inside the network (component ESR) and total transducer gain
lossNet = -10*log10(etaM);                           % dB, power lost in L and C
GT      = 10*log10(etaM.*(1 - abs(Gm).^2));          % dB, antenna power / available power
fprintf('Loss in the network : %.2f dB at %.3f GHz, %.2f dB worst in band\n', ...
        lossNet(ic0), f0/1e9, max(lossNet(inE)));
fprintf('Mismatch + network loss together (worst in band) : %.2f dB\n', -min(GT(inE)));

%% 5. Tolerance study: random component values within the tolerances
worstMC = zeros(nMC,1);
for t = 1:nMC
    vt = vs;
    for j = 1:numel(vs)
        tol = max(tolRel*vs(j), tolAbs);
        vt(j) = vs(j) + tol*(2*rand - 1);
    end
    vt = max(vt, 0.05);
    Gt = netResponse(vt, fdB, ZdB, Z0, nUse, Qind, Qcap, topo);
    worstMC(t) = max(20*log10(abs(Gt)));             % worst in-band S11 of this build
end
sw = sort(worstMC);
fprintf('\nTolerance study (%d builds, +/-%.0f %% or +/-%.1f nH/pF):\n', nMC, tolRel*100, tolAbs);
fprintf('  worst in-band S11: median %.1f dB, 95%% of builds better than %.1f dB, worst build %.1f dB\n', ...
        median(sw), sw(ceil(0.95*nMC)), sw(end));
disp('Fit the pads (0402) for these values and fine-tune on a VNA; keep +/- one value either side.');

%% ---------- Local functions ----------
function [G, Z, eta] = netResponse(v, f, Za, Z0, nSec, Qind, Qcap, topo)
    % v = [L1 C1 L2 C2 ...] in nH / pF, ordered from the ANTENNA towards the source
    w = 2*pi*f(:);  Za = Za(:);  Z = Za;
    for k = 1:nSec
        L  = v(2*k-1)*1e-9;  C = v(2*k)*1e-12;
        ZL = 1j*w*L + w*L/Qind;                       % inductor with series loss
        ZC = 1./(1j*w*C) + 1./(w*C*Qcap);             % capacitor with ESR
        if topo == 1
            Z = Z + ZL;   Z = 1./(1./Z + 1./ZC);      % series L, then shunt C
        else
            Z = 1./(1./Z + 1./ZC);   Z = Z + ZL;      % shunt C, then series L
        end
    end
    G = (Z - Z0)./(Z + Z0);
    if nargout > 2                                    % efficiency of the network
        I = ones(size(w));  V = Za.*I;                % antenna current = 1 A
        for k = 1:nSec
            L  = v(2*k-1)*1e-9;  C = v(2*k)*1e-12;
            ZL = 1j*w*L + w*L/Qind;
            ZC = 1./(1j*w*C) + 1./(w*C*Qcap);
            if topo == 1
                V = V + I.*ZL;   I = I + V./ZC;
            else
                I = I + V./ZC;   V = V + I.*ZL;
            end
        end
        eta = real(Za)./real(V.*conj(I));             % power in antenna / power into network
    end
end

function c = worstRatio(v, f, Za, Z0, nSec, Qind, Qcap, topo, vmin, vmax, lim)
    pen = sum(max(0, v - vmax).^2 + max(0, vmin - v).^2);
    c = max(abs(netResponse(v, f, Za, Z0, nSec, Qind, Qcap, topo))./lim) + 10*pen;
end

function [bw, fl, fh] = runBW(fe, Gdb, ic)
    below = Gdb <= -10;
    if ~below(ic), bw = 0; fl = NaN; fh = NaN; return; end
    a = ic;  while a > 1 && below(a-1), a = a - 1; end
    b = ic;  while b < numel(fe) && below(b+1), b = b + 1; end
    fl = fe(a);  fh = fe(b);  bw = fh - fl;
end

function y = snapE24(x)
    % nearest standard E24 value (works for values below and above 1)
    base = [1.0 1.1 1.2 1.3 1.5 1.6 1.8 2.0 2.2 2.4 2.7 3.0 3.3 3.6 3.9 ...
            4.3 4.7 5.1 5.6 6.2 6.8 7.5 8.2 9.1 10];
    y = zeros(size(x));
    for i = 1:numel(x)
        dec = floor(log10(x(i)));  m = x(i)/10^dec;
        [~, j] = min(abs(log(base) - log(m)));
        y(i) = base(j)*10^dec;
    end
end