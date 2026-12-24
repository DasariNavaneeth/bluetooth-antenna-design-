%% Total efficiency of the MIFA WITH the matching network
% You can run THIS script on its own: if the antenna and matching results are not in
% the workspace, it runs the two scripts below first (this takes a while), then
% calculates the efficiency.
%   1) antenna_with_proper_dimentions   (creates ant, fSweep, Zin, f0, fStart, fStop, Z0)
%   2) impedance_match                  (creates fe, Ze, Gm, etaM, v, nUse, ...)
% Change the two names in section 0 if your files are called differently.
% If the antenna alone already met the mask, the matching script stops early; this
% script then uses the antenna alone (no matching network).
%
%   eta_total = eta_rad  x  eta_net  x  eta_mismatch
%     eta_rad      : antenna radiation efficiency (gain / directivity)   <- EM simulation
%     eta_net      : power reaching the antenna / power entering the matching network
%                    (loss in the inductors and capacitors, from Qind and Qcap)
%     eta_mismatch : 1 - |S11|^2 of the antenna + network seen by the 50 ohm source

%% 0. Make sure the antenna and matching results exist (run the scripts if they do not)
% NOTE: no variables are defined before this block, because the antenna script
% starts with "clear", which would delete them.
if ~(exist('ant','var') && exist('Zin','var') && exist('fSweep','var'))
    disp('Antenna results not found in the workspace: running the antenna script first...');
    run('antenna_with_proper_dimentions');
    disp('Running the impedance matching script...');
    run('impedance_match');
elseif ~exist('fe','var')
    disp('Matching results not found in the workspace: running the matching script...');
    run('impedance_match');
end
effFreqs = [fStart, f0, fStop];     % frequencies where the antenna is simulated for efficiency
% (each one is one EM solve; add more points for a finer curve)

%% 0b. Check the workspace
need = {'ant','f0','fStart','fStop','Z0','fSweep','Zin'};
miss = {};
for q = 1:numel(need)
    if ~exist(need{q}, 'var'), miss{end+1} = need{q}; end %#ok<SAGROW>
end
if ~isempty(miss)
    error(['Missing from the workspace: %s.\nRun the antenna script (and impedance_match.m) first, ' ...
        'in this same session, without clearing the workspace.'], strjoin(miss, ', '));
end
if ~(exist('fe','var') && exist('Ze','var') && exist('Gm','var') && exist('etaM','var'))
    % no matching network available: use the antenna alone
    fe   = linspace(fSweep(1), fSweep(end), 701).';
    Ze   = interp1(fSweep(:), real(Zin(:)), fe, 'pchip') + 1j*interp1(fSweep(:), imag(Zin(:)), fe, 'pchip');
    Gm   = (Ze - Z0)./(Ze + Z0);
    etaM = ones(size(fe));
    nUse = 0;
    disp('No matching network found in the workspace: using the antenna alone.');
end

%% 1. Antenna radiation efficiency from the EM model (gain / directivity)
nF = numel(effFreqs);
Dpk = zeros(1, nF);   Gpk = zeros(1, nF);
for k = 1:nF
    Dpk(k) = max(max(pattern(ant, effFreqs(k), 'Type', 'directivity')));   % dBi
    Gpk(k) = max(max(pattern(ant, effFreqs(k), 'Type', 'gain')));          % dBi
end
etaRadPts = 10.^((Gpk - Dpk)/10);

%% 2. Efficiency terms across the band
inE   = fe >= min(effFreqs) & fe <= max(effFreqs);
fb    = fe(inE);
etaRad = interp1(effFreqs, etaRadPts, fb, 'linear');                 % radiation efficiency
etaNet = etaM(inE);                                                  % matching-network loss
etaMis = 1 - abs(Gm(inE)).^2;                                        % mismatch (with network)
etaTot = etaRad(:) .* etaNet(:) .* etaMis(:);
G0     = (Ze(inE) - Z0)./(Ze(inE) + Z0);                             % antenna alone
etaTot0 = etaRad(:) .* (1 - abs(G0).^2);                             % total, no matching

%% 3. Table at the band edges and centre
fprintf('\nEfficiency of the antenna with the %d-section matching network\n', nUse);
fprintf('%-10s %-10s %-10s %-10s %-10s %-12s %-10s\n', ...
    'f (GHz)', 'rad (%)', 'net (%)', 'mism (%)', 'TOTAL (%)', 'TOTAL (dB)', 'no match (%)');
for k = 1:nF
    [~, j] = min(abs(fb - effFreqs(k)));
    fprintf('%-10.4f %-10.1f %-10.1f %-10.1f %-10.1f %-12.2f %-10.1f\n', fb(j)/1e9, ...
        100*etaRad(j), 100*etaNet(j), 100*etaMis(j), 100*etaTot(j), 10*log10(etaTot(j)), 100*etaTot0(j));
end
inBT = fb >= fStart & fb <= fStop;
fprintf('\nAverage total efficiency in 2.4-2.4835 GHz : %.1f %% (%.2f dB)\n', ...
    100*mean(etaTot(inBT)), 10*log10(mean(etaTot(inBT))));
fprintf('Worst total efficiency in the band         : %.1f %% (%.2f dB)\n', ...
    100*min(etaTot(inBT)), 10*log10(min(etaTot(inBT))));
[~, jc]  = min(abs(effFreqs - f0));
[~, jc2] = min(abs(fb - f0));
fprintf('\nAt %.3f GHz: peak directivity %.2f dBi, realised gain %.2f dBi (= directivity + total efficiency)\n', ...
    f0/1e9, Dpk(jc), Dpk(jc) + 10*log10(etaTot(jc2)));

%% 4. Plot
figure; hold on; grid on;
plot(fb/1e9, 100*etaRad, 'g',  'LineWidth', 1.4);
plot(fb/1e9, 100*etaNet, 'm',  'LineWidth', 1.4);
plot(fb/1e9, 100*etaMis, 'c',  'LineWidth', 1.4);
plot(fb/1e9, 100*etaTot, 'b',  'LineWidth', 2.0);
plot(fb/1e9, 100*etaTot0,'r--','LineWidth', 1.4);
xline(fStart/1e9,'--k'); xline(fStop/1e9,'--k');
xlabel('Frequency (GHz)'); ylabel('Efficiency (%)'); ylim([0 100]);
legend('Radiation (antenna)','Matching network loss','Mismatch (with network)', ...
    'TOTAL with matching','Total without matching','Location','best');
title('Total efficiency of the antenna with matching network');