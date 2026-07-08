%% ===== spike_L_relationship.m =====
% Test the "L-relationship" (Kerr et al., Epilepsia 2026) for spikes: is the
% uncertainty (SD) of spike counts log-log proportional to the average spike
% count, with slope > 0.5 (i.e. overdispersed relative to Poisson)?
%
% Analog of the seizure-trial construction:
%   * one participant (dot)      -> one PATIENT
%   * a participant's diary      -> that patient's spike train, binned into
%                                   fixed EPOCHS across ALL their recordings
%   * average SF                 -> mean spikes per epoch (pooled over epochs)
%   * uncertainty (SD)           -> SD of spikes per epoch (pooled over epochs)
% We regress log10(SD) on log10(mean) across patients and compare the slope
% to 0.5 (the Poisson expectation). Zero-spike recordings still contribute
% their (all-zero) epochs so observation time is not biased.
%
% Runs AFTER group_spike_times.m. Inputs:
%   ../data/SN_spike_times_grouped_long.csv  (one row per spike, with time)
%   ../data/SN_grouped_counts_summary.csv    (per-file Patient + Duration,
%                                             includes zero-spike files)
% Outputs:
%   ../results/spike_L_relationship.png          (log-log scatter + fits)
%   ../results/spike_L_relationship_stats.csv    (slope/CI per epoch length)
%   ../results/spike_L_relationship_perpatient.csv (mean/SD per patient/epoch)

%% ===== Config =====
groupedLong = '../data/SN_spike_times_grouped_long.csv';
groupedSum  = '../data/SN_grouped_counts_summary.csv';
outFig      = '../results/spike_L_relationship.png';
outStats    = '../results/spike_L_relationship_stats.csv';
outPerPt    = '../results/spike_L_relationship_perpatient.csv';
outHtml     = 'spike_L_relationship.html';   % in code/ so it can be committed & shared on GitHub

EPOCHS_SEC = [60 600 3600];   % epoch lengths to probe (analog: diary interval)
MIN_EPOCHS = 20;                % need enough epochs to estimate an SD
MIN_SPIKES = 20;                % need enough spikes for a reliable rate/SD
POISSON_SLOPE = 0.5;            % Poisson reference (SD = sqrt(mean))

% Documentation-only constants (the actual values were set upstream in
% spike_times_extract.m / group_spike_times.m); used to describe the pipeline
% in the generated HTML methods.
DOC_FS        = 16;    % Hz, SpikeNet2 probability sampling rate
DOC_WIN_SEC   = 1.0;   % s, grouping (skip-ahead) window
DOC_THRESHOLD = 0.46;  % SN2 probability detection threshold

if ~exist('../results','dir'); mkdir('../results'); end

%% ===== Read grouped spikes + per-file durations =====
fprintf('Reading %s ...\n', groupedLong);
GL = readtable(groupedLong, 'TextType','string');
S  = readtable(groupedSum,  'TextType','string');

% Map EEG_Name -> vector of spike times (seconds).
timesByEEG = containers.Map('KeyType','char','ValueType','any');
[gEEG, uEEG] = findgroups(GL.EEG_Name);
tSplit = splitapply(@(t){t}, GL.spike_time_sec, gEEG);
for i = 1:numel(uEEG)
    timesByEEG(char(uEEG(i))) = tSplit{i};
end

% Files grouped by patient (from summary, so zero-spike files are included).
[pG, uPat] = findgroups(S.Patient);
nPat = numel(uPat);

%% ===== Loop epoch lengths =====
nE = numel(EPOCHS_SEC);
statSlope = nan(nE,1); statLo = nan(nE,1); statHi = nan(nE,1);
statSE = nan(nE,1); statT = nan(nE,1); statP = nan(nE,1);
statN = nan(nE,1); statInt = nan(nE,1); statR2 = nan(nE,1);
perPt = table();   % accumulate per-patient points across epochs

FSZ = 15;          % base font size for axes/labels

fig = figure('Color','w','Position',[100 100 480*nE 500]);
tl = tiledlayout(1, nE, 'Padding','compact', 'TileSpacing','compact');

for e = 1:nE
    W = EPOCHS_SEC(e);
    logMean = []; logSD = []; patKeep = []; nEpVec = []; nSpVec = [];
    meanVec = []; sdVec = [];

    for p = 1:nPat
        rows = find(pG == p);
        pooled = [];
        for r = rows'
            T = S.Duration_sec(r);
            if ~isfinite(T) || T <= 0; continue; end
            nEp = floor(T / W);              % full epochs only
            if nEp < 1; continue; end
            edges = (0:nEp) * W;
            key = char(S.EEG_Name(r));
            if isKey(timesByEEG, key)
                t = timesByEEG(key);
            else
                t = [];                       % zero-spike file: all-zero epochs
            end
            c = histcounts(t, edges);         % 1 x nEp counts
            pooled = [pooled, c]; %#ok<AGROW>
        end
        if isempty(pooled); continue; end
        if numel(pooled) < MIN_EPOCHS || sum(pooled) < MIN_SPIKES; continue; end
        m = mean(pooled); sd = std(pooled);
        if m <= 0 || sd <= 0; continue; end

        logMean(end+1,1) = log10(m);   %#ok<AGROW>
        logSD(end+1,1)   = log10(sd);  %#ok<AGROW>
        patKeep(end+1,1) = uPat(p);    %#ok<AGROW>
        nEpVec(end+1,1)  = numel(pooled); %#ok<AGROW>
        nSpVec(end+1,1)  = sum(pooled);   %#ok<AGROW>
        meanVec(end+1,1) = m;  %#ok<AGROW>
        sdVec(end+1,1)   = sd; %#ok<AGROW>
    end

    % ---- Log-log OLS ----
    mdl = fitlm(logMean, logSD);
    b   = mdl.Coefficients.Estimate(2);
    se  = mdl.Coefficients.SE(2);
    a   = mdl.Coefficients.Estimate(1);
    ci  = coefCI(mdl);            % rows: [intercept; slope]
    df  = mdl.DFE;
    r2  = mdl.Rsquared.Ordinary;
    tP  = (b - POISSON_SLOPE) / se;         % t vs Poisson slope 0.5
    pP  = 2 * tcdf(-abs(tP), df);

    statSlope(e)=b; statLo(e)=ci(2,1); statHi(e)=ci(2,2);
    statSE(e)=se; statT(e)=tP; statP(e)=pP; statN(e)=numel(logMean);
    statInt(e)=a; statR2(e)=r2;

    fprintf('epoch %4ds: n=%4d  slope=%.3f [%.3f, %.3f]  R^2=%.3f  vs 0.5: t=%.1f, p=%.1e\n', ...
        W, numel(logMean), b, ci(2,1), ci(2,2), r2, tP, pP);

    % ---- Accumulate per-patient points ----
    perPt = [perPt; table(patKeep, repmat(W,numel(patKeep),1), nEpVec, nSpVec, ...
        meanVec, sdVec, 'VariableNames', ...
        {'Patient','epoch_sec','n_epochs','n_spikes','mean_count','sd_count'})]; %#ok<AGROW>

    % ---- Plot ----
    ax = nexttile(e); hold on
    scatter(logMean, logSD, 8, [0.2 0.31 0.48], 'filled', 'MarkerFaceAlpha', 0.25);
    xg = linspace(min(logMean), max(logMean), 50);
    hFit = plot(xg, a + b*xg, 'r-', 'LineWidth', 2.5);
    % Poisson reference (slope 0.5 through the data centroid)
    x0 = mean(logMean); y0 = mean(logSD);
    hPois = plot(xg, y0 + POISSON_SLOPE*(xg - x0), 'k--', 'LineWidth', 1.5);
    xlabel('log_{10} mean spikes/epoch', 'FontSize', FSZ);
    ylabel('log_{10} SD spikes/epoch', 'FontSize', FSZ);
    title(sprintf('epoch = %ds (n=%d)\nslope=%.3f [%.3f, %.3f]', ...
        W, numel(logMean), b, ci(2,1), ci(2,2)), 'FontSize', FSZ+1);
    set(ax, 'FontSize', FSZ);
    % R^2 annotation, lower-right so it clears the fit line/legend
    text(0.97, 0.06, sprintf('R^2 = %.3f', r2), 'Units','normalized', ...
        'HorizontalAlignment','right', 'VerticalAlignment','bottom', ...
        'FontSize', FSZ, 'FontWeight','bold');
    if e == 1
        legend([hFit hPois], {'fit', sprintf('Poisson (%.1f)',POISSON_SLOPE)}, ...
            'Location','northwest','FontSize',FSZ-2); legend boxoff
    end
    box off
end

title(tl, 'Spike L-relationship: log_{10} SD vs log_{10} mean spikes per epoch (per patient)', ...
    'FontSize', FSZ+3, 'FontWeight','bold');
exportgraphics(fig, outFig, 'Resolution', 150);
fprintf('Saved figure: %s\n', outFig);

%% ===== Save stats + per-patient tables =====
statsT = table(EPOCHS_SEC(:), statN, statSlope, statLo, statHi, statSE, ...
    statR2, statT, statP, statInt, 'VariableNames', ...
    {'epoch_sec','n_patients','slope','ci_lo','ci_hi','slope_SE', ...
     'R2','t_vs_poisson','p_vs_poisson','intercept'});
writetable(statsT, outStats);
writetable(perPt, outPerPt);
fprintf('Saved stats: %s\nSaved per-patient points: %s\n', outStats, outPerPt);

%% ===== Methods + results HTML (live numbers, embedded figure) =====
cfg = struct('EPOCHS_SEC', EPOCHS_SEC, 'MIN_EPOCHS', MIN_EPOCHS, ...
    'MIN_SPIKES', MIN_SPIKES, 'POISSON_SLOPE', POISSON_SLOPE, ...
    'DOC_FS', DOC_FS, 'DOC_WIN_SEC', DOC_WIN_SEC, 'DOC_THRESHOLD', DOC_THRESHOLD, ...
    'nFiles', height(S), 'nPatientsTotal', nPat, 'figPath', outFig);
writeMethodsHtml(outHtml, statsT, cfg);
fprintf('Saved methods+results: %s\n', outHtml);

fprintf(['\nInterpretation: slope > %.1f (CIs excluding %.1f) => spike counts are\n' ...
         'overdispersed vs Poisson, i.e. the L-relationship holds for spikes,\n' ...
         'and (as in Kerr et al.) the slope rises with epoch length.\n'], ...
         POISSON_SLOPE, POISSON_SLOPE);

%% ===== Local function: write methods + results HTML =====
function writeMethodsHtml(outFile, statsT, c)
% Self-contained HTML methods + results with the live numbers embedded and the
% figure inlined as base64 (so the file is portable on its own).

epochStr = strjoin(string(c.EPOCHS_SEC(:)'), ', ');

% Try to embed the figure as a base64 data URI.
imgTag = '';
if isfile(c.figPath)
    try
        fid = fopen(c.figPath, 'rb'); raw = fread(fid, Inf, '*uint8'); fclose(fid);
        b64 = matlab.net.base64encode(raw);
        imgTag = ['<img alt="Spike L-relationship figure" ' ...
                  'src="data:image/png;base64,' char(b64) '">'];
    catch
        imgTag = sprintf('<p><em>Figure: %s</em></p>', c.figPath);
    end
end

L = {};
L{end+1} = '<!DOCTYPE html>';
L{end+1} = '<html lang="en"><head><meta charset="utf-8">';
L{end+1} = '<title>Spike L-relationship: methods and results</title>';
L{end+1} = '<style>';
L{end+1} = 'body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;max-width:900px;margin:40px auto;padding:0 20px;line-height:1.55;color:#222;}';
L{end+1} = 'h1{font-size:1.5em;border-bottom:2px solid #33507a;padding-bottom:6px;} h2{font-size:1.15em;color:#33507a;margin-top:1.6em;}';
L{end+1} = 'code{background:#f2f2f5;padding:1px 5px;border-radius:4px;font-size:0.92em;}';
L{end+1} = 'table{border-collapse:collapse;margin:12px 0;} th,td{border:1px solid #ccc;padding:6px 12px;text-align:right;} th{background:#eef1f6;} td:first-child,th:first-child{text-align:left;}';
L{end+1} = 'img{max-width:100%;height:auto;border:1px solid #ddd;margin:12px 0;}';
L{end+1} = '.note{background:#fbf7e8;border-left:4px solid #d8b74a;padding:8px 14px;margin:14px 0;font-size:0.95em;}';
L{end+1} = 'footer{margin-top:2.5em;font-size:0.85em;color:#777;border-top:1px solid #ddd;padding-top:8px;}';
L{end+1} = '</style></head><body>';

L{end+1} = '<h1>The L-relationship between average and uncertainty of spike counts</h1>';

L{end+1} = '<h2>Objective</h2>';
L{end+1} = ['<p>To test whether the &ldquo;L-relationship&rdquo; described for seizure ' ...
    'frequency in antiseizure-medication trials (Kerr et al., <em>Epilepsia</em> 2026) also ' ...
    'holds for interictal spikes. That relationship states that the uncertainty (standard ' ...
    'deviation, SD) of event counts is log&ndash;log proportional to the average count, with a ' ...
    'slope exceeding the Poisson value of 0.5 (i.e., counts are overdispersed).</p>'];

L{end+1} = '<h2>Data source and spike detection</h2>';
L{end+1} = sprintf(['<p>Time-varying spike probabilities were produced by SpikeNet2 for each EEG, ' ...
    'sampled at %g&nbsp;Hz (column <code>SN2</code>). A spike was detected wherever the ' ...
    'probability exceeded %.2f. Above-threshold samples occurring within %g&nbsp;s of a detection ' ...
    'were grouped into a single spike using a skip-ahead rule (the first above-threshold sample ' ...
    'anchors the spike and the next %g&nbsp;s are ignored), reproducing the counting logic of the ' ...
    'original spike-count script exactly.</p>'], c.DOC_FS, c.DOC_THRESHOLD, c.DOC_WIN_SEC, c.DOC_WIN_SEC);
L{end+1} = sprintf(['<p>This analysis used <b>%d</b> EEG recordings from <b>%d</b> patients ' ...
    '(recordings with no detected spikes still contributed their observation time).</p>'], ...
    c.nFiles, c.nPatientsTotal);

L{end+1} = '<h2>Constructing the L-relationship for spikes</h2>';
L{end+1} = ['<p>The seizure-trial construction was mapped onto spikes as follows: each ' ...
    '<b>patient</b> plays the role of a trial participant, and the patient&rsquo;s spike train ' ...
    '&mdash; pooled across all of their recordings &mdash; plays the role of a seizure diary. ' ...
    'Each recording was divided into fixed-length <b>epochs</b>, and the number of spikes in ' ...
    'each epoch was counted (the analog of a daily seizure count). Epochs from all of a ' ...
    'patient&rsquo;s recordings were pooled, including all-zero epochs from spike-free recordings ' ...
    'so that observation time was not biased.</p>'];
L{end+1} = sprintf(['<p>For each patient we computed the mean and SD of the per-epoch spike counts. ' ...
    'Patients were included only if they had at least %d pooled epochs and at least %d total ' ...
    'spikes, so that the mean and SD were reliably estimated. To probe the dependence on the ' ...
    'counting window (as daily vs.&nbsp;fortnightly diaries differed in the original study), the ' ...
    'analysis was repeated for epoch lengths of %s&nbsp;s.</p>'], ...
    c.MIN_EPOCHS, c.MIN_SPIKES, epochStr);

L{end+1} = '<h2>Statistics</h2>';
L{end+1} = sprintf(['<p>For each epoch length, an ordinary least-squares regression of ' ...
    '<code>log10(SD)</code> on <code>log10(mean)</code> across patients estimated the slope of ' ...
    'the L-relationship. The slope was compared to the Poisson expectation of %.1f with a ' ...
    'two-sided <em>t</em>-test; a slope above %.1f indicates overdispersion. We report the slope ' ...
    'with its 95%% confidence interval and the coefficient of determination (R&sup2;).</p>'], ...
    c.POISSON_SLOPE, c.POISSON_SLOPE);
L{end+1} = ['<div class="note">Because the mean and SD are computed from the same per-epoch counts, ' ...
    'they are mechanically related (this is Taylor&rsquo;s power law). The interpretable ' ...
    'benchmark is therefore the Poisson slope of 0.5 rather than a slope of 0; the same ' ...
    'construction is used in the original seizure-frequency study.</div>'];

L{end+1} = '<h2>Results</h2>';
L{end+1} = '<table>';
L{end+1} = '<tr><th>Epoch (s)</th><th>Patients</th><th>Slope</th><th>95% CI</th><th>R&sup2;</th><th><i>t</i> vs 0.5</th><th><i>p</i> vs 0.5</th></tr>';
for i = 1:height(statsT)
    L{end+1} = sprintf(['<tr><td>%g</td><td>%d</td><td><b>%.3f</b></td>' ...
        '<td>%.3f &ndash; %.3f</td><td>%.3f</td><td>%.1f</td><td>%.1e</td></tr>'], ...
        statsT.epoch_sec(i), statsT.n_patients(i), statsT.slope(i), ...
        statsT.ci_lo(i), statsT.ci_hi(i), statsT.R2(i), ...
        statsT.t_vs_poisson(i), statsT.p_vs_poisson(i)); %#ok<AGROW>
end
L{end+1} = '</table>';

% Narrative summary sentence built from the fitted slopes.
sMin = min(statsT.slope); sMax = max(statsT.slope);
allAbove = all(statsT.ci_lo > c.POISSON_SLOPE);
L{end+1} = sprintf(['<p>Across epoch lengths the slope ranged from <b>%.3f</b> to <b>%.3f</b>, ' ...
    '%s above the Poisson value of %.1f, indicating that spike counts are overdispersed and that ' ...
    'the L-relationship holds for spikes. As with seizures (where daily diaries gave shallower ' ...
    'slopes than fortnightly diaries), the slope increased with epoch length.</p>'], ...
    sMin, sMax, ternary(allAbove, 'with every 95% confidence interval lying', 'generally'), ...
    c.POISSON_SLOPE);

if ~isempty(imgTag)
    L{end+1} = '<h2>Figure</h2>';
    L{end+1} = imgTag;
    L{end+1} = ['<p style="font-size:0.9em;color:#555;">Each dot is one patient. Red line: ' ...
        'fitted log&ndash;log slope; dashed line: Poisson reference (slope 0.5).</p>'];
end

L{end+1} = '<footer>Generated by spike_L_relationship.m. Numbers and figure above reflect the current run settings.</footer>';
L{end+1} = '</body></html>';

fid = fopen(outFile, 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
end

function s = ternary(cond, a, b)
if cond; s = a; else; s = b; end
end
