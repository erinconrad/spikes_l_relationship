%% ===== spike_times_extract.m =====
% Extract the TIME (seconds into the file) of every above-threshold SpikeNet2
% probability sample. NO clustering/grouping is applied here (see
% get_spike_times.m); the grouping (e.g. the ~1 s skip-ahead rule from
% spike_counts_varythresh.m) is left as a separate later step.
%
% For each EEG probability file this writes a per-file CSV of above-threshold
% sample times into OUT_DIR, and accumulates a single long-format table (one
% row per above-threshold sample across all files) plus a per-file summary
% (number of above-threshold samples + duration).

%% ===== Config =====
mainDir   = '/mnt/sauce/littlab/users/erinconr/projects/routine_eeg/output/spikenet/';
OUT_DIR   = '../data/SN_spike_times';                 % per-file spike-time CSVs
LONG_CSV  = '../data/SN_spike_times_long.csv';        % all spikes, long format
SUM_CSV   = '../data/SN_spike_times_summary.csv';     % per-file counts/durations
OVERWRITE = false;   % TRUE = rewrite per-file CSVs; FALSE = skip files already done

FS        = 16;          % Hz (0.0625 s per sample)

% Detection threshold on the SN2 probability. 0.46 is the "original"
% threshold used in spike_counts_varythresh.m; change as needed.
THRESHOLD = 0.46;

WRITE_LONG = true;   % also build the combined long-format CSV of every spike

if ~exist(OUT_DIR, 'dir'); mkdir(OUT_DIR); end

%% ===== Find all probability CSVs (two patterns) =====
% Use the recursive ** wildcard: MATLAB dir does not expand a plain * in
% intermediate folder names (sub-Penn* / ses-*), only in the final filename
% or via **. ** walks all subfolders under mainDir.
if ~isfolder(mainDir)
    warning('mainDir does not exist / is not reachable: %s', mainDir);
end
f1 = dir(fullfile(mainDir, '**', 'sub-Penn*_ses-*_task-EEG_eeg_*.csv'));
f2 = dir(fullfile(mainDir, '**', 'sub-Penn*_ses-*_combined_*.csv'));
filesAll = [f1; f2];

if isempty(filesAll)
    fprintf('No CSVs found under: %s\n', mainDir);
end
filePaths = string(fullfile({filesAll.folder}, {filesAll.name}));
[~, uniqIdx] = unique(filePaths, 'stable');
files = filesAll(uniqIdx);

%% ===== Flag ses- folders with more than one CSV =====
% Several probability CSVs in one ses- folder usually means the recording was
% split into segments (e.g. _eeg_0_1, _eeg_1_1). Each is currently timed from
% its own start (t=0), so flag these for review before trusting the times.
if ~isempty(files)
    folders = string({files.folder}');
    [uFolders, ~, gIdx] = unique(folders, 'stable');
    nPerFolder = accumarray(gIdx, 1);
    multiIdx = find(nPerFolder > 1);
    if ~isempty(multiIdx)
        fprintf(2, '\n*** WARNING: %d ses- folder(s) contain more than one CSV: ***\n', numel(multiIdx));
        for m = multiIdx'
            theseNames = string({files(gIdx == m).name}');
            fprintf(2, '  %s  (%d files)\n', uFolders(m), nPerFolder(m));
            for fn = theseNames'
                fprintf(2, '      %s\n', fn);
            end
        end
        fprintf(2, '*** Times in these folders are per-file (from each file''s own t=0). ***\n\n');
    else
        fprintf('Check OK: exactly one CSV per ses- folder (%d folders).\n', numel(uFolders));
    end
end

%% ===== Accumulators =====
longAll = table('Size',[0 6], ...
    'VariableTypes', {'string','double','double','double','double','double'}, ...
    'VariableNames', {'EEG_Name','Patient','Session','spike_time_sec','spike_sample','spike_prob'});

summary = table('Size',[0 6], ...
    'VariableTypes', {'string','double','double','double','double','double'}, ...
    'VariableNames', {'EEG_Name','Patient','Session','Duration_sec','n_samples_above','Threshold'});

%% ===== Process each CSV =====
for k = 1:numel(files)
    fpath = fullfile(files(k).folder, files(k).name);
    fname = files(k).name;

    % --- Parse Patient/Session robustly from the PATH ---
    tok = regexp(fpath, 'sub-Penn(\d+).+?ses-(\d+)', 'tokens', 'once');
    patientNum = NaN; sessionNum = NaN;
    if ~isempty(tok)
        patientNum = str2double(tok{1});
        sessionNum = str2double(tok{2});
    else
        tok2 = regexp(fname, 'sub-Penn(\d+)_ses-(\d+)', 'tokens', 'once');
        if ~isempty(tok2)
            patientNum = str2double(tok2{1});
            sessionNum = str2double(tok2{2});
        end
    end

    if ~isfinite(patientNum) || ~isfinite(sessionNum)
        warning('Skipping %s (could not parse Patient/Session).', fname);
        continue
    end

    % --- Per-file output path; skip if already done and not overwriting ---
    [~, base, ~] = fileparts(fname);
    outFile = fullfile(OUT_DIR, base + "_spiketimes.csv");
    if ~OVERWRITE && isfile(outFile)
        fprintf('Skipping %s (per-file spike times already exist).\n', fname);
        continue
    end

    % --- Read CSV ---
    try
        T = readtable(fpath, 'TextType','string');
    catch ME
        warning('Failed to read %s. Skipping. (%s)', fname, ME.message);
        continue
    end

    if ~ismember('SN2', T.Properties.VariableNames)
        warning('Skipping %s: required column SN2 not found.', fname);
        continue
    end

    SN2 = double(T.SN2(:));
    N   = numel(SN2);
    duration_sec = N / FS;

    % ===== Above-threshold sample times (NO grouping; done later) =====
    [spikeTimes, spikeSamples, spikeProbs] = get_spike_times(SN2, THRESHOLD, FS);
    nSp = numel(spikeTimes);

    % ===== Write per-file CSV =====
    Tout = table(spikeTimes, spikeSamples, spikeProbs, ...
        'VariableNames', {'spike_time_sec','spike_sample','spike_prob'});
    writetable(Tout, outFile);

    % ===== Accumulate long + summary =====
    if WRITE_LONG && nSp > 0
        longAll = [longAll; table( ...
            repmat(string(fname), nSp, 1), ...
            repmat(patientNum, nSp, 1), ...
            repmat(sessionNum, nSp, 1), ...
            spikeTimes, spikeSamples, spikeProbs, ...
            'VariableNames', longAll.Properties.VariableNames)]; %#ok<AGROW>
    end

    summary = [summary; table(string(fname), patientNum, sessionNum, ...
        duration_sec, nSp, THRESHOLD, ...
        'VariableNames', summary.Properties.VariableNames)]; %#ok<AGROW>

    fprintf('Processed (Patient=%g, Session=%g) %-40s  dur=%.1fs  n_above@%.2f=%d\n', ...
        patientNum, sessionNum, fname, duration_sec, THRESHOLD, nSp);
end

%% ===== Save combined outputs =====
if height(summary) > 0
    try
        summary = sortrows(summary, {'Patient','Session','EEG_Name'});
    catch
    end
end
writetable(summary, SUM_CSV);
fprintf('Saved per-file summary to: %s  (rows=%d)\n', SUM_CSV, height(summary));

if WRITE_LONG
    writetable(longAll, LONG_CSV);
    fprintf('Saved long-format spike times to: %s  (rows=%d)\n', LONG_CSV, height(longAll));
end
