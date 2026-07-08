%% ===== group_spike_times.m =====
% Collapse the ungrouped above-threshold sample times (from
% spike_times_extract.m) into individual spikes, using the SAME ~1 s
% skip-ahead rule as the original counting script (spike_counts_varythresh.m).
%
% Grouping rule (validated to reproduce count_0_46 exactly): walk a file's
% above-threshold samples in time order; keep the first as a spike "anchor",
% then ignore every sample within WIN_SAMP (1 s) of that anchor; the next
% sample >= anchor+WIN_SAMP starts the next spike; repeat. Each such cluster
% of samples becomes ONE spike.
%
% Representative time per spike (MODE):
%   'first' - the first (anchor) sample of the cluster. Reproduces the exact
%             behavior of the original counting script.
%   'peak'  - the sample with the highest SN2 probability in the cluster
%             (the most spike-like instant). Same spike COUNT as 'first',
%             only the reported time/sample differs.
%
% Inputs : ../data/SN_spike_times_long.csv     (ungrouped, one row per sample)
%          ../data/SN_spike_times_summary.csv  (durations + zero-spike files)
% Outputs: ../data/SN_spike_times_grouped_long.csv   (one row per spike)
%          ../data/SN_grouped_counts_summary.csv     (per-file spike counts)

%% ===== Config =====
longCsv    = '../data/SN_spike_times_long.csv';
sumCsv     = '../data/SN_spike_times_summary.csv';
outLong    = '../data/SN_spike_times_grouped_long.csv';
outSummary = '../data/SN_grouped_counts_summary.csv';

FS        = 16;                 % Hz
WIN_SEC   = 1.0;
WIN_SAMP  = round(WIN_SEC*FS);  % 16 samples = 1 s skip-ahead

MODE = 'peak';   % 'peak' (highest-probability instant) or 'first' (anchor)

% Optional stricter threshold applied BEFORE grouping. The long file was
% extracted at 0.46, so this can only RAISE the threshold (values below 0.46
% were never written out). Leave empty ([]) to use all extracted samples.
REGROUP_THRESH = [];

%% ===== Read ungrouped samples =====
fprintf('Reading %s ...\n', longCsv);
T = readtable(longCsv, 'TextType','string');

if ~isempty(REGROUP_THRESH)
    keep = T.spike_prob >= REGROUP_THRESH;
    fprintf('Applying REGROUP_THRESH=%.3f: %d of %d samples kept.\n', ...
        REGROUP_THRESH, sum(keep), height(T));
    T = T(keep,:);
end

% Guarantee time order within each file, then find contiguous per-file blocks.
T = sortrows(T, {'EEG_Name','spike_sample'});
[G, uEEG] = findgroups(T.EEG_Name);
nG = numel(uEEG);

% Group boundaries (G is contiguous & sorted after sortrows/findgroups).
lastRowOfG = [find(diff(G) ~= 0); numel(G)];
firstRowOfG = [1; lastRowOfG(1:end-1)+1];

%% ===== Group each file =====
grpName   = strings(0,1);
grpPat    = zeros(0,1);
grpSes    = zeros(0,1);
grpTime   = zeros(0,1);
grpSample = zeros(0,1);
grpProb   = zeros(0,1);
countByEEG = containers.Map('KeyType','char','ValueType','double');

for gi = 1:nG
    r0 = firstRowOfG(gi); r1 = lastRowOfG(gi);
    samples = T.spike_sample(r0:r1);
    probs   = T.spike_prob(r0:r1);
    times   = T.spike_time_sec(r0:r1);

    keepIdx = group_one(samples, probs, WIN_SAMP, MODE);
    nSp = numel(keepIdx);

    countByEEG(char(uEEG(gi))) = nSp;

    grpName   = [grpName;   repmat(uEEG(gi), nSp, 1)];      %#ok<AGROW>
    grpPat    = [grpPat;    repmat(T.Patient(r0), nSp, 1)]; %#ok<AGROW>
    grpSes    = [grpSes;    repmat(T.Session(r0), nSp, 1)]; %#ok<AGROW>
    grpTime   = [grpTime;   times(keepIdx)];                %#ok<AGROW>
    grpSample = [grpSample; samples(keepIdx)];              %#ok<AGROW>
    grpProb   = [grpProb;   probs(keepIdx)];                %#ok<AGROW>
end

groupedLong = table(grpName, grpPat, grpSes, grpTime, grpSample, grpProb, ...
    'VariableNames', {'EEG_Name','Patient','Session','spike_time_sec', ...
                      'spike_sample','spike_prob'});
groupedLong = sortrows(groupedLong, {'Patient','Session','EEG_Name','spike_sample'});
writetable(groupedLong, outLong);
fprintf('Wrote %s (%d spikes across %d files with >=1 spike).\n', ...
    outLong, height(groupedLong), nG);

%% ===== Per-file summary (include zero-spike files from the summary CSV) =====
S = readtable(sumCsv, 'TextType','string');
nSpikes = zeros(height(S),1);
for i = 1:height(S)
    key = char(S.EEG_Name(i));
    if isKey(countByEEG, key)
        nSpikes(i) = countByEEG(key);
    end   % else 0 (no above-threshold samples in this file)
end

grouped = table(S.EEG_Name, S.Patient, S.Session, S.Duration_sec, ...
    nSpikes, S.n_samples_above, ...
    'VariableNames', {'EEG_Name','Patient','Session','Duration_sec', ...
                      'n_spikes','n_samples_above'});
grouped = sortrows(grouped, {'Patient','Session','EEG_Name'});
writetable(grouped, outSummary);
fprintf('Wrote %s (%d files, %d total spikes).\n', ...
    outSummary, height(grouped), sum(grouped.n_spikes));

%% ===== Local function =====
function keepIdx = group_one(samples, probs, WIN_SAMP, mode)
% Greedy 1 s skip-ahead grouping. Returns indices (into samples/probs) of the
% representative sample for each spike cluster.
    n = numel(samples);
    % Assign a cluster id: start a new cluster whenever the current sample is
    % >= WIN_SAMP past the anchor of the current cluster.
    clusterId = zeros(n,1);
    anchor = -inf; c = 0;
    for j = 1:n
        if samples(j) >= anchor + WIN_SAMP
            c = c + 1;
            anchor = samples(j);   % new cluster anchored here (skip-ahead origin)
        end
        clusterId(j) = c;
    end

    keepIdx = zeros(c,1);
    if strcmp(mode,'first')
        % Anchor (first) sample of each cluster.
        firstSeen = true(c,1);
        for j = 1:n
            cc = clusterId(j);
            if firstSeen(cc)
                keepIdx(cc) = j;
                firstSeen(cc) = false;
            end
        end
    else
        % Peak-probability sample within each cluster.
        bestProb = -inf(c,1);
        for j = 1:n
            cc = clusterId(j);
            if probs(j) > bestProb(cc)
                bestProb(cc) = probs(j);
                keepIdx(cc) = j;
            end
        end
    end
end
