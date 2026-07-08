%% ===== verify_grouped_counts.m =====
% Check that the grouped spike counts produced by group_spike_times.m match
% the original counting script (spike_counts.csv, column count_0_46) for every
% file. Both should be identical because group_spike_times.m uses the same
% 1 s skip-ahead rule. Run this AFTER group_spike_times.m.
%
% Passes only if, for every file: n_spikes == count_0_46, durations agree,
% and the file sets are identical.

%% ===== Config =====
groupedCsv = '../data/SN_grouped_counts_summary.csv';   % from group_spike_times.m
origCsv    = '../data/spike_counts.csv';                % from original example code
ORIG_COUNT_COL = 'count_0_46';                          % threshold column to compare

%% ===== Read =====
Gt = readtable(groupedCsv, 'TextType','string');
Or = readtable(origCsv,    'TextType','string');

assert(ismember(ORIG_COUNT_COL, Or.Properties.VariableNames), ...
    'Column %s not found in %s', ORIG_COUNT_COL, origCsv);

% Join on EEG_Name (inner) so we compare the same files.
Gt.EEG_Name = string(Gt.EEG_Name);
Or.EEG_Name = string(Or.EEG_Name);

Osub = Or(:, {'EEG_Name','Duration_sec', ORIG_COUNT_COL});
Osub.Properties.VariableNames{ORIG_COUNT_COL} = 'orig_count';
Osub.Properties.VariableNames{'Duration_sec'} = 'orig_dur';

J = innerjoin(Gt, Osub, 'Keys', 'EEG_Name');

%% ===== File-set checks =====
setG = Gt.EEG_Name;
setO = Or.EEG_Name;
onlyG = setdiff(setG, setO);
onlyO = setdiff(setO, setG);

fprintf('\n===== verify_grouped_counts =====\n');
fprintf('Files: grouped=%d, original=%d, matched=%d\n', ...
    numel(setG), numel(setO), height(J));
if ~isempty(onlyG)
    fprintf(2,'  %d file(s) only in grouped summary, e.g. %s\n', ...
        numel(onlyG), onlyG(1));
end
if ~isempty(onlyO)
    fprintf(2,'  %d file(s) only in original counts, e.g. %s\n', ...
        numel(onlyO), onlyO(1));
end

%% ===== Duration + count checks =====
durBad   = abs(J.Duration_sec - J.orig_dur) > 1e-6;
countBad = J.n_spikes ~= J.orig_count;

fprintf('Duration mismatches ......... %d\n', sum(durBad));
fprintf('Count mismatches ............ %d / %d\n', sum(countBad), height(J));

% Show a few offenders if any.
badIdx = find(countBad);
for i = 1:min(10, numel(badIdx))
    r = badIdx(i);
    fprintf(2,'  %s: grouped n_spikes=%d vs %s=%d (n_samples_above=%d)\n', ...
        J.EEG_Name(r), J.n_spikes(r), ORIG_COUNT_COL, J.orig_count(r), ...
        J.n_samples_above(r));
end

%% ===== Verdict =====
pass = isempty(onlyG) && isempty(onlyO) && ~any(durBad) && ~any(countBad);
if pass
    fprintf('\nPASS: grouped counts match %s exactly for all %d files.\n\n', ...
        ORIG_COUNT_COL, height(J));
else
    fprintf(2,'\nFAIL: see mismatches above.\n\n');
end
