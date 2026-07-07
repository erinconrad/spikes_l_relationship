function [spikeTimes, spikeSamples, spikeProbs] = get_spike_times(SN2, THRESHOLD, FS)
% GET_SPIKE_TIMES  Times (seconds into the file) of every above-threshold sample.
%
% Returns the time of EVERY SpikeNet2 probability sample that exceeds
% THRESHOLD, with NO clustering/grouping. Samples that are close in time are
% left as separate rows so the grouping (e.g. the ~1 s skip-ahead rule used
% in spike_counts_varythresh.m) can be applied later as its own step.
%
% Inputs
%   SN2       - vector of SpikeNet2 spike probabilities (one per sample)
%   THRESHOLD - probability threshold for a detection
%   FS        - sampling rate of the probability trace (Hz)
%
% Outputs
%   spikeTimes   - column vector of times in SECONDS into the file. Sample i
%                  (1-based) is at time (i-1)/FS, so the first sample is t=0 s.
%   spikeSamples - column vector of the (1-based) sample indices.
%   spikeProbs   - column vector of the SN2 probability at each sample
%                  (useful for later grouping, e.g. keeping the peak).
%
% See also: spike_times_extract.m, spike_counts_varythresh.m

    SN2 = double(SN2(:));
    SN2(~isfinite(SN2)) = -inf;   % treat NaN as below threshold (as in counting script)

    spikeSamples = find(SN2 > THRESHOLD);
    spikeTimes   = (spikeSamples - 1) / FS;   % seconds into the file
    spikeProbs   = SN2(spikeSamples);
end
