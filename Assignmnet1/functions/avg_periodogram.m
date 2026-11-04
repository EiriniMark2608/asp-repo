function [Pxx_manual, f_avg] = avg_periodogram(x, window_lengths, fs, NFFT)
    N = length(x); % Length of the signal
    Pxx_manual = cell(1, length(window_lengths)); % To store PSD for each window length

    for i = 1:length(window_lengths)
        win_len_sec = window_lengths(i);
        win_samples = win_len_sec * fs;
        overlap = 0;  % no overlap
        
        % Calculate number of segments
        hop = win_samples - overlap;
        num_segments = floor((N - overlap) / hop);
        
        % Initialize accumulator
        Pxx_accum = zeros(NFFT/2 + 1, 1);
        
        % Loop through segments and accumulate periodograms
        for seg = 1:num_segments
            start_idx = (seg-1)*hop + 1;
            end_idx = start_idx + win_samples - 1;
            
            if end_idx <= N
                segment = x(start_idx:end_idx);
                [Pxx_seg, f_avg] = periodogram(segment, hamming(win_samples), NFFT, fs, 'psd');
                Pxx_accum = Pxx_accum + Pxx_seg;
            end
        end
        
        % Average across segments
        Pxx_manual{i} = Pxx_accum / num_segments;
        fprintf('Window %ds: %d segments averaged\n', win_len_sec, num_segments);
    end
end
