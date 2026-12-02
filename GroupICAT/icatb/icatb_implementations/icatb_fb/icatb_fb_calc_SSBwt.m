function [wt_mult,wt_mult_winidx,tmp_tc_qam] = icatb_fb_calc_SSBwt(tmp_tc, winsize, wintype, modu_fs, Tr)
% ICATB_FB_CALC_SSBWT Calculate SSB-modulated sliding-window pointwise
% connectivity between pairs of component time courses.
%
% The input time courses are converted to analytic signals using the
% Hilbert transform and frequency-shifted using single-sideband (SSB)
% modulation. Pairwise connectivity is then calculated as the product
% of locally standardized time courses at each window center.
%
% Inputs:
%   tmp_tc   - Component time courses [nTimepoints x nComponents].
%   winsize  - Sliding-window size in samples (TRs). Must be an odd
%              positive integer or zero. A value of zero calculates
%              pointwise multiplication without local standardization.
%   wintype  - Window weighting function:
%                'rect'  - Rectangular window
%                'gauss' - Gaussian window
%   modu_fs  - SSB modulation frequency in Hz.
%              A value of zero applies no frequency shift.
%   Tr       - Repetition time (TR) in seconds.
%
% Outputs:
%   wt_mult       - Pairwise connectivity matrix [nWindows x nEdges],
%                   where nEdges = nComponents*(nComponents-1)/2.
%                   Calulated windowed zscored multipication
%   wt_mult_winidx - Center time-point indices of the sliding windows.
%
% Example:
%   [wt_mult, win_idx] = ...
%       icatb_fb_calc_SSBwt(TC, 11, 'rect', 0.015, 2);
%
% Reference:
%   Faghiri, A., Iraji, A., Damaraju, E., Turner, J. A.,
%   and Calhoun, V. D. (2021).
%   A unified approach for characterizing static/dynamic
%   connectivity frequency profiles using filter banks.
%   Network Neuroscience, 5(1), 77-95.
%   https://doi.org/10.1162/netn_a_00155
%
    component_num = size(tmp_tc,2);
    wt_mult = cell(component_num);
    tt = 0:Tr:(size(tmp_tc,1)-1)*Tr;
    if rem(winsize,2)==0 && winsize~=0
        error('winsize should be an odd number')
    end
    win_half = (winsize-1)/2;
    switch wintype
        case 'rect'
            win_tc = rectwin(winsize);
        case 'gauss'
            win_tc = gausswin(winsize);
        otherwise
            error('unknown window type...')
    end
    win_tc = win_tc./sum(win_tc);
    for cn1=1:component_num
        for cn2=(cn1+1):component_num
            %%
            modulation_tc = exp(1i*2*pi*modu_fs*tt');
            tmp_tc1_a = hilbert(tmp_tc(:,cn1));
            tmp_tc1_qam = real(tmp_tc1_a.*modulation_tc);
            tmp_tc2_a = hilbert(tmp_tc(:,cn2));
            tmp_tc2_qam = real(tmp_tc2_a.*modulation_tc);
            tmp_wt = [];
            if winsize>0
                %%
                for tn=win_half+1 : size(tmp_tc,1)-win_half
                    tmp_idx = [tn-win_half:tn+win_half];
                    tc1_m = sum(tmp_tc1_qam(tmp_idx).*win_tc);
                    tc2_m = sum(tmp_tc2_qam(tmp_idx).*win_tc);
                    tc1_s = std(tmp_tc1_qam(tmp_idx),win_tc);
                    tc2_s = std(tmp_tc2_qam(tmp_idx),win_tc);
                    tmp_wt(tn-win_half,1) = (tmp_tc1_qam(tn)-tc1_m)*(tmp_tc2_qam(tn)-tc2_m)/(tc1_s*tc2_s);
                    wt_mult_winidx(tn-win_half,1) = tn;
                end
            else
                tmp_wt(:,1) = tmp_tc1_qam.*tmp_tc2_qam;
            end
            wt_mult{cn1,cn2} = tmp_wt;
        end
    end
    tmp_tc_qam = [tmp_tc1_qam tmp_tc1_qam];
    wt_mult = cell2mat(m_mat2vec(wt_mult')');
    end
    function [vec, IND] = m_mat2vec(mat)
    % [vec, IND] = mat2vec(mat)
    % Returns the lower triangle of mat
    % mat should be square [m x m], or if 3-dims should be [n x m x m]
    if ndims(mat) == 2
        [n,m] = size(mat);
        if n ~=m
            error('mat must be square!')
        end
    elseif ndims(mat) == 3
        [n,m,m2] = size(mat);
        if m ~= m2
            error('2nd and 3rd dimensions must be equal!')
        end
    end
    temp = ones(m);
    %% find the indices of the lower triangle of the matrix
    IND = find((temp-triu(temp))>0);
    if ndims(mat) == 2
        vec = mat(IND);
    else
        mat = reshape(mat, n, m*m2);
        vec = mat(:,IND);
    end
end